#!/usr/bin/env Rscript
"Build the NCBI SRA submission tables for the trait-measured Great Lakes isolates.

Writes three tables plus a staging script:

  biosample_attributes.tsv  one row per ISOLATE, for the BioSample 'Microbe'
                            package. sample_name is the collaborator's
                            isolate_name, which is what the manuscript calls it.
  sra_metadata.tsv          one row per SEQUENCING RUN, for the SRA metadata
                            spreadsheet. Several runs can share a BioSample.
  file_manifest.tsv         every read file a run points at, where it is now,
                            what it is called in the submission, and its size.
  stage_files.sh            copies (and gzips, for the nanopore runs) those
                            files into one flat directory for the Aspera/FTP
                            upload. Written, never run.

Each of the two submission tables also gets a *_upload.tsv twin holding only
the columns NCBI's own template defines and only the runs being submitted. Those
are the ones to paste into the portal; the full tables keep our extra columns.

Scope. --set traits is the 85 Great Lakes isolates with trait data; --set
in_analysis is the 82 of those the manuscript's figures use (it drops the three
our purity column calls 'multiple genera'). Lake Victoria is never included:
neither flag is set for those isolates.

Platforms. The nanopore and MiSeq amplicon runs are the 16S data the reviewer
asked for, so they are in by default. The metagenomes are shotgun, and the
collaborator asked to hold the genome-scale data back, so they are listed with
include = FALSE unless --metagenomes is given. Read the gap report at the end
before deciding: for some isolates the metagenome is where the manuscript's 16S
sequence actually came from.

Usage:
  sra_manifest.R [--set=<flag>] [--out-dir=<dir>] [--metagenomes] [--genus-only]
                 [--min-reads=<n>]

Options:
  --set=<flag>     traits (85 isolates) or in_analysis (82) [default: traits]
  --out-dir=<dir>  where the tables go [default: results/sra]
  --metagenomes    mark the shotgun runs for submission as well
  --genus-only     name every BioSample '<Genus> sp. <strain>' instead of
                   carrying the clade's species label across from the figures
  --min-reads=<n>  drop a run with fewer than this many reads, unless it is the
                   only run its isolate has [default: 100]
" -> doc

suppressPackageStartupMessages({
  library(tidyverse)
})

opts <- docopt::docopt(doc)
SET      <- opts[["--set"]]
OUT_DIR  <- opts[["--out-dir"]]
WITH_MG  <- isTRUE(opts[["--metagenomes"]])
GENUS_ONLY <- isTRUE(opts[["--genus-only"]])
MIN_READS  <- as.integer(opts[["--min-reads"]])
stopifnot(SET %in% c("traits", "in_analysis"))

source("code/culture_metadata.R")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Filled in by hand before submission; every one of them is a fact about how the
# libraries were made rather than anything our files record, so they are named
# here in one place instead of being scattered through the tables below.
#
# Plasmidsaurus do not report which device a run went on, so this is an
# assumption rather than something our files record: PromethION, which is what
# they run at their throughput. Worth correcting if they ever tell us otherwise,
# but it only affects this one field, and SRA lets an instrument model be fixed
# after submission.
ONT_INSTRUMENT   <- "PromethION"
MISEQ_INSTRUMENT <- "Illumina MiSeq"
# The state each site sits in, confirmed by hand. Our tables record the bay,
# and NCBI wants "USA: <state>, <region>", which no column here carries: Green
# Bay and the Mawikwe/Siskiwit Bays both touch two states, and "Siskiwit Bay"
# names a place in Wisconsin and another at Isle Royale, so the state is a fact
# about these particular collections rather than something derivable from the
# name. Keyed on site_label, and a site missing from here stops the script
# instead of quietly submitting a location NCBI will reject.
SITE_STATE <- c(
  "Green Bay"                = "Wisconsin",
  "Mawikwe/Siskiwit Bays"    = "Wisconsin",
  "Saginaw Bay"              = "Michigan",
  "Sandusky Bay"             = "Ohio",
  "Western Lake Erie basin"  = "Ohio")

# Who collected the water each culture was isolated from, as the manuscript's
# acknowledgements credit them. BioSample takes this as the optional
# collected_by attribute, which puts the credit on the record itself rather than
# only in a paper someone has to find first.
SITE_COLLECTOR <- c(
  "Green Bay"               = "Anjana Adhikari and Todd R. Miller",
  "Mawikwe/Siskiwit Bays"   = "Reanne Loiselle, laboratory of Robert Sterner",
  "Saginaw Bay"             = "Cooperative Institute for Great Lakes Research (CIGLR)",
  "Sandusky Bay"            = "Ryan Scott Wagner, laboratory of George Bullerjahn",
  "Western Lake Erie basin" = "Cooperative Institute for Great Lakes Research (CIGLR)")

# Station positions, in the INSDC lat_lon format BioSample wants. An isolate
# name starts with its station -- 02WE242 came from WE2, 14SB352 from SB14 --
# and these are the official positions GLAMR's sampling_sites sheet records for
# those stations, which is the master copy of our sample metadata. They cover
# the CIGLR-collected western Lake Erie and Saginaw Bay cultures only: GLAMR has
# nothing for Mawikwe, Siskiwit, Green Bay, or the ODNR 6/7/8 and bridge
# stations in Sandusky Bay, so the rest stay "missing" until Carol sends the
# coordinates behind Fig. 1. Written out as strings rather than computed from
# decimals, so what goes on the record is exactly what GLAMR holds.
STATION_LATLON <- c(
  "WE2"  = "41.762 N 83.330 W",
  "WE4"  = "41.827 N 83.193 W",
  "WE9"  = "41.718 N 83.424 W",
  "WE12" = "41.703 N 83.254 W",
  "SB2"  = "43.66667 N 83.80683 W",
  "SB14" = "43.73833 N 83.64083 W")

# The station an isolate name names, or NA when it names none (ESB332, EBC150).
station_of <- function(x) {
  num <- str_extract(x, "^[0-9]+")
  tag <- str_remove(str_extract(x, "^[0-9]+(WE|SB)"), "^[0-9]+")
  if_else(is.na(num) | is.na(tag), NA_character_, str_c(tag, as.integer(num)))
}

ONT_PRIMERS      <- "27F/1492R"
MISEQ_PRIMERS    <- "515F/806R (V4)"
BIOPROJECT       <- ""          # PRJNA…, once the BioProject exists

# ── The isolates ────────────────────────────────────────────────────────────
# A duplicate row is a second culture name for a strain that already has one:
# its reads belong to the SAME isolate, so they are kept and pointed at the
# carrier's BioSample rather than given one of their own. Dropping them would
# leave runs out of the submission; giving them their own BioSample would claim
# two isolates where there is one.
in_set <- collab_isolates[[SET]]
carrier <- collab_isolates |>
  filter(in_set) |>
  select(culture_name, isolate_name, site_label, sampling_month,
         collab_lake, traits, in_analysis)

dup_rows <- collab_isolates |>
  filter(!is.na(duplicate_of), duplicate_of %in% carrier$isolate_name) |>
  transmute(culture_name,
            isolate_name = duplicate_of,
            second_name_for = duplicate_of)

# culture_name -> the isolate (BioSample) it belongs to
culture_to_isolate <- bind_rows(
    carrier |> transmute(culture_name, isolate_name),
    dup_rows |> select(culture_name, isolate_name))

cat(sprintf("%s: %d isolates, %d culture names (%d of them second names)\n",
            SET, nrow(carrier), nrow(culture_to_isolate), nrow(dup_rows)))

# ── The runs ────────────────────────────────────────────────────────────────
# Nanopore and metagenome runs both live in the sample summary; MiSeq does not,
# because that run predates it and is keyed by fastq name instead.
sample_summary <- read_tsv("results/cyano_tree_with_savont/sample_cyano_summary.tsv",
                           show_col_types = FALSE) |>
  # "rerun_GB227_9" is GB227 sequenced again, not a culture called GB227_9.
  mutate(culture_name = if_else(
           str_starts(sample_id, "rerun_"),
           str_remove(str_remove(sample_id, "^rerun_"), "_[0-9]+$"),
           sample_id),
         is_rerun = str_starts(sample_id, "rerun_"))

orders <- read_csv("data/orders.csv", show_col_types = FALSE) |>
  transmute(run_id = Order, order_name = `Order Name`, order_type = Type,
            order_date = Date)

nanopore <- sample_summary |>
  filter(platform == "Nanopore") |>
  inner_join(culture_to_isolate, by = "culture_name") |>
  left_join(orders, by = "run_id") |>
  transmute(
    isolate_name, culture_name,
    library_ID   = sample_key,
    platform     = "OXFORD_NANOPORE",
    instrument_model = ONT_INSTRUMENT,
    library_strategy = "AMPLICON",
    library_source   = "GENOMIC",
    library_selection = "PCR",
    library_layout   = "single",
    # The two Plasmidsaurus products differ in who did the PCR, which is the
    # only part of the library prep we can state from our own records.
    design_description = str_c(
      "Near-full-length 16S rRNA gene amplicon (", ONT_PRIMERS, "), ",
      if_else(str_detect(coalesce(order_type, ""), "Extraction|Microbiome"),
              "extracted and amplified by Plasmidsaurus",
              "amplified in-house, sequenced by Plasmidsaurus"),
      "; run ", run_id,
      if_else(is_rerun, " (repeat of an earlier run)", "")),
    filetype = "fastq",
    file1 = str_c("data/plasmidsaurus/", sample_key, ".fastq"),
    file2 = NA_character_,
    n_cyano_reads)

# MiSeq: the plotting table is the only place our culture names and the fastq
# sample names meet.
miseq_map <- read_rds("data/miseq_cyano_plot_long.rds") |>
  distinct(culture_name = Name, fastq_sample = culture)

miseq_files <- read_tsv("data/doli_fastqs_wide.tsv", show_col_types = FALSE) |>
  select(fastq_sample = sample_name, fwd, rev)

miseq <- miseq_map |>
  inner_join(culture_to_isolate, by = "culture_name") |>
  left_join(miseq_files, by = "fastq_sample") |>
  transmute(
    isolate_name, culture_name,
    library_ID = str_c("MiSeq_", fastq_sample),
    platform   = "ILLUMINA",
    instrument_model = MISEQ_INSTRUMENT,
    library_strategy = "AMPLICON",
    library_source   = "GENOMIC",
    library_selection = "PCR",
    library_layout   = "paired",
    design_description = str_c("16S rRNA gene V4 amplicon (", MISEQ_PRIMERS,
                               "), 2x250 bp"),
    filetype = "fastq",
    file1 = fwd, file2 = rev,
    n_cyano_reads = NA_real_)

metagenome <- sample_summary |>
  filter(platform == "Metagenome") |>
  inner_join(culture_to_isolate, by = "culture_name") |>
  transmute(
    isolate_name, culture_name,
    library_ID = str_c("MG_", sample_key),
    platform   = "ILLUMINA",
    instrument_model = "Illumina NovaSeq 6000",
    library_strategy = "WGS",
    library_source   = "METAGENOMIC",
    library_selection = "RANDOM",
    library_layout   = "paired",
    design_description = "Shotgun metagenome of the culture",
    filetype = "fastq",
    file1 = str_c("data/metagenome_reads/", sample_id, "_R1.fastq.gz"),
    file2 = str_c("data/metagenome_reads/", sample_id, "_R2.fastq.gz"),
    n_cyano_reads)

runs <- bind_rows(
    nanopore   |> mutate(source = "nanopore",   include = TRUE),
    miseq      |> mutate(source = "miseq",      include = TRUE),
    metagenome |> mutate(source = "metagenome", include = WITH_MG)) |>
  left_join(carrier |> select(isolate_name, site_label, sampling_month),
            by = "isolate_name") |>
  mutate(title = str_c("16S rRNA gene amplicon of ", isolate_name),
         title = if_else(source == "metagenome",
                         str_c("Metagenome of ", isolate_name), title)) |>
  arrange(desc(include), isolate_name, library_ID)

# ── Near-empty runs ────────────────────────────────────────────────
# A few nanopore libraries came back with almost nothing -- one of them a single
# read -- and depositing those wastes a reader's time and invites an SRA
# validation complaint. So count the reads and drop anything under --min-reads,
# except where it is all an isolate has: an isolate missing from the submission
# is a worse outcome than a thin run, and the manuscript's sequence for such an
# isolate came from elsewhere anyway. Counted from the file rather than taken
# from a summary table, because this is the file being deposited.
read_count <- function(path) {
  vapply(path, function(f) {
    if (is.na(f) || !file.exists(f)) return(NA_integer_)
    cmd <- if (str_ends(f, "[.]gz")) "zcat" else "cat"
    n <- system2("bash", c("-c", shQuote(sprintf("%s %s | wc -l", cmd, shQuote(f)))),
                 stdout = TRUE)
    as.integer(as.numeric(n) / 4)
  }, integer(1), USE.NAMES = FALSE)
}

# Only the runs actually going in get counted: if_else() would evaluate both
# branches and so walk the multi-gigabyte metagenome files we are not depositing.
runs$reads <- NA_integer_
runs$reads[runs$include] <- read_count(runs$file1[runs$include])

runs <- runs |>
  group_by(isolate_name) |>
  mutate(thin     = include & !is.na(reads) & reads < MIN_READS,
         # protected when the isolate has no other run left to carry it
         only_run = thin & sum(include & !(include & !is.na(reads) & reads < MIN_READS)) == 0,
         include  = include & (!thin | only_run)) |>
  ungroup()

if (any(runs$thin)) {
  cat(sprintf("\nruns under %d reads: %d dropped, %d kept as an isolate's only run\n",
              MIN_READS, sum(runs$thin & !runs$only_run), sum(runs$only_run)))
  runs |>
    filter(thin) |>
    transmute(isolate_name, library_ID, reads,
              fate = if_else(only_run, "KEPT (only run)", "dropped")) |>
    arrange(reads) |>
    print(n = Inf)
}

# ── Do the files exist, and how big are they? ───────────────────────────────
files <- runs |>
  select(library_ID, isolate_name, include, source, file1, file2) |>
  pivot_longer(c(file1, file2), names_to = "read", values_to = "path") |>
  filter(!is.na(path)) |>
  mutate(exists = file.exists(path),
         bytes  = if_else(exists, file.size(path), NA_real_),
         # SRA takes a flat directory, so the uploaded name has to be unique on
         # its own. Every name here already is; gzipping the nanopore runs adds
         # the suffix the staging script will give them.
         upload_name = if_else(str_ends(path, "\\.fastq"),
                               str_c(basename(path), ".gz"), basename(path)))

stopifnot(!anyDuplicated(files$upload_name[files$include]),
          !anyDuplicated(runs$library_ID))

# SRA's run spreadsheet wants the file as it will be NAMED in the upload
# directory, not where it lives here, so the run table carries the staged names
# and file_manifest.tsv keeps the mapping back to the source path. Reading the
# names off the same table the staging script is written from is what keeps the
# two from disagreeing.
upload <- files |>
  select(library_ID, read, upload_name) |>
  pivot_wider(names_from = read, values_from = upload_name,
              names_prefix = "upload_")
if (!"upload_file2" %in% names(upload)) upload$upload_file2 <- NA_character_
runs <- runs |> left_join(upload, by = "library_ID")

# ── Write ───────────────────────────────────────────────────────────────────
# BioSample, 'Microbe' package. geo_loc_name is "USA: <state>, <site>", with
# the state from SITE_STATE above.
stopifnot(all(unique(carrier$site_label) %in% names(SITE_STATE)))
biosample <- carrier |>
  left_join(runs |> filter(include) |> count(isolate_name, name = "n_runs"),
            by = "isolate_name") |>
  transmute(
    sample_name = isolate_name,
    sample_title = str_c(isolate_name, ", cyanobacterial isolate from ",
                         site_label),
    organism = NA_character_,          # filled from the clade table below
    # strain only, never strain AND isolate: BioSample rejects a submission
    # whose organism, host, strain, isolate, isolation_source, or breed repeat
    # one another, and giving both the same culture name trips that check.
    # "strain" is the apter of the two for a maintained culture.
    strain   = isolate_name,
    # Mandatory in the Microbe package, and free text. These are maintained
    # cultures, not the water they came from, which isolation_source records.
    sample_type = "cell culture",
    collection_date = coalesce(sampling_month, "missing"),
    geo_loc_name = str_c("USA: ", SITE_STATE[site_label], ", ", site_label),
    isolation_source = str_c("lake water, ", site_label),
    lat_lon = coalesce(STATION_LATLON[station_of(isolate_name)], "missing"),
    collected_by = SITE_COLLECTOR[site_label],
    culture_collection = NA_character_,
    our_culture_name = culture_name,
    n_runs = coalesce(n_runs, 0L))

# The organism name is the clade label the SILVA figures print, so the
# submission and the manuscript call an isolate the same thing. A rank-capped
# label ("Nostocaceae (family)", "unclassified") names no species and no genus
# that NCBI would accept, so it falls back to the genus column, and anything
# with neither is left blank for a human to decide.
#
# These identifications rest on 16S alone. Carrying the species across keeps the
# submission and the figures consistent; --genus-only takes the conservative
# line and submits every one as "<Genus> sp." instead.
clade_short <- "results/plasmidsaurus/SILVA/culture_clade_membership.tsv"
clade_full  <- "results/plasmidsaurus/SILVA/culture_clade_membership_full.tsv"
if (file.exists(clade_short) && file.exists(clade_full)) {
  clades <- read_tsv(clade_short, show_col_types = FALSE) |>
    distinct(isolate_name, genus, genus_support) |>
    left_join(read_tsv(clade_full, show_col_types = FALSE) |>
                distinct(isolate_name, clade_taxa),
              by = "isolate_name")
  capped <- function(v) is.na(v) | str_detect(v, "\\(|unclassified")
  biosample <- biosample |>
    left_join(clades, by = c("sample_name" = "isolate_name")) |>
    mutate(clade_label_16S = clade_taxa,
           organism = case_when(
             !capped(clade_taxa) & !GENUS_ONLY ~ clade_taxa,
             # "<Genus> sp. <strain>", not a bare "<Genus> sp.": NCBI's
             # organism guidance asks for the strain in the name when the
             # species is unidentified, and a bare "Microcystis sp." beside a
             # strain field sends every row to a taxonomy consult. It claims no
             # more than the genus either way -- the strain is an identifier,
             # not an epithet -- and it gives each isolate its own taxonomy
             # node rather than 57 of them sharing one.
             !is.na(genus) ~ str_c(genus, " sp. ", sample_name),
             .default = NA_character_)) |>
    select(-clade_taxa)
} else {
  warning("no clade membership tables in results/plasmidsaurus/SILVA",
          " -- organism left blank; run culture_origin_stacked_silva first")
}

cat(sprintf("\nlat_lon from GLAMR station positions: %d of %d isolates (%s)\n",
            sum(biosample$lat_lon != "missing"), nrow(biosample),
            str_c(sort(unique(na.omit(station_of(biosample$sample_name)))),
                  collapse = ", ")))
stopifnot(!anyNA(biosample$collected_by))

write_tsv(biosample, file.path(OUT_DIR, "biosample_attributes.tsv"))

write_tsv(runs |>
            select(sample_name = isolate_name, library_ID, title,
                   library_strategy, library_source, library_selection,
                   library_layout, platform, instrument_model,
                   design_description, filetype,
                   filename = upload_file1, filename2 = upload_file2,
                   include, source, our_culture_name = culture_name) |>
            mutate(bioproject_accession = BIOPROJECT, .before = 1),
          file.path(OUT_DIR, "sra_metadata.tsv"))

write_tsv(files, file.path(OUT_DIR, "file_manifest.tsv"))

# ── Paste-ready copies ──────────────────────────────────────────────────────
# The two tables above carry columns we want for ourselves -- which run an
# isolate's sequence came from, how well the databases agreed on its genus,
# whether a run is in this submission at all. NCBI's templates take only their
# own columns, and silently ignoring or loudly rejecting ours is not something
# worth finding out at the portal, so these are the same rows cut down to the
# fields the BioSample 'Microbe' and SRA metadata sheets ask for, with the
# excluded runs dropped. Paste these; keep the full tables for the record.
#
# Written with na = "" so an empty cell arrives empty: readr's default would put
# the literal text "NA" into culture_collection, and into filename2 for every
# single-end run, and NCBI reads that as a value rather than as nothing.
write_tsv(biosample |>
            transmute(sample_name, sample_title,
                      bioproject_accession = BIOPROJECT,
                      organism, strain, sample_type, collection_date,
                      geo_loc_name, isolation_source, lat_lon,
                      collected_by, culture_collection),
          file.path(OUT_DIR, "biosample_attributes_upload.tsv"), na = "")

write_tsv(runs |>
            filter(include) |>
            transmute(bioproject_accession = BIOPROJECT,
                      biosample_accession = NA_character_,
                      sample_name = isolate_name, library_ID, title,
                      library_strategy, library_source, library_selection,
                      library_layout, platform, instrument_model,
                      design_description, filetype,
                      filename = upload_file1, filename2 = upload_file2),
          file.path(OUT_DIR, "sra_metadata_upload.tsv"), na = "")

# The staging script: one flat directory, nanopore runs gzipped on the way in.
# Written rather than run, because it copies tens of gigabytes and where that
# lands is a decision about the machine, not about the submission.
stage <- c(
  "#!/usr/bin/env bash",
  "# Stage the read files for the SRA upload into one flat directory.",
  "# Generated by code/sra_manifest.R -- re-generate rather than edit.",
  "set -euo pipefail",
  "STAGE=\"${1:?usage: stage_files.sh <staging-dir>}\"",
  "mkdir -p \"$STAGE\"",
  files |> filter(include, exists) |>
    mutate(cmd = if_else(str_ends(path, "\\.fastq"),
                         sprintf("gzip -c %s > \"$STAGE\"/%s", path, upload_name),
                         sprintf("cp -n %s \"$STAGE\"/%s", path, upload_name))) |>
    pull(cmd))
writeLines(stage, file.path(OUT_DIR, "stage_files.sh"))
Sys.chmod(file.path(OUT_DIR, "stage_files.sh"), "0755")

# ── Report ──────────────────────────────────────────────────────────────────
cat("\n=== organism names ===\n")
# Grouped by the name without the strain, since under --genus-only every row is
# its own organism and a per-row tally says nothing.
biosample |>
  count(taxon = str_remove(organism, str_c(" ", sample_name, "$")), sort = TRUE) |>
  print(n = Inf)
if ("organism" %in% names(biosample) && any(is.na(biosample$organism))) {
  cat("BLANK ORGANISM (fill by hand): ",
      str_c(biosample$sample_name[is.na(biosample$organism)], collapse = ", "),
      "\n")
}

cat("\n=== runs ===\n")
runs |> count(source, include) |> print(n = Inf)

cat("\n=== isolates covered, by platform ===\n")
runs |> filter(include) |> distinct(isolate_name, source) |>
  count(source) |> print(n = Inf)
cat(sprintf("isolates with at least one included run: %d of %d\n",
            n_distinct(runs$isolate_name[runs$include]), nrow(carrier)))

missing_iso <- setdiff(carrier$isolate_name, runs$isolate_name[runs$include])
if (length(missing_iso)) {
  cat("ISOLATES WITH NOTHING TO SUBMIT: ",
      str_c(missing_iso, collapse = ", "), "\n")
}

missing_files <- files |> filter(include, !exists)
if (nrow(missing_files)) {
  cat(sprintf("\nMISSING FILES: %d\n", nrow(missing_files)))
  missing_files |> select(library_ID, path) |> print(n = Inf)
}

cat(sprintf("\ntotal size of included files: %.1f GB (%d files)\n",
            sum(files$bytes[files$include], na.rm = TRUE) / 1e9,
            sum(files$include & files$exists)))

# The caveat that decides whether the metagenomes can really be left out: an
# isolate whose manuscript sequence came from its metagenome has amplicon reads
# in the submission that are NOT the reads the published sequence rests on.
layout_file <- "results/plasmidsaurus/SILVA/culture_stacked_layout.tsv"
if (file.exists(layout_file)) {
  mg_backed <- read_tsv(layout_file, show_col_types = FALSE) |>
    filter(isolate_name %in% carrier$isolate_name,
           str_starts(method_short, "MG")) |>
    distinct(isolate_name) |> pull(isolate_name)
  if (length(mg_backed) && !WITH_MG) {
    cat(sprintf("\nNOTE: %d isolate(s) take their manuscript 16S sequence from a metagenome,\n",
                length(mg_backed)))
    cat("which --metagenomes would be needed to deposit:\n  ",
        str_c(mg_backed, collapse = ", "), "\n")
    amp <- runs |> filter(include, source != "metagenome") |>
      distinct(isolate_name) |> pull(isolate_name)
    cat(sprintf("  of these, %d also have amplicon reads in this submission.\n",
                sum(mg_backed %in% amp)))
  }
}

cat(sprintf(paste0("\nwrote %s/{biosample_attributes,sra_metadata,file_manifest}.tsv,\n",
                   "  the two *_upload.tsv twins to paste into the portal, and stage_files.sh\n"),
            OUT_DIR))
