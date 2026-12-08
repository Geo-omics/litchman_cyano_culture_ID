# Choose a usable SSU sequence, from a newer GTDB release, for the collaborator's
# species groups that have no entry in the r207 database.
#
# This exists because the obvious version of the job is wrong. GTDB assigns a
# genome to a species from its bac120 marker genes, but the SSU sequences shipped
# for that genome are whatever was found on its contigs -- and in a MAG that can
# belong to something else entirely. Taking "the SSU labelled Dolichospermum
# sp001672075" at face value would have put a *Fonsibacter* 16S (100% identity to
# Fonsibacter, a freshwater alphaproteobacterium) into the tree as a
# cyanobacterium, and the sp046070105 representative genome's SSU is a
# *Mycobacterium* sequence.
#
# So every candidate is classified against the curated r207 database first, and
# only those that come back as the expected genus, at full length, are eligible.
# Run by rule augment_group_refs in the Snakefile.
# Reads  : candidates.tsv, candidates.fasta (rule carol_group_candidates)
#          candidate_hits.tsv  (rule classify_carol_group_candidates)
#          our consensus sequences, for groups GTDB cannot supply at all
# Writes : extra_refs.tsv      (group -> chosen sequence, with provenance)
#          extra_refs.fasta    (those sequences, re-headered in the r207 style)
#          candidate_verdicts.tsv (every candidate, and why it was kept or not)

library(tidyverse)

# Project root: the Snakemake working directory when run from the workflow,
# or the enclosing git/RStudio project when sourced interactively.
proj <- here::here()
setwd(proj)

out_dir  <- "results/carol_group_tree"
MIN_LEN  <- 1200   # a tip in this tree should be near-full-length 16S

missing <- read_tsv(file.path(out_dir, "missing_species.tsv"), show_col_types = FALSE)
if (nrow(missing) == 0) {
  # Nothing to add, but Snakemake still expects every declared output, and
  # culture_origin_stacked.R selects columns from extra_refs.tsv by name.
  write_tsv(tibble(group_species_final = character(), ref = character(),
                   cand_id = character(), seq_len = integer(), ident = double(),
                   hit_genus = character(), source_file = character(),
                   match_type = character()),
            file.path(out_dir, "extra_refs.tsv"))
  write_lines(character(), file.path(out_dir, "extra_refs.fasta"))
  write_tsv(tibble(), file.path(out_dir, "candidate_verdicts.tsv"))
  quit(save = "no")
}

# Candidate headers carry the species they were pulled for and their length.
cand <- read_tsv(file.path(out_dir, "candidates.tsv"), show_col_types = FALSE)

# vsearch writes an empty file when no candidate clears 70%, and read_tsv on an
# empty file returns no columns at all, so that case is built explicitly.
hits_file <- file.path(out_dir, "candidate_hits.tsv")
hits_raw <- if (file.size(hits_file) > 0) {
  read_tsv(hits_file, col_names = FALSE, show_col_types = FALSE) |>
    select(cand_id = X1, hit = X2, ident = X3, alnlen = X4)
} else {
  tibble(cand_id = character(), hit = character(), ident = double(), alnlen = double())
}

hits <- hits_raw |>
  group_by(cand_id) |>
  slice_max(ident, n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(hit_genus = str_split_i(str_remove(hit, "\\([^)]+\\)$"), ";", 6))

scored <- cand |>
  left_join(hits, by = "cand_id") |>
  mutate(
    verdict = case_when(
      is.na(hit_genus)              ~ "no hit in r207 at 70% -- not 16S, or nothing close",
      hit_genus != expected_genus   ~ str_c("contaminant: best hit is ", hit_genus),
      seq_len < MIN_LEN             ~ str_c("too short (", seq_len, " bp)"),
      .default                      = "usable"
    ))

write_tsv(scored, file.path(out_dir, "candidate_verdicts.tsv"))

cat(sprintf("\n%d candidate SSU sequences for %d species with no r207 entry\n",
            nrow(scored), n_distinct(scored$group_species_final)))
scored |> count(group_species_final, verdict) |>
  pwalk(\(group_species_final, verdict, n)
        cat(sprintf("  %-30s %3d  %s\n", group_species_final, n, verdict)))

# Longest usable sequence per species. Length rather than identity: identity to a
# DIFFERENT species is not a quality measure, and the members of a species
# cluster agree with each other anyway.
chosen <- scored |>
  filter(verdict == "usable") |>
  group_by(group_species_final) |>
  slice_max(seq_len, n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(
    accession = str_replace_all(str_remove(str_extract(cand_id, "^[^~]+"), "\\.$"),
                                "\\.", "_"),
    # Re-headered into the r207 convention so everything downstream -- iqtree_label,
    # the genus parser, the tip labels -- works unchanged. The phylum is renamed
    # back to r207's "Cyanobacteria" (r232 calls it Cyanobacteriota); same taxon,
    # different release spelling. True provenance is kept in this table.
    ref = str_c("Bacteria;Cyanobacteria;Cyanobacteriia;Cyanobacteriales;",
                "Nostocaceae;", expected_genus, ";", group_species_final,
                "(", accession, ")"),
    match_type = "verified SSU from a later GTDB release")

cat(sprintf("\nverified GTDB additions: %d\n", nrow(chosen)))
chosen |> pwalk(\(...) {
  r <- list(...)
  cat(sprintf("  %-30s <- %s (%d bp, %.1f%% to nearest r207 %s)\n",
              r$group_species_final, r$cand_id, r$seq_len, r$ident, r$hit_genus))
})

# ── Last resort: one of our own sequences ───────────────────────────────────
# A species can be real and still have no usable 16S anywhere in GTDB -- its
# representative genome may simply carry no clean SSU contig, which is exactly
# the case for Dolichospermum sp001672075 (both sequences GTDB ships under that
# name are contaminants). Rather than drop the group and its cultures off the
# figure, the column is anchored on the variant-called consensus of one of the
# cultures the collaborator assigned to it -- the deepest-sequenced one.
#
# This is circular for that one culture, which then sits on its own sequence by
# construction, and the accession slot in the tip label says so. It is recorded
# as its own match_type and reported in the figure legend rather than being
# quietly mixed in with the database references.
read_fasta <- function(path) {
  ln <- readLines(path, warn = FALSE)
  ln <- ln[nzchar(ln)]
  if (!length(ln)) return(tibble(name = character(), seq = character()))
  i <- cumsum(str_starts(ln, ">"))
  tibble(line = ln, rec = i) |>
    group_by(rec) |>
    summarise(name = str_remove(first(line), "^>"),
              seq  = str_c(line[-1], collapse = ""), .groups = "drop") |>
    select(name, seq)
}

still <- setdiff(missing$group_species_final, chosen$group_species_final)

own <- tibble()
if (length(still)) {
  source("code/culture_metadata.R")

  their <- read_csv(trait_table_file, show_col_types = FALSE) |>
    filter(group_species_final %in% still) |>
    select(group_species_final, unified_isolate_id, isolate_id_canonical,
           jinny_sample_name) |>
    pivot_longer(-group_species_final, values_to = "id") |>
    filter(!is.na(id)) |>
    transmute(key = apply_culture_alias(normalise_culture(id)), group_species_final) |>
    distinct(key, .keep_all = TRUE)

  consensus <- c(Sys.glob("data/cyano_consensus_mg/*/*_consensus.fasta"),
                 Sys.glob("data/cyano_consensus/*/*_consensus.fasta")) |>
    keep(\(f) file.size(f) > 0) |>
    map_dfr(read_fasta) |>
    mutate(culture = str_remove(str_extract(name, "^[^_]+(?=__)|^MG_[^_]+(?=__)"),
                                "^MG_"),
           culture = coalesce(culture, str_extract(name, "^[^_]+")),
           reads   = as.integer(str_extract(name, "(?<=__reads)[0-9]+")),
           key     = normalise_culture(culture)) |>
    filter(!is.na(reads))

  own <- their |>
    inner_join(consensus, by = "key") |>
    group_by(group_species_final) |>
    slice_max(reads, n = 1, with_ties = FALSE) |>
    ungroup() |>
    mutate(expected_genus = str_split_i(group_species_final, "_", 1),
           ref = str_c("Bacteria;Cyanobacteria;Cyanobacteriia;Cyanobacteriales;",
                       "Nostocaceae;", expected_genus, ";", group_species_final,
                       "(", culture, "_consensus)"),
           cand_id = name, seq_len = str_length(seq), ident = NA_real_,
           hit_genus = NA_character_, source_file = "our variant-called consensus",
           match_type = "our own consensus (no verified SSU in GTDB)")

  if (nrow(own)) {
    cat(sprintf("\nanchored on our own sequence: %d\n", nrow(own)))
    own |> pwalk(\(...) {
      r <- list(...)
      cat(sprintf("  %-30s <- %s consensus (%d bp, %s reads)\n",
                  r$group_species_final, r$culture, r$seq_len, r$reads))
    })
  }
}

extra <- bind_rows(
  chosen |> select(group_species_final, ref, cand_id, seq_len, ident, hit_genus,
                   source_file, match_type),
  own    |> select(group_species_final, ref, cand_id, seq_len, ident, hit_genus,
                   source_file, match_type))

write_tsv(extra, file.path(out_dir, "extra_refs.tsv"))

# Emitted as a fasta directly, so the build script only has to concatenate it.
cand_seqs <- read_fasta(file.path(out_dir, "candidates.fasta"))
fa <- bind_rows(
  chosen |> left_join(cand_seqs, by = c("cand_id" = "name")) |>
    select(ref, seq),
  own |> select(ref, seq))
write_lines(str_c(">", fa$ref, "\n", fa$seq), file.path(out_dir, "extra_refs.fasta"))

unresolved <- setdiff(still, own$group_species_final)
if (length(unresolved)) {
  cat("\nstill unplaceable (no GTDB SSU and no sequence of our own):\n")
  walk(unresolved, \(x) cat("  -", x, "\n"))
}
