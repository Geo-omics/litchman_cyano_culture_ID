# Shared culture metadata helpers.
#
# Lifted out of process_plasmidsaurus_seqs.Rmd so the savont-era figure scripts
# assign lakes and traits exactly the way the mapping-only figures did.

library(tidyverse)

# ── Run configuration ────────────────────────────────────────────────────────
# Defaults reproduce the GTDB figures exactly, so every script that runs without
# arguments behaves as it always has. culture_origin_stacked.R sets these from
# its CLI before sourcing the chain, which is how the SILVA-labelled variants in
# results/plasmidsaurus/SILVA are produced.
if (!exists("TAXONOMY_SOURCE")) TAXONOMY_SOURCE <- "gtdb"   # "gtdb" | "silva" | "both"
if (!exists("FIG_DIR"))         FIG_DIR         <- "results/plasmidsaurus"
if (!exists("LAYOUT_TSV"))      LAYOUT_TSV      <- "results/cyano_tree_with_miseq/culture_stacked_layout.tsv"
if (!exists("PLACEMENTS_TSV"))  PLACEMENTS_TSV  <- "results/carol_group_tree/culture_placements_by_their_group.tsv"
# "both" puts every database's name on the same column, one tagged line each,
# so they can be read off one figure. The set travels through the pipeline as a
# single string joined by DUAL_SEP, because the label is also the column key and
# has to survive str_squish and the factor levels; it is split into lines only
# when a label is drawn, so the sentinel itself is never rendered.
#
# DUAL_TAGS fixes both the order the names are joined in and the letter each is
# drawn with, and everything downstream reads the order from here rather than
# assuming it, so adding a fourth database is a matter of extending this vector
# and the join in cyano_sequence_assignments.R.
DUAL_SEP    <- " \u00B6 "
DUAL_TAGS   <- c(S = "silva", G = "gtdb", C = "cyanoseq")
DUAL_LABELS <- TAXONOMY_SOURCE == "both"

# SILVA, then GTDB, then CyanoSeq, each tagged: the lines are all names of the
# same thing, so without a tag there is nothing to say which database produced
# which.
#
# CyanoSeq's line is always "sp.", because CyanoSeq assigns no species at all.
# That is worth a line rather than worth hiding: where it shares the genus
# heading it is a third database confirming the genus, and where it does not,
# the disagreement is the interesting thing on the column.
#
# A column is only ~0.45 in wide and the labels are rotated, so their length is
# what limits how large they can be drawn. Each name is therefore broken after
# the genus, which takes the longest line from ~29 characters to ~17 and leaves
# room to draw the whole block half again as large in the same headroom. Where
# the two databases agree on the genus it is printed once, above both epithets:
# shorter again, and it makes a genus-level disagreement -- the one thing in
# these labels worth spotting from across the page -- visible as a block with no
# shared heading.
#
#   agreeing            disagreeing
#   Dolichospermum      S: Cuspidothrix
#   S: lemmermannii        issatschenkoi
#   G: sp003127705      G: Sphaerospermopsis
#   C: sp.                 sp.
#                       C: Cuspidothrix
#                          sp.
#
# Genus and epithet are split on the first space, except after "Candidatus",
# where the genus is two words.
split_name <- function(v) {
  gen  <- if_else(str_detect(v, "^Candidatus \\S+"), word(v, 1, 2), word(v, 1))
  gen  <- coalesce(gen, v)
  rest <- str_squish(str_sub(v, str_length(gen) + 1))
  cbind(gen, coalesce(rest, ""))
}

dual_render <- function(x) {
  if (!DUAL_LABELS) return(x)
  n <- length(DUAL_TAGS)
  p <- str_split_fixed(x, fixed(DUAL_SEP), n)
  w <- map(seq_len(n), \(i) split_name(p[, i]))
  gen <- do.call(cbind, map(w, \(m) m[, 1]))
  eps <- do.call(cbind, map(w, \(m) m[, 2]))
  # A one-word name ("unclassified") has no epithet line to indent.
  side <- function(tag, m) if_else(m[, 2] == "", str_c(tag, ": ", m[, 1]),
                                   str_c(tag, ": ", m[, 1], "\n   ", m[, 2]))
  # Shared heading only when every database agrees on the genus and every one
  # of them has an epithet to put under it; otherwise each name is drawn whole
  # against its own tag, which is what makes a disagreement visible as a block
  # with no shared heading.
  shared <- reduce(seq_len(n),
                   \(acc, i) str_c(acc, "\n", names(DUAL_TAGS)[i], ": ", eps[, i]),
                   .init = gen[, 1])
  apart  <- reduce(seq_len(n)[-1],
                   \(acc, i) str_c(acc, "\n", side(names(DUAL_TAGS)[i], w[[i]])),
                   .init = side(names(DUAL_TAGS)[1], w[[1]]))
  agree  <- apply(gen, 1, \(v) length(unique(v)) == 1) &
            apply(eps, 1, \(v) all(v != ""))
  case_when(p[, 2] == "" ~ x, agree ~ shared, .default = apart)
}

# Column labels are drawn larger when they carry two names: the break after the
# genus above makes the room, and at 1.35 two stacked lines of rotated text are
# hard to read. Unchanged for a single name, so the GTDB and SILVA figure sets
# are untouched.
# Rotated labels stack their lines across the column, so the number of lines is
# what a column's 0.45 in of width has to hold -- not the length of the names.
# Two databases need at most four lines and fit at 2.1; three need six where
# they disagree, which at 2.1 runs into the neighbouring column, so the
# three-name figures are drawn a little smaller and a little tighter.
TRIPLE_LABELS    <- DUAL_LABELS && length(DUAL_TAGS) > 2
LABEL_SIZE       <- if (TRIPLE_LABELS) 1.9 else if (DUAL_LABELS) 2.1 else 1.35
LABEL_LINEHEIGHT <- if (TRIPLE_LABELS) 0.88 else if (DUAL_LABELS) 1.0 else 1.2

# One tile row, in inches, as save_stacked sizes the canvas.
TILE_ROW_IN <- 0.42

# Headroom above the tiles for the rotated labels and the chip rows, in tile
# rows. A third database costs width rather than height: the labels are
# rotated, so its extra lines stack across the column and the height they need
# is still whatever the longest single line is. This was briefly set to 5.0 on
# the assumption that it grew with the databases, which left well over an inch
# of blank between the tree and the column labels.
#
# 2.6 is measured rather than derived -- it leaves ~0.2 in above the longest
# label on the three-name clade figure, which is the tightest case -- because a
# derivation from the label length in characters overestimated badly, the
# rendered advance width being far below the usual half-em for this face.
LABEL_HEADROOM <- 2.6

# The clade id drawn at each tree tip. Two columns can carry the same taxon
# name -- the same species resolved into separate ~99% clades -- and then the id
# is the only thing that says which branch and which column is meant, so it is
# drawn large enough to read rather than as a hint.
TIP_ID_SIZE <- 2.2

# The id a column carries in the figures, taken from the bracket the label ends
# with: the clade id on the clade figures ("c58: 7 seqs" -> "58"), the cluster id
# on the per-sequence ones ("c12" -> "12"), and a short hash for a MiSeq ASV tip,
# which has no numeric id. It is what joins a figure column to a row of the
# taxonomy table.
tip_tag <- function(label) {
  key <- str_extract(label, "\\[([^]]+)\\]$", group = 1)
  # Any single lower-case letter: the cut letters are a (~99%) through d
  # (~90%), and a per-sequence cluster key is still "c<id>".
  num <- str_extract(key, "^[a-z](\\d+)", group = 1)
  if_else(!is.na(num), num,
          str_replace(key, "^MiSeq ([0-9a-f]{4}).*$", "M\\1"))
}

# The genus a column is coloured, legended, and reported by: SILVA's, which is
# the genus of record for these figures. Under the three-name labels it is named
# explicitly rather than read off word 1 of the joined string -- that is SILVA's
# only because SILVA happens to come first in DUAL_TAGS, and would silently
# become another database's if the order ever changed.
genus_word <- function(x) {
  if (!DUAL_LABELS) return(word(x, 1))
  i <- match("silva", DUAL_TAGS)
  word(str_split_fixed(x, fixed(DUAL_SEP), length(DUAL_TAGS))[, i], 1)
}

# The commonest value, alphabetical on a dead heat so the result does not depend
# on row order.
plurality <- function(x) {
  tb <- sort(table(x), decreasing = TRUE)
  sort(names(tb)[tb == tb[[1]]])[1]
}

# Clade naming. Both label sets use plurality -- the commonest member taxon
# wins, however thin its lead -- so the two differ only in the database behind
# them. "majority" (a strict majority, falling back to the shared genus) stays
# available through --clade-rule; see clade_consensus_label below.
if (!exists("CLADE_RULE"))      CLADE_RULE      <- "plurality"

# Cultures with measured trait data, from Carol's unified isolate table.
#
# Matching is on a normalised key (upper-cased, leading zeros dropped) tried
# against all three id columns, because the table spells the same isolate
# several ways -- "1VIC73" in unified_isolate_id and "01VIC73" in
# jinny_sample_name, for instance.
#
# AVITI rows are NOT excluded here. That column records who sequenced the
# isolate, not whether we hold data for it: an AVITI isolate that matches one of
# our cultures is one we sequenced ourselves as well, and its trait measurement
# stands regardless. The AVITI-only isolates simply match nothing on our side and
# drop out on their own.
trait_table_file <- "data/202608_carol_unified_isolate_grouping_table.csv"

normalise_culture <- function(x) toupper(str_remove(str_squish(x), "^0+"))

# Table ids that differ from ours by more than leading zeros and case. Keys on
# both sides are already normalised. 02E188 in the table is EO2188 here
# (confirmed with the data owner); the characters are transposed and nothing
# else in our data comes close.
#
# One source of truth: every join from the collaborator's table to our culture
# names must go through this, or the alias is honoured in some figures and not
# others. It used to be applied only when deciding whether a culture had traits,
# which left EO2188 trait-measured but with no group_species_final call, and so
# silently absent from the group-based figure.
culture_aliases <- c("2E188" = "EO2188")

apply_culture_alias <- function(key) {
  dplyr::coalesce(unname(culture_aliases[key]), key)
}

# ── One strain, sequenced under two names ────────────────────────────────────
# Where the same strain was sequenced under two of our culture names, only one
# name's data represents it; the other is set aside at every point a culture
# name enters the analysis (rep_samples, the MiSeq tables, the metagenome purity
# table), so the strain draws one tile, not two. `use` is chosen on evidence,
# which can override the usual metagenome > nanopore > MiSeq precedence.
#
# EO8 / EO08 -- one row in the collaborator's table (unified EO8, jinny EO08);
# confirmed the same strain by the data owner. The two placed DIFFERENTLY: the
# EO08 metagenome consensus on D. sp014697585, the EO8 MiSeq dominant ASV on
# D. planctonicum. EO8's evidence is better. Its three V4 ASVs (planctonicum-like
# 52%, circinale-like 28% + 20%, 96% identical to each other) co-occur at stable
# ratios in 11 other cultures and never apart -- one genome carrying two
# divergent rRNA operon types, resolved directly. EO08's short reads from those
# operons split across four near-identical Dolichospermum references, so only
# 5-17 uniquely mapped reads informed its variant calls and the consensus stays
# close to the sp014697585 reference it was seeded from.
same_strain <- tibble::tribble(
  ~use,  ~set_aside,
  "EO8", "EO08"
)
set_aside_cultures <- same_strain$set_aside

drop_set_aside <- function(df) {
  dplyr::filter(df, !normalise_culture(culture_name) %in%
                      normalise_culture(set_aside_cultures))
}

# ── The collaborator's isolate table: names, trait sets, site labels ────────
# Sent 2026-11-11, keyed on OUR culture_name, and authoritative for everything
# it carries. It supersedes the normalised, three-column matching against
# trait_table_file above, which is what produced the mismatches it corrects:
# the old `traits` flag conflated the two manuscripts' isolate sets, and no
# earlier table gave the collaborator's own name for each isolate.
#
#   isolate_name     the name used in the trait data and the manuscript. 26 of
#                    278 differ from ours, mostly by a leading zero, but EO2188
#                    -> EO02188 and SS227 -> SS277 are not reconstructable by
#                    any rule, which is why this column has to be read rather
#                    than derived.
#   traits           Great Lakes isolates with trait data (85)
#   in_analysis      this manuscript's figure set (82) = traits minus the three
#                    cultures our purity column calls "multiple genera"
#   traits_ch2       the same for Chapter 2, Lake Victoria included (105)
#   in_analysis_ch2  Chapter 2's figure set (102)
#   duplicate_of     the row that carries the flags, where one strain was
#                    sequenced under two of our names; NA otherwise
#   site_label       the site name for every figure (see SITE_LEVELS)
#
# The four flags are strictly nested: in_analysis < traits < traits_ch2 and
# in_analysis < in_analysis_ch2 < traits_ch2, verified on load below.
collab_isolate_file <- "data/202611_collab_isolate_names_traits.csv"
collab_dates_file   <- "data/202611_collab_isolate_sampling_dates.csv"

# Their culture_name is our culture_name, so this join is EXACT -- deliberately
# not through normalise_culture(), which drops leading zeros and so maps both
# 06VIC51 and 6VIC51, two separate rows of our table, onto one key. One name
# needed a correction: their table writes 12WE253 for our 12WE-253.
collab_culture_aliases <- c("12WE253" = "12WE-253")

collab_isolates <- local({
  d <- readr::read_csv(collab_isolate_file, show_col_types = FALSE) |>
    dplyr::mutate(culture_name = dplyr::coalesce(
                    unname(collab_culture_aliases[culture_name]), culture_name))

  stopifnot(!anyDuplicated(d$culture_name),
            all(d$in_analysis     <= d$traits),
            all(d$traits          <= d$traits_ch2),
            all(d$in_analysis     <= d$in_analysis_ch2),
            all(d$in_analysis_ch2 <= d$traits_ch2))

  # Sampling month, joined on THEIR name because that is what the dates file is
  # keyed on. Its 105 isolates are exactly the traits_ch2 set.
  dates <- readr::read_csv(collab_dates_file, show_col_types = FALSE) |>
    dplyr::filter(!is.na(isolate.id)) |>
    dplyr::transmute(isolate_name = isolate.id, sampling_month)
  stopifnot(setequal(dates$isolate_name, d$isolate_name[d$traits_ch2]))

  d |>
    dplyr::left_join(dates, by = "isolate_name") |>
    dplyr::select(culture_name, isolate_name, traits, in_analysis, traits_ch2,
                  in_analysis_ch2, duplicate_of, site_label, sampling_month,
                  collab_lake = lake)
})

# Site labels, harmonised at Reviewer 2's request so every name is at the same
# level -- a bay or a basin, not a lake for some sites and a bay for others.
# The order is the collaborator's, with Lake Victoria (Chapter 2 only) last.
SITE_LEVELS <- c("Saginaw Bay", "Mawikwe/Siskiwit Bays", "Sandusky Bay",
                 "Green Bay", "Western Lake Erie basin", "Lake Victoria")

# Same hues as lake_colors below, re-keyed to the site labels, so the change of
# wording does not also change any figure's colours.
site_colors <- c("Saginaw Bay"             = "#469C76",
                 "Mawikwe/Siskiwit Bays"   = "#3070AD",   # Lake Superior
                 "Sandusky Bay"            = "#C17DA5",
                 "Green Bay"               = "#C66526",   # Lake Michigan
                 "Western Lake Erie basin" = "#DCA237",   # western Lake Erie
                 "Lake Victoria"           = "#8854ab",
                 "Other"                   = "grey70")

# Our lake names, for the cultures the collaborator's table does not cover, so
# an unlisted culture still gets a site label rather than dropping out.
site_from_lake <- c("Saginaw Bay"   = "Saginaw Bay",
                    "Lake Superior" = "Mawikwe/Siskiwit Bays",
                    "Sandusky Bay"  = "Sandusky Bay",
                    "Lake Michigan" = "Green Bay",
                    "Lake Erie"     = "Western Lake Erie basin",
                    "Lake Victoria" = "Lake Victoria",
                    "Other"         = "Other")

# Lookups keyed on the exact culture name. A culture the table does not list
# returns NA, which each caller handles explicitly rather than silently.
collab_col <- function(culture_name, col) {
  unname(setNames(collab_isolates[[col]], collab_isolates$culture_name)[culture_name])
}

# The collaborator's name for each isolate, falling back to ours where she has
# none. This is what every figure tile and every table sent out should carry.
isolate_name_of <- function(culture_name) {
  dplyr::coalesce(collab_col(culture_name, "isolate_name"), culture_name)
}

site_label_of <- function(culture_name) {
  lab <- dplyr::coalesce(collab_col(culture_name, "site_label"),
                         unname(site_from_lake[assign_lake(culture_name)]),
                         "Other")
  factor(lab, levels = c(SITE_LEVELS, "Other"))
}

sampling_month_of <- function(culture_name) collab_col(culture_name, "sampling_month")
duplicate_of_     <- function(culture_name) collab_col(culture_name, "duplicate_of")

# Each flag as its own predicate, FALSE where the table says nothing. They are
# named for the collaborator's columns so a figure's filter says which of her
# four isolate sets it is drawing, and nothing has to remember what a bare
# "traits" meant.
trait_flag <- function(culture_name, which) {
  tidyr::replace_na(collab_col(culture_name, which), FALSE)
}

# "Has trait data at all", the union across both manuscripts, which is what the
# bold tile names and the within-stack ordering mark. Chapter 2's set is the
# union, since the Great Lakes set is nested inside it.
has_traits <- function(culture_name) trait_flag(culture_name, "traits_ch2")

# Every culture-level column the collaborator's table supplies, added in one
# place so the nanopore and MiSeq placement paths cannot drift apart.
#
# `tile_name` is what a figure tile is labelled with: her name for the isolate,
# except on the second row of a duplicated pair, where her name is on the other
# row and ours is the only thing that tells the two sequencing records apart.
add_collab_columns <- function(d) {
  d |>
    dplyr::mutate(
      isolate_name    = isolate_name_of(culture_name),
      duplicate_of    = duplicate_of_(culture_name),
      tile_name       = dplyr::if_else(is.na(duplicate_of), isolate_name,
                                       culture_name),
      site_label      = site_label_of(culture_name),
      sampling_month  = sampling_month_of(culture_name),
      lake            = assign_lake(culture_name),
      traits          = trait_flag(culture_name, "traits"),
      in_analysis     = trait_flag(culture_name, "in_analysis"),
      traits_ch2      = trait_flag(culture_name, "traits_ch2"),
      in_analysis_ch2 = trait_flag(culture_name, "in_analysis_ch2"),
      # "Measured at all", the union of the two manuscripts' sets. This is what
      # the bold tile names and the within-stack ordering mark; which isolates a
      # given figure DRAWS is one of the four flags above.
      traits_any      = traits_ch2)
}

# Named, not positional: scale_fill_manual matches an unnamed vector to whatever
# levels are present, so a figure that drops one lake (e.g. Lake Victoria) shifts
# every colour after it and Saginaw Bay turns up purple. Naming pins each lake to
# its colour no matter which subset a figure shows.
# Supplied palette (RGB 0-1 converted to hex). Category names are ours; the
# sampling site each corresponds to is noted where the two differ -- "Lake
# Michigan" here is the Green Bay (GB) isolates and "Lake Erie" the western
# basin (WE) isolates. Lake Victoria keeps its original purple by request.
#
# Named rather than positional: scale_fill_manual matches an unnamed vector to
# whatever levels are present, so a figure that drops a lake shifts every colour
# after it. Naming pins each site to its colour in every subset.
lake_colors <- c("Lake Erie"     = "#DCA237",   # western Lake Erie (WE)
                 "Lake Michigan" = "#C66526",   # Green Bay (GB)
                 "Lake Superior" = "#3070AD",
                 "Lake Victoria" = "#8854ab",
                 "Saginaw Bay"   = "#469C76",
                 "Sandusky Bay"  = "#C17DA5",
                 "Other"         = "grey70")

# Recorded provenance, for the cultures the collaborator's table covers. This is
# metadata, not inference, so it wins over the name-based rules below wherever
# both have an answer.
#
# It exists because the name rules are substring matches in a fixed order, and
# two prefixes can collide: KSM37 contains "SM", so it matched the Lake Superior
# branch before the "VIC|K" branch was ever reached, and a Lake Victoria isolate
# was drawn as Lake Superior in 38 figures -- including one that excludes Lake
# Victoria by design. Checked against all 109 cultures carrying a `source`
# value; KSM37 was the only disagreement, but the next name collision would be
# just as silent.
lake_from_source <- local({
  d <- readr::read_csv(trait_table_file, show_col_types = FALSE)
  waterbody <- c(WESTERN  = "Lake Erie",     GREENBAY = "Lake Michigan",
                 SUPERIOR = "Lake Superior", VICTORIA = "Lake Victoria",
                 SAGINAW  = "Saginaw Bay",   SANDUSKY = "Sandusky Bay")
  d |>
    dplyr::filter(!is.na(source)) |>
    dplyr::select(source, unified_isolate_id, isolate_id_canonical,
                  jinny_sample_name) |>
    tidyr::pivot_longer(-source, values_to = "id") |>
    dplyr::filter(!is.na(id)) |>
    dplyr::transmute(key = apply_culture_alias(normalise_culture(id)),
                     lake = unname(waterbody[source])) |>
    dplyr::filter(!is.na(lake)) |>
    dplyr::distinct(key, .keep_all = TRUE) |>
    (\(x) setNames(x$lake, x$key))()
})

# Source waterbody: recorded provenance where we have it, otherwise inferred
# from the culture-name prefix.
assign_lake <- function(culture_name) {
  inferred <- case_when(
    str_detect(culture_name, "O4E373")        ~ "Lake Erie",
    str_detect(culture_name, "WE")            ~ "Lake Erie",
    str_detect(culture_name, "SB")            ~ "Saginaw Bay",
    str_detect(culture_name, "SS|SM")         ~ "Lake Superior",
    str_detect(culture_name, "GB")            ~ "Lake Michigan",
    str_detect(culture_name, "EO|EB|EXX")     ~ "Sandusky Bay",
    str_detect(culture_name, "VIC|K")         ~ "Lake Victoria",
    .default = "Other"
  )
  recorded <- unname(lake_from_source[apply_culture_alias(normalise_culture(culture_name))])
  # The 2026-11 table is keyed on our exact names and covers all 278 cultures,
  # so it wins over both the older table and the name rules. Defined above
  # assign_lake(), and read here rather than there, because site_label_of()
  # falls back to assign_lake() for a culture the table does not list.
  collab <- unname(setNames(collab_isolates$collab_lake,
                            collab_isolates$culture_name)[culture_name])
  dplyr::coalesce(collab, recorded, inferred)
}

# Reproduce what a FASTA header becomes as a tree tip label, so sequences can be
# joined to tips. Two separate transformations, and missing either one silently
# drops sequences from every figure:
#
#   1. a Newick name ends at the first whitespace, so anything after it is lost.
#      savont taxonomy strings routinely contain spaces ("Cyanobium PCC-6307",
#      "Aphanothece sp. 0BB21S01"), so this truncation is the common case, not
#      an edge case.
#   2. `;`, `(` and `)` are rewritten as underscores.
#
# The savont__<hash>__ prefix keeps truncated labels unique.
iqtree_label <- function(x) {
  str_replace_all(str_extract(x, "^\\S+"), "[;()]", "_")
}

# A few very long branches (the deep split out to the picocyanobacteria, and
# some poorly-placed short MiSeq fragments) stretch the axis so far that all the
# shallow structure collapses into an unreadable smear. Cap edge lengths at a
# quantile so the rest of the tree can expand.
#
# This makes the plot no longer distance-accurate, so callers should mark the
# truncated branches and say so in the figure. Returns the capped tree plus the
# child nodes of every branch that was shortened.
cap_branch_lengths <- function(tr, q = 0.98) {
  limit <- stats::quantile(tr$edge.length, q, na.rm = TRUE)
  capped_nodes <- tr$edge[tr$edge.length > limit, 2]
  tr$edge.length <- pmin(tr$edge.length, limit)

  list(tree = tr, capped_nodes = capped_nodes, limit = limit,
       n_capped = length(capped_nodes))
}

# savont <= 0.5 (`merge`) wrote a "# Constructed from savont merge" line above
# the header; 0.6 (`export`) does not. A hardcoded skip = 1 therefore either
# drops the header or keeps the comment depending on the version, so find the
# header row instead.
# dplyr::rename is namespaced deliberately: S4Vectors (pulled in by Biostrings,
# which sample_cyano_summary.R attaches after tidyverse) exports its own rename
# that would try to evaluate `#OTU ID` as an object and fail.
read_feature_table <- function(path) {
  header_row <- which(str_starts(read_lines(path, n_max = 10), "#OTU ID"))[1]
  stopifnot(!is.na(header_row))

  read_tsv(path, skip = header_row - 1, show_col_types = FALSE) |>
    dplyr::rename(asv_id = `#OTU ID`)
}

# ── Genus colouring for the trees ────────────────────────────────────────────
# Genus comes from the uniform GTDB classification (rule classify_cyano_seqs),
# so the same name means the same thing on every figure. Rare genera are lumped
# into "Other" — with ~20 genera over 205 tips most are singletons and would
# otherwise make an unreadable legend out of colours nobody can tell apart.
lump_genus <- function(genus, keep_n = 9) {
  top <- genus |> na.omit() |> fct_infreq() |> levels() |> head(keep_n)
  factor(if_else(genus %in% top, genus, "Other"), levels = c(top, "Other"))
}

# Okabe-Ito, which stays distinguishable for the common forms of colour blindness.
genus_colors <- function(genera) {
  pal <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
           "#56B4E9", "#F0E442", "#7570B3", "#666666")
  lv <- levels(genera)
  setNames(c(pal[seq_len(max(0, length(lv) - 1))], "grey75"), lv)
}

# Plasmidsaurus premium amplicon runs: ~4900 reads per sample against 15-2350
# for the standard runs, and 64-96% of reads near full length against <=8%.
# VPLQD6 sits between the groups on read length but with them on depth, and is
# counted as premium.
premium_runs <- c("KHJQFP", "R2Q57G", "MZ7SS7", "VPLQD6")

# ── Rooting ──────────────────────────────────────────────────────────────────
# IQ-TREE returns an unrooted topology; the basal node in its Newick reflects
# file order, not biology. Root on the non-photosynthetic Cyanobacteriota
# (Sericytochromatia + Vampirovibrionia) added by rule extract_outgroup_seqs --
# they sit outside the Cyanobacteriia ingroup that every culture belongs to.
#
# Rooting is done here rather than with IQ-TREE's -o because -o has to match
# taxon names IQ-TREE has already rewritten (`;` and `()` become `_`), which is
# brittle across a long list. The substantive part -- estimating the deep splits
# with outgroup sequences present -- happens in the alignment either way.
outgroup_tips <- function(tr) {
  tr$tip.label[str_detect(tr$tip.label,
                          "Sericytochromatia|Vampirovibrionia")]
}

root_on_outgroup <- function(tr, drop_outgroup = TRUE) {
  og <- outgroup_tips(tr)
  if (length(og) < 2) {
    warning("fewer than 2 outgroup tips found; tree left unrooted")
    return(tr)
  }
  if (!ape::is.monophyletic(tr, og)) {
    warning(sprintf("outgroup (%d tips) is not monophyletic; rooting on its MRCA anyway", length(og)))
    tr <- ape::root(tr, node = ape::getMRCA(tr, og), resolve.root = TRUE)
  } else {
    tr <- ape::root(tr, outgroup = og, resolve.root = TRUE)
  }
  # The outgroup has done its job once the root is placed; keeping it would add
  # columns to every figure for organisms that are not the subject.
  if (drop_outgroup) tr <- ape::drop.tip(tr, og)
  tr
}


# Consensus taxon for a clade, used by the SILVA-labelled figures.
#
# `tax` holds the member tips' taxa with the "[c12: 3 seqs]" suffix already
# stripped. A species wins only on a strict majority of ALL members, so a clade
# split evenly between two species falls back to the genus they share rather
# than taking whichever happened to come first. One vote per tip, which is how
# the plurality rule the GTDB figures use counts as well.
clade_consensus_label <- function(tax) {
  n      <- length(tax)
  is_sp  <- str_detect(tax, "^[A-Z][^ ]* [a-z][a-z-]*$")   # "Genus epithet"
  is_gen <- str_detect(tax, "^[A-Z][^ ]* sp\\.$")          # "Genus sp."

  if (any(is_sp)) {
    tb <- sort(table(tax[is_sp]), decreasing = TRUE)
    if (tb[[1]] > n / 2) return(names(tb)[1])
  }
  genera <- word(tax[is_sp | is_gen], 1)
  if (length(genera)) {
    return(str_c(names(sort(table(genera), decreasing = TRUE))[1], " sp."))
  }
  # Nothing reached genus: family, order or unclassified labels only.
  names(sort(table(tax), decreasing = TRUE))[1]
}
