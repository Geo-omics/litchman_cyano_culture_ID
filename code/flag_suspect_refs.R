# Turn the GTDB screen (code/screen_gtdb_refs.sh) into a suspect-reference table
# and an exclusion list for building the curated database.
#
# Two classes of problem, both kept in the table with the evidence that flagged
# them, because "why was this dropped" is the question anyone will ask later:
#
#   mislabelled_cyano - labelled Cyanobacteria but unrelated to every other
#                       cyanobacterium, and matching some other phylum better.
#                       These sit in select_cyano_ref's candidate set and can be
#                       chosen as a culture's reference.
#
#   ambiguous_pair    - labelled non-Cyanobacteria yet >=97% identical to a
#                       cyanobacterial reference. One of the two labels is wrong
#                       and this screen cannot say which, so both are excluded:
#                       keeping a mislabelled non-cyano entry would silently
#                       divert genuine cyanobacterial reads away from the cyano
#                       counts that select_cyano_ref works from.

library(tidyverse)

# Project root: the Snakemake working directory when run from the workflow,
# or the enclosing git/RStudio project when sourced interactively.
proj <- here::here()
setwd(proj)

screen_dir <- "data/reference/gtdb_screen"
out_table  <- "results/gtdb_reference_screen/suspect_references.tsv"
out_ids    <- "data/reference/gtdb_excluded_ids.txt"

dir.create(dirname(out_table), showWarnings = FALSE, recursive = TRUE)

# A reference unrelated to every other cyanobacterium is almost certainly not one.
# 85% is deliberately permissive: it catches whole-phylum-level errors only, and
# will not notice a Microcystis entry that is really a Dolichospermum.
SELF_IDENT_FLOOR <- 85
CROSS_IDENT_CEIL <- 97

taxon_field <- function(x, field) {
  str_split(str_remove(x, "\\([^)]+\\)$"), ";") |> map_chr(\(p) p[field] %||% NA_character_)
}

all_cyano <- read_lines(file.path(screen_dir, "cyano_ids.txt"))

self_hits <- read_tsv(file.path(screen_dir, "cyano_self.tsv"), col_names = FALSE,
                      show_col_types = FALSE) |>
  select(ref = X1, ident = X3)

best_self <- tibble(ref = all_cyano) |>
  left_join(self_hits |> group_by(ref) |> summarise(best_cyano_ident = max(ident),
                                                    .groups = "drop"),
            by = "ref") |>
  mutate(best_cyano_ident = replace_na(best_cyano_ident, 0))

cross <- read_tsv(file.path(screen_dir, "cyano_vs_all.tsv"), col_names = FALSE,
                  show_col_types = FALSE) |>
  select(cyano_ref = X1, other_ref = X2, ident = X3) |>
  filter(!str_detect(other_ref, "Cyanobacteria"))

# ── Class 1: cyano-labelled, unrelated to any cyanobacterium ─────────────────
mislabelled <- best_self |>
  filter(best_cyano_ident < SELF_IDENT_FLOOR) |>
  left_join(cross |> group_by(cyano_ref) |>
              slice_max(ident, n = 1, with_ties = FALSE) |>
              ungroup() |>
              select(ref = cyano_ref, other_ref, other_ident = ident),
            by = "ref") |>
  transmute(
    reference   = ref,
    accession   = str_extract(ref, "(?<=\\()[^)]+(?=\\))"),
    class       = "mislabelled_cyano",
    labelled_as = str_c(taxon_field(ref, 2), "; ", taxon_field(ref, 6)),
    best_cyano_ident,
    best_other_ident  = other_ident,
    best_other_phylum = taxon_field(other_ref, 2),
    best_other_taxon  = taxon_field(other_ref, 6),
    evidence = sprintf("<%d%% identical to every other cyanobacterium", SELF_IDENT_FLOOR)
  )

# ── Class 2: non-cyano-labelled but nearly identical to a cyanobacterium ─────
ambiguous <- cross |>
  filter(ident >= CROSS_IDENT_CEIL) |>
  group_by(other_ref) |>
  slice_max(ident, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(
    reference   = other_ref,
    accession   = str_extract(other_ref, "(?<=\\()[^)]+(?=\\))"),
    class       = "ambiguous_pair",
    labelled_as = str_c(taxon_field(other_ref, 2), "; ", taxon_field(other_ref, 6)),
    best_cyano_ident  = ident,
    best_other_ident  = NA_real_,
    best_other_phylum = "Cyanobacteria",
    best_other_taxon  = taxon_field(cyano_ref, 6),
    evidence = sprintf(">=%d%% identical to a cyanobacterial reference; one of the two labels is wrong",
                       CROSS_IDENT_CEIL)
  )

suspect <- bind_rows(mislabelled, ambiguous) |>
  arrange(class, desc(best_cyano_ident))

write_tsv(suspect, out_table)
write_lines(suspect$reference, out_ids)

cat(sprintf("screened %d cyanobacterial references\n", nrow(best_self)))
cat(sprintf("  mislabelled_cyano : %d\n", sum(suspect$class == "mislabelled_cyano")))
cat(sprintf("  ambiguous_pair    : %d\n", sum(suspect$class == "ambiguous_pair")))
cat(sprintf("  total excluded    : %d\n", nrow(suspect)))
cat(sprintf("\ntable  -> %s\nids    -> %s\n", out_table, out_ids))
