# Map each of the collaborator's group_species_final values to a GTDB SSU
# reference, and write the list rule carol_group_ref_seqs extracts.
#
# Writes results/carol_group_tree/:
#   group_refs.txt  - GTDB headers, one per line, for samtools faidx
#   group_refs.tsv  - group -> reference, with how the match was made

library(tidyverse)

# Project root: the Snakemake working directory when run from the workflow,
# or the enclosing git/RStudio project when sourced interactively.
proj <- here::here()
setwd(proj)
source("code/culture_metadata.R")

out_dir  <- "results/carol_group_tree"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# The .fai lists every header in the curated database, so the whole (compressed)
# fasta never has to be read to find a species.
db_headers <- read_tsv("data/reference/GTDB_bac120_arc53_ssu_r207_fullTaxo_curated.fa.gz.fai",
                       col_names = FALSE, show_col_types = FALSE) |>
  pull(X1)

db <- tibble(ref = db_headers) |>
  mutate(species = str_remove(str_extract(ref, "[^;]+$"), "\\(.*")) |>
  filter(!is.na(species))

groups <- read_csv(trait_table_file, show_col_types = FALSE) |>
  filter(!is.na(group_species_final)) |>
  count(group_species_final, name = "n_cultures")

# Microcystis_aeruginosa_complex is not a GTDB species. It is the collaborator's
# explicit decision not to split the aeruginosa cluster (GTDB carries
# M. aeruginosa plus _A.._H), so the unsuffixed type reference stands in for the
# whole complex. Recorded as its own match type rather than pretending it is an
# exact hit.
manual <- c("Microcystis_aeruginosa_complex" = "Microcystis_aeruginosa")

group_refs <- groups |>
  mutate(lookup = coalesce(manual[group_species_final], group_species_final)) |>
  left_join(db, by = c("lookup" = "species")) |>
  mutate(match_type = case_when(
    is.na(ref)                            ~ "no GTDB SSU r207 entry",
    group_species_final %in% names(manual) ~ "nominal reference for a complex",
    .default                              = "exact species match"
  ))

# One reference per group: a species with several SSU entries would otherwise
# put the same group on two tips.
group_refs <- group_refs |>
  group_by(group_species_final) |>
  slice_head(n = 1) |>
  ungroup() |>
  arrange(desc(n_cultures))

write_tsv(group_refs, file.path(out_dir, "group_refs.tsv"))
write_lines(na.omit(unique(group_refs$ref)), file.path(out_dir, "group_refs.txt"))

# Species with no r207 SSU entry get a second chance against the newer GTDB
# release; rule carol_group_candidates pulls candidates and augment_group_refs.R
# verifies them. The expected genus travels with the name so the verification
# step has something to check the candidate against.
group_refs |>
  filter(is.na(ref)) |>
  transmute(group_species_final,
            expected_genus = str_split_i(group_species_final, "_", 1)) |>
  write_tsv(file.path(out_dir, "missing_species.tsv"))

cat(sprintf("%d groups: %d with a reference, %d without\n",
            nrow(group_refs), sum(!is.na(group_refs$ref)), sum(is.na(group_refs$ref))))
group_refs |> count(match_type) |> print()
cat("\ngroups with no reference (cannot be placed):\n")
missing <- group_refs |> filter(is.na(ref))
walk2(missing$group_species_final, missing$n_cultures,
      \(g, n) cat(sprintf("   - %s (%d cultures)\n", g, n)))
