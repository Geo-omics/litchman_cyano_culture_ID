# Shared: where each culture sits in the tree that includes the MiSeq V4 ASVs.
#
# Sourced by culture_origin_figs_with_miseq.R and culture_origin_stacked.R.
# Builds miseq_tree, placements, combined_tree, tip_order and plot_df, plus the
# method shorthand used to label tiles.

library(tidyverse)
library(ape)
library(ggtree)

source("code/cyano_sequence_assignments.R")

miseq_tree_file <- "results/cyano_tree_with_miseq/cyano_16S_with_miseq.treefile"

miseq_tree <- root_on_outgroup(read.tree(miseq_tree_file))

# A MiSeq tip is named "miseq__<hash>__<genus>_<Genus_species>(<accession>)",
# and IQ-TREE rewrites the parentheses to underscores. Swapping every underscore
# for a space -- what this used to do -- produced
# "Dolichospermum Dolichospermum sp017355425 GB GCA 017355425 1": the genus
# twice, then the accession spelled out. Harmless as a rotated column label,
# unreadable once it has to fit inside a tile.
miseq_asv_taxon <- function(tree_label) {
  raw <- str_remove(tree_label, "^miseq__[0-9a-f]+__")
  # Accession, in either the original parenthesised form or IQ-TREE's rewrite.
  raw <- str_remove(raw, "\\((GB|RS)_GC[AF]_[0-9]+_[0-9]+\\)$")
  raw <- str_remove(raw, "_(GB|RS)_GC[AF]_[0-9]+_[0-9]+_?$")
  genus   <- str_extract(raw, "^[^_]+")
  species <- str_remove(raw, "^[^_]+_?")          # already carries the genus
  taxon   <- if_else(species %in% c("", "NA"), genus, species)
  taxon   <- if_else(taxon == "NA", "unclassified", taxon)
  str_replace_all(taxon, "_", " ")
}

# Under SILVA the MiSeq ASVs are classified alongside everything else (they are
# part of the classify_cyano_seqs_silva query), so their tips take labels from
# the same table as the cluster tips instead of from the name embedded in the
# tree. Without this the SILVA figures would mix two naming sources in one row
# of columns. Falls back to the embedded name for any ASV missing from the table.
miseq_table_taxon <- function(tree_label, file) {
  tbl <- read_tsv(file, show_col_types = FALSE) |>
    mutate(hash = str_match(seq_key, "^miseq__([0-9a-f]+)__")[, 2]) |>
    filter(!is.na(hash)) |>
    distinct(hash, .keep_all = TRUE)
  hash <- str_match(tree_label, "^miseq__([0-9a-f]+)__")[, 2]
  coalesce(tbl$taxon[match(hash, tbl$hash)], miseq_asv_taxon(tree_label))
}

miseq_silva_taxon    <- function(tree_label) miseq_table_taxon(tree_label, silva_taxa_file)
miseq_cyanoseq_taxon <- function(tree_label) miseq_table_taxon(tree_label, cyanoseq_taxa_file)

# ── MiSeq cultures at their own ASV tip ──────────────────────────────────────
miseq_tips <- tibble(tree_label = miseq_tree$tip.label) |>
  filter(str_starts(tree_label, "miseq__")) |>
  mutate(asv_hash = str_match(tree_label, "^miseq__([0-9a-f]+)__")[, 2],
         # Joined in DUAL_TAGS order, like the cluster tips, so one row of
         # columns never mixes two orderings of the same three databases.
         asv_taxon = switch(TAXONOMY_SOURCE,
                            silva = miseq_silva_taxon(tree_label),
                            gtdb  = miseq_asv_taxon(tree_label),
                            both  = reduce(DUAL_TAGS, \(acc, src) {
                                      one <- switch(src,
                                               silva    = miseq_silva_taxon(tree_label),
                                               gtdb     = miseq_asv_taxon(tree_label),
                                               cyanoseq = miseq_cyanoseq_taxon(tree_label))
                                      if (!length(acc)) one else str_c(acc, DUAL_SEP, one)
                                    }, .init = character(0))))

miseq_dominant <- read_rds(miseq_file) |>
  filter(abund > 0) |>
  group_by(Name) |>
  slice_max(abund, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(culture_name = Name, asv_hash = as.character(asv_hash)) |>
  drop_set_aside()

miseq_culture_asvs <- miseq_dominant |>
  inner_join(miseq_tips, by = "asv_hash")

cat(sprintf("%d MiSeq cultures placed on %d of their own ASV tips\n",
            n_distinct(miseq_culture_asvs$culture_name),
            n_distinct(miseq_culture_asvs$tree_label)))

# Every extracted MiSeq ASV now goes into the alignment (MAFFT resolves strand
# itself), so this should be 0. Kept as a tripwire in case sequences start being
# dropped upstream again.
n_lost <- n_distinct(miseq_dominant$culture_name) -
          n_distinct(miseq_culture_asvs$culture_name)
if (n_lost > 0) {
  cat(sprintf("  WARNING: %d of %d MiSeq cultures are NOT shown - their dominant ASV failed\n",
              n_lost, n_distinct(miseq_dominant$culture_name)))
  cat("  never entered the alignment - check the extract/align rules\n")
}

# Nanopore cultures keep their resolved-sequence placement; the cluster
# representatives are present in this tree under the same labels. Uses the most
# abundant cyanobacterium per culture, matching how the MiSeq side picks its
# single dominant ASV above.
# Metagenome cultures ride along here: like the nanopore ones they are placed by
# a full-length sequence of their own, not by a V4 fragment.
nanopore_placements <- primary_assignments |>
  filter(seq_platform %in% c("Nanopore", "Metagenome")) |>
  left_join(cluster_reps |> select(cluster_label, tree_label = rep_label),
            by = "cluster_label") |>
  filter(tree_label %in% miseq_tree$tip.label) |>
  select(culture_name, tree_label, tip_label = cluster_label, evidence, seq_platform)

miseq_placements <- miseq_culture_asvs |>
  transmute(culture_name, tree_label,
            tip_label = str_c(asv_taxon, " [MiSeq ", str_sub(asv_hash, 1, 6), "]"),
            evidence = "MiSeq ASV", seq_platform = "MiSeq")

# A culture sequenced both ways is shown on its full-length placement.
placements <- bind_rows(
    nanopore_placements,
    anti_join(miseq_placements, nanopore_placements, by = "culture_name")
  ) |>
  add_collab_columns()

# ── Prune the tree to the tips actually used, relabel readably ───────────────
tip_labels <- placements |> distinct(tree_label, tip_label)

combined_tree <- keep.tip(miseq_tree, tip_labels$tree_label)
combined_tree$tip.label <- tip_labels$tip_label[match(combined_tree$tip.label,
                                                     tip_labels$tree_label)]

tip_order <- ggtree(combined_tree)$data |>
  filter(isTip) |>
  arrange(y) |>
  transmute(tip_label = label, plot_order = row_number())

plot_df <- placements |>
  inner_join(tip_order, by = "tip_label") |>
  group_by(culture_name) |>
  mutate(culture_order = mean(plot_order)) |>
  ungroup()


# ── Method shorthand ─────────────────────────────────────────────────────────
# Platform prefix plus how the sequence was resolved. NanoHQ marks the
# Plasmidsaurus premium amplicon runs (deeper, near-full-length reads); the
# MiSeq cultures are all V4 ASVs so they carry no resolution suffix.
plot_df <- plot_df |>
  left_join(rep_samples |> select(culture_name, sample_key), by = "culture_name") |>
  mutate(
    run_id = str_extract(sample_key, "^[A-Z0-9]+"),
    method_short = case_when(
      seq_platform == "MiSeq"      ~ "MiSeq",
      seq_platform == "Metagenome" ~ "MG-VC",
      .default = str_c(
        if_else(run_id %in% premium_runs, "NanoHQ", "Nano"),
        case_when(evidence == "savont ASV"               ~ "-savont",
                  evidence == "variant-called consensus" ~ "-VC",
                  evidence == "reference only"           ~ "-ref",
                  .default = "")
      )
    )
  )
