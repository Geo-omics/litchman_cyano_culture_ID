library(ape)
library(tidyverse)

proj <- "/nfs/turbo/lsa-gdick2/geomicro/data2/kiledal/projects/2023_dolicho_litchman"
setwd(proj)

tree_file      <- "results/cyano_tree_with_savont/cyano_16S_with_savont.treefile"
taxonomy_file  <- "data/savont_merged_noTrim/merged_asv_taxonomy.tsv"
feat_table     <- "data/savont_merged_noTrim/merged_feature_table.tsv"
out_file       <- "results/cyano_tree_with_savont/consensus_vs_savont_distances.tsv"

# ---------- Read tree and classify tips ----------
tree <- read.tree(tree_file)
tips <- tree$tip.label

is_savont    <- grepl("^savont__", tips)
is_gtdb_ref  <- grepl("^Bacteria_", tips)
is_consensus <- !is_savont & !is_gtdb_ref

cat(sprintf("Tips: %d total | %d consensus | %d savont | %d GTDB ref\n",
            length(tips), sum(is_consensus), sum(is_savont), sum(is_gtdb_ref)))

# ---------- Pairwise patristic distances ----------
cat("Computing pairwise distances...\n")
dist_mat <- cophenetic.phylo(tree)

consensus_tips <- tips[is_consensus]
savont_tips    <- tips[is_savont]

# ---------- Parse consensus tip metadata ----------
consensus_meta <- tibble(consensus_tip = consensus_tips) |>
  mutate(
    sample_key  = str_extract(consensus_tip, "^[A-Z0-9]+_\\d+_[A-Za-z0-9-]+"),
    run_id      = str_extract(consensus_tip, "^[A-Z0-9]+"),
    well        = str_match(consensus_tip, "^[A-Z0-9]+_(\\d+)_")[, 2],
    sample_id   = str_match(consensus_tip, "^[A-Z0-9]+_\\d+_([A-Za-z0-9-]+)__")[, 2],
    n_reads     = as.integer(str_extract(consensus_tip, "(?<=___reads)\\d+")),
    species_field      = str_match(consensus_tip, "__(.+?)___reads")[, 2],
    consensus_genus    = str_extract(species_field, "^[^_]+"),
    consensus_species  = str_replace_all(str_extract(species_field, "^[^_]+_[^_]+"), "_", " ")
  ) |>
  select(-species_field)

# ---------- Read savont taxonomy ----------
taxonomy <- read_tsv(taxonomy_file, col_names = c("asv_id", "taxonomy"), skip = 1,
                     show_col_types = FALSE) |>
  mutate(
    savont_genus   = str_extract(taxonomy, "(?<=;)[^;]+(?=;[^;]+$)"),
    savont_species = str_extract(taxonomy, "[^;]+$")
  )

# ---------- Read feature table: which ASVs are in which culture ----------
cat("Reading feature table...\n")
ft_raw <- read_tsv(feat_table, skip = 1, show_col_types = FALSE) |>
  rename(asv_id = `#OTU ID`)

# Pivot to long, keep only present ASVs
ft_long <- ft_raw |>
  pivot_longer(-asv_id, names_to = "sample_key", values_to = "count") |>
  filter(count > 0)

# Keep only cyanobacterial ASVs that appear in the tree
cyano_asv_ids <- str_match(savont_tips, "^savont__([0-9a-f]+)__")[, 2]
ft_cyano <- ft_long |>
  filter(asv_id %in% cyano_asv_ids) |>
  left_join(taxonomy, by = "asv_id")

cat(sprintf("Cyanobacterial ASV occurrences across cultures: %d\n", nrow(ft_cyano)))
cat(sprintf("Cultures with at least one cyano savont ASV: %d\n",
            n_distinct(ft_cyano$sample_key)))

# ---------- Build savont tip lookup (asv_id -> tree tip label) ----------
savont_tip_map <- tibble(
  savont_tip = savont_tips,
  asv_id     = cyano_asv_ids
)

# ---------- Link cultures to their consensus + savont ASVs ----------
# Match sample_key from feature table to consensus sequences
paired <- ft_cyano |>
  inner_join(consensus_meta, by = "sample_key") |>
  inner_join(savont_tip_map, by = "asv_id")

cat(sprintf("Culture-ASV pairs with both consensus and savont in tree: %d\n", nrow(paired)))
cat(sprintf("Cultures represented: %d\n", n_distinct(paired$sample_key)))

# ---------- Extract distances for matched pairs ----------
paired_with_dist <- paired |>
  rowwise() |>
  mutate(patristic_distance = dist_mat[consensus_tip, savont_tip]) |>
  ungroup()

# ---------- Per-culture summary: min distance among its savont ASVs ----------
culture_summary <- paired_with_dist |>
  group_by(sample_key, sample_id, run_id, n_reads, consensus_genus, consensus_species) |>
  summarise(
    n_cyano_asvs   = n(),
    min_dist       = min(patristic_distance),
    max_dist       = max(patristic_distance),
    mean_dist      = mean(patristic_distance),
    closest_savont_genus   = savont_genus[which.min(patristic_distance)],
    closest_savont_species = savont_species[which.min(patristic_distance)],
    .groups = "drop"
  ) |>
  arrange(desc(min_dist))

# ---------- Write outputs ----------
write_tsv(paired_with_dist |>
            arrange(desc(patristic_distance)) |>
            select(patristic_distance, sample_id, run_id, well, n_reads,
                   consensus_genus, consensus_species, count,
                   asv_id, savont_genus, savont_species, taxonomy,
                   consensus_tip, savont_tip),
          out_file)

write_tsv(culture_summary,
          "results/cyano_tree_with_savont/culture_cyano_asv_summary.tsv")

# ---------- Report ----------
cat("\n=== Cultures with largest min distance to their own savont cyano ASVs ===\n")
culture_summary |>
  select(min_dist, sample_id, consensus_species, closest_savont_genus, closest_savont_species, n_cyano_asvs) |>
  head(20) |>
  print(n = 20, width = 140)

cat("\n=== Cultures with smallest min distance (best agreement) ===\n")
culture_summary |>
  select(min_dist, sample_id, consensus_species, closest_savont_genus, closest_savont_species, n_cyano_asvs) |>
  tail(10) |>
  print(n = 10, width = 140)

cat("\n=== Min-distance distribution summary ===\n")
print(summary(culture_summary$min_dist))

cat(sprintf("\nCultures where savont disagrees with consensus (min_dist > 0.005): %d\n",
            sum(culture_summary$min_dist > 0.005)))
