library(tidyverse)
library(Biostrings)
library(DECIPHER)

proj <- "/nfs/turbo/lsa-gdick2/geomicro/data2/kiledal/projects/2023_dolicho_litchman"
setwd(proj)

# ── Paths ──────────────────────────────────────────────────────────────────────
oriented_fasta  <- "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont_oriented.fasta"
savont_fasta    <- "data/cyano_consensus/savont_cyano_asvs.fasta"
feat_table      <- "data/savont_merged_noTrim/merged_feature_table.tsv"
taxonomy_file   <- "data/savont_merged_noTrim/merged_asv_taxonomy.tsv"
out_table       <- "results/cyano_tree_with_savont/sample_cyano_summary.tsv"
out_clusters    <- "results/cyano_tree_with_savont/sequence_clusters.tsv"

dir.create("results/cyano_tree_with_savont", showWarnings = FALSE, recursive = TRUE)

# ══════════════════════════════════════════════════════════════════════════════
# 1. GTDB reference selection (cyano_ref.txt files)
# ══════════════════════════════════════════════════════════════════════════════
cat("Reading cyano ref files...\n")
ref_files <- list.files("data/cyano_consensus", pattern = "_cyano_ref\\.txt$",
                        recursive = TRUE, full.names = TRUE)

ref_data <- map_dfr(ref_files, function(f) {
  sample_key <- basename(dirname(f))
  row <- read_tsv(f, col_names = c("ref", "n_cyano_reads"),
                  col_types = "ci", show_col_types = FALSE)
  tibble(sample_key = sample_key, ref = row$ref[1], n_cyano_reads = row$n_cyano_reads[1])
}) |>
  mutate(
    is_none        = ref == "NONE",
    ref_accession  = str_extract(ref, "(?<=\\()[^)]+(?=\\))"),
    # strip trailing (accession) to get clean taxonomy string
    ref_taxonomy   = if_else(is_none, NA_character_,
                             str_remove(ref, "\\([^)]+\\)$")),
    ref_genus      = str_extract(ref_taxonomy, "(?<=;)[^;]+(?=;[^;]+$)"),
    ref_species    = str_extract(ref_taxonomy, "[^;()]+(?=\\([^)]+\\))")
  )

cat(sprintf("  %d samples: %d with cyano reads, %d NONE\n",
            nrow(ref_data), sum(!ref_data$is_none), sum(ref_data$is_none)))

# ══════════════════════════════════════════════════════════════════════════════
# 2. Variant counts from VCF files
# ══════════════════════════════════════════════════════════════════════════════
cat("Counting variants...\n")

# Use a single shell command to count non-header lines across all VCFs
vcf_out <- system(
  "for f in data/cyano_consensus/*/*_variants.vcf.gz; do
     s=$(basename $(dirname $f))
     n=$(zcat \"$f\" 2>/dev/null | grep -vc '^#' || echo 0)
     printf '%s\\t%s\\n' \"$s\" \"$n\"
   done",
  intern = TRUE
)

variant_counts <- read_tsv(I(vcf_out), col_names = c("sample_key", "n_variants"),
                            col_types = "ci", show_col_types = FALSE)

cat(sprintf("  %d samples with VCF; %d with ≥1 variant\n",
            nrow(variant_counts), sum(variant_counts$n_variants > 0, na.rm = TRUE)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. Savont cyanobacterial ASVs per culture (from feature table)
# ══════════════════════════════════════════════════════════════════════════════
cat("Reading savont feature table...\n")

taxonomy <- read_tsv(taxonomy_file, col_names = c("asv_id", "taxonomy"), skip = 1,
                     show_col_types = FALSE) |>
  mutate(
    savont_genus   = str_extract(taxonomy, "(?<=;)[^;]+(?=;[^;]+$)"),
    savont_species = str_extract(taxonomy, "[^;]+$")
  )

# Cyanobacterial ASV IDs (from those that made it into the oriented FASTA)
cyano_asv_ids <- system(
  "grep '^>' data/cyano_consensus/savont_cyano_asvs.fasta | sed 's/>savont__//;s/__.*//'",
  intern = TRUE
)

ft_raw <- read_tsv(feat_table, skip = 1, show_col_types = FALSE)
names(ft_raw)[1] <- "asv_id"
ft <- ft_raw |>
  filter(asv_id %in% cyano_asv_ids)

ft_long <- ft |>
  pivot_longer(-asv_id, names_to = "sample_key", values_to = "count") |>
  filter(count > 0) |>
  left_join(taxonomy |> select(asv_id, savont_genus, savont_species, taxonomy),
            by = "asv_id")

savont_per_sample <- ft_long |>
  group_by(sample_key) |>
  summarise(
    n_savont_cyano_asvs   = n(),
    savont_cyano_asv_ids  = paste(asv_id, collapse = ";"),
    savont_cyano_genera   = paste(unique(savont_genus), collapse = ";"),
    savont_cyano_species  = paste(unique(savont_species), collapse = ";"),
    .groups = "drop"
  )

cat(sprintf("  %d cultures have ≥1 cyanobacterial savont ASV\n",
            nrow(savont_per_sample)))

# ══════════════════════════════════════════════════════════════════════════════
# 4. DECIPHER clustering at 100% identity
# ══════════════════════════════════════════════════════════════════════════════
cat("Loading sequences for clustering...\n")

# Use the vsearch-oriented FASTA (consensus + GTDB refs + savont oriented ASVs)
seqs <- readDNAStringSet(oriented_fasta)
cat(sprintf("  %d sequences loaded\n", length(seqs)))

# Also load savont ASVs that failed orientation (potentially novel/chimeric)
notmatched_f <- "data/cyano_consensus/savont_orient_notmatched.fasta"
if (file.exists(notmatched_f) && file.size(notmatched_f) > 0) {
  notmatched <- readDNAStringSet(notmatched_f)
  cat(sprintf("  Adding %d notmatched savont ASVs (vsearch failed to orient; may be chimeric)\n",
              length(notmatched)))
  seqs <- c(seqs, notmatched)
  cat(sprintf("  Total sequences for clustering: %d\n", length(seqs)))
}

cat("Clustering at 100% identity (DECIPHER Clusterize)...\n")
clusters_raw <- Clusterize(
  myXStringSet         = seqs,
  cutoff               = 0,        # 100% identity
  includeTerminalGaps  = FALSE,    # length variants cluster together
  penalizeGapLetterMatches = FALSE,
  minCoverage          = 0.9,
  processors           = 4,
  verbose              = TRUE
)

# clusters_raw is a data frame with one row per sequence, column "cluster"
# Negative cluster IDs = cluster center; positive = member of that center's cluster
seq_clusters <- tibble(
  seq_name    = names(seqs),
  cluster_raw = clusters_raw$cluster
) |>
  mutate(
    cluster_id = abs(cluster_raw),
    is_center  = cluster_raw < 0
  ) |>
  # Classify sequence type and extract identifiers
  mutate(
    seq_type = case_when(
      str_starts(seq_name, "savont__") ~ "savont_asv",
      str_starts(seq_name, "Bacteria;") ~ "gtdb_ref",
      TRUE ~ "consensus"
    ),
    asv_id     = if_else(seq_type == "savont_asv",
                         str_match(seq_name, "^savont__([0-9a-f]+)__")[, 2], NA_character_),
    sample_key = if_else(seq_type == "consensus",
                         str_extract(seq_name, "^[A-Z0-9]+_\\d+_[A-Za-z0-9-]+"), NA_character_)
  ) |>
  left_join(taxonomy |> select(asv_id, savont_genus, savont_species), by = "asv_id")

cat(sprintf("  %d clusters found\n", n_distinct(seq_clusters$cluster_id)))

write_tsv(seq_clusters |>
            select(cluster_id, is_center, seq_type, sample_key, asv_id,
                   savont_genus, savont_species, seq_name),
          out_clusters)

# Summarize clusters per sample (consensus sequences)
consensus_cluster_map <- seq_clusters |>
  filter(seq_type == "consensus") |>
  select(sample_key, consensus_cluster = cluster_id)

# Summarize clusters per savont ASV, then per sample
savont_cluster_map <- seq_clusters |>
  filter(seq_type == "savont_asv") |>
  select(asv_id, savont_cluster = cluster_id)

savont_cluster_per_sample <- ft_long |>
  left_join(savont_cluster_map, by = "asv_id") |>
  group_by(sample_key) |>
  summarise(
    savont_cluster_ids = paste(sort(unique(savont_cluster)), collapse = ";"),
    .groups = "drop"
  )

# ══════════════════════════════════════════════════════════════════════════════
# 5. Assemble final summary table
# ══════════════════════════════════════════════════════════════════════════════
cat("Assembling summary table...\n")

summary_table <- ref_data |>
  left_join(variant_counts,        by = "sample_key") |>
  left_join(savont_per_sample,     by = "sample_key") |>
  left_join(consensus_cluster_map, by = "sample_key") |>
  left_join(savont_cluster_per_sample, by = "sample_key") |>
  mutate(
    has_consensus       = !is_none & !is.na(n_cyano_reads),
    has_variant_call    = !is.na(n_variants) & n_variants > 0,
    has_savont_cyano    = !is.na(n_savont_cyano_asvs),
    run_id    = str_extract(sample_key, "^[A-Z0-9]+"),
    well      = str_match(sample_key, "^[A-Z0-9]+_(\\d+)_")[, 2],
    sample_id = str_match(sample_key, "^[A-Z0-9]+_\\d+_(.+)$")[, 2],
    n_savont_cyano_asvs = replace_na(n_savont_cyano_asvs, 0L),
    n_variants          = replace_na(n_variants, 0L)
  ) |>
  select(
    sample_key, run_id, well, sample_id,
    n_cyano_reads, ref_taxonomy, ref_genus, ref_species, ref_accession,
    has_consensus, n_variants, has_variant_call,
    has_savont_cyano, n_savont_cyano_asvs,
    savont_cyano_asv_ids, savont_cyano_genera, savont_cyano_species,
    consensus_cluster, savont_cluster_ids
  )

write_tsv(summary_table, out_table)
cat(sprintf("Wrote %d rows to %s\n", nrow(summary_table), out_table))

# ── Quick summary ─────────────────────────────────────────────────────────────
cat("\n=== Coverage summary ===\n")
summary_table |>
  summarise(
    total_samples       = n(),
    with_cyano_reads    = sum(!is.na(n_cyano_reads) & n_cyano_reads > 0),
    with_consensus      = sum(has_consensus),
    with_variant_call   = sum(has_variant_call),
    with_savont_cyano   = sum(has_savont_cyano),
    with_all_three      = sum(has_consensus & has_variant_call & has_savont_cyano)
  ) |>
  pivot_longer(everything()) |>
  print()

cat("\n=== Clusters containing sequences from both methods ===\n")
# Clusters where a consensus seq and savont ASV co-occur
cross_method <- seq_clusters |>
  filter(seq_type %in% c("consensus", "savont_asv")) |>
  group_by(cluster_id) |>
  filter(n_distinct(seq_type) > 1) |>
  summarise(
    n_consensus  = sum(seq_type == "consensus"),
    n_savont     = sum(seq_type == "savont_asv"),
    sample_keys  = paste(na.omit(unique(sample_key)), collapse = ";"),
    asv_ids      = paste(na.omit(unique(asv_id)), collapse = ";"),
    .groups = "drop"
  )
cat(sprintf("  %d clusters contain sequences from both methods\n", nrow(cross_method)))
print(cross_method, n = 20, width = 120)
