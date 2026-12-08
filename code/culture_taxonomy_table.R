#!/usr/bin/env Rscript
# One row per culture and figure column, with the full SILVA and GTDB lineage
# side by side and the clade id that ties the row to a column in the figures.
#
# The two classifications are not produced the same way, and the table says so
# per row rather than hiding it:
#   - near-full-length sequences (consensus, savont ASVs, references) are
#     searched against both databases with vsearch, so both carry an identity;
#   - the short MiSeq V4 ASVs are searched against SILVA, but their GTDB
#     taxonomy comes from the DADA2 naive Bayesian classifier, which returns no
#     identity. ident_gtdb is NA on those rows and taxonomy_method_gtdb says
#     dada2_gtdb_r207.
#
# Reads  : the clade membership written by culture_origin_stacked.R --clades,
#          the parsed SILVA taxa, the raw GTDB hits, the sequence clusters and
#          the DADA2 ASV table
# Writes : culture_taxonomy_silva_vs_gtdb.tsv

"Per-culture SILVA and GTDB taxonomy, by figure column.

Usage:
  culture_taxonomy_table.R --clades=<tsv> --silva=<tsv> --cyanoseq=<tsv> --gtdb-hits=<tsv> --clusters=<tsv> --asv-table=<tsv> --out=<tsv>

Options:
  --clades=<tsv>     per-culture clade membership from culture_origin_stacked.R
  --silva=<tsv>      parsed SILVA taxa (code/parse_silva_hits.R)
  --cyanoseq=<tsv>   parsed CyanoSeq taxa (code/parse_cyanoseq_hits.R)
  --gtdb-hits=<tsv>  vsearch blast6out against the GTDB SSU database
  --clusters=<tsv>   sequence_clusters.tsv, mapping sequences to clusters
  --asv-table=<tsv>  DADA2 ASV table, for the MiSeq ASVs' GTDB taxonomy
  --out=<tsv>        output table
" -> doc

suppressMessages(library(tidyverse))
suppressMessages(library(digest))
opts <- docopt::docopt(doc)

# Same thresholds as the two classification paths, so rank_* says how far the
# identity actually supports the label rather than how deep the lineage runs.
ID_SPECIES <- 99
ID_GENUS   <- 94.5
ID_FAMILY  <- 86

# The dual labels arrive as one string per column, joined by culture_metadata.R's
# DUAL_SEP. Splitting them here means the four label columns are exactly what the
# figures print, rather than this script re-deriving them and drifting.
DUAL_SEP  <- " \u00B6 "
# The order the figures join the names in, from culture_metadata.R's DUAL_TAGS.
DUAL_SRCS <- c("silva", "gtdb", "cyanoseq")

split_pair <- function(d, col, prefix) {
  p <- str_split_fixed(d[[col]], fixed(DUAL_SEP), length(DUAL_SRCS))
  for (i in seq_along(DUAL_SRCS)) d[[str_c(prefix, "_", DUAL_SRCS[i])]] <- str_squish(p[, i])
  d
}

clades <- read_tsv(opts[["--clades"]], show_col_types = FALSE) |>
  split_pair("clade_taxa",  "clade") |>
  split_pair("column_taxa", "column") |>
  select(-clade_taxa, -column_taxa)
silva  <- read_tsv(opts[["--silva"]],  show_col_types = FALSE)
cyseq  <- read_tsv(opts[["--cyanoseq"]], show_col_types = FALSE)
clus   <- read_tsv(opts[["--clusters"]], show_col_types = FALSE) |>
  mutate(seq_key = str_extract(seq_name, "^\\S+"))

# ── GTDB: lineage of the best hit ────────────────────────────────────────────
# d;p;c;o;f;g;s, the species field carrying the genome accession.
gtdb <- read_tsv(opts[["--gtdb-hits"]], col_names = FALSE, show_col_types = FALSE) |>
  select(seq_key = X1, hit = X2, ident = X3) |>
  group_by(seq_key) |>
  slice_max(ident, n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(lineage = str_remove(hit, "\\([^)]+\\)$")) |>
  transmute(
    seq_key,
    ident_gtdb   = ident,
    domain_gtdb  = str_split_i(lineage, ";", 1),
    phylum_gtdb  = str_split_i(lineage, ";", 2),
    class_gtdb   = str_split_i(lineage, ";", 3),
    order_gtdb   = str_split_i(lineage, ";", 4),
    family_gtdb  = str_split_i(lineage, ";", 5),
    genus_gtdb   = str_split_i(lineage, ";", 6),
    species_gtdb = str_replace_all(str_split_i(lineage, ";", 7), "_", " "),
    rank_gtdb = case_when(ident >= ID_SPECIES ~ "species",
                          ident >= ID_GENUS   ~ "genus",
                          ident >= ID_FAMILY  ~ "family",
                          .default            = "order"),
    taxonomy_method_gtdb = "vsearch_gtdb_ssu_r207")

# ── One naming sequence per cluster, per database ────────────────────────────
# Cluster members are identical sequences, so their lineages agree; the highest
# identity member is taken, matching how cluster_labels names a cluster. Done
# per database because the two can rank members differently.
namer <- function(tbl, id_col) {
  clus |> inner_join(tbl, by = "seq_key") |>
    group_by(cluster_id) |>
    slice_max(.data[[id_col]], n = 1, with_ties = FALSE) |>
    ungroup()
}

silva_by_cluster <- namer(silva, "ident") |>
  transmute(cluster_id,
            domain_silva  = domain,  phylum_silva = phylum, class_silva = class,
            order_silva   = order,   family_silva = family, genus_silva = genus,
            species_silva = species, ident_silva  = ident,
            species_ident_silva = species_ident, species_source_silva = species_source,
            rank_silva = rank)

gtdb_by_cluster <- namer(gtdb, "ident_gtdb") |>
  select(cluster_id, ends_with("_gtdb"))

# CyanoSeq carries no species, so there is no species column to report and the
# rank tops out at genus. See code/parse_cyanoseq_hits.R.
cyseq_by_cluster <- namer(cyseq, "ident") |>
  transmute(cluster_id,
            domain_cyanoseq = domain, phylum_cyanoseq = phylum,
            class_cyanoseq  = class,  order_cyanoseq  = order,
            family_cyanoseq = family, genus_cyanoseq  = genus,
            ident_cyanoseq  = ident,  rank_cyanoseq   = rank)

# ── MiSeq ASV tips ───────────────────────────────────────────────────────────
# Keyed in the figures by the first six characters of the md5 of the ASV
# sequence, which is what column_key carries for those columns.
cyseq_miseq <- cyseq |>
  filter(str_detect(seq_key, "^miseq__")) |>
  mutate(h6 = str_sub(str_extract(seq_key, "(?<=^miseq__)[0-9a-f]+"), 1, 6)) |>
  transmute(h6,
            domain_cyanoseq = domain, phylum_cyanoseq = phylum,
            class_cyanoseq  = class,  order_cyanoseq  = order,
            family_cyanoseq = family, genus_cyanoseq  = genus,
            ident_cyanoseq  = ident,  rank_cyanoseq   = rank)

silva_miseq <- silva |>
  filter(str_detect(seq_key, "^miseq__")) |>
  mutate(h6 = str_sub(str_extract(seq_key, "(?<=^miseq__)[0-9a-f]+"), 1, 6)) |>
  transmute(h6,
            domain_silva  = domain,  phylum_silva = phylum, class_silva = class,
            order_silva   = order,   family_silva = family, genus_silva = genus,
            species_silva = species, ident_silva  = ident,
            species_ident_silva = species_ident, species_source_silva = species_source,
            rank_silva = rank)

# DADA2 assigned the MiSeq ASVs against GTDB r207; there is no identity to report.
gtdb_miseq <- read_tsv(opts[["--asv-table"]], show_col_types = FALSE) |>
  mutate(h6 = str_sub(map_chr(ASV, \(s) digest(s, algo = "md5", serialize = FALSE)), 1, 6)) |>
  transmute(h6,
            domain_gtdb  = Kingdom, phylum_gtdb = Phylum, class_gtdb = Class,
            order_gtdb   = Order,   family_gtdb = Family, genus_gtdb  = Genus,
            species_gtdb = str_replace_all(str_remove(Species, "\\([^)]+\\)$"), "_", " "),
            ident_gtdb   = NA_real_,
            rank_gtdb    = if_else(!is.na(Species), "species",
                                   if_else(!is.na(Genus), "genus", "family")),
            taxonomy_method_gtdb = "dada2_gtdb_r207") |>
  distinct(h6, .keep_all = TRUE)

# ── Join both classifications onto the cultures ──────────────────────────────
rows <- clades |>
  mutate(cluster_id = as.integer(str_extract(column_key, "(?<=^c)\\d+$")),
         h6         = str_extract(column_key, "(?<=^MiSeq )[0-9a-f]+"))

seq_rows <- rows |> filter(!is.na(cluster_id)) |>
  left_join(silva_by_cluster, by = "cluster_id") |>
  left_join(gtdb_by_cluster,  by = "cluster_id") |>
  left_join(cyseq_by_cluster, by = "cluster_id")

asv_rows <- rows |> filter(!is.na(h6)) |>
  left_join(silva_miseq, by = "h6") |>
  left_join(gtdb_miseq,  by = "h6") |>
  left_join(cyseq_miseq, by = "h6")

out <- bind_rows(seq_rows, asv_rows) |>
  select(-cluster_id, -h6) |>
  arrange(clade_column, culture_name) |>
  relocate(isolate_name, culture_name, site_label, traits, in_analysis,
           method_short,
           clade, clade_id, clade_column, clade_silva, clade_gtdb, clade_cyanoseq,
           column_key, column_id, column_silva, column_gtdb, column_cyanoseq)

write_tsv(out, opts[["--out"]])

message(sprintf("%d rows, %d cultures, %d clades",
                nrow(out), n_distinct(out$culture_name), n_distinct(out$clade)))
message(sprintf("missing lineage -- SILVA: %d, GTDB: %d, CyanoSeq: %d",
                sum(is.na(out$genus_silva)), sum(is.na(out$genus_gtdb)),
                sum(is.na(out$genus_cyanoseq))))
message(sprintf("genus agreement: SILVA/GTDB %d, SILVA/CyanoSeq %d, GTDB/CyanoSeq %d, all three %d (of %d)",
                sum(out$genus_silva == out$genus_gtdb, na.rm = TRUE),
                sum(out$genus_silva == out$genus_cyanoseq, na.rm = TRUE),
                sum(out$genus_gtdb  == out$genus_cyanoseq, na.rm = TRUE),
                sum(out$genus_silva == out$genus_gtdb &
                    out$genus_gtdb  == out$genus_cyanoseq, na.rm = TRUE),
                nrow(out)))
out |> count(taxonomy_method_gtdb) |>
  pwalk(\(taxonomy_method_gtdb, n) message(sprintf("  %-22s %4d", taxonomy_method_gtdb, n)))
