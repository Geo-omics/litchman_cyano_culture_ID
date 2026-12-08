#!/usr/bin/env Rscript
# Turn raw CyanoSeq vsearch hits into one taxon per sequence.
#
# CyanoSeq headers are bare NCBI accessions, so unlike the GTDB path the lineage
# is not in the hits file at all and has to be joined from the release's own
# taxonomy table. That table stops at genus: CyanoSeq carries no species
# annotations, by design -- the curators' position is that 16S does not support
# a species call in the cyanobacteria. The rank cap below therefore tops out at
# genus, and no sequence can come out of here with a binomial.
#
# Reads  : the blast6out produced by rule classify_cyano_seqs_cyanoseq, and the
#          accession -> lineage table shipped with the release
# Writes : seq_key, ident, n_ties, domain, phylum, class, order, family, genus,
#          taxon, rank

"Parse CyanoSeq vsearch hits into one taxon per sequence.

Usage:
  parse_cyanoseq_hits.R --hits=<tsv> --taxonomy=<tsv> --out=<tsv>

Options:
  --hits=<tsv>      vsearch --blast6out from classify_cyano_seqs_cyanoseq
  --taxonomy=<tsv>  CyanoSeqV1.3_taxonomy.tsv, accession -> k;p;c;o;f;g
  --out=<tsv>       output table, one row per query sequence
" -> doc

suppressMessages(library(tidyverse))
opts <- docopt::docopt(doc)

# Rank positions in the CyanoSeq lineage string. Six fields, k__ through g__,
# each prefixed; there is no species field to index.
RANK_KINGDOM <- 1
RANK_PHYLUM  <- 2
RANK_CLASS   <- 3
RANK_ORDER   <- 4
RANK_FAMILY  <- 5
RANK_GENUS   <- 6

# The same thresholds as the SILVA and GTDB paths, less the species tier, so a
# CyanoSeq label sits at the rank the identity supports on the same scale as the
# other two. ID_SPECIES has no counterpart here on purpose.
ID_GENUS  <- 94.5
ID_FAMILY <- 86

field <- function(ranks, i) {
  map_chr(ranks, \(r) if (length(r) >= i) r[[i]] else NA_character_)
}

# The modal value, taking the alphabetically first of any tie so the result does
# not depend on hit order. Same rule as code/parse_silva_hits.R.
modal <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  tb <- sort(table(x), decreasing = TRUE)
  sort(names(tb)[tb == tb[[1]]])[1]
}

tax <- read_tsv(opts[["--taxonomy"]], col_names = c("target", "lineage"),
                show_col_types = FALSE) |>
  mutate(ranks = str_split(str_remove(lineage, ";\\s*$"), ";")) |>
  transmute(target,
            domain = str_remove(field(ranks, RANK_KINGDOM), "^k__"),
            phylum = str_remove(field(ranks, RANK_PHYLUM),  "^p__"),
            class  = str_remove(field(ranks, RANK_CLASS),   "^c__"),
            order  = str_remove(field(ranks, RANK_ORDER),   "^o__"),
            family = str_remove(field(ranks, RANK_FAMILY),  "^f__"),
            genus  = str_remove(field(ranks, RANK_GENUS),   "^g__"))

hits <- read_tsv(opts[["--hits"]], col_names = FALSE, show_col_types = FALSE,
                 col_types = cols(.default = col_character(), X3 = col_double())) |>
  transmute(seq_key = str_extract(X1, "^\\S+"), target = X2, ident = X3) |>
  left_join(tax, by = "target")

missing <- sum(is.na(hits$genus))
if (missing) {
  message(sprintf("WARNING: %d hits whose accession is absent from the taxonomy table",
                  missing))
}

# --top_hits_only returns every hit tied at the best identity, so the tie set
# votes by plurality, as the SILVA path does.
taxa <- hits |>
  group_by(seq_key) |>
  filter(ident == max(ident)) |>
  summarise(ident  = first(ident),
            n_ties = n(),
            genus  = modal(genus),
            family = modal(family),
            order  = modal(order),
            class  = modal(class),
            phylum = modal(phylum),
            domain = modal(domain),
            .groups = "drop") |>
  mutate(
    rank = case_when(ident >= ID_GENUS  & !is.na(genus)  ~ "genus",
                     ident >= ID_FAMILY & !is.na(family) ~ "family",
                     !is.na(order)                       ~ "order",
                     .default                            = "unclassified"),
    # "<Genus> sp." rather than a bare genus, so the label reads the same way as
    # a genus-capped SILVA or GTDB label beside it in the dual columns.
    taxon = case_when(rank == "genus"   ~ str_c(genus, " sp."),
                      rank == "family"  ~ str_c(family, " (family)"),
                      rank == "order"   ~ str_c(order, " (order)"),
                      .default          = "unclassified")) |>
  select(seq_key, ident, n_ties, domain, phylum, class, order, family, genus,
         taxon, rank)

write_tsv(taxa, opts[["--out"]])

message(sprintf("%d sequences classified", nrow(taxa)))
taxa |> count(rank) |> arrange(desc(n)) |>
  pwalk(\(rank, n) message(sprintf("  %-12s %4d", rank, n)))
message(sprintf("tied hits per sequence: median %d, max %d",
                as.integer(median(taxa$n_ties)), max(taxa$n_ties)))
message(sprintf("identity to the best hit: min %.1f%%, median %.1f%%",
                min(taxa$ident), median(taxa$ident)))
