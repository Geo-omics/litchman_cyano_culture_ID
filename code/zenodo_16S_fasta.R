#!/usr/bin/env Rscript
# One representative 16S sequence per trait-measured isolate, for the Zenodo
# archive and as the basis for a GenBank submission.
#
# Record ids are isolate_name, not culture_name: isolate_name is what the
# manuscript and Table 1 use, it is what the SRA BioSample sample_name holds,
# and culture_name carries inconsistent leading zeros (2SB326 vs 02SB326).
# Every id written here is expected to match a BioSample, which is what lets
# the GenBank records be linked to the deposit; the check below enforces it
# when the BioSample table is supplied.
#
# Reference-only isolates are dropped: for those the "sequence" is the
# best-matching GTDB reference, not anything reconstructed from the isolate's
# own reads, so depositing it would attribute a reference sequence to a
# culture. Fig. 2 marks them with a double dagger.
#
# Which isolates those are is decided on method_short, NOT on the `evidence`
# column of miseq_tree_placements.R. The two disagree on three metagenomes
# (EBC150, EBU137, EBU149): `evidence` calls them "reference only" because
# zero variants were called, but each has 23,000-44,000 cyanobacterial reads,
# so the consensus equals the reference as an empirical result rather than for
# want of data. method_short keeps them, and matches what the figure marks.
#
# Sequences come from the alignment the tree was built from, de-gapped, plus
# the MiSeq ASV fasta for the V4 fragments. Taking them from the alignment
# rather than from the pre-alignment fasta means the labels are already the
# iqtree_label() form that `placements` joins on.
#
# Reads  : the clade membership written by culture_origin_stacked.R --clades,
#          the tree alignment, the MiSeq ASV fasta, and optionally the
#          BioSample attribute table to check ids against
# Writes : a fasta, one record per isolate

"Representative 16S sequence per trait-measured isolate.

Usage:
  zenodo_16S_fasta.R --clades=<tsv> --alignment=<fasta> --miseq=<fasta> --out=<fasta> [--biosamples=<tsv>]

Options:
  --clades=<tsv>       per-culture clade membership from culture_origin_stacked.R
  --alignment=<fasta>  the alignment the 16S tree was built from
  --miseq=<fasta>      MiSeq cyanobacterial ASVs
  --out=<fasta>        output fasta
  --biosamples=<tsv>   SRA BioSample attributes; if given, every record id must
                       appear in its sample_name column
" -> doc

suppressMessages(library(tidyverse))
suppressMessages(library(ape))
opts <- docopt::docopt(doc)

setwd(here::here())
source("code/miseq_tree_placements.R")
# Attached only now: Biostrings masks dplyr::first, which the sourced
# assignment code relies on.
suppressMessages(library(Biostrings))

meta <- read_tsv(opts$clades, show_col_types = FALSE) |>
  filter(in_analysis) |>
  select(culture_name, method_short, group_b_97, clade_taxa) |>
  distinct()

keep <- placements |>
  filter(in_analysis, is.na(duplicate_of)) |>
  inner_join(meta, by = "culture_name") |>
  filter(!str_detect(method_short, "-ref$")) |>
  arrange(isolate_name)

cat(sprintf("%d isolates kept of %d trait-measured (%d reference-only dropped)\n",
            nrow(keep), nrow(distinct(meta, culture_name)),
            nrow(distinct(meta, culture_name)) - nrow(keep)))

aln <- readDNAStringSet(opts$alignment)
mis <- readDNAStringSet(opts$miseq)
names(aln) <- iqtree_label(names(aln))
names(mis) <- iqtree_label(names(mis))
aln  <- DNAStringSet(gsub("-", "", as.character(aln)))
pool <- c(aln, mis)
pool <- pool[!duplicated(names(pool))]

missing <- setdiff(keep$tree_label, names(pool))
if (length(missing)) {
  stop("no sequence for ", length(missing), " tree label(s): ",
       str_c(head(missing, 5), collapse = ", "))
}

seqs <- pool[keep$tree_label]
names(seqs) <- str_glue(
  "{keep$isolate_name} genus={word(keep$clade_taxa, 1)} ",
  "cluster_97=c97_{keep$group_b_97} site=\"{keep$site_label}\" ",
  "platform={keep$seq_platform} method={keep$method_short} length={width(seqs)}")

if (!is.null(opts$biosamples)) {
  bs  <- read_tsv(opts$biosamples, show_col_types = FALSE)$sample_name
  gap <- setdiff(keep$isolate_name, bs)
  if (length(gap)) {
    stop(length(gap), " isolate(s) have no BioSample: ",
         str_c(head(gap, 5), collapse = ", "))
  }
  cat(sprintf("all %d ids matched a BioSample\n", nrow(keep)))
}

dir.create(dirname(opts$out), showWarnings = FALSE, recursive = TRUE)
writeXStringSet(seqs, opts$out, width = 80)

cat(sprintf("wrote %d records, %d distinct sequences, %d-%d bp\n",
            length(seqs), n_distinct(as.character(seqs)),
            min(width(seqs)), max(width(seqs))))
