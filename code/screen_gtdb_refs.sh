#!/usr/bin/env bash
# Screen the GTDB SSU database for taxonomically inconsistent 16S references.
#
# The database contains entries whose label disagrees with their sequence — e.g.
# a "Stercorousia" (Cyanobacteria) that is 99.7% identical to a Spirochaete, and
# "Aulosira"/"Nodularia" (real Nostocalean genus names) carrying Proteobacterial
# and Bacteroidetal sequence. These matter here because select_cyano_ref picks
# the reference with the most reads *among headers matching /Cyanobacteria/*, so
# a mislabelled entry in that set can be chosen as a culture's reference and
# produce a meaningless consensus.
#
# Two searches, both restricted to the cyanobacterial subset:
#   1. cyano vs cyano  - a reference unrelated to every other cyanobacterium is
#                        suspect (it is probably not a cyanobacterium)
#   2. cyano vs all    - identifies which phylum it really belongs to, and finds
#                        the inverse case: non-cyano-labelled references that are
#                        suspiciously similar to cyanobacteria
#
# Writes raw hits to data/reference/gtdb_screen/; code/flag_suspect_refs.R turns
# them into the suspect table and the exclusion list.

set -euo pipefail

cd /nfs/turbo/lsa-gdick2/geomicro/data2/kiledal/projects/2023_dolicho_litchman

GTDB=data/reference/GTDB_bac120_arc53_ssu_r207_fullTaxo.fa
OUT=data/reference/gtdb_screen
THREADS=${THREADS:-32}

mkdir -p "$OUT"

grep '>.*Cyanobacteria' "$GTDB" | sed 's/^>//' > "$OUT/cyano_ids.txt"
samtools faidx "$GTDB" -r "$OUT/cyano_ids.txt" > "$OUT/cyano_refs.fasta"

echo "screening $(grep -c '>' "$OUT/cyano_refs.fasta") cyanobacterial references"

# 1. within the cyanobacterial subset
vsearch --usearch_global "$OUT/cyano_refs.fasta" --db "$OUT/cyano_refs.fasta" \
    --self --id 0.5 --maxaccepts 0 --maxrejects 0 \
    --blast6out "$OUT/cyano_self.tsv" --threads "$THREADS"

# 2. against the whole database
vsearch --usearch_global "$OUT/cyano_refs.fasta" --db "$GTDB" \
    --id 0.95 --maxaccepts 200 --maxrejects 200 \
    --blast6out "$OUT/cyano_vs_all.tsv" --threads "$THREADS"

echo "screen complete; run code/flag_suspect_refs.R next"
