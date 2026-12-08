#!/usr/bin/env Rscript
# Turn raw SILVA vsearch hits into one taxon per sequence.
#
# The GTDB path needs no step like this: its headers are a single whitespace-free
# token, so vsearch's blast6out carries the whole lineage and
# cyano_sequence_assignments.R parses it inline. SILVA v144 is formatted for
# DADA2 -- ranks separated by ";" with a trailing ";" and no accession -- and a
# few headers contain spaces, so the classify rule runs with --notrunclabels and
# the parsing happens here instead, leaving an inspectable intermediate.
#
# Reads  : the blast6out produced by rule classify_cyano_seqs_silva
# Writes : seq_key, ident, n_ties, genus, species, taxon, rank

"Parse SILVA vsearch hits into one taxon per sequence.

Usage:
  parse_silva_hits.R --hits=<tsv> --out=<tsv>

Options:
  --hits=<tsv>   vsearch --blast6out from classify_cyano_seqs_silva
  --out=<tsv>    output table, one row per query sequence
" -> doc

suppressMessages(library(tidyverse))
opts <- docopt::docopt(doc)

# Rank positions. v144 inserts a kingdom rank that GTDB has no equivalent for,
# so genus is field 7 here against GTDB's field 6. Depth varies (Chloroplast and
# Mitochondria records stop at 5), hence everything below is read by depth and
# never by a fixed position.
RANK_PHYLUM  <- 3   # Cyanobacteriota
RANK_CLASS   <- 4   # Cyanophyceae
RANK_ORDER   <- 5   # Nostocales
RANK_FAMILY  <- 6   # Nostocaceae
RANK_GENUS   <- 7   # Dolichospermum
RANK_EPITHET <- 8   # circinale

# Rank thresholds, identical to the GTDB path so the two label sets stay
# comparable: only the reference database differs.
ID_SPECIES <- 99
ID_GENUS   <- 94.5
ID_FAMILY  <- 86

# SILVA's nr99 set is full of genus-only and "uncultured" records, so for many
# of our sequences the closest reference carries no species name at all -- at
# 100% identity in several cases. Rather than leave those at "<Genus> sp.", the
# species is taken from the nearest reference that does carry one, as long as
# that reference is still within ID_SPECIES_MIN. The identity of the record the
# name came from is reported in species_ident, which is the number to quote: it
# can be lower than ident, the identity to the closest reference overall.
#
# This floor governs species naming generally, not just the fallback. Applying
# it only where the best hit happened to be unnamed would mean a sequence whose
# own best hit names a species at 98.5% stayed genus-level while a neighbour
# with a genus-only best hit took a species name from an equally distant record.
ID_SPECIES_MIN <- 97

field <- function(ranks, i) map_chr(ranks, \(r) if (length(r) >= i) r[[i]] else NA_character_)

# SILVA genus fields are not always a bare genus: v144 carries clade qualifiers
# ("Sphaerospermopsis--other", "Prochlorococcus--other") and occasionally a
# strain inside the genus field ("Cuspidothrix LMECYA 163"). Left alone these
# reach the figures as column headers like "Cuspidothrix LMECYA 163
# issatschenkoi". Strip the qualifier and keep the genus itself -- two words for
# a Candidatus name, otherwise one. Multi-genus names are single hyphenated
# tokens in SILVA ("Allorhizobium-Neorhizobium-..."), so taking the first word
# does not truncate them.
clean_genus <- function(g) {
  g <- str_remove(g, "--.*$")
  if_else(str_detect(g, "^Candidatus "), word(g, 1, 2), word(g, 1))
}

# The modal value, taking the alphabetically first of any tie so the result does
# not depend on hit order.
modal <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  tb <- sort(table(x), decreasing = TRUE)
  sort(names(tb)[tb == tb[[1]]])[1]
}

hits_raw <- read_tsv(opts[["--hits"]], col_names = FALSE, show_col_types = FALSE,
                     col_types = cols(.default = col_character(), X3 = col_double()))

hits <- hits_raw |>
  transmute(
    # --notrunclabels leaves the full query header, so the key is trimmed here
    # instead. It matches the key cluster_labels joins on.
    seq_key = str_extract(X1, "^\\S+"),
    target  = X2,
    ident   = X3
  ) |>
  mutate(
    ranks   = str_split(str_remove(target, ";\\s*$"), ";"),
    domain  = field(ranks, 1),
    phylum  = field(ranks, RANK_PHYLUM),
    class   = field(ranks, RANK_CLASS),
    order   = field(ranks, RANK_ORDER),
    family  = field(ranks, RANK_FAMILY),
    genus   = clean_genus(field(ranks, RANK_GENUS)),
    epithet = field(ranks, RANK_EPITHET)
  )

# SILVA carries plastid and mitochondrial 16S, which GTDB does not. Those
# references genuinely win hits from some of our sequences, so they are dropped
# to keep the taxon table prokaryotic -- but the fact that they won is itself
# worth recording, because a sequence whose closest relative in SILVA is a
# chloroplast is most likely plastid 16S from a eukaryotic alga in the culture,
# which a GTDB-only search cannot say at all.
hits <- hits |>
  mutate(is_organelle = map_lgl(ranks, \(r) any(r %in% c("Chloroplast", "Mitochondria"))),
         is_prok      = domain %in% c("Bacteria", "Archaea"))

organelle_best <- hits |>
  group_by(seq_key) |>
  filter(ident == max(ident)) |>
  summarise(organelle_best = all(is_organelle), .groups = "drop")

message(sprintf("hits: %d; dropped %d organelle and %d non-prokaryotic",
                nrow(hits), sum(hits$is_organelle), sum(!hits$is_prok)))
message(sprintf("%d sequences whose single best SILVA hit is an organelle",
                sum(organelle_best$organelle_best)))
hits <- hits |> filter(is_prok, !is_organelle)

# A species label is genus + epithet. Anything that is not a plain epithet
# ("sp.", "uncultured", a strain code) leaves the species unset, and the rank cap
# then falls back to genus.
hits <- hits |>
  mutate(
    epithet = if_else(str_detect(coalesce(epithet, ""), "^[a-z][a-z-]+$") &
                        !epithet %in% c("sp", "spp", "cf", "aff", "bacterium",
                                        "cyanobacterium", "archaeon", "uncultured"),
                      epithet, NA_character_),
    species = if_else(!is.na(genus) & !is.na(epithet), str_c(genus, " ", epithet), NA_character_)
  )

# Several references often tie at the best identity. The tie set votes by
# plurality -- the commonest species among the tied hits that carry one wins,
# however thin its lead -- matching the plurality rule the clade labels use.
# modal() breaks a dead heat alphabetically, so the result does not depend on
# hit order. Only a tie set where no hit carries a species leaves it unset.
# The nearest reference carrying a species, which may sit below the best hit.
named_fallback <- hits |>
  filter(!is.na(species)) |>
  group_by(seq_key) |>
  filter(ident == max(ident)) |>
  summarise(fb_species = modal(species), fb_ident = first(ident), .groups = "drop")

taxa <- hits |>
  group_by(seq_key) |>
  filter(ident == max(ident)) |>
  summarise(
    ident        = first(ident),
    n_ties       = n(),
    n_with_sp    = sum(!is.na(species)),
    top_species  = modal(species),
    n_top_sp     = sum(species == modal(species), na.rm = TRUE),
    genus        = modal(genus),
    family       = modal(family),
    order        = modal(order),
    class        = modal(class),
    phylum       = modal(phylum),
    domain       = modal(domain),
    .groups      = "drop"
  ) |>
  left_join(named_fallback, by = "seq_key") |>
  mutate(
    # The tied best hits name the species where they can; otherwise the nearest
    # reference that does, and species_ident says which it was.
    species        = coalesce(top_species, fb_species),
    species_ident  = if_else(!is.na(top_species), ident, fb_ident),
    species_source = case_when(!is.na(top_species) ~ "best_hit",
                               !is.na(fb_species)  ~ "nearest_named",
                               .default            = NA_character_),
    rank = case_when(
      !is.na(species) & species_ident >= ID_SPECIES_MIN ~ "species",
      ident >= ID_GENUS   & !is.na(genus)   ~ "genus",
      ident >= ID_FAMILY  & !is.na(family)  ~ "family",
      !is.na(order)                         ~ "order",
      .default                              = "unclassified"
    ),
    taxon = case_when(
      rank == "species" ~ species,
      rank == "genus"   ~ str_c(genus, " sp."),
      rank == "family"  ~ str_c(family, " (family)"),
      rank == "order"   ~ str_c(order, " (order)"),
      .default          = "unclassified"
    )
  ) |>
  left_join(organelle_best, by = "seq_key") |>
  mutate(species = if_else(rank == "species", species, NA_character_),
         species_ident = if_else(rank == "species", species_ident, NA_real_),
         species_source = if_else(rank == "species", species_source, NA_character_)) |>
  select(seq_key, ident, n_ties, domain, phylum, class, order, family, genus,
         species, species_ident, species_source, taxon, rank, organelle_best)

write_tsv(taxa, opts[["--out"]])

message(sprintf("%d sequences classified", nrow(taxa)))
taxa |> count(rank) |> arrange(desc(n)) |>
  pwalk(\(rank, n) message(sprintf("  %-12s %4d", rank, n)))
message(sprintf("tied hits per sequence: median %d, max %d",
                as.integer(median(taxa$n_ties)), max(taxa$n_ties)))
message(sprintf("species names: %d from the best hits, %d from the nearest named reference",
                sum(taxa$species_source == "best_hit", na.rm = TRUE),
                sum(taxa$species_source == "nearest_named", na.rm = TRUE)))
if (any(taxa$species_source == "nearest_named", na.rm = TRUE)) {
  fb <- taxa$species_ident[which(taxa$species_source == "nearest_named")]
  message(sprintf("  identity to the named reference: min %.1f%%, median %.1f%%",
                  min(fb), median(fb)))
}

# Printed rather than merely counted: these are the sequences most likely to be
# plastid rather than cyanobacterial, and they are worth eyeballing.
if (any(taxa$organelle_best)) {
  message("sequences whose best SILVA hit was an organelle (labelled from the best prokaryotic hit):")
  taxa |> filter(organelle_best) |>
    pwalk(\(seq_key, ident, taxon, ...) message(sprintf("  %-70s %5.1f%%  -> %s",
                                                        str_trunc(seq_key, 70), ident, taxon)))
}
