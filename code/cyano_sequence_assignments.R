# Shared derivation: unique cyanobacterial 16S sequences, and which one each
# culture resolved to.
#
# Sourced by the savont-era figure scripts. Builds:
#   seq_clusters   - one row per sequence in the resolved tree, with cluster_id
#   cluster_labels - one row per cluster (100% identity), with a readable name
#   cluster_reps   - the tip representing each cluster in the tree
#   cluster_tree   - the resolved tree pruned to one tip per unique sequence
#   assignments    - culture -> cluster, with evidence type and metadata

library(tidyverse)
library(ape)
library(ggtree)
library(igraph)

source("code/culture_metadata.R")

tree_file     <- "results/cyano_tree_with_savont/cyano_16S_with_savont.treefile"
clusters_file <- "results/cyano_tree_with_savont/sequence_clusters.tsv"
summary_file  <- "results/cyano_tree_with_savont/sample_cyano_summary.tsv"
miseq_file    <- "data/miseq_cyano_plot_long.rds"
feature_table_file <- "data/savont_merged_noTrim/merged_feature_table.tsv"
gtdb_hits_file     <- "data/cyano_consensus/cyano_seq_gtdb_hits.tsv"
silva_taxa_file    <- "data/cyano_consensus/cyano_seq_silva_taxa.tsv"
cyanoseq_taxa_file <- "data/cyano_consensus/cyano_seq_cyanoseq_taxa.tsv"
savont_seqs_file   <- "data/savont_merged_noTrim/merged_rep_seqs.fasta"

# Rooted on the non-photosynthetic outgroup, which is then dropped: it exists to
# place the root, not to occupy columns in figures about the cultures.
resolved_tree <- root_on_outgroup(read.tree(tree_file))

seq_clusters <- read_tsv(clusters_file, show_col_types = FALSE) |>
  mutate(tree_label = iqtree_label(seq_name)) |>
  filter(tree_label %in% resolved_tree$tip.label)

# ── One taxonomy for every sequence, from one database ───────────────────────
# Labels used to be drawn from whichever source a sequence happened to have:
# GTDB taxonomy for references, the species embedded in the header for the
# reference-guided consensus, and SILVA (via savont classify) for the ASVs.
# Mixing three databases and three formats made clades look internally
# inconsistent. Everything is now classified against the curated GTDB SSU
# database (rule classify_cyano_seqs), with rank capped by identity to the best
# hit using savont's thresholds so the two remain comparable.
# vsearch's blast6out truncates the query name at the first whitespace, exactly
# as Newick does, so this joins on the truncated form rather than the full
# header. Joining on the raw name silently left every space-containing savont
# ASV unclassified.
# Keeps the name gtdb_hits whichever database it came from: everything below
# joins on this object, and renaming it would mean editing the GTDB path for no
# gain. The SILVA table is pre-parsed by code/parse_silva_hits.R, because SILVA
# headers carry spaces and a different rank layout.
read_silva_taxa <- function() {
  read_tsv(silva_taxa_file, show_col_types = FALSE) |>
    select(seq_key, taxon, ident, phylum)
}

# CyanoSeq is cyanobacteria-only and genus-capped, so this table carries no
# species and no sequence that is not a cyanobacterium gets a usable hit. The
# phylum is still read, because is_noncyano() votes across whatever phyla the
# sources supply and CyanoSeq abstaining is itself informative.
read_cyanoseq_taxa <- function() {
  read_tsv(cyanoseq_taxa_file, show_col_types = FALSE) |>
    select(seq_key, taxon, ident, phylum)
}

read_gtdb_taxa <- function() {
  read_tsv(gtdb_hits_file, col_names = FALSE, show_col_types = FALSE) |>
    select(seq_key = X1, hit = X2, ident = X3) |>
    group_by(seq_key) |>
    slice_max(ident, n = 1, with_ties = FALSE) |>
    ungroup() |>
    mutate(
      lineage = str_remove(hit, "\\([^)]+\\)$"),
      genus   = str_split_i(lineage, ";", 6),
      species = str_remove(str_split_i(lineage, ";", 7), "^[^_]+_"),
      taxon = case_when(
        ident >= 99   ~ str_c(genus, " ", species),
        ident >= 94.5 ~ str_c(genus, " sp."),
        ident >= 86   ~ str_c(str_split_i(lineage, ";", 5), " (family)"),
        .default      = str_c(str_split_i(lineage, ";", 4), " (order)")
      ),
      taxon = str_replace_all(taxon, "_", " "),
      phylum = str_split_i(lineage, ";", 2)
    ) |>
    select(seq_key, taxon, ident, phylum)
}

gtdb_hits <- switch(
  TAXONOMY_SOURCE,
  gtdb  = read_gtdb_taxa(),
  silva = read_silva_taxa(),
  # One taxon column holding every name, joined in DUAL_TAGS order so the
  # letters dual_render() draws match the order they were put together in.
  # ident stays single-valued because cluster_labels uses it only to pick which
  # member names a cluster; SILVA drives that, since its identities are the ones
  # the SILVA labels rest on.
  both  = {
    # One table per database, its three columns suffixed with the database's
    # name so the join cannot collide, then joined on seq_key.
    parts <- map(DUAL_TAGS, \(src) switch(src,
                   silva    = read_silva_taxa(),
                   gtdb     = read_gtdb_taxa(),
                   cyanoseq = read_cyanoseq_taxa()) |>
                 rename_with(\(nm) str_c(nm, "_", src), c(taxon, ident, phylum)))
    joined <- reduce(parts, \(a, b) full_join(a, b, by = "seq_key"))
    # Built outside transmute(): inside the data mask the lambda's own argument
    # is shadowed by dplyr::src, which fails in a way that is hard to read.
    names <- map(DUAL_TAGS, \(src) coalesce(joined[[str_c("taxon_", src)]],
                                            "unclassified"))
    joined_taxon <- reduce(names, \(a, b) str_c(a, DUAL_SEP, b))
    transmute(joined,
              seq_key,
              taxon = joined_taxon,
              ident = coalesce(ident_silva, ident_gtdb),
              # Kept as separate columns rather than one verdict: the databases
              # can disagree about the phylum, and which of them objects is
              # worth being able to look up. CyanoSeq is left out of the vote:
              # it holds nothing but cyanobacteria, so it can never place a
              # sequence outside the phylum.
              phylum = coalesce(phylum_silva, phylum_gtdb),
              phylum_alt = phylum_gtdb)
  })

# SILVA and GTDB spell the phylum differently, and SILVA carries phyla GTDB has
# no name for, so the test is by name rather than by a shared code.
CYANO_PHYLA <- c("Cyanobacteriota", "Cyanobacteria")

# A sequence counts as non-cyanobacterial only when a database positively puts
# it in another phylum. No hit at all is not evidence against it: the one query
# whose SILVA hits were all chloroplast has no SILVA phylum, and GTDB places it
# in the Cyanobacteria.
is_noncyano <- function(d) {
  cols <- intersect(c("phylum", "phylum_alt"), names(d))
  if (!length(cols)) return(rep(FALSE, nrow(d)))
  Reduce(`|`, lapply(cols, \(k) !is.na(d[[k]]) & !d[[k]] %in% CYANO_PHYLA))
}

cluster_labels <- seq_clusters |>
  mutate(seq_key = str_extract(seq_name, "^\\S+")) |>
  left_join(gtdb_hits |> mutate(noncyano = is_noncyano(gtdb_hits)) |>
              select(seq_key, taxon, ident, noncyano), by = "seq_key") |>
  mutate(noncyano = coalesce(noncyano, FALSE)) |>
  group_by(cluster_id) |>
  summarise(
    n_seqs        = n(),
    has_ref       = any(seq_type == "gtdb_ref"),
    has_savont    = any(seq_type == "savont_asv"),
    # Highest-identity member names the cluster; members are identical anyway.
    cluster_taxon = coalesce(first(taxon[order(-ident)]), "unclassified"),
    cluster_ident = suppressWarnings(max(ident, na.rm = TRUE)),
    noncyano      = any(noncyano),
    .groups = "drop"
  ) |>
  mutate(cluster_ident = if_else(is.finite(cluster_ident), cluster_ident, NA_real_),
         cluster_label = str_c(cluster_taxon, " [c", cluster_id, "]"),
         cluster_genus = lump_genus(genus_word(cluster_taxon)))

# One tip per cluster, taking the LONGEST member. Length variants are collapsed
# into the sequence they match, so the longest is the one that actually contains
# the others; DECIPHER's cluster centre carries no such guarantee.
cluster_reps <- seq_clusters |>
  arrange(cluster_id, desc(seq_length), desc(is_center)) |>
  group_by(cluster_id) |>
  slice_head(n = 1) |>
  ungroup() |>
  select(cluster_id, rep_label = tree_label) |>
  left_join(cluster_labels, by = "cluster_id")

# Clusters a figure drops under --cyano-only, by cluster id.
NONCYANO_CLUSTERS <- cluster_labels$cluster_id[cluster_labels$noncyano]

cluster_tree <- keep.tip(resolved_tree, cluster_reps$rep_label)
cluster_tree$tip.label <- cluster_reps$cluster_label[match(cluster_tree$tip.label,
                                                          cluster_reps$rep_label)]

# ── Which cluster did each culture land in? ───────────────────────────────────
sample_summary <- read_tsv(summary_file, show_col_types = FALSE)

# One representative sequencing run per culture. Metagenomes win outright where
# they exist -- they are far deeper than the amplicon runs (hundreds of x across
# the whole 16S, against a median of ~276 reads) -- and only then does read count
# break ties within a platform.
rep_samples <- sample_summary |>
  mutate(platform = coalesce(platform, "Nanopore"),
         is_mg = platform == "Metagenome") |>
  # A rerun sample is named "rerun_GB227_9": strip both the prefix AND the
  # trailing replicate index, or the culture becomes "GB227_9" and is split from
  # its own non-rerun samples. Only rerun ids get the suffix stripped, so real
  # names are untouched.
  mutate(culture_name = if_else(
    str_starts(sample_id, "rerun_"),
    str_remove(str_remove(sample_id, "^rerun_"), "_[0-9]+$"),
    sample_id)) |>
  # A strain sequenced under two names contributes only the name chosen on
  # evidence (same_strain, culture_metadata.R).
  drop_set_aside() |>
  group_by(culture_name) |>
  arrange(desc(is_mg), desc(n_cyano_reads), .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup()

# Reference each culture was assigned by mapping alone (the "old" placement).
mapped_refs <- rep_samples |>
  filter(!is.na(ref_accession)) |>
  select(culture_name, ref_accession, ref_genus, ref_taxonomy, n_cyano_reads)

# Nanopore: prefer savont ASVs, fall back to the reference-guided consensus
# (which is the bare reference when no variants were resolved).
nanopore_assignments <- rep_samples |>
  mutate(
    evidence = case_when(
      # A metagenome culture has no savont ASVs (no amplicons were sequenced),
      # so it is always the reference-guided consensus -- variant-called where
      # variants were found, the bare reference otherwise.
      is_mg & has_variant_call ~ "metagenome consensus",
      is_mg                    ~ "reference only",
      has_savont_cyano ~ "savont ASV",
      has_variant_call ~ "variant-called consensus",
      has_consensus    ~ "reference only",
      .default = NA_character_
    ),
    cluster_id = if_else(!is_mg & has_savont_cyano, savont_cluster_ids,
                         as.character(consensus_cluster))
  ) |>
  filter(!is.na(cluster_id), !is.na(evidence)) |>
  separate_longer_delim(cluster_id, ";") |>
  mutate(cluster_id = as.integer(cluster_id)) |>
  filter(!is.na(cluster_id)) |>
  transmute(culture_name, cluster_id, evidence,
            seq_platform = if_else(is_mg, "Metagenome", "Nanopore"))

# MiSeq: no per-culture full-length sequence, so each culture sits at the cluster
# holding the GTDB reference its ASV best matched.
ref_accession_to_cluster <- seq_clusters |>
  filter(seq_type == "gtdb_ref") |>
  transmute(cluster_id,
            ref_accession = str_extract(seq_name, "(?<=\\()[^)]+(?=\\))")) |>
  distinct()

miseq_assignments <- read_rds(miseq_file) |>
  filter(!is.na(Species)) |>
  group_by(Name) |>
  slice_max(abund, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(culture_name = Name,
            ref_accession = str_remove_all(Species, ".*\\(|\\)")) |>
  drop_set_aside() |>
  inner_join(ref_accession_to_cluster, by = "ref_accession") |>
  transmute(culture_name, cluster_id,
            # These cultures DO have ASVs called from their own data; this tree
            # just has no MiSeq tips to put them on, so they are drawn at the
            # reference their ASV matched best. That is a different situation
            # from a nanopore culture that yielded no ASV and no variants, so it
            # gets its own label rather than being folded into "reference only".
            evidence = "MiSeq ASV (at best reference)", seq_platform = "MiSeq")

# Nanopore wins wherever a culture was sequenced both ways.
# Clusters whose sequences vsearch could not orient never entered the alignment,
# so they have no tip in the tree and cannot be plotted. sample_cyano_summary.tsv
# still references them, so drop them here and say how many went.
add_culture_metadata <- function(d, what) {
  out <- d |>
    distinct() |>
    left_join(cluster_labels |> select(cluster_id, cluster_label), by = "cluster_id") |>
    add_collab_columns()

  dropped <- out |> filter(is.na(cluster_label))
  if (nrow(dropped) > 0) {
    cat(sprintf("  %s: dropped %d placement(s) across %d culture(s) with no tip in the tree\n",
                what, nrow(dropped), n_distinct(dropped$culture_name)))
  }

  out |> filter(!is.na(cluster_label))
}

# Every sequence a culture yielded. A culture with several cyanobacterial ASVs
# appears more than once — right for the heatmaps, which show all of them.
assignments <- bind_rows(
    nanopore_assignments,
    anti_join(miseq_assignments, nanopore_assignments, by = "culture_name")
  ) |>
  add_culture_metadata("all cyano ASVs")

# ── One sequence per culture ─────────────────────────────────────────────────
# For "where did this culture end up", a culture needs a single placement, so
# take its most abundant cyanobacterial ASV rather than all of them.
asv_to_cluster <- seq_clusters |>
  filter(seq_type == "savont_asv", !is.na(asv_id)) |>
  distinct(asv_id, cluster_id)

dominant_savont <- read_feature_table(feature_table_file) |>
  pivot_longer(-asv_id, names_to = "sample_key", values_to = "count") |>
  filter(count > 0) |>
  inner_join(asv_to_cluster, by = "asv_id") |>
  inner_join(rep_samples |> select(sample_key, culture_name), by = "sample_key") |>
  group_by(culture_name) |>
  slice_max(count, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(culture_name, cluster_id, evidence = "savont ASV",
            seq_platform = "Nanopore")

# Metagenome cultures reach this path too: they have a reference-guided consensus
# and no savont ASVs, so the evidence/platform labels must match the ones
# nanopore_assignments assigns, or the 19 metagenome cultures silently show up as
# Nanopore in every figure built on primary_assignments.
primary_nanopore <- rep_samples |>
  filter(!is.na(consensus_cluster)) |>
  transmute(culture_name,
            cluster_id = as.integer(consensus_cluster),
            evidence = case_when(
              is_mg & has_variant_call ~ "metagenome consensus",
              is_mg                    ~ "reference only",
              has_variant_call         ~ "variant-called consensus",
              .default                 = "reference only"
            ),
            seq_platform = if_else(is_mg, "Metagenome", "Nanopore")) |>
  anti_join(dominant_savont, by = "culture_name") |>
  bind_rows(dominant_savont)

primary_assignments <- bind_rows(
    primary_nanopore,
    anti_join(miseq_assignments, primary_nanopore, by = "culture_name")
  ) |>
  add_culture_metadata("most abundant cyano")

walk2(same_strain$set_aside, same_strain$use,
      \(a, u) cat(sprintf("same strain: %s set aside in favour of %s\n", a, u)))
cat(sprintf("%d unique sequences in tree (from %d tips); %d cultures placed (%d rows, %d primary)\n",
            Ntip(cluster_tree), Ntip(resolved_tree),
            n_distinct(assignments$culture_name),
            nrow(assignments), nrow(primary_assignments)))

# ── Evidence that a culture is not a single cyanobacterium ───────────────────
# A genome carries several rRNA operons and they are not always identical, so a
# handful of ASVs from one strain is expected. Beyond that, extra ASVs point at
# more than one organism.
#
#   multiple genera  - different cyanobacterial genera in one culture; strong
#   multiple species - one genus but several species, or more ASVs than operon
#                      variation can explain; suggestive
#
# Taxonomy here is the same uniform GTDB assignment used for the tree labels, so
# these counts and the figure labels cannot disagree.
MAX_OPERON_ASVS <- 4   # cyanobacteria typically carry 1-4 rRNA operons

# Finding one taxon is only evidence of a pure culture if there was enough depth
# to have seen a second one. savont needs --min-cluster-size 12 reads to call an
# ASV at all, so at 120 total cyanobacterial reads a strain present at 10% would
# have produced its own ASV. Below that, a single taxon means "nothing else was
# detectable", not "nothing else is there" -- reported as insufficient evidence
# rather than as a clean culture.
MIN_ASV_READS      <- 12
DETECTABLE_MINOR   <- 0.10
CONFIDENT_DEPTH    <- MIN_ASV_READS / DETECTABLE_MINOR

asv_taxonomy <- cluster_labels |> select(cluster_id, cluster_taxon, cluster_genus)

# One row per culture-ASV, both platforms, with the sequence so identity can be
# measured. Nanopore ASVs are full length; MiSeq are ~250 bp of V4. Pairs are
# only ever formed within a culture, so the two are never compared.
nanopore_asvs <- read_feature_table(feature_table_file) |>
  pivot_longer(-asv_id, names_to = "sample_key", values_to = "count") |>
  filter(count > 0) |>
  inner_join(asv_to_cluster, by = "asv_id") |>          # cyanobacterial ASVs only
  inner_join(rep_samples |> select(sample_key, culture_name), by = "sample_key") |>
  left_join(asv_taxonomy, by = "cluster_id") |>
  transmute(culture_name, asv = asv_id, count,
            taxon = cluster_taxon, genus = as.character(cluster_genus))

savont_seqs <- Biostrings::readDNAStringSet(savont_seqs_file)
nanopore_seq <- tibble(asv = names(savont_seqs), seq = as.character(savont_seqs))

miseq_counts <- read_tsv("data/asv_table.tsv", show_col_types = FALSE) |>
  select(ASV, any_of(unique(read_rds(miseq_file)$culture))) |>
  pivot_longer(-ASV, names_to = "culture", values_to = "count") |>
  filter(count > 0)

miseq_raw <- read_rds(miseq_file) |>
  filter(abund > 0, !is.na(Species)) |>
  # GTDB species here are underscore-separated, so the genus is the first
  # underscore field; word() splits on whitespace and would return the lot.
  mutate(taxon = str_remove(Species, "\\s*\\(.*"),
         genus = str_split_i(taxon, "_", 1)) |>
  left_join(miseq_counts, by = c("ASV", "culture"))

miseq_asvs <- miseq_raw |>
  transmute(culture_name = Name, asv = as.character(asv_hash),
            count = replace_na(count, 0L), taxon, genus) |>
  drop_set_aside()

culture_asvs <- bind_rows(
    nanopore_asvs,
    anti_join(miseq_asvs, nanopore_asvs, by = "culture_name")
  ) |>
  filter(count > 0)

asv_seq <- bind_rows(nanopore_seq,
                     miseq_raw |> distinct(asv = as.character(asv_hash), seq = ASV)) |>
  distinct(asv, .keep_all = TRUE)

# ── Group ASVs that belong to the same organism ──────────────────────────────
# Approach 1: ASVs that recur together across independent cultures at a stable
# ratio are operons of one genome -- two organisms would not hold a fixed
# proportion across separate isolations. This catches divergent operons (the
# Dolichospermum pair sits at 96% identity) that no identity rule would merge.
#
# Approach 2, for whatever approach 1 cannot reach (pairs seen in too few
# cultures): ASVs >99% identical within a culture are called one strain. Kept
# strict deliberately -- within- and between-organism identities overlap in V4,
# so a loose threshold here would merge genuinely different organisms.
MIN_SHARED_CULTURES <- 3
RATIO_CV_MAX        <- 0.25
SAME_STRAIN_ANI     <- 99

cooccurring <- culture_asvs |>
  group_by(culture_name) |>
  filter(n() > 1) |>
  summarise(p = list(as_tibble(t(combn(sort(asv), 2)), .name_repair = ~c("a","b"))),
            .groups = "drop") |>
  unnest(p) |>
  left_join(culture_asvs |> transmute(culture_name, a = asv, ca = count),
            by = c("culture_name","a")) |>
  left_join(culture_asvs |> transmute(culture_name, b = asv, cb = count),
            by = c("culture_name","b")) |>
  mutate(ratio = ca / (ca + cb))

linked_ratio <- cooccurring |>
  group_by(a, b) |>
  summarise(n_cultures = n(), cv = sd(ratio) / mean(ratio), .groups = "drop") |>
  filter(n_cultures >= MIN_SHARED_CULTURES, !is.na(cv), cv < RATIO_CV_MAX)

pair_ani <- cooccurring |>
  distinct(a, b) |>
  anti_join(linked_ratio, by = c("a","b")) |>      # only what approach 1 missed
  left_join(asv_seq |> transmute(a = asv, sa = seq), by = "a") |>
  left_join(asv_seq |> transmute(b = asv, sb = seq), by = "b") |>
  filter(!is.na(sa), !is.na(sb)) |>
  rowwise() |>
  mutate(ani = pwalign::pid(pwalign::pairwiseAlignment(Biostrings::DNAString(sa),
                                                       Biostrings::DNAString(sb),
                                                       type = "global"))) |>
  ungroup()

linked_ani <- pair_ani |> filter(ani > SAME_STRAIN_ANI) |> select(a, b)

links <- bind_rows(linked_ratio |> select(a, b), linked_ani) |> distinct()

cat(sprintf("ASV grouping: %d pairs linked by stable ratio, %d more by >%g%% ANI\n",
            nrow(linked_ratio), nrow(linked_ani), SAME_STRAIN_ANI))

# Components are global, not per culture. Evidence that two ASVs are operons of
# one genome holds wherever those ASVs turn up, so the grouping has to be shared:
# the Dolichospermum trio is only connected through a third ASV, and resolving
# each culture in isolation left that link broken in every culture where the
# bridging ASV happened to be absent.
organism_graph <- igraph::graph_from_data_frame(
  links, directed = FALSE, vertices = tibble(name = unique(culture_asvs$asv)))
asv_organism <- tibble(asv = igraph::V(organism_graph)$name,
                       organism = igraph::components(organism_graph)$membership)

culture_composition <- culture_asvs |>
  left_join(asv_organism, by = "asv") |>
  # Each organism is named for its most abundant ASV.
  group_by(culture_name, organism) |>
  mutate(org_taxon = taxon[which.max(count)],
         org_genus = genus[which.max(count)]) |>
  group_by(culture_name) |>
  summarise(n_cyano_asvs = n_distinct(asv),
            n_organisms  = n_distinct(organism),
            n_genera     = n_distinct(org_genus, na.rm = TRUE),
            n_species    = n_distinct(org_taxon, na.rm = TRUE),
            cyano_reads  = sum(count),
            .groups = "drop") |>
  mutate(mixture = case_when(
    n_genera > 1                   ~ "multiple genera",
    n_organisms > 1                ~ "multiple species/ASVs",
    cyano_reads >= CONFIDENT_DEPTH ~ "single strain",
    .default = "insufficient evidence"
  ))

# ── Purity for the metagenome cultures, from the mapping ─────────────────────
# These have no savont ASVs, so the ASV-based test above cannot reach them.
# Read counts per cyanobacterial reference stand in, aggregated to GENUS: the
# dominant genus takes 90-99.8% of cyanobacterial reads in these libraries and
# everything else is <=2.5% noise, so a second genus is unambiguous.
#
# Species is deliberately NOT assessed. 150 bp reads cannot separate 16S that
# differs by a few bases, so a pure Microcystis culture spreads its reads over
# five Microcystis species at 8-18% apiece. Calling that "multiple species"
# would flag nearly every metagenome culture on an artifact, so these cultures
# get a "single genus" verdict that deliberately claims less than the ASV-based
# "single strain".
MG_MIN_GENUS_FRACTION <- 0.10   # a second genus must draw >=10% of cyano reads
MG_MIN_GENUS_READS    <- 50     # ...and this many reads, so noise cannot qualify

mg_count_files <- list.files("data/cyano_consensus_mg",
                             pattern = "_cyano_read_counts\\.tsv$",
                             recursive = TRUE, full.names = TRUE)

mg_composition <- map_dfr(mg_count_files, \(f) {
  read_tsv(f, col_names = c("ref", "n"), col_types = "ci", show_col_types = FALSE) |>
    mutate(culture_name = basename(dirname(f)))
}) |>
  drop_set_aside() |>
  mutate(genus = str_split_i(str_remove(ref, "\\([^)]+\\)$"), ";", 6)) |>
  group_by(culture_name, genus) |>
  summarise(n = sum(n), .groups = "drop_last") |>
  mutate(frac = n / sum(n)) |>
  ungroup() |>
  group_by(culture_name) |>
  summarise(
    cyano_reads = sum(n),
    n_genera    = sum(frac >= MG_MIN_GENUS_FRACTION & n >= MG_MIN_GENUS_READS),
    .groups = "drop"
  ) |>
  mutate(mixture      = if_else(n_genera > 1, "multiple genera", "single genus"),
         n_cyano_asvs = NA_integer_,
         n_organisms  = NA_integer_,
         n_species    = NA_integer_)

cat(sprintf("metagenome purity: %s\n",
            str_c(names(table(mg_composition$mixture)), "=",
                  table(mg_composition$mixture), collapse = ", ")))

# Metagenome cultures supersede the ASV-based verdict wherever both exist, the
# same precedence used for placement.
culture_composition <- bind_rows(
    mg_composition |> select(any_of(names(culture_composition))),
    anti_join(culture_composition, mg_composition, by = "culture_name")
  )

cat(sprintf("mixture flags: %s\n",
            str_c(names(table(culture_composition$mixture)), "=",
                  table(culture_composition$mixture), collapse = ", ")))
