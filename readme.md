# Litchman lab culture identification by 16S sequencing

This repository contains code used to process 16S sequencing data for identifying the taxonomy of cyanobacterial cultures, to place those sequences in a phylogeny, and to produce the manuscript figures.

There are three data types, processed differently:

-   Earlier 16S data produced at the UM microbiome core on an Illumina MiSeq. V4 primers used.

    -   This data is processed with DADA2 following standard protocols.

-   16S sequences from shallow nanopore sequencing at Plasmidsaurus. Full length primers used.

    -   This data is processed with more bespoke methods: read mapping to 16S references, variant calling against the mapped reference, and ASV inference with savont where the reads support it.

-   Shotgun metagenomes of a subset of cultures.

    -   16S is recovered by mapping reads to 16S references and calling a consensus, not from assemblies. The assembled genomes contain no 16S: short-read assemblies break at the rRNA operon, so the gene is absent from the bins.

Most steps are orchestrated by the Snakemake workflow manager and the rules can be found in the [Snakefile](Snakefile) in the project root directory. Software dependencies are installed automatically via conda.

## Requirements

-   `snakemake` and `conda` on the PATH.
-   The RStudio [container](https://github.com/akiledal/r_microbiome) with all necessary R packages, expected at `~/r_microbiome/r_microbiome.sif` (`R_SIF` in the Snakefile).
-   The sylph rules additionally expect a GTDB sylph database at the path set by `SYLPH_DB`. These rules are a side analysis and are not needed for the figures.

## MiSeq data processing
The standard DADA2 workflow is used, directly in R. This code can be found in [code/process_seqs.Rmd](code/process_seqs.Rmd).

## Plasmidsaurus data processing
### Mapping
Nanopore reads are mapped to reference 16S databases (GTDB and SILVA) using minimap2.

### Quantification
The number of reads mapping to each reference is calculated in R, and counts are converted to % abundances with total sum scaling. This code can be found in [code/process_plasmidsaurus_seqs.Rmd](code/process_plasmidsaurus_seqs.Rmd).

### Sequence resolution
Where mapping alone is not enough to separate similar cultures, variants are called against the mapped reference to produce a per-culture consensus, and ASVs are inferred with savont. This gives a single 16S sequence per culture from whichever method the data supports.

## Classification
Sequences are classified against three databases, so that genus calls can be compared rather than taken from one source:

-   GTDB SSU r207, curated to drop taxonomically inconsistent entries (`rule curate_gtdb_db`, [code/flag_suspect_refs.R](code/flag_suspect_refs.R), [code/screen_gtdb_refs.sh](code/screen_gtdb_refs.sh)).
-   SILVA v144, non-redundant, DADA2 "toSpecies" format ([code/parse_silva_hits.R](code/parse_silva_hits.R)).
-   CyanoSeq ([code/parse_cyanoseq_hits.R](code/parse_cyanoseq_hits.R)).

## Phylogeny and figures
Culture sequences, the references they were derived from, and the MiSeq V4 ASVs are aligned with MAFFT and a tree is built with IQ-TREE, including 1000 ultrafast bootstrap replicates. For each figure the replicates are pruned to the tips that figure actually draws and the displayed splits counted directly, so branch support refers to the tree shown rather than to the full tree.

Figures are built by [code/culture_origin_stacked.R](code/culture_origin_stacked.R), which takes a `--taxonomy` flag and writes a parallel set of outputs per label source:

| Output directory | Column labels |
|---|---|
| `results/plasmidsaurus/` | GTDB |
| `results/plasmidsaurus/SILVA/` | SILVA (the manuscript set) |
| `results/plasmidsaurus/SILVA_vs_GTDB/` | all three databases |

Useful targets:

```sh
snakemake --cores 8 run_publication_figure      # the manuscript figure
snakemake --cores 8 run_stacked_figures         # GTDB-labelled set
snakemake --cores 8 run_stacked_figures_silva   # SILVA-labelled set
snakemake --cores 8 run_all_figures             # everything above
```

Clade numbering in these figures is positional along the tree, so adding or
dropping a sequence shifts the identifiers.

## License

MIT; see [LICENSE](LICENSE).
