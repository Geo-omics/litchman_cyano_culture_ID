# Litchman lab culture identification by 16S sequencing

This repository contains code used to process 16S sequencing data for identifying the taxonomy of cyanobacterial cultures.

There are two main data types, processed differently:

-   Earlier 16S data produced at the UM microbiome core on an Illumina MiSeq. V4 primers used.

    -   This data is processed with DADA2 following standard protocols

-   16S sequences from shallow nanopore sequencing at Plasmidsaurus. Full length primers used.

    -   This data is processed with more bespoke methods, primarily read mapping to 16S references. Variants may be further resolved but are not currently.


## MiSeq data processing
The standard DADA2 workflow is used, directly in R. This code can be found in [code/process_seqs.Rmd](code/process_seqs.Rmd)

## Plasmidsaurus data processing
### Mapping
Nanopore reads are mapped to reference 16S databases (GTDB and SILVA) using minimap2.

This step is orchestrated by the Snakemake workflow manager and the rules can be found in the [Snakefile](Snakefile) in the project root directory. Software dependencies are automatically installed via conda.

### Quantification
The number of reads mapping to each reference is calculated in R, and counts are converted to % abundances with total sum scaling. This code can be found in [code/process_plasmidsaurus_seqs.Rmd](code/process_plasmidsaurus_seqs.Rmd). We use an RStudio [container](https://github.com/akiledal/r_microbiome) with all nescessary packages already installed. 