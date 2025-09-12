# Litchman lab culture identification by 16S sequencing

This repository contains code used to process 16S sequencing data for identifying the taxonomy of cyanobacterial cultures.

There are two main data types, processed differently:

-   Earlier 16S data produced at the UM microbiome core on an Illumina MiSeq. V4 primers used.

    -   This data is processed with DADA2 following standard protocols

-   16S sequences from shallow nanopore sequencing at Plasmidsaurus. Full length primers used.

    -   This data is processed with more bespoke methods, primarily read mapping to 16S references. Variants may be further resolved but are not currently.
Test edit