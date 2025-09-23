import os
import re
import subprocess
import snakemake.io
from glob import glob
import pandas as pd
import time

shell.prefix('printf "Job executed on: ${{HOSTNAME}}\n" && printf "SLURM job id: ${{SLURM_JOB_ID}}\n\n"; ')

samples = glob_wildcards("data/plasmidsaurus/{sample}.fastq").sample

rule run_cluster:
    input:
        expand("data/plasmidsaurus_clusters/{sample}/{sample}_cluster.tsv", sample = samples)

rule cluster_plasmidsaurus_sample:
    input:
        seqs = "data/plasmidsaurus/{sample}.fastq"
    output:
        cluster_rep_tbl = "data/plasmidsaurus_clusters/{sample}/{sample}_cluster.tsv"
    params:
        out_dir = "data/plasmidsaurus_clusters/{sample}",
        prefix = "data/plasmidsaurus_clusters/{sample}/{sample}"
    conda: "/nfs/turbo/lsa-gdick2/geomicro/data2/kiledal/miniconda3/envs/mmseqs2"
    resources: cpus = 4
    shell:
        """
        mkdir {params.out_dir}

        mmseqs easy-cluster \
            {input.seqs} \
            {params.prefix} \
            /tmp/ \
            --cov-mode 1 \
            --min-seq-id 0.97 \
            -c 0.8 \
            --threads {resources.cpus}
        """

rule run_mapping:
    input:
        expand("data/plasmidsaurus_GTDB_mapping/{sample}_ref_hits.fasta", sample = samples)

rule map_to_refdb:
    input:
        seqs = "data/plasmidsaurus/{sample}.fastq",
        gtdb_refs = "data/reference/GTDB_bac120_arc53_ssu_r207_fullTaxo.fa.gz"
    output:
        mappings = "data/plasmidsaurus_GTDB_mapping/{sample}.bam",
        unsorted_bam = temp("data/plasmidsaurus_GTDB_mapping/{sample}--unsorted.bam"),
        unfiltered_bam = temp("data/plasmidsaurus_GTDB_mapping/{sample}--unfiltered.bam"),
        ref_hits = "data/plasmidsaurus_GTDB_mapping/{sample}_ref_hits.txt",
        ref_hits_fasta = "data/plasmidsaurus_GTDB_mapping/{sample}_ref_hits.fasta",
    params:
        out_dir = "data/plasmidsaurus_clusters/{sample}",
        prefix = "data/plasmidsaurus_clusters/{sample}/{sample}"
    conda: "code/minimap2.yaml"
    resources: cpus = 4
    shell:
        """
        minimap2 -x map-ont \
                -t {resources.cpus} \
                --secondary=no \
                -a {input.gtdb_refs} {input.seqs} | \
            samtools view -b -F 4 -o {output.unfiltered_bam}

        filterBam \
            --in {output.unfiltered_bam} \
            --out {output.unsorted_bam} \
            --minCover 80 \
            --minId 95

        # Create an index for the BAM file
        samtools sort -o {output.mappings} -@ {resources.cpus} {output.unsorted_bam}
        samtools index -@ {resources.cpus} {output.mappings}

        # List of reference sequences aligned to
        samtools view {output.mappings} | awk '{{print $3}}' | sort | uniq > {output.ref_hits}

        # Make fasta of aligned references only
        samtools faidx {input.gtdb_refs} $(cat {output.ref_hits}) > {output.ref_hits_fasta}
        """

rule run_silva_mapping:
    input:
        expand("data/plasmidsaurus_SILVA_mapping/{sample}.bam", sample = samples)

rule map_to_silva:
    input:
        seqs = "data/plasmidsaurus/{sample}.fastq",
        gtdb_refs = "data/reference/silva_nr99_v138.1_train_set_numbered.fa.gz"
    output:
        mappings = "data/plasmidsaurus_SILVA_mapping/{sample}.bam",
        unsorted_bam = temp("data/plasmidsaurus_SILVA_mapping/{sample}--unsorted.bam"),
        unfiltered_bam = temp("data/plasmidsaurus_SILVA_mapping/{sample}--unfiltered.bam"),
        # ref_hits = "data/plasmidsaurus_SILVA_mapping/{sample}_ref_hits.txt",
        # ref_hits_fasta = "data/plasmidsaurus_SILVA_mapping/{sample}_ref_hits.fasta",
    conda: "code/minimap2.yaml"
    resources: cpus = 4
    shell:
        """
        minimap2 -x map-ont \
                -t {resources.cpus} \
                --secondary=no \
                -a {input.gtdb_refs} {input.seqs} | \
            samtools view -b -F 4 -o {output.unfiltered_bam}

        filterBam \
            --in {output.unfiltered_bam} \
            --out {output.unsorted_bam} \
            --minCover 80 \
            --minId 95

        # Create an index for the BAM file
        samtools sort -o {output.mappings} -@ {resources.cpus} {output.unsorted_bam}
        samtools index -@ {resources.cpus} {output.mappings}
        """

        # List of reference sequences aligned to
        #samtools view {output.mappings} | awk '{{print $3}}' | sort | uniq > {output.ref_hits}

        # Make fasta of aligned references only
        #samtools faidx {input.gtdb_refs} $(cat {output.ref_hits}) > {output.ref_hits_fasta}


rule run_ref_cluster:
    input:
        expand("data/plasmidsaurus_clusters_w_refs/{sample}/{sample}_cluster.tsv", sample = samples)

rule cluster_plasmidsaurus_w_refs:
    input:
        reads = "data/plasmidsaurus/{sample}.fastq",
        ref_hits_fasta = "data/plasmidsaurus_GTDB_mapping/{sample}_ref_hits.fasta"
    output:
        cluster_rep_tbl = "data/plasmidsaurus_clusters_w_refs/{sample}/{sample}_cluster.tsv",
        fasta_reads = temp("data/plasmidsaurus_clusters_w_refs/{sample}/reads.fasta"),
        concat_seqs = temp("data/plasmidsaurus_clusters_w_refs/{sample}/concat_seqs.fasta")
    params:
        out_dir = "data/plasmidsaurus_clusters_w_refs/{sample}",
        prefix = "data/plasmidsaurus_clusters_w_refs/{sample}/{sample}"
    conda: "code/mmseqs2.yaml"
    resources: cpus = 4
    shell:
        """
        mkdir {params.out_dir}

        seqtk seq -a {input.reads} > {output.fasta_reads}

        cat {output.fasta_reads} {input.ref_hits_fasta} > {output.concat_seqs}

        mmseqs easy-cluster \
            {output.concat_seqs} \
            {params.prefix} \
            /tmp/ \
            --cov-mode 1 \
            --min-seq-id 0.97 \
            -c 0.8 \
            --threads {resources.cpus}
        """