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


rule run_savont:
    input: 
        expand("data/savont/{sample_id}/genus_abundance.tsv", sample_id = glob_wildcards("data/plasmidsaurus/{sample}.fastq").sample)
        #expand("data/savont/{sample_id}/sintax", sample_id = glob_wildcards("data/plasmidsaurus/{sample}.fastq").sample)


# Run porechop on raw reads
rule porechop:
    input:
        "data/plasmidsaurus/{sample_id}.fastq"
    output:
        temp("data/porechop/{sample_id}.fastq")
    resources: cpus=2, mem_mb=16000, time_min=120
    log:
        "logs/porechop/{sample_id}.log"
    conda:
        "code/porechop.yaml"
    shell:
        """
        porechop -i {input} -o {output} -t {resources.cpus} 2>&1 | tee {log}
        """

# Run cutadapt to trim primers
rule cutadapt:
    input:
        "data/porechop/{sample_id}.fastq"
    output:
        "data/cutadapt/{sample_id}.fastq"
    params:
        primer="AGAGTTTGATCMTGGCTCAG...AAGTCGTAACAAGGTAACCG",
        error_rate=0.1
    resources: cpus=2, mem_mb=16000, time_min=120
    log:
        "logs/cutadapt/{sample_id}.log"
    conda:
        "code/cutadapt.yaml"
    shell:
        """
        cutadapt -g '{params.primer}' \
            --rc \
            {input} \
            -j {resources.cpus} \
            --discard-untrimmed \
            -e {params.error_rate} \
            -o {output} \
            2>&1 | tee {log}
        """

rule savont_asv:
    input:
        fastq = "data/cutadapt/{sample_id}.fastq"
    output:
        asvs = "data/savont/{sample_id}/final_asvs.fasta"
    params: 
        outdir = "data/savont/{sample_id}"
    resources: 
        cpus=8, 
        mem_mb=16000, 
        time_min=120 
    conda: 
        "code/savont.yaml"
    shell:
        """
        if [ ! -s "{input.fastq}" ]; then
            echo "WARNING: Input file {input.fastq} is empty. Creating empty output directory and skipping." >&2
            mkdir -p "{params.outdir}"
            exit 0
        fi

        savont asv \
            {input.fastq} \
            -o {params.outdir} \
            -t {resources.cpus}
        """

rule savont_classify:
    input:
        asvs = "data/savont/{sample_id}/final_asvs.fasta"
    output:
        classifications = directory("data/savont/{sample_id}/genus_abundance.tsv")
    params: 
        silva_db = "data/reference/savont/silva-138.2",
        outdir = "data/savont/{sample_id}"
    resources: 
        cpus=8, 
        mem_mb=16000, 
        time_min=120 
    conda: 
        "code/savont.yaml"
    shell:
        """
        savont classify \
            -i {params.outdir} \
            -d {params.silva_db} \
            -t {resources.cpus}

            #-o {output.classifications} \
        """


rule run_savont_noTrim:
    input: 
        expand("data/savont_no-trim/{sample_id}/genus_abundance.tsv", sample_id = glob_wildcards("data/plasmidsaurus/{sample}.fastq").sample)

rule savont_noTrim:
    input:
        fastq = "data/porechop/{sample_id}.fastq"
    output:
        asvs = "data/savont_no-trim/{sample_id}/final_asvs.fasta"
    params: 
        outdir = "data/savont_no-trim/{sample_id}"
    resources: 
        cpus=8, 
        mem_mb=16000, 
        time_min=120 
    conda: 
        "code/savont.yaml"
    shell:
        """
        if [ ! -s "{input.fastq}" ]; then
            echo "WARNING: Input file {input.fastq} is empty. Creating empty output directory and skipping." >&2
            mkdir -p "{params.outdir}"
            exit 0
        fi

        savont asv \
            {input.fastq} \
            -o {params.outdir} \
            -t {resources.cpus}
        """

rule savont_classify_noTrim:
    input:
        asvs = "data/savont_no-trim/{sample_id}/final_asvs.fasta"
    output:
        classifications = directory("data/savont_no-trim/{sample_id}/genus_abundance.tsv")
    params: 
        silva_db = "data/reference/savont/silva-138.2",
        outdir = "data/savont_no-trim/{sample_id}"
    resources: 
        cpus=8, 
        mem_mb=16000, 
        time_min=120 
    conda: 
        "code/savont.yaml"
    shell:
        """
        savont classify \
            -i {params.outdir} \
            -d {params.silva_db} \
            -t {resources.cpus}

            #-o {output.classifications} \
        """


# rule savont_sintax:
#     input:
#         outdir = "data/savont/{sample_id}/asv"
#     output:
#         classifications = directory("data/savont/{sample_id}/sintax")
#     params: 
#         silva_db = "data/reference/savont/silva-138.2"
#     resources: 
#         cpus=8, 
#         mem_mb=16000, 
#         time_min=120 
#     conda: 
#         "code/savont.yaml"
#     shell:
#         """
#         savont sintax \
#             -i {input.outdir} \
#             -d {params.silva_db} \
#             -t {resources.cpus}

#             #-o {output.classifications} \
#         """

