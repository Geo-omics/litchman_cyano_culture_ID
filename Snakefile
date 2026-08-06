import os
import re
import subprocess
import snakemake.io
from glob import glob
import pandas as pd
import time

shell.prefix('set -eo pipefail; printf "Job executed on: ${{HOSTNAME}}\\n" && printf "SLURM job id: ${{SLURM_JOB_ID}}\\n\\n"; ')

samples = glob_wildcards("data/plasmidsaurus/{sample}.fastq").sample
GTDB_SAMPLES = glob_wildcards("data/plasmidsaurus_GTDB_mapping/{sample}.bam").sample
GTDB_REF = "data/reference/GTDB_bac120_arc53_ssu_r207_fullTaxo.fa"
SAVONT_REP_SEQS = "data/savont_merged_noTrim/merged_rep_seqs.fasta"
SAVONT_TAXONOMY = "data/savont_merged_noTrim/merged_asv_taxonomy.tsv"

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


# ─── Cyanobacterial reference-guided consensus phylogeny ───────────────────────
# For each sample: find the GTDB cyanobacterial reference with the most mapped
# reads, call haploid variants from those reads, and apply them to the reference
# to produce a sample-specific consensus. Sequences from all samples are combined
# with the GTDB reference sequences and a ML tree is built.

rule run_cyano_tree:
    input:
        "results/cyano_tree/cyano_16S.treefile"


rule select_cyano_ref:
    """Count reads per cyanobacterial GTDB reference; select the top hit."""
    input:
        bam = "data/plasmidsaurus_GTDB_mapping/{sample}.bam"
    output:
        ref_file = "data/cyano_consensus/{sample}/{sample}_cyano_ref.txt"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=4000, time_min=30
    shell:
        """
        mkdir -p $(dirname {output.ref_file})

        samtools view {input.bam} | \
            awk '$3 ~ /Cyanobacteria/ {{counts[$3]++}} END {{for (r in counts) printf "%s\\t%s\\n", r, counts[r]}}' | \
            sort -t$'\\t' -k2 -rn | \
            head -1 > {output.ref_file}

        if [ ! -s {output.ref_file} ]; then
            printf "NONE\t0\n" > {output.ref_file}
        fi
        """


rule extract_cyano_bam_and_ref:
    """Subset the BAM to reads on the best cyanobacterial reference; extract that reference sequence."""
    input:
        bam = "data/plasmidsaurus_GTDB_mapping/{sample}.bam",
        ref_file = "data/cyano_consensus/{sample}/{sample}_cyano_ref.txt",
        gtdb_ref = GTDB_REF
    output:
        bam = "data/cyano_consensus/{sample}/{sample}_cyano.bam",
        bai = "data/cyano_consensus/{sample}/{sample}_cyano.bam.bai",
        ref_fasta = "data/cyano_consensus/{sample}/{sample}_ref.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=2, mem_mb=8000, time_min=30
    shell:
        """
        REF=$(cut -f1 {input.ref_file})

        if [ "$REF" = "NONE" ]; then
            samtools view -H {input.bam} | samtools view -bS -o {output.bam} -
            samtools index {output.bam}
            touch {output.ref_fasta}
            exit 0
        fi

        samtools view -b {input.bam} "$REF" | samtools sort -o {output.bam}
        samtools index {output.bam}
        samtools faidx {input.gtdb_ref} "$REF" > {output.ref_fasta}
        """


rule call_variants_freebayes:
    """Call haploid variants from reads mapped to the cyanobacterial reference.
    Requires ≥3 reads covering a position and ≥50% alt frequency to call a variant."""
    input:
        bam = "data/cyano_consensus/{sample}/{sample}_cyano.bam",
        bai = "data/cyano_consensus/{sample}/{sample}_cyano.bam.bai",
        ref_fasta = "data/cyano_consensus/{sample}/{sample}_ref.fasta",
        ref_file = "data/cyano_consensus/{sample}/{sample}_cyano_ref.txt"
    output:
        vcf = "data/cyano_consensus/{sample}/{sample}_variants.vcf.gz",
        tbi = "data/cyano_consensus/{sample}/{sample}_variants.vcf.gz.tbi"
    params:
        min_alt_count = 3,
        min_coverage = 3,
        min_alt_fraction = 0.5,
        min_base_quality = 5,
        min_mapping_quality = 20
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=8000, time_min=60
    shell:
        """
        REF=$(cut -f1 {input.ref_file})

        if [ "$REF" = "NONE" ] || [ ! -s {input.ref_fasta} ]; then
            printf "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" | \
                bgzip > {output.vcf}
            tabix -p vcf -f {output.vcf}
            exit 0
        fi

        samtools faidx {input.ref_fasta}

        freebayes \
            -p 1 \
            -f {input.ref_fasta} \
            --min-alternate-count {params.min_alt_count} \
            --min-coverage {params.min_coverage} \
            --min-alternate-fraction {params.min_alt_fraction} \
            --min-base-quality {params.min_base_quality} \
            --min-mapping-quality {params.min_mapping_quality} \
            {input.bam} | \
            bgzip > {output.vcf}

        tabix -p vcf -f {output.vcf}
        """


rule generate_consensus:
    """Apply called variants to the reference; keep reference bases where coverage is absent."""
    input:
        vcf = "data/cyano_consensus/{sample}/{sample}_variants.vcf.gz",
        tbi = "data/cyano_consensus/{sample}/{sample}_variants.vcf.gz.tbi",
        ref_fasta = "data/cyano_consensus/{sample}/{sample}_ref.fasta",
        ref_file = "data/cyano_consensus/{sample}/{sample}_cyano_ref.txt"
    output:
        consensus = "data/cyano_consensus/{sample}/{sample}_consensus.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=4000, time_min=30
    shell:
        """
        REF=$(cut -f1 {input.ref_file})
        COUNT=$(cut -f2 {input.ref_file})

        if [ "$REF" = "NONE" ] || [ ! -s {input.ref_fasta} ]; then
            touch {output.consensus}
            exit 0
        fi

        SPECIES=$(echo "$REF" | awk -F';' '{{print $NF}}')

        bcftools consensus \
            -f {input.ref_fasta} \
            {input.vcf} | \
            sed "1s|.*|>{wildcards.sample}__${{SPECIES}}__reads${{COUNT}}|" \
            > {output.consensus}
        """


rule compile_cyano_seqs:
    """Combine all per-sample consensus sequences with the GTDB reference sequences they were derived from."""
    input:
        consensus = expand("data/cyano_consensus/{sample}/{sample}_consensus.fasta", sample=GTDB_SAMPLES),
        ref_files = expand("data/cyano_consensus/{sample}/{sample}_cyano_ref.txt", sample=GTDB_SAMPLES),
        gtdb_ref = GTDB_REF
    output:
        combined = "data/cyano_consensus/all_cyano_seqs_with_refs.fasta",
        selected_refs = "data/cyano_consensus/selected_refs.txt"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=8000, time_min=30
    shell:
        """
        # Concatenate non-empty consensus sequences
        > {output.combined}
        for f in {input.consensus}; do
            [ -s "$f" ] && cat "$f" >> {output.combined}
        done

        # Collect unique cyanobacterial reference names (one per line, deduplicated)
        for f in {input.ref_files}; do
            [ -s "$f" ] && cut -f1 "$f"
        done | grep -v "^NONE$" | sort -u > {output.selected_refs}

        # Append the corresponding GTDB reference sequences
        if [ -s {output.selected_refs} ]; then
            samtools faidx {input.gtdb_ref} -r {output.selected_refs} >> {output.combined}
        fi
        """


rule align_cyano_seqs:
    """Align all cyanobacterial 16S sequences (sample consensus + GTDB references) with MAFFT."""
    input:
        "data/cyano_consensus/all_cyano_seqs_with_refs.fasta"
    output:
        "data/cyano_consensus/cyano_alignment.fasta"
    resources: cpus=8, mem_mb=32000, time_min=120
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mafft --auto --thread {resources.cpus} {input} > {output}
        """


rule build_cyano_tree:
    """Build a maximum-likelihood phylogenetic tree from the aligned cyanobacterial 16S sequences."""
    input:
        "data/cyano_consensus/cyano_alignment.fasta"
    output:
        tree = "results/cyano_tree/cyano_16S.treefile",
        log  = "results/cyano_tree/cyano_16S.iqtree"
    params:
        prefix = "results/cyano_tree/cyano_16S",
        model  = "GTR+G"
    resources: cpus=8, mem_mb=32000, time_min=240
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mkdir -p results/cyano_tree

        IQTREE=$(command -v iqtree3 2>/dev/null || command -v iqtree2 2>/dev/null || command -v iqtree)

        $IQTREE \
            -s {input} \
            --prefix {params.prefix} \
            -m {params.model} \
            -B 1000 \
            -T {resources.cpus} \
            --redo
        """


# ─── Cyanobacterial tree with savont ASVs ──────────────────────────────────────

rule run_cyano_tree_with_savont:
    input: "results/cyano_tree_with_savont/cyano_16S_with_savont.treefile"


rule extract_cyano_savont_asvs:
    """Filter cyanobacterial ASVs from savont merged output; label headers with taxonomy."""
    input:
        fasta    = SAVONT_REP_SEQS,
        taxonomy = SAVONT_TAXONOMY
    output:
        fasta = "data/cyano_consensus/savont_cyano_asvs.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=2000, time_min=10
    shell:
        """
        python3 - <<'PYEOF'
tax = {{}}
with open("{input.taxonomy}") as f:
    next(f)
    for line in f:
        parts = line.strip().split("\\t", 1)
        if len(parts) == 2 and "Cyanobacteriota" in parts[1]:
            tax[parts[0]] = parts[1]

in_cyano = False
with open("{input.fasta}") as f, open("{output.fasta}", "w") as out:
    for line in f:
        if line.startswith(">"):
            asv_id = line[1:].strip()
            in_cyano = asv_id in tax
            if in_cyano:
                taxon = tax[asv_id]
                out.write(f">savont__{{asv_id}}__{{taxon}}\\n")
        elif in_cyano:
            out.write(line)
PYEOF
        """


rule compile_cyano_seqs_with_savont:
    """Combine per-sample consensus + GTDB refs + savont cyanobacterial ASVs."""
    input:
        consensus = "data/cyano_consensus/all_cyano_seqs_with_refs.fasta",
        savont    = "data/cyano_consensus/savont_cyano_asvs.fasta"
    output:
        combined = "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=4000, time_min=10
    shell:
        """
        cat {input.consensus} {input.savont} > {output.combined}
        """


rule reorient_cyano_seqs_with_savont:
    """Reorient all sequences to a consistent strand using vsearch --orient."""
    input:
        fasta = "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont.fasta",
        ref   = "data/cyano_consensus/all_cyano_seqs_with_refs.fasta"
    output:
        fasta      = "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont_oriented.fasta",
        notmatched = "data/cyano_consensus/savont_orient_notmatched.fasta"
    conda: "code/vsearch.yaml"
    resources: cpus=4, mem_mb=8000, time_min=30
    shell:
        """
        vsearch \\
            --orient {input.fasta} \\
            --db {input.ref} \\
            --fastaout {output.fasta} \\
            --notmatched {output.notmatched} \\
            --threads {resources.cpus}
        """


rule align_cyano_seqs_with_savont:
    """Align oriented sequences with MAFFT L-INS-i (rigorous iterative refinement)."""
    input:
        "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont_oriented.fasta"
    output:
        "data/cyano_consensus/cyano_alignment_with_savont.fasta"
    resources: cpus=24, mem_mb=32000, time_min=360
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mafft --localpair --maxiterate 1000 --thread {resources.cpus} {input} > {output}
        """


rule build_cyano_tree_with_savont:
    """Build ML phylogenetic tree including savont ASVs."""
    input:
        "data/cyano_consensus/cyano_alignment_with_savont.fasta"
    output:
        tree = "results/cyano_tree_with_savont/cyano_16S_with_savont.treefile",
        log  = "results/cyano_tree_with_savont/cyano_16S_with_savont.iqtree"
    params:
        prefix = "results/cyano_tree_with_savont/cyano_16S_with_savont",
        model  = "GTR+G"
    resources: cpus=24, mem_mb=32000, time_min=360
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mkdir -p results/cyano_tree_with_savont

        IQTREE=$(command -v iqtree3 2>/dev/null || command -v iqtree2 2>/dev/null || command -v iqtree)

        $IQTREE \\
            -s {input} \\
            --prefix {params.prefix} \\
            -m {params.model} \\
            -B 1000 \\
            -T {resources.cpus} \\
            --redo
        """
