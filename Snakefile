import os
import re
import subprocess
import snakemake.io
from glob import glob
import pandas as pd
import time

shell.prefix('set -eo pipefail; printf "Job executed on: ${{HOSTNAME}}\\n" && printf "SLURM job id: ${{SLURM_JOB_ID}}\\n\\n"; ')

samples = glob_wildcards("data/plasmidsaurus/{sample}.fastq").sample
# Derived from the reads, not from a glob over the BAMs those reads produce.
# Globbing the outputs meant any BAM that happened to be missing at parse time
# (an interrupted run, a half-written file) silently dropped that sample from
# the whole consensus chain instead of causing it to be regenerated.
GTDB_SAMPLES = samples
GTDB_REF_RAW = "data/reference/GTDB_bac120_arc53_ssu_r207_fullTaxo.fa"
# Reads are mapped against the curated database, with taxonomically inconsistent
# 16S entries removed (see rule curate_gtdb_db and code/flag_suspect_refs.R).
GTDB_REF = "data/reference/GTDB_bac120_arc53_ssu_r207_fullTaxo_curated.fa.gz"
# SILVA v144, non-redundant (nr99), DADA2 "toSpecies" format: ranks separated by
# ";" with no accession, and a kingdom rank GTDB has no equivalent for, so genus
# is field 7 rather than 6. Used only for the SILVA-labelled figure variants.
SILVA_REF = "data/reference/silva_nr99_v144_toSpecies_trainset.fa.gz"
# CyanoSeq v1.3 (Lefler, Berthold, & Laughinghouse; Zenodo 13910424): a curated
# cyanobacteria-only 16S set, 4291 sequences. Headers are bare NCBI accessions,
# so the lineage comes from the release's own taxonomy table rather than from
# the hits file. That taxonomy stops at GENUS -- CyanoSeq carries no species
# annotations at all, by design -- so a CyanoSeq label never reaches binomial
# rank. See data/reference/cyanoseq/SOURCE.txt.
CYANOSEQ_REF = "data/reference/cyanoseq/CyanoSeqV1.3_sequences.fasta"
CYANOSEQ_TAX = "data/reference/cyanoseq/CyanoSeqV1.3_taxonomy.tsv"
# Collaborator metagenomes (AVITI, 150 bp paired). Same reference-guided
# consensus idea as the nanopore path, but mapped in short-read mode.
MG_SAMPLES = glob_wildcards("data/metagenome_reads/{sample}_R1.fastq.gz").sample
# Cyanotoxin biosynthesis genes (sxtA/G/H/I, mcyE, ndaF, anaC/F, cyrA, ...),
# copied from GLAMR data/reference/blast_queries/.
TOXIN_REF = "data/reference/202409_paul_blastdb_cyanoToxin.fasta"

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
    conda: "code/mmseqs2.yaml"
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

rule curate_gtdb_db:
    """Drop taxonomically inconsistent 16S references from the GTDB SSU database.

    Two classes go (code/flag_suspect_refs.R records the evidence for each):
    entries labelled Cyanobacteria that are unrelated to every other
    cyanobacterium and match a different phylum instead, which select_cyano_ref
    could otherwise pick as a culture's reference; and non-cyanobacterial
    entries >=97% identical to a cyanobacterial one, where one of the two labels
    must be wrong and a mislabelled non-cyano entry would divert genuine
    cyanobacterial reads out of the cyano counts.
    """
    input:
        gtdb     = GTDB_REF_RAW,
        excluded = "data/reference/gtdb_excluded_ids.txt"
    output:
        fasta = GTDB_REF,
        fai   = GTDB_REF + ".fai",
        gzi   = GTDB_REF + ".gzi"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=2, mem_mb=16000, time_min=60
    shell:
        """
        awk 'NR==FNR {{ex[$0]; next}} /^>/ {{keep = !(substr($0, 2) in ex)}} keep' \
            {input.excluded} {input.gtdb} \
            | bgzip -c > {output.fasta}

        samtools faidx {output.fasta}

        printf "curated database: %s sequences (was %s)\\n" \
            "$(wc -l < {output.fai})" \
            "$(grep -c '^>' {input.gtdb})" >&2
        """


rule map_to_refdb:
    input:
        seqs = "data/plasmidsaurus/{sample}.fastq",
        gtdb_refs = GTDB_REF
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
            --minId 97

        # Create an index for the BAM file
        samtools sort -o {output.mappings} -@ {resources.cpus} {output.unsorted_bam}
        samtools index -@ {resources.cpus} {output.mappings}

        # List of reference sequences aligned to
        samtools view {output.mappings} | awk '{{print $3}}' | sort | uniq > {output.ref_hits}

        # Make fasta of aligned references only
        samtools faidx {input.gtdb_refs} $(cat {output.ref_hits}) > {output.ref_hits_fasta}
        """

# ─── Metagenome (AVITI) reference-guided consensus ─────────────────────────────
# The cultures were shotgun sequenced rather than amplified, so 16S is a small
# fraction of each library, but depth is high enough that the cyanobacterial 16S
# is well covered. Reads are mapped against the same curated GTDB SSU database
# the nanopore path uses, so the resulting consensus sequences are directly
# comparable and land in the same tree.

rule run_metagenome_mapping:
    input: expand("data/metagenome_GTDB_mapping/{sample}.bam", sample = MG_SAMPLES)


rule run_metagenome_consensus:
    input:
        expand("data/cyano_consensus_mg/{sample}/{sample}_consensus.fasta", sample = MG_SAMPLES),
        expand("data/cyano_consensus_mg/{sample}/{sample}_cyano_read_counts.tsv", sample = MG_SAMPLES)


rule map_metagenome_to_refdb:
    """Map short paired reads to the curated 16S database.

    -x sr rather than map-ont: these are 150 bp AVITI reads. The identity and
    coverage filters match the nanopore path (97%/80%) so the two sources are
    screened on the same basis.
    """
    input:
        r1  = "data/metagenome_reads/{sample}_R1.fastq.gz",
        r2  = "data/metagenome_reads/{sample}_R2.fastq.gz",
        db  = GTDB_REF,
        fai = GTDB_REF + ".fai"
    output:
        bam        = "data/metagenome_GTDB_mapping/{sample}.bam",
        bai        = "data/metagenome_GTDB_mapping/{sample}.bam.bai",
        unsorted   = temp("data/metagenome_GTDB_mapping/{sample}--unsorted.bam"),
        unfiltered = temp("data/metagenome_GTDB_mapping/{sample}--unfiltered.bam")
    conda: "code/minimap2.yaml"
    resources: cpus = 16, mem_mb = 64000, time_min = 720
    shell:
        """
        minimap2 -x sr \
                -t {resources.cpus} \
                --secondary=no \
                -a {input.db} {input.r1} {input.r2} \
            | samtools view -b -F 4 -o {output.unfiltered}

        filterBam \
            --in {output.unfiltered} \
            --out {output.unsorted} \
            --minCover 80 \
            --minId 97

        samtools sort -o {output.bam} -@ {resources.cpus} {output.unsorted}
        samtools index -@ {resources.cpus} {output.bam}
        """


rule select_cyano_ref_mg:
    """Count reads per cyanobacterial reference; select the top hit.

    Done in one awk pass rather than `sort | head -1`: a metagenome hits many
    more distinct references than an amplicon library, so sort's output exceeds
    the pipe buffer, head closes early, and SIGPIPE trips `set -o pipefail`.
    (select_cyano_ref on the nanopore path has the same shape and survives only
    because those samples hit few references -- worth fixing when that path is
    next re-run, since it would otherwise recompute the whole consensus chain.)
    """
    input:
        bam = "data/metagenome_GTDB_mapping/{sample}.bam"
    output:
        ref_file = "data/cyano_consensus_mg/{sample}/{sample}_cyano_ref.txt"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=8000, time_min=60
    shell:
        """
        mkdir -p $(dirname {output.ref_file})

        samtools view {input.bam} | awk '$3 ~ /Cyanobacteria/ {{c[$3]++}} END {{best=""; m=0; for (r in c) if (c[r] > m) {{m = c[r]; best = r}}; if (m > 0) printf "%s\\t%s\\n", best, m; else printf "NONE\\t0\\n"}}' > {output.ref_file}
        """


rule cyano_read_counts_mg:
    """Reads per cyanobacterial reference, for assessing culture purity.

    select_cyano_ref_mg keeps only the winner; this keeps the whole distribution
    so a second organism can be detected. Aggregated to genus in R: short reads
    cannot separate near-identical 16S at species level (a pure Microcystis
    culture spreads its reads over five Microcystis species at 8-18% each), so
    only the genus-level split is trustworthy here.
    """
    input:
        bam = "data/metagenome_GTDB_mapping/{sample}.bam"
    output:
        counts = "data/cyano_consensus_mg/{sample}/{sample}_cyano_read_counts.tsv"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=8000, time_min=60
    shell:
        """
        mkdir -p $(dirname {output.counts})
        samtools view {input.bam} | awk '$3 ~ /Cyanobacteria/ {{c[$3]++}} END {{for (r in c) printf "%s\\t%s\\n", r, c[r]}}' > {output.counts}
        """


rule extract_cyano_bam_and_ref_mg:
    input:
        bam      = "data/metagenome_GTDB_mapping/{sample}.bam",
        ref_file = "data/cyano_consensus_mg/{sample}/{sample}_cyano_ref.txt",
        gtdb_ref = GTDB_REF,
        gtdb_fai = GTDB_REF + ".fai",
        gtdb_gzi = GTDB_REF + ".gzi"
    output:
        bam       = "data/cyano_consensus_mg/{sample}/{sample}_cyano.bam",
        bai       = "data/cyano_consensus_mg/{sample}/{sample}_cyano.bam.bai",
        ref_fasta = "data/cyano_consensus_mg/{sample}/{sample}_ref.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=2, mem_mb=16000, time_min=60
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


rule call_variants_freebayes_mg:
    """Same caller and thresholds as the nanopore path, so the two are comparable."""
    input:
        bam       = "data/cyano_consensus_mg/{sample}/{sample}_cyano.bam",
        bai       = "data/cyano_consensus_mg/{sample}/{sample}_cyano.bam.bai",
        ref_fasta = "data/cyano_consensus_mg/{sample}/{sample}_ref.fasta",
        ref_file  = "data/cyano_consensus_mg/{sample}/{sample}_cyano_ref.txt"
    output:
        vcf = "data/cyano_consensus_mg/{sample}/{sample}_variants.vcf.gz",
        tbi = "data/cyano_consensus_mg/{sample}/{sample}_variants.vcf.gz.tbi"
    params:
        min_alt_count = 3,
        min_coverage = 3,
        min_alt_fraction = 0.5,
        min_base_quality = 20,
        min_mapping_quality = 20
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=16000, time_min=120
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


rule generate_consensus_mg:
    input:
        vcf       = "data/cyano_consensus_mg/{sample}/{sample}_variants.vcf.gz",
        tbi       = "data/cyano_consensus_mg/{sample}/{sample}_variants.vcf.gz.tbi",
        ref_fasta = "data/cyano_consensus_mg/{sample}/{sample}_ref.fasta",
        ref_file  = "data/cyano_consensus_mg/{sample}/{sample}_cyano_ref.txt"
    output:
        consensus = "data/cyano_consensus_mg/{sample}/{sample}_consensus.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=8000, time_min=30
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
            sed "1s|.*|>MG_{wildcards.sample}__${{SPECIES}}__reads${{COUNT}}|" \
            > {output.consensus}
        """


# ─── Metagenome cyanotoxin gene screen ─────────────────────────────────────────
# Which cultures carry saxitoxin (sxt) or other toxin biosynthesis genes? Reads
# are mapped to the cyanotoxin gene set, as GLAMR's ref_read_mapping does. A
# gene present in the culture genome should be covered end to end at a depth
# comparable to the cyanobacterial 16S (divided by its copy number); a handful
# of reads on one stretch is more likely a homologous PKS/NRPS domain.

rule run_toxin_screen:
    input: "results/metagenome_toxin_genes/toxin_gene_coverage.tsv"


rule map_metagenome_to_toxins:
    """Map paired reads to the toxin genes.

    Filters follow GLAMR's ref_read_mapping (80% identity over 50% of the read):
    loose enough to catch a Dolichospermum sxtA that has diverged from the
    reference strains. Per-read identity is reported downstream so that
    distant homologs can be told apart from the real gene.
    """
    input:
        r1  = "data/metagenome_reads/{sample}_R1.fastq.gz",
        r2  = "data/metagenome_reads/{sample}_R2.fastq.gz",
        ref = TOXIN_REF
    output:
        bam        = "data/metagenome_toxin_mapping/{sample}.bam",
        bai        = "data/metagenome_toxin_mapping/{sample}.bam.bai",
        unsorted   = temp("data/metagenome_toxin_mapping/{sample}--unsorted.bam"),
        unfiltered = temp("data/metagenome_toxin_mapping/{sample}--unfiltered.bam")
    conda: "code/minimap2.yaml"
    resources: cpus = 8, mem_mb = 16000, time_min = 240
    shell:
        """
        minimap2 -x sr \
                -t {resources.cpus} \
                --secondary=no \
                -a {input.ref} {input.r1} {input.r2} \
            | samtools view -b -F 4 -o {output.unfiltered}

        filterBam \
            --in {output.unfiltered} \
            --out {output.unsorted} \
            --minCover 50 \
            --minId 80

        samtools sort -o {output.bam} -@ {resources.cpus} {output.unsorted}
        samtools index -@ {resources.cpus} {output.bam}
        """


rule toxin_coverage_mg:
    """Per-gene read count, breadth, depth and mean read identity for one culture.

    cyano_16S_depth is the mean depth over the culture's selected cyanobacterial
    16S reference (select_cyano_ref_mg), as a yardstick for what a genomic gene
    in the culture's cyanobacterium should look like.
    """
    input:
        bam       = "data/metagenome_toxin_mapping/{sample}.bam",
        bai       = "data/metagenome_toxin_mapping/{sample}.bam.bai",
        cyano_bam = "data/cyano_consensus_mg/{sample}/{sample}_cyano.bam"
    output:
        ident = temp("data/metagenome_toxin_mapping/{sample}_identity.tsv"),
        tsv   = "data/metagenome_toxin_mapping/{sample}_coverage.tsv"
    conda: "code/minimap2.yaml"
    resources: cpus = 1, mem_mb = 4000, time_min = 30
    shell:
        """
        # Per-read identity = 1 - NM / (M + I + D), averaged per reference
        samtools view {input.bam} \
            | awk -F'\\t' '{{
                alen = 0; c = $6
                while (match(c, /[0-9]+[MIDNSHP=X]/)) {{
                    op = substr(c, RSTART + RLENGTH - 1, 1)
                    if (op ~ /[MID=X]/) alen += substr(c, RSTART, RLENGTH - 1)
                    c = substr(c, RSTART + RLENGTH)
                }}
                nm = 0
                for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) nm = substr($i, 6)
                if (alen > 0) {{ sum[$3] += 1 - nm / alen; n[$3]++ }}
              }}
              END {{ for (r in sum) printf "%s\\t%.4f\\n", r, sum[r] / n[r] }}' \
            > {output.ident}

        CYANO_DEPTH=$(samtools coverage -H {input.cyano_bam} \
            | awk -F'\\t' 'BEGIN {{m = "NA"}} m == "NA" || $7 > m {{m = $7}} END {{print m}}')

        samtools coverage -H {input.bam} \
            | awk -F'\\t' -v OFS='\\t' -v s={wildcards.sample} -v cd="$CYANO_DEPTH" '
                FILENAME == ARGV[1] {{ id[$1] = $2; next }}
                {{ gene = $1; sub(/_.*/, "", gene)
                   print s, gene, $1, $4, $5, $6, $7, ($1 in id ? id[$1] : "NA"), cd }}' \
                {output.ident} - \
            > {output.tsv}
        """


rule compile_toxin_coverage_mg:
    input: expand("data/metagenome_toxin_mapping/{sample}_coverage.tsv", sample = MG_SAMPLES)
    output: "results/metagenome_toxin_genes/toxin_gene_coverage.tsv"
    resources: cpus = 1, mem_mb = 1000, time_min = 10
    shell:
        """
        printf "sample\\tgene\\tref\\tnum_reads\\tcovered_bases\\tbreadth_pct\\tmean_depth\\tmean_read_identity\\tcyano_16S_depth\\n" \
            > {output}
        cat {input} >> {output}
        """


# -- Database-wide profiling of the metagenomes (sylph) ----------------------
# The reference-guided 16S mapping above can only see organisms represented in
# the curated GTDB SSU set, and at 150 bp it cannot separate congeners, so a
# second cyanobacterium can hide inside the dominant one's 16S pileup. sylph
# profiles each whole library against every GTDB r232 genome instead, matching
# the rule used in GLAMR, so a second cyanobacterium is found and named from
# genome-wide k-mers rather than from one marker gene.
#
# Sketch once per sample, then profile every sketch in a SINGLE pass: the
# database is 26 GB, so loading it once per sample would dominate the runtime.
SYLPH_DB      = os.path.expanduser("~/GLAMR/data/reference/sylph/gtdb-r232-c200-dbv1.syldb")
SYLPH_TAX     = "GTDB_r232"
SYLPH_SKETCHES = expand("data/sylph/sketches/{sample}.paired.sylsp", sample = MG_SAMPLES)


rule run_sylph:
    input: "results/sylph/mg_cyano_composition.tsv"


rule sylph_sketch_mg:
    """Sketch one paired library. -S names the sketch after the sample."""
    input:
        r1 = "data/metagenome_reads/{sample}_R1.fastq.gz",
        r2 = "data/metagenome_reads/{sample}_R2.fastq.gz"
    output: "data/sylph/sketches/{sample}.paired.sylsp"
    params: dir = "data/sylph/sketches"
    conda: "code/sylph.yaml"
    resources: cpus = 4, mem_mb = 16000, time_min = 120
    shell:
        """
        sylph sketch -1 {input.r1} -2 {input.r2} \
            -S {wildcards.sample} -d {params.dir} -t {resources.cpus}
        """


rule sylph_profile_mg:
    """Profile all sketches against GTDB r232, then attach lineages.

    --estimate-unknown and --read-seq-id 99.5 match the GLAMR rule, so the
    abundances are comparable with the rest of the lab's profiles. sylph-tax
    writes one .sylphmpa per sample beside the profile.
    """
    input:
        sketches = SYLPH_SKETCHES,
        db       = SYLPH_DB
    output:
        profile = "results/sylph/mg_profile_gtdb_r232.tsv"
    params:
        tax        = SYLPH_TAX,
        mpa_prefix = "results/sylph/mpa/"
    conda: "code/sylph.yaml"
    log: "logs/sylph/mg_profile_gtdb_r232.log"
    resources: cpus = 24, mem_mb = 120000, time_min = 1440
    shell:
        """
        mkdir -p {params.mpa_prefix}

        sylph profile \
            {input.db} {input.sketches} \
            -t {resources.cpus} \
            --estimate-unknown \
            --read-seq-id 99.5 \
            -o {output.profile} 2> {log}

        sylph-tax taxprof {output.profile} \
            -t {params.tax} \
            -o {params.mpa_prefix} --overwrite 2>> {log}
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
        "data/savont_merged/merged_rep_seqs.fasta"
        #expand("data/savont/{sample_id}/sintax", sample_id = glob_wildcards("data/plasmidsaurus/{sample}.fastq").sample)


# Run porechop on raw reads
rule porechop:
    input:
        "data/plasmidsaurus/{sample_id}.fastq"
    output:
        # Kept (not temp) so re-running savont doesn't force a full porechop pass;
        # adapter trimming is deterministic and the whole set is only ~1 GB.
        "data/porechop/{sample_id}.fastq"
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
            : > {output.asvs}
            exit 0
        fi

        savont asv \
            {input.fastq} \
            -o {params.outdir} \
            -t {resources.cpus} \
            || echo "WARNING: savont asv failed for {wildcards.sample_id} (usually too few reads/k-mers); treating as no ASVs." >&2

        # savont exits early without writing final_asvs.fasta when a sample has too
        # few reads or k-mers; downstream rules expect an (possibly empty) file.
        [ -f "{output.asvs}" ] || : > {output.asvs}
        """

rule savont_classify:
    input:
        asvs = "data/savont/{sample_id}/final_asvs.fasta"
    output:
        genus = "data/savont/{sample_id}/genus_abundance.tsv",
        species = "data/savont/{sample_id}/species_abundance.tsv"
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
        """

rule savont_export:
    """Dereplicate ASVs across samples into a combined feature table + taxonomy."""
    input:
        expand("data/savont/{sample_id}/genus_abundance.tsv", sample_id = samples)
    output:
        rep_seqs      = "data/savont_merged/merged_rep_seqs.fasta",
        taxonomy      = "data/savont_merged/merged_asv_taxonomy.tsv",
        feature_table = "data/savont_merged/merged_feature_table.tsv",
        taxon_counts  = "data/savont_merged/merged_taxon_counts.tsv"
    params:
        indirs = lambda wildcards: expand("data/savont/{sample_id}", sample_id = samples),
        outdir = "data/savont_merged"
    resources:
        cpus=8,
        mem_mb=32000,
        time_min=120
    conda:
        "code/savont.yaml"
    shell:
        """
        savont export \
            -i {params.indirs} \
            -o {params.outdir}
        """


rule run_savont_noTrim:
    input:
        "data/savont_merged_noTrim/merged_rep_seqs.fasta"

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
            : > {output.asvs}
            exit 0
        fi

        savont asv \
            {input.fastq} \
            -o {params.outdir} \
            -t {resources.cpus} \
            || echo "WARNING: savont asv failed for {wildcards.sample_id} (usually too few reads/k-mers); treating as no ASVs." >&2

        # savont exits early without writing final_asvs.fasta when a sample has too
        # few reads or k-mers; downstream rules expect an (possibly empty) file.
        [ -f "{output.asvs}" ] || : > {output.asvs}
        """

rule savont_classify_noTrim:
    input:
        asvs = "data/savont_no-trim/{sample_id}/final_asvs.fasta"
    output:
        genus = "data/savont_no-trim/{sample_id}/genus_abundance.tsv",
        species = "data/savont_no-trim/{sample_id}/species_abundance.tsv"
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
        """

rule savont_export_noTrim:
    """Dereplicate ASVs across samples into a combined feature table + taxonomy."""
    input:
        expand("data/savont_no-trim/{sample_id}/genus_abundance.tsv", sample_id = samples)
    output:
        rep_seqs      = SAVONT_REP_SEQS,
        taxonomy      = SAVONT_TAXONOMY,
        feature_table = "data/savont_merged_noTrim/merged_feature_table.tsv",
        taxon_counts  = "data/savont_merged_noTrim/merged_taxon_counts.tsv"
    params:
        indirs = lambda wildcards: expand("data/savont_no-trim/{sample_id}", sample_id = samples),
        outdir = "data/savont_merged_noTrim"
    resources:
        cpus=8,
        mem_mb=32000,
        time_min=120
    conda:
        "code/savont.yaml"
    shell:
        """
        savont export \
            -i {params.indirs} \
            -o {params.outdir}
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
        gtdb_ref = GTDB_REF,
        gtdb_fai = GTDB_REF + ".fai",
        gtdb_gzi = GTDB_REF + ".gzi"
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
        gtdb_ref = GTDB_REF,
        gtdb_fai = GTDB_REF + ".fai",
        gtdb_gzi = GTDB_REF + ".gzi"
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
    """Align all cyanobacterial 16S sequences (sample consensus + GTDB references) with MAFFT.

    --adjustdirection because the GTDB SSU references are not consistently
    oriented; see align_cyano_seqs_with_savont for the full explanation.
    """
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
    input:
        "results/cyano_tree_with_savont/cyano_16S_with_savont.treefile",
        "data/cyano_consensus/cyano_seq_gtdb_hits.tsv"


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


rule extract_outgroup_seqs:
    """Pull an outgroup so the tree can be rooted from data rather than arbitrarily.

    IQ-TREE returns an unrooted topology, and the basal node in its Newick is
    an artifact of file order -- here it split two lone Cyanobacteriales tips
    off from everything else, which is not a real divergence.

    Sericytochromatia and Vampirovibrionia are non-photosynthetic classes of
    Cyanobacteriota, so they sit outside the Cyanobacteriia ingroup (every
    culture here is Cyanobacteriia) while staying close enough for 16S to align
    reliably. Gloeobacter would be inside the ingroup; Margulisbacteria is a
    separate phylum and invites long-branch attraction.

    Sampling a dozen-plus rather than a couple matters: the 4 Vampirovibrionia
    already present were not even monophyletic, which is too little signal to
    root on.
    """
    input:
        db  = GTDB_REF,
        fai = GTDB_REF + ".fai"
    output:
        ids   = "data/cyano_consensus/outgroup_ids.txt",
        fasta = "data/cyano_consensus/outgroup_seqs.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=8000, time_min=30
    shell:
        """
        cut -f1 {input.fai} > /tmp/og_all.$$

        # all Sericytochromatia, plus an even split across the two main
        # Vampirovibrionia orders; sorted so the selection is reproducible
        grep 'Cyanobacteria;Sericytochromatia'                  /tmp/og_all.$$ | sort  > {output.ids}
        grep 'Vampirovibrionia;Obscuribacterales'   /tmp/og_all.$$ | sort | head -5 >> {output.ids}
        grep 'Vampirovibrionia;Caenarcaniphilales'  /tmp/og_all.$$ | sort | head -5 >> {output.ids}
        rm -f /tmp/og_all.$$

        samtools faidx {input.db} -r {output.ids} > {output.fasta}
        printf "outgroup: %s sequences\n" "$(grep -c '^>' {output.fasta})" >&2
        """


rule compile_cyano_seqs_with_savont:
    """Combine per-sample consensus + GTDB refs + savont cyanobacterial ASVs."""
    input:
        consensus = "data/cyano_consensus/all_cyano_seqs_with_refs.fasta",
        savont    = "data/cyano_consensus/savont_cyano_asvs.fasta",
        outgroup  = "data/cyano_consensus/outgroup_seqs.fasta",
        # Collaborator metagenome consensus sequences, one per culture that
        # yielded cyanobacterial reads. Headers are prefixed MG_ so the R side
        # can tell them from the amplicon-derived consensus.
        metagenome = expand("data/cyano_consensus_mg/{sample}/{sample}_consensus.fasta", sample = MG_SAMPLES)
    output:
        combined = "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=4000, time_min=10
    shell:
        """
        # Deduplicate on header: an outgroup reference can already be present
        # because a culture mapped to it (EO2179 and KKB15 are themselves
        # Vampirovibrionia), and IQ-TREE rejects duplicate sequence names.
        # Empty consensus files (a culture with no cyanobacterial reads) are
        # skipped rather than concatenated, which would emit a stray blank line.
        MG=""
        for f in {input.metagenome}; do [ -s "$f" ] && MG="$MG $f"; done

        cat {input.consensus} {input.savont} $MG {input.outgroup} \
            | awk '/^>/ {{keep = !($0 in seen); seen[$0] = 1}} keep' \
            > {output.combined}

        printf "combined: %s sequences\n" "$(grep -c '^>' {output.combined})" >&2
        """



rule align_cyano_seqs_with_savont:
    """Align with MAFFT L-INS-i, letting MAFFT resolve strand.

    `vsearch --orient` used to do this, but it orients each query against its
    best hit in a database that was itself mixed-orientation (the GTDB SSU
    entries are not consistently oriented), so ~30% of sequences came out
    reverse-complemented. Reverse-complemented 16S still aligns full length, at
    ~35% identity, which scattered identical organisms across the tree.
    --adjustdirection resolves strand internally against the first sequence, so
    no reference is needed and nothing is dropped for failing to orient.
    """
    input:
        "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont.fasta"
    output:
        "data/cyano_consensus/cyano_alignment_with_savont.fasta"
    resources: cpus=24, mem_mb=32000, time_min=360
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mafft --localpair --maxiterate 1000 --adjustdirection \
            --thread {resources.cpus} {input} \
            | sed '/^>/s/^>_R_/>/' > {output}
        """


rule classify_cyano_seqs:
    """Give every sequence in the tree one taxonomy, from one database.

    Labels previously came from three sources at once: GTDB taxonomy for the
    references, the GTDB species name embedded in the header for the
    reference-guided consensus sequences, and SILVA taxonomy (from savont
    classify) for the ASVs. Three databases and three formats in one tree, which
    made clades look internally inconsistent even when they were not.

    Everything is now assigned against the curated GTDB SSU database. Rank is
    capped by identity to the best hit, using savont's own thresholds so the two
    are comparable: >=99% species, >=94.5% genus, >=86% family.
    """
    input:
        fasta    = "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont.fasta",
        db       = GTDB_REF,
        db_fai   = GTDB_REF + ".fai",
        db_gzi   = GTDB_REF + ".gzi"
    output:
        hits = "data/cyano_consensus/cyano_seq_gtdb_hits.tsv"
    conda: "code/vsearch.yaml"
    resources: cpus=16, mem_mb=32000, time_min=120
    shell:
        """
        vsearch \
            --usearch_global {input.fasta} \
            --db {input.db} \
            --id 0.80 \
            --maxaccepts 50 \
            --maxrejects 200 \
            --top_hits_only \
            --blast6out {output.hits} \
            --threads {resources.cpus}
        """


rule classify_cyano_seqs_silva:
    """Classify the same sequences against SILVA, for the SILVA-labelled figures.

    Three differences from classify_cyano_seqs. The MiSeq ASVs are in the query
    as well, because they are tips in the stacked figures and labelling them
    from a different source would mix two naming schemes in one row of columns.
    --notrunclabels keeps the taxonomy in the hits file: SILVA headers carry the
    lineage rather than an accession, and a few contain spaces, which blast6out
    would otherwise cut at.

    And --strand both is required here, where the GTDB search does not need it.
    Many SILVA records are stored in the opposite orientation to our sequences,
    which are mostly GTDB references or consensus sequences built against them.
    Searching the plus strand alone, a Microcystis panniformis reference returns
    no Microcystis hit at all -- its best plus-strand match is a Chloroplast
    record at 88.5%, which the rank thresholds then cap at family or drop.
    That silently turned 144 of 488 sequences unclassified. With --strand both
    the same query hits Microcystis aeruginosa at 100%.

    --maxhits 50 replaces --top_hits_only because SILVA, unlike GTDB, contains
    plastid 16S. With only the top hits written, a sequence whose best match is
    a Chloroplast record had that one row dropped by the organelle filter and
    came out unclassified, even where a cyanobacterial hit sat a fraction of a
    percent below it. Reporting the 50 best hits lets the filter fall through to
    the best prokaryotic match instead.
    """
    input:
        fasta = "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont.fasta",
        miseq = "data/cyano_consensus/miseq_cyano_asvs.fasta",
        db    = SILVA_REF
    output:
        hits  = "data/cyano_consensus/cyano_seq_silva_hits.tsv",
        query = temp("data/cyano_consensus/silva_query.fasta")
    conda: "code/vsearch.yaml"
    resources: cpus=16, mem_mb=32000, time_min=240
    shell:
        """
        cat {input.fasta} {input.miseq} > {output.query}

        vsearch \
            --usearch_global {output.query} \
            --db {input.db} \
            --id 0.80 \
            --maxaccepts 100 \
            --maxrejects 200 \
            --maxhits 50 \
            --notrunclabels \
            --strand both \
            --blast6out {output.hits} \
            --threads {resources.cpus}
        """


rule classify_cyano_seqs_cyanoseq:
    """Classify the same sequences against CyanoSeq, for the three-way labels.

    Same query as classify_cyano_seqs_silva -- the MiSeq ASVs included, since
    they are tips in the stacked figures -- and --strand both for the same
    reason the SILVA search needs it: 39 of our sequences are stored reverse
    complemented, and a plus-strand-only search would quietly miss them.

    --top_hits_only rather than SILVA's --maxhits 50, because CyanoSeq is
    cyanobacteria-only: there is no plastid 16S for an organelle filter to fall
    through, so the tied best hits are all the parser needs.
    """
    input:
        fasta = "data/cyano_consensus/all_cyano_seqs_with_refs_and_savont.fasta",
        miseq = "data/cyano_consensus/miseq_cyano_asvs.fasta",
        db    = CYANOSEQ_REF
    output:
        hits  = "data/cyano_consensus/cyano_seq_cyanoseq_hits.tsv",
        query = temp("data/cyano_consensus/cyanoseq_query.fasta")
    conda: "code/vsearch.yaml"
    resources: cpus=16, mem_mb=32000, time_min=120
    shell:
        """
        cat {input.fasta} {input.miseq} > {output.query}

        vsearch \
            --usearch_global {output.query} \
            --db {input.db} \
            --id 0.80 \
            --maxaccepts 100 \
            --maxrejects 200 \
            --top_hits_only \
            --strand both \
            --blast6out {output.hits} \
            --threads {resources.cpus}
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


# ─── Reference-only cyanobacterial tree ────────────────────────────────────────
# The "mapping only" view: a tree of just the GTDB reference sequences cultures
# were assigned to, with no per-culture sequence resolution. Used as the left
# panel of the tanglegram comparing it to the variant-called/savont tree.

rule run_cyano_tree_refs_only:
    input: "results/cyano_tree_refs_only/cyano_16S_refs_only.treefile"


rule extract_cyano_refs_only:
    """Pull just the selected GTDB reference sequences (no consensus, no ASVs)."""
    input:
        gtdb_ref      = GTDB_REF,
        selected_refs = "data/cyano_consensus/selected_refs.txt"
    output:
        fasta = "data/cyano_consensus/cyano_refs_only.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=8000, time_min=30
    shell:
        """
        samtools faidx {input.gtdb_ref} -r {input.selected_refs} > {output.fasta}
        """


rule align_cyano_refs_only:
    input:
        "data/cyano_consensus/cyano_refs_only.fasta"
    output:
        "data/cyano_consensus/cyano_alignment_refs_only.fasta"
    resources: cpus=8, mem_mb=16000, time_min=60
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mafft --localpair --maxiterate 1000 --thread {resources.cpus} {input} > {output}
        """


rule build_cyano_tree_refs_only:
    input:
        "data/cyano_consensus/cyano_alignment_refs_only.fasta"
    output:
        tree = "results/cyano_tree_refs_only/cyano_16S_refs_only.treefile",
        log  = "results/cyano_tree_refs_only/cyano_16S_refs_only.iqtree"
    params:
        prefix = "results/cyano_tree_refs_only/cyano_16S_refs_only",
        model  = "GTR+G"
    resources: cpus=8, mem_mb=16000, time_min=120
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mkdir -p results/cyano_tree_refs_only

        IQTREE=$(command -v iqtree3 2>/dev/null || command -v iqtree2 2>/dev/null || command -v iqtree)

        $IQTREE \\
            -s {input} \\
            --prefix {params.prefix} \\
            -m {params.model} \\
            -B 1000 \\
            -T {resources.cpus} \\
            --redo
        """


# ─── Cyanobacterial tree including MiSeq ASVs by sequence ──────────────────────
# The MiSeq ASVs are V4 amplicons (~250 bp) while everything else is full-length
# 16S, so they are added to the existing full-length alignment as fragments
# rather than realigned from scratch.

rule run_cyano_tree_with_miseq:
    input: "results/cyano_tree_with_miseq/cyano_16S_with_miseq.treefile"


rule extract_miseq_cyano_asvs:
    """Filter cyanobacterial ASVs from the DADA2 MiSeq run; label headers with taxonomy."""
    input:
        fasta     = "data/ASVs/asvs.fasta",
        asv_table = "data/asv_table.tsv"
    output:
        fasta = "data/cyano_consensus/miseq_cyano_asvs.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=4000, time_min=10
    shell:
        """
        python3 - <<'PYEOF'
import hashlib

# asv_table.tsv is keyed by the ASV sequence; asvs.fasta by its md5 hash.
cyano = {{}}
with open("{input.asv_table}") as f:
    header = f.readline().rstrip("\\n").split("\\t")
    lin_i = header.index("lineage")
    gen_i = header.index("Genus")
    sp_i = header.index("Species")
    for line in f:
        parts = line.rstrip("\\n").split("\\t")
        if "p__Cyanobacteria" not in parts[lin_i]:
            continue
        h = hashlib.md5(parts[0].encode()).hexdigest()
        genus = parts[gen_i] or "NA"
        species = parts[sp_i] or "NA"
        cyano[h] = f"{{genus}}_{{species}}".replace(" ", "_")

keep = False
with open("{input.fasta}") as f, open("{output.fasta}", "w") as out:
    for line in f:
        if line.startswith(">"):
            asv_hash = line[1:].strip()
            keep = asv_hash in cyano
            if keep:
                out.write(f">miseq__{{asv_hash}}__{{cyano[asv_hash]}}\\n")
        elif keep:
            out.write(line)
PYEOF
        """



rule align_cyano_seqs_with_miseq:
    """Add the short V4 MiSeq ASVs to the full-length alignment with --addfragments."""
    input:
        alignment = "data/cyano_consensus/cyano_alignment_with_savont.fasta",
        # All extracted ASVs, not just the ones vsearch could orient: that step
        # silently discarded 23 of 65 (and with them 25 of 89 MiSeq cultures),
        # biased towards the most divergent sequences. uchime_ref finds 0
        # chimeras among the 65, so there is nothing to justify dropping them.
        fragments = "data/cyano_consensus/miseq_cyano_asvs.fasta"
    output:
        "data/cyano_consensus/cyano_alignment_with_miseq.fasta"
    resources: cpus=24, mem_mb=32000, time_min=360
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mafft \\
            --addfragments {input.fragments} \\
            --keeplength \\
            --thread {resources.cpus} \\
            {input.alignment} > {output}
        """


rule build_cyano_tree_with_miseq:
    """ML tree of consensus + GTDB refs + savont ASVs + MiSeq V4 ASVs."""
    input:
        "data/cyano_consensus/cyano_alignment_with_miseq.fasta"
    output:
        tree = "results/cyano_tree_with_miseq/cyano_16S_with_miseq.treefile",
        log  = "results/cyano_tree_with_miseq/cyano_16S_with_miseq.iqtree"
    params:
        prefix = "results/cyano_tree_with_miseq/cyano_16S_with_miseq",
        model  = "GTR+G"
    resources: cpus=24, mem_mb=32000, time_min=360
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mkdir -p results/cyano_tree_with_miseq

        IQTREE=$(command -v iqtree3 2>/dev/null || command -v iqtree2 2>/dev/null || command -v iqtree)

        $IQTREE \\
            -s {input} \\
            --prefix {params.prefix} \\
            -m {params.model} \\
            -B 1000 \\
            -T {resources.cpus} \\
            --redo
        """


rule bootstrap_cyano_tree_with_miseq:
    """The 1000 ultrafast-bootstrap trees for the big tree, kept as files.

    Reviewer 2 asked which nodes of the figure fall below 95% support. The
    figures draw a COLLAPSED tree -- one tip per 99%-identity group -- so
    IQ-TREE's own node labels, which score splits of the full 501-taxon tree,
    do not answer that question: after pruning, a node can represent a
    different split from the one its label scored. Scoring the displayed splits
    directly needs the replicate trees themselves, so -wbt keeps them and
    culture_origin_stacked.R prunes each one to the displayed tips and counts.
    This is the same approach already used for the publication figure's tree
    (rule build_carol_group_tree).

    Only the .ufboot file is consumed. The ML tree in results/cyano_tree_with_miseq
    stays frozen: this rule writes to its own prefix, starts from that frozen
    tree (-t) so the replicates explore the same neighbourhood, and its own
    .treefile is never read by anything.
    """
    input:
        alignment = "data/cyano_consensus/cyano_alignment_with_miseq.fasta",
        tree      = "results/cyano_tree_with_miseq/cyano_16S_with_miseq.treefile"
    output:
        boot = "results/cyano_tree_with_miseq/boot/cyano_16S_with_miseq.ufboot"
    params:
        prefix = "results/cyano_tree_with_miseq/boot/cyano_16S_with_miseq",
        seed   = 20261111
    resources: cpus=24, mem_mb=32000, time_min=720
    conda: "code/mafft_iqtree.yaml"
    shell:
        """
        mkdir -p results/cyano_tree_with_miseq/boot

        IQTREE=$(command -v iqtree3 2>/dev/null || command -v iqtree2 2>/dev/null || command -v iqtree)

        $IQTREE \\
            -s {input.alignment} \\
            -t {input.tree} \\
            --prefix {params.prefix} \\
            -m GTR+G \\
            -B 1000 -wbt \\
            -T {resources.cpus} \\
            -seed {params.seed} \\
            --redo
        """


# ══════════════════════════════════════════════════════════════════════════════
# Summary tables and figures (R)
# ══════════════════════════════════════════════════════════════════════════════
# These scripts used to run from code/run_savont_figures.sh, in an order that
# existed only in that script. Each is now a rule whose inputs are the files it
# reads plus the helper scripts it sources, so Snakemake derives the order,
# reruns only what a change reaches, and stops before running a script against
# an input that is missing.
#
# R runs in the r_microbiome container (https://github.com/akiledal/r_microbiome)
# rather than a conda env; the scripts are written against its package set.

R_SIF   = os.path.expanduser("~/r_microbiome/r_microbiome.sif")
RSCRIPT = f"singularity exec --bind /nfs/turbo:/nfs/turbo {R_SIF} Rscript"

# Shared inputs, grouped by the helper script that reads them. A script that
# sources a helper takes on the helper's inputs as well, so editing
# culture_metadata.R, for example, reruns every figure built on it.
# The 2026-11 table is authoritative for isolate names, the four trait sets,
# and the site labels; the 2026-08 one is still read for group_species_final
# and the source waterbody of cultures the newer table does not list.
R_METADATA = ["code/culture_metadata.R",
              "data/202608_carol_unified_isolate_grouping_table.csv",
              "data/202611_collab_isolate_names_traits.csv",
              "data/202611_collab_isolate_sampling_dates.csv"]

R_ASSIGNMENTS = R_METADATA + [
    "code/cyano_sequence_assignments.R",
    "results/cyano_tree_with_savont/cyano_16S_with_savont.treefile",
    "results/cyano_tree_with_savont/sequence_clusters.tsv",
    "results/cyano_tree_with_savont/sample_cyano_summary.tsv",
    "data/cyano_consensus/cyano_seq_gtdb_hits.tsv",
    "data/savont_merged_noTrim/merged_feature_table.tsv",
    SAVONT_REP_SEQS,
    # From the MiSeq DADA2 run in code/process_seqs.Rmd, not from this workflow.
    "data/miseq_cyano_plot_long.rds",
    "data/asv_table.tsv",
] + expand("data/cyano_consensus_mg/{sample}/{sample}_cyano_read_counts.tsv", sample = MG_SAMPLES)

R_MISEQ_PLACEMENTS = R_ASSIGNMENTS + [
    "code/miseq_tree_placements.R",
    "results/cyano_tree_with_miseq/cyano_16S_with_miseq.treefile",
]

# Per-sample consensus products, nanopore and metagenome paths together.
CONSENSUS_REFS = (expand("data/cyano_consensus/{sample}/{sample}_cyano_ref.txt", sample = GTDB_SAMPLES) +
                  expand("data/cyano_consensus_mg/{sample}/{sample}_cyano_ref.txt", sample = MG_SAMPLES))
CONSENSUS_VCFS = (expand("data/cyano_consensus/{sample}/{sample}_variants.vcf.gz", sample = GTDB_SAMPLES) +
                  expand("data/cyano_consensus_mg/{sample}/{sample}_variants.vcf.gz", sample = MG_SAMPLES))
CONSENSUS_SEQS = (expand("data/cyano_consensus/{sample}/{sample}_consensus.fasta", sample = GTDB_SAMPLES) +
                  expand("data/cyano_consensus_mg/{sample}/{sample}_consensus.fasta", sample = MG_SAMPLES))

# ── Output groups, shared by the rules that make them and the targets below ─
SUMMARY_TABLES = [
    "results/cyano_tree_with_savont/sample_cyano_summary.tsv",
    "results/cyano_tree_with_savont/sequence_clusters.tsv",
    "results/cyano_tree_with_savont/consensus_vs_savont_distances.tsv",
    "results/cyano_tree_with_savont/culture_cyano_asv_summary.tsv",
    "results/cyano_tree_with_savont/culture_sequence_assignments.tsv",
    "results/cyano_tree_with_savont/culture_sequence_assignments_topCyano.tsv",
    "results/carol_group_tree/mapping_vs_their_groups.tsv",
]
SAVONT_TREE_FIGS = expand("results/plasmidsaurus/culture_origin_w_savontTree{subset}{layout}.pdf",
                          subset = ["", "_topCyano"], layout = ["", "_horiz", "_traitsOnly_horiz"])
TANGLEGRAM_FIGS  = expand("results/plasmidsaurus/tanglegram_mapping_vs_resolved{tree}{colour}.pdf",
                          tree = ["", "_clades"], colour = ["", "_byLake"])
MISEQ_TREE_FIGS  = expand("results/plasmidsaurus/culture_origin_w_miseqASVs{layout}.pdf",
                          layout = ["", "_horiz"])
STACKED_VARIANTS = [
    "_cladogram", "_branchLengths", "_clades", "_clades_anya",
    "_clades_traitsOnly", "_clades_traitsOnly_focus",
    "_clades_traitsOnly_focus_noPurity", "_clades_traitsOnly_focus_pub",
    "_clades_traitsOnly_focus_pub_noKey",
    "_clades_traitsOnly_focus_CarolGroups", "_resolved_traitsOnly_focus_CarolGroups",
    "_theirTree_traitsOnly_focus_CarolGroups"]
STACKED_FIGS     = expand("results/plasmidsaurus/culture_origin_stacked{variant}.pdf",
                          variant = STACKED_VARIANTS)

# The same figures with clade columns named from SILVA instead of GTDB. They live
# in their own directory, and so do the two tables the script writes, so the two
# runs cannot overwrite each other.
SILVA_DIR          = "results/plasmidsaurus/SILVA"
SILVA_TAXA         = "data/cyano_consensus/cyano_seq_silva_taxa.tsv"
STACKED_FIGS_SILVA = expand(SILVA_DIR + "/culture_origin_stacked{variant}.pdf",
                            variant = STACKED_VARIANTS)
# Same dependencies as the GTDB run, with the SILVA taxon table in place of the
# GTDB hits so asking for these figures cannot rebuild the GTDB classification.
R_MISEQ_PLACEMENTS_SILVA = [f for f in R_MISEQ_PLACEMENTS
                            if "cyano_seq_gtdb_hits" not in f] + [SILVA_TAXA]

# Both names above each column, for reading the two classifications off one
# figure. Needs both taxonomies, so this is the one variant that keeps the GTDB
# hits as an input.
# The directory keeps its name from when there were two databases rather than
# three; renaming it would move every path already quoted elsewhere.
DUAL_DIR          = "results/plasmidsaurus/SILVA_vs_GTDB"
CYANOSEQ_TAXA     = "data/cyano_consensus/cyano_seq_cyanoseq_taxa.tsv"
STACKED_FIGS_DUAL = expand(DUAL_DIR + "/culture_origin_stacked{variant}.pdf",
                           variant = STACKED_VARIANTS)
R_MISEQ_PLACEMENTS_DUAL = R_MISEQ_PLACEMENTS + [SILVA_TAXA, CYANOSEQ_TAXA]
PUBLICATION_FIG  = "results/plasmidsaurus/culture_origin_stacked_theirTree_traitsOnly_focus_CarolGroups.pdf"
CAROL_TREE       = ["results/carol_group_tree/carol_group_refs.treefile",
                    "results/carol_group_tree/carol_group_refs.ufboot"]


# ── Targets ─────────────────────────────────────────────────────────────────
rule run_all_figures:
    """Every summary table and figure in this section."""
    input: SUMMARY_TABLES, SAVONT_TREE_FIGS, TANGLEGRAM_FIGS, MISEQ_TREE_FIGS, STACKED_FIGS

rule run_publication_figure:
    """The species-group figure for the manuscript. One script draws all the
    stacked variants, so this rebuilds those as well."""
    input: PUBLICATION_FIG

rule run_stacked_figures:
    input: STACKED_FIGS

rule run_stacked_figures_silva:
    """The stacked figures with SILVA-derived clade labels."""
    input: STACKED_FIGS_SILVA

rule run_stacked_figures_dual:
    """The dual-labelled figures and the per-culture taxonomy table beside them."""
    input: STACKED_FIGS_DUAL, DUAL_DIR + "/culture_taxonomy_silva_vs_gtdb.tsv"

rule run_savont_tree_figures:
    input: SAVONT_TREE_FIGS

rule run_tanglegrams:
    input: TANGLEGRAM_FIGS

rule run_miseq_tree_figures:
    input: MISEQ_TREE_FIGS

rule run_summary_tables:
    input: SUMMARY_TABLES

rule run_carol_group_tree:
    """The collaborator species-group reference tree and its bootstrap trees."""
    input: CAROL_TREE


# ── Summary tables ──────────────────────────────────────────────────────────
rule sample_cyano_summary:
    """Per-sample cyanobacterial summary and 100%-identity sequence clusters.

    Every figure script reads these two tables through
    cyano_sequence_assignments.R, so this is the root of the figure DAG.
    """
    input:
        script    = "code/sample_cyano_summary.R",
        meta      = R_METADATA,
        alignment = "data/cyano_consensus/cyano_alignment_with_savont.fasta",
        savont    = "data/cyano_consensus/savont_cyano_asvs.fasta",
        taxonomy  = SAVONT_TAXONOMY,
        features  = "data/savont_merged_noTrim/merged_feature_table.tsv",
        refs      = CONSENSUS_REFS,
        vcfs      = CONSENSUS_VCFS
    output:
        summary  = "results/cyano_tree_with_savont/sample_cyano_summary.tsv",
        clusters = "results/cyano_tree_with_savont/sequence_clusters.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=16000, time_min=60
    shell: "{params.rscript} {input.script}"


rule consensus_vs_savont_distances:
    input:
        script   = "code/consensus_vs_savont_distances.R",
        meta     = R_METADATA,
        tree     = "results/cyano_tree_with_savont/cyano_16S_with_savont.treefile",
        taxonomy = SAVONT_TAXONOMY,
        features = "data/savont_merged_noTrim/merged_feature_table.tsv"
    output:
        distances = "results/cyano_tree_with_savont/consensus_vs_savont_distances.tsv",
        cultures  = "results/cyano_tree_with_savont/culture_cyano_asv_summary.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=8000, time_min=30
    shell: "{params.rscript} {input.script}"


rule mapping_vs_carol_groups:
    """Agreement between the mapping-only calls and group_species_final."""
    input:
        script = "code/mapping_vs_carol_groups.R",
        deps   = R_ASSIGNMENTS
    output: "results/carol_group_tree/mapping_vs_their_groups.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=16000, time_min=30
    shell: "{params.rscript} {input.script}"


# ── Figures on our own sequences ────────────────────────────────────────────
rule culture_origin_figs_savont:
    """Culture-origin heatmaps on the resolved (savont + consensus + GTDB) tree."""
    input:
        script = "code/culture_origin_figs_savont.R",
        deps   = R_ASSIGNMENTS
    output:
        figs       = SAVONT_TREE_FIGS,
        assign     = "results/cyano_tree_with_savont/culture_sequence_assignments.tsv",
        assign_top = "results/cyano_tree_with_savont/culture_sequence_assignments_topCyano.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=16000, time_min=60
    shell: "{params.rscript} {input.script}"


rule tanglegram_mapping_vs_resolved:
    """Where each culture sat by mapping alone versus on the resolved tree."""
    input:
        script = "code/tanglegram_mapping_vs_resolved.R",
        deps   = R_ASSIGNMENTS
    output:
        figs   = TANGLEGRAM_FIGS,
        splits = "results/cyano_tree_with_savont/reference_split_summary.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=16000, time_min=120
    shell: "{params.rscript} {input.script}"


rule culture_origin_figs_with_miseq:
    """Culture-origin figures with MiSeq V4 ASVs placed by their own sequence."""
    input:
        script = "code/culture_origin_figs_with_miseq.R",
        deps   = R_MISEQ_PLACEMENTS
    output:
        figs       = MISEQ_TREE_FIGS,
        placements = "results/cyano_tree_with_miseq/culture_sequence_placements.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=16000, time_min=60
    shell: "{params.rscript} {input.script}"


rule culture_origin_stacked:
    """Stacked culture-origin figures, including the publication figure.

    One script draws all nine variants, so asking for any one of them rebuilds
    the set.
    """
    input:
        script = "code/culture_origin_stacked.R",
        deps   = R_MISEQ_PLACEMENTS,
        tree   = "results/carol_group_tree/carol_group_refs.treefile",
        boot   = "results/carol_group_tree/carol_group_refs.ufboot",
        refs   = "results/carol_group_tree/group_refs.tsv",
        extra  = "results/carol_group_tree/extra_refs.tsv"
    output:
        figs       = STACKED_FIGS,
        layout     = "results/cyano_tree_with_miseq/culture_stacked_layout.tsv",
        placements = "results/carol_group_tree/culture_placements_by_their_group.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=16000, time_min=90
    shell: "{params.rscript} {input.script}"


rule parse_silva_hits:
    """One taxon per sequence from the SILVA hits, with the GTDB rank thresholds."""
    input:
        script = "code/parse_silva_hits.R",
        hits   = "data/cyano_consensus/cyano_seq_silva_hits.tsv"
    output: "data/cyano_consensus/cyano_seq_silva_taxa.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=8000, time_min=30
    shell: "{params.rscript} {input.script} --hits {input.hits} --out {output}"


rule parse_cyanoseq_hits:
    """One taxon per sequence from the CyanoSeq hits, capped at genus."""
    input:
        script = "code/parse_cyanoseq_hits.R",
        hits   = "data/cyano_consensus/cyano_seq_cyanoseq_hits.tsv",
        tax    = CYANOSEQ_TAX
    output: "data/cyano_consensus/cyano_seq_cyanoseq_taxa.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=8000, time_min=30
    shell: "{params.rscript} {input.script} --hits {input.hits} --taxonomy {input.tax} --out {output}"


rule culture_origin_stacked_silva:
    """The stacked figures again, with clade columns named from SILVA v144.

    Same script, the same clades and the same plurality naming rule; only the
    database behind the labels differs.
    The publication figure is written here too, for a complete set, but its
    columns come from the collaborator's species groups rather than from our
    clade labels, so it is the same figure as the GTDB one.

    This is the set the manuscript uses, so it carries the same three flags the
    dual run does and writes its own membership table. --cyano-only matters for
    more than the one dropped column: clade ids are numbered along the tree, so
    a run that keeps a non-cyanobacterial sequence numbers every clade after it
    one higher, and the figures then disagree with any table written by a run
    that dropped it. Figure and table now come out of this one rule together,
    which is the only way to keep them from drifting apart again.
    """
    input:
        script = "code/culture_origin_stacked.R",
        deps   = R_MISEQ_PLACEMENTS_SILVA,
        tree   = "results/carol_group_tree/carol_group_refs.treefile",
        boot   = "results/carol_group_tree/carol_group_refs.ufboot",
        # The big tree's own bootstrap replicates, for the clade figures' node
        # support (Reviewer 2's below-95% question). Read whether or not it is
        # declared, so declaring it keeps the rule honest about what it uses.
        cboot  = "results/cyano_tree_with_miseq/boot/cyano_16S_with_miseq.ufboot",
        refs   = "results/carol_group_tree/group_refs.tsv",
        extra  = "results/carol_group_tree/extra_refs.tsv"
    output:
        figs       = STACKED_FIGS_SILVA,
        support    = SILVA_DIR + "/clade_tree_node_support.tsv",
        layout     = SILVA_DIR + "/culture_stacked_layout.tsv",
        placements = SILVA_DIR + "/culture_placements_by_their_group.tsv",
        clades     = SILVA_DIR + "/culture_clade_membership.tsv",
        clades_full = SILVA_DIR + "/culture_clade_membership_full.tsv"
    params:
        rscript = RSCRIPT,
        out_dir = SILVA_DIR
    resources: cpus=1, mem_mb=16000, time_min=90
    shell:
        """
        {params.rscript} {input.script} \
            --taxonomy silva \
            --out-dir {params.out_dir} \
            --layout {output.layout} \
            --placements {output.placements} \
            --clades {output.clades} \
            --clades-full {output.clades_full} \
            --group-height 0.03,0.05,0.10 \
            --cyano-only
        """


rule culture_origin_stacked_dual:
    """The stacked figures with two names over every column: SILVA then GTDB.

    Same clades and the same plurality rule as the other two sets; the only
    difference is that a column carries both databases' names, tagged "S:" and
    "G:", so a reader can compare them without flipping between figures. Each
    line is voted on separately, so it matches that database's own figure.
    """
    input:
        script = "code/culture_origin_stacked.R",
        deps   = R_MISEQ_PLACEMENTS_DUAL,
        tree   = "results/carol_group_tree/carol_group_refs.treefile",
        boot   = "results/carol_group_tree/carol_group_refs.ufboot",
        # The big tree's own bootstrap replicates, for the clade figures' node
        # support (Reviewer 2's below-95% question).
        cboot  = "results/cyano_tree_with_miseq/boot/cyano_16S_with_miseq.ufboot",
        refs   = "results/carol_group_tree/group_refs.tsv",
        extra  = "results/carol_group_tree/extra_refs.tsv"
    output:
        figs       = STACKED_FIGS_DUAL,
        support    = DUAL_DIR + "/clade_tree_node_support.tsv",
        layout     = DUAL_DIR + "/culture_stacked_layout.tsv",
        placements = DUAL_DIR + "/culture_placements_by_their_group.tsv",
        clades     = DUAL_DIR + "/culture_clade_membership.tsv",
        clades_full = DUAL_DIR + "/culture_clade_membership_full.tsv"
    params:
        rscript = RSCRIPT,
        out_dir = DUAL_DIR
    resources: cpus=1, mem_mb=16000, time_min=90
    shell:
        """
        {params.rscript} {input.script} \
            --taxonomy both \
            --out-dir {params.out_dir} \
            --layout {output.layout} \
            --placements {output.placements} \
            --clades {output.clades} \
            --clades-full {output.clades_full} \
            --group-height 0.03,0.05,0.10 \
            --cyano-only
        """


rule sylph_cyano_summary:
    """Per-culture cyanobacterial composition from the sylph profile."""
    input:
        script  = "code/sylph_cyano_summary.R",
        profile = "results/sylph/mg_profile_gtdb_r232.tsv",
        meta    = R_METADATA
    output: "results/sylph/mg_cyano_composition.tsv"
    params:
        rscript = RSCRIPT,
        mpa_dir = "results/sylph/mpa"
    resources: cpus = 1, mem_mb = 8000, time_min = 20
    shell:
        """
        {params.rscript} {input.script} \
            --profile {input.profile} \
            --mpa-dir {params.mpa_dir} \
            --out {output}
        """


rule culture_taxonomy_table:
    """Per-culture SILVA, GTDB, and CyanoSeq lineage, by figure column."""
    input:
        script    = "code/culture_taxonomy_table.R",
        clades    = DUAL_DIR + "/culture_clade_membership_full.tsv",
        silva     = SILVA_TAXA,
        cyanoseq  = CYANOSEQ_TAXA,
        gtdb      = "data/cyano_consensus/cyano_seq_gtdb_hits.tsv",
        clusters  = "results/cyano_tree_with_savont/sequence_clusters.tsv",
        asv_table = "data/asv_table.tsv"
    output: DUAL_DIR + "/culture_taxonomy_silva_vs_gtdb.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=8000, time_min=20
    shell:
        """
        {params.rscript} {input.script} \
            --clades {input.clades} \
            --silva {input.silva} \
            --cyanoseq {input.cyanoseq} \
            --gtdb-hits {input.gtdb} \
            --clusters {input.clusters} \
            --asv-table {input.asv_table} \
            --out {output}
        """


rule zenodo_16S_fasta:
    """One representative 16S sequence per trait-measured isolate.

    For the Zenodo archive. Record ids are isolate_name so they match the SRA BioSample.

    Reference-only isolates are excluded, so this is 78 of the 82.
    """
    input:
        script     = "code/zenodo_16S_fasta.R",
        clades     = SILVA_DIR + "/culture_clade_membership_full.tsv",
        alignment  = "data/cyano_consensus/cyano_alignment_with_savont.fasta",
        miseq      = "data/cyano_consensus/miseq_cyano_asvs.fasta",
        biosamples = "results/sra/biosample_attributes_upload.tsv"
    output: "results/zenodo/culture_16S_representative.fasta"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=8000, time_min=20
    shell:
        """
        {params.rscript} {input.script} \
            --clades {input.clades} \
            --alignment {input.alignment} \
            --miseq {input.miseq} \
            --biosamples {input.biosamples} \
            --out {output}
        """


# ── Collaborator species-group reference tree ───────────────────────────────
# A tree whose tips ARE the collaborator's species groups, so the publication
# figure can stack cultures under the group they were assigned. Built from
# scratch rather than pruned from the main tree: Planktothrix agardhii and
# Dolichospermum sp017355425 were never a best hit for any sample, so they have
# no tip there.
rule carol_group_refs:
    """Map each group_species_final value to its GTDB SSU r207 reference."""
    input:
        script = "code/carol_group_refs.R",
        meta   = R_METADATA,
        fai    = GTDB_REF + ".fai"
    output:
        tsv     = "results/carol_group_tree/group_refs.tsv",
        ids     = "results/carol_group_tree/group_refs.txt",
        missing = "results/carol_group_tree/missing_species.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=8000, time_min=15
    shell: "{params.rscript} {input.script}"


rule carol_group_candidates:
    """Candidate 16S sequences, from GTDB r232, for groups r207 lacks.

    GTDB ships whatever 16S was found on a genome's contigs, and in a MAG that
    can belong to a contaminant: the only sequences r232 lists for
    Dolichospermum sp001672075 are a Fonsibacter and a JADKJB01 16S. So these
    are candidates only; augment_group_refs.R keeps those that classify to the
    expected genus.
    """
    input:
        missing = "results/carol_group_tree/missing_species.tsv",
        r232    = "data/reference/ssu_all_r232.fna"
    output:
        fasta = "results/carol_group_tree/candidates.fasta",
        tsv   = "results/carol_group_tree/candidates.tsv"
    resources: cpus=1, mem_mb=4000, time_min=60
    shell:
        """
        : > {output.fasta}
        printf 'cand_id\\tgroup_species_final\\texpected_genus\\tseq_len\\tsource_file\\n' > {output.tsv}

        # GTDB writes "Genus species"; our tables join the two with an underscore.
        tail -n +2 {input.missing} | while IFS=$'\\t' read -r sp genus; do
            [ -z "$sp" ] && continue
            awk -v pat="s__${{sp/_/ }}" -v sp="$sp" -v genus="$genus" \\
                -v src="$(basename {input.r232})" -v tsv="{output.tsv}" '
                function flush() {{
                    if (keep && length(seq) > 0) {{
                        print ">" id "\\n" seq
                        printf "%s\\t%s\\t%s\\t%d\\t%s\\n", id, sp, genus, length(seq), src >> tsv
                    }}
                }}
                /^>/ {{ flush(); id = substr($1, 2); seq = ""; keep = (index($0, pat) > 0); next }}
                keep {{ seq = seq $0 }}
                END  {{ flush() }}' {input.r232} >> {output.fasta}
        done

        printf 'candidate 16S sequences: %s\\n' "$(grep -c '^>' {output.fasta} || true)" >&2
        """


rule classify_carol_group_candidates:
    """Classify each candidate against curated r207 to catch contaminant 16S."""
    input:
        fasta = "results/carol_group_tree/candidates.fasta",
        db    = GTDB_REF
    output: "results/carol_group_tree/candidate_hits.tsv"
    conda: "code/vsearch.yaml"
    resources: cpus=8, mem_mb=16000, time_min=60
    shell:
        """
        if [ -s {input.fasta} ]; then
            vsearch --usearch_global {input.fasta} --db {input.db} \\
                --id 0.70 --strand both --maxaccepts 200 --maxrejects 500 \\
                --top_hits_only --blast6out {output} --threads {resources.cpus}
        else
            : > {output}
        fi
        """


rule augment_group_refs:
    """Sequences for the groups r207 cannot supply.

    A candidate from r232 is kept only if it classifies to the expected genus
    and is near full length. A group with no usable 16S in any GTDB release
    (Dolichospermum sp001672075) falls back to the consensus sequence of its
    deepest-sequenced isolate.
    """
    input:
        script     = "code/augment_group_refs.R",
        meta       = R_METADATA,
        missing    = "results/carol_group_tree/missing_species.tsv",
        candidates = "results/carol_group_tree/candidates.tsv",
        fasta      = "results/carol_group_tree/candidates.fasta",
        hits       = "results/carol_group_tree/candidate_hits.tsv",
        consensus  = CONSENSUS_SEQS
    output:
        tsv      = "results/carol_group_tree/extra_refs.tsv",
        fasta    = "results/carol_group_tree/extra_refs.fasta",
        verdicts = "results/carol_group_tree/candidate_verdicts.tsv"
    params: rscript = RSCRIPT
    resources: cpus=1, mem_mb=8000, time_min=30
    shell: "{params.rscript} {input.script}"


rule carol_group_ref_seqs:
    """One reference sequence per species group, plus the outgroup."""
    input:
        ids      = "results/carol_group_tree/group_refs.txt",
        extra    = "results/carol_group_tree/extra_refs.fasta",
        db       = GTDB_REF,
        fai      = GTDB_REF + ".fai",
        gzi      = GTDB_REF + ".gzi",
        outgroup = "data/cyano_consensus/outgroup_seqs.fasta"
    output:
        refs     = "results/carol_group_tree/group_refs.fasta",
        combined = "results/carol_group_tree/group_refs_with_outgroup.fasta"
    conda: "code/consensus_pipeline.yaml"
    resources: cpus=1, mem_mb=4000, time_min=15
    shell:
        """
        samtools faidx {input.db} -r {input.ids} > {output.refs}
        cat {input.extra} >> {output.refs}
        cat {output.refs} {input.outgroup} \\
            | awk '/^>/ {{keep = !($0 in seen); seen[$0] = 1}} keep' \\
            > {output.combined}
        """


rule align_carol_group_refs:
    """MAFFT L-INS-i. --adjustdirection because GTDB SSU entries are not
    consistently oriented, and a reverse-complemented 16S still aligns full
    length at ~35% identity."""
    input: "results/carol_group_tree/group_refs_with_outgroup.fasta"
    output: "results/carol_group_tree/group_refs_aligned.fasta"
    conda: "code/mafft_iqtree.yaml"
    resources: cpus=8, mem_mb=8000, time_min=60
    shell:
        """
        mafft --localpair --maxiterate 1000 --adjustdirection \\
            --thread {resources.cpus} {input} \\
            | sed '/^>/s/^>_R_/>/' > {output}
        """


rule build_carol_group_tree:
    """ML tree of the species-group references, keeping the bootstrap trees.

    -seed is pinned so a rebuild cannot reorder the published figure's columns,
    and -T is fixed at 8 because that is the thread count at which the seeded
    result was verified reproducible. -wbt keeps the 1000 bootstrap trees, which
    culture_origin_stacked.R prunes to the displayed taxa so the support labels
    score the splits of the tree actually drawn.
    """
    input: "results/carol_group_tree/group_refs_aligned.fasta"
    output:
        tree = "results/carol_group_tree/carol_group_refs.treefile",
        boot = "results/carol_group_tree/carol_group_refs.ufboot",
        log  = "results/carol_group_tree/carol_group_refs.iqtree"
    params:
        prefix = "results/carol_group_tree/carol_group_refs",
        seed   = 20260910
    conda: "code/mafft_iqtree.yaml"
    resources: cpus=8, mem_mb=8000, time_min=60
    shell:
        """
        IQTREE=$(command -v iqtree3 2>/dev/null || command -v iqtree2 2>/dev/null || command -v iqtree)

        $IQTREE -s {input} --prefix {params.prefix} -m GTR+G -B 1000 -wbt \\
            -T 8 -seed {params.seed} --redo
        """


# ══════════════════════════════════════════════════════════════════════════════
# Workflow diagrams
# ══════════════════════════════════════════════════════════════════════════════
import sys

RULEGRAPH_FORMATS = ["png", "svg", "pdf"]

# Activating the graphviz env takes the base env's bin off PATH, so neither
# `snakemake` nor `python3` can be assumed inside the job. Both are called
# through the interpreter running this workflow instead.
SNAKEMAKE_CMD = f"{sys.executable} -m snakemake"

def rulegraph_targets(wildcards):
    """Target rules to draw. 'all' is every run_* entry point in this file;
    anything else names one of them without its run_ prefix, e.g.
    rulegraph_publication_figure.png draws run_publication_figure."""
    if wildcards.target == "all":
        with open("Snakefile") as fh:
            names = re.findall(r"^rule (run_[A-Za-z0-9_]+):", fh.read(), re.M)
        return " ".join(n for n in names if n != "run_rulegraphs")
    return f"run_{wildcards.target}"


rule run_rulegraphs:
    """Rule graphs of the whole workflow and of the publication figure alone."""
    input: expand("results/workflow/rulegraph_{target}.{ext}", target = ["all", "publication_figure"], ext = RULEGRAPH_FORMATS)


rule rulegraph:
    """Draw the rule graph behind a target rule.

    Snakemake is called again only to print the graph: --rulegraph builds the
    DAG and exits without running anything, and --nolock lets it read the
    workflow while this outer run holds the lock. The target names go BEFORE
    --rulegraph, which takes an optional format argument and would otherwise
    swallow the first of them.
    """
    input:
        snakefile = "Snakefile",
        styler    = "code/style_rulegraph.py"
    output:
        dot  = "results/workflow/rulegraph_{target}.dot",
        figs = expand("results/workflow/rulegraph_{{target}}.{ext}", ext = RULEGRAPH_FORMATS)
    log: "results/workflow/rulegraph_{target}.log"
    wildcard_constraints: target = "[A-Za-z0-9_]+"
    params:
        targets   = rulegraph_targets,
        snakemake = SNAKEMAKE_CMD,
        python    = sys.executable
    conda: "code/graphviz.yaml"
    resources: cpus=1, mem_mb=4000, time_min=15
    shell:
        """
        {params.snakemake} -s {input.snakefile} {params.targets} --rulegraph dot --nolock > {output.dot}.raw 2> {log}
        {params.python} {input.styler} {output.dot}.raw {output.dot} 2>> {log}
        rm {output.dot}.raw

        dot -Tpng -Gdpi=150 {output.dot} -o results/workflow/rulegraph_{wildcards.target}.png
        dot -Tsvg {output.dot} -o results/workflow/rulegraph_{wildcards.target}.svg
        dot -Tpdf {output.dot} -o results/workflow/rulegraph_{wildcards.target}.pdf
        """
