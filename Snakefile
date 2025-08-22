import os

configfile: "config.yaml"

SAMPLE   = config["sample"]
DIRS     = config["dirs"]
REFDIR   = DIRS["ref"]
READDIR  = DIRS["reads"]
ALNDIR   = DIRS["aligned"]
RESDIR   = DIRS["results"]
METDIR   = DIRS["metrics"]

# Files
REF_FASTA_GZ   = os.path.join(REFDIR, "hg38.fa.gz")
REF_FASTA      = os.path.join(REFDIR, "hg38.fa")
REF_FAI        = REF_FASTA + ".fai"
REF_DICT       = os.path.join(REFDIR, "hg38.dict")
KNOWN_SITES_VCF     = os.path.join(REFDIR, "Homo_sapiens_assembly38.dbsnp138.vcf")
KNOWN_SITES_VCF_IDX = KNOWN_SITES_VCF + ".idx"

R1 = os.path.join(READDIR, f"{SAMPLE}_1.filt.fastq.gz")
R2 = os.path.join(READDIR, f"{SAMPLE}_2.filt.fastq.gz")

SAM             = os.path.join(ALNDIR, f"{SAMPLE}.paired.sam")
DEDUP_BAM       = os.path.join(ALNDIR, f"{SAMPLE}_sorted_dedup_reads.bam")
BQSR_TABLE      = os.path.join(ALNDIR, "recal_data.table")
BQSR_BAM        = os.path.join(ALNDIR, f"{SAMPLE}_sorted_dedup_bqsr_reads.bam")
ALIGN_METRICS   = os.path.join(METDIR, "alignment_metrics.txt")
INSERT_METRICS  = os.path.join(METDIR, "insert_size_metrics.txt")
INSERT_HISTO    = os.path.join(METDIR, "insert_size_histogram.pdf")

RAW_VCF         = os.path.join(RESDIR, "raw_variants.vcf")
RAW_SNPS_VCF    = os.path.join(RESDIR, "raw_snps.vcf")
RAW_INDELS_VCF  = os.path.join(RESDIR, "raw_indels.vcf")

FILT_SNPS_VCF   = os.path.join(RESDIR, "filtered_snps.vcf")
FILT_INDELS_VCF = os.path.join(RESDIR, "filtered_indels.vcf")

PASS_SNPS_VCF   = os.path.join(RESDIR, "analysis-ready-snps.vcf")
PASS_INDELS_VCF = os.path.join(RESDIR, "analysis-ready-indels.vcf")

SNPS_TABLE      = os.path.join(RESDIR, "output_snps.table")

# Default target
rule all:
    input:
        # QC
        R1, R2,
        REF_FASTA, REF_FAI, REF_DICT, KNOWN_SITES_VCF, KNOWN_SITES_VCF_IDX,
        os.path.join(READDIR, f"{SAMPLE}_1_fastqc.html"),
        os.path.join(READDIR, f"{SAMPLE}_2_fastqc.html"),
        # Alignment & BQSR
        BQSR_BAM, ALIGN_METRICS, INSERT_METRICS, INSERT_HISTO,
        # Variants
        PASS_SNPS_VCF, PASS_INDELS_VCF,
        # Table
        SNPS_TABLE

# --------------------
# DIRECTORY HELPERS
# --------------------
def makedirs(*paths):
    for p in paths:
        os.makedirs(p, exist_ok=True)

# Ensure base dirs exist
makedirs(REFDIR, READDIR, ALNDIR, RESDIR, METDIR)

# --------------------
# DOWNLOAD READS
# --------------------
rule download_reads:
    output:
        r1 = R1,
        r2 = R2
    params:
        url1 = config["reads"]["r1"],
        url2 = config["reads"]["r2"]
    shell:
        r"""
        mkdir -p {READDIR}
        wget -O {output.r1} {params.url1}
        wget -O {output.r2} {params.url2}
        """

# --------------------
# DOWNLOAD REFERENCE + KNOWN SITES
# --------------------
rule download_reference:
    output:
        REF_FASTA_GZ
    params:
        url = config["reference"]["fasta_url"]
    shell:
        r"""
        mkdir -p {REFDIR}
        wget -O {output} {params.url}
        """

rule gunzip_reference:
    input:
        REF_FASTA_GZ
    output:
        REF_FASTA
    shell:
        r"""
        gunzip -c {input} > {output}
        """

rule index_reference_faidx:
    input:
        REF_FASTA
    output:
        REF_FAI
    shell:
        r"""
        samtools faidx {input}
        """

rule create_reference_dict:
    input:
        REF_FASTA
    output:
        REF_DICT
    shell:
        r"""
        gatk CreateSequenceDictionary R={input} O={output}
        """

rule download_known_sites:
    output:
        vcf = KNOWN_SITES_VCF,
        idx = KNOWN_SITES_VCF_IDX
    params:
        vcf_url = config["reference"]["known_sites_vcf_url"],
        idx_url = config["reference"]["known_sites_vcf_idx_url"]
    shell:
        r"""
        mkdir -p {REFDIR}
        wget -O {output.vcf} {params.vcf_url}
        wget -O {output.idx} {params.idx_url}
        """

# --------------------
# QC
# --------------------
rule fastqc:
    input:
        R1, R2
    output:
        html1 = os.path.join(READDIR, f"{SAMPLE}_1_fastqc.html"),
        html2 = os.path.join(READDIR, f"{SAMPLE}_2_fastqc.html")
    shell:
        r"""
        fastqc {input[0]} -o {READDIR}
        fastqc {input[1]} -o {READDIR}
        """

# --------------------
# ALIGNMENT (BWA-MEM)
# --------------------
rule bwa_index:
    input:
        REF_FASTA
    output:
        # BWA creates multiple index files; use one as proxy
        REF_FASTA + ".bwt"
    shell:
        r"""
        bwa index {input}
        """

rule align_bwa_mem:
    input:
        ref = REF_FASTA,
        bwt = REF_FASTA + ".bwt",
        r1 = R1,
        r2 = R2
    output:
        SAM
    params:
        rg = f"@RG\\tID:{SAMPLE}\\tPL:ILLUMINA\\tSM:{SAMPLE}"
    threads: 4
    shell:
        r"""
        mkdir -p {ALNDIR}
        bwa mem -t {threads} -R "{params.rg}" {input.ref} {input.r1} {input.r2} > {output}
        """

# --------------------
# MARK DUPLICATES (Spark) + BQSR
# --------------------
rule mark_duplicates:
    input:
        SAM
    output:
        DEDUP_BAM
    shell:
        r"""
        gatk MarkDuplicatesSpark -I {input} -O {output}
        """

rule bqsr_build:
    input:
        bam = DEDUP_BAM,
        ref = REF_FASTA,
        known = KNOWN_SITES_VCF
    output:
        BQSR_TABLE
    shell:
        r"""
        gatk BaseRecalibrator -I {input.bam} -R {input.ref} --known-sites {input.known} -O {output}
        """

rule bqsr_apply:
    input:
        bam = DEDUP_BAM,
        ref = REF_FASTA,
        table = BQSR_TABLE
    output:
        BQSR_BAM
    shell:
        r"""
        gatk ApplyBQSR -I {input.bam} -R {input.ref} --bqsr-recal-file {input.table} -O {output}
        """

# --------------------
# METRICS
# --------------------
rule alignment_metrics:
    input:
        bam = BQSR_BAM,
        ref = REF_FASTA
    output:
        ALIGN_METRICS
    shell:
        r"""
        mkdir -p {METDIR}
        gatk CollectAlignmentSummaryMetrics R={input.ref} I={input.bam} O={output}
        """

rule insert_size_metrics:
    input:
        bam = BQSR_BAM
    output:
        metrics = INSERT_METRICS,
        hist = INSERT_HISTO
    shell:
        r"""
        gatk CollectInsertSizeMetrics INPUT={input.bam} OUTPUT={output.metrics} HISTOGRAM_FILE={output.hist}
        """

# --------------------
# VARIANT CALLING
# --------------------
rule haplotype_caller:
    input:
        ref = REF_FASTA,
        bam = BQSR_BAM
    output:
        RAW_VCF
    shell:
        r"""
        mkdir -p {RESDIR}
        gatk HaplotypeCaller -R {input.ref} -I {input.bam} -O {output}
        """

rule select_snps:
    input:
        ref = REF_FASTA,
        vcf = RAW_VCF
    output:
        RAW_SNPS_VCF
    shell:
        r"""
        gatk SelectVariants -R {input.ref} -V {input.vcf} --select-type-to-include SNP -O {output}
        """

rule select_indels:
    input:
        ref = REF_FASTA,
        vcf = RAW_VCF
    output:
        RAW_INDELS_VCF
    shell:
        r"""
        gatk SelectVariants -R {input.ref} -V {input.vcf} --select-type-to-include INDEL -O {output}
        """

# --------------------
# FILTERS (your thresholds)
# --------------------
rule filter_snps:
    input:
        ref = REF_FASTA,
        vcf = RAW_SNPS_VCF
    output:
        FILT_SNPS_VCF
    shell:
        r"""
        gatk VariantFiltration \
          -R {input.ref} -V {input.vcf} -O {output} \
          -filter-name "QD_filter" -filter "QD < 2.0" \
          -filter-name "FS_filter" -filter "FS > 60.0" \
          -filter-name "MQ_filter" -filter "MQ < 40.0" \
          -filter-name "SOR_filter" -filter "SOR > 4.0" \
          -filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \
          -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0"
        """

rule filter_indels:
    input:
        ref = REF_FASTA,
        vcf = RAW_INDELS_VCF
    output:
        FILT_INDELS_VCF
    shell:
        r"""
        gatk VariantFiltration \
          -R {input.ref} -V {input.vcf} -O {output} \
          -filter-name "QD_filter" -filter "QD < 2.0" \
          -filter-name "FS_filter" -filter "FS > 200.0" \
          -filter-name "SOR_filter" -filter "SOR > 10.0"
        """

# --------------------
# KEEP ONLY PASS
# --------------------
rule pass_snps:
    input:
        FILT_SNPS_VCF
    output:
        PASS_SNPS_VCF
    shell:
        r"""
        gatk SelectVariants --exclude-filtered -V {input} -O {output}
        """

rule pass_indels:
    input:
        FILT_INDELS_VCF
    output:
        PASS_INDELS_VCF
    shell:
        r"""
        gatk SelectVariants --exclude-filtered -V {input} -O {output}
        """

# --------------------
# TABLE (no Funcotator, simple & robust)
# --------------------
rule variants_to_table_snps:
    input:
        PASS_SNPS_VCF
    output:
        SNPS_TABLE
    shell:
        r"""
        gatk VariantsToTable -V {input} -F AC -F AN -F DP -F AF -O {output}
        """
