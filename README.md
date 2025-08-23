# Germline Variant Calling Pipeline Tutorial: From Raw Reads to High-Quality Variants

This comprehensive tutorial walks through a complete germline variant calling pipeline using GATK (Genome Analysis Toolkit) best practices, explaining the biological rationale and computational approaches behind each step.

## Table of Contents
1. [Pipeline Overview](#pipeline-overview)
2. [Data Preparation & Downloads](#data-preparation--downloads)
3. [Quality Control Assessment](#quality-control-assessment)
4. [Read Alignment](#read-alignment)
5. [Post-Alignment Processing](#post-alignment-processing)
6. [Base Quality Score Recalibration (BQSR)](#base-quality-score-recalibration-bqsr)
7. [Quality Metrics Collection](#quality-metrics-collection)
8. [Variant Discovery](#variant-discovery)
9. [Variant Filtering](#variant-filtering)
10. [Final Processing & Annotation](#final-processing--annotation)

---

## Pipeline Overview

### What is Germline Variant Calling?
Germline variant calling identifies genetic differences (SNPs and indels) present in an individual's DNA compared to a reference genome. Unlike somatic variants (found in tumors), germline variants are:
- Present in all cells of an organism
- Inherited or occurred during early development
- Important for understanding genetic diseases, pharmacogenomics, and population genetics

### Pipeline Architecture
This Snakemake pipeline follows GATK best practices and processes:
- **Input**: Paired-end FASTQ files from whole-genome or exome sequencing
- **Output**: High-quality, analysis-ready variant calls in VCF format
- **Reference**: Human genome build hg38
- **Standards**: GATK 4.x best practices workflow

### Key Components
```
Raw FASTQ → QC → Alignment → Duplicate Removal → BQSR → Variant Calling → Filtering → Analysis-Ready VCF
```

---

## Data Preparation & Downloads

### Step 1: Configuration and File Structure

```yaml
# Example config.yaml
sample: "NA12878"
dirs:
  ref: "reference"
  reads: "reads" 
  aligned: "aligned"
  results: "results"
  metrics: "metrics"

reads:
  r1: "https://example.com/sample_R1.fastq.gz"
  r2: "https://example.com/sample_R2.fastq.gz"

reference:
  fasta_url: "https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta.gz"
  known_sites_vcf_url: "https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf"
```

**Directory Structure Created:**
```
project/
├── reference/          # Reference genome and annotations
├── reads/             # Raw and processed FASTQ files  
├── aligned/           # SAM/BAM alignment files
├── results/           # Final variant calls
└── metrics/           # Quality control metrics
```

### Step 2: Reference Genome Preparation

```python
rule download_reference:
    output: REF_FASTA_GZ
    shell: "wget -O {output} {params.url}"

rule gunzip_reference:
    input: REF_FASTA_GZ
    output: REF_FASTA
    shell: "gunzip -c {input} > {output}"
```

**What's happening:**
- Downloads the hg38 human reference genome (3.2 GB compressed)
- Decompresses to create the primary FASTA file
- This serves as the "map" against which all reads are aligned

**Why hg38?**
- Most current human reference genome build
- Improved accuracy over hg19/GRCh37
- Better representation of population diversity
- Required for compatibility with current variant databases

### Step 3: Reference Genome Indexing

```python
rule index_reference_faidx:
    input: REF_FASTA
    output: REF_FAI
    shell: "samtools faidx {input}"

rule create_reference_dict:
    input: REF_FASTA
    output: REF_DICT  
    shell: "gatk CreateSequenceDictionary R={input} O={output}"
```

**Purpose of indexing:**
- **FAIDX (.fai)**: Enables fast random access to genome sequences
- **Dictionary (.dict)**: GATK-specific index containing chromosome information
- Both are required for efficient genome navigation during analysis

**Technical details:**
- FAIDX creates byte-offset indices for each chromosome
- Dictionary contains sequence names, lengths, and checksums
- These indices dramatically speed up region-specific operations

### Step 4: Known Sites Database

```python
rule download_known_sites:
    output:
        vcf = KNOWN_SITES_VCF,
        idx = KNOWN_SITES_VCF_IDX
    shell:
        "wget -O {output.vcf} {params.vcf_url}"
        "wget -O {output.idx} {params.idx_url}"
```

**What are "known sites"?**
- Database of previously discovered variants (dbSNP)
- Contains >150 million known human variants
- Used for Base Quality Score Recalibration (BQSR)
- Helps distinguish real variants from sequencing errors

**Why this matters:**
- Sequencing errors often occur at the same positions across samples
- Known variants help calibrate quality scores accurately
- Improves downstream variant calling sensitivity and specificity

---

## Quality Control Assessment

### Step 5: FastQC Analysis

```python
rule fastqc:
    input: R1, R2
    output:
        html1 = os.path.join(READDIR, f"{SAMPLE}_1_fastqc.html"),
        html2 = os.path.join(READDIR, f"{SAMPLE}_2_fastqc.html")
    shell:
        "fastqc {input[0]} -o {READDIR}"
        "fastqc {input[1]} -o {READDIR}"
```

**FastQC Assessment Areas:**

| Metric | Good Quality | Poor Quality | Impact |
|--------|-------------|--------------|---------|
| **Per Base Quality** | >30 across read | <20 at 3' end | Alignment accuracy |
| **Per Sequence Quality** | Peak at >35 | Peak at <25 | Overall data quality |
| **GC Content** | ~42% (human) | Unusual distribution | Bias indicators |
| **Sequence Duplication** | <20% | >50% | PCR over-amplification |
| **Adapter Content** | <5% | >10% | Need trimming |

**Interpreting Results:**
- **Green**: Good quality, proceed with confidence
- **Yellow**: Acceptable but monitor in downstream analysis  
- **Red**: Poor quality, consider additional preprocessing

**Common Quality Issues:**
```
Quality Score Distribution:
Good:  ████████████████████ (Q30+)
OK:    ████████████▓▓▓▓▓▓▓▓ (Q20-30)  
Poor:  ████▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ (<Q20)
```

---

## Read Alignment

### Step 6: BWA-MEM Alignment

```python
rule bwa_index:
    input: REF_FASTA
    output: REF_FASTA + ".bwt"
    shell: "bwa index {input}"

rule align_bwa_mem:
    input:
        ref = REF_FASTA,
        r1 = R1, r2 = R2
    output: SAM
    params:
        rg = f"@RG\\tID:{SAMPLE}\\tPL:ILLUMINA\\tSM:{SAMPLE}"
    threads: 4
    shell:
        "bwa mem -t {threads} -R '{params.rg}' {input.ref} {input.r1} {input.r2} > {output}"
```

**BWA-MEM Algorithm:**
1. **Seeding**: Finds exact matches between reads and reference
2. **Extension**: Extends seeds using local alignment
3. **Rescue**: Attempts to align unmapped mate pairs
4. **Scoring**: Assigns mapping quality scores

**Read Group Information (@RG):**
- **ID**: Unique identifier for this sequencing run
- **PL**: Platform (ILLUMINA, ION, PACBIO, etc.)
- **SM**: Sample name (critical for multi-sample analysis)
- **LB**: Library (important for PCR duplicate detection)

**Alignment Quality Metrics:**
```
Mapping Quality (MAPQ) Score Interpretation:
60: Unique alignment, high confidence
30: Multiple possible alignments  
20: Alignment likely correct
0:  Multiple equally good alignments (ambiguous)
```

**Why BWA-MEM?**
- Optimized for reads 70bp-1Mbp (perfect for Illumina)
- Handles structural variations better than BWA-ALN
- Fast and memory-efficient
- Industry standard for human genome alignment

---

## Post-Alignment Processing

### Step 7: Duplicate Marking

```python
rule mark_duplicates:
    input: SAM
    output: DEDUP_BAM
    shell: "gatk MarkDuplicatesSpark -I {input} -O {output}"
```

**What are PCR duplicates?**
PCR duplicates arise during library preparation:
```
Original DNA fragment → PCR amplification → Multiple identical reads
Fragment: ATCGATCGATCG
Reads:    ATCGATCGATCG  ← Original
          ATCGATCGATCG  ← Duplicate  
          ATCGATCGATCG  ← Duplicate
```

**Why remove duplicates?**
- **Bias prevention**: Avoid over-representation of certain regions
- **Accurate quantification**: Ensure variant frequencies reflect biology
- **Statistical validity**: Prevent inflated confidence in variant calls
- **Storage efficiency**: Reduce file sizes significantly

**MarkDuplicatesSpark advantages:**
- Faster than traditional MarkDuplicates
- Better memory usage for large datasets
- Automatic sorting and indexing
- Maintains all read information (just flags duplicates)

**Quality metrics produced:**
- Duplication rate (typically 10-30% for good libraries)
- Optical duplicate rate (should be <5%)
- Library complexity estimates

---

## Base Quality Score Recalibration (BQSR)

### Step 8: Building Recalibration Model

```python
rule bqsr_build:
    input:
        bam = DEDUP_BAM,
        ref = REF_FASTA,
        known = KNOWN_SITES_VCF
    output: BQSR_TABLE
    shell:
        "gatk BaseRecalibrator -I {input.bam} -R {input.ref} --known-sites {input.known} -O {output}"
```

**The Problem with Raw Quality Scores:**
Sequencing machines assign quality scores, but these are often inaccurate:
- **Systematic errors**: Certain sequence contexts prone to errors
- **Position-dependent bias**: Quality decreases toward read ends
- **Machine learning bias**: Instruments over/under-estimate error rates

**BQSR Solution:**
1. **Data Collection**: Analyze mismatches at known variant sites
2. **Model Building**: Learn patterns of quality score inaccuracy
3. **Recalibration**: Adjust scores based on learned patterns
4. **Application**: Apply corrections to all base calls

### Step 9: Applying Recalibration

```python
rule bqsr_apply:
    input:
        bam = DEDUP_BAM,
        table = BQSR_TABLE
    output: BQSR_BAM
    shell:
        "gatk ApplyBQSR -I {input.bam} --bqsr-recal-file {input.table} -O {output}"
```

**Recalibration Process:**
```
Before BQSR: Reported Q30, Actual Q20 (overestimate)
After BQSR:  Reported Q30, Actual Q30 (accurate)
```

**Benefits of BQSR:**
- **Improved accuracy**: Quality scores better reflect true error rates
- **Better variant calling**: More accurate confidence estimates
- **Reduced false positives**: Fewer spurious variant calls
- **Standardization**: Consistent quality across different sequencing runs

**When BQSR helps most:**
- Older sequencing data with less accurate quality scores
- Data with systematic biases (GC content, sequence context)
- Multi-sample analyses requiring consistent quality metrics

---

## Quality Metrics Collection

### Step 10: Alignment Summary Metrics

```python
rule alignment_metrics:
    input:
        bam = BQSR_BAM,
        ref = REF_FASTA
    output: ALIGN_METRICS
    shell:
        "gatk CollectAlignmentSummaryMetrics R={input.ref} I={input.bam} O={output}"
```

**Key Alignment Metrics:**

| Metric | Excellent | Good | Concerning |
|--------|-----------|------|------------|
| **Total Reads** | >50M | >20M | <10M |
| **% Aligned** | >95% | >90% | <85% |
| **% Properly Paired** | >90% | >85% | <80% |
| **Mean Coverage** | >30X | >20X | <15X |
| **% Duplicates** | <15% | <25% | >40% |

### Step 11: Insert Size Metrics

```python
rule insert_size_metrics:
    input: bam = BQSR_BAM
    output:
        metrics = INSERT_METRICS,
        hist = INSERT_HISTO
    shell:
        "gatk CollectInsertSizeMetrics INPUT={input.bam} OUTPUT={output.metrics} HISTOGRAM_FILE={output.hist}"
```

**Insert Size Analysis:**
- **Insert size**: Distance between paired-end read start positions
- **Expected range**: Typically 300-500bp for standard libraries
- **Library quality indicator**: Tight distribution suggests good library prep

**Interpretation:**
```
Good Library:     ████████████     (narrow peak ~400bp)
Poor Library:     ████▓▓▓▓████     (broad distribution)
Contamination:    ████    ████     (multiple peaks)
```

---

## Variant Discovery

### Step 12: HaplotypeCaller

```python
rule haplotype_caller:
    input:
        ref = REF_FASTA,
        bam = BQSR_BAM
    output: RAW_VCF
    shell:
        "gatk HaplotypeCaller -R {input.ref} -I {input.bam} -O {output}"
```

**HaplotypeCaller Algorithm:**
1. **Active Region Detection**: Identifies regions likely containing variants
2. **Local Assembly**: Rebuilds sequence graphs around potential variants
3. **Haplotype Alignment**: Aligns reads to candidate haplotypes
4. **Genotype Likelihood**: Calculates probabilities for each genotype
5. **Variant Calling**: Emits variants above confidence threshold

**Why HaplotypeCaller?**
- **Handles complex variants**: Better at indels and MNPs than previous methods
- **Local assembly**: Reduces alignment artifacts
- **Probabilistic framework**: Provides accurate confidence scores
- **Population-aware**: Can incorporate population priors

**Raw VCF Contents:**
```vcf
##fileformat=VCFv4.2
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  SAMPLE
chr1    12345   .       A       T       45.77   .       DP=10   GT:DP   0/1:10
```

### Step 13: Variant Type Separation

```python
rule select_snps:
    input: vcf = RAW_VCF
    output: RAW_SNPS_VCF
    shell:
        "gatk SelectVariants -V {input.vcf} --select-type-to-include SNP -O {output}"

rule select_indels:
    input: vcf = RAW_VCF
    output: RAW_INDELS_VCF
    shell:
        "gatk SelectVariants -V {input.vcf} --select-type-to-include INDEL -O {output}"
```

**Why separate SNPs and indels?**
- **Different error profiles**: SNPs and indels have distinct quality characteristics
- **Tailored filtering**: Each variant type needs specific filter thresholds
- **Downstream analysis**: Many tools require separate handling

**Variant Types:**
- **SNP (Single Nucleotide Polymorphism)**: A→T, G→C, etc.
- **Indel (Insertion/Deletion)**: ATCG→A (deletion), A→ATCG (insertion)
- **MNP (Multi-Nucleotide Polymorphism)**: AT→GC
- **Complex**: Combination of above types

---

## Variant Filtering

### Step 14: SNP Filtering

```python
rule filter_snps:
    input: vcf = RAW_SNPS_VCF
    output: FILT_SNPS_VCF
    shell:
        """
        gatk VariantFiltration \\
          -V {input.vcf} -O {output} \\
          -filter-name "QD_filter" -filter "QD < 2.0" \\
          -filter-name "FS_filter" -filter "FS > 60.0" \\
          -filter-name "MQ_filter" -filter "MQ < 40.0" \\
          -filter-name "SOR_filter" -filter "SOR > 4.0" \\
          -filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \\
          -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0"
        """
```

**SNP Filter Explanations:**

| Filter | Threshold | Purpose | Biological Interpretation |
|--------|-----------|---------|---------------------------|
| **QD < 2.0** | Quality by Depth | Low-confidence variants | Insufficient evidence relative to coverage |
| **FS > 60.0** | Fisher Strand | Strand bias | Variant only seen on one DNA strand |
| **MQ < 40.0** | Mapping Quality | Poor alignment | Reads align to multiple genome locations |
| **SOR > 4.0** | Strand Odds Ratio | Strand bias (alternative) | More sophisticated strand bias test |
| **MQRankSum < -12.5** | Mapping Quality Rank Sum | Alignment quality difference | Ref/alt reads have different alignment quality |
| **ReadPosRankSum < -8.0** | Read Position Rank Sum | Position bias | Variants only at read ends (technical artifact) |

### Step 15: Indel Filtering

```python
rule filter_indels:
    input: vcf = RAW_INDELS_VCF
    output: FILT_INDELS_VCF
    shell:
        """
        gatk VariantFiltration \\
          -V {input.vcf} -O {output} \\
          -filter-name "QD_filter" -filter "QD < 2.0" \\
          -filter-name "FS_filter" -filter "FS > 200.0" \\
          -filter-name "SOR_filter" -filter "SOR > 10.0"
        """
```

**Why different thresholds for indels?**
- **Higher error rate**: Indels are harder to call accurately than SNPs
- **Different bias patterns**: Strand bias thresholds need adjustment
- **Alignment challenges**: Indels cause more alignment artifacts

**Indel-specific considerations:**
- More relaxed Fisher Strand threshold (200.0 vs 60.0)
- Higher SOR threshold (10.0 vs 4.0)
- No mapping quality filters (indels inherently more ambiguous)

---

## Final Processing & Annotation

### Step 16: Selecting PASS Variants

```python
rule pass_snps:
    input: FILT_SNPS_VCF
    output: PASS_SNPS_VCF
    shell: "gatk SelectVariants --exclude-filtered -V {input} -O {output}"

rule pass_indels:
    input: FILT_INDELS_VCF
    output: PASS_INDELS_VCF
    shell: "gatk SelectVariants --exclude-filtered -V {input} -O {output}"
```

**Filter Status in VCF:**
```vcf
# Before filtering
chr1  12345  .  A  T  45.77  .         DP=10  GT:DP  0/1:10

# After filtering (failed)
chr1  12345  .  A  T  45.77  QD_filter DP=10  GT:DP  0/1:10

# After selecting PASS only - variant removed from final VCF
```

**Analysis-Ready Variants:**
- Only variants passing all quality filters
- High confidence for downstream analysis
- Suitable for clinical interpretation
- Compatible with annotation tools

### Step 17: Variant Summary Table

```python
rule variants_to_table_snps:
    input: PASS_SNPS_VCF
    output: SNPS_TABLE
    shell:
        "gatk VariantsToTable -V {input} -F AC -F AN -F DP -F AF -O {output}"
```

**Table Fields:**
- **AC (Allele Count)**: Number of alternate alleles observed
- **AN (Allele Number)**: Total number of alleles examined
- **DP (Depth)**: Total read depth at variant position
- **AF (Allele Frequency)**: Frequency of alternate allele

**Example output:**
```tsv
CHROM   POS     AC      AN      DP      AF
chr1    12345   1       2       25      0.5
chr1    67890   2       2       30      1.0
```

---

## Pipeline Quality Assessment

### Expected Results for High-Quality Data

**Alignment Metrics:**
- **>95% reads aligned**: Good reference compatibility
- **>90% properly paired**: Correct insert size distribution
- **15-25% duplicates**: Normal for WGS, <10% for targeted

**Variant Calling Results:**
- **3-4 million SNPs**: Typical for human WGS
- **300,000-500,000 indels**: Expected indel count
- **70-80% variants PASS filters**: Good data quality indicator

**Coverage Distribution:**
- **Mean coverage >30X**: Sufficient for confident calling
- **>90% bases >20X**: Good genome coverage
- **Uniform distribution**: Indicates unbiased sequencing

### Common Issues and Troubleshooting

**Problem 1: Low alignment rate (<90%)**
- **Possible causes**: Wrong reference genome, poor quality reads, contamination
- **Solutions**: Check FastQC, verify reference version, screen for contamination

**Problem 2: High duplicate rate (>40%)**
- **Possible causes**: Over-amplified library, low input DNA
- **Solutions**: Review library prep protocol, consider UMIs for future

**Problem 3: Too few variants (<2M SNPs)**
- **Possible causes**: Over-filtering, low coverage, sample quality
- **Solutions**: Relax filters, check coverage distribution, review QC metrics

**Problem 4: Excessive false positives**
- **Possible causes**: Under-filtering, systematic errors
- **Solutions**: Tighten filters, check for batch effects, validate subset

---

## Downstream Analysis Options

### Variant Annotation
```bash
# Add functional annotations
vep --input analysis-ready-snps.vcf --output annotated-snps.vcf
```

### Population Analysis
```bash  
# Compare to population databases
vcftools --vcf analysis-ready-snps.vcf --freq
```

### Clinical Interpretation
```bash
# Extract clinically relevant variants
vcftools --vcf analysis-ready-snps.vcf --bed clinical-regions.bed
```

### Quality Control
```bash
# Generate additional QC metrics
bcftools stats analysis-ready-snps.vcf > variant-stats.txt
```

---

## Best Practices Summary

### Data Processing
1. **Start with high-quality data**: Good input = good output
2. **Follow GATK best practices**: Time-tested, peer-reviewed methods
3. **Monitor quality metrics**: Catch issues early in pipeline
4. **Document parameters**: Ensure reproducibility

### Variant Filtering  
1. **Conservative filtering**: Better to miss low-quality variants
2. **Validate on known variants**: Check sensitivity on truth sets
3. **Population-appropriate filtering**: Adjust for ancestry-specific patterns
4. **Manual review**: Inspect high-impact variants individually

### Analysis Workflow
1. **Incremental validation**: Check results at each major step
2. **Batch effects**: Process similar samples together
3. **Version control**: Track software versions and parameters
4. **Backup critical files**: Protect against data loss

### Clinical Applications
1. **Additional validation**: Sanger sequencing for clinical variants
2. **Population databases**: Compare to gnomAD, ClinVar, etc.
3. **Functional prediction**: Use multiple prediction algorithms
4. **Expert review**: Involve clinical geneticists for interpretation

---

## Conclusion

This germline variant calling pipeline represents current best practices for identifying high-quality genetic variants from sequencing data. The workflow balances sensitivity (finding real variants) with specificity (avoiding false positives) through:

- **Rigorous quality control** at every step
- **State-of-the-art algorithms** (BWA-MEM, HaplotypeCaller)
- **Evidence-based filtering** using established thresholds
- **Comprehensive documentation** for reproducibility

The resulting variant calls are suitable for:
- Population genetics studies
- Disease association analysis  
- Clinical genetic testing
- Pharmacogenomic applications
- Personal genomics

Remember that variant calling is just the beginning - proper interpretation requires additional annotation, population comparison, and clinical expertise. The pipeline provides the high-quality foundation needed for confident downstream analysis. 🧬📊
