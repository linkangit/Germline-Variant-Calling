# Germline Variant Calling with Snakemake (GATK4 Best Practices)

This repository contains a **Snakemake workflow** implementing the [GATK4 best practices](https://gatk.broadinstitute.org/hc/en-us/articles/360035535932) for **germline short variant discovery** from whole-genome sequencing (WGS) paired-end data.

It automates everything from **read download → alignment → recalibration → variant calling → filtering → summary tables**, ensuring reproducibility and portability.


## 🔧 Requirements

Make sure you have the following tools installed and in your `PATH`:

* [Snakemake](https://snakemake.readthedocs.io/)
* [bwa](http://bio-bwa.sourceforge.net/)
* [samtools](http://www.htslib.org/)
* [GATK 4+](https://gatk.broadinstitute.org/)
* [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
* `wget`, `gzip`, `grep`

---

## 🚀 Running the workflow

1. Clone this repo and `cd` into it.
2. Adjust the **`config.yaml`** file if needed (e.g. different reference or sample).
3. Run:

   ```bash
   snakemake -j 4
   ```

   Replace `4` with the number of cores you want to use.

The pipeline will automatically download input data, set up references, and produce **analysis-ready VCFs** and summary tables.


## 📂 Workflow overview

The workflow is organized into stages reflecting the **variant discovery lifecycle**.


### 1. Data acquisition

We start by downloading:

* Paired-end FASTQ files for the sample (default: **SRR062634** from 1000 Genomes Project).
* The human **hg38 reference genome** from UCSC.
* **Known variant sites (dbSNP)** required for base quality recalibration.

This ensures that all inputs are publicly available and reproducible.


### 2. Quality Control (QC)

We run **FastQC** on raw reads to check sequencing quality, GC content, and adapter contamination.
While this dataset looks clean, QC is essential for diagnosing issues before downstream steps.


### 3. Reference preparation

Before alignment, we prepare the reference genome:

* **BWA index** → needed for read mapping.
* **FAI index (`.fai`)** → for fast random access.
* **Sequence dictionary (`.dict`)** → required by GATK.

This step is **one-time only** per reference genome.


### 4. Read alignment (BWA-MEM)

Reads are aligned to the reference with **BWA-MEM**:

* We add **read group (RG) tags** (`ID`, `PL`, `SM`) — required by GATK to distinguish samples/platforms.
* Output is a **SAM file**.


### 5. Duplicate marking (GATK4 Spark)

PCR amplification during library prep can introduce duplicate reads.
We use **GATK MarkDuplicatesSpark** to:

* Identify and flag duplicate reads.
* Output a **coordinate-sorted, duplicate-marked BAM**.

This avoids duplicate reads biasing downstream analyses.


### 6. Base Quality Score Recalibration (BQSR)

Sequencing machines sometimes assign biased quality scores.
BQSR uses **known variant sites (dbSNP)** to model and correct systematic errors:

1. **BaseRecalibrator** → builds a recalibration model.
2. **ApplyBQSR** → adjusts quality scores in the BAM.

The result: a **clean, analysis-ready BAM**.


### 7. Alignment metrics

We collect:

* **AlignmentSummaryMetrics** → general mapping quality.
* **InsertSizeMetrics** → library insert size distribution.

These help assess library prep and sequencing quality.


### 8. Variant calling (HaplotypeCaller)

We run **GATK HaplotypeCaller** in single-sample mode:

* Produces an initial **VCF of raw variants** (SNPs + INDELs).


### 9. Variant separation

We split the raw VCF into:

* **SNPs**
* **INDELs**

Because filtering thresholds differ between them.


### 10. Variant filtering

We apply GATK’s **hard filters**:

* **SNP filters:**

  * QD < 2.0
  * FS > 60.0
  * MQ < 40.0
  * SOR > 4.0
  * MQRankSum < -12.5
  * ReadPosRankSum < -8.0

* **INDEL filters:**

  * QD < 2.0
  * FS > 200.0
  * SOR > 10.0

Variants failing these thresholds are flagged but retained in the file.


### 11. Selecting PASS variants

We retain only variants that pass all filters:

* **analysis-ready SNPs VCF**
* **analysis-ready INDELs VCF**

This produces **high-confidence calls** suitable for downstream analysis.


### 12. Summary tables

Finally, we extract key fields from SNPs into a **tab-delimited table**:

* **AC** (allele count)
* **AN** (allele number)
* **DP** (depth)
* **AF** (allele frequency)

This provides a simple summary for downstream statistical or visualization work.


## 🧭 Outputs

After a successful run, you’ll find:

* `work/aligned/` → BAMs and recalibration data.
* `work/results/` → raw and filtered VCFs + summary tables.
* `work/metrics/` → alignment and insert size metrics.
* `data/reads/` → input FASTQs.
* `ref/` → reference genome + indexes.


## 🎯 Why Snakemake?

Snakemake ensures:

* **Reproducibility** → every step has defined inputs/outputs.
* **Portability** → same workflow runs locally, on HPC, or in the cloud.
* **Scalability** → parallel execution across cores/nodes.
* **Traceability** → automatic DAG of jobs.

This workflow is both **educational** (clear step-by-step structure) and **practical** (can be adapted to real WGS analysis).
