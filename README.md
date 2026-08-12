# variant_calling

A [Snakemake](https://snakemake.readthedocs.io/) pipeline for **somatic short-variant calling** (SNVs/indels) from paired tumor–normal whole-exome or whole-genome sequencing (WES/WGS) data, following the GATK4 best-practices workflow (BWA → Picard → BQSR → Mutect2).

## Overview

Starting from raw paired-end FASTQ files, the pipeline performs:

1. **Read trimming** — quality trimming and adapter removal with `cutadapt`
2. **Alignment** — read mapping with `BWA-MEM`, coordinate sorting with `samtools`
3. **Duplicate marking** — `Picard MarkDuplicates`
4. **Base quality score recalibration (BQSR)** — `GATK BaseRecalibrator` / `ApplyBQSR` / `AnalyzeCovariates`
5. **Somatic variant calling** — `GATK Mutect2` on matched tumor/normal pairs
6. **Filtering** — read-orientation bias modeling, cross-sample contamination estimation, and `FilterMutectCalls`

The workflow is split into two Snakefiles:

| Snakefile | Purpose |
|---|---|
| `preprocessing.snakefile` | Raw FASTQ → trimmed, aligned, deduplicated BAM |
| `somatic_var_gatk.snakefile` | `include`s `preprocessing.snakefile`, then runs BQSR and Mutect2 somatic calling through to a filtered VCF |

`somatic_var_gatk.snakefile` is the main entry point — it pulls in all preprocessing rules automatically, so you don't need to run `preprocessing.snakefile` separately unless you only want aligned BAMs.

## Pipeline steps

```mermaid
flowchart TD
    A[Raw FASTQ R1 / R2] --> B[cutadapt: quality trim]
    B --> C[cutadapt: adapter trim]
    C --> D[BWA-MEM alignment]
    D --> E[samtools sort]
    E --> F[Picard MarkDuplicates]
    F --> G[GATK BaseRecalibrator]
    G --> H[GATK ApplyBQSR]
    H --> I[GATK AnalyzeCovariates]
    H --> J["GATK Mutect2 (tumor vs matched normal)"]
    J --> K[LearnReadOrientationModel]
    H --> L[GetPileupSummaries]
    L --> M[CalculateContamination]
    J --> N[FilterMutectCalls]
    K --> N
    M --> N
    N --> O[Filtered somatic VCF]
```

## Repository structure

```
variant_calling/
├── config/
│   ├── config.yaml        # paths, reference files, and per-tool parameters
│   └── samples.yaml        # sample list and tumor:normal pairings
├── schemas/
│   └── samples.schema.yaml # JSON schema for validating the sample sheet
├── preprocessing.snakefile         # trimming, alignment, dedup
├── somatic_var_gatk.snakefile      # BQSR + Mutect2 somatic calling (includes preprocessing.snakefile)
├── samples.csv              # one-column list of sample IDs
├── sample_info.csv          # sample IDs mapped to their raw FASTQ file paths
├── snakemake.submit         # example SLURM submission script
└── README.md
```

## Requirements

- [Snakemake](https://snakemake.readthedocs.io/) (tested with 5.2.x)
- Python 3 with `pandas`
- [cutadapt](https://cutadapt.readthedocs.io/)
- [BWA](https://github.com/lh3/bwa) (`bwa mem`)
- [samtools](http://www.htslib.org/)
- [Picard](https://broadinstitute.github.io/picard/) (Java)
- [GATK4](https://gatk.broadinstitute.org/) (`BaseRecalibrator`, `ApplyBQSR`, `AnalyzeCovariates`, `Mutect2`, `GetPileupSummaries`, `CalculateContamination`, `FilterMutectCalls`)

`snakemake.submit` shows an example of loading these as environment modules on an HPC cluster (SLURM); a `conda`-based setup (`snakemake --use-conda`) is also sketched out (commented) in that script if you'd rather use environment files.

You'll also need standard reference resources for your organism/build:

- A reference FASTA, indexed for BWA and GATK (`.fai`, sequence dictionary, BWA index files)
- Known-sites VCFs for BQSR (e.g. dbSNP, known indels)
- A target intervals BED file (for exome capture / region restriction)
- Optionally, a germline resource and a biallelic SNP panel for Mutect2's contamination/filtering steps

## Configuration

### `config/config.yaml`

Holds paths and per-step parameters. Adjust these for your own data before running:

| Section | Key(s) | Description |
|---|---|---|
| Reference | `genomeBuild`, `refFasta` | Genome build label and path to the reference FASTA |
| Sample sheets | `sample_reads`, `samples` | Paths to `sample_info.csv` and `samples.csv` |
| Trimming | `readsDirectory`, `trimDirectory`, `minLength` | Input FASTQ location, trimmed-read output directory, minimum read length after adapter trimming |
| Alignment | `bamDirectory`, `alignCN`, `alignPL` | BAM output directory and `@RG` center/platform tags for `bwa mem` |
| Duplicate marking | `picard_Mem`, `picard_Stringency`, `picard_removeDup`, `picard_createIndex`, `picardTools` | Picard JVM memory, validation stringency, dedup behavior, and path to `picard.jar` |
| BQSR | `bqsrDirectory`, `gatk_Mem`, `bqsr_SNP`, `bqsr_INDEL`, `bqsr_MILLS`, `bqsr_TARGET_INTERVAL`, `bqsr_INTERVAL_PADDING` | Known-sites VCFs, target intervals, and padding for base recalibration |
| Mutect2 | `callDirectory`, `mutect2_Mem`, `mutect2_resource`, `mutect2_af_allele`, `mutect2_soft_clipped`, `mutect2_interval_padding`, `mutect2_biallelic` | Somatic calling parameters, germline resource, and biallelic panel used for contamination estimation |

Set any unused resource (e.g. `bqsr_MILLS`, `mutect2_resource`, `mutect2_biallelic`) to `NA` — the rules branch on this to skip that input.

### `config/samples.yaml`

Lists all sample IDs and the tumor→normal pairings used for somatic calling:

```yaml
samples:
    SAMPLE_A
    SAMPLE_B
    SAMPLE_C
    SAMPLE_D

pairings:
  SAMPLE_C: SAMPLE_A   # tumor: matched normal
  SAMPLE_D: SAMPLE_B
```

### `samples.csv` / `sample_info.csv`

- **`samples.csv`** — single `sample` column listing every sample ID to process.
- **`sample_info.csv`** — `sample,read1,read2` reference table recording each sample's raw FASTQ paths.

Raw FASTQs are expected to follow the pattern:

```
{readsDirectory}/{sample}_R1.fastq.gz
{readsDirectory}/{sample}_R2.fastq.gz
```

### `schemas/samples.schema.yaml`

A JSON Schema describing the expected shape of the sample sheet, for use with Snakemake's `validate()` if/when sheet validation is wired in.

## Usage

1. **Clone the repository**

   ```bash
   git clone https://github.com/hyejin-cho/variant_calling.git
   cd variant_calling
   ```

2. **Edit `config/config.yaml`** with your reference genome, known-sites resources, target intervals, tool paths, and desired output directories.

3. **Edit `config/samples.yaml`** with your sample IDs and tumor:normal pairings, and update `samples.csv` / `sample_info.csv` to match.

4. **Dry-run** to check the DAG before committing compute:

   ```bash
   snakemake -s somatic_var_gatk.snakefile -n
   ```

5. **Run locally**:

   ```bash
   # Preprocessing only (trim, align, dedup)
   snakemake -s preprocessing.snakefile --cores 16

   # Full somatic pipeline (preprocessing + BQSR + Mutect2)
   snakemake -s somatic_var_gatk.snakefile --cores 16
   ```

6. **Run on a SLURM cluster** using the provided submission script:

   ```bash
   sbatch snakemake.submit somatic_var_gatk.snakefile
   ```

## Outputs

| Stage | Files |
|---|---|
| Trimming | `{trimDirectory}/{sample}_{R1,R2}_trim53.fastq`, `{sample}_{R1,R2}_trimadapter.fastq` |
| Alignment | `{bamDirectory}/{sample}.sorted.bam`, `{sample}.dedup.bam`, `{sample}.dedup.metrics` |
| BQSR | `{bqsrDirectory}/{sample}.recal.table`, `{sample}.BQSR.bam`, `{sample}.recal.anal.pdf` |
| Somatic calling | `{callDirectory}/{tumor}.somatic.vcf.gz`, `{tumor}.f1r2.tar.gz`, `{tumor}.read-ort-model.tar.gz` |
| Filtering | `{callDirectory}/{sample}_getpileupsummaries.table`, `{tumor}.contamination.table`, `{tumor}.filtered.vcf` |

`{tumor}.filtered.vcf` is the final filtered somatic call set for each tumor/normal pair.

## Notes before running on your own data

This pipeline is under active development — a few things worth checking in your local copy before a production run:

- `config/config.yaml` ships with example paths for a mouse (mm10) genome and a personal cluster directory layout — replace these with your own reference and output paths.
- A few keys referenced inside the Snakefiles (e.g. `alignNumCores`, `picard_Sorted`, `picard_clearDT`) aren't yet present in the example `config/config.yaml` — add them so the corresponding rules can resolve their parameters.
- `snakemake.submit` loads modules for `cutadapt`, `BWA`, `samtools`, and `picard`, but not GATK — add a `module load` line (or conda env) for GATK4 on your cluster.
- Double check that key names match exactly between `config/config.yaml` and the rules that read them (e.g. BQSR's Mills indels key) before a full run.

## License

No license file is currently included in this repository. Add a `LICENSE` file if you intend for others to reuse this code.
