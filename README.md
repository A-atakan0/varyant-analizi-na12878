# Exome Variant Calling and Clinical Interpretation: NA12878

![GATK4](https://img.shields.io/badge/GATK-4-blue) ![BWA](https://img.shields.io/badge/aligner-BWA--MEM-lightgrey) ![ClinVar](https://img.shields.io/badge/annotation-ClinVar-green)

## Objective

Build an end-to-end germline variant-calling pipeline (QC → alignment → duplicate marking → variant calling → filtering → clinical annotation) on the public NA12878 exome, and interpret variants in clinically important genes (*BRCA1*, *BRCA2*, *EGFR*) with ClinVar.

## Data

- **Sample:** NA12878 (GIAB / HG001), Garvan Institute HiSeq exome
- **Library:** NIST7035, lane L001, paired-end (~3.6 GB FASTQ, R1 + R2)
- **Source:** NCBI / GIAB FTP (ftp-trace.ncbi.nih.gov)
- **Reference:** GRCh38 (Ensembl primary assembly) · ClinVar VCF (GRCh38)

## Pipeline

```
FASTQ → FastQC → BWA-MEM (GRCh38) → samtools sort/index → GATK MarkDuplicates
      → GATK HaplotypeCaller → bcftools filter (QUAL>30) → gene-region extraction → ClinVar annotation
```

| Step | Tool |
|---|---|
| Quality control | FastQC |
| Alignment | BWA-MEM (index built once for GRCh38) |
| Sorting / indexing | samtools |
| Duplicate marking | GATK4 MarkDuplicates |
| Variant calling | GATK4 HaplotypeCaller (single-sample) |
| Filtering | bcftools (QUAL > 30) |
| Region extraction | bcftools: *BRCA1* (chr17), *BRCA2* (chr13), *EGFR* (chr7) |
| Annotation | ClinVar: CLNSIG, CLNDN, CLNREVSTAT |

## Results

### Alignment quality

| Metric | Value |
|---|---|
| Total reads | 40.4 M (20.2 M pairs) |
| Mapped | 99.85% |
| Properly paired | 99.08% |
| Singletons | 0.12% |

These values are in the expected high-quality range for exome data.

### Variant calling

- Raw variants (genome-wide): **280,970**
- After QUAL > 30: **280,970**. HaplotypeCaller already applies a default calling confidence threshold of 30, so this filter removed nothing. The count is genome-wide and includes off-target calls, because calling was not restricted to the exome capture regions.

### Clinical interpretation (ClinVar)

| Gene | Variants | ClinVar classification |
|---|---|---|
| *BRCA1* | 25 | All benign |
| *BRCA2* | 24 | All benign |
| *EGFR* | 21 | Mostly benign; some not in ClinVar |

All *BRCA1/BRCA2* variants being benign matches the known profile of NA12878, which carries no known pathogenic *BRCA1/2* mutation. This agreement acts as an independent check that the pipeline works. Several *EGFR* variants carry the "EGFR-related lung cancer" disease label but are still classified as benign, i.e. common population variants that have been studied in a lung cancer context.

## How to Reproduce

The analysis was first run interactively. The full pipeline is now collected in a Snakemake workflow (`workflow/Snakefile`), with all paths and settings in `config/config.yaml`.

```bash
# 1. Create the environment
conda env create -f envs/environment.yml
conda activate varyant-na12878

# 2. Download the FASTQ files, GRCh38 reference and ClinVar VCF into data/ and ref/
#    (paths are set in config/config.yaml)

# 3. Run the pipeline
snakemake --cores 8

# 4. Optional: benchmark against the GIAB HG001 truth set with hap.py
snakemake benchmark --cores 8 --use-conda
```

Workflow outputs are written to `results/workflow/`. Compared with the original interactive run, the workflow adds read groups, GATK's recommended hard filters (separately for SNPs and indels) and optional restriction to an exome capture BED, so variant counts will differ from the numbers reported above.

### Pipeline Validation

A synthetic test set with 30 known variants (24 SNPs, 6 indels) is included in `test/` and can be regenerated with `test/make_test_data.py` (seed 20261208). Run `snakemake benchmark --use-conda --configfile config/test.yaml` to compute precision and recall with hap.py. This is not a benchmark on real NA12878 data.

## Repository Structure

```
varyant-analizi-na12878/
├── config/    # config.yaml: input paths, gene regions, threads
├── envs/      # conda environments (pipeline, hap.py)
├── test/      # synthetic test data (reference, reads, truth/ClinVar VCFs)
├── workflow/  # Snakefile: the full pipeline
├── data/      # download logs (FASTQ files not included: too large)
├── ref/       # BWA index log (reference genome and ClinVar not included)
└── results/   # FastQC reports, gene-level and ClinVar-annotated VCFs, logs
```

## Limitations and Next Steps

- Only one library/lane (NIST7035, L001) was used; merging other GIAB lanes would increase depth.
- Single-sample calling; no joint genotyping.
- In the original interactive run, calling was not restricted to the exome capture BED and only a QUAL filter was applied. The Snakemake workflow adds GATK's recommended hard filters (QD, FS, MQ, SOR, MQRankSum, ReadPosRankSum) and optional capture-BED restriction; VQSR was not used.
- Calls were not benchmarked against the GIAB high-confidence truth set (e.g. with hap.py); this would quantify precision and recall.
- Variants absent from ClinVar were not interpreted; structural variants were not called (SNVs and small indels only).
- The reported results come from the original interactive run; they have not yet been regenerated with the Snakemake workflow.
- Learning/portfolio project; not for clinical diagnosis or decisions.

## Author

**Atakan Aslan** · Molecular Biology and Genetics, Sivas Cumhuriyet University
