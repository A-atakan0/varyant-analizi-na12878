# Exome Variant Calling and Clinical Interpretation: NA12878

> 🇹🇷 **Türkçe özet:** Halka açık NA12878 (GIAB/HG001) egzom verisiyle uçtan uca varyant analizi (BWA-MEM → GATK4 → bcftools) yapılmış, BRCA1, BRCA2 ve EGFR genlerindeki varyantlar ClinVar ile yorumlanmıştır. BRCA1/2 varyantlarının tamamının benign çıkması NA12878'in bilinen profiliyle uyumludur.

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

## Repository Structure

```
varyant-analizi-na12878/
├── data/      # download logs (FASTQ files not included: too large)
├── ref/       # BWA index log (reference genome and ClinVar not included)
└── results/   # FastQC reports, gene-level and ClinVar-annotated VCFs, BAM index, logs
```

## Limitations and Next Steps

- Only one library/lane (NIST7035, L001) was used; merging other GIAB lanes would increase depth.
- Single-sample calling; no joint genotyping.
- Calling was not restricted to the exome capture BED, and only a QUAL filter was applied. GATK's recommended hard filters (QD, FS, MQ, SOR, MQRankSum, ReadPosRankSum) or VQSR would give a cleaner call set.
- Calls were not benchmarked against the GIAB high-confidence truth set (e.g. with hap.py); this would quantify precision and recall.
- Variants absent from ClinVar were not interpreted; structural variants were not called (SNVs and small indels only).
- Commands were run interactively; they are not yet collected into a script.
- Learning/portfolio project; not for clinical diagnosis or decisions.

## Author

**Atakan Aslan** · Molecular Biology and Genetics, Sivas Cumhuriyet University
