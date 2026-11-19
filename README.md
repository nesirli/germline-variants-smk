# germline-snv-cnv-sv

> **An end-to-end clinical germline Snakemake pipeline managed with Pixi for joint SNV/Indel, CNV, and SV calling (BWA, GATK4, CNVkit, Manta), clinical annotation (VEP & AnnotSV), ACMG-style prioritization, and GIAB HG002 validation.**

![Snakemake](https://shields.io)
![Pixi](https://shields.io)
![Reference](https://shields.io)
![Benchmark](https://shields.io)

---

## Overview

In clinical genomics, detecting the full spectrum of germline variation requires specialized algorithms running from a unified alignment. This repository demonstrates a production-style, lockfile-reproducible single-sample germline **Snakemake + Pixi** workflow built around **GIAB HG002 (NA24385)**:

1. **Unified Upstream Processing:** Read QC (`fastp`), alignment to `GRCh38` (`BWA-MEM`), duplicate marking (`GATK MarkDuplicates`), and clinical coverage metrics (`mosdepth`, `% bases ≥ 20x`).
2. **Parallel Variant Calling:**
   * **SNVs & Small Indels (<50 bp):** `GATK4 HaplotypeCaller` (GVCF mode) + `GenotypeGVCFs` + `VariantFiltration`.
   * **Copy Number Variants (CNVs):** `CNVkit` (flat-reference mode for single-sample analysis).
   * **Structural Variants (SVs):** `Manta`.
3. **Clinical Annotation & Prioritization:**
   * **SNVs/Indels:** `Ensembl VEP` (ClinVar, gnomAD, SpliceAI, MANE Select).
   * **CNVs & SVs:** `AnnotSV` (ClinGen, OMIM, gnomAD-SV, DGV).
   * **Triage:** Automated filtering against the **ACMG SF v3.2** actionable gene list (`gnomAD AF < 0.01`) + automated **IGV** visual verification snapshots.
4. **Analytical Validation:** Benchmarked against NIST/GIAB truth sets using `hap.py` (SNVs/Indels) and `truvari` (SVs).

---

## Pipeline Architecture

```text
FASTQ (GIAB HG002)
  │
  ▼
[fastp] ──► [BWA-MEM + samtools sort] ──► [GATK MarkDuplicates] ──► [mosdepth + MultiQC]
                                                   │
                               ┌───────────────────┼───────────────────┐
                               ▼                   ▼                   ▼
                          (SNV/Indel)            (CNV)                (SV)
                       GATK HC / GT / VF        CNVkit               Manta
                               │                   │                   │
                               ▼                   └─────────┬─────────┘
                         [Ensembl VEP]                   [AnnotSV]
                               │                             │
                               └──────────────┬──────────────┘
                                              ▼
                               [ACMG SF v3.2 Prioritization Script]
                                              │
                                     ┌────────┴────────┐
                                     ▼                 ▼
                               Clinical HTML/PDF   IGV Batch
                                Summary Report     Snapshots
```

---

## Analytical Validation (GIAB HG002)

*Benchmark metrics will be populated upon completion of Phase 3 validation.*

| Variant Class | Caller | Truth Set | Precision | Recall | F1-Score | Tool |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **SNV** | GATK4 HaplotypeCaller | NIST v4.2.1 | *TBD* | *TBD* | *TBD* | `hap.py` |
| **Indel** | GATK4 HaplotypeCaller | NIST v4.2.1 | *TBD* | *TBD* | *TBD* | `hap.py` |
| **SV (DEL/INS)** | Manta | GIAB Tier1 v0.6 | *TBD* | *TBD* | *TBD* | `truvari` |

---

## Project Roadmap & TODOs

### Phase 0: Pixi Environment & Task Setup
- [ ] Initialize `pixi.toml` with `conda-forge` and `bioconda` channels and commit `pixi.lock` for deterministic builds.
- [ ] Configure isolated Pixi feature environments (`default`, `legacy-py2` for `manta` and `hap-py`, `annotation`) to prevent Python 2.7 vs. Python 3 dependency conflicts.
- [ ] Define shortcut tasks in `pixi.toml` (`pixi run dry-run`, `pixi run test`, `pixi run dag`).

### Phase 1: Dataset & Reference Setup (GIAB HG002 / NA24385)
- [ ] Download `GRCh38` primary assembly FASTA and build `bwa index`, `samtools faidx`, and `gatk CreateSequenceDictionary` indices.
- [ ] Acquire **GIAB HG002** sequencing data:
  - [ ] *Option A (Lightweight test profile — Recommended):* Downsampled HG002 `chr17` (BRCA1 region) + `chr20` WGS FASTQs (~2–5 GB) for rapid local execution (<45 mins).
  - [ ] *Option B (Full scale):* Full 30x HG002 WGS FASTQs from NIST/GIAB FTP or AWS Open Data.
- [ ] Download GIAB HG002 truth VCFs & high-confidence BED regions:
  - [ ] SNV/Indel truth set: `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` + `.bed`
  - [ ] SV truth set: `HG002_SVs_Tier1_v0.6.vcf.gz` + `.bed`
- [ ] Download local annotation caches for offline reproducibility (`VEP` cache + ClinVar/gnomAD/SpliceAI, and `AnnotSV` human database).

### Phase 2: Core Unified Snakemake Pipeline
- [ ] Set up Snakemake repository structure (`workflow/Snakefile`, `workflow/rules/`, `workflow/scripts/`, `config/`).
- [ ] **Rule Module 1 — QC & Alignment (`workflow/rules/align_qc.smk`):**
  - [ ] Adapter trimming & read QC with `fastp`.
  - [ ] Alignment with `bwa mem` (including proper `@RG` read group tags required by GATK) and coordinate sorting with `samtools sort`.
  - [ ] Duplicate marking and BAM indexing via `gatk MarkDuplicates` (`--CREATE_INDEX true`).
  - [ ] Coverage depth QC with `mosdepth` (verify ≥20x clinical coverage threshold) and aggregate with `MultiQC`.
- [ ] **Rule Module 2 — SNV & Indel Calling (`workflow/rules/snv_indel.smk`):**
  - [ ] Run `gatk HaplotypeCaller` in `-ERC GVCF` mode followed by `gatk GenotypeGVCFs`.
  - [ ] Apply `gatk VariantFiltration` hard-filtering thresholds (`QD`, `FS`, `SOR`, `MQ`, `MQRankSum`, `ReadPosRankSum`) for single-sample execution.
- [ ] **Rule Module 3 — CNV Calling (`workflow/rules/cnv.smk`):**
  - [ ] Generate a single-sample flat reference (`cnvkit.py reference`) and run `CNVkit` (`--method wgs` or capture BEDs).
  - [ ] Export segmented calls to standard `.vcf` format (`cnvkit.py export vcf`).
- [ ] **Rule Module 4 — SV Calling (`workflow/rules/sv.smk`):**
  - [ ] Run `Manta` (`configManta.py` + `runWorkflow.py`; include `--exome` flag if running WES).
  - [ ] Filter for `PASS` structural variants.
- [ ] **Rule Module 5 — Clinical Annotation (`workflow/rules/annotate.smk`):**
  - [ ] Annotate SNV/Indel VCF with `Ensembl VEP` (ClinVar, gnomAD AF, SpliceAI, MANE Select transcripts).
  - [ ] Merge/standardize CNVkit and Manta VCFs and annotate with `AnnotSV` (ClinGen HI/TS, OMIM, gnomAD-SV).

### Phase 3: Clinical Differentiators & Validation
- [ ] **Benchmarking Rules (`workflow/rules/benchmark.smk`):**
  - [ ] Run `hap.py` on filtered GATK calls against NIST v4.2.1 truth set.
  - [ ] Run `truvari bench` on Manta `PASS` SVs against GIAB Tier1 v0.6 SV truth set.
  - [ ] Populate the **Analytical Validation** table in this README with actual Precision, Recall, and F1 scores.
- [ ] **ACMG-Style Prioritization Script (`workflow/scripts/prioritize_variants.py`):**
  - [ ] Filter VEP + AnnotSV outputs for rare (`gnomAD AF < 0.01`), exonic/splice-site, or ClinVar Pathogenic/Likely Pathogenic variants.
  - [ ] Intersect candidates with the **ACMG SF v3.2** (81 actionable genes) BED/gene list.
  - [ ] Generate a clean, clinician-readable **HTML/PDF Clinical Summary Report**.
- [ ] **Automated IGV Visual Verification (`workflow/scripts/make_igv_batch.py`):**
  - [ ] Generate an IGV batch script from the top 3–5 prioritized variants (including at least one CNV/SV breakpoint).
  - [ ] Run headless `igv.sh` via `xvfb-run` to save PNG alignment snapshots into `results/igv_snapshots/` and embed an example in this README.

---

## Repository Structure

```text
germline-snv-cnv-sv/
├── pixi.toml                       # Pixi workspace, multi-feature envs & task definitions
├── pixi.lock                       # Exact lockfile for 100% reproducible environments
├── config/
│   ├── config.yaml                 # Main pipeline configuration & reference paths
│   └── config_test.yaml            # Lightweight HG002 chr17+chr20 test profile
├── workflow/
│   ├── Snakefile                   # Master Snakemake entrypoint (rule all + includes)
│   ├── rules/
│   │   ├── align_qc.smk            # fastp, bwa mem, samtools, gatk MarkDuplicates, mosdepth, multiqc
│   │   ├── snv_indel.smk           # gatk HaplotypeCaller, GenotypeGVCFs, VariantFiltration
│   │   ├── cnv.smk                 # CNVkit flat reference + calling + VCF export
│   │   ├── sv.smk                  # Manta configuration, execution & PASS filtering
│   │   ├── annotate.smk            # Ensembl VEP & AnnotSV clinical annotation
│   │   ├── prioritize.smk          # ACMG SF v3.2 filtering & IGV snapshot automation
│   │   └── benchmark.smk           # hap.py & truvari GIAB HG002 validation
│   └── scripts/
│       ├── prioritize_variants.py  # ACMG SF v3.2 filtering & HTML report generator
│       └── make_igv_batch.py       # Automated IGV batch script builder
├── resources/
│   └── acmg_sf_v3.2_genes.bed      # Target clinical gene coordinates
├── docs/
│   └── igv_example.png             # Sample IGV breakpoint screenshot
└── README.md
```

---

## Quick Start (Target Interface)

```bash
# 1. Install Pixi (if not already installed)
curl -fsSL https://pixi.sh | bash

# 2. Clone the repository & install locked environments
git clone https://github.com<your-username>/germline-snv-cnv-sv.git
cd germline-snv-cnv-sv
pixi install --all

# 3. Dry-run the lightweight GIAB HG002 (chr17 + chr20) test profile
pixi run dry-run

# 4. Execute the full workflow
pixi run test
```

---

## Disclaimer
This pipeline is designed for bioinformatics portfolio demonstration and research benchmarking using public Genome in a Bottle (GIAB) reference data. It is not validated for clinical diagnostic use.
