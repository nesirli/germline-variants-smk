# Germline Variant Calling Pipeline

Single-sample germline WGS pipeline built with Snakemake and Pixi. It calls SNVs/indels, CNVs and SVs, annotates and prioritises them, and benchmarks the calls against GIAB HG002.

```text
FASTQ ─► fastp | bwa-mem2 | samtools markdup  (one stream) ─► mosdepth + MultiQC
                                  │
                    ┌─────────────┼──────────────────────────────┬──────────────┐
                    ▼                                            ▼              ▼
   BQSR + HaplotypeCaller in 20 Mb chunks                 CNVnator per chr    Manta
                    │                                             └──────┬───────┘
                    ▼                                                    ▼
               Ensembl VEP                                            AnnotSV
                    └────────────────────┬───────────────────────────────┘
                                         ▼
                 Prioritisation ─► IGV snapshots ─► HTML report
                 hap.py + Truvari (GIAB benchmark)
```

## Quick start

```bash
git clone https://github.com/nesirli/germline-variants-smk.git
cd germline-variants-smk
pixi install --all

pixi run resources   # reference, indexes, VEP/AnnotSV caches, GIAB truth sets, GIAB + patient FASTQs
pixi run giab        # HG002 ~60x with benchmarking
pixi run patient     # PGP-UK personal genome with report
```

On a SLURM cluster, submit it as one job: `sbatch run_pipeline.slurm all` (or `giab`, `patient`, `ci`). Set the partition and account at the top of the script first.

To run everything in one go on any machine, use `./run_all.sh`: it downloads all inputs, then runs GIAB and patient back to back. Threads and memory adapt to the machine or the SLURM allocation.

The downloads are about 255 GB in total. CNVnator, Manta, hap.py and Truvari only install on linux-64.

## Profiles

| Profile | Data | Runs |
| :-- | :-- | :-- |
| `ci` | Tiny HG002 FASTQs in `data/ci`, chr20 only | QC, alignment, SNV/indel calling |
| `giab` | GIAB HG002 NIST HiSeq 2×148 bp, ~60x | Everything, including hap.py and Truvari |
| `patient` | PGP-UK `uk33D02F` (SRA `ERR1726428`), ~37x | Everything except benchmarking |

Each profile loads `config/config.yaml` and then its own override, `config/<profile>.yaml`. The `steps:` block in the config switches parts of the pipeline on and off.

## Commands

```bash
pixi run ci          # chr20 smoke test (~7 min, what GitHub Actions runs)
pixi run dry         # dry run of the ci profile
pixi run lint        # snakemake --lint
pixi run dag         # redraw docs/pipeline_dag.png
```

Targets for a single stage: `resources`, `cnv_sv`, `prioritise`, `benchmark`, `report`. For example:

```bash
pixi run snakemake --profile profiles/giab --cores all benchmark
```

## Layout

```text
Snakefile            rule all + target rules
rules/               one .smk per stage; shared helpers in common.smk
scripts/             prioritisation, IGV batch and report scripts
config/              base config, profile overrides, samplesheets, GIAB FASTQ URL list
profiles/            ci, giab, patient
run_all.sh           downloads, then giab and patient back to back
run_pipeline.slurm   the same as one SLURM job
docs/                DAG, example reports, benchmark summaries
data/ci/             tiny test FASTQs (tracked)
```

## Benchmark (GIAB HG002, v5.0q)

| Class | Caller | Precision | Recall | F1 |
| :-- | :-- | :-: | :-: | :-: |
| SNV | GATK HaplotypeCaller | 0.995 | 0.950 | 0.972 |
| Indel | GATK HaplotypeCaller | 0.981 | 0.868 | 0.921 |
| SV | Manta | 0.727 | 0.249 | 0.371 |

Manta with short reads misses most insertions in the v5.0q truth set, so SV recall is low. Raw outputs: [`docs/benchmark/`](docs/benchmark/).

## Runtime and resources

Measured on one 16-core node with 110 GB given to Snakemake:

| | GIAB HG002 (~60x) | Patient (~37x) |
| :-- | :-: | :-: |
| FASTQ to final report | ~22 h | ~12.7 h |
| of which alignment + markdup | ~13.5 h | ~6.8 h |

Disk use is about 450 GB with both samples (inputs ~255 GB, results ~176 GB, mostly BAMs).

## Example output

- [HG002 report](docs/example_report.html) and [MultiQC report](docs/multiqc_report.html) (download to view)
- [Pipeline DAG](docs/pipeline_dag.png)

![IGV snapshot of a tier 1 variant](docs/img/tier1_chr18_36156521_36156521.png)

The patient data is public under PGP-UK's open consent, but individual findings are not published here out of respect for the participant.

## Requirements for HPC

- linux-64 node with [Pixi](https://pixi.sh); every tool comes from `pixi.lock`, no modules or containers needed.
- 16 cores and ~110 GB RAM recommended; threads and memory scale to the allocation.
- ~450 GB scratch disk.
- Internet for `pixi run resources`. If compute nodes are offline, run it on a login or transfer node first.
- No display needed: IGV runs under a bundled Xvfb.

## Tools and versions

| Step | Tool |
| :-- | :-- |
| Workflow | Snakemake 9.27, Pixi |
| QC | fastp 1.4, mosdepth 0.3.14, MultiQC 1.35 |
| Alignment | bwa-mem2 2.3, samtools 1.24 |
| SNV/indel | GATK 4.6.2, bcftools 1.24 |
| CNV / SV | CNVnator 0.4.1, Manta 1.6.0 |
| Annotation | Ensembl VEP 116, AnnotSV 3.5 |
| Benchmark | hap.py 0.3.15 (vcfeval, RTG 3.13), Truvari 5.5 |
| Visualisation | IGV 2.19 |

## Disclaimer

For research and portfolio use only. Not validated for clinical diagnostics.
