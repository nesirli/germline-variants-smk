import csv
import os


def fastq(wildcards, read):
    """Return r1 or r2 FASTQ path."""
    return SAMPLE_ROWS[wildcards.sample][read]


def nthreads(key, default=1):
    return THREADS.get(key, default)


def prioritised_kinds():
    """Prioritised variant classes: SNV/indels always, CNVs and SVs when they are called."""
    return ["snv_indels", "cnvs", "svs"] if WGS_SV else ["snv_indels"]


def prioritised_tsvs(wildcards):
    """Prioritised TSVs for one sample."""
    return [
        RESULTS
        + "/prioritise/{s}/{s}_prioritised_{k}.tsv".format(s=wildcards.sample, k=k)
        for k in prioritised_kinds()
    ]


def ena_fastq_url(run, read):
    """ENA FTP-over-HTTPS URL for one mate of a paired-end run (e.g. ERR1726428, 1)."""
    digits = run[3:]
    subdir = "/" + digits[6:].zfill(3) if len(digits) > 6 else ""
    return "https://ftp.sra.ebi.ac.uk/vol1/fastq/{}{}/{}/{}_{}.fastq.gz".format(
        run[:6], subdir, run, run, read
    )


def core_outputs():
    """QC, alignment, SNV/indel calls and MultiQC for every sample."""
    out = expand(
        RESULTS + "/qc/{sample}/{sample}_{read}_fastqc.html",
        sample=SAMPLES,
        read=["R1", "R2"],
    )
    out += expand(
        RESULTS + "/align/{sample}/{sample}_{suffix}",
        sample=SAMPLES,
        suffix=[
            "recalibrated.bam",
            "recalibrated.bam.bai",
            "alignment_summary.txt",
            "insert_size_metrics.txt",
            "insert_size_histogram.pdf",
        ],
    )
    out += expand(RESULTS + "/var/{sample}/{sample}_hc_final.vcf.gz", sample=SAMPLES)
    out.append(RESULTS + "/qc/multiqc/multiqc_report.html")
    return out


def cnv_sv_outputs():
    if not WGS_SV:
        return []
    return expand(
        RESULTS + "/{kind}/{sample}/{sample}_{kind}.vcf.gz",
        sample=SAMPLES,
        kind=["cnv", "sv"],
    )


def prioritised_outputs():
    return expand(
        RESULTS + "/prioritise/{sample}/{sample}_prioritised_{kind}.tsv",
        sample=SAMPLES,
        kind=prioritised_kinds(),
    )


def benchmark_outputs():
    out = expand(
        RESULTS + "/benchmark/{sample}/{sample}_happy.summary.csv",
        sample=GIAB_SAMPLES,
    )
    if WGS_SV:
        out += expand(
            RESULTS + "/benchmark/{sample}/truvari/summary.json", sample=GIAB_SAMPLES
        )
    return out


def report_outputs():
    return expand(RESULTS + "/report/{sample}/{sample}_report.html", sample=SAMPLES)


def all_outputs():
    """Everything rule `all` builds, switched by the `steps` config."""
    out = core_outputs() + cnv_sv_outputs()
    if STEPS["annotate"]:
        out += prioritised_outputs()
    if STEPS["benchmark"]:
        out += benchmark_outputs()
    if STEPS["report"]:
        out += report_outputs()
    return out


def resource_files():
    """Every reference resource the full pipeline needs, plus downloadable FASTQs in the samplesheet."""
    out = [REF, FAI, DICT, DBSNP, DBSNP + ".tbi", MILLS, MILLS + ".tbi"]
    out += [REF + ext for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")]
    out += [VEP_CACHE_DONE, ANNOTSV_DONE]
    out += [
        GIAB_PREFIX + suffix
        for suffix in (
            "_smvar.vcf.gz",
            "_smvar.vcf.gz.tbi",
            "_smvar.benchmark.bed",
            "_stvar.vcf.gz",
            "_stvar.vcf.gz.tbi",
            "_stvar.benchmark.bed",
        )
    ]
    out += [
        row[read]
        for row in SAMPLE_ROWS.values()
        for read in ("r1", "r2")
        if row[read].startswith(("data/ena/", "data/giab/"))
    ]
    return out


def read_sample_sheet(path):
    """Read a tab-separated sample sheet, ignoring # comment lines."""
    with open(path, newline="") as handle:
        lines = [line for line in handle if not line.lstrip().startswith("#")]
    rows = {}
    for row in csv.DictReader(lines, delimiter="\t"):
        sample = (row.get("sample") or "").strip()
        if sample:
            rows[sample] = {key: (value or "").strip() for key, value in row.items()}
    return rows


RESULTS = config.get("results_dir", "results")
SAMPLESHEET = config["samplesheet"]
REF = config["reference"]
REF_REGION = config.get("reference_region") or ""
FAI = REF + ".fai"
DICT = config.get("dict", os.path.splitext(REF)[0] + ".dict")
DBSNP = config["dbsnp"]
MILLS = config["mills"]
KNOWN_SITES = config["known_sites"]
MODE = config["mode"]
TARGETS = config.get("targets")
THREADS = config.get("threads", {})
JAVA_OPTS = config.get("java_opts", "-Xmx8g")
MIN_DP = config["min_dp"]
MIN_GQ = config["min_gq"]
INTERVALS = "" if MODE == "wgs" else "-L {} -ip 100".format(TARGETS)
CNV = config["cnv"]
CNV_CHROMS = ["chr{}".format(c) for c in list(range(1, 23)) + ["X", "Y"]]
VEP = config["vep"]
VEP_CACHE_DONE = "{}/{}_GRCh38.done".format(VEP["cache_dir"], VEP["version"])
ANNOTSV = config["annotsv"]
ANNOTSV_DONE = "{}/{}.done".format(ANNOTSV["annotations_dir"], ANNOTSV["version"])
GIAB = config["giab"]
GIAB_PREFIX = "{}/HG002_GRCh38_{}".format(GIAB["dir"], GIAB["version"])
STEPS = config["steps"]
WGS_SV = MODE == "wgs" and STEPS["cnv_sv"]
PRIO = config["prioritisation"]
REPORT = config["report"]
GENE_LISTS = {
    name: PRIO[name]
    for name in ("mendelian_genes", "acmg_sf_genes", "constrained_genes")
    if PRIO.get(name)
}

if MODE not in ("wgs", "exome", "panel"):
    raise ValueError("Unknown mode: {}".format(MODE))
if STEPS["report"] and not STEPS["annotate"]:
    raise ValueError("steps.report needs steps.annotate")
if MODE != "wgs" and not TARGETS:
    raise ValueError("Mode {} needs a targets BED".format(MODE))

SAMPLE_ROWS = read_sample_sheet(SAMPLESHEET)
SAMPLES = list(SAMPLE_ROWS)
if not SAMPLES:
    raise ValueError(
        "No samples found in {}. Add one row per sample (sample, r1, r2).".format(
            SAMPLESHEET
        )
    )
GIAB_SAMPLES = [s for s in GIAB.get("samples", []) if s in SAMPLES]
