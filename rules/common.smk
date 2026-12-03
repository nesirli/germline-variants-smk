import csv
import os


def fastq(wildcards, read):
    """Return r1 or r2 FASTQ path."""
    return SAMPLE_ROWS[wildcards.sample][read]


def nthreads(key, default=1):
    return THREADS.get(key, default)


def prioritised_tsvs(wildcards):
    """Prioritised SNV/indel TSV, plus CNV and SV TSVs in WGS mode."""
    kinds = ["snv_indels", "cnvs", "svs"] if MODE == "wgs" else ["snv_indels"]
    return [
        RESULTS
        + "/prioritise/{s}/{s}_prioritised_{k}.tsv".format(s=wildcards.sample, k=k)
        for k in kinds
    ]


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
PRIO = config["prioritisation"]
REPORT = config["report"]
GENE_LISTS = {
    name: PRIO[name]
    for name in ("mendelian_genes", "acmg_sf_genes", "constrained_genes")
    if PRIO.get(name)
}

if MODE not in ("wgs", "exome", "panel"):
    raise ValueError("Unknown mode: {}".format(MODE))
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
