import base64
import csv
import glob
import json
import os
import sys

from jinja2 import Template

sys.stderr = open(snakemake.log[0], "w")
inp = snakemake.input
p = snakemake.params


def single(value):
    """Turn an optional named input ([] or a path) into a path or None."""
    if isinstance(value, str):
        return value
    return value[0] if value else None


def read_tsv(path, delimiter="\t"):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def mean_coverage(path):
    rows = {r["chrom"]: r for r in read_tsv(path)}
    row = rows.get("total_region") or rows.get("total")
    return float(row["mean"]) if row else None


def pct_at_depth(path, depth):
    with open(path) as handle:
        for line in handle:
            chrom, cov, frac = line.rstrip("\n").split("\t")
            if chrom == "total" and int(cov) == depth:
                return round(100 * float(frac), 2)
    return 0.0


def happy_metrics(path):
    if not path:
        return []
    return [
        {
            "type": r["Type"],
            "precision": float(r["METRIC.Precision"]),
            "recall": float(r["METRIC.Recall"]),
            "f1": float(r["METRIC.F1_Score"]),
        }
        for r in read_tsv(path, delimiter=",")
        if r["Filter"] == "PASS"
    ]


def truvari_metrics(path):
    if not path:
        return None
    with open(path) as handle:
        data = json.load(handle)
    return {k: data[k] for k in ("precision", "recall", "f1")}


def snapshots(directory):
    images = []
    for path in sorted(glob.glob(os.path.join(directory, "*.png"))):
        with open(path, "rb") as handle:
            images.append(
                {
                    "name": os.path.basename(path),
                    "data": base64.b64encode(handle.read()).decode(),
                }
            )
    return images


tables = {
    os.path.basename(path).split("_prioritised_")[1].removesuffix(".tsv"): read_tsv(
        path
    )
    for path in inp.tsvs
}

context = {
    "sample": snakemake.wildcards.sample,
    "mode": p.mode,
    "mean_cov": mean_coverage(inp.summary),
    "min_depth": p.min_depth,
    "pct_at_depth": pct_at_depth(inp.dist, p.min_depth),
    "tables": tables,
    "happy": happy_metrics(single(inp.happy)),
    "truvari": truvari_metrics(single(inp.truvari)),
    "snapshots": snapshots(inp.snapshots),
}

with open(inp.template) as handle:
    html = Template(handle.read()).render(**context)
with open(snakemake.output.html, "w") as out:
    out.write(html)

print("rendered report for {}".format(context["sample"]), file=sys.stderr)
