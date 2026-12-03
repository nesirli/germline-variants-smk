import csv
import sys

sys.stderr = open(snakemake.log[0], "w")
p = snakemake.params

KEEP = [
    "AnnotSV_ID",
    "SV_chrom",
    "SV_start",
    "SV_end",
    "SV_length",
    "SV_type",
    "Gene_name",
    "ACMG_class",
    "AnnotSV_ranking_score",
]


def read_genes(path):
    with open(path) as handle:
        return {
            l.strip().upper() for l in handle if l.strip() and not l.startswith("#")
        }


def acmg_class(value):
    value = (value or "").strip()
    return int(value[-1]) if value[-1:].isdigit() else 0  # handles "5" and "full=5"


gene_sets = {name: read_genes(path) for name, path in p.gene_lists.items()}
rows = []
with open(snakemake.input.tsv, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row.get("Annotation_mode") != "full":  # one row per SV, not per gene
            continue
        cls = acmg_class(row.get("ACMG_class"))
        genes = {g.upper() for g in (row.get("Gene_name") or "").split(";") if g}
        lists = [name for name, gs in gene_sets.items() if genes & gs]

        if cls >= p.min_acmg_class and lists:
            t = 1
        elif cls >= p.min_acmg_class:
            t = 2
        elif cls == 3 and lists:
            t = 3
        else:
            continue
        out = {k: row.get(k, "") for k in KEEP}
        out.update(gene_lists=",".join(lists), tier=t)
        rows.append(out)

rows.sort(key=lambda r: (r["tier"], -acmg_class(r["ACMG_class"])))

with open(snakemake.output.tsv, "w", newline="") as out:
    writer = csv.DictWriter(
        out, fieldnames=KEEP + ["gene_lists", "tier"], delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(rows)

print("wrote {} events".format(len(rows)), file=sys.stderr)
