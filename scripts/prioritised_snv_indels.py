import csv
import sys

from cyvcf2 import VCF

sys.stderr = open(snakemake.log[0], "w")
p = snakemake.params

COLUMNS = [
    "chrom",
    "pos",
    "ref",
    "alt",
    "gt",
    "dp",
    "gq",
    "ab",
    "symbol",
    "consequence",
    "impact",
    "hgvsc",
    "hgvsp",
    "max_af",
    "clin_sig",
    "gene_lists",
    "tier",
]


def read_genes(path):
    with open(path) as handle:
        return {
            line.strip().upper()
            for line in handle
            if line.strip() and not line.startswith("#")
        }


def to_float(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def passes_quality(variant):
    gt = variant.gt_types[0]  # 1 = HET, 3 = HOM_ALT
    dp = int(variant.gt_depths[0])
    gq = float(variant.gt_quals[0])
    alt = int(variant.gt_alt_depths[0])
    ab = alt / dp if dp > 0 else 0.0

    if gt not in (1, 3) or dp < p.min_dp or gq < p.min_gq:
        return None
    if gt == 1 and not (p.het_ab_min <= ab <= p.het_ab_max):
        return None
    if gt == 3 and ab < p.hom_ab_min:
        return None

    return {"gt": "het" if gt == 1 else "hom", "dp": dp, "gq": gq, "ab": round(ab, 3)}


def tier(csq, lists):
    clin = csq["CLIN_SIG"].lower()
    pathogenic = "pathogenic" in clin and "conflicting" not in clin
    actionable = bool({"acmg_sf_genes", "mendelian_genes"} & set(lists))

    if pathogenic or (csq["IMPACT"] == "HIGH" and actionable):
        return 1
    if csq["IMPACT"] == "HIGH" or (csq["IMPACT"] == "MODERATE" and lists):
        return 2
    if csq["IMPACT"] == "MODERATE":
        return 3

    return None


gene_sets = {name: read_genes(path) for name, path in p.gene_lists.items()}
vcf = VCF(snakemake.input.vcf)
csq_keys = (
    vcf.get_header_type("CSQ")["Description"].split("Format: ")[1].strip('"').split("|")
)

rows = []
for variant in vcf:
    if variant.FILTER is not None:
        continue

    qc = passes_quality(variant)
    if qc is None or not variant.INFO.get("CSQ"):
        continue

    csq = dict(zip(csq_keys, variant.INFO["CSQ"].split(",")[0].split("|")))
    max_af = to_float(csq.get("MAX_AF"))
    if max_af > p.max_af:
        continue

    symbol = csq.get("SYMBOL", "").upper()

    lists = [name for name, genes in gene_sets.items() if symbol in genes]
    t = tier(csq, lists)
    if t is None:
        continue

    rows.append(
        {
            "chrom": variant.CHROM,
            "pos": variant.POS,
            "ref": variant.REF,
            "alt": variant.ALT[0],
            **qc,
            "symbol": csq.get("SYMBOL", ""),
            "consequence": csq.get("Consequence", ""),
            "impact": csq["IMPACT"],
            "hgvsc": csq.get("HGVSc", ""),
            "hgvsp": csq.get("HGVSp", ""),
            "max_af": max_af,
            "clin_sig": csq.get("CLIN_SIG", ""),
            "gene_lists": ",".join(lists),
            "tier": t,
        }
    )

rows.sort(key=lambda r: (r["tier"], r["chrom"], r["pos"]))

with open(snakemake.output.tsv, "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=COLUMNS, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

print("Wrote {} variants".format(len(rows)), file=sys.stderr)
