import csv
import sys

sys.stderr = open(snakemake.log[0], "w")
p = snakemake.params


def loci(path):
    """Yield (tier, chrom, start, end) from an SNV/indel or AnnotSV TSV."""
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if "SV_chrom" in row:  # AnnotSV output
                yield (
                    int(row["tier"]),
                    row["SV_chrom"],
                    int(row["SV_start"]),
                    int(row["SV_end"]),
                )
            else:
                pos = int(row["pos"])
                yield int(row["tier"]), row["chrom"], pos, pos + len(row["ref"]) - 1


events = sorted(
    (event for path in snakemake.input.tsvs for event in loci(path)),
    key=lambda e: e[0],
)[: p.max_snapshots]

with open(snakemake.output.batch, "w") as out:
    out.write("new\n")
    out.write("genome {}\n".format(snakemake.input.ref))
    out.write("load {}\n".format(snakemake.input.bam))
    out.write("snapshotDirectory {}\n".format(p.snapshot_dir))
    out.write("maxPanelHeight 600\n")

    for tier, chrom, start, end in events:
        pad = max(p.flank, (end - start) // 10)  # SVs get 10% padding
        locus = "{}:{}-{}".format(chrom, max(1, start - pad), end + pad)
        name = "tier{}_{}_{}_{}.png".format(tier, chrom, start, end)
        out.write("goto {}\nsnapshot {}\n".format(locus, name))
    out.write("exit\n")

print("wrote {} loci".format(len(events)), file=sys.stderr)
