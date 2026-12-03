configfile: "config/config.yaml"


include: "rules/common.smk"
include: "rules/resources.smk"
include: "rules/preprocess.smk"
include: "rules/snv_indel.smk"


if MODE == "wgs":

    include: "rules/cnv_wgs.smk"
    include: "rules/sv.smk"


include: "rules/annotate.smk"
include: "rules/prioritise.smk"
include: "rules/benchmark.smk"
include: "rules/report.smk"


rule all:
    input:
        expand(RESULTS + "/qc/{sample}/{sample}_R1_fastqc.html", sample=SAMPLES),
        expand(RESULTS + "/qc/{sample}/{sample}_R2_fastqc.html", sample=SAMPLES),
        expand(RESULTS + "/align/{sample}/{sample}_recalibrated.bam", sample=SAMPLES),
        expand(
            RESULTS + "/align/{sample}/{sample}_recalibrated.bam.bai", sample=SAMPLES
        ),
        expand(
            RESULTS + "/align/{sample}/{sample}_alignment_summary.txt", sample=SAMPLES
        ),
        expand(
            RESULTS + "/align/{sample}/{sample}_insert_size_metrics.txt",
            sample=SAMPLES,
        ),
        expand(
            RESULTS + "/align/{sample}/{sample}_insert_size_histogram.pdf",
            sample=SAMPLES,
        ),
        expand(RESULTS + "/var/{sample}/{sample}_hc_final.vcf.gz", sample=SAMPLES),
        expand(RESULTS + "/annot/{sample}/{sample}_vep.vcf.gz", sample=SAMPLES),
        RESULTS + "/qc/multiqc/multiqc_report.html",
        expand(
            RESULTS + "/prioritise/{sample}/{sample}_prioritised_snv_indels.tsv",
            sample=SAMPLES,
        ),


if MODE == "wgs":

    rule cnv:
        input:
            expand(RESULTS + "/cnv/{sample}/{sample}_cnv.vcf.gz", sample=SAMPLES),
            expand(
                RESULTS + "/annot/{sample}/{sample}_cnv_annotated.tsv", sample=SAMPLES
            ),

    rule sv:
        input:
            expand(RESULTS + "/sv/{sample}/{sample}_sv.vcf.gz", sample=SAMPLES),
            expand(
                RESULTS + "/annot/{sample}/{sample}_sv_annotated.tsv", sample=SAMPLES
            ),


rule benchmark:
    input:
        expand(
            RESULTS + "/benchmark/{sample}/{sample}_happy.summary.csv",
            sample=GIAB_SAMPLES,
        ),
        expand(
            RESULTS + "/benchmark/{sample}/truvari/summary.json", sample=GIAB_SAMPLES
        )
        if MODE == "wgs"
        else [],


rule prioritise:
    input:
        expand(
            RESULTS + "/prioritise/{sample}/{sample}_prioritised_{kind}.tsv",
            sample=SAMPLES,
            kind=["snv_indels", "cnvs", "svs"] if MODE == "wgs" else ["snv_indels"],
        ),


rule report:
    input:
        expand(RESULTS + "/report/{sample}/{sample}_report.html", sample=SAMPLES),
