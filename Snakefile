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
        all_outputs(),


rule resources:
    """Download every reference resource and the ENA FASTQs in the samplesheet."""
    input:
        resource_files(),


rule cnv_sv:
    input:
        cnv_sv_outputs(),


rule prioritise:
    input:
        prioritised_outputs(),


rule benchmark:
    input:
        benchmark_outputs(),


rule report:
    input:
        report_outputs(),
