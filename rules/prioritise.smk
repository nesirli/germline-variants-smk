rule prioritise_snv_indels:
    """Filter and tier VEP-annotated SNVs and indels by quality, allele balance, frequency, impact and gene lists."""
    input:
        vcf=RESULTS + "/annot/{sample}/{sample}_vep.vcf.gz",
        tbi=RESULTS + "/annot/{sample}/{sample}_vep.vcf.gz.tbi",
        genes=list(GENE_LISTS.values()),
    output:
        tsv=RESULTS + "/prioritise/{sample}/{sample}_prioritised_snv_indels.tsv",
    log:
        RESULTS + "/logs/prioritise/{sample}_prioritised_snv_indels.log",
    params:
        min_gq=PRIO["min_gq"],
        min_dp=PRIO["min_dp"],
        max_af=PRIO["max_af"],
        het_ab_min=PRIO["het_ab_min"],
        het_ab_max=PRIO["het_ab_max"],
        hom_ab_min=PRIO["hom_ab_min"],
        gene_lists=GENE_LISTS,
    script:
        "../scripts/prioritised_snv_indels.py"


if MODE == "wgs":

    rule prioritise_cnvs:
        """Filter and tier AnnotSV-annotated CNVs by ACMG class and gene lists."""
        input:
            tsv=RESULTS + "/annot/{sample}/{sample}_cnv_annotated.tsv",
            genes=list(GENE_LISTS.values()),
        output:
            tsv=RESULTS + "/prioritise/{sample}/{sample}_prioritised_cnvs.tsv",
        log:
            RESULTS + "/logs/prioritise/{sample}_prioritised_cnvs.log",
        params:
            min_acmg_class=PRIO["min_acmg_class"],
            gene_lists=GENE_LISTS,
        script:
            "../scripts/prioritised_annotsv.py"

    rule prioritise_svs:
        """Filter and tier AnnotSV-annotated SVs by ACMG class and gene lists."""
        input:
            tsv=RESULTS + "/annot/{sample}/{sample}_sv_annotated.tsv",
            genes=list(GENE_LISTS.values()),
        output:
            tsv=RESULTS + "/prioritise/{sample}/{sample}_prioritised_svs.tsv",
        log:
            RESULTS + "/logs/prioritise/{sample}_prioritised_svs.log",
        params:
            min_acmg_class=PRIO["min_acmg_class"],
            gene_lists=GENE_LISTS,
        script:
            "../scripts/prioritised_annotsv.py"
