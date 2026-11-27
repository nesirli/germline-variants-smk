rule normalize_variants:
    """Split multiallelic sites and left-align indels."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_final.vcf.gz",
        ref=REF,
        fai=FAI,
    output:
        vcf=RESULTS + "/annot/{sample}/{sample}_norm.vcf.gz",
        tbi=RESULTS + "/annot/{sample}/{sample}_norm.vcf.gz.tbi",
    log:
        RESULTS + "/logs/annot/{sample}_normalize_variants.log",
    shell:
        """
        (
            bcftools norm \
                -m -both \
                -f {input.ref} \
                -Oz -o {output.vcf} \
                {input.vcf}
            bcftools index -t {output.vcf}
        ) >{log} 2>&1
        """


rule annotate_snv_indel_vep:
    """Annotate SNVs and indels with Ensembl VEP."""
    input:
        vcf=RESULTS + "/annot/{sample}/{sample}_norm.vcf.gz",
        tbi=RESULTS + "/annot/{sample}/{sample}_norm.vcf.gz.tbi",
        ref=REF,
        fai=FAI,
        cache=VEP_CACHE_DONE,
    output:
        vcf=RESULTS + "/annot/{sample}/{sample}_vep.vcf.gz",
        tbi=RESULTS + "/annot/{sample}/{sample}_vep.vcf.gz.tbi",
        stats=RESULTS + "/annot/{sample}/{sample}_vep_summary.html",
    log:
        RESULTS + "/logs/annot/{sample}_annotate_variants_snv_indel.log",
    threads: nthreads("vep", 4)
    params:
        cache_dir=VEP["cache_dir"],
        version=VEP["version"],
    shell:
        """
        (
            pixi run -e annotation vep \
                --input_file {input.vcf} \
                --output_file {output.vcf} \
                --stats_file {output.stats} \
                --vcf \
                --compress_output bgzip \
                --offline \
                --cache \
                --dir_cache {params.cache_dir} \
                --cache_version {params.version} \
                --species homo_sapiens \
                --assembly GRCh38 \
                --fasta {input.ref} \
                --everything \
                --fork {threads} \
                --force_overwrite
            pixi run -e annotation tabix -p vcf {output.vcf}
        ) >{log} 2>&1
        """


# if MODE == "wgs":
#     rule annotate_cnvs:
#         """Annotate CNVs with AnnotSV."""
#         input:
#         output:
#         log:
#         threads:
#         params:
#         shell:
#             """
#         """

#     rule annotate_svs:
#         """Annotate SVs with AnnotSV."""
#         input:
#         output:
#         log:
#         threads:
#         params:
#         shell:
#             """
#             """
