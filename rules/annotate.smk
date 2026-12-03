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
    resources:
        mem_mb=16000,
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
                --pick \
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


if MODE == "wgs":

    rule annotate_cnv_annotsv:
        """Annotate CNVs with AnnotSV."""
        input:
            vcf=RESULTS + "/cnv/{sample}/{sample}_cnv.vcf.gz",
            tbi=RESULTS + "/cnv/{sample}/{sample}_cnv.vcf.gz.tbi",
            annotations=ANNOTSV_DONE,
        output:
            tsv=RESULTS + "/annot/{sample}/{sample}_cnv_annotated.tsv",
        log:
            RESULTS + "/logs/annot/{sample}_annotate_variants_cnv.log",
        params:
            genome_build="GRCh38",
            annotations_dir=ANNOTSV["annotations_dir"],
        shell:
            """
            (
                pixi run -e annotation AnnotSV \
                    -SVinputFile {input.vcf} \
                    -genomeBuild {params.genome_build} \
                    -annotationsDir {params.annotations_dir} \
                    -outputFile {output.tsv}
            ) >{log} 2>&1
            """

    rule annotate_sv_annotsv:
        """Annotate SVs with AnnotSV."""
        input:
            vcf=RESULTS + "/sv/{sample}/{sample}_sv.vcf.gz",
            tbi=RESULTS + "/sv/{sample}/{sample}_sv.vcf.gz.tbi",
            annotations=ANNOTSV_DONE,
        output:
            tsv=RESULTS + "/annot/{sample}/{sample}_sv_annotated.tsv",
        log:
            RESULTS + "/logs/annot/{sample}_annotate_variants_sv.log",
        params:
            genome_build="GRCh38",
            annotations_dir=ANNOTSV["annotations_dir"],
        shell:
            """
            (
                pixi run -e annotation AnnotSV \
                    -SVinputFile {input.vcf} \
                    -genomeBuild {params.genome_build} \
                    -annotationsDir {params.annotations_dir} \
                    -outputFile {output.tsv}
            ) >{log} 2>&1
            """
