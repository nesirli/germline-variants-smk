rule benchmark_snv_indel:
    """Compare SNV and indel calls to the GIAB truth set with hap.py."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_final.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_final.vcf.gz.tbi",
        truth=GIAB_PREFIX + "_smvar.vcf.gz",
        truth_tbi=GIAB_PREFIX + "_smvar.vcf.gz.tbi",
        bed=GIAB_PREFIX + "_smvar.benchmark.bed",
        ref=REF,
        fai=FAI,
    output:
        summary=RESULTS + "/benchmark/{sample}/{sample}_happy.summary.csv",
        extended=RESULTS + "/benchmark/{sample}/{sample}_happy.extended.csv",
        vcf=RESULTS + "/benchmark/{sample}/{sample}_happy.vcf.gz",
    log:
        RESULTS + "/logs/benchmark/{sample}_happy.log",
    threads: nthreads("happy", 4)
    params:
        prefix=RESULTS + "/benchmark/{sample}/{sample}_happy",
        targets="" if MODE == "wgs" else "-T {}".format(TARGETS),
    shell:
        """
        (
            pixi run -e legacy-py2 hap.py \
                {input.truth} {input.vcf} \
                -f {input.bed} \
                -r {input.ref} \
                -o {params.prefix} \
                {params.targets} \
                --engine vcfeval \
                --pass-only \
                --threads {threads}
        ) >{log} 2>&1
        """


if MODE == "wgs":

    rule benchmark_svs:
        """Compare SV calls to the GIAB SV truth set with Truvari."""
        input:
            vcf=RESULTS + "/sv/{sample}/{sample}_sv.vcf.gz",
            tbi=RESULTS + "/sv/{sample}/{sample}_sv.vcf.gz.tbi",
            truth=GIAB_PREFIX + "_stvar.vcf.gz",
            truth_tbi=GIAB_PREFIX + "_stvar.vcf.gz.tbi",
            bed=GIAB_PREFIX + "_stvar.benchmark.bed",
        output:
            summary=RESULTS + "/benchmark/{sample}/truvari/summary.json",
        log:
            RESULTS + "/logs/benchmark/{sample}_truvari.log",
        params:
            outdir=RESULTS + "/benchmark/{sample}/truvari",
        shell:
            """
            (
                rm -rf {params.outdir}
                pixi run -e benchmark truvari bench \
                    -b {input.truth} \
                    -c {input.vcf} \
                    --includebed {input.bed} \
                    --passonly \
                    --pick ambiguous \
                    --pctseq 0 \
                    -o {params.outdir}
            ) >{log} 2>&1
            """
