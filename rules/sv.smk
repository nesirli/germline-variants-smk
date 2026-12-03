rule sv_regions:
    """List chr1-22, X and Y as the regions Manta should call."""
    input:
        fai=FAI,
    output:
        bed=RESULTS + "/sv/call_regions.bed.gz",
        tbi=RESULTS + "/sv/call_regions.bed.gz.tbi",
    log:
        RESULTS + "/logs/sv/sv_regions.log",
    shell:
        r"""
        (
            awk -v OFS='\t' '$1 ~ /^chr([0-9]+|X|Y)$/ {{print $1, 0, $2}}' {input.fai} \
                | bgzip >{output.bed}
            tabix -p bed {output.bed}
        ) >{log} 2>&1
        """


rule call_svs:
    """Call structural variants per sample with Manta."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
        ref=REF,
        fai=FAI,
        bed=RESULTS + "/sv/call_regions.bed.gz",
        tbi=RESULTS + "/sv/call_regions.bed.gz.tbi",
    output:
        vcf=RESULTS + "/sv/{sample}/{sample}_sv_raw.vcf.gz",
        tbi=RESULTS + "/sv/{sample}/{sample}_sv_raw.vcf.gz.tbi",
    resources:
        mem_mb=16000,
    log:
        RESULTS + "/logs/sv/{sample}/call_svs.log",
    threads: nthreads("manta", 4)
    params:
        rundir=RESULTS + "/sv/{sample}/manta",
    shell:
        """
        (
            rm -rf {params.rundir}
            pixi run -e legacy-py2 configManta.py \
                --bam {input.bam} \
                --referenceFasta {input.ref} \
                --callRegions {input.bed} \
                --runDir {params.rundir}
            pixi run -e legacy-py2 python {params.rundir}/runWorkflow.py -m local -j {threads}
            cp {params.rundir}/results/variants/diploidSV.vcf.gz {output.vcf}
            cp {params.rundir}/results/variants/diploidSV.vcf.gz.tbi {output.tbi}
        ) >{log} 2>&1
        """


rule filter_svs:
    """Keep PASS structural variants."""
    input:
        vcf=RESULTS + "/sv/{sample}/{sample}_sv_raw.vcf.gz",
        tbi=RESULTS + "/sv/{sample}/{sample}_sv_raw.vcf.gz.tbi",
    output:
        vcf=RESULTS + "/sv/{sample}/{sample}_sv.vcf.gz",
        tbi=RESULTS + "/sv/{sample}/{sample}_sv.vcf.gz.tbi",
    log:
        RESULTS + "/logs/sv/{sample}/filter_svs.log",
    shell:
        """
        (
            bcftools view -f PASS -Oz -o {output.vcf} {input.vcf}
            bcftools index -t -f {output.vcf}
        ) >{log} 2>&1
        """
