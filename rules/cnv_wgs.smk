rule call_cnvs:
    """Call read-depth CNVs on one chromosome with CNVnator."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
        ref=REF,
    output:
        root=temp(RESULTS + "/cnv/{sample}/chroms/{chrom}.root"),
        calls=temp(RESULTS + "/cnv/{sample}/chroms/{chrom}_cnv_calls.txt"),
    log:
        RESULTS + "/logs/cnv/{sample}/{chrom}_call_cnvs.log",
    wildcard_constraints:
        chrom="|".join(CNV_CHROMS),
    params:
        bin=CNV["bin_size"],
    shell:
        """
        (
            cnv="pixi run -e cnvnator cnvnator -root {output.root} -chrom {wildcards.chrom}"
            $cnv -tree {input.bam}
            $cnv -fasta {input.ref} -his {params.bin}
            $cnv -stat {params.bin}
            $cnv -partition {params.bin}
            $cnv -call {params.bin} >{output.calls}
        ) >{log} 2>&1
        """


rule merge_cnv_calls:
    """Join the per-chromosome CNVnator calls."""
    input:
        expand(RESULTS + "/cnv/{{sample}}/chroms/{chrom}_cnv_calls.txt", chrom=CNV_CHROMS),
    output:
        calls=RESULTS + "/cnv/{sample}/{sample}_cnv_calls.txt",
    log:
        RESULTS + "/logs/cnv/{sample}/merge_cnv_calls.log",
    shell:
        """
        (
            cat {input} >{output.calls}
        ) >{log} 2>&1
        """


rule convert_cnvs:
    """Convert CNVnator calls to VCF."""
    input:
        calls=RESULTS + "/cnv/{sample}/{sample}_cnv_calls.txt",
        fai=FAI,
    output:
        vcf=RESULTS + "/cnv/{sample}/{sample}_cnv_raw.vcf.gz",
    log:
        RESULTS + "/logs/cnv/{sample}/convert_cnvs.log",
    shell:
        """
        (
            pixi run -e cnvnator cnvnator2VCF.pl -prefix {wildcards.sample} -reference GRCh38 {input.calls} \
                | bcftools reheader --fai {input.fai} -n {wildcards.sample} - \
                | bcftools sort -Oz -o {output.vcf}
        ) >{log} 2>&1
        """


rule filter_cnvs:
    """Filter CNVs by e-value and q0."""
    input:
        vcf=RESULTS + "/cnv/{sample}/{sample}_cnv_raw.vcf.gz",
    output:
        vcf=RESULTS + "/cnv/{sample}/{sample}_cnv.vcf.gz",
        tbi=RESULTS + "/cnv/{sample}/{sample}_cnv.vcf.gz.tbi",
    log:
        RESULTS + "/logs/cnv/{sample}/filter_cnvs.log",
    params:
        max_pvalue=CNV["max_pvalue"],
        max_q0=CNV["max_q0"],
    shell:
        """
        (
            bcftools view \
                -i "INFO/natorP1<{params.max_pvalue} && INFO/natorQ0<{params.max_q0}" \
                -Oz -o {output.vcf} {input.vcf}
            bcftools index -t -f {output.vcf}
        ) >{log} 2>&1
        """
