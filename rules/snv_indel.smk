rule call_variants:
    """Call variants per sample in GVCF mode with GATK HaplotypeCaller."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_recalibrated.bam",
        bai=RESULTS + "/align/{sample}/{sample}_recalibrated.bam.bai",
        ref=REF,
        fai=FAI,
        dict=DICT,
        dbsnp=DBSNP,
        dbsnp_tbi=DBSNP + ".tbi",
    output:
        gvcf=RESULTS + "/var/{sample}/{sample}_hc.g.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc.g.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_call_variants.log",
    params:
        java_opts=JAVA_OPTS,
        intervals=INTERVALS,
    threads: nthreads("gatk", 4)
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' HaplotypeCaller \
                -R {input.ref} \
                -I {input.bam} \
                -O {output.gvcf} \
                --native-pair-hmm-threads {threads} \
                -ERC GVCF \
                {params.intervals} \
                --dbsnp {input.dbsnp}
        ) > {log} 2>&1
        """

rule genotype_variants:
    """Convert the per-sample GVCF to a genotyped VCF."""
    input:
        gvcf=RESULTS + "/var/{sample}/{sample}_hc.g.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc.g.vcf.gz.tbi",
        ref=REF,
        fai=FAI,
        dict=DICT,
        dbsnp=DBSNP,
        dbsnp_tbi=DBSNP + ".tbi",
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_raw_variants.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_raw_variants.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_genotype_variants.log",
    params:
        java_opts=JAVA_OPTS,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' GenotypeGVCFs \
                -R {input.ref} \
                -V {input.gvcf} \
                -O {output.vcf} \
                --dbsnp {input.dbsnp}
        ) > {log} 2>&1
        """

rule select_snps:
    """Split SNPs from the raw variant calls."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_raw_variants.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_raw_variants.vcf.gz.tbi",
        ref=REF,
        fai=FAI,
        dict=DICT,
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_raw_snps.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_raw_snps.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_select_snps.log",
    params:
        java_opts=JAVA_OPTS,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' SelectVariants \
                -R {input.ref} \
                -V {input.vcf} \
                -select-type SNP \
                -O {output.vcf}
        ) > {log} 2>&1
        """

rule select_indels:
    """Split indels from the raw variant calls."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_raw_variants.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_raw_variants.vcf.gz.tbi",
        ref=REF,
        fai=FAI,
        dict=DICT,
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_raw_indels.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_raw_indels.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_select_indels.log",
    params:
        java_opts=JAVA_OPTS,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' SelectVariants \
                -R {input.ref} \
                -V {input.vcf} \
                -select-type INDEL \
                -select-type MIXED \
                -O {output.vcf}
        ) > {log} 2>&1
        """

rule soft_filter_snps:
    """Apply GATK site- and genotype-level filters to SNPs."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_raw_snps.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_raw_snps.vcf.gz.tbi",
        ref=REF,
        fai=FAI,
        dict=DICT,
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_filtered_snps.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_filtered_snps.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_soft_filter_snps.log",
    params:
        java_opts=JAVA_OPTS,
        min_dp=MIN_DP,
        min_gq=MIN_GQ,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' VariantFiltration \
                -R {input.ref} \
                -V {input.vcf} \
                -O {output.vcf} \
                -filter-name "QD_filter" -filter "QD < 2.0" \
                -filter-name "FS_filter" -filter "FS > 60.0" \
                -filter-name "MQ_filter" -filter "MQ < 40.0" \
                -filter-name "SOR_filter" -filter "SOR > 3.0" \
                -filter-name "QUAL_filter" -filter "QUAL < 30.0" \
                -filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \
                -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0" \
                -genotype-filter-expression "DP < {params.min_dp}" \
                -genotype-filter-name "DP_filter" \
                -genotype-filter-expression "GQ < {params.min_gq}" \
                -genotype-filter-name "GQ_filter"
        ) > {log} 2>&1
        """

rule soft_filter_indels:
    """Apply GATK site- and genotype-level filters to indels."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_raw_indels.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_raw_indels.vcf.gz.tbi",
        ref=REF,
        fai=FAI,
        dict=DICT,
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_filtered_indels.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_filtered_indels.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_soft_filter_indels.log",
    params:
        java_opts=JAVA_OPTS,
        min_dp=MIN_DP,
        min_gq=MIN_GQ,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' VariantFiltration \
                -R {input.ref} \
                -V {input.vcf} \
                -O {output.vcf} \
                -filter-name "QD_filter" -filter "QD < 2.0" \
                -filter-name "FS_filter" -filter "FS > 200.0" \
                -filter-name "SOR_filter" -filter "SOR > 10.0" \
                -filter-name "QUAL_filter" -filter "QUAL < 30.0" \
                -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -20.0" \
                -genotype-filter-expression "DP < {params.min_dp}" \
                -genotype-filter-name "DP_filter" \
                -genotype-filter-expression "GQ < {params.min_gq}" \
                -genotype-filter-name "GQ_filter"
        ) > {log} 2>&1
        """

rule hard_filter_snps:
    """Keep PASS SNPs with genotypes above the DP/GQ thresholds."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_filtered_snps.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_filtered_snps.vcf.gz.tbi",
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_final_snps.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_final_snps.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_hard_filter_snps.log",
    params:
        min_dp=MIN_DP,
        min_gq=MIN_GQ,
    shell:
        """
        (
            bcftools view \
                -f PASS \
                -e "FMT/DP<{params.min_dp} || FMT/GQ<{params.min_gq}" \
                -Oz -o {output.vcf} {input.vcf}
            bcftools index -t -f {output.vcf}
        ) > {log} 2>&1
        """

rule hard_filter_indels:
    """Keep PASS indels with genotypes above the DP/GQ thresholds."""
    input:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_filtered_indels.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_filtered_indels.vcf.gz.tbi",
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_final_indels.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_final_indels.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_hc_hard_filter_indels.log",
    params:
        min_dp=MIN_DP,
        min_gq=MIN_GQ,
    shell:
        """
        (
            bcftools view \
                -f PASS \
                -e "FMT/DP<{params.min_dp} || FMT/GQ<{params.min_gq}" \
                -Oz -o {output.vcf} {input.vcf}
            bcftools index -t -f {output.vcf}
        ) > {log} 2>&1
        """

rule merge_variants:
    """Merge final SNPs and indels into one analysis VCF."""
    input:
        snps=RESULTS + "/var/{sample}/{sample}_hc_final_snps.vcf.gz",
        indels=RESULTS + "/var/{sample}/{sample}_hc_final_indels.vcf.gz",
    output:
        vcf=RESULTS + "/var/{sample}/{sample}_hc_final.vcf.gz",
        tbi=RESULTS + "/var/{sample}/{sample}_hc_final.vcf.gz.tbi",
    log:
        RESULTS + "/logs/var/{sample}_merge_variants.log",
    params:
        java_opts=JAVA_OPTS,
    shell:
         """
         (
            gatk --java-options '{params.java_opts}' MergeVcfs \
                -I {input.snps} \
                -I {input.indels} \
                -O {output.vcf}
         ) > {log} 2>&1
         """
