rule call_variants:
    """Call variants per sample in GVCF mode with GATK HaplotypeCaller."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule genotype_variants:
    """Convert the per-sample GVCF to a genotyped VCF."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule select_snps:
    """Split SNPs from the raw variant calls."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule select_indels:
    """Split indels from the raw variant calls."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule soft_filter_snps:
    """Apply GATK site- and genotype-level filters to SNPs."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule soft_filter_indels:
    """Apply GATK site- and genotype-level filters to indels."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule hard_filter_snps:
    """Keep PASS SNPs with genotypes above the DP/GQ thresholds."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule hard_filter_indels:
    """Keep PASS indels with genotypes above the DP/GQ thresholds."""
    input:
    output:
    log:
    params:
    threads:
    shell:

rule merge_variants:
    """Merge final SNPs and indels into one analysis VCF."""
    input:
    output:
    log:
    params:
    threads:
    shell:
