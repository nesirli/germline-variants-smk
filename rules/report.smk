rule coverage:
    """Compute per-chromosome and target coverage with mosdepth."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_recalibrated.bam",
        bai=RESULTS + "/align/{sample}/{sample}_recalibrated.bam.bai",
        targets=TARGETS if MODE != "wgs" else [],
    output:
        dist=RESULTS + "/qc/{sample}/{sample}.mosdepth.global.dist.txt",
        reg_dist=RESULTS + "/qc/{sample}/{sample}.mosdepth.region.dist.txt",
        summary=RESULTS + "/qc/{sample}/{sample}.mosdepth.summary.txt",
    log:
        RESULTS + "/logs/qc/{sample}_mosdepth.log",
    threads: nthreads("mosdepth", 4)
    params:
        prefix=RESULTS + "/qc/{sample}/{sample}",
        by=TARGETS if MODE != "wgs" else "500",
        extra="--no-per-base --fast-mode",
    shell:
        """
        (
            mosdepth \
                --threads {threads} \
                --by {params.by} \
                {params.extra} \
                {params.prefix} \
                {input.bam}
        ) >{log} 2>&1
        """


rule multiqc:
    """Collect FastQC, Trim Galore, GATK metrics and mosdepth into one MultiQC report."""
    input:
        expand(
            RESULTS + "/qc/{sample}/{sample}_{read}_fastqc.zip",
            sample=SAMPLES,
            read=["R1", "R2"],
        ),
        expand(
            RESULTS + "/trim/{sample}/{sample}_{read}.fastq.gz_trimming_report.json",
            sample=SAMPLES,
            read=["R1", "R2"],
        ),
        expand(
            RESULTS + "/align/{sample}/{sample}_duplicate_metrics.txt", sample=SAMPLES
        ),
        expand(
            RESULTS + "/align/{sample}/{sample}_alignment_summary.txt", sample=SAMPLES
        ),
        expand(
            RESULTS + "/align/{sample}/{sample}_insert_size_metrics.txt",
            sample=SAMPLES,
        ),
        expand(
            RESULTS + "/qc/{sample}/{sample}.mosdepth.global.dist.txt", sample=SAMPLES
        ),
        expand(RESULTS + "/qc/{sample}/{sample}.mosdepth.summary.txt", sample=SAMPLES),
    output:
        report=RESULTS + "/qc/multiqc/multiqc_report.html",
        data=directory(RESULTS + "/qc/multiqc/multiqc_data"),
    log:
        RESULTS + "/logs/qc/multiqc.log",
    params:
        outdir=RESULTS + "/qc/multiqc",
    shell:
        """
        (
            multiqc \
                --force \
                --outdir {params.outdir} \
                {input}
        ) >{log} 2>&1
        """


# rule igv_snapshots:
#     """Take headless IGV screenshots of the top prioritized variants."""

# rule sample_report:
#     """Build a per-sample HTML report from QC, prioritized variants and IGV snapshots."""
