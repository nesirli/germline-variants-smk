rule align_reads:
    """Trim with fastp, align with bwa-mem2 and mark duplicates in one stream."""
    input:
        r1=lambda wildcards: fastq(wildcards, "r1"),
        r2=lambda wildcards: fastq(wildcards, "r2"),
        ref=REF,
        fai=FAI,
        index=BWA_INDEX,
    output:
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
        metrics=RESULTS + "/align/{sample}/{sample}_duplicate_metrics.txt",
        json=RESULTS + "/qc/{sample}/{sample}.fastp.json",
        html=RESULTS + "/qc/{sample}/{sample}.fastp.html",
    log:
        RESULTS + "/logs/align/{sample}/align.log",
    threads: nthreads("bwa", 8)
    params:
        rg=lambda wildcards: (
            "@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA\\tLB:{sample}_lib"
        ).format(sample=wildcards.sample),
        helper_threads=lambda wildcards, threads: max(1, threads // 4),
        tmp=RESULTS + "/align/{sample}/sort_tmp",
    shell:
        """
        (
            rm -rf {params.tmp}
            mkdir -p {params.tmp}
            fastp \
                -i {input.r1} -I {input.r2} \
                --stdout \
                --thread {params.helper_threads} \
                --json {output.json} --html {output.html} \
                --report_title {wildcards.sample} \
                | bwa-mem2 mem -p -t {threads} -R '{params.rg}' {input.ref} - \
                | samtools fixmate -m -u -@ {params.helper_threads} - - \
                | samtools sort -u -@ {params.helper_threads} -m 2G -T {params.tmp}/part - \
                | samtools markdup -@ {params.helper_threads} -f {output.metrics} - {output.bam}
            samtools index -@ {threads} {output.bam}
            rm -rf {params.tmp}
        ) >{log} 2>&1
        """


rule base_recalibrator:
    """Build the BQSR recalibration table."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
        ref=REF,
        fai=FAI,
        dict=DICT,
        known_sites=KNOWN_SITES,
    output:
        table=RESULTS + "/recal/{sample}/{sample}_recal_data.table",
    log:
        RESULTS + "/logs/recal/{sample}_base_recalibrator.log",
    threads: nthreads("gatk", 4)
    params:
        java_opts=JAVA_OPTS,
        known_sites=lambda wildcards: " ".join(
            "--known-sites {}".format(path) for path in KNOWN_SITES
        ),
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' BaseRecalibrator \
                -I {input.bam} \
                -R {input.ref} \
                {params.known_sites} \
                -O {output.table}
        ) >{log} 2>&1
        """


rule apply_bqsr:
    """Apply base quality score recalibration."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
        table=RESULTS + "/recal/{sample}/{sample}_recal_data.table",
        ref=REF,
        fai=FAI,
        dict=DICT,
    output:
        bam=RESULTS + "/align/{sample}/{sample}_recalibrated.bam",
        bai=RESULTS + "/align/{sample}/{sample}_recalibrated.bam.bai",
    log:
        RESULTS + "/logs/align/{sample}_apply_bqsr.log",
    threads: nthreads("gatk", 4)
    params:
        java_opts=JAVA_OPTS,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' ApplyBQSR \
                -I {input.bam} \
                -R {input.ref} \
                --bqsr-recal-file {input.table} \
                --create-output-bam-index false \
                -O {output.bam}
            samtools index {output.bam}
        ) >{log} 2>&1
        """


rule collect_alignment_metrics:
    """Collect GATK alignment summary metrics."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_recalibrated.bam",
        bai=RESULTS + "/align/{sample}/{sample}_recalibrated.bam.bai",
        ref=REF,
        fai=FAI,
        dict=DICT,
    output:
        metrics=RESULTS + "/align/{sample}/{sample}_alignment_summary.txt",
    log:
        RESULTS + "/logs/align/{sample}_collect_alignment_metrics.log",
    threads: nthreads("gatk", 4)
    params:
        java_opts=JAVA_OPTS,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' CollectAlignmentSummaryMetrics \
                -R {input.ref} \
                -I {input.bam} \
                -O {output.metrics}
        ) >{log} 2>&1
        """


rule collect_insert_size_metrics:
    """Collect insert-size metrics and the histogram PDF."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_recalibrated.bam",
        bai=RESULTS + "/align/{sample}/{sample}_recalibrated.bam.bai",
    output:
        metrics=RESULTS + "/align/{sample}/{sample}_insert_size_metrics.txt",
        histogram=RESULTS + "/align/{sample}/{sample}_insert_size_histogram.pdf",
    log:
        RESULTS + "/logs/align/{sample}_collect_insert_size_metrics.log",
    threads: nthreads("gatk", 4)
    params:
        java_opts=JAVA_OPTS,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' CollectInsertSizeMetrics \
                -I {input.bam} \
                -O {output.metrics} \
                -H {output.histogram}
        ) >{log} 2>&1
        """
