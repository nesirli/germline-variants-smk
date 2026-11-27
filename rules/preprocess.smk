rule raw_fastqc:
    """Run FastQC on the raw paired-end reads."""
    input:
        r1=lambda wildcards: fastq(wildcards, "r1"),
        r2=lambda wildcards: fastq(wildcards, "r2"),
    output:
        html1=RESULTS + "/qc/{sample}/{sample}_R1_fastqc.html",
        html2=RESULTS + "/qc/{sample}/{sample}_R2_fastqc.html",
        zip1=RESULTS + "/qc/{sample}/{sample}_R1_fastqc.zip",
        zip2=RESULTS + "/qc/{sample}/{sample}_R2_fastqc.zip",
    log:
        RESULTS + "/logs/qc/{sample}/fastqc_raw.log",
    threads: nthreads("fastqc", 2)
    params:
        outdir=RESULTS + "/qc/{sample}",
    shell:
        """
        (
            fastqc \
                --threads {threads} \
                --outdir {params.outdir} \
                {input.r1} {input.r2}
        ) >{log} 2>&1
        """


rule trim_reads:
    """Trim adapters and low-quality bases with Trim Galore."""
    input:
        r1=lambda wildcards: fastq(wildcards, "r1"),
        r2=lambda wildcards: fastq(wildcards, "r2"),
    output:
        t1=RESULTS + "/trim/{sample}/{sample}_R1_val_1.fq.gz",
        t2=RESULTS + "/trim/{sample}/{sample}_R2_val_2.fq.gz",
        report1=RESULTS + "/trim/{sample}/{sample}_R1.fastq.gz_trimming_report.txt",
        report2=RESULTS + "/trim/{sample}/{sample}_R2.fastq.gz_trimming_report.txt",
        json1=RESULTS + "/trim/{sample}/{sample}_R1.fastq.gz_trimming_report.json",
        json2=RESULTS + "/trim/{sample}/{sample}_R2.fastq.gz_trimming_report.json",
    log:
        RESULTS + "/logs/trim/{sample}/trim.log",
    threads: nthreads("trim_galore", 2)
    params:
        outdir=RESULTS + "/trim/{sample}",
    shell:
        """
        (
            mkdir -p {params.outdir}
            trim_galore \
                --paired \
                --quality 20 \
                --length 50 \
                --fastqc \
                --cores {threads} \
                --output_dir {params.outdir} \
                {input.r1} {input.r2}
        ) >{log} 2>&1
        """


rule align_reads:
    """Align trimmed reads with BWA-MEM and coordinate-sort the BAM."""
    input:
        t1=RESULTS + "/trim/{sample}/{sample}_R1_val_1.fq.gz",
        t2=RESULTS + "/trim/{sample}/{sample}_R2_val_2.fq.gz",
        ref=REF,
        fai=FAI,
        index=[REF + ext for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")],
    output:
        bam=RESULTS + "/align/{sample}/{sample}.bam",
        bai=RESULTS + "/align/{sample}/{sample}.bam.bai",
    log:
        RESULTS + "/logs/align/{sample}/align.log",
    threads: nthreads("bwa", 2)
    params:
        rg=lambda wildcards: (
            "@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA\\tLB:{sample}_lib"
        ).format(sample=wildcards.sample),
        outdir=RESULTS + "/align/{sample}",
    shell:
        """
        (
            mkdir -p {params.outdir}
            bwa mem -t {threads} -R '{params.rg}' {input.ref} {input.t1} {input.t2} \
                | samtools sort -@ {threads} -o {output.bam} -
            samtools index {output.bam}
        ) >{log} 2>&1
        """


rule mark_duplicates:
    """Mark PCR/optical duplicates with GATK MarkDuplicates."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}.bam",
        bai=RESULTS + "/align/{sample}/{sample}.bam.bai",
    output:
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
        metrics=RESULTS + "/align/{sample}/{sample}_duplicate_metrics.txt",
    log:
        RESULTS + "/logs/align/{sample}_mark_duplicates.log",
    threads: nthreads("gatk", 4)
    params:
        java_opts=JAVA_OPTS,
    shell:
        """
        (
            gatk --java-options '{params.java_opts}' MarkDuplicates \
                -I {input.bam} \
                -O {output.bam} \
                -M {output.metrics} \
                --CREATE_INDEX false
            samtools index {output.bam}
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
