rule coverage:
    """Compute per-chromosome and target coverage with mosdepth."""
    input:
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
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
    """Collect fastp, duplicate, GATK and mosdepth metrics into one MultiQC report."""
    input:
        expand(RESULTS + "/qc/{sample}/{sample}.fastp.json", sample=SAMPLES),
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


rule igv_batch:
    """Write an IGV batch file for the top prioritised variants."""
    input:
        tsvs=prioritised_tsvs,
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        ref=REF,
    output:
        batch=RESULTS + "/igv/{sample}/{sample}_igv_batch.txt",
    log:
        RESULTS + "/logs/igv/{sample}_igv_batch.log",
    params:
        snapshot_dir=RESULTS + "/igv/{sample}/snapshots",
        max_snapshots=REPORT["max_snapshots"],
        flank=REPORT["flank"],
    script:
        "../scripts/igv_batch.py"


rule igv_snapshots:
    """Take headless IGV screenshots of the top prioritised variants."""
    input:
        batch=RESULTS + "/igv/{sample}/{sample}_igv_batch.txt",
        bam=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam",
        bai=RESULTS + "/align/{sample}/{sample}_marked_duplicates.bam.bai",
        ref=REF,
        fai=FAI,
    output:
        snapshots=directory(RESULTS + "/igv/{sample}/snapshots"),
    log:
        RESULTS + "/logs/igv/{sample}_igv_snapshots.log",
    shell:
        """
        (
            mkdir -p {output.snapshots}
            pixi run -e igv bash -c '
                display=$((RANDOM % 400 + 100))
                Xvfb :$display -xkbdir $CONDA_PREFIX/share/xkeyboard-config-2 -screen 0 1600x1200x24 -nolisten tcp &
                xvfb=$!
                trap "kill $xvfb" EXIT
                sleep 3
                DISPLAY=:$display igv -b {input.batch}
            '
        ) >{log} 2>&1
        """


rule sample_report:
    """Build a per-sample HTML report from QC, prioritised variants and IGV snapshots."""
    input:
        tsvs=prioritised_tsvs,
        summary=RESULTS + "/qc/{sample}/{sample}.mosdepth.summary.txt",
        dist=(
            RESULTS + "/qc/{sample}/{sample}.mosdepth.global.dist.txt"
            if MODE == "wgs"
            else RESULTS + "/qc/{sample}/{sample}.mosdepth.region.dist.txt"
        ),
        snapshots=RESULTS + "/igv/{sample}/snapshots",
        happy=lambda w: (
            RESULTS + "/benchmark/{s}/{s}_happy.summary.csv".format(s=w.sample)
            if w.sample in GIAB_SAMPLES
            else []
        ),
        truvari=lambda w: (
            RESULTS + "/benchmark/{s}/truvari/summary.json".format(s=w.sample)
            if w.sample in GIAB_SAMPLES and WGS_SV
            else []
        ),
        template="scripts/templates/sample_report.html.j2",
    output:
        html=RESULTS + "/report/{sample}/{sample}_report.html",
    log:
        RESULTS + "/logs/report/{sample}_sample_report.log",
    params:
        min_depth=REPORT["min_depth"],
        mode=MODE,
    script:
        "../scripts/sample_report.py"
