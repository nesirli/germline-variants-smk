BROAD_URL = "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"


rule download_resources:
    """Download the reference FASTA/indexes and BQSR known sites, or stream one contig of them."""
    output:
        fasta=REF,
        fai=FAI,
        dict=DICT,
        dbsnp=DBSNP,
        dbsnp_tbi=DBSNP + ".tbi",
        mills=MILLS,
        mills_tbi=MILLS + ".tbi",
    log:
        RESULTS + "/logs/resources/download_reference_bundle.log",
    params:
        url=BROAD_URL,
        region=REF_REGION,
        fasta="Homo_sapiens_assembly38.fasta",
        dbsnp="Homo_sapiens_assembly38.dbsnp138.vcf.gz",
        mills="Mills_and_1000G_gold_standard.indels.hg38.vcf.gz",
    shell:
        r"""
        (
            if [ -n "{params.region}" ]; then
                # Stream one contig over HTTP range requests. htslib caches the remote
                # .fai/.tbi in the working directory, so run from a scratch directory.
                root=$PWD
                scratch=$(mktemp -d)
                trap 'rm -rf "$scratch"' EXIT
                cd "$scratch"
                samtools faidx {params.url}/{params.fasta} {params.region} >$root/{output.fasta}
                samtools faidx $root/{output.fasta}
                samtools dict $root/{output.fasta} -o $root/{output.dict}
                bcftools view -r {params.region} -Oz -o $root/{output.dbsnp} {params.url}/{params.dbsnp}
                bcftools index -t -f $root/{output.dbsnp}
                bcftools view -r {params.region} -Oz -o $root/{output.mills} {params.url}/{params.mills}
                bcftools index -t -f $root/{output.mills}
            else
                fetch() {{ [ -s "$2" ] || wget -q "$1" -O "$2"; }}
                fetch {params.url}/{params.fasta} {output.fasta}
                fetch {params.url}/{params.fasta}.fai {output.fai}
                fetch {params.url}/Homo_sapiens_assembly38.dict {output.dict}
                fetch {params.url}/{params.dbsnp} {output.dbsnp}
                fetch {params.url}/{params.dbsnp}.tbi {output.dbsnp_tbi}
                fetch {params.url}/{params.mills} {output.mills}
                fetch {params.url}/{params.mills}.tbi {output.mills_tbi}
            fi
        ) >{log} 2>&1
        """


rule download_ena_fastq:
    """Download one mate of a paired-end run from ENA (resumable)."""
    output:
        "data/ena/{run}_{read}.fastq.gz",
    log:
        RESULTS + "/logs/resources/download_{run}_{read}.log",
    wildcard_constraints:
        run=r"[EDS]RR\d+",
        read="[12]",
    params:
        urls=lambda wildcards: ena_fastq_urls(wildcards.run, wildcards.read),
    shell:
        """
        (
            ok=""
            for url in {params.urls}; do
                echo "trying $url"
                if wget -nv -c --tries=5 --waitretry=30 --timeout=60 "$url" -O {output}.part; then
                    ok=1
                    break
                fi
            done
            [ -n "$ok" ] || {{ echo "all ENA mirrors failed" >&2; exit 1; }}
            gzip -t {output}.part
            mv {output}.part {output}
        ) >{log} 2>&1
        """


rule download_giab_fastq:
    """Download the GIAB HG002 HiSeq FASTQs listed in the manifest and join them per mate."""
    input:
        manifest=GIAB["fastq_manifest"],
    output:
        "data/giab/HG002_R{read}.fastq.gz",
    log:
        RESULTS + "/logs/resources/download_giab_fastq_R{read}.log",
    wildcard_constraints:
        read="[12]",
    params:
        parts="data/giab/parts",
    shell:
        """
        (
            mkdir -p {params.parts}
            column=$(( {wildcards.read} ))
            grep -v -e '^#' -e '^r1' {input.manifest} | cut -f $column >{params.parts}/R{wildcards.read}.urls
            while read -r url; do
                part={params.parts}/$(basename $url)
                [ -s $part.done ] || {{ wget -nv -c --tries=5 --waitretry=30 --timeout=60 $url -O $part && touch $part.done; }}
            done <{params.parts}/R{wildcards.read}.urls
            : >{output}.part
            while read -r url; do
                cat {params.parts}/$(basename $url) >>{output}.part
            done <{params.parts}/R{wildcards.read}.urls
            gzip -t {output}.part
            mv {output}.part {output}
            while read -r url; do
                rm -f {params.parts}/$(basename $url) {params.parts}/$(basename $url).done
            done <{params.parts}/R{wildcards.read}.urls
        ) >{log} 2>&1
        """


rule build_bwa_index:
    """Build the bwa-mem2 index from the reference FASTA (~1.5 h and ~64 GB RAM for GRCh38)."""
    input:
        fasta=REF,
        fai=FAI,
    output:
        BWA_INDEX,
    resources:
        mem_mb=64000,
    log:
        RESULTS + "/logs/reference/build_bwa_index.log",
    shell:
        """
        (
            bwa-mem2 index {input.fasta}
        ) >{log} 2>&1
        """


rule download_vep_cache:
    """Download the Ensembl VEP cache for GRCh38."""
    output:
        touch(VEP_CACHE_DONE),
    log:
        RESULTS + "/logs/resources/download_vep_cache.log",
    params:
        dir=VEP["cache_dir"],
        tar="homo_sapiens_vep_{}_GRCh38.tar.gz".format(VEP["version"]),
        url="https://ftp.ensembl.org/pub/release-{}/variation/indexed_vep_cache".format(
            VEP["version"]
        ),
    shell:
        """
        (
            mkdir -p {params.dir}
            wget -nv -c {params.url}/{params.tar} -O {params.dir}/{params.tar}
            tar -xzf {params.dir}/{params.tar} -C {params.dir}
            rm {params.dir}/{params.tar}
        ) >{log} 2>&1
        """


rule download_annotsv_annotations:
    """Download the AnnotSV human annotation files."""
    output:
        touch(ANNOTSV_DONE),
    log:
        RESULTS + "/logs/resources/download_annotsv_annotations.log",
    params:
        dir=ANNOTSV["annotations_dir"],
        tar="Annotations_Human_{}.tar.gz".format(ANNOTSV["version"]),
        url="https://www.lbgi.fr/~geoffroy/Annotations",
    shell:
        """
        (
            mkdir -p {params.dir}
            wget -nv -c {params.url}/{params.tar} -O {params.dir}/{params.tar}
            tar -xzf {params.dir}/{params.tar} -C {params.dir}
            rm {params.dir}/{params.tar}
        ) >{log} 2>&1
        """


rule download_giab_truth:
    """Download the GIAB HG002 GRCh38 small-variant and SV truth sets."""
    output:
        smvar_vcf=GIAB_PREFIX + "_smvar.vcf.gz",
        smvar_tbi=GIAB_PREFIX + "_smvar.vcf.gz.tbi",
        smvar_bed=GIAB_PREFIX + "_smvar.benchmark.bed",
        stvar_vcf=GIAB_PREFIX + "_stvar.vcf.gz",
        stvar_tbi=GIAB_PREFIX + "_stvar.vcf.gz.tbi",
        stvar_bed=GIAB_PREFIX + "_stvar.benchmark.bed",
    log:
        RESULTS + "/logs/resources/download_giab_truth.log",
    params:
        dir=GIAB["dir"],
        url="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/{}".format(
            GIAB["version"]
        ),
    shell:
        """
        (
            mkdir -p {params.dir}
            for f in {output}; do
                wget -nv -c {params.url}/$(basename $f) -O $f
            done
        ) >{log} 2>&1
        """
