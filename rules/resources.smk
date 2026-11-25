BROAD_URL = "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"


rule download_resources:
    """Download the reference FASTA/indexes and the known sites used by BQSR."""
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
    shell:
        r"""
        (
            mkdir -p resources resources/gatk
            fetch() {{ [ -s "$2" ] || wget -q "$1" -O "$2"; }}
            fetch {params.url}/Homo_sapiens_assembly38.fasta {output.fasta}
            fetch {params.url}/Homo_sapiens_assembly38.fasta.fai {output.fai}
            fetch {params.url}/Homo_sapiens_assembly38.dict {output.dict}
            fetch {params.url}/Homo_sapiens_assembly38.dbsnp138.vcf.gz {output.dbsnp}
            fetch {params.url}/Homo_sapiens_assembly38.dbsnp138.vcf.gz.tbi {output.dbsnp_tbi}
            fetch {params.url}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz {output.mills}
            fetch {params.url}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi {output.mills_tbi}
        ) >{log} 2>&1
        """


rule build_bwa_index:
    """Build the BWA index from the reference FASTA."""
    input:
        fasta=REF,
        fai=FAI,
    output:
        amb=REF + ".amb",
        ann=REF + ".ann",
        bwt=REF + ".bwt",
        pac=REF + ".pac",
        sa=REF + ".sa",
    log:
        RESULTS + "/logs/reference/build_bwa_index.log",
    shell:
        """
        (
            bwa index {input.fasta}
        ) >{log} 2>&1
        """
