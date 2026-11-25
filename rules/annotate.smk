rule normalize_variants:
    """Split multiallelic sites and left-align indels."""

rule annotate_variants:
    """Annotate SNVs and indels with Ensembl VEP."""

if MODE == "wgs":
    rule annotate_cnvs:
        """Annotate CNVs with AnnotSV."""

    rule annotate_svs:
        """Annotate SVs with AnnotSV."""
