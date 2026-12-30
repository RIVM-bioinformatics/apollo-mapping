OUT = config["output_dir"]

wildcard_constraints:
    sample=r"[^/]+",
    ref_type="(species|strain)"


# The included module references these upstream output contracts at load time.
rule bam_bifurcate_accessions:
    output:
        bam_nuclear=OUT + "/mapped_reads/final/{ref_type}-{sample}-nuclear.bam"
    shell:
        "echo 'Missing staged BAM: {output}' >&2; exit 1"


rule vcflib_breakmulti_wave:
    output:
        vcf=OUT + "/variants/norm/{ref_type}-{sample}.vcf"
    shell:
        "echo 'Missing staged VCF: {output}' >&2; exit 1"


rule est_cov_distribution_specs:
    output:
        yaml=OUT + "/simulated/data/{sample}_on_{ref_type}_priors_COV.yaml"
    shell:
        "echo 'Missing staged coverage prior: {output}' >&2; exit 1"


rule est_qual_distribution_specs:
    output:
        yaml=OUT + "/simulated/data/{sample}_on_{ref_type}_priors_QUAL.yaml"
    shell:
        "echo 'Missing staged quality prior: {output}' >&2; exit 1"


checkpoint assign_reference:
    output:
        reference=OUT + "/reference/{sample}-assigned_references.yml"
    shell:
        "echo 'Missing staged reference assignment: {output.reference}' >&2; exit 1"


include: "../../../workflow/rules/filter_variants.smk"
