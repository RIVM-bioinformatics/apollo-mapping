# Imports
import yaml as YAML
from typing import Dict
from snakemake.rules import Rule

# DRY: env name variables
CONDA_ENV_BCF = "../envs/bcftools.yaml"
CONDA_ENV_DEEPTOOLS = "../envs/deeptools.yaml"
CONDA_ENV_CURVE_FITTING = "../envs/curve_fitting.yaml"
#CONTAINER_BCF = "docker://staphb/bcftools:1.16" #"docker://PATH/TO/BCF/CONTAINER:<PINNEDVERSION>"

def apply_bcftools_rule_defaults(rule_obj:Rule) -> None:
    """ DRY: extend a rule that relies on mason with its defaults; can't define 'conda:' in base rule """
    # TODO: realize identical code exists in estimate_freebayes_qual.smk
    #       Refactor into generic "workflow/helpers.py"
    rule_obj.threads = config["threads"]["other"]
    rule_obj.resources = {"mem_gb": config["mem_gb"]["other"]}

def apply_deeptool_rule_defaults(rule_obj:Rule) -> None:
    """ DRY: extend a rule that relies on mason with its defaults; can't define 'conda:' in base rule """
    # TODO: realize identical code exists in estimate_freebayes_qual.smk
    #       Refactor into generic "workflow/helpers.py"
    rule_obj.threads = config["threads"]["other"]
    rule_obj.resources = {"mem_gb": config["mem_gb"]["other"]}

def _read_yaml_mapping(path: str) -> dict:
    with open(path, encoding="utf-8") as file:
        document = YAML.safe_load(file)
    if not isinstance(document, dict):
        raise ValueError(f"Expected a YAML mapping in {path}")
    return document


def _select_ppf_table(fitted: dict, prior: dict, data_type: str) -> dict:
    status = fitted.get("status")
    if status == "fit":
        table = fitted.get("ppf_table")
    elif status == "no_fit":
        table = prior.get("ppf_table")
    else:
        raise ValueError(f"Unexpected {data_type} fitting status: {status!r}")

    if not isinstance(table, dict):
        raise ValueError(f"Missing PPF table for {data_type} {status} result")
    return table


def _lookup_ppf_threshold(table: dict, probability: float | None) -> float | None:
    """Look up a threshold, preserving None for a disabled bound."""
    if probability is None:
        return None
    return table[float(probability)]


def get_filter_thresholds(wildcards, input) -> Dict[str, float | None]:
    """Use fitted thresholds when available, otherwise use their prior tables."""
    fitted_cov = _read_yaml_mapping(input.yaml_cov_fitted)
    fitted_score = _read_yaml_mapping(input.yaml_score_fitted)
    prior_cov = _read_yaml_mapping(input.yaml_cov_prior)
    prior_score = _read_yaml_mapping(input.yaml_score_prior)

    table_cov = _select_ppf_table(fitted_cov, prior_cov, "coverage")
    table_score = _select_ppf_table(fitted_score, prior_score, "score")
    ref_type = wildcards.ref_type
    ppf_thresholds = config["filter_variants"]["filter_variants_" + ref_type]

    return {
        "min_QUAL": _lookup_ppf_threshold(
            table_score, ppf_thresholds["min_ppf_QUAL_" + ref_type]
        ),
        "max_QUAL": _lookup_ppf_threshold(
            table_score, ppf_thresholds["max_ppf_QUAL_" + ref_type]
        ),
        "min_DP": _lookup_ppf_threshold(
            table_cov, ppf_thresholds["min_ppf_DP_" + ref_type]
        ),
        "max_DP": _lookup_ppf_threshold(
            table_cov, ppf_thresholds["max_ppf_DP_" + ref_type]
        ),
    }


def get_blacklist_bed(wildcards) -> str:
    """ get the full path to the blacklist for variant filtering """
    checkpoint_path = checkpoints.assign_reference.get(sample=wildcards.sample).output.reference

    # TODO: make sure blacklist filename is DYNAMICALLY obtained
    #       At this moment there is only a single multispecies, so current hard-coded return will work just fine.
    #       In filter_variants.py it is checked (config["trigger_multiclade_masking_workflow"])
    #       if the bedfile is being used or is silently omitted from usage.
    return f"{OUT}/reference/species/cauris-GCA_002759435.3-blacklist.bed"


rule_name="make_coverage_track"
rule make_coverage_track:
    input:
        bam= rules.bam_bifurcate_accessions.output.bam_nuclear
    output:
        bigwig=OUT + "/variants/coverage_tracks/{ref_type}-{sample}.bw",
    message:
        "Generating coverage track for {wildcards.sample}."
    conda:
        CONDA_ENV_DEEPTOOLS
    log:
        OUT + "/log/filter_variants/make_coverage_track_{ref_type}-{sample}.log",
    shell:
        """
        bamCoverage -b {input} -o {output} 2>&1>{log}
        """

rule_name = "curve_fitting_coverage"
rule curve_fitting_coverage:
    input:
        bigwig=rules.make_coverage_track.output.bigwig,
    output:
        yaml_cov_fitted=OUT + "/curve_fitting/fitted_ppf_table_{ref_type}-{sample}_coverage.yaml",
    message:
        "Performing curve fitting on coverage values for {wildcards.sample}"
    conda:
        CONDA_ENV_CURVE_FITTING
    log:
        OUT + "/curve_fitting/curve_fitting_coverage_{ref_type}-{sample}.log",
    params:
        plot_cov=OUT + "/curve_fitting/{ref_type}-{sample}_model_fittings_coverage.html",
    shell:
        """
        python workflow/scripts/curve_fitting.py \
            coverage {input.bigwig} \
            -o {output.yaml_cov_fitted} \
            --plot {params.plot_cov} \
            > {log} 2>&1
        """

rule_name = "curve_fitting_score"
rule curve_fitting_score:
    input:
        vcf=rules.vcflib_breakmulti_wave.output.vcf,
    output:
        yaml_score_fitted=OUT + "/curve_fitting/fitted_ppf_table_{ref_type}-{sample}_score.yaml",
    message:
        "Performing curve fitting on score values for {wildcards.sample}"
    conda:
        CONDA_ENV_CURVE_FITTING
    log:
        OUT + "/curve_fitting/curve_fitting_score_{ref_type}-{sample}.log",
    params:
        plot_score=OUT + "/curve_fitting/{ref_type}-{sample}_model_fittings_score.html",
    shell:
        """
        python workflow/scripts/curve_fitting.py \
            quality {input.vcf} \
            -o {output.yaml_score_fitted} \
            --plot {params.plot_score} \
            > {log} 2>&1
        """

rule_name="filter_variants"
rule filter_variants_species:
    input:
        vcf=rules.vcflib_breakmulti_wave.output.vcf,
        yaml_cov_fitted=rules.curve_fitting_coverage.output.yaml_cov_fitted,
        yaml_score_fitted=rules.curve_fitting_score.output.yaml_score_fitted,
        yaml_cov_prior=rules.est_cov_distribution_specs.output.yaml,
        yaml_score_prior=rules.est_qual_distribution_specs.output.yaml,
        bed=get_blacklist_bed,
    output:
        vcf=OUT + "/variants/filtered/{sample}_on_{ref_type,species}-labeled.vcf",
    conda:
        CONDA_ENV_BCF
    message:
        "Filtering variants for {wildcards.sample} on {wildcards.ref_type} based on modelled thresholds (and blacklisting)",
    log:
        OUT + "/log/filter_variants/" + rule_name + "{sample}-on-{ref_type}.log",
    params:
        # TODO: add skipping/stearing into apollo_mapping.py
        omit_qual_thresholding = config.get("omit_qual_thresholding",False),
        omit_cov_thresholding = config.get("omit_cov_thresholding",False),
        omit_qual_thresholding_species = config["filter_variants"]["filter_variants_species"]["omit_ppf_QUAL_species"],
        omit_cov_thresholding_species = config["filter_variants"]["filter_variants_species"]["omit_ppf_DP_species"],
        omit_qual_thresholding_strain = config["filter_variants"]["filter_variants_strain"]["omit_ppf_QUAL_strain"],
        omit_cov_thresholding_strain = config["filter_variants"]["filter_variants_strain"]["omit_ppf_DP_strain"],

        ths = get_filter_thresholds,
        # overtake parameter from config (which isn't known to script: directive
        trigger_multiclade_masking_workflow = str(config.get("trigger_multiclade_masking_workflow",False)),
    script:
        "../scripts/filter_variants.py"

use rule filter_variants_species as filter_variants_strain with:
    output:
        vcf=OUT + "/variants/filtered/{sample}_on_{ref_type,strain}-labeled.vcf",

rule_name="bcftools_simplify_fails"
rule bcftools_simplify_fails:
    input:
        vcf = OUT + "/variants/filtered/{sample}_on_{ref_type}-labeled.vcf",
    output:
        vcf = OUT + "/variants/filtered/{sample}_on_{ref_type}-simplified.vcf",
    conda:
        CONDA_ENV_BCF
    log:
        OUT + "/log/filter_variants/" + rule_name + "{sample}-on-{ref_type}.log",
    shell:
        """
        bcftools filter -e 'FILTER != "PASS" && FILTER != "."' -s FAIL {input.vcf} -o {output.vcf}
        """

apply_bcftools_rule_defaults(rules.bcftools_simplify_fails)

rule_name="bcftools_only_pass"
rule bcftools_only_pass:
    input:
        vcf = OUT + "/variants/filtered/{sample}_on_{ref_type}-simplified.vcf",
    output:
        vcf = OUT + "/variants/filtered/{sample}_on_{ref_type}-passed.vcf",
    conda:
        CONDA_ENV_BCF
    log:
        OUT + "/log/filter_variants/" + rule_name + "{sample}-on-{ref_type}.log",
    shell:
        """
        bcftools view -f PASS -v snps {input.vcf} -o {output.vcf}
        """

apply_bcftools_rule_defaults(rules.bcftools_only_pass)


# Legacy rule from apollo snp
# rule extract_snps_only:
#     input:
#         vcf=OUT + "/variants/{sample}.vcf",
#         ref=OUT + "/reference/reference.fasta",
#     output:
#         vcf=OUT + "/variants/snps/{sample}.snps.vcf",
#     message:
#         "Keeping only SNPs for {wildcards.sample}"
#     conda:
#         "../envs/gatk_picard.yaml"
#     container:
#         "docker://broadinstitute/gatk:4.4.0.0"
#     log:
#         OUT + "/log/extract_snps_only/{sample}.log",
#     threads: config["threads"]["filter_variants"]
#     resources:
#         mem_gb=config["mem_gb"]["filter_variants"],
#     shell:
#         """
# gatk SelectVariants \
# -V {input.vcf} \
# -O {output.vcf} \
# -R {input.ref} \
# --select-type-to-include SNP 2>&1>{log}
#         """
