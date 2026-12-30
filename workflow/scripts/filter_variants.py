"""python code to filter variants, which is to complex for the shell: directive"""

# Exact code below was first a run: directive, which does not support conda environment.
# Here, arguments known in the *.smk are extracted from global snakemake
from snakemake.shell import shell
from typing import TYPE_CHECKING, Any
from uuid import uuid4

if TYPE_CHECKING:
    snakemake: Any = ...

params = snakemake.params
input = snakemake.input
output = snakemake.output
log = snakemake.log
wildcards = snakemake.wildcards


class AttrDict(dict[str, float | None]):
    """mixin between dictionary and object, with both options for key lookup"""

    # TODO: refactor / move elsewhere!
    # https://stackoverflow.com/questions/4984647/accessing-dict-keys-like-an-attribute
    def __init__(self, *args: Any, **kwargs: Any) -> None:
        """Create a dictionary whose keys are also accessible as attributes."""
        super(AttrDict, self).__init__(*args, **kwargs)
        self.__dict__ = self


params.ths = AttrDict(params.ths)

# -----------------------------------------------------------------
# start of originally written run: directive
# -----------------------------------------------------------------

# gather extra header lines
extra_header_lines: list[str] = []

# Always filter indels and complex.
steps = [
    "bcftools filter -e 'TYPE=\"indel\"' -s Indel -m+ {input.vcf}",
    "bcftools filter -e 'INFO/TYPE=\"complex\"' -s Complex -m+",
]


def run_filters() -> None:
    """Run the filter pipeline, including blacklist annotation when requested."""
    # In 'species' mode AND multiclade, filter on the blacklist.
    # TODO: !!important!! at this point the pipeline will crash in some conditions
    #       e.g. non C.auris ;-) e.g. not-multiclade.
    #       Need to get fixed ASAP ... but can't be done without extra input
    #       Probably it's needed to add to input: ref=MultiReferenceProvider.get_ref_path
    #       Based on this, we can check if it's linked to a blacklist
    if (
        params.trigger_multiclade_masking_workflow == "True"
        and wildcards.ref_type == "species"
    ):
        header_line = '##FILTER=<ID=Blacklisted,Description="Variant overlaps with softclipped and/or segmental variable regions">'
        marker = f"APOLLO_BLACKLIST_{uuid4().hex}"
        steps.append(
            "bcftools annotate -a {input.bed} -c CHROM,FROM,TO "
            f"-m +{marker} "
            f"--header-lines <(echo '{header_line}')"
        )
        steps.append(f"bcftools filter -e 'INFO/{marker}=1' -s Blacklisted -m+")
        steps.append(f"bcftools annotate -x INFO/{marker}")

    # Conditionally (default=yes) filter on quality.
    qual_bounds = []
    if params.ths.min_QUAL is not None:
        qual_bounds.append("QUAL < {params.ths.min_QUAL}")
    if params.ths.max_QUAL is not None:
        qual_bounds.append("QUAL > {params.ths.max_QUAL}")
    omit_qual = params.omit_qual_thresholding or getattr(
        params, f"omit_qual_thresholding_{wildcards.ref_type}"
    )
    if not omit_qual and qual_bounds:
        header_qual = '##FILTER=<ID=QualFit,Description="Variant quality (QUAL) is outside the fitted model thresholds">'
        extra_header_lines.append(header_qual)
        steps.append(f"bcftools filter -e '{' || '.join(qual_bounds)}' -s QualFit -m+ ")

    # Conditionally (default=yes) filter on coverage.
    cov_bounds = []
    if params.ths.min_DP is not None:
        cov_bounds.append("INFO/DP < {params.ths.min_DP}")
    if params.ths.max_DP is not None:
        cov_bounds.append("INFO/DP > {params.ths.max_DP}")
    omit_cov = params.omit_cov_thresholding or getattr(
        params, f"omit_cov_thresholding_{wildcards.ref_type}"
    )
    if not omit_cov and cov_bounds:
        header_cov = '##FILTER=<ID=CovFit,Description="Variant coverage (INFO/DP) is outside the fitted model thresholds">'
        extra_header_lines.append(header_cov)
        steps.append(f"bcftools filter -e '{' || '.join(cov_bounds)}' -s CovFit -m+ ")

    if extra_header_lines:
        # Add header lines using annotate rather than reheader.
        header_lines = "\\n".join(extra_header_lines)
        steps.append(f"bcftools annotate --header-lines <(echo -e '{header_lines}')")

    # Add the output and log to the final command.
    steps[-1] += " -o {output.vcf}"
    full_command = " | ".join(steps) + " > {log} 2>&1"
    shell(full_command)


run_filters()
