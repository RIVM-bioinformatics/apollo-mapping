"""Reusable isolated Snakemake runner and Apollo-specific configuration adapter."""

from __future__ import annotations

import argparse
from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import snakemake
import yaml
from juno_library import Pipeline

from apollo_mapping import CONFIG, ApolloMapping


@dataclass(frozen=True)
class ModuleCase:
    """Describe the command line and execution settings for one module run."""

    cli_args: tuple[str, ...] = ()
    cores: int = 1
    use_conda: bool = True
    conda_prefix: Path | None = None
    dryrun: bool = False


@dataclass(frozen=True)
class ModuleInputs:
    """Identify the isolated workflow and the targets prepared for it."""

    snakefile: Path
    targets: tuple[str, ...]
    allowed_rules: tuple[str, ...] | None = None


@dataclass(frozen=True)
class ModuleRun:
    """Expose the effective configuration and targets of a module run."""

    config: dict[str, Any]
    user_parameters: dict[str, Any]
    targets: tuple[str, ...]
    workdir: Path


class SnakemakeModuleRunner(Pipeline, ABC):
    """Encapsulates isolated module preparation and Snakemake execution."""

    @abstractmethod
    def prepare_workflow_config(self, args: argparse.Namespace) -> None:
        """Populate the production-equivalent Snakemake configuration."""

    @abstractmethod
    def prepare_module(self, workdir: Path, case: ModuleCase) -> ModuleInputs:
        """Stage a module's inputs and return its workflow and targets."""

    def run_module(self, workdir: Path, case: ModuleCase) -> ModuleRun:
        """Parse options and run one module in an isolated work directory.

        Args:
            workdir: Directory in which the run may write.
            case: Command-line arguments and execution settings.

        Returns:
            Configuration and target paths for the completed run.

        Raises:
            RuntimeError: If Snakemake reports an unsuccessful run.
        """
        workdir = workdir.resolve()
        input_dir = workdir / "input"
        input_dir.mkdir(parents=True, exist_ok=True)
        self.sample_sheet = workdir / "config" / "sample_sheet.yaml"
        self.user_parameters_file = workdir / "config" / "user_parameters.yaml"
        self.snakemake_config["sample_sheet"] = str(self.sample_sheet)
        self.argv = [
            "--input",
            str(input_dir),
            "--output",
            str(workdir / "output"),
            "--workdir",
            str(workdir),
            "--local",
            "--no-containers",
            *case.cli_args,
        ]
        args = self._parse_args()
        self.prepare_workflow_config(args)
        module_inputs = self.prepare_module(workdir, case)

        self.user_parameters_file.parent.mkdir(parents=True, exist_ok=True)
        with self.user_parameters_file.open("w", encoding="utf-8") as file:
            yaml.safe_dump(self.user_parameters, file)
        snakemake_args = dict(self.snakemake_args)
        snakemake_args.update(
            workdir=str(workdir),
            config=self.snakemake_config,
            configfiles=[str(self.user_parameters_file)],
            targets=list(module_inputs.targets),
            allowed_rules=(
                list(module_inputs.allowed_rules)
                if module_inputs.allowed_rules
                else None
            ),
            cores=case.cores,
            dryrun=case.dryrun or self.dryrun,
            use_conda=case.use_conda,
            use_singularity=False,
            conda_prefix=str(
                Path(
                    case.conda_prefix
                    or self.snakemake_args.get("conda_prefix")
                    or Path(__file__).resolve().parents[1] / ".snakemake" / "conda"
                ).resolve()
            ),
            conda_frontend="mamba",
            printshellcmds=True,
        )
        success = snakemake.snakemake(str(module_inputs.snakefile), **snakemake_args)
        if not success:
            raise RuntimeError(f"Module workflow failed; see logs under {workdir}")
        return ModuleRun(
            config=self.snakemake_config,
            user_parameters=self.user_parameters,
            targets=module_inputs.targets,
            workdir=workdir,
        )


class ApolloModuleRunner(SnakemakeModuleRunner, ApolloMapping, ABC):
    """Encapsulates the shared module runner with Apollo CLI configuration."""

    def prepare_workflow_config(self, args: argparse.Namespace) -> None:
        """Use the same Apollo configuration preparation as the full pipeline."""
        self.prepare_apollo_workflow_config(args)

    def run_module(self, workdir: Path, case: ModuleCase) -> ModuleRun:
        """Run the module and restore Apollo's process-global reference settings."""
        original_config = CONFIG.copy()
        try:
            return super().run_module(workdir, case)
        finally:
            CONFIG.clear()
            CONFIG.update(original_config)
