from __future__ import annotations

from pathlib import Path
from typing import List, Optional, Union

import yaml
from pydantic import BaseModel, Field, validator


class TargetConfig(BaseModel):
    """Configuration for the target structure and motif."""

    pdb_path: Path
    target_chain_id: str
    motif_chain_id: str
    motif_residue_indices: List[int]
    target_hotspot_residues: List[int]


class RFDiffusionConfig(BaseModel):
    """Configuration for RFdiffusion motif scaffolding runs."""

    rf_script_path: Path
    num_designs: int = 32
    binder_length: int = 80
    extra_args: Optional[str] = None
    out_dir: Path


class ProteinMPNNConfig(BaseModel):
    """Configuration for ProteinMPNN sequence design."""

    mpnn_script_path: Path
    num_sequences_per_backbone: int = 8
    fix_motif_residues: bool = True
    out_dir: Path


class StructurePredictionConfig(BaseModel):
    """Configuration for AlphaFold/ColabFold structure prediction."""

    af2_cmd: Path
    use_multimer: bool = True
    out_dir: Path
    # MSA configuration:
    # - "remote": use ColabFold's default online MMseqs2 server.
    # - "local_db": use a local MMseqs2 database via --database-path.
    # - "single_sequence": run without an MSA.
    msa_mode: str = "remote"
    msa_db_dir: Optional[Path] = None


class NoveltyConfig(BaseModel):
    """Configuration for sequence / structure novelty calculations."""

    psiblast_cmd: Path
    foldseek_cmd: Path
    db_dir: Path
    out_dir: Path

    seq_identity_threshold: float = Field(
        0.3, description="Maximum allowed sequence identity to be considered novel."
    )
    seq_coverage_threshold: float = Field(
        0.8, description="Minimum alignment coverage to deem identity meaningful."
    )
    tmscore_threshold: float = Field(
        0.5,
        description="Maximum allowed TM-score to top structural hit to be considered structurally novel.",
    )


class EnergyConfig(BaseModel):
    """Configuration for Rosetta / PyRosetta scoring."""

    rosetta_score_cmd: Optional[Path] = None
    rosetta_relax_cmd: Optional[Path] = None
    pyrosetta_enabled: bool = False


class ProjectConfig(BaseModel):
    """Top-level configuration for a binder design project."""

    project_name: str
    work_dir: Path
    target: TargetConfig
    rfdiffusion: RFDiffusionConfig
    proteinmpnn: ProteinMPNNConfig
    structure_prediction: StructurePredictionConfig
    novelty: NoveltyConfig
    energy: EnergyConfig

    @validator("work_dir", pre=True)
    def _expand_work_dir(cls, v: Union[Path, str]) -> Path:
        return Path(v).expanduser()


def load_config(path: Path) -> ProjectConfig:
    """
    Load a ProjectConfig from a YAML file.

    Parameters
    ----------
    path:
        Path to YAML configuration file.

    Returns
    -------
    ProjectConfig
        Parsed and validated configuration instance.
    """

    path = path.expanduser()
    with path.open("r") as f:
        data = yaml.safe_load(f)
    cfg = ProjectConfig(**data)
    # NOTE:
    # ----
    # We intentionally do NOT rewrite relative paths here.
    # Any relative paths in the YAML (e.g. "./data/7EOW.pdb") are resolved
    # at runtime relative to the current working directory where the user
    # invokes the CLI, which matches the behavior described in SETUP.md.
    return cfg


def save_config(cfg: ProjectConfig, path: Path) -> None:
    """
    Save a ProjectConfig to a YAML file.

    Parameters
    ----------
    cfg:
        Configuration instance to serialize.
    path:
        Destination path for the YAML file.
    """

    path = path.expanduser()
    path.parent.mkdir(parents=True, exist_ok=True)
    # Use BaseModel.dict() so Paths become strings
    data = cfg.dict()
    with path.open("w") as f:
        yaml.safe_dump(data, f, sort_keys=False)




