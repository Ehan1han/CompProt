from __future__ import annotations

import subprocess
from pathlib import Path
from typing import List

from vwf_binder_design.config import ProjectConfig
from vwf_binder_design.io import fasta_tools, pdb_tools


def prepare_fastas_for_prediction(cfg: ProjectConfig, designed_sequences_dir: Path) -> List[Path]:
    """
    Create FASTA files for structure prediction.

    For each designed binder sequence:
    - Binder alone (apo) FASTA.
    - A1 + binder as a multimer FASTA (if cfg.structure_prediction.use_multimer).

    Parameters
    ----------
    cfg:
        Project configuration.
    designed_sequences_dir:
        Directory containing ProteinMPNN-designed sequences (one subdir per design).

    Returns
    -------
    List[Path]
        List of FASTA file paths created.
    """

    apo_dir = cfg.structure_prediction.out_dir / "apo_fastas"
    complex_dir = cfg.structure_prediction.out_dir / "complex_fastas"
    apo_dir.mkdir(parents=True, exist_ok=True)
    if cfg.structure_prediction.use_multimer:
        complex_dir.mkdir(parents=True, exist_ok=True)

    # Load target sequence from original PDB
    structure = pdb_tools.load_structure(cfg.target.pdb_path)
    target_seq = pdb_tools.get_sequence_from_chain(structure, cfg.target.target_chain_id)

    fasta_paths: List[Path] = []
    for design_dir in sorted(designed_sequences_dir.glob("*")):
        if not design_dir.is_dir():
            continue
        # Heuristic: expect a FASTA with designed binder sequences in each dir
        fasta_candidates = list(design_dir.glob("*.fa")) + list(design_dir.glob("*.fasta"))
        if not fasta_candidates:
            continue
        binder_fasta = fasta_candidates[0]
        sequences = fasta_tools.read_fasta(binder_fasta)

        for seq_id, binder_seq in sequences.items():
            design_id = f"{design_dir.name}_{seq_id}"
            apo_fasta_path = apo_dir / f"{design_id}_apo.fasta"
            fasta_tools.write_fasta({design_id: binder_seq}, apo_fasta_path)
            fasta_paths.append(apo_fasta_path)

            if cfg.structure_prediction.use_multimer:
                complex_fasta_path = complex_dir / f"{design_id}_complex.fasta"
                fasta_tools.generate_multimer_fasta(
                    target_seq=target_seq,
                    binder_seq=binder_seq,
                    out_path=complex_fasta_path,
                    target_id=cfg.target.target_chain_id,
                    binder_id=cfg.target.motif_chain_id,
                )
                fasta_paths.append(complex_fasta_path)

    return fasta_paths


def run_structure_prediction(cfg: ProjectConfig, fasta_paths: List[Path]) -> List[Path]:
    """
    Call the AlphaFold/ColabFold command on each FASTA.

    This wrapper assumes `cfg.structure_prediction.af2_cmd` refers to a CLI such as
    `colabfold_batch` that takes (fasta_path, output_dir) as arguments.

    Parameters
    ----------
    cfg:
        Project configuration.
    fasta_paths:
        FASTA files for which to run predictions.

    Returns
    -------
    List[Path]
        List of output directories created by the prediction command.
    """

    out_root = cfg.structure_prediction.out_dir
    out_root.mkdir(parents=True, exist_ok=True)

    output_dirs: List[Path] = []
    for fasta in fasta_paths:
        design_id = fasta.stem
        out_dir = out_root / "predictions" / design_id
        out_dir.mkdir(parents=True, exist_ok=True)

        cmd = [
            str(cfg.structure_prediction.af2_cmd),
            str(fasta),
            str(out_dir),
        ]

        subprocess.run(cmd, check=True)
        output_dirs.append(out_dir)

    return output_dirs




