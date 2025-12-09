from __future__ import annotations

import subprocess
from pathlib import Path
from typing import List

from Bio.PDB import PDBParser

from vwf_binder_design.config import ProjectConfig
from vwf_binder_design.io import pdb_tools


def _map_motif_to_binder_indices(pdb_path: Path, cfg: ProjectConfig) -> List[int]:
    """
    Map motif residue numbers on the original motif chain to 0-based indices
    on the designed binder chain in the RFdiffusion output.

    This assumes that RFdiffusion keeps the motif residues in the binder chain
    with their original residue numbers and preserves their order.
    """

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(pdb_path.stem, str(pdb_path))
    binder_chain_id = cfg.target.motif_chain_id  # assume RFdiffusion uses same ID

    for model in structure:
        for chain in model:
            if chain.id == binder_chain_id:
                mapping = pdb_tools.map_residue_numbers_to_indices(chain)
                return [mapping[r] for r in cfg.target.motif_residue_indices if r in mapping]

    raise ValueError(f"Binder chain {binder_chain_id} not found in RFdiffusion design {pdb_path}")


def run_proteinmpnn_on_designs(cfg: ProjectConfig, design_pdb_paths: List[Path]) -> List[Path]:
    """
    Run ProteinMPNN on each RFdiffusion design PDB.

    For each design:
    - Chain A (target) is fixed and not designed.
    - Chain B (binder) is designed.
    - If cfg.proteinmpnn.fix_motif_residues is True, the binder positions
      corresponding to cfg.target.motif_residue_indices are held fixed in sequence.

    Returns
    -------
    List[Path]
        List of output directories or key files with designed sequences.
    """

    out_root = cfg.proteinmpnn.out_dir
    out_root.mkdir(parents=True, exist_ok=True)

    result_paths: List[Path] = []
    for design_pdb in design_pdb_paths:
        design_id = design_pdb.stem
        design_dir = out_root / design_id
        design_dir.mkdir(parents=True, exist_ok=True)

        fixed_positions_arg: List[str] = []
        if cfg.proteinmpnn.fix_motif_residues:
            motif_indices = _map_motif_to_binder_indices(design_pdb, cfg)
            if motif_indices:
                motif_str = ",".join(str(i) for i in motif_indices)
                fixed_positions_arg = ["--fixed_positions", motif_str]

        cmd = [
            "python",
            str(cfg.proteinmpnn.mpnn_script_path),
            "--pdb",
            str(design_pdb),
            "--fixed_chains",
            cfg.target.target_chain_id,
            "--designed_chains",
            cfg.target.motif_chain_id,
            "--num_seq_per_target",
            str(cfg.proteinmpnn.num_sequences_per_backbone),
            "--out_folder",
            str(design_dir),
        ]
        cmd.extend(fixed_positions_arg)

        subprocess.run(cmd, check=True)

        result_paths.append(design_dir)

    return result_paths




