from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import List

from Bio.PDB import PDBParser

from vwf_binder_design.config import ProjectConfig
from vwf_binder_design.io import pdb_tools


_AA3_TO_AA1 = {
    "ALA": "A",
    "CYS": "C",
    "ASP": "D",
    "GLU": "E",
    "PHE": "F",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LYS": "K",
    "LEU": "L",
    "MET": "M",
    "ASN": "N",
    "PRO": "P",
    "GLN": "Q",
    "ARG": "R",
    "SER": "S",
    "THR": "T",
    "VAL": "V",
    "TRP": "W",
    "TYR": "Y",
}


def _get_motif_sequence(cfg: ProjectConfig) -> str:
    """
    Extract the 1-letter motif sequence from the original target PDB on
    (chain_id, residue_numbers) = (motif_chain_id, motif_residue_indices).
    """

    structure = pdb_tools.load_structure(cfg.target.pdb_path)
    motif_chain_id = cfg.target.motif_chain_id
    motif_numbers = cfg.target.motif_residue_indices
    motif_set = set(motif_numbers)

    for model in structure:
        for chain in model:
            if chain.id != motif_chain_id:
                continue
            # Collect motif residues in order of motif_residue_indices,
            # not necessarily in chain order, to be robust to numbering quirks.
            res_by_num = {res.id[1]: res for res in chain.get_residues() if res.id[1] in motif_set}
            seq_chars: List[str] = []
            for resnum in motif_numbers:
                res = res_by_num.get(resnum)
                if res is None:
                    continue
                aa = _AA3_TO_AA1.get(res.resname.strip().upper())
                if aa is None:
                    # Skip non-standard residues.
                    continue
                seq_chars.append(aa)
            if not seq_chars:
                break
            return "".join(seq_chars)

    raise ValueError(
        f"Could not extract motif sequence from {cfg.target.pdb_path} "
        f"for chain {motif_chain_id} and residues {motif_numbers}"
    )


def _map_motif_to_binder_indices(pdb_path: Path, cfg: ProjectConfig) -> List[int]:
    """
    Map the original motif sequence onto the RFdiffusion-designed binder chain
    and return 0-based indices of the motif positions in that chain.

    This is more robust than relying on absolute residue numbers, since
    RFdiffusion can renumber the binder chain.
    """

    # 1. Get motif sequence from the original target PDB.
    motif_seq = _get_motif_sequence(cfg)
    if not motif_seq:
        return []

    # 2. Get binder sequence from the RFdiffusion design PDB (chain B).
    design_structure = pdb_tools.load_structure(pdb_path)
    binder_chain_id = cfg.target.motif_chain_id
    binder_seq = pdb_tools.get_sequence_from_chain(design_structure, binder_chain_id)

    if not binder_seq:
        raise ValueError(f"No sequence found for binder chain {binder_chain_id} in {pdb_path}")

    # 3. Find a contiguous match of the motif sequence inside the binder sequence.
    m = len(motif_seq)
    n = len(binder_seq)
    if m == 0 or m > n:
        return []

    match_start = -1
    for start in range(0, n - m + 1):
        if binder_seq[start : start + m] == motif_seq:
            match_start = start
            break

    if match_start == -1:
        # No exact match; fall back to "no fixed positions" for this design.
        return []

    return list(range(match_start, match_start + m))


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
                # ProteinMPNN expects 1-based positions in a JSONL mapping:
                # {"pdb_name": {"CHAIN_ID": [pos1, pos2, ...]}}
                fixed_positions_path = design_dir / "fixed_positions.jsonl"
                fixed_positions_dict = {
                    design_id: {
                        cfg.target.motif_chain_id: [i + 1 for i in motif_indices],
                    }
                }
                fixed_positions_path.write_text(json.dumps(fixed_positions_dict) + "\n")
                fixed_positions_arg = [
                    "--fixed_positions_jsonl",
                    str(fixed_positions_path),
                ]

        cmd = [
            "python",
            str(cfg.proteinmpnn.mpnn_script_path),
            "--pdb_path",
            str(design_pdb),
            "--pdb_path_chains",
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




