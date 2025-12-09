from __future__ import annotations

from pathlib import Path
from typing import List, Tuple

import numpy as np
from Bio.PDB import PDBParser


def _kabsch(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """
    Compute optimal rotation matrix using the Kabsch algorithm.
    """

    C = np.dot(P.T, Q)
    V, S, Wt = np.linalg.svd(C)
    d = np.sign(np.linalg.det(np.dot(V, Wt)))
    D = np.diag([1.0, 1.0, d])
    U = np.dot(np.dot(V, D), Wt)
    return U


def _superpose(P: np.ndarray, Q: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Superpose Q onto P using Kabsch, returning centered coordinates.
    """

    P_centroid = P.mean(axis=0)
    Q_centroid = Q.mean(axis=0)
    P_centered = P - P_centroid
    Q_centered = Q - Q_centroid
    U = _kabsch(P_centered, Q_centered)
    Q_rot = np.dot(Q_centered, U)
    return P_centered, Q_rot


def compute_rmsd(
    ref_pdb: Path,
    model_pdb: Path,
    chain_id: str,
    residue_numbers: List[int],
    atom_names: Tuple[str, ...] = ("N", "CA", "C", "O"),
) -> float:
    """
    Compute RMSD between selected atoms of ref_pdb and model_pdb after
    optimal superposition (Kabsch algorithm).

    Parameters
    ----------
    ref_pdb:
        Reference PDB path.
    model_pdb:
        Model PDB path to compare against reference.
    chain_id:
        Chain ID to use in both structures.
    residue_numbers:
        List of PDB residue numbers (resseq) to include.
    atom_names:
        Atom names to include per residue (default: backbone).
    """

    parser = PDBParser(QUIET=True)
    ref = parser.get_structure("ref", str(ref_pdb))
    model = parser.get_structure("model", str(model_pdb))

    def _collect_coords(structure):
        coords = []
        for m in structure:
            for ch in m:
                if ch.id != chain_id:
                    continue
                for res in ch:
                    if res.id[1] not in residue_numbers:
                        continue
                    for atom_name in atom_names:
                        if atom_name in res and not res[atom_name].is_disordered():
                            coords.append(res[atom_name].coord)
        return np.array(coords, dtype=float)

    P = _collect_coords(ref)
    Q = _collect_coords(model)

    if P.shape[0] == 0 or Q.shape[0] == 0:
        raise ValueError("No atoms selected for RMSD computation.")
    if P.shape != Q.shape:
        raise ValueError(f"Atom selection mismatch: ref {P.shape}, model {Q.shape}")

    P_c, Q_c = _superpose(P, Q)
    diff = P_c - Q_c
    rmsd = np.sqrt((diff * diff).sum() / P_c.shape[0])
    return float(rmsd)


def compute_scaffold_and_motif_rmsds(
    design_pdb: Path,
    predicted_pdb: Path,
    binder_chain_id: str,
    motif_residue_numbers: List[int],
) -> dict:
    """
    Compute:
      - 'scaffold_backbone_scRMSD' (binder backbone excluding motif),
      - 'motif_backbone_scRMSD',
      - 'motif_allatom_scRMSD' (all heavy atoms on motif residues).

    Parameters
    ----------
    design_pdb:
        PDB containing designed binder backbone (e.g. RFdiffusion output).
    predicted_pdb:
        Predicted structure PDB (e.g. AlphaFold/ColabFold result).
    binder_chain_id:
        Chain ID of the binder in both structures.
    motif_residue_numbers:
        PDB residue numbers defining the motif.

    Returns
    -------
    dict
        Mapping metric name -> RMSD value.
    """

    parser = PDBParser(QUIET=True)
    design = parser.get_structure("design", str(design_pdb))

    # Determine full binder residue set from design PDB
    all_res_numbers: List[int] = []
    for model in design:
        for chain in model:
            if chain.id != binder_chain_id:
                continue
            for res in chain:
                all_res_numbers.append(res.id[1])

    motif_set = set(motif_residue_numbers)
    scaffold_res_numbers = [r for r in all_res_numbers if r not in motif_set]

    metrics = {}
    if scaffold_res_numbers:
        metrics["scaffold_backbone_scRMSD"] = compute_rmsd(
            design_pdb,
            predicted_pdb,
            chain_id=binder_chain_id,
            residue_numbers=scaffold_res_numbers,
            atom_names=("N", "CA", "C", "O"),
        )

    metrics["motif_backbone_scRMSD"] = compute_rmsd(
        design_pdb,
        predicted_pdb,
        chain_id=binder_chain_id,
        residue_numbers=motif_residue_numbers,
        atom_names=("N", "CA", "C", "O"),
    )

    # Motif all-atom RMSD (all heavy atoms)
    metrics["motif_allatom_scRMSD"] = compute_rmsd(
        design_pdb,
        predicted_pdb,
        chain_id=binder_chain_id,
        residue_numbers=motif_residue_numbers,
        atom_names=(
            "N",
            "CA",
            "C",
            "O",
            "CB",
            "CG",
            "CD",
            "CE",
            "NZ",
            "OD1",
            "OD2",
            "OE1",
            "OE2",
            "ND1",
            "ND2",
            "NE",
            "NE1",
            "NE2",
            "NH1",
            "NH2",
            "OG",
            "OG1",
            "OH",
            "SD",
            "SG",
        ),
    )

    return metrics




