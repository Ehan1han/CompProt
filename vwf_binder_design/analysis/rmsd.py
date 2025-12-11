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

    def _select_chain(structure):
        """
        Select an appropriate chain for RMSD calculation.

        Preference order:
          1. Exact match to requested chain_id.
          2. If only a single chain is present, use that chain.
          3. Otherwise, pick the chain with the largest overlap in residue_numbers.
        """

        chains = []
        for m in structure:
            for ch in m:
                chains.append(ch)

        if not chains:
            return None

        # 1) Exact chain-id match, if present.
        for ch in chains:
            if ch.id == chain_id:
                return ch

        # 2) If there is only one chain, assume it is the binder.
        if len(chains) == 1:
            return chains[0]

        # 3) Choose chain with maximum residue-number overlap.
        target_res = set(residue_numbers)
        best_chain = None
        best_overlap = 0
        for ch in chains:
            ch_res = {res.id[1] for res in ch}
            overlap = len(ch_res & target_res)
            if overlap > best_overlap:
                best_overlap = overlap
                best_chain = ch

        return best_chain

    # Select chains in reference and model structures.
    ref_chain = _select_chain(ref)
    model_chain = _select_chain(model)
    if ref_chain is None or model_chain is None:
        return float("nan")

    # Build residue maps for synchronized atom selection.
    ref_res_by_num = {res.id[1]: res for res in ref_chain}
    model_res_by_num = {res.id[1]: res for res in model_chain}

    P_coords = []
    Q_coords = []
    for resnum in residue_numbers:
        ref_res = ref_res_by_num.get(resnum)
        model_res = model_res_by_num.get(resnum)
        if ref_res is None or model_res is None:
            continue
        for atom_name in atom_names:
            if (
                atom_name in ref_res
                and atom_name in model_res
                and not ref_res[atom_name].is_disordered()
                and not model_res[atom_name].is_disordered()
            ):
                P_coords.append(ref_res[atom_name].coord)
                Q_coords.append(model_res[atom_name].coord)

    if not P_coords or not Q_coords:
        return float("nan")

    P = np.vstack(P_coords)
    Q = np.vstack(Q_coords)

    if P.shape != Q.shape:
        # This should be rare given synchronized selection, but guard anyway.
        return float("nan")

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

    # Determine full binder residue set from design PDB (unique, sorted).
    all_res_numbers: List[int] = []
    for model in design:
        for chain in model:
            if chain.id != binder_chain_id:
                continue
            for res in chain:
                all_res_numbers.append(res.id[1])

    if not all_res_numbers:
        # No binder residues found; return empty metrics.
        return {}

    all_res_numbers = sorted(set(all_res_numbers))

    # Map motif onto the design binder chain.
    #
    # If the provided motif_residue_numbers are present on the design (e.g.,
    # for the original target_with_motif PDB), use them directly. Otherwise,
    # assume RFdiffusion has re-numbered the binder chain to be contiguous and
    # that the motif is embedded as a contiguous segment of length
    # len(motif_residue_numbers) centered within the binder of length
    # len(all_res_numbers). This matches the contig construction used in
    # rfdiffusion_runner.build_contigs_for_motif_scaffold.
    motif_len = len(motif_residue_numbers)
    binder_len = len(all_res_numbers)

    motif_on_design: List[int] = []
    motif_set_cfg = set(motif_residue_numbers)
    all_set = set(all_res_numbers)
    if motif_len > 0 and motif_set_cfg.issubset(all_set):
        # Design PDB preserves original motif residue numbering.
        motif_on_design = motif_residue_numbers
    elif motif_len > 0 and binder_len >= motif_len:
        flanking_total = binder_len - motif_len
        flank_n = flanking_total // 2
        start_idx = flank_n
        end_idx = flank_n + motif_len
        motif_on_design = all_res_numbers[start_idx:end_idx]

    motif_set = set(motif_on_design)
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

    if motif_on_design:
        metrics["motif_backbone_scRMSD"] = compute_rmsd(
            design_pdb,
            predicted_pdb,
            chain_id=binder_chain_id,
            residue_numbers=motif_on_design,
            atom_names=("N", "CA", "C", "O"),
        )

        # Motif all-atom RMSD (all heavy atoms)
        metrics["motif_allatom_scRMSD"] = compute_rmsd(
            design_pdb,
            predicted_pdb,
            chain_id=binder_chain_id,
            residue_numbers=motif_on_design,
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




