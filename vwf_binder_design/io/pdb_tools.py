from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Select, Structure
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Polypeptide import PPBuilder
from Bio.PDB.Residue import Residue


def load_structure(pdb_path: Path) -> Structure.Structure:
    """
    Load a PDB file into a Biopython Structure.

    Parameters
    ----------
    pdb_path:
        Path to PDB file.

    Returns
    -------
    Structure
        Parsed Biopython Structure object.
    """

    parser = PDBParser(QUIET=True)
    return parser.get_structure(pdb_path.stem, str(pdb_path))


def _new_structure_with_single_model(structure_id: str = "temp") -> Structure.Structure:
    structure = Structure.Structure(structure_id)
    model = Model(0)
    structure.add(model)
    return structure


def extract_chain(pdb: Structure.Structure, chain_id: str) -> Structure.Structure:
    """
    Return a new Structure containing only the given chain.

    Parameters
    ----------
    pdb:
        Input Structure.
    chain_id:
        ID of the chain to extract.
    """

    structure = _new_structure_with_single_model(f"{pdb.id}_{chain_id}")
    model = next(structure.get_models())
    for chain in pdb.get_chains():
        if chain.id == chain_id:
            model.add(chain.copy())
            break
    return structure


def extract_motif_fragment(
    pdb: Structure.Structure,
    chain_id: str,
    residue_numbers: List[int],
) -> Structure.Structure:
    """
    Return a new Structure containing only the specified residues on a chain,
    keeping original coordinates and residue numbering.

    Parameters
    ----------
    pdb:
        Input Structure.
    chain_id:
        Chain from which to extract residues.
    residue_numbers:
        List of PDB residue numbers (resseq) to keep.
    """

    residue_set = set(residue_numbers)
    structure = _new_structure_with_single_model(f"{pdb.id}_{chain_id}_motif")
    model = next(structure.get_models())
    target_chain = Chain(chain_id)

    for chain in pdb.get_chains():
        if chain.id != chain_id:
            continue
        for res in chain.get_residues():
            resseq = res.id[1]
            if resseq in residue_set:
                target_chain.add(res.copy())

    model.add(target_chain)
    return structure


class _AllSelector(Select):
    def accept_atom(self, atom):  # type: ignore[override]
        return True


def write_structure(pdb: Structure.Structure, out_path: Path) -> None:
    """
    Write a Biopython Structure to a PDB file.

    Parameters
    ----------
    pdb:
        Structure to write.
    out_path:
        Destination PDB path.
    """

    out_path.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(pdb)
    io.save(str(out_path), _AllSelector())


def get_sequence_from_chain(pdb: Structure.Structure, chain_id: str) -> str:
    """
    Return the one-letter amino-acid sequence for a chain.

    Parameters
    ----------
    pdb:
        Input Structure.
    chain_id:
        Chain for which to return the sequence.
    """

    # Extract chain into its own structure for simplicity
    chain_struct = extract_chain(pdb, chain_id)
    model = next(chain_struct.get_models())
    chain = next(model.get_chains())
    ppb = PPBuilder()
    seq = ""
    for pp in ppb.build_peptides(chain):
        seq += str(pp.get_sequence())
    return seq


def map_residue_numbers_to_indices(chain: Chain) -> Dict[int, int]:
    """
    Build a mapping from PDB residue numbers (resseq) to 0-based indices.

    Parameters
    ----------
    chain:
        Biopython Chain instance.

    Returns
    -------
    dict
        Mapping resseq -> index (0-based, ordered as in the chain).
    """

    mapping: Dict[int, int] = {}
    for idx, res in enumerate(chain.get_residues()):
        resseq = res.id[1]
        mapping[resseq] = idx
    return mapping


def get_chain_length(pdb: Structure.Structure, chain_id: str) -> int:
    """Return the number of residues in a chain."""

    for model in pdb:
        for chain in model:
            if chain.id == chain_id:
                return sum(1 for _ in chain.get_residues())
    raise ValueError(f"Chain {chain_id} not found in structure {pdb.id}")


def get_residues_by_numbers(chain: Chain, residue_numbers: Iterable[int]) -> List[Residue]:
    """Return a list of residues from a chain given PDB residue numbers."""

    target = set(residue_numbers)
    residues: List[Residue] = []
    for res in chain.get_residues():
        if res.id[1] in target:
            residues.append(res)
    return residues


def get_atom_coordinates(
    residues: Iterable[Residue],
    atom_names: Tuple[str, ...],
) -> np.ndarray:
    """
    Extract atom coordinates for a set of residues and atom names.

    Missing atoms are skipped.
    """

    coords: List[np.ndarray] = []
    for res in residues:
        for atom_name in atom_names:
            if atom_name in res:
                coords.append(res[atom_name].coord)
    if not coords:
        raise ValueError("No atoms matched the requested selection.")
    return np.vstack(coords)




