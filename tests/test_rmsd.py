from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Select, Structure
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Atom import Atom

from vwf_binder_design.analysis.rmsd import compute_rmsd


class _AllSelector(Select):
    def accept_atom(self, atom):  # type: ignore[override]
        return True


def _make_simple_pdb(path: Path) -> None:
    structure = Structure.Structure("simple")
    model = Model(0)
    structure.add(model)
    chain = Chain("A")
    model.add(chain)

    for i, x in enumerate([0.0, 1.0, 2.0], start=1):
        res = Residue((" ", i, " "), "ALA", " ")
        atom = Atom("CA", np.array([x, 0.0, 0.0]), 1.0, 1.0, " ", "CA", i)
        res.add(atom)
        chain.add(res)

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(path), _AllSelector())


def test_compute_rmsd_zero_for_identical(tmp_path: Path) -> None:
    pdb_path = tmp_path / "simple.pdb"
    _make_simple_pdb(pdb_path)

    rmsd = compute_rmsd(
        ref_pdb=pdb_path,
        model_pdb=pdb_path,
        chain_id="A",
        residue_numbers=[1, 2, 3],
        atom_names=("CA",),
    )
    assert rmsd == 0.0




