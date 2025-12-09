from pathlib import Path

from Bio.PDB import PDBParser

from vwf_binder_design.io import pdb_tools


PDB_STR = """\
ATOM      1  N   ALA A   1      11.104   8.551   2.100  1.00 20.00           N
ATOM      2  CA  ALA A   1      12.560   8.589   2.296  1.00 20.00           C
ATOM      3  C   ALA A   1      13.038   7.204   2.728  1.00 20.00           C
ATOM      4  O   ALA A   1      12.486   6.203   2.257  1.00 20.00           O
ATOM      5  N   GLY B   5      15.104   5.551   1.100  1.00 20.00           N
ATOM      6  CA  GLY B   5      16.560   5.589   1.296  1.00 20.00           C
ATOM      7  C   GLY B   5      17.038   4.204   1.728  1.00 20.00           C
ATOM      8  O   GLY B   5      16.486   3.203   1.257  1.00 20.00           O
TER
END
"""


def _write_temp_pdb(tmp_path: Path) -> Path:
    pdb_path = tmp_path / "temp.pdb"
    pdb_path.write_text(PDB_STR)
    return pdb_path


def test_extract_chain_and_sequence(tmp_path: Path) -> None:
    pdb_path = _write_temp_pdb(tmp_path)
    structure = pdb_tools.load_structure(pdb_path)

    chain_a_struct = pdb_tools.extract_chain(structure, "A")
    seq_a = pdb_tools.get_sequence_from_chain(chain_a_struct, "A")
    assert seq_a == "A"


def test_extract_motif_fragment(tmp_path: Path) -> None:
    pdb_path = _write_temp_pdb(tmp_path)
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("temp", str(pdb_path))

    motif_struct = pdb_tools.extract_motif_fragment(structure, "B", [5])
    model = next(motif_struct.get_models())
    chains = list(model.get_chains())
    assert len(chains) == 1
    residues = list(chains[0].get_residues())
    assert len(residues) == 1
    assert residues[0].id[1] == 5




