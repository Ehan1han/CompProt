from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable


def write_fasta(sequences: Dict[str, str], out_path: Path) -> None:
    """
    Write a set of sequences to a FASTA file.

    Parameters
    ----------
    sequences:
        Mapping from sequence ID to amino-acid sequence.
    out_path:
        Destination FASTA path.
    """

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as f:
        for name, seq in sequences.items():
            f.write(f">{name}\n")
            # simple 80-char wrapping
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")


def read_fasta(path: Path) -> Dict[str, str]:
    """
    Read a FASTA file into a dict of id -> sequence.
    """

    sequences: Dict[str, str] = {}
    with path.open("r") as f:
        name = None
        chunks = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(chunks)
                name = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
        if name is not None:
            sequences[name] = "".join(chunks)
    return sequences


def derive_design_id_from_path(path: Path) -> str:
    """
    Derive a design identifier from a PDB or FASTA path.

    This is a simple helper that uses the stem of the filename.
    """

    return path.stem


def generate_multimer_fasta(
    target_seq: str,
    binder_seq: str,
    out_path: Path,
    target_id: str = "A",
    binder_id: str = "B",
) -> None:
    """
    Generate a multimer FASTA for target + binder.

    Parameters
    ----------
    target_seq:
        Sequence of the target chain (e.g. vWF A1).
    binder_seq:
        Sequence of the designed binder chain.
    out_path:
        FASTA file path to write.
    target_id:
        Identifier for the target sequence header (e.g. chain ID).
    binder_id:
        Identifier for the binder sequence header.
    """

    sequences = {
        target_id: target_seq,
        binder_id: binder_seq,
    }
    write_fasta(sequences, out_path)




