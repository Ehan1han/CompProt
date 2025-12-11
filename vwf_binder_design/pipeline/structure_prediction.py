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

        # Heuristic: expect a FASTA with designed binder sequences in each dir.
        # Our ProteinMPNN wrapper writes FASTAs into a `seqs/` subdirectory, e.g.
        #   work/proteinmpnn/design_0/seqs/design_0.fa
        # so search both the design directory root and an optional `seqs/` child.
        fasta_candidates = list(design_dir.glob("*.fa")) + list(design_dir.glob("*.fasta"))
        seqs_dir = design_dir / "seqs"
        if seqs_dir.exists():
            fasta_candidates += list(seqs_dir.glob("*.fa")) + list(seqs_dir.glob("*.fasta"))

        if not fasta_candidates:
            continue

        binder_fasta = sorted(fasta_candidates)[0]
        sequences = fasta_tools.read_fasta(binder_fasta)

        # ProteinMPNN FASTA headers include metadata with spaces and punctuation.
        # Use simple, filesystem-safe IDs instead of raw headers.
        for i, (_seq_id, binder_seq) in enumerate(sequences.items(), start=1):
            design_id = f"{design_dir.name}_seq{i}"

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


def prepare_fastas_from_selected_structures(cfg: ProjectConfig, selected_dir: Path) -> List[Path]:
    """
    Create FASTA files for structure prediction from a curated set of selected
    Rosetta-relaxed PDBs (e.g., work/colabfold_selected).

    Each PDB is expected to contain the designed binder chain with the final
    ProteinMPNN sequence threaded onto the RFdiffusion backbone.

    Candidate IDs are derived from file names by stripping any rank prefix,
    '_0001' replicate suffix, and '_threaded' suffix, e.g.:

        '001__design_3_seq2_threaded_0001.pdb' -> 'design_3_seq2'
    """

    apo_dir = cfg.structure_prediction.out_dir / "apo_fastas"
    complex_dir = cfg.structure_prediction.out_dir / "complex_fastas"
    apo_dir.mkdir(parents=True, exist_ok=True)
    if cfg.structure_prediction.use_multimer:
        complex_dir.mkdir(parents=True, exist_ok=True)

    # Load target sequence from original PDB
    structure = pdb_tools.load_structure(cfg.target.pdb_path)
    target_seq = pdb_tools.get_sequence_from_chain(structure, cfg.target.target_chain_id)

    def _candidate_id_from_pdb_name(name: str) -> str:
        # Drop any leading rank prefix like '001__'
        base = name.split("__", 1)[1] if "__" in name else name
        # Remove extension
        stem = Path(base).stem
        # Drop replicate suffix, if present
        if stem.endswith("_0001"):
            stem = stem[:-5]
        # Drop '_threaded' suffix, if present
        if stem.endswith("_threaded"):
            stem = stem[: -len("_threaded")]
        return stem

    fasta_paths: List[Path] = []
    for pdb_path in sorted(selected_dir.glob("*.pdb")):
        candidate_id = _candidate_id_from_pdb_name(pdb_path.name)

        # Extract binder sequence from the selected PDB.
        sel_struct = pdb_tools.load_structure(pdb_path)
        binder_seq = pdb_tools.get_sequence_from_chain(sel_struct, cfg.target.motif_chain_id)
        if not binder_seq:
            # Skip if we cannot recover the binder sequence.
            continue

        apo_fasta_path = apo_dir / f"{candidate_id}_apo.fasta"
        fasta_tools.write_fasta({candidate_id: binder_seq}, apo_fasta_path)
        fasta_paths.append(apo_fasta_path)

        if cfg.structure_prediction.use_multimer:
            complex_fasta_path = complex_dir / f"{candidate_id}_complex.fasta"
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

    # Expand user in AF2/ColabFold command in case config uses '~'.
    af2_cmd = Path(cfg.structure_prediction.af2_cmd).expanduser()
    msa_mode = getattr(cfg.structure_prediction, "msa_mode", "remote")
    msa_db_dir = getattr(cfg.structure_prediction, "msa_db_dir", None)

    output_dirs: List[Path] = []
    for fasta in fasta_paths:
        design_id = fasta.stem
        out_dir = out_root / "predictions" / design_id
        out_dir.mkdir(parents=True, exist_ok=True)

        cmd = [str(af2_cmd)]

        # Configure MSA behavior for ColabFold.
        if msa_mode == "single_sequence":
            # Run ColabFold without an MSA.
            cmd.extend(["--msa-mode", "single_sequence"])
        elif msa_mode in {"local_db", "local"}:
            # Use a local MMseqs2/ColabFold data directory (no remote MSA server).
            # Newer `colabfold_batch` versions expect `--data` rather than `--database-path`.
            if msa_db_dir is None:
                raise ValueError(
                    "structure_prediction.msa_mode is set to 'local_db' but "
                    "structure_prediction.msa_db_dir is not configured."
                )
            db_dir = Path(msa_db_dir).expanduser()
            cmd.extend(["--data", str(db_dir)])

        cmd.extend(
            [
                str(fasta),
                str(out_dir),
            ]
        )

        subprocess.run(cmd, check=True)
        output_dirs.append(out_dir)

    return output_dirs




