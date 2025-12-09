from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Dict

from vwf_binder_design.config import ProjectConfig


def run_sequence_novelty_search(cfg: ProjectConfig, fasta_path: Path) -> Dict[str, object]:
    """
    Call PSI-BLAST on the binder sequence.

    The command is roughly:
        psiblast -query fasta_path -db <db> -outfmt 6 -num_alignments 1

    Returns
    -------
    dict
        Summary with keys:
        - best_hit_id
        - best_hit_identity
        - best_hit_coverage
        - is_novel (bool)
    """

    out_dir = cfg.novelty.out_dir / "seq"
    out_dir.mkdir(parents=True, exist_ok=True)

    out_tab = out_dir / f"{fasta_path.stem}_psiblast.tsv"
    # Treat cfg.novelty.db_dir as a directory and use a fixed BLAST DB prefix under it.
    db_root = cfg.novelty.db_dir
    db_path = db_root / "blast_db"

    cmd = [
        str(cfg.novelty.psiblast_cmd),
        "-query",
        str(fasta_path),
        "-db",
        str(db_path),
        "-outfmt",
        "6 qseqid sseqid pident length qlen",
        "-num_alignments",
        "1",
        "-out",
        str(out_tab),
    ]

    subprocess.run(cmd, check=True)

    best_hit_id = None
    best_hit_identity = 0.0
    best_hit_coverage = 0.0

    if out_tab.exists() and out_tab.stat().st_size > 0:
        with out_tab.open("r") as f:
            line = f.readline().strip()
            if line:
                fields = line.split("\t")
                _, sseqid, pident, length, qlen = fields
                best_hit_id = sseqid
                ident = float(pident) / 100.0
                length = float(length)
                qlen = float(qlen)
                coverage = length / qlen if qlen > 0 else 0.0
                best_hit_identity = ident
                best_hit_coverage = coverage

    is_novel = True
    if best_hit_id is not None:
        if best_hit_identity >= cfg.novelty.seq_identity_threshold and best_hit_coverage >= cfg.novelty.seq_coverage_threshold:
            is_novel = False

    summary = {
        "fasta": str(fasta_path),
        "best_hit_id": best_hit_id,
        "best_hit_identity": best_hit_identity,
        "best_hit_coverage": best_hit_coverage,
        "is_novel": is_novel,
    }

    # Save as JSON for aggregation
    json_path = out_dir / f"{fasta_path.stem}_psiblast.json"
    with json_path.open("w") as jf:
        json.dump(summary, jf, indent=2)

    return summary


def run_structure_novelty_search(cfg: ProjectConfig, pdb_path: Path) -> Dict[str, object]:
    """
    Call Foldseek on the binder structure.

    Summary keys:
        - best_hit_id
        - best_hit_tmscore (if available)
        - best_hit_evalue
        - is_structurally_novel (bool)
    """

    out_dir = cfg.novelty.out_dir / "struct"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Treat cfg.novelty.db_dir as a directory and use a fixed Foldseek DB prefix under it.
    db_root = cfg.novelty.db_dir
    db_path = db_root / "fs_db"
    tmp_dir = out_dir / f"{pdb_path.stem}_fs_tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    result_tsv = out_dir / f"{pdb_path.stem}_foldseek.tsv"

    # Typical Foldseek search:
    # foldseek easy-search query.pdb db db_out tmp_dir
    db_out = tmp_dir / "db_out"

    cmd = [
        str(cfg.novelty.foldseek_cmd),
        "easy-search",
        str(pdb_path),
        str(db_path),
        str(db_out),
        str(tmp_dir),
        "--format-output",
        "query,target,pident,alnlen,evalue,lddt,lddtfull,tmscore",
    ]

    with result_tsv.open("w") as out_f:
        subprocess.run(cmd, check=True, stdout=out_f)

    best_hit_id = None
    best_tmscore = 0.0
    best_evalue = 1.0

    if result_tsv.exists() and result_tsv.stat().st_size > 0:
        with result_tsv.open("r") as f:
            line = f.readline().strip()
            if line:
                fields = line.split("\t")
                # query,target,pident,alnlen,evalue,lddt,lddtfull,tmscore
                _, target, _, _, evalue, *_rest, tmscore = fields
                best_hit_id = target
                best_evalue = float(evalue)
                try:
                    best_tmscore = float(tmscore)
                except ValueError:
                    best_tmscore = 0.0

    is_struct_novel = True
    if best_hit_id is not None and best_tmscore >= cfg.novelty.tmscore_threshold:
        is_struct_novel = False

    summary = {
        "pdb": str(pdb_path),
        "best_hit_id": best_hit_id,
        "best_hit_tmscore": best_tmscore,
        "best_hit_evalue": best_evalue,
        "is_structurally_novel": is_struct_novel,
    }

    json_path = out_dir / f"{pdb_path.stem}_foldseek.json"
    with json_path.open("w") as jf:
        json.dump(summary, jf, indent=2)

    return summary




