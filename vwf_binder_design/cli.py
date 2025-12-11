from __future__ import annotations

from pathlib import Path
from typing import Optional
import json

import pandas as pd
import typer

from vwf_binder_design.analysis import energy as energy_mod
from vwf_binder_design.analysis import novelty as novelty_mod
from vwf_binder_design.analysis import rmsd as rmsd_mod
from vwf_binder_design.config import ProjectConfig, load_config, save_config
from vwf_binder_design.io import fasta_tools, pdb_tools
from vwf_binder_design.pipeline import proteinmpnn_runner, rfdiffusion_runner, structure_prediction
from vwf_binder_design.reporting.summarize import aggregate_metrics_to_table

app = typer.Typer(help="vWF A1 binder design pipeline CLI.")


_AA1_TO_AA3 = {
    "A": "ALA",
    "C": "CYS",
    "D": "ASP",
    "E": "GLU",
    "F": "PHE",
    "G": "GLY",
    "H": "HIS",
    "I": "ILE",
    "K": "LYS",
    "L": "LEU",
    "M": "MET",
    "N": "ASN",
    "P": "PRO",
    "Q": "GLN",
    "R": "ARG",
    "S": "SER",
    "T": "THR",
    "V": "VAL",
    "W": "TRP",
    "Y": "TYR",
}


def _load_cfg(config_path: Path) -> ProjectConfig:
    return load_config(config_path)


def _thread_binder_sequence_onto_design(
    design_pdb: Path,
    binder_seq: str,
    binder_chain_id: str,
    out_pdb: Path,
) -> Path:
    """
    Create a threaded PDB where the binder chain residue names are replaced
    by the ProteinMPNN-designed sequence, while keeping the RFdiffusion
    backbone coordinates.

    This lets Rosetta score a realistic sequence on the designed backbone.
    """

    structure = pdb_tools.load_structure(design_pdb)

    # Collect standard residues on the binder chain (skip hetero/waters).
    binder_residues = []
    for model in structure:
        for chain in model:
            if chain.id != binder_chain_id:
                continue
            for res in chain:
                if res.id[0] == " ":
                    binder_residues.append(res)
            break
        if binder_residues:
            break

    if not binder_residues:
        raise ValueError(f"Binder chain {binder_chain_id} not found in {design_pdb}")

    if len(binder_seq) != len(binder_residues):
        raise ValueError(
            f"Binder sequence length ({len(binder_seq)}) does not match number of "
            f"residues ({len(binder_residues)}) on chain {binder_chain_id} in {design_pdb}"
        )

    for aa, res in zip(binder_seq, binder_residues):
        aa3 = _AA1_TO_AA3.get(aa.upper())
        if aa3 is not None:
            res.resname = aa3

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    pdb_tools.write_structure(structure, out_pdb)
    return out_pdb


@app.command()
def init_config(out: Path = typer.Argument(..., help="Path to write example config YAML.")) -> None:
    """
    Write an example configuration file for vWF A1 CDR3 binder design.
    """

    example = ProjectConfig(
        project_name="vwf_a1_cdr3_binder_design",
        work_dir=Path("./work"),
        target={
            "pdb_path": "./data/7EOW.pdb",
            "target_chain_id": "A",
            "motif_chain_id": "B",
            "motif_residue_indices": [98, 99, 100, 101, 102, 103, 104],
            "target_hotspot_residues": [1320, 1321, 1322, 1323],
        },
        rfdiffusion={
            "rf_script_path": "/path/to/rf_diffusion/run_inference.py",
            "num_designs": 32,
            "binder_length": 80,
            "extra_args": "",
            "out_dir": "./work/rfdiffusion",
        },
        proteinmpnn={
            "mpnn_script_path": "/path/to/proteinmpnn/run_proteinmpnn.py",
            "num_sequences_per_backbone": 8,
            "fix_motif_residues": True,
            "out_dir": "./work/proteinmpnn",
        },
        structure_prediction={
            "af2_cmd": "colabfold_batch",
            "use_multimer": True,
            "out_dir": "./work/prediction",
        },
        novelty={
            "psiblast_cmd": "psiblast",
            "foldseek_cmd": "foldseek",
            # Reuse ColabFold's local databases by default.
            # - BLAST DB prefix: ./external/ColabFold/colabfold_db/blast_db
            # - Foldseek DB prefix: ./external/ColabFold/colabfold_db/fs_db
            "db_dir": "./external/ColabFold/colabfold_db",
            "out_dir": "./work/novelty",
            "seq_identity_threshold": 0.3,
            "seq_coverage_threshold": 0.8,
            "tmscore_threshold": 0.5,
        },
        energy={
            "rosetta_score_cmd": "/path/to/rosetta/bin/score_jd2.linuxgccrelease",
            "rosetta_relax_cmd": "/path/to/rosetta/bin/relax.linuxgccrelease",
            "pyrosetta_enabled": False,
        },
    )
    save_config(example, out)
    typer.echo(f"Wrote example config to {out}")


@app.command()
def run_rfdiffusion(config: Path = typer.Option(..., "--config", "-c", help="Config YAML path.")) -> None:
    """
    Run RFdiffusion motif scaffolding for vWF A1 + CDR3 motif.
    """

    cfg = _load_cfg(config)
    designs = rfdiffusion_runner.run_rfdiffusion(cfg)
    typer.echo(f"RFdiffusion generated {len(designs)} designs in {cfg.rfdiffusion.out_dir}")


@app.command()
def run_mpnn(config: Path = typer.Option(..., "--config", "-c", help="Config YAML path.")) -> None:
    """
    Run ProteinMPNN sequence design on RFdiffusion backbones.
    """

    cfg = _load_cfg(config)
    design_pdbs = sorted(cfg.rfdiffusion.out_dir.glob("*.pdb"))
    if not design_pdbs:
        typer.echo(f"No RFdiffusion designs found in {cfg.rfdiffusion.out_dir}")
        raise typer.Exit(code=1)
    out_dirs = proteinmpnn_runner.run_proteinmpnn_on_designs(cfg, design_pdbs)
    typer.echo(f"ProteinMPNN finished; outputs in {cfg.proteinmpnn.out_dir} ({len(out_dirs)} designs).")


@app.command()
def score_designs(
    config: Path = typer.Option(..., "--config", "-c", help="Config YAML path."),
    summary_out: Optional[Path] = typer.Option(
        None,
        "--summary-out",
        help="Optional path for pre-prediction novelty/energy CSV (defaults to work/metrics/designs_preprediction.csv).",
    ),
) -> None:
    """
    Compute sequence/structure novelty and Rosetta energy for each binder sequence
    BEFORE structure prediction.

    This scores:
      - Sequence novelty (PSI-BLAST) on binder-only apo FASTAs.
      - Structure novelty (Foldseek) on binder-only RFdiffusion structures.
      - Rosetta total score on ProteinMPNN sequences threaded onto RFdiffusion
        backbones (one score per candidate_id).

    Results are written to a CSV for manual ranking.
    """

    cfg = _load_cfg(config)
    work_dir = cfg.work_dir
    metrics_root = work_dir / "metrics"
    metrics_root.mkdir(parents=True, exist_ok=True)

    # Ensure ProteinMPNN outputs exist.
    seq_root = cfg.proteinmpnn.out_dir
    if not seq_root.exists():
        typer.echo(f"ProteinMPNN output directory not found: {seq_root}")
        raise typer.Exit(code=1)

    # Prepare apo/complex FASTAs (binder-only sequences).
    fasta_paths = structure_prediction.prepare_fastas_for_prediction(cfg, seq_root)
    typer.echo(f"Prepared {len(fasta_paths)} FASTA files for scoring.")

    apo_dir = cfg.structure_prediction.out_dir / "apo_fastas"
    apo_fastas = sorted(apo_dir.glob("*.fasta"))
    if not apo_fastas:
        typer.echo(f"No apo FASTAs found in {apo_dir}")
        raise typer.Exit(code=1)

    # Precompute structure novelty per RFdiffusion design PDB
    # (backbone-only; same for all sequences on that backbone).
    design_pdbs = sorted(cfg.rfdiffusion.out_dir.glob("*.pdb"))
    struct_novelty_by_design = {}
    for design_pdb in design_pdbs:
        design_id = design_pdb.stem
        struct_novelty_by_design[design_id] = novelty_mod.run_structure_novelty_search(cfg, design_pdb)

    rows = []
    for apo_fasta in apo_fastas:
        stem = apo_fasta.stem  # e.g. design_0_seq1_apo
        candidate_id = stem[:-4] if stem.endswith("_apo") else stem  # design_0_seq1

        # We only support candidate IDs of the form "<design_id>_seq<i>" for now.
        if "_seq" not in candidate_id:
            # Skip legacy or non-standard FASTA names (e.g. raw ProteinMPNN headers).
            continue

        base, seq_idx_str = candidate_id.rsplit("_seq", 1)
        design_id = base
        try:
            seq_index = int(seq_idx_str)
        except ValueError:
            seq_index = None

        # Parse binder sequence from the apo FASTA (single-entry FASTA).
        sequences = fasta_tools.read_fasta(apo_fasta)
        if not sequences:
            continue
        # There should be exactly one entry; take the first.
        binder_seq = next(iter(sequences.values()))

        seq_metrics = novelty_mod.run_sequence_novelty_search(cfg, apo_fasta)

        design_pdb = cfg.rfdiffusion.out_dir / f"{design_id}.pdb"
        if not design_pdb.exists():
            # No matching RFdiffusion backbone; skip this candidate.
            struct_metrics = {}
            total_score = None
        else:
            struct_metrics = struct_novelty_by_design.get(design_id, {})

        # Thread the designed binder sequence onto the RFdiffusion backbone
        # and score that candidate-specific PDB with Rosetta, if configured.
        threaded_pdb = (
            cfg.proteinmpnn.out_dir
            / design_id
            / "threaded_pdbs"
            / f"{candidate_id}_threaded.pdb"
        )
        total_score = None
        if design_pdb.exists():
            try:
                threaded_path = _thread_binder_sequence_onto_design(
                    design_pdb=design_pdb,
                    binder_seq=binder_seq,
                    binder_chain_id=cfg.target.motif_chain_id,
                    out_pdb=threaded_pdb,
                )
                try:
                    total_score = energy_mod.compute_rosetta_energy_cli(cfg, threaded_path)
                except ValueError:
                    # energy.rosetta_score_cmd not set; skip energy
                    total_score = None
            except ValueError:
                # Threading failure (e.g., chain mismatch); skip energy for this candidate.
                total_score = None

        row = {
            "candidate_id": candidate_id,
            "design_id": design_id,
            "seq_index": seq_index,
            # Sequence novelty metrics
            "seqnov_best_hit_id": seq_metrics.get("best_hit_id"),
            "seqnov_best_hit_identity": seq_metrics.get("best_hit_identity"),
            "seqnov_best_hit_coverage": seq_metrics.get("best_hit_coverage"),
            "seqnov_is_novel": seq_metrics.get("is_novel"),
            # Structure novelty (binder-only) metrics
            "structnov_best_hit_id": struct_metrics.get("best_hit_id"),
            "structnov_best_tmscore": struct_metrics.get("best_hit_tmscore"),
            "structnov_best_evalue": struct_metrics.get("best_hit_evalue"),
            "structnov_is_structurally_novel": struct_metrics.get("is_structurally_novel"),
            # Rosetta energies on threaded ProteinMPNN sequence
            "energy_total_score": total_score,
            "energy_relaxed_total_score": None,
        }

        # Optionally run a constrained relax and record the relaxed energy.
        if total_score is not None:
            try:
                relaxed_score = energy_mod.compute_rosetta_relax_energy_cli(cfg, threaded_pdb)
                row["energy_relaxed_total_score"] = relaxed_score
            except ValueError:
                # energy.rosetta_relax_cmd not set; skip relaxed energy
                pass

        rows.append(row)

    df = pd.DataFrame(rows)

    # Rank by (1) lowest energy, (2) sequence novelty, (3) structure novelty.
    sort_cols = []
    ascending = []
    if "energy_total_score" in df.columns:
        sort_cols.append("energy_total_score")
        ascending.append(True)
    if "structnov_is_structurally_novel" in df.columns:
        sort_cols.append("structnov_is_structurally_novel")
        ascending.append(False)
    if "seqnov_is_novel" in df.columns:
        sort_cols.append("seqnov_is_novel")
        ascending.append(False)
    if sort_cols:
        df = df.sort_values(by=sort_cols, ascending=ascending, na_position="last")

    if summary_out is None:
        summary_out = metrics_root / "designs_preprediction.csv"
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(summary_out, index=False)
    typer.echo(f"Wrote pre-prediction novelty/energy summary to {summary_out}")


@app.command()
def run_prediction(config: Path = typer.Option(..., "--config", "-c", help="Config YAML path.")) -> None:
    """
    Prepare FASTAs and run AlphaFold/ColabFold predictions.

    By default this now uses a curated set of Rosetta-relaxed designs under
    `work/colabfold_selected` (typically populated by `select_best_for_colabfold.py`),
    rather than all ProteinMPNN outputs.
    """

    cfg = _load_cfg(config)
    selected_dir = cfg.work_dir / "colabfold_selected"
    if not selected_dir.exists():
        typer.echo(
            f"Selected PDB directory not found: {selected_dir}. "
            "Run `select_best_for_colabfold.py` first or create this directory."
        )
        raise typer.Exit(code=1)

    fasta_paths = structure_prediction.prepare_fastas_from_selected_structures(cfg, selected_dir)
    typer.echo(f"Prepared {len(fasta_paths)} FASTA files for prediction from {selected_dir}.")
    out_dirs = structure_prediction.run_structure_prediction(cfg, fasta_paths)
    typer.echo(f"Completed structure prediction for {len(out_dirs)} FASTAs.")


@app.command()
def run_analysis(config: Path = typer.Option(..., "--config", "-c", help="Config YAML path.")) -> None:
    """
    Compute scRMSD metrics for any candidates that have already been predicted
    and append them to the pre-prediction novelty/energy summary.

    This expects:
      - RFdiffusion designs under cfg.rfdiffusion.out_dir
      - ColabFold predictions under cfg.structure_prediction.out_dir / 'predictions'
      - A pre-prediction summary CSV from `score_designs`.
    """

    cfg = _load_cfg(config)
    work_dir = cfg.work_dir
    metrics_root = work_dir / "metrics"
    metrics_root.mkdir(parents=True, exist_ok=True)

    pre_summary = metrics_root / "designs_preprediction.csv"
    if not pre_summary.exists():
        typer.echo(f"Pre-prediction summary not found: {pre_summary}. Run `score_designs` first.")
        raise typer.Exit(code=1)

    df = pd.read_csv(pre_summary)

    pred_root = cfg.structure_prediction.out_dir / "predictions"
    rmsd_results = []
    af2_results = []

    for _, row in df.iterrows():
        candidate_id = str(row["candidate_id"])
        design_id = str(row["design_id"])

        # Prefer using the Rosetta-relaxed threaded binder structure for RMSD,
        # falling back to the unrelaxed threaded structure, and finally to the
        # raw RFdiffusion backbone if needed.
        design_backbone_pdb = cfg.rfdiffusion.out_dir / f"{design_id}.pdb"
        threaded_pdb = (
            cfg.proteinmpnn.out_dir
            / design_id
            / "threaded_pdbs"
            / f"{candidate_id}_threaded.pdb"
        )
        relaxed_pdb = (
            threaded_pdb.parent / "rosetta_relax" / f"{threaded_pdb.stem}_0001.pdb"
        )

        if relaxed_pdb.exists():
            design_pdb = relaxed_pdb
        elif threaded_pdb.exists():
            design_pdb = threaded_pdb
        else:
            design_pdb = design_backbone_pdb

        if not design_pdb.exists():
            rmsd_results.append({})
            af2_results.append({})
            continue

        # Prefer complex predictions ("<candidate_id>_complex") so the binder is
        # evaluated in the presence of vWF A1. If no complex job exists, skip
        # this candidate instead of falling back to apo.
        pred_dir_complex = pred_root / f"{candidate_id}_complex"
        if not pred_dir_complex.is_dir():
            rmsd_results.append({})
            af2_results.append({})
            continue
        pred_dir = pred_dir_complex

        predicted_candidates = sorted(pred_dir.glob("*.pdb"))
        if not predicted_candidates:
            rmsd_results.append({})
            af2_results.append({})
            continue
        predicted_pdb = predicted_candidates[0]

        # RMSD metrics between RFdiffusion design and AF2 prediction.
        rmsd_metrics = rmsd_mod.compute_scaffold_and_motif_rmsds(
            design_pdb=design_pdb,
            predicted_pdb=predicted_pdb,
            binder_chain_id=cfg.target.motif_chain_id,
            motif_residue_numbers=cfg.target.motif_residue_indices,
        )
        rmsd_results.append(rmsd_metrics)

        # AlphaFold/ColabFold confidence metrics from scores JSON, if available.
        af2_metrics = {}
        score_jsons = sorted(pred_dir.glob("*_scores_*.json"))
        if score_jsons:
            try:
                with score_jsons[0].open("r") as jf:
                    scores = json.load(jf)
                plddt = scores.get("plddt")
                if isinstance(plddt, list) and plddt:
                    # Store simple summary statistics for pLDDT.
                    mean_plddt = sum(plddt) / len(plddt)
                    af2_metrics["mean_plddt"] = float(mean_plddt)
                    af2_metrics["min_plddt"] = float(min(plddt))
                    af2_metrics["max_plddt"] = float(max(plddt))
                # Common global confidence metrics exposed by ColabFold.
                for key in ("ptm", "iptm", "ranking_confidence"):
                    if key in scores:
                        af2_metrics[key] = scores[key]
            except Exception:
                # If anything goes wrong parsing scores, fall back to empty metrics.
                af2_metrics = {}
        af2_results.append(af2_metrics)

    # Merge RMSD metrics into the pre-prediction DataFrame.
    rmsd_df = pd.DataFrame(rmsd_results)
    for col in rmsd_df.columns:
        df[f"rmsd_{col}"] = rmsd_df[col]

    # Merge AlphaFold confidence metrics into the DataFrame.
    af2_df = pd.DataFrame(af2_results)
    for col in af2_df.columns:
        df[f"af2_{col}"] = af2_df[col]

    post_summary = metrics_root / "designs_postprediction.csv"
    df.to_csv(post_summary, index=False)
    typer.echo(f"Wrote post-prediction summary (with scRMSD) to {post_summary}")


@app.command()
def run_all(
    config: Path = typer.Option(..., "--config", "-c", help="Config YAML path."),
    skip_prediction: bool = typer.Option(
        False, help="If set, skip AF2/ColabFold prediction and run only design + analysis."
    ),
) -> None:
    """
    Run the full vWF A1 binder design pipeline.
    """

    cfg = _load_cfg(config)
    cfg.work_dir.mkdir(parents=True, exist_ok=True)

    typer.echo("Running RFdiffusion...")
    design_pdbs = rfdiffusion_runner.run_rfdiffusion(cfg)
    typer.echo(f"RFdiffusion designs: {len(design_pdbs)}")

    typer.echo("Running ProteinMPNN...")
    mpnn_dirs = proteinmpnn_runner.run_proteinmpnn_on_designs(cfg, design_pdbs)
    typer.echo(f"ProteinMPNN designs: {len(mpnn_dirs)}")

    if not skip_prediction:
        typer.echo("Preparing FASTAs and running structure prediction...")
        fasta_paths = structure_prediction.prepare_fastas_for_prediction(cfg, cfg.proteinmpnn.out_dir)
        structure_prediction.run_structure_prediction(cfg, fasta_paths)

    typer.echo("Running analysis...")
    run_analysis(config)


if __name__ == "__main__":
    app()




