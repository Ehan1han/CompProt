from __future__ import annotations

from pathlib import Path
from typing import Optional

import typer

from vwf_binder_design.analysis import energy as energy_mod
from vwf_binder_design.analysis import novelty as novelty_mod
from vwf_binder_design.analysis import rmsd as rmsd_mod
from vwf_binder_design.config import ProjectConfig, load_config, save_config
from vwf_binder_design.pipeline import proteinmpnn_runner, rfdiffusion_runner, structure_prediction
from vwf_binder_design.reporting.summarize import aggregate_metrics_to_table

app = typer.Typer(help="vWF A1 binder design pipeline CLI.")


def _load_cfg(config_path: Path) -> ProjectConfig:
    return load_config(config_path)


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
            "db_dir": "/path/to/databases",
            "out_dir": "./work/novelty",
            "seq_identity_threshold": 0.3,
            "seq_coverage_threshold": 0.8,
            "tmscore_threshold": 0.5,
        },
        energy={
            "rosetta_score_cmd": "/path/to/rosetta/bin/score_jd2.linuxgccrelease",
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
def run_prediction(config: Path = typer.Option(..., "--config", "-c", help="Config YAML path.")) -> None:
    """
    Prepare FASTAs and run AlphaFold/ColabFold predictions.
    """

    cfg = _load_cfg(config)
    seq_root = cfg.proteinmpnn.out_dir
    if not seq_root.exists():
        typer.echo(f"ProteinMPNN output directory not found: {seq_root}")
        raise typer.Exit(code=1)

    fasta_paths = structure_prediction.prepare_fastas_for_prediction(cfg, seq_root)
    typer.echo(f"Prepared {len(fasta_paths)} FASTA files for prediction.")
    out_dirs = structure_prediction.run_structure_prediction(cfg, fasta_paths)
    typer.echo(f"Completed structure prediction for {len(out_dirs)} FASTAs.")


@app.command()
def run_analysis(config: Path = typer.Option(..., "--config", "-c", help="Config YAML path.")) -> None:
    """
    Run RMSD, novelty, and energy analysis on designs.
    """

    cfg = _load_cfg(config)
    work_dir = cfg.work_dir
    metrics_root = work_dir / "metrics"
    metrics_root.mkdir(parents=True, exist_ok=True)

    # This analysis is schematic; it assumes naming conventions between
    # RFdiffusion, ProteinMPNN, and prediction outputs.
    design_pdbs = sorted(cfg.rfdiffusion.out_dir.glob("*.pdb"))
    for design_pdb in design_pdbs:
        design_id = design_pdb.stem
        design_metrics_dir = metrics_root / design_id
        design_metrics_dir.mkdir(parents=True, exist_ok=True)

        # Locate predicted binder PDB (apo) heuristically: user may adapt pattern.
        pred_dir = cfg.structure_prediction.out_dir / "predictions"
        predicted_candidates = sorted(pred_dir.glob(f"{design_id}*_apo*/*.pdb"))
        if not predicted_candidates:
            # skip if no prediction
            continue
        predicted_pdb = predicted_candidates[0]

        rmsd_metrics = rmsd_mod.compute_scaffold_and_motif_rmsds(
            design_pdb=design_pdb,
            predicted_pdb=predicted_pdb,
            binder_chain_id=cfg.target.motif_chain_id,
            motif_residue_numbers=cfg.target.motif_residue_indices,
        )

        # Save RMSD metrics
        (design_metrics_dir / "rmsd.json").write_text(__import__("json").dumps(rmsd_metrics, indent=2))

        # Sequence novelty: use apo FASTA corresponding to this design if available
        apo_fasta = cfg.structure_prediction.out_dir / "apo_fastas" / f"{design_id}_apo.fasta"
        if apo_fasta.exists():
            seq_novelty = novelty_mod.run_sequence_novelty_search(cfg, apo_fasta)
            (design_metrics_dir / "novelty_seq.json").write_text(
                __import__("json").dumps(seq_novelty, indent=2)
            )

        # Structure novelty: use design PDB or predicted binder PDB
        struct_novelty = novelty_mod.run_structure_novelty_search(cfg, design_pdb)
        (design_metrics_dir / "novelty_struct.json").write_text(
            __import__("json").dumps(struct_novelty, indent=2)
        )

        # Energy: Rosetta CLI if configured
        try:
            total_score = energy_mod.compute_rosetta_energy_cli(cfg, design_pdb)
            energy_metrics = {"total_score": total_score}
            (design_metrics_dir / "energy.json").write_text(
                __import__("json").dumps(energy_metrics, indent=2)
            )
        except ValueError:
            # energy.rosetta_score_cmd not set; skip
            pass

    # Aggregate to CSV
    out_csv = work_dir / "metrics" / "summary.csv"
    aggregate_metrics_to_table(work_dir, out_csv)
    typer.echo(f"Wrote aggregated metrics to {out_csv}")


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




