from pathlib import Path

from vwf_binder_design.config import ProjectConfig, load_config, save_config


def test_config_roundtrip(tmp_path: Path) -> None:
    cfg = ProjectConfig(
        project_name="test_project",
        work_dir=tmp_path / "work",
        target={
            "pdb_path": tmp_path / "7EOW.pdb",
            "target_chain_id": "A",
            "motif_chain_id": "B",
            "motif_residue_indices": [1, 2, 3],
            "target_hotspot_residues": [10, 11],
        },
        rfdiffusion={
            "rf_script_path": "/path/to/rf.py",
            "num_designs": 1,
            "binder_length": 10,
            "extra_args": "",
            "out_dir": tmp_path / "rfdiffusion",
        },
        proteinmpnn={
            "mpnn_script_path": "/path/to/mpnn.py",
            "num_sequences_per_backbone": 2,
            "fix_motif_residues": True,
            "out_dir": tmp_path / "proteinmpnn",
        },
        structure_prediction={
            "af2_cmd": "colabfold_batch",
            "use_multimer": True,
            "out_dir": tmp_path / "prediction",
        },
        novelty={
            "psiblast_cmd": "psiblast",
            "foldseek_cmd": "foldseek",
            "db_dir": tmp_path / "db",
            "out_dir": tmp_path / "novelty",
            "seq_identity_threshold": 0.3,
            "seq_coverage_threshold": 0.8,
            "tmscore_threshold": 0.5,
        },
        energy={
            "rosetta_score_cmd": None,
            "pyrosetta_enabled": False,
        },
    )

    out_yaml = tmp_path / "config.yaml"
    save_config(cfg, out_yaml)
    loaded = load_config(out_yaml)
    assert loaded.project_name == cfg.project_name
    assert loaded.target.target_chain_id == "A"
    assert loaded.novelty.seq_identity_threshold == 0.3




