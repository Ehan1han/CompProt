from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Optional

from vwf_binder_design.config import ProjectConfig


def _parse_rosetta_scorefile(scorefile: Path) -> float:
    """
    Extract the first numeric total_score from a Rosetta scorefile.
    """

    total_score: Optional[float] = None
    if scorefile.exists():
        with scorefile.open("r") as f:
            for line in f:
                if not line.startswith("SCORE:"):
                    continue
                fields = line.split()
                if len(fields) < 2:
                    continue
                # Skip the header line: "SCORE: total_score ..."
                if fields[1] == "total_score":
                    continue
                # Data lines: "SCORE: <numeric_total_score> ..."
                try:
                    total_score = float(fields[1])
                    break
                except ValueError:
                    continue

    if total_score is None:
        raise RuntimeError(f"Could not parse total score from {scorefile}")

    return total_score


def compute_rosetta_energy_cli(cfg: ProjectConfig, pdb_path: Path) -> float:
    """
    Call the Rosetta 'score_jd2' (or similar) executable on pdb_path.

    Parameters
    ----------
    cfg:
        Project configuration with `energy.rosetta_score_cmd` set.
    pdb_path:
        PDB file to score.
    """

    if cfg.energy.rosetta_score_cmd is None:
        raise ValueError("energy.rosetta_score_cmd is not set in the config.")

    out_dir = pdb_path.parent / "rosetta_scores"
    out_dir.mkdir(parents=True, exist_ok=True)
    scorefile = out_dir / f"{pdb_path.stem}_score.sc"

    cmd = [
        str(cfg.energy.rosetta_score_cmd),
        "-in:file:s",
        str(pdb_path),
        "-scorefile",
        str(scorefile),
    ]

    subprocess.run(cmd, check=True)
    return _parse_rosetta_scorefile(scorefile)


def compute_rosetta_relax_energy_cli(cfg: ProjectConfig, pdb_path: Path) -> float:
    """
    Run a constrained relax with Rosetta and return the relaxed total score.

    This uses a separate `energy.rosetta_relax_cmd` (typically the `relax`
    executable) and applies coordinate constraints to keep the structure
    close to the input backbone.
    """

    if cfg.energy.rosetta_relax_cmd is None:
        raise ValueError("energy.rosetta_relax_cmd is not set in the config.")

    out_dir = pdb_path.parent / "rosetta_relax"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Relaxed PDBs will be written under out_dir using Rosetta's naming
    # convention (e.g. <tag>_0001.pdb).
    cmd = [
        str(cfg.energy.rosetta_relax_cmd),
        "-in:file:s",
        str(pdb_path),
        "-relax:constrain_relax_to_start_coords",
        "-relax:ramp_constraints",
        "false",
        "-nstruct",
        "1",
        "-out:path:all",
        str(out_dir),
    ]

    subprocess.run(cmd, check=True)

    relaxed_pdb = out_dir / f"{pdb_path.stem}_0001.pdb"
    if not relaxed_pdb.exists():
        raise RuntimeError(f"Relaxed PDB not found at expected path: {relaxed_pdb}")

    # Score the relaxed structure using the standard scoring executable.
    return compute_rosetta_energy_cli(cfg, relaxed_pdb)


def compute_pyrosetta_energy(pdb_path: Path) -> float:
    """
    Compute total energy using PyRosetta, if installed.

    This function intentionally avoids making PyRosetta a hard dependency:
    it imports PyRosetta lazily and raises an informative error if unavailable.
    """

    try:
        import pyrosetta  # type: ignore[import-not-found]
    except ImportError as exc:  # pragma: no cover - depends on user environment
        raise RuntimeError("PyRosetta is not installed in this environment.") from exc

    pyrosetta.init("-mute all")  # type: ignore[attr-defined]
    pose = pyrosetta.pose_from_pdb(str(pdb_path))  # type: ignore[attr-defined]
    scorefxn = pyrosetta.get_fa_scorefxn()  # type: ignore[attr-defined]
    score = scorefxn(pose)
    return float(score)




