from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Optional

from vwf_binder_design.config import ProjectConfig


def compute_rosetta_energy_cli(cfg: ProjectConfig, pdb_path: Path) -> float:
    """
    Call the Rosetta 'score_jd2' (or similar) executable on pdb_path.

    Parameters
    ----------
    cfg:
        Project configuration with `energy.rosetta_score_cmd` set.
    pdb_path:
        PDB file to score.

    Returns
    -------
    float
        Total score extracted from Rosetta scorefile.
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
        "-out:no_nonce",
    ]

    subprocess.run(cmd, check=True)

    total_score: Optional[float] = None
    if scorefile.exists():
        with scorefile.open("r") as f:
            for line in f:
                if line.startswith("SCORE:") and "total_score" in line:
                    fields = line.split()
                    # Typically: SCORE: <score> <other cols...> description
                    try:
                        total_score = float(fields[1])
                    except (IndexError, ValueError):
                        continue

    if total_score is None:
        raise RuntimeError(f"Could not parse total score from {scorefile}")

    return total_score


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




