from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import pandas as pd


def _load_json_if_exists(path: Path) -> Dict[str, object]:
    if not path.exists():
        return {}
    with path.open("r") as f:
        return json.load(f)


def aggregate_metrics_to_table(work_dir: Path, out_csv: Path) -> None:
    """
    Scan work_dir for metric JSON snippets for each design,
    merge them into a single pandas DataFrame, and save to out_csv.

    Expected structure (by convention):
        work_dir/
          metrics/
            <design_id>/
              rmsd.json
              novelty_seq.json
              novelty_struct.json
              energy.json
    """

    metrics_root = work_dir / "metrics"
    if not metrics_root.exists():
        raise FileNotFoundError(f"Metrics directory not found: {metrics_root}")

    rows: List[Dict[str, object]] = []
    for design_dir in sorted(metrics_root.glob("*")):
        if not design_dir.is_dir():
            continue
        design_id = design_dir.name

        rmsd = _load_json_if_exists(design_dir / "rmsd.json")
        nov_seq = _load_json_if_exists(design_dir / "novelty_seq.json")
        nov_struct = _load_json_if_exists(design_dir / "novelty_struct.json")
        energy = _load_json_if_exists(design_dir / "energy.json")

        combined: Dict[str, object] = {"design_id": design_id}
        combined.update({f"rmsd_{k}": v for k, v in rmsd.items()})
        combined.update({f"seqnov_{k}": v for k, v in nov_seq.items()})
        combined.update({f"structnov_{k}": v for k, v in nov_struct.items()})
        combined.update({f"energy_{k}": v for k, v in energy.items()})

        rows.append(combined)

    df = pd.DataFrame(rows)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)




