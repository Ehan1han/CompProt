#!/usr/bin/env python
import glob
from pathlib import Path
import shutil

import pandas as pd

ROOT = Path("/home/yhanzhao/CompProt")
# where relaxed Rosetta models live
SCORE_GLOB = ROOT / "work/proteinmpnn" / "design_*" / "threaded_pdbs" / "rosetta_relax" / "rosetta_scores" / "*_threaded_0001_score.sc"
# where to put designs you’ll send to ColabFold
OUT_DIR = ROOT / "work/colabfold_selected"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TOP_N_GLOBAL = 5  # change this as you like

SUMMARY_CSV = ROOT / "work/metrics" / "designs_preprediction.csv"
if not SUMMARY_CSV.is_file():
    raise SystemExit(f"Summary CSV not found: {SUMMARY_CSV}. Run `vwf-design score-designs` first.")

df = pd.read_csv(SUMMARY_CSV)

# Keep only candidates that are novel both in sequence and structure.
novel_df = df[(df["seqnov_is_novel"] == True) & (df["structnov_is_structurally_novel"] == True)]
allowed_candidate_ids = set(novel_df["candidate_id"].astype(str).tolist())


def _candidate_id_from_pdb_name(name: str) -> str:
    """
    Map a PDB file name to its logical candidate_id.

    Examples
    --------
    design_3_seq2_threaded_0001.pdb      -> design_3_seq2
    001__design_3_seq2_threaded_0001.pdb -> design_3_seq2
    """

    base = name.split("__", 1)[1] if "__" in name else name
    stem = Path(base).stem
    if stem.endswith("_0001"):
        stem = stem[:-5]
    if stem.endswith("_threaded"):
        stem = stem[: -len("_threaded")]
    return stem


records = []
for score_path_str in glob.glob(str(SCORE_GLOB)):
    score_path = Path(score_path_str)
    with score_path.open() as fh:
        lines = fh.readlines()
    if len(lines) < 3:
        continue
    # line 3 has the numeric values
    parts = lines[2].split()
    try:
        total_score = float(parts[1])
    except (IndexError, ValueError):
        continue

    # map score file -> corresponding relaxed PDB:
    #   .../rosetta_scores/design_2_seq2_threaded_0001_score.sc
    # -> .../rosetta_relax/design_2_seq2_threaded_0001.pdb
    pdb_name = score_path.name.replace("_score.sc", ".pdb")
    pdb_path = score_path.parent.parent / pdb_name  # go up to rosetta_relax/

    if not pdb_path.is_file():
        continue

    candidate_id = _candidate_id_from_pdb_name(pdb_name)
    if candidate_id not in allowed_candidate_ids:
        # Skip candidates that are not novel in both sequence and structure.
        continue

    records.append((total_score, pdb_path))

# sort by total_score (more negative is better)
records.sort(key=lambda x: x[0])

# keep the best TOP_N_GLOBAL
selected = records[:TOP_N_GLOBAL]

print(f"Found {len(records)} relaxed models passing novelty filters, selecting top {len(selected)} by total_score")
for rank, (score, pdb_path) in enumerate(selected, start=1):
    rel = pdb_path.relative_to(ROOT)
    print(f"{rank:3d}: {score:10.3f}  {rel}")
    # copy to output directory, prefix rank to keep order clear
    out_name = f"{rank:03d}__{pdb_path.name}"
    shutil.copy2(pdb_path, OUT_DIR / out_name)