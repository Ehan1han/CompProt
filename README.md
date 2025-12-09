# vWF Binder Design Pipeline

This package implements an end-to-end de novo binder design pipeline for the vWF A1 domain using a CDR3-like motif. It orchestrates:

- RFdiffusion for backbone generation / motif scaffolding
- ProteinMPNN for sequence design
- AlphaFold/ColabFold for structure prediction
- PSI-BLAST and Foldseek for sequence / structure novelty
- Rosetta (CLI) or optional PyRosetta for energy scoring

All heavy lifting by these tools is done via external CLIs; this package focuses on clean orchestration, configuration, and analysis.

## Installation

The recommended setup is:

1. Use RFdiffusion’s `SE3nv` conda environment (Python 3.9) and install this package into it.
2. Use a separate `colabfold-3.10` environment for ColabFold, and point the config at its `colabfold_batch` binary.

High-level steps (details in `SETUP.md`):

```bash
# 1) Create RFdiffusion env and install RFdiffusion (see external/RFdiffusion/README.md)
cd external/RFdiffusion
conda env create -f env/SE3nv.yml
conda activate SE3nv
# install SE3Transformer + rfdiffusion package as per README

# 2) Install this pipeline into SE3nv
cd /path/to/vwf-binder-design
pip install -r requirements.txt
pip install -e .

# 3) (Separately) create a Python 3.10 env for ColabFold and install it
conda create -n colabfold-3.10 python=3.10
conda activate colabfold-3.10
cd /path/to/vwf-binder-design/external/ColabFold
pip install .
```

Then set `structure_prediction.af2_cmd` in your YAML config to the full path returned by `which colabfold_batch` in the `colabfold-3.10` env.

For a complete, step-by-step setup (including model downloads and novelty DB creation) see `SETUP.md`.

## External Dependencies (Not Installed by This Package)

You must install and configure the following tools separately and point to them via the YAML config:

- RFdiffusion (Python repo + models)
- ProteinMPNN
- AlphaFold2 or ColabFold CLI (e.g. `colabfold_batch`)
- PSI-BLAST (from BLAST+ suite)
- Foldseek
- Rosetta applications (e.g. `score_jd2`, `relax`) and/or PyRosetta (optional)

Their executable paths and database locations are configured via `configs/*.yaml`.

## Basic Usage

1. Activate the RFdiffusion/SE3nv environment and ensure the package is installed:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design
```

2. Initialize an example config:

```bash
vwf-design init-config --out configs/example_vwf_cdr3.yaml
```

3. Edit the config to set:

- `target.pdb_path`, `motif_residue_indices`, and `target_hotspot_residues`
- `structure_prediction.af2_cmd` to the full path of `colabfold_batch` in the `colabfold-3.10` env
- any other tool paths and thresholds you want to customize

4. Run the full pipeline:

```bash
vwf-design run-all --config configs/example_vwf_cdr3.yaml
```

Intermediate results and metrics will be written under the `work_dir` specified in the config (e.g. `rfdiffusion/`, `proteinmpnn/`, `prediction/`, `novelty/`, `energy/`, `metrics/`).

## Testing

Run unit tests with:

```bash
pytest
```



