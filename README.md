# vWF Binder Design Pipeline

This package implements an end-to-end de novo binder design pipeline for the vWF A1 domain using a CDR3-like motif. It orchestrates:

- RFdiffusion for backbone generation / motif scaffolding
- ProteinMPNN for sequence design
- AlphaFold/ColabFold for structure prediction
- PSI-BLAST and Foldseek for sequence / structure novelty
- Rosetta (CLI) or optional PyRosetta for energy scoring

All heavy lifting by these tools is done via external CLIs; this package focuses on clean orchestration, configuration, and analysis.

## Installation

1. Create and activate a conda environment:

```bash
conda env create -f environment.yml
conda activate vwf-binder-design
```

2. Install the package in editable mode:

```bash
pip install -e .
```

For a more complete, production-style setup (including RFdiffusion’s SE3nv environment, ProteinMPNN, ColabFold, PSI-BLAST, Foldseek, and lightweight databases) see `SETUP.md`.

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

1. Initialize an example config:

```bash
vwf-design init-config --out configs/example_vwf_cdr3.yaml
```

2. Edit the config to set paths, motif residues, and hotspot residues.

3. Run the full pipeline:

```bash
vwf-design run-all --config configs/example_vwf_cdr3.yaml
```

Intermediate results and metrics will be written under the `work_dir` specified in the config (e.g. `rfdiffusion/`, `proteinmpnn/`, `prediction/`, `novelty/`, `energy/`, `metrics/`).

## Testing

Run unit tests with:

```bash
pytest
```



