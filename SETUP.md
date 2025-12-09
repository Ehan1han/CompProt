# vWF Binder Design Pipeline – Setup Guide

This guide walks you through setting up this codebase **from scratch** on a local machine:

- Creating a conda environment
- Installing RFdiffusion, ProteinMPNN, and ColabFold
- Installing PSI-BLAST and Foldseek
- Creating lightweight sequence/structure novelty databases
- Configuring and running the pipeline

The instructions assume macOS or Linux, `conda`, and a CUDA-capable GPU for RFdiffusion/ColabFold.

> All heavy external tools, models, and databases live under `external/` and are **ignored by git** via `.gitignore`, so they won’t be uploaded to GitHub.

---

## 1. Clone this repo and fetch external tools

```bash
git clone <YOUR_REPO_URL> vwf-binder-design
cd vwf-binder-design
```

Then clone RFdiffusion, ProteinMPNN, and ColabFold under `external/` using the provided helper script:

```bash
bash setup_external_tools.sh
```

This will create:

- `external/RFdiffusion/`
- `external/ProteinMPNN/`
- `external/ColabFold/`

These directories (and all models/databases) are **ignored by git** via `.gitignore`.

---

## 2. Create a unified conda environment

We recommend using **a single environment** that contains:

- RFdiffusion and its dependencies (as per their `env/SE3nv.yml`)
- This pipeline’s Python dependencies (`requirements.txt`)
- ProteinMPNN and ColabFold
- BLAST+ and Foldseek

### 2.1. Create RFdiffusion’s SE3nv environment

```bash
cd external/RFdiffusion
conda env create -f env/SE3nv.yml
conda activate SE3nv
```

### 2.2. Install RFdiffusion Python package and models

Still in `external/RFdiffusion`:

1. Install NVIDIA SE(3)-Transformer and RFdiffusion itself:

   ```bash
   cd env/SE3Transformer
   pip install --no-cache-dir -r requirements.txt
   python setup.py install

   cd ../..    # back to external/RFdiffusion root
   pip install -e .   # installs the rfdiffusion Python package and run_inference.py script
   ```

2. Download RFdiffusion model weights **into `external/RFdiffusion/models/`**.

   Recommended: use the helper script:

   ```bash
   bash scripts/download_models.sh
   ```

   Or, equivalently, create a `models/` directory and fetch the checkpoints explicitly (as in the RFdiffusion README):

   ```bash
   mkdir -p models
   cd models

   wget http://files.ipd.uw.edu/pub/RFdiffusion/6f5902ac237024bdd0c176cb93063dc4/Base_ckpt.pt
   wget http://files.ipd.uw.edu/pub/RFdiffusion/e29311f6f1bf1af907f9ef9f44b8328b/Complex_base_ckpt.pt
   wget http://files.ipd.uw.edu/pub/RFdiffusion/60f09a193fb5e5ccdc4980417708dbab/Complex_Fold_base_ckpt.pt
   wget http://files.ipd.uw.edu/pub/RFdiffusion/74f51cfb8b440f50d70878e05361d8f0/InpaintSeq_ckpt.pt
   wget http://files.ipd.uw.edu/pub/RFdiffusion/76d00716416567174cdb7ca96e208296/InpaintSeq_Fold_ckpt.pt
   wget http://files.ipd.uw.edu/pub/RFdiffusion/5532d2e1f3a4738decd58b19d633b3c3/ActiveSite_ckpt.pt
   wget http://files.ipd.uw.edu/pub/RFdiffusion/12fc204edeae5b57713c5ad7dcb97d39/Base_epoch8_ckpt.pt

   # Optional extras:
   wget http://files.ipd.uw.edu/pub/RFdiffusion/f572d396fae9206628714fb2ce00f72e/Complex_beta_ckpt.pt
   wget http://files.ipd.uw.edu/pub/RFdiffusion/1befcb9b28e2f778f53d47f18b7597fa/RF_structure_prediction_weights.pt
   ```

   Then return to the project root when done:

   ```bash
   cd /path/to/vwf-binder-design
   ```

### 2.3. Install this project and its dependencies into SE3nv

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design   # project root

pip install -r requirements.txt
pip install -e .    # installs vwf_binder_design and the `vwf-design` CLI
```

From now on, you can always:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design
```

and run the pipeline.

---

## 3. Install ProteinMPNN

In the same `SE3nv` environment:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design/external/ProteinMPNN

# Install PyTorch (adjust CUDA version as needed; see https://pytorch.org)
conda install pytorch torchvision torchaudio -c pytorch

# If the repo provides extra requirements, install them:
# pip install -r requirements.txt   # only if such a file exists
```

ProteinMPNN’s main runner script is `protein_mpnn_run.py`, and the pretrained weights are already in the repo (`vanilla_model_weights/`, `soluble_model_weights/`, `ca_model_weights/`).

The config in `configs/example_vwf_cdr3.yaml` points to:

```yaml
proteinmpnn:
  mpnn_script_path: ./external/ProteinMPNN/protein_mpnn_run.py
  num_sequences_per_backbone: 8
  fix_motif_residues: true
  out_dir: ./work/proteinmpnn
```

No further path changes are needed.

---

## 4. Install ColabFold (AlphaFold via `colabfold_batch`)

ColabFold is used as the structure prediction backend (AlphaFold). It currently requires **Python ≥ 3.10**, so we install it into a **separate env**, then point the config to that CLI.

### 4.1. Create a dedicated ColabFold env

```bash
conda create -n colabfold-3.10 python=3.10
conda activate colabfold-3.10

cd /path/to/vwf-binder-design/external/ColabFold
pip install .   # or: pip install -e .
```

Verify and note the full path:

```bash
which colabfold_batch
# e.g. /home/you/miniconda3/envs/colabfold-3.10/bin/colabfold_batch
```

### 4.2. Point the config at that CLI

In your YAML (e.g. `configs/my_vwf_cdr3.yaml`), set:

```yaml
structure_prediction:
  af2_cmd: /full/path/to/colabfold_batch  # from `which colabfold_batch`
  use_multimer: true
  out_dir: ./work/prediction
```

You **do not** need to activate `colabfold-3.10` when running the pipeline; the `af2_cmd` path will invoke the correct Python 3.10 env automatically. All pipeline commands should still be run from `SE3nv`.

---

## 5. Install BLAST+ (PSI-BLAST) and Foldseek

In `SE3nv`:

```bash
conda activate SE3nv

conda install -c bioconda -c conda-forge blast foldseek
```

This provides:

- `psiblast` for sequence novelty
- `foldseek` for structure novelty

The config uses:

```yaml
novelty:
  psiblast_cmd: psiblast
  foldseek_cmd: foldseek
  db_dir: ./external/databases
  out_dir: ./work/novelty
```

Next we create light-weight databases under `external/databases`.

---

## 6. Create lightweight novelty databases

All novelty databases live under `external/databases/`, which is **ignored by git**.

### 6.1. PSI-BLAST DB (Swiss‑Prot, compact)

From the project root:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design

mkdir -p external/databases

# Download Swiss-Prot
curl -L "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz" \
  -o external/databases/uniprot_sprot.fasta.gz

gunzip -f external/databases/uniprot_sprot.fasta.gz
```

Build a BLAST protein DB with prefix `external/databases/blast_db`:

```bash
makeblastdb \
  -in external/databases/uniprot_sprot.fasta \
  -dbtype prot \
  -out external/databases/blast_db
```

With this setup and `db_dir: ./external/databases` in the config, the PSI-BLAST wrapper will call a command equivalent to:

```bash
psiblast -db ./external/databases/blast_db ...
```

### 6.2. Foldseek structure DB (small PDB set)

From the project root:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design

mkdir -p external/databases/pdbs
```

Add a few PDBs:

```bash
# Ensure your target PDB is available under data/
mkdir -p data
curl -L "https://files.rcsb.org/download/7EOW.pdb" -o data/7EOW.pdb

cp data/7EOW.pdb external/databases/pdbs/
curl -L "https://files.rcsb.org/download/1CRN.pdb" -o external/databases/pdbs/1CRN.pdb
curl -L "https://files.rcsb.org/download/1UBQ.pdb" -o external/databases/pdbs/1UBQ.pdb
curl -L "https://files.rcsb.org/download/2PTC.pdb" -o external/databases/pdbs/2PTC.pdb
```

Create the Foldseek DB with prefix `external/databases/fs_db` (separate from the BLAST prefix):

```bash
foldseek createdb external/databases/pdbs external/databases/fs_db
```

With this setup and `db_dir: ./external/databases` in the config, the Foldseek wrapper will call a command equivalent to:

```bash
foldseek easy-search <design>.pdb ./external/databases/fs_db ...
```

which uses this small but functional structure database.

---

## 7. (Optional) Rosetta for energy scoring

Rosetta is not distributed via GitHub. To enable Rosetta scoring:

1. Obtain Rosetta+license from RosettaCommons.
2. Unpack it under:

   ```bash
   mkdir -p external/rosetta
   # unpack so that you have:
   # external/rosetta/bin/score_jd2.macosclangrelease
   ```

3. In `configs/example_vwf_cdr3.yaml`:

   ```yaml
   energy:
     rosetta_score_cmd: ./external/rosetta/bin/score_jd2.macosclangrelease
     pyrosetta_enabled: false
   ```

If `rosetta_score_cmd` is `null` or not set, the pipeline will skip Rosetta scoring.

---

## 8. Configure the project

Start by copying the example config:

```bash
cd /path/to/vwf-binder-design
cp configs/example_vwf_cdr3.yaml configs/my_vwf_cdr3.yaml
```

Edit `configs/my_vwf_cdr3.yaml`:

- `project_name`: any string
- `work_dir`: e.g. `./work`
- `target.pdb_path`: set to `./data/7EOW.pdb` (or your own PDB)
- `motif_residue_indices`: residue numbers for the CDR3 motif on chain B
- `target_hotspot_residues`: hotspot patch on vWF A1 chain A

Tool paths are typically set to:

- RFdiffusion: `./external/RFdiffusion/scripts/run_inference.py`
- ProteinMPNN: `./external/ProteinMPNN/protein_mpnn_run.py`
- ColabFold: full path to `colabfold_batch` in the `colabfold-3.10` env (see section 4.2)
- PSI-BLAST/Foldseek DB root: `./external/databases`

---

## 9. Run the pipeline

With `SE3nv` active:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design

vwf-design run-all --config configs/my_vwf_cdr3.yaml
```

Or step-by-step:

```bash
vwf-design run-rfdiffusion --config configs/my_vwf_cdr3.yaml
vwf-design run-mpnn        --config configs/my_vwf_cdr3.yaml
vwf-design run-prediction  --config configs/my_vwf_cdr3.yaml
vwf-design run-analysis    --config configs/my_vwf_cdr3.yaml
```

Results will be written under `work/` (ignored by git), including per-design metrics and a final `work/metrics/summary.csv`.

---

## 10. Uploading to GitHub (without large files)

Large/external content such as:

- `external/` (RFdiffusion, ProteinMPNN, ColabFold, models, databases, Rosetta)
- `work/` (RFdiffusion/MPNN outputs, predictions, metrics)

is **ignored by `.gitignore`** and will not be committed.

To upload the codebase:

```bash
cd /path/to/vwf-binder-design

git init
git add .
git commit -m "Initial commit: vWF binder design pipeline"

git branch -M main
git remote add origin git@github.com:<your-username>/<your-repo>.git
git push -u origin main
```

On another machine, clone the repo and follow this `SETUP.md` to recreate all external tools, models, and databases locally.



