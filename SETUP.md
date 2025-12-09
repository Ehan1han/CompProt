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

## 1. Clone this repo

```bash
git clone <YOUR_REPO_URL> vwf-binder-design
cd vwf-binder-design
```

If you’re working from a local folder (like this course project), you can skip this and just `cd` into it.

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

### 2.2. Install RFdiffusion Python package

Still in `external/RFdiffusion`:

```bash
cd env/SE3Transformer
pip install --no-cache-dir -r requirements.txt
python setup.py install

cd ../..    # back to external/RFdiffusion root
pip install -e .   # installs the rfdiffusion Python package and run_inference.py script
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

ColabFold is used as the structure prediction backend (AlphaFold). We only need the **CLI** `colabfold_batch`.

In `SE3nv`:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design/external/ColabFold

pip install .   # or: pip install -e .
```

Verify:

```bash
which colabfold_batch
```

You should see a path inside the `SE3nv` environment.

The config uses:

```yaml
structure_prediction:
  af2_cmd: colabfold_batch
  use_multimer: true
  out_dir: ./work/prediction
```

ColabFold’s README also documents optional local database setup (`./setup_databases.sh`). For small-scale runs you can rely on its default behavior, which queries the remote MSA server.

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

Build a BLAST protein DB with prefix `external/databases`:

```bash
makeblastdb \
  -in external/databases/uniprot_sprot.fasta \
  -dbtype prot \
  -out external/databases
```

This matches `db_dir: ./external/databases` in the config, and the PSI-BLAST wrapper will call:

```bash
psiblast -db ./external/databases ...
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

Create the Foldseek DB with the same prefix `external/databases`:

```bash
foldseek createdb external/databases/pdbs external/databases
```

The Foldseek wrapper will call:

```bash
foldseek easy-search <design>.pdb ./external/databases ...
```

which now uses this small but functional structure DB.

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

Tool paths are already set to:

- RFdiffusion: `./external/RFdiffusion/scripts/run_inference.py`
- ProteinMPNN: `./external/ProteinMPNN/protein_mpnn_run.py`
- ColabFold: `colabfold_batch`
- PSI-BLAST/Foldseek DB prefix: `./external/databases`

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


