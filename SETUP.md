# vWF Binder Design Pipeline – Setup Guide

This guide walks you through setting up this codebase **from scratch** on a local machine:

- Creating a conda environment
- Installing RFdiffusion, ProteinMPNN, and ColabFold
- Installing PSI-BLAST for sequence novelty
- Reusing ColabFold's local databases for sequence/structure novelty (via BLAST + Foldseek)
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
- BLAST+ (for sequence novelty via PSI-BLAST)
- Foldseek (for automated structure novelty)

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

   Recommended: use the helper script (it expects a download directory argument):

   ```bash
   mkdir -p models
   bash scripts/download_models.sh models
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

Your config’s `proteinmpnn` block should point to that script, for example:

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

ColabFold is used as the structure prediction backend (AlphaFold). It currently requires **Python ≥ 3.10**, so we install it into a **separate env**, then point the config to that CLI and a local MMseqs2 database for MSA generation.

### 4.1. Create a dedicated ColabFold env

```bash
conda create -n colabfold-3.10 python=3.10
conda activate colabfold-3.10
pip install "colabfold[alphafold]"

cd /path/to/vwf-binder-design/external/ColabFold
pip install .   # or: pip install -e .
```

Verify and note the full path:

```bash
which colabfold_batch
# e.g. /home/you/miniconda3/envs/colabfold-3.10/bin/colabfold_batch
```

### 4.2. Set up a local ColabFold MSA and template database

We strongly recommend using **local MSA mode** (no remote MMseqs2 server). From the project root:

```bash
cd external/ColabFold
mkdir -p colabfold_db

conda activate colabfold-3.10
MMSEQS_NO_INDEX=1 ./setup_databases.sh ./colabfold_db
```

This downloads and prepares the MMseqs2 / template databases under:

```text
external/ColabFold/colabfold_db
```

These files are ignored by git.

### 4.3. Point the config at the ColabFold CLI and local MSA DB

In your YAML (e.g. `configs/my_vwf_cdr3.yaml`), set:

```yaml
structure_prediction:
  af2_cmd: /full/path/to/colabfold_batch      # from `which colabfold_batch`
  use_multimer: true
  out_dir: ./work/prediction
  # MSA settings:
  # - remote: use ColabFold's default online MMseqs2 server.
  # - local_db: use a local MMseqs2 database via --database-path (no internet).
  # - single_sequence: run without an MSA.
  msa_mode: local_db
  msa_db_dir: ./external/ColabFold/colabfold_db
```

With this configuration, the pipeline will call:

```bash
colabfold_batch --database-path ./external/ColabFold/colabfold_db <fasta> <out_dir>
```

and **will not** contact the public MSA server.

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
  db_dir: ./external/ColabFold/colabfold_db
  out_dir: ./work/novelty
```

Next we reuse ColabFold's local databases to build BLAST and Foldseek DBs.

---

## 6. Create novelty databases from ColabFold caches

All novelty databases now live under `external/ColabFold/colabfold_db/`, reusing what `setup_databases.sh` already downloaded.

### 6.1. PSI-BLAST DB (from ColabFold's PDB100 sequences)

From the project root:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design

# Decompress the PDB100 sequence FASTA shipped with ColabFold
gunzip -c external/ColabFold/colabfold_db/pdb100_230517.fasta.gz \
  > external/ColabFold/colabfold_db/pdb100_230517.fasta

# Build a BLAST protein DB with prefix external/ColabFold/colabfold_db/blast_db
makeblastdb \
  -in external/ColabFold/colabfold_db/pdb100_230517.fasta \
  -dbtype prot \
  -out external/ColabFold/colabfold_db/blast_db
```

With this setup and `db_dir: ./external/ColabFold/colabfold_db` in the config, the PSI-BLAST wrapper will call a command equivalent to:

```bash
psiblast -db ./external/ColabFold/colabfold_db/blast_db ...
```

### 6.2. Foldseek structure DB (PDB database)

Foldseek does **not** use the `pdb100_230517.fasta.gz` file directly. Instead, you should
download and set up a Foldseek PDB database into the same directory that the pipeline uses
for novelty (the `db_dir`).

From the project root:

```bash
conda activate SE3nv    # or any env with `foldseek` installed
cd /path/to/vwf-binder-design

# Download and build the PDB Foldseek DB into external/ColabFold/colabfold_db/fs_db*
foldseek databases PDB \
  external/ColabFold/colabfold_db/fs_db \
  external/ColabFold/colabfold_db/tmp_fs
```

This will create a non-empty Foldseek database with prefix
`external/ColabFold/colabfold_db/fs_db` that matches what the novelty code expects.


With this setup and `db_dir: ./external/ColabFold/colabfold_db` in the config, the Foldseek wrapper will call a command equivalent to:

```bash
foldseek easy-search <design>.pdb ./external/ColabFold/colabfold_db/fs_db ...
```

so both sequence and structure novelty are computed **entirely from local caches**.

---

## 7. (Optional) Rosetta for energy scoring

Rosetta is not distributed via GitHub. To enable Rosetta scoring:

1. **Obtain Rosetta + license from RosettaCommons** and download the **Rosetta 3.15 source bundle**, e.g.  
   `rosetta_source_3.15_bundle.tar.bz2`.

2. **Build the `score_jd2` and `relax` executables** (from your home directory):

   ```bash
   cd /home/you
   tar xjf rosetta_source_3.15_bundle.tar.bz2

   cd rosetta_source_3.15_bundle/main/source
   ./scons.py -j8 mode=release bin score_jd2 relax
   ```

   After this, you should have something like:

   ```text
   /home/you/rosetta_source_3.15_bundle/main/source/bin/score_jd2.linuxgccrelease
   /home/you/rosetta_source_3.15_bundle/main/source/bin/relax.linuxgccrelease
   ```

3. **Expose Rosetta under `external/rosetta` so the pipeline can find it** (from the project root):

   ```bash
   cd /path/to/vwf-binder-design

   mkdir -p external/rosetta/bin
   ln -s /home/you/rosetta_source_3.15_bundle/main/source/bin/score_jd2.linuxgccrelease \
         external/rosetta/bin/score_jd2.linuxgccrelease
   ln -s /home/you/rosetta_source_3.15_bundle/main/source/bin/relax.linuxgccrelease \
         external/rosetta/bin/relax.linuxgccrelease
   ```

4. **Point the config to these binaries** (in `configs/my_vwf_cdr3.yaml`):

   ```yaml
   energy:
     rosetta_score_cmd: ./external/rosetta/bin/score_jd2.linuxgccrelease
     rosetta_relax_cmd: ./external/rosetta/bin/relax.linuxgccrelease
     pyrosetta_enabled: false
   ```

If `rosetta_score_cmd` is `null` or not set, the pipeline will skip Rosetta scoring.  
If `rosetta_relax_cmd` is `null` or not set, the pipeline will compute only the pre‑relax energy and skip the constrained‑relax energy.

---

## 8. Configure the project

The main config file is `configs/my_vwf_cdr3.yaml`. Edit it to match your system:

- `project_name`: any string
- `work_dir`: e.g. `./work`
- `target.pdb_path`: set to `./data/7EOW.pdb` (or your own PDB)
- `motif_residue_indices`: residue numbers for the CDR3 motif on chain B
- `target_hotspot_residues`: hotspot patch on vWF A1 chain A

Tool paths are typically set to:

- RFdiffusion: `./external/RFdiffusion/scripts/run_inference.py`
- ProteinMPNN: `./external/ProteinMPNN/protein_mpnn_run.py`
- ColabFold:
  - `af2_cmd`: full path to `colabfold_batch` in the `colabfold-3.10` env (see section 4.1)
  - `msa_mode`: `local_db`
  - `msa_db_dir`: `./external/ColabFold/colabfold_db` (see section 4.2)
- PSI-BLAST/Foldseek DB root for novelty: `./external/ColabFold/colabfold_db`

---

## 9. Run the pipeline

With `SE3nv` active:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design
```

### 9.1 Recommended workflow (manual top‑k selection)

**Step 1 – Generate backbones and sequences**

```bash
vwf-design run-rfdiffusion --config configs/my_vwf_cdr3.yaml
vwf-design run-mpnn        --config configs/my_vwf_cdr3.yaml

```

This produces:

- RFdiffusion backbones in `work/rfdiffusion/*.pdb`
- ProteinMPNN sequences in `work/proteinmpnn/*/seqs/*.fa`

**Step 2 – Score novelty and energy (binder‑only)**

```bash
vwf-design score-designs --config configs/my_vwf_cdr3.yaml
```

This computes, for each binder candidate (`design_X_seqY`):

- **Sequence novelty** (PSI‑BLAST) on binder‑only apo FASTAs  
- **Structure novelty** (Foldseek) on binder‑only RFdiffusion binders  
- **Rosetta total score** on RFdiffusion backbones  

and writes a ranked table to:

```text
work/metrics/designs_preprediction.csv
```

Open this CSV, review the scores, and **hand‑pick the top‑k `candidate_id` rows** you want to send to structure prediction.

**Step 3 – Run structure prediction only on chosen candidates**

By default, `vwf-design run-prediction` will run ColabFold on all FASTAs in:

- `work/prediction/apo_fastas/*.fasta`
- `work/prediction/complex_fastas/*.fasta`

To restrict to your chosen `candidate_id`s:

- Keep only the corresponding apo/complex FASTAs for those candidates in these folders (you can move or delete the others).
- Then run:

```bash
vwf-design run-prediction --config configs/my_vwf_cdr3.yaml
```

This writes ColabFold predictions under:

```text
work/prediction/predictions/<candidate_id>_apo/
```

**Step 4 – Compute scRMSD and append to summary**

After predictions finish:

```bash
vwf-design run-analysis --config configs/my_vwf_cdr3.yaml
```

This:

- Reads `work/metrics/designs_preprediction.csv`
- For any `candidate_id` that has an apo prediction, computes:
  - scaffold backbone scRMSD (binder scaffold only)
  - motif backbone scRMSD
  - motif all‑atom scRMSD
- Appends these as `rmsd_*` columns and writes:

```text
work/metrics/designs_postprediction.csv
```

You can use this final CSV to prioritize designs, combining **novelty, energy, and scRMSD**.

### 9.2 One‑shot pipeline (all designs through prediction)

If you prefer to run everything for all designs without manual top‑k selection:

```bash
conda activate SE3nv
cd /path/to/vwf-binder-design

vwf-design run-all --config configs/my_vwf_cdr3.yaml
```

This will:

1. Run RFdiffusion
2. Run ProteinMPNN
3. Score all designs (`score-designs`)
4. Run ColabFold prediction for all candidates
5. Compute scRMSD and write both summaries:
   - `work/metrics/designs_preprediction.csv`
   - `work/metrics/designs_postprediction.csv`

Results are written under `work/` (ignored by git).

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
