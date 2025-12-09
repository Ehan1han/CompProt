#!/usr/bin/env bash

# Helper script to clone external tools into this project under ./external.
# NOTE: This script only fetches code; you still need to create conda/envs
# and download large model/database files following each tool's README.

set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXTERNAL_DIR="${PROJECT_ROOT}/external"

mkdir -p "${EXTERNAL_DIR}"
cd "${EXTERNAL_DIR}"

echo "Cloning RFdiffusion into ${EXTERNAL_DIR}/RFdiffusion ..."
if [ ! -d "RFdiffusion" ]; then
  git clone https://github.com/RosettaCommons/RFdiffusion.git
else
  echo "RFdiffusion already exists, skipping clone."
fi

echo "Cloning ProteinMPNN into ${EXTERNAL_DIR}/ProteinMPNN ..."
if [ ! -d "ProteinMPNN" ]; then
  git clone https://github.com/dauparas/ProteinMPNN.git
else
  echo "ProteinMPNN already exists, skipping clone."
fi

echo "Cloning ColabFold into ${EXTERNAL_DIR}/ColabFold ..."
if [ ! -d "ColabFold" ]; then
  git clone https://github.com/sokrypton/ColabFold.git
else
  echo "ColabFold already exists, skipping clone."
fi

cat <<EOF

Repositories have been cloned under:
  ${EXTERNAL_DIR}

Next steps (run manually):

1) RFdiffusion
   cd ${EXTERNAL_DIR}/RFdiffusion
   # Follow their README to create a conda env and download models, e.g.:
   # conda env create -f environment.yml
   # conda activate rf2
   # bash scripts/download_models.sh

2) ProteinMPNN
   cd ${EXTERNAL_DIR}/ProteinMPNN
   # Follow their README to create an environment and install dependencies.

3) ColabFold
   cd ${EXTERNAL_DIR}/ColabFold
   # Follow their README (e.g. colabfold-conda.yml) to create the colabfold env
   # and download AlphaFold/ColabFold weights and MSA databases.

4) BLAST+ / PSI-BLAST and Foldseek
   # Recommended: install via conda in your main environment, e.g.:
   #   conda install -c bioconda -c conda-forge blast foldseek

5) Rosetta
   # Rosetta is distributed via RosettaCommons (not GitHub). Download the
   # archive to ${EXTERNAL_DIR}/rosetta and build or use provided binaries.

After these steps, update configs/example_vwf_cdr3.yaml paths if needed.

EOF



