#!/usr/bin/env bash
set -euo pipefail
# AUGUSTUS must be installed (see requirements.txt)
export AUGUSTUS_CONFIG_PATH="${AUGUSTUS_CONFIG_PATH:-/usr/share/augustus/config}"
pip install -r requirements.txt
python fetch_data.py
python assembly_qc.py
python annotate.py     # resumable; re-run to continue if interrupted
python validate.py
python figures.py
