#!/bin/bash
#SBATCH --job-name=w5_prep1
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:40:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5_prep1_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5_prep1_%j.err
# W5 prep 1 (before the plan verdict): checksums of downloads, BacDive vocabulary (names only, no outcomes).
set -euo pipefail
W=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5
PY=/project/k10018/sw/envs/eq-biodt-revision/bin/python
cd $W/raw
( sha256sum fitness_browser_20261212/feba.db fitness_browser_20261212/aaseqs > fitness_browser_20261212/SHA256SUMS ) &
( sha256sum bacdive_api_v2_20261212/bacdive_*.jsonl.gz > bacdive_api_v2_20261212/SHA256SUMS ) &
$PY $W/code/w5b_bacdive_vocab.py $W/raw/bacdive_api_v2_20261212 $W/meta
wait
cat fitness_browser_20261212/SHA256SUMS
echo "october receipt feba.db sha256: e033a1b13c37f816d88441bc9a569b0800ad4bb7e4aee1e808d771b643131ddb"
wc -l $W/meta/bacdive_*.tsv
