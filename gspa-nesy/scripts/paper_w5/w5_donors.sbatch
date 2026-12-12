#!/bin/bash
#SBATCH --job-name=w5_donors
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=00:45:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5_donors_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5_donors_%j.err
# W5 step 2: rebuild non-banned donor/own-KO tables with W1's frozen code (output path changed only);
# fam_own_ko_modules_nonbanned.parquet must reproduce W1's sha256 65aaae53...
set -euo pipefail
W=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u $W/code/w5_p_sh01_rebuild_donors.py
sha256sum $W/shared/*.parquet
