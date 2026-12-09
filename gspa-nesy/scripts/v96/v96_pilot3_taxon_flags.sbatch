#!/bin/bash
#SBATCH --job-name=v96_p3_taxon
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=00:30:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_p3_taxon_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_p3_taxon_%j.err

set -euo pipefail
export TMPDIR=/scratch/project/k10018/gspa-v3/gspa-v9.6/work/pilot3_taxon_flags/_tmp_env
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT

/project/k10018/sw/envs/eq-biodt-revision/bin/python -u /scratch/project/k10018/gspa-v3/gspa-v9.6/scripts/v96_pilot3_taxon_flags.py
