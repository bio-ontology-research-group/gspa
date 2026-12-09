#!/bin/bash
#SBATCH --job-name=v96_4e2_agg
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=00:45:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_4e2_agg_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_4e2_agg_%j.err

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
SCRIPT_DIR="$1"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/v96_stageb_b4e2_aggregate.py" --script-dir "${SCRIPT_DIR}"
