#!/bin/bash
#SBATCH --job-name=ctx_s5_02
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=02:00:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s5_02_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s5_02_%j.err
set -euo pipefail

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"

SCRIPT_DIR="${1:?Usage: sbatch ctx_s5_02_cmh_and_replication.sbatch <script_dir>}"
for PY in /project/k10018/sw/envs/gspa-v3/bin/python /project/k10018/sw/envs/jasapage-asm/bin/python /project/k10018/sw/envs/eq-biodt-revision/bin/python; do
    if [ -x "$PY" ] && "$PY" -c "import pyarrow, scipy, numpy" 2>/dev/null; then
        echo "Using Python: $PY"
        exec "$PY" "${SCRIPT_DIR}/ctx_s5_02_cmh_and_replication.py"
    fi
done
echo "ERROR: No Python env with pyarrow+scipy+numpy found!" >&2
exit 1
