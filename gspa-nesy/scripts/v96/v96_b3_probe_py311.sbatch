#!/bin/bash
#SBATCH --job-name=v96_b3_probe
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:05:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_probe_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_probe_%j.err

set -u
echo "=== Testing with-sqsh python versions ==="
/project/k10018/sw/sqsh/with-sqsh bash -c '
for d in /project/k10018/sw/envs/*; do
    if [ -x "$d/bin/python" ]; then
        ver=$("$d/bin/python" --version 2>&1)
        has_torch=$("$d/bin/python" -c "import torch; print(torch.__version__)" 2>/dev/null || echo NO_TORCH)
        echo "$d -> $ver | torch=$has_torch"
    fi
done
echo "=== Testing merizo_venv site-packages with any Python 3.11 ==="
for d in /project/k10018/sw/envs/*; do
    if [ -x "$d/bin/python3.11" ]; then
        echo "TRY $d/bin/python3.11:"
        PYTHONPATH=/scratch/project/k10018/gspa-v3/gspa-v9.6/tools/merizo_venv/lib/python3.11/site-packages \
            "$d/bin/python3.11" -c "import torch, einops, networkx, pyarrow; from rotary_embedding_torch import RotaryEmbedding; print(\"OK\", torch.__version__, pyarrow.__version__)" 2>&1
    fi
done
'
echo "=== Testing module load singularity/4.3.2 foldseek ==="
module load singularity/4.3.2
singularity exec /project/k10018/sw/images/eq-annot/foldseek.sif foldseek version
