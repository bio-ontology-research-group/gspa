#!/bin/bash
#SBATCH --job-name=v96_b4c_probe
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:05:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_probe_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_probe_%j.err

set -euo pipefail
WORK_TMP="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/_tmp_b4c_probe_${SLURM_JOB_ID}"
mkdir -p "$WORK_TMP"
trap 'rm -rf "$WORK_TMP"' EXIT

echo "=== 1. Merizo features.py (atoms required) ==="
tar -xOzf /scratch/project/k10018/gspa-v3/gspa-v9.6/tools/merizo_41d12fb_bundle.tar.gz Merizo/model/utils/features.py | head -n 140

echo "=== 2. Check pdb100.sqsh & afdb.sqsh contents inside foldseek.sif ==="
module load singularity/4.3.2
singularity exec \
  --bind /project/k10018/sw/db/proteome-structures-20261205/foldseek/pdb100.sqsh:/pdb100:image-src=/ \
  --bind /project/k10018/sw/db/proteome-structures-20261205/foldseek/afdb.sqsh:/afdb:image-src=/ \
  /project/k10018/sw/images/eq-annot/foldseek.sif \
  bash -c 'ls -lh /pdb100 /afdb; head -n 5 /pdb100/pdb.lookup /afdb/afdb.lookup 2>/dev/null || true'

echo "=== 3. Check convert2pdb on 1 entry from pdb100 ==="
singularity exec \
  --bind /scratch/project/k10018:/scratch/project/k10018 \
  --bind /project/k10018/sw/db/proteome-structures-20261205/foldseek/pdb100.sqsh:/pdb100:image-src=/ \
  /project/k10018/sw/images/eq-annot/foldseek.sif \
  bash -c "foldseek createsubdb <(head -n 3 /pdb100/pdb.index | cut -f1) /pdb100/pdb $WORK_TMP/sub && foldseek convert2pdb $WORK_TMP/sub $WORK_TMP/sub.pdb && head -n 25 $WORK_TMP/sub.pdb"
