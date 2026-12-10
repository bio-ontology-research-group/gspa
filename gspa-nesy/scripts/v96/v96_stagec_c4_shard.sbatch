#!/bin/bash
#SBATCH --job-name=v96_c4_s
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=00:45:00
#SBATCH --exclude=nid00022
#SBATCH --array=0-5
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c4_s_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c4_s_%A_%a.err

set -euo pipefail
SCRIPT_DIR="$1"
SHARD="${SLURM_ARRAY_TASK_ID}"
N_SHARDS=6

SCRIPT="${SCRIPT_DIR}/v96_stagec_c4_domain_chop_60k.py"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"
PY_TMBED="/project/k10018/sw/envs/tmbed/bin/python3.11"
FS_SIF="/project/k10018/sw/images/eq-annot/foldseek.sif"
FSDB_SPROT="/project/k10018/gspa-v3/gspa-v9.6/refs/fsdb_sprot217k/fsdb_sprot217k"
MERIZO_BUNDLE="/project/k10018/gspa-v3/gspa-v9.6/tools/merizo_41d12fb_bundle.tar.gz"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# PDBs and Merizo bundle unpack stay in node-local RAM (/dev/shm -> ZERO small-file Lustre I/O!),
# while Foldseek tmp_fs uses exec-enabled scratch (deleted immediately after each search & on trap)
# because /dev/shm is mounted noexec on Shaheen compute nodes.
WORK_TMP="/dev/shm/v96_c4_s${SHARD}_${SLURM_JOB_ID}"
FS_SCRATCH_BASE="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_c_c4_60k/_fs_tmp_s${SHARD}_${SLURM_JOB_ID}"
mkdir -p "$WORK_TMP/tools_unpack" "$FS_SCRATCH_BASE"
trap 'rm -rf "$WORK_TMP" "$FS_SCRATCH_BASE"' EXIT

echo "=== [Shard ${SHARD}/${N_SHARDS} Phase 1/4] Extract PDBs into /dev/shm ==="
"$PY_PA" -u "$SCRIPT" --phase extract --shard "$SHARD" --n-shards "$N_SHARDS" --work-tmp "$WORK_TMP"

echo "=== [Shard ${SHARD}/${N_SHARDS} Phase 2/4] Unpack Merizo 41d12fb & segment (96w x 2t) ==="
tar -xzf "$MERIZO_BUNDLE" -C "$WORK_TMP/tools_unpack"
/project/k10018/sw/sqsh/with-sqsh "$PY_TMBED" -u "$SCRIPT" \
    --phase merizo --shard "$SHARD" --work-tmp "$WORK_TMP" \
    --merizo-dir "$WORK_TMP/tools_unpack/Merizo" \
    --extra-site "$WORK_TMP/tools_unpack/merizo_venv/lib/python3.11/site-packages" \
    --workers 96 --threads-per-worker 2
rm -rf "$WORK_TMP/tools_unpack"

echo "=== [Shard ${SHARD}/${N_SHARDS} Phase 3/4] Foldseek easy-search (192c) vs refs/fsdb_sprot217k ==="
module load singularity/4.3.2
run_fs() {
    local label="$1"
    local qdir="$2"
    local out_tsv="$3"
    local tmp_fs="$4"
    mkdir -p "$tmp_fs"
    local t0 t1 elapsed
    t0=$(date +%s.%N)
    singularity exec \
        --bind /scratch/project/k10018:/scratch/project/k10018 \
        --bind /project/k10018:/project/k10018 \
        --bind /dev/shm:/dev/shm \
        "$FS_SIF" \
        foldseek easy-search "$qdir" "$FSDB_SPROT" "$out_tsv" "$tmp_fs" \
        --threads 192 -e 1e-3 --max-seqs 300 \
        --format-output query,target,fident,bits,evalue,qcov,tcov -v 1 >&2
    t1=$(date +%s.%N)
    rm -rf "$tmp_fs"
    if [ ! -s "$out_tsv" ]; then
        echo "ERROR: Foldseek [$label] produced empty output $out_tsv!" >&2
        exit 1
    fi
    elapsed=$("$PY_PA" -c "print(round(float('$t1') - float('$t0'), 2))")
    echo "  Foldseek [$label]: ${elapsed}s" >&2
    echo "$elapsed"
}

T_SF=$(run_fs "sprot_full"    "$WORK_TMP/pdbs_full" "$WORK_TMP/sprot_full.tsv" "$FS_SCRATCH_BASE/fs_t1")
T_SD=$(run_fs "sprot_chopped" "$WORK_TMP/pdbs_dom"  "$WORK_TMP/sprot_dom.tsv"  "$FS_SCRATCH_BASE/fs_t2")
rm -rf "$WORK_TMP/pdbs_full" "$WORK_TMP/pdbs_dom" "$FS_SCRATCH_BASE"

cat > "$WORK_TMP/foldseek_timings.json" <<EOF
{
  "sprot_full_sec": ${T_SF},
  "sprot_chopped_sec": ${T_SD}
}
EOF

echo "=== [Shard ${SHARD}/${N_SHARDS} Phase 4/4] Score frozen Pilot 2 EC3 gate + b2 score ==="
"$PY_PA" -u "$SCRIPT" --phase score_shard --shard "$SHARD" --work-tmp "$WORK_TMP"
