#!/bin/bash
#SBATCH --job-name=v96_b4c_bench
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=00:45:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_bench_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_bench_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
SCRIPT="${SCRIPT_DIR}/v96_stageb_b4c_multidom_bench.py"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"
PY_TMBED="/project/k10018/sw/envs/tmbed/bin/python3.11"
FS_SIF="/project/k10018/sw/images/eq-annot/foldseek.sif"
FSDB_SPROT="/scratch/project/k10018/gspa-v3/gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k"
MERIZO_BUNDLE="/scratch/project/k10018/gspa-v3/gspa-v9.6/tools/merizo_41d12fb_bundle.tar.gz"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

WORK_TMP="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b4c_multidom/_tmp_run_${SLURM_JOB_ID}"
mkdir -p "$WORK_TMP/tools_unpack"
trap 'rm -rf "$WORK_TMP"' EXIT

echo "=== [Phase 1/3] Unpack packed Merizo bundle into job-local TMPDIR & run Merizo (96w x 2t) ==="
tar -xzf "$MERIZO_BUNDLE" -C "$WORK_TMP/tools_unpack"
/project/k10018/sw/sqsh/with-sqsh "$PY_TMBED" -u "$SCRIPT" \
    --phase merizo --work-tmp "$WORK_TMP" \
    --merizo-dir "$WORK_TMP/tools_unpack/Merizo" \
    --extra-site "$WORK_TMP/tools_unpack/merizo_venv/lib/python3.11/site-packages" \
    --workers 96 --threads-per-worker 2

echo "=== [Phase 2/3] Foldseek easy-search (192c, -e 1e-3, --max-seqs 2000) vs fsdb_sprot217k ==="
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
        "$FS_SIF" \
        foldseek easy-search "$qdir" "$FSDB_SPROT" "$out_tsv" "$tmp_fs" \
        --threads 192 -e 1e-3 --max-seqs 2000 \
        --format-output query,target,fident,bits,evalue,qcov,tcov -v 1 >&2
    t1=$(date +%s.%N)
    rm -rf "$tmp_fs"
    elapsed=$("$PY_PA" -c "print(round(float('$t1') - float('$t0'), 2))")
    echo "  Foldseek [$label]: ${elapsed}s" >&2
    echo "$elapsed"
}

T_SF=$(run_fs "sprot_full"    "$WORK_TMP/pdbs_full" "$WORK_TMP/sprot_full.tsv" "$WORK_TMP/fs_t1")
T_SD=$(run_fs "sprot_chopped" "$WORK_TMP/pdbs_dom"  "$WORK_TMP/sprot_dom.tsv"  "$WORK_TMP/fs_t2")

rm -rf "$WORK_TMP/pdbs_full" "$WORK_TMP/pdbs_dom" "$WORK_TMP/tools_unpack"

cat > "$WORK_TMP/foldseek_timings.json" <<EOF
{
  "sprot_full_sec": ${T_SF},
  "sprot_chopped_sec": ${T_SD}
}
EOF

echo "=== [Phase 3/3] Score pre-specified >=30% & >=50% exclusion benchmarks & write parquets ==="
"$PY_PA" -u "$SCRIPT" --phase score --work-tmp "$WORK_TMP"
