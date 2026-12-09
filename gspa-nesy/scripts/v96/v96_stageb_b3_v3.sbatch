#!/bin/bash
#SBATCH --job-name=v96_b3_chop
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=02:00:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_chop_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_chop_%j.err

set -euo pipefail
MODE="${1:-smoke}"
TARGETS="${2:-/scratch/project/k10018/gspa-v3/gspa-v9.6/eval/stage_b/targets_b3.tsv}"

SCRIPT="/scratch/project/k10018/gspa-v3/gspa-v9.6/scripts/v96_stageb_b3_domain_chop_v3.py"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"
PY_TMBED="/project/k10018/sw/envs/tmbed/bin/python3.11"
FS_SIF="/project/k10018/sw/images/eq-annot/foldseek.sif"
FSDB_SPROT="/scratch/project/k10018/gspa-v3/gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k"
PDB100_SQSH="/project/k10018/sw/db/proteome-structures-20261205/foldseek/pdb100.sqsh"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

WORK_TMP="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b3_domain_chop/_tmp_job_${SLURM_JOB_ID}"
mkdir -p "$WORK_TMP"
trap 'rm -rf "$WORK_TMP"' EXIT

FS_THREADS=192
if [ "$MODE" = "smoke" ]; then
    FS_THREADS=32
fi

echo "=== [Phase 1/4] Extract full-chain PDBs (mode=$MODE) ==="
"$PY_PA" -u "$SCRIPT" --phase extract --mode "$MODE" --targets "$TARGETS" --work-tmp "$WORK_TMP"

echo "=== [Phase 2/4] Merizo domain segmentation (tmbed Python 3.11 + torch 2.15+cpu) ==="
/project/k10018/sw/sqsh/with-sqsh "$PY_TMBED" -u "$SCRIPT" \
    --phase merizo --mode "$MODE" --work-tmp "$WORK_TMP" --workers 96 --threads-per-worker 2

echo "=== [Phase 3/4] Foldseek easy-search ($FS_THREADS threads) vs fsdb_sprot217k & pdb100.sqsh ==="
module load singularity/4.3.2

run_fs() {
    local label="$1"
    local qdir="$2"
    local tdb="$3"
    local out_tsv="$4"
    local tmp_fs="$5"
    local mount_p100="$6"
    mkdir -p "$tmp_fs"
    local t0 t1 elapsed
    t0=$(date +%s.%N)
    if [ "$mount_p100" = "yes" ]; then
        singularity exec \
            --bind /scratch/project/k10018:/scratch/project/k10018 \
            --bind /project/k10018:/project/k10018 \
            --bind "${PDB100_SQSH}:/pdb100:image-src=/" \
            "$FS_SIF" \
            foldseek easy-search "$qdir" "$tdb" "$out_tsv" "$tmp_fs" \
            --threads "$FS_THREADS" -e 1e-3 --max-seqs 300 \
            --format-output query,target,fident,bits,evalue,qcov,tcov -v 1 >&2
    else
        singularity exec \
            --bind /scratch/project/k10018:/scratch/project/k10018 \
            --bind /project/k10018:/project/k10018 \
            "$FS_SIF" \
            foldseek easy-search "$qdir" "$tdb" "$out_tsv" "$tmp_fs" \
            --threads "$FS_THREADS" -e 1e-3 --max-seqs 300 \
            --format-output query,target,fident,bits,evalue,qcov,tcov -v 1 >&2
    fi
    t1=$(date +%s.%N)
    rm -rf "$tmp_fs"
    elapsed=$("$PY_PA" -c "print(round(float('$t1') - float('$t0'), 2))")
    echo "  Foldseek [$label]: ${elapsed}s" >&2
    echo "$elapsed"
}

T_SF=$(run_fs "sprot_full"    "$WORK_TMP/pdbs_full" "$FSDB_SPROT" "$WORK_TMP/sprot_full.tsv"  "$WORK_TMP/fs_t1" "no")
T_SD=$(run_fs "sprot_chopped" "$WORK_TMP/pdbs_dom"  "$FSDB_SPROT" "$WORK_TMP/sprot_dom.tsv"   "$WORK_TMP/fs_t2" "no")
T_PF=$(run_fs "pdb100_full"   "$WORK_TMP/pdbs_full" "/pdb100/pdb" "$WORK_TMP/pdb100_full.tsv" "$WORK_TMP/fs_t3" "yes")
T_PD=$(run_fs "pdb100_chopped" "$WORK_TMP/pdbs_dom" "/pdb100/pdb" "$WORK_TMP/pdb100_dom.tsv"  "$WORK_TMP/fs_t4" "yes")

# Free PDB directories immediately before scoring
rm -rf "$WORK_TMP/pdbs_full" "$WORK_TMP/pdbs_dom"

cat > "$WORK_TMP/foldseek_timings.json" <<EOF
{
  "sprot_full_sec": ${T_SF},
  "sprot_chopped_sec": ${T_SD},
  "pdb100_full_sec": ${T_PF},
  "pdb100_chopped_sec": ${T_PD}
}
EOF

echo "=== [Phase 4/4] Score frozen Pilot 2 gates + b2 score & write outputs ==="
"$PY_PA" -u "$SCRIPT" --phase score --mode "$MODE" --work-tmp "$WORK_TMP"
