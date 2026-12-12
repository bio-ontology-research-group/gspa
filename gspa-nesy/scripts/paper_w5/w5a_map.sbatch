#!/bin/bash
#SBATCH --job-name=w5a_map
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=03:00:00
#SBATCH --exclude=nid00022
#SBATCH --array=0-15
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5a_map_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5a_map_%A_%a.err
# W5-a step 3: map Fitness Browser proteins (queries) to catalog rep90 representatives (one archived shard per task)
# at >= 90 % identity and >= 80 % coverage of both sequences (plans/paper_w5.md section 3.1).
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
set -euo pipefail
W=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5
DIAMOND=/project/k10018/sw/envs/diamond-2.1.11/bin/diamond
LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $W/code/w5a_shards.tsv)
TAR=$(echo "$LINE" | cut -f1); MEM=$(echo "$LINE" | cut -f2); SIZE=$(echo "$LINE" | cut -f3); OFF=$(echo "$LINE" | cut -f4); KIND=$(echo "$LINE" | cut -f5)
NAME=$(basename "$MEM" | sed 's/\.faa.*//')
T=/dev/shm/w5a_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p $T $W/map
trap 'rm -rf $T' EXIT
echo "task $SLURM_ARRAY_TASK_ID member $MEM size $SIZE offset $OFF start $(date -u +%FT%TZ)"
EXT=faa; [ "$KIND" = gz ] && EXT=faa.gz
dd if="$TAR" of=$T/shard.$EXT bs=16M iflag=skip_bytes,count_bytes skip=$OFF count=$SIZE status=none
[ "$(stat -c %s $T/shard.$EXT)" = "$SIZE" ] || { echo "size mismatch"; exit 2; }
ls -l $T/shard.$EXT
$DIAMOND makedb --in $T/shard.$EXT -d $T/shard -p 192 --quiet
rm -f $T/shard.$EXT
$DIAMOND blastp -q $W/raw/fitness_browser_20261212/aaseqs -d $T/shard -o $T/hits.tsv -p 192 --fast \
  --id 90 --query-cover 80 --subject-cover 80 --max-target-seqs 25 -b 6 -c 1 --tmpdir $T \
  --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp bitscore --quiet
gzip -c $T/hits.tsv > $W/map/hits_${NAME}.tsv.gz
echo "hits $(wc -l < $T/hits.tsv) queries_with_hit $(cut -f1 $T/hits.tsv | sort -u | wc -l) end $(date -u +%FT%TZ)"
