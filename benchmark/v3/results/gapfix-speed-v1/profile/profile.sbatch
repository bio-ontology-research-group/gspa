#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=gspa-gapfix-speed-profile
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=03:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
# Profile one dense cell (CLEAN, Price cell 85, GCF_000236665.1) with JFR + GC log, flag on, v1 dev jar.
# MAX_ITER limits the refinement loop for profiling only (output not used).
set -euo pipefail
OUT=${OUT:-/scratch/project/k10018/gspa-v3/out/gapfix-speed-v1/profile}
JAR=${JAR:-/scratch/project/k10018/gspa-v3/out/gapfix-regression-v1/engine/gspa-3.1.0-dev.jar}
MAX_ITER=${MAX_ITER:-2}
TAG=${TAG:-v1-on}
FLAG=${FLAG:---gap-prior-ec-namespace-fix}
HEAP=${HEAP:-96g}
FSROOT=/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47
IMAGE=/project/k10018/sw/images/debian-trixie
CTX_ROOT=/scratch/project/k10018/gspa-v3/out/price-context-v1
G=GCF_000236665.1
D=/data/hohndor/gspa-v3
R=$D/price-production-v1/reference
GS=$D/gapsmith-reference-bacteria-v1/reference
run=$OUT/$TAG-$SLURM_JOB_ID
mkdir -p "$run/tmp"
hostname > "$run/hostname.txt"
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS
module load singularity
launcher=$(readlink -f "$(command -v singularity)")
printf 'genome_id\tclaims_path\tout_path\ttaxon\tessential_profile\toperons_path\tgaps_path\tmax_iter\tenforce_stage2\tenforce_mode\tenable_priors\tgenome_layout_path\torthogroups_path\tcluster_consensus_path\tfba_medium\tfba_gram\n' > "$run/manifest.tsv"
printf '%s\t%s\t%s\tNCBITaxon_640081\tbacteria\t-\t-\t%s\t-\t-\t-\t%s\t-\t-\t-\t-\n' "$G" "$D/price-full-matrix-v2/parts/clean/$G/claims.jsonl" "$run/$G.integrated.tsv" "$MAX_ITER" "$D/price-full-matrix-v2/layout/$G.layout.tsv" >> "$run/manifest.tsv"
"$launcher" exec --no-home --no-mount tmp \
  --bind "/project/k10018/gspa-v3:$D:ro" --bind "$run:$run" --bind "$CTX_ROOT:$CTX_ROOT:ro" \
  --bind "$(dirname "$JAR"):$(dirname "$JAR"):ro" \
  --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro" \
  --bind /usr/bin/time:/usr/bin/time:ro \
  --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin --env LC_ALL=C.UTF-8 --env "TMPDIR=$run/tmp" \
  "$IMAGE" /usr/bin/time -v -o "$run/resources.txt" \
  java -Xmx$HEAP "-Djava.io.tmpdir=$run/tmp" \
  "-XX:StartFlightRecording=filename=$run/rec.jfr,settings=profile,dumponexit=true" \
  "-Xlog:gc*:file=$run/gc.log:time,uptime" \
  -jar "$JAR" integrate --batch-manifest "$run/manifest.tsv" --batch-threads 1 \
  --go-owl $R/go.owl --ec2go $R/ec2go.txt --pathways $R/kegg_pathways.tsv --modules $R/kegg_modules.tsv \
  --reasoner-cache $R/reasoner-cache --batch-stats-out "$run/batch_stats.tsv" \
  --pathway-observations $CTX_ROOT/inputs/observations/$G.json \
  --rlc-suggester --suggestions-out "$run/$G.suggestions.tsv" \
  --reaction-graph $GS/seed_reactions.tsv --reaction-ec-aliases $GS/seed_Enzyme_Class_Reactions_Aliases_unique.tsv \
  $FLAG > "$run/engine.log" 2>&1
rm -f "$run/$G.integrated.tsv"
"$launcher" exec --no-home --bind "$run:$run" --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro" \
  "$IMAGE" /usr/lib/jvm/java-21-openjdk-amd64/bin/jfr print --events jdk.ExecutionSample "$run/rec.jfr" | gzip > "$run/samples.txt.gz" || true
echo done > "$run/done.txt"
