#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
# Route agreement with the switch on (plan M6). Glue around routes_check.py; runs inside the same container as the cells.
set -euo pipefail
O=/scratch/project/k10018/gspa-v3/out/gapfix-regression-v1
FSROOT=/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47
IMAGE=/project/k10018/sw/images/debian-trixie
PY=/project/k10018/sw/envs/gspa-tools/bin/python3.12
JAR=$O/engine/gspa-3.1.0-dev.jar
echo "c0376bdf47c7e3f97905918974298fcd2d90bbf903746394348a53f19783484d  $JAR" | sha256sum -c -
module load singularity
mkdir -p $O/routes/tmp
singularity exec --no-home --no-mount tmp \
  --bind /project/k10018/sw/sqsh/gspa-tools.sqsh:/project/k10018/sw/envs/gspa-tools:image-src=/ \
  --bind /project/k10018/gspa-v3:/data/hohndor/gspa-v3:ro \
  --bind /project/k10018/sw/sqsh/gapsmith-reference-bacteria-v1.sqsh:/data/hohndor/gspa-v3/gapsmith-reference-bacteria-v1/reference:image-src=/ \
  --bind $O:$O \
  --bind /project/k10018/gspa-v3/live-inputs/price-contract-learned-v1:/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1:ro \
  --bind /project/k10018/gspa-v3/live-inputs/price-context-v1:/project/k10018/gspa-v3/live-inputs/price-context-v1:ro \
  --bind $FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro \
  --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin --env LC_ALL=C.UTF-8 --env TMPDIR=$O/routes/tmp \
  $IMAGE $PY $O/code/routes_check.py $JAR $O/routes ${CELLS:-0,1} > $O/routes/routes.log 2>&1
tail -40 $O/routes/routes.log
