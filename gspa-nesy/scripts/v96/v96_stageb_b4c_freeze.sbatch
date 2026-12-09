#!/bin/bash
#SBATCH --job-name=v96_b4c_frz
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:10:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_frz_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_frz_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"
PY_TMBED="/project/k10018/sw/envs/tmbed/bin/python3.11"
MERIZO_BUNDLE="/scratch/project/k10018/gspa-v3/gspa-v9.6/tools/merizo_41d12fb_bundle.tar.gz"

WORK_TMP="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b4c_multidom/_tmp_frz_${SLURM_JOB_ID}"
mkdir -p "$WORK_TMP/merizo_src"
trap 'rm -rf "$WORK_TMP"' EXIT

# Extract ONLY Merizo python source (~1 MB) to check exact scipy/truncnorm/distance_matrix call sites
tar -xzf "$MERIZO_BUNDLE" -C "$WORK_TMP/merizo_src" --wildcards 'Merizo/*.py' 'Merizo/*/*.py' 'Merizo/*/*/*.py'

# Run exact same Py3.11 env lookup as job 16550727 to verify factually whether real scipy or shim ran
/project/k10018/sw/sqsh/with-sqsh "$PY_TMBED" - "$WORK_TMP/merizo_src/Merizo" "$WORK_TMP/scipy_audit.json" <<'PYEOF'
import json, os, re, sys
from pathlib import Path

merizo_root = Path(sys.argv[1])
out_json = Path(sys.argv[2])

added = []
for env_name in ("onnx", "eggnog", "jasapage-asm", "mapping"):
    sp = f"/project/k10018/sw/envs/{env_name}/lib/python3.11/site-packages"
    if os.path.isdir(sp):
        sys.path.append(sp)
        added.append(sp)

real_scipy = False
scipy_file = None
try:
    import scipy.spatial, scipy.stats
    real_scipy = True
    scipy_file = getattr(scipy, "__file__", None)
except ImportError as e:
    scipy_file = f"ImportError: {e}"

real_mpl = False
mpl_file = None
try:
    import matplotlib.pyplot
    real_mpl = True
    mpl_file = getattr(matplotlib, "__file__", None)
except ImportError as e:
    mpl_file = f"ImportError: {e}"

hits = []
for p in sorted(merizo_root.rglob("*.py")):
    for i, ln in enumerate(p.read_text(errors="ignore").splitlines(), 1):
        if re.search(r"\b(scipy|truncnorm|distance_matrix|cdist|matplotlib)\b", ln):
            hits.append(f"{p.relative_to(merizo_root)}:{i}: {ln.strip()}")

out_json.write_text(json.dumps({
    "checked_site_packages": added,
    "real_scipy_loaded": real_scipy,
    "scipy_file": scipy_file,
    "real_matplotlib_loaded": real_mpl,
    "matplotlib_file": mpl_file,
    "merizo_source_references": hits,
}, indent=2) + "\n")
PYEOF

"$PY_PA" -u "${SCRIPT_DIR}/v96_stageb_b4c_freeze.py" --scipy-audit-json "$WORK_TMP/scipy_audit.json"
