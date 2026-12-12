#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Stream W4 Step 03: Freeze p4_step to /project & Clean Scratch Intermediates.

Runs on Shaheen dtn ONLY AFTER checkpoint.sh paper-p4 passes!
Optionally (--clean-shared) also removes /scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared/
once W1, W3, AND W4 are all frozen on /project!
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import time
from pathlib import Path

import pyarrow.parquet as pq

P4_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p4_step/work")
P4_FROZEN = Path("/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p4_step")
PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")

FROZEN_FILES = [
    "p4_step_predictions.parquet",
    "p4_struct_targets_fold_only.parquet",
    "p4_01_audit.json",
    "p4_audit.json",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--git-sha", required=True)
    ap.add_argument("--checkpoint-verdict", default="paper-p4")
    ap.add_argument("--clean-shared", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    P4_FROZEN.mkdir(parents=True, exist_ok=True)
    files_meta = {}
    for fn in FROZEN_FILES:
        src = P4_WORK / fn
        assert src.exists(), f"Missing file: {src}"
        dst = P4_FROZEN / fn
        shutil.copy2(src, dst)
        sh_s = sha256_file(src)
        sh_d = sha256_file(dst)
        assert sh_s == sh_d, f"SHA mismatch on copy for {fn}"
        files_meta[fn] = {
            "bytes": dst.stat().st_size,
            "rows": pq.read_metadata(dst).num_rows if fn.endswith(".parquet") else None,
            "sha256": sh_d,
        }

    shutil.rmtree(P4_WORK)
    assert not P4_WORK.exists()

    shared_cleaned = False
    if args.clean_shared and PAPER_SHARED.exists():
        shutil.rmtree(PAPER_SHARED)
        shared_cleaned = not PAPER_SHARED.exists()

    frz = {
        "stream": "W4_p4_step",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git_commit": args.git_sha,
        "checkpoint": args.checkpoint_verdict,
        "scratch_work_cleaned": True,
        "shared_cleaned": shared_cleaned,
        "files": files_meta,
    }
    (P4_FROZEN / "FROZEN.json").write_text(json.dumps(frz, indent=2) + "\n")
    print(f"=== DONE W4 FREEZE in {time.time()-t0:.1f}s ===", flush=True)
    print(json.dumps(frz, indent=2), flush=True)


if __name__ == "__main__":
    main()
