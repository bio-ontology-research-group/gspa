#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S4 Step 01 (Label-Free):
Extract all existing Boltz-2 pair structures (9,957 in v81_boltz10k_deep_msa_complexes.parquet
plus 8,000 in v80_boltz2_planetary_new.parquet, plus DCA/fusion tables) and audit the built-in
HARD_DECOY non-interacting negative control pairs (FPR across iptm/complex_iplddt/confidence).
Strictly label-free: inspects NO family functional labels.
"""
from __future__ import annotations

import csv
import hashlib
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
S4_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s4_complex_subunits")
WORK_DIR = S4_DIR / "work"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_tar_index(tar_name: str) -> dict[str, tuple[int, int]]:
    res: dict[str, tuple[int, int]] = {}
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[1] == "f":
                res[ps[0]] = (int(ps[4]), int(ps[2]))
    return res


def extract_member(tar_name: str, member: str, idx: dict[str, tuple[int, int]], dst: Path) -> bool:
    if member not in idx:
        return False
    off, sz = idx[member]
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(ARCHIVE_DIR / tar_name, "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(8 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)
    return True


def main() -> None:
    t0 = time.time()
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    idx_v81 = load_tar_index("gspa-v8.1.tar")
    idx_v80 = load_tar_index("gspa-v8.0.tar")
    idx_v72 = load_tar_index("gspa-v7.2.tar")

    targets = [
        ("gspa-v8.1.tar", idx_v81, "gspa-v8.1/release/v81_boltz10k_deep_msa_complexes.parquet", WORK_DIR / "v81_boltz10k_deep_msa_complexes.parquet"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/release/v80_boltz2_planetary_new.parquet", WORK_DIR / "v80_boltz2_planetary_new.parquet"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/work/orix_prep/v80_boltz_manifest.tsv", WORK_DIR / "v80_boltz_manifest.tsv"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/release/v80_planetary_law2_dca.parquet", WORK_DIR / "v80_planetary_law2_dca.parquet"),
        ("gspa-v7.2.tar", idx_v72, "gspa-v7.2/release/v72_rosetta_stone_twogene.parquet", WORK_DIR / "v72_rosetta_stone_twogene.parquet"),
    ]
    extracted = {}
    for tname, idx, mem, dst in targets:
        ok = extract_member(tname, mem, idx, dst)
        extracted[dst.name] = {"ok": ok, "bytes": dst.stat().st_size if ok else 0, "sha256": sha256_file(dst) if ok else None}

    # Audit v81_boltz10k_deep_msa_complexes.parquet (9,957 pairs) across cohorts & thresholds
    t81 = pq.read_table(WORK_DIR / "v81_boltz10k_deep_msa_complexes.parquet")
    cohorts = t81["cohort"].to_pylist()
    iptm = np.array(t81["iptm"].to_pylist(), dtype=np.float64)
    iplddt = np.array(t81["complex_iplddt"].to_pylist(), dtype=np.float64)
    conf = np.array(t81["confidence"].to_pylist(), dtype=np.float64)
    nmsa = np.array(t81["n_paired_msa"].to_pylist(), dtype=np.int64)
    fam_a = t81["fam_a"].to_pylist()
    fam_b = t81["fam_b"].to_pylist()

    # Canonicalize unordered pairs for downstream join to Arm 1
    canon_a = [a if a < b else b for a, b in zip(fam_a, fam_b)]
    canon_b = [b if a < b else a for a, b in zip(fam_a, fam_b)]
    uniq_pairs_81 = set(zip(canon_a, canon_b))
    uniq_fams_81 = set(fam_a) | set(fam_b)

    cohort_stats = {}
    for c in sorted(set(cohorts)):
        m = np.array([x == c for x in cohorts], dtype=bool)
        n = int(m.sum())
        row = {
            "n": n,
            "iptm_median": round(float(np.median(iptm[m])), 4),
            "iplddt_median": round(float(np.median(iplddt[m])), 4),
            "n_paired_msa_median": int(np.median(nmsa[m])),
            "frac_iptm_ge": {f"{th:.2f}": round(float((iptm[m] >= th).mean()), 4) for th in [0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90]},
            "count_iptm_ge": {f"{th:.2f}": int((iptm[m] >= th).sum()) for th in [0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90]},
            "frac_iptm_ge070_and_iplddt_ge070": round(float(((iptm[m] >= 0.70) & (iplddt[m] >= 0.70)).mean()), 4),
            "frac_iptm_ge080_and_iplddt_ge075": round(float(((iptm[m] >= 0.80) & (iplddt[m] >= 0.75)).mean()), 4),
            "frac_conf_ge080": round(float((conf[m] >= 0.80).mean()), 4),
        }
        cohort_stats[c] = row

    # Write canonicalized v81 Boltz table for Arm 2 & Arm 3 joins
    t81_canon = pa.table({
        "complex_id": t81["complex_id"],
        "cohort": t81["cohort"],
        "is_hard_decoy": pa.array([c == "HARD_DECOY" for c in cohorts], type=pa.bool_()),
        "fam_a": pa.array(canon_a, type=pa.string()),
        "fam_b": pa.array(canon_b, type=pa.string()),
        "raw_fam_a": t81["fam_a"],
        "raw_fam_b": t81["fam_b"],
        "len_a": t81["len_a"],
        "len_b": t81["len_b"],
        "len_rna": t81["len_rna"],
        "n_paired_msa": t81["n_paired_msa"],
        "n_genomes_boltz": t81["n_genomes"],
        "n_phyla_boltz": t81["n_phyla"],
        "jaccard_boltz": t81["jaccard"],
        "iptm": t81["iptm"],
        "ptm": t81["ptm"],
        "confidence": t81["confidence"],
        "complex_plddt": t81["complex_plddt"],
        "complex_iplddt": t81["complex_iplddt"],
    })
    pq.write_table(t81_canon, WORK_DIR / "s4_v81_boltz10k_canonical.parquet", compression="zstd")

    # Audit v80_boltz2_planetary_new + manifest (how many extra pairs beyond v81?)
    v80_info = {}
    if (WORK_DIR / "v80_boltz2_planetary_new.parquet").exists() and (WORK_DIR / "v80_boltz_manifest.tsv").exists():
        t80 = pq.read_table(WORK_DIR / "v80_boltz2_planetary_new.parquet")
        with open(WORK_DIR / "v80_boltz_manifest.tsv") as f:
            man_hdr = f.readline().rstrip("\n").split("\t")
            man_rows = sum(1 for _ in f)
        rnames = t80["run_name"].to_pylist()
        i80 = np.array(t80["iptm"].to_pylist(), dtype=np.float64)
        dec80 = np.array(["decoy" in x.lower() for x in rnames], dtype=bool)
        v80_info = {
            "n_rows": t80.num_rows,
            "manifest_header": man_hdr,
            "manifest_rows": man_rows,
            "n_decoy_rows": int(dec80.sum()),
            "decoy_fpr_iptm_ge070": round(float((i80[dec80] >= 0.70).mean()), 4) if dec80.any() else None,
            "decoy_fpr_iptm_ge080": round(float((i80[dec80] >= 0.80).mean()), 4) if dec80.any() else None,
            "non_decoy_ge070": round(float((i80[~dec80] >= 0.70).mean()), 4) if (~dec80).any() else None,
        }

    audit = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "extracted": extracted,
        "v81_boltz10k": {
            "n_rows": t81.num_rows,
            "n_unique_unordered_pairs": len(uniq_pairs_81),
            "n_unique_families": len(uniq_fams_81),
            "by_cohort": cohort_stats,
        },
        "v80_boltz8k": v80_info,
    }
    with open(WORK_DIR / "s4_01_boltz_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(json.dumps(audit["v81_boltz10k"]["by_cohort"], indent=2), flush=True)
    print(f"DONE s4_01 in {audit['wall_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
