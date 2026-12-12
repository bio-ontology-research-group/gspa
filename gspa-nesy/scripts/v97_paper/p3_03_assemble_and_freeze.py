#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Stream W3 Step 03: Assemble Combined Tables (--assemble) & Freeze (--freeze).

--assemble (runs on workq after p3_01 and p3_02):
  Merges 0% reference + all 5 thinning seeds (101..105) into:
    - work/p3_thinning_hidden_preds.parquet
    - work/p3_thinning_catalog_summary.tsv
    - work/p3_thinning_dev_thinned_away.tsv
    - work/p3_pass2_thin50_hidden_preds.parquet
    - work/p3_pass2_thin50_summary.tsv
    - work/p3_audit.json (combining Zero-Drift Gate, thinning means/ranges, 50%-thinning Pass-2 recovery fraction,
      full-label Pass-2 4-arm stats, and 5-fold dev-masked vs naive dev calibration)

--freeze (runs on dtn ONLY AFTER checkpoint.sh paper-p3 passes!):
  Copies all 7 frozen deliverables to /project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder/,
  verifies SHA-256 bit-for-bit, writes FROZEN.json, and removes p3_ladder/work/ scratch intermediates!
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import statistics
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

P3_ROOT = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p3_ladder")
P3_WORK = P3_ROOT / "work"
P3_FROZEN = Path("/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
SEEDS = [101, 102, 103, 104, 105]

FROZEN_FILES = [
    "p3_thinning_hidden_preds.parquet",
    "p3_thinning_catalog_summary.tsv",
    "p3_thinning_dev_thinned_away.tsv",
    "p3_pass2_full_predictions.parquet",
    "p3_pass2_5fold_dev_masked_eval.parquet",
    "p3_pass2_thin50_hidden_preds.parquet",
    "p3_pass2_thin50_summary.tsv",
    "p3_audit.json",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mode_assemble() -> None:
    t0 = time.time()
    print("=== [W3 ASSEMBLE] Merging 0% ref + 5 thinning seeds + Pass-2 full ===", flush=True)
    ref0 = json.loads((P3_WORK / "ref0_gate_and_summary.json").read_text())
    assert ref0["zero_drift_gate_passed"] is True
    p2_audit = json.loads((P3_WORK / "p3_pass2_audit.json").read_text())
    assert p2_audit["pass2_4arm"]["banned_in_supporting_ASSERT0"] == 0

    ban_set = set(pq.read_table(CTX_REFS / "banlist_all_165902.parquet")["fam_id"].to_pylist())

    # 1. Merge thinning hidden predictions (0% + 5 seeds x {50, 75, 90}%)
    thin_tables = [pq.read_table(P3_WORK / "ref0_hidden_preds.parquet")]
    p2_50_tables = []
    seed_summaries = {}
    for s in SEEDS:
        sdir = P3_WORK / f"thin_s{s}"
        thin_tables.append(pq.read_table(sdir / f"hidden_preds_thin_s{s}.parquet"))
        p2_50_tables.append(pq.read_table(sdir / f"hidden_preds_p2_thin50_s{s}.parquet"))
        seed_summaries[s] = json.loads((sdir / f"catalog_summary_s{s}.json").read_text())

    t_thin = pa.concat_tables(thin_tables)
    out_thin_hid = P3_WORK / "p3_thinning_hidden_preds.parquet"
    pq.write_table(t_thin, out_thin_hid, compression="zstd")

    t_p2_50 = pa.concat_tables(p2_50_tables)
    out_p2_50_hid = P3_WORK / "p3_pass2_thin50_hidden_preds.parquet"
    pq.write_table(t_p2_50, out_p2_50_hid, compression="zstd")

    # Assert 0 banned families appear in supporting_neighbor_fams of thinning & p2_thin50 hidden preds!
    for name, tbl in [("thinning", t_thin), ("p2_thin50", t_p2_50)]:
        n_bad = 0
        for sups in tbl["supporting_neighbor_fams"].to_pylist():
            for sf in (sups or ()):
                if sf in ban_set:
                    n_bad += 1
        assert n_bad == 0, f"FATAL LEAK: {n_bad} banned supporting neighbors in {name}!"

    # 2. Write p3_thinning_catalog_summary.tsv & p3_pass2_thin50_summary.tsv & p3_thinning_dev_thinned_away.tsv
    cat_rows = []
    # Include 0% reference
    ref0_by_tier_cat = defaultdict(int)
    ref0_by_tier_all = defaultdict(int)
    for r in ref0["reach_0pct"]:
        n_all = int(r["n_all_incl_hidden"])
        n_cat = int(r["n_catalog_excl_ban"])
        ref0_by_tier_all[r["tier"]] += n_all
        ref0_by_tier_cat[r["tier"]] += n_cat
        cat_rows.append({
            "removed_pct": 0, "seed": 0, "pass_num": 1, "subset": "all",
            "tier": r["tier"], "stratum": r["stratum"],
            "n_all_incl_hidden": n_all, "n_catalog_excl_ban": n_cat,
        })

    dev_rows = []
    for s in SEEDS:
        for r in seed_summaries[s]["reach_records"]:
            cat_rows.append(r)
        for r in seed_summaries[s]["dev_thinned_away_records"]:
            dev_rows.append(r)

    p_cat_tsv = P3_WORK / "p3_thinning_catalog_summary.tsv"
    with open(p_cat_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["removed_pct", "seed", "pass_num", "subset", "tier", "stratum", "n_all_incl_hidden", "n_catalog_excl_ban"], delimiter="\t")
        w.writeheader()
        w.writerows(cat_rows)

    p_dev_tsv = P3_WORK / "p3_thinning_dev_thinned_away.tsv"
    with open(p_dev_tsv, "wt", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "removed_pct", "seed", "pass_num", "subset", "tier", "stratum",
                "dev_thinned_away_n", "dev_thinned_away_right", "dev_thinned_away_acc",
                "dev_thinned_away_ci95", "ctx_dev_thinned_away_n", "ctx_dev_thinned_away_right",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(dev_rows)

    # 3. Compute exact seed-level means/ranges for thinning & 50%-thinning Pass-2 recovery fraction!
    # Aggregate across strata per (removed_pct, seed, pass_num, subset, tier)
    agg = defaultdict(lambda: [0, 0])  # [n_all, n_cat]
    for r in cat_rows:
        key = (int(r["removed_pct"]), int(r["seed"]), int(r["pass_num"]), r["subset"], r["tier"])
        agg[key][0] += int(r["n_all_incl_hidden"])
        agg[key][1] += int(r["n_catalog_excl_ban"])

    thin_summary_agg = {}
    for rem_pct in (0, 50, 75, 90):
        for tier in ("T1_5PLUS_GE50PCT_GE3GEN", "T2_4PLUS_GE35PCT_GE2GEN", "T3_2TO3_GE2GEN"):
            seeds_here = [0] if rem_pct == 0 else SEEDS
            vals_all = [agg[(rem_pct, s, 1, "all", tier)][0] for s in seeds_here]
            vals_cat = [agg[(rem_pct, s, 1, "all", tier)][1] for s in seeds_here]
            base_all = ref0_by_tier_all[tier]
            base_cat = ref0_by_tier_cat[tier]
            thin_summary_agg[f"rem{rem_pct}|{tier}"] = {
                "mean_all_incl_hidden": round(statistics.mean(vals_all), 1),
                "min_all_incl_hidden": min(vals_all),
                "max_all_incl_hidden": max(vals_all),
                "frac_of_full_all": round(statistics.mean(vals_all) / base_all, 4) if base_all else None,
                "mean_catalog_excl_ban": round(statistics.mean(vals_cat), 1),
                "min_catalog_excl_ban": min(vals_cat),
                "max_catalog_excl_ban": max(vals_cat),
                "frac_of_full_catalog": round(statistics.mean(vals_cat) / base_cat, 4) if base_cat else None,
            }

    # 50%-thinning Pass-2 recovery table
    rec_rows = []
    rec_summary = {}
    for tier in ("T1_5PLUS_GE50PCT_GE3GEN", "T2_4PLUS_GE35PCT_GE2GEN", "T1_PLUS_T2"):
        fracs_cat = []
        fracs_all = []
        for s in SEEDS:
            if tier == "T1_PLUS_T2":
                f0_all = ref0_by_tier_all["T1_5PLUS_GE50PCT_GE3GEN"] + ref0_by_tier_all["T2_4PLUS_GE35PCT_GE2GEN"]
                f0_cat = ref0_by_tier_cat["T1_5PLUS_GE50PCT_GE3GEN"] + ref0_by_tier_cat["T2_4PLUS_GE35PCT_GE2GEN"]
                p1_all = agg[(50, s, 1, "all", "T1_5PLUS_GE50PCT_GE3GEN")][0] + agg[(50, s, 1, "all", "T2_4PLUS_GE35PCT_GE2GEN")][0]
                p1_cat = agg[(50, s, 1, "all", "T1_5PLUS_GE50PCT_GE3GEN")][1] + agg[(50, s, 1, "all", "T2_4PLUS_GE35PCT_GE2GEN")][1]
                p2_all = agg[(50, s, 2, "all", "T1_5PLUS_GE50PCT_GE3GEN")][0] + agg[(50, s, 2, "all", "T2_4PLUS_GE35PCT_GE2GEN")][0]
                p2_cat = agg[(50, s, 2, "all", "T1_5PLUS_GE50PCT_GE3GEN")][1] + agg[(50, s, 2, "all", "T2_4PLUS_GE35PCT_GE2GEN")][1]
                p2o_all = agg[(50, s, 2, "pass2_only", "T1_5PLUS_GE50PCT_GE3GEN")][0] + agg[(50, s, 2, "pass2_only", "T2_4PLUS_GE35PCT_GE2GEN")][0]
                p2o_cat = agg[(50, s, 2, "pass2_only", "T1_5PLUS_GE50PCT_GE3GEN")][1] + agg[(50, s, 2, "pass2_only", "T2_4PLUS_GE35PCT_GE2GEN")][1]
            else:
                f0_all = ref0_by_tier_all[tier]
                f0_cat = ref0_by_tier_cat[tier]
                p1_all, p1_cat = agg[(50, s, 1, "all", tier)]
                p2_all, p2_cat = agg[(50, s, 2, "all", tier)]
                p2o_all, p2o_cat = agg[(50, s, 2, "pass2_only", tier)]
            rec_f_all = round((p2_all - p1_all) / max(1, (f0_all - p1_all)), 4)
            rec_f_cat = round((p2_cat - p1_cat) / max(1, (f0_cat - p1_cat)), 4)
            fracs_all.append(rec_f_all)
            fracs_cat.append(rec_f_cat)
            rec_rows.append({
                "tier": tier, "seed": s,
                "full_0pct_all": f0_all, "thin50_p1_all": p1_all, "thin50_p2_all": p2_all, "thin50_p2_only_all": p2o_all,
                "frac_lost_recovered_all": rec_f_all,
                "full_0pct_cat": f0_cat, "thin50_p1_cat": p1_cat, "thin50_p2_cat": p2_cat, "thin50_p2_only_cat": p2o_cat,
                "frac_lost_recovered_cat": rec_f_cat,
            })
        rec_summary[tier] = {
            "mean_frac_lost_recovered_all": round(statistics.mean(fracs_all), 4),
            "range_frac_lost_recovered_all": [min(fracs_all), max(fracs_all)],
            "mean_frac_lost_recovered_cat": round(statistics.mean(fracs_cat), 4),
            "range_frac_lost_recovered_cat": [min(fracs_cat), max(fracs_cat)],
        }

    p_rec_tsv = P3_WORK / "p3_pass2_thin50_summary.tsv"
    with open(p_rec_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rec_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rec_rows)

    # Pooled dev thinned-away accuracy across 5 seeds by (removed_pct, pass_num, subset, tier, stratum)
    dev_pool = defaultdict(lambda: [0, 0])  # [right, n]
    for r in dev_rows:
        k = (int(r["removed_pct"]), int(r["pass_num"]), r["subset"], r["tier"], r["stratum"])
        dev_pool[k][0] += int(r["dev_thinned_away_right"])
        dev_pool[k][1] += int(r["dev_thinned_away_n"])
        ka = (int(r["removed_pct"]), int(r["pass_num"]), r["subset"], r["tier"], "ALL")
        dev_pool[ka][0] += int(r["dev_thinned_away_right"])
        dev_pool[ka][1] += int(r["dev_thinned_away_n"])

    dev_thinned_summary = {
        f"rem{k[0]}|p{k[1]}|{k[2]}|{k[3]}|{k[4]}": {
            "right_5seeds": v[0], "n_5seeds": v[1],
            "acc": round(v[0] / v[1], 4) if v[1] else None,
        }
        for k, v in sorted(dev_pool.items())
        if k[3] in ("T1_5PLUS_GE50PCT_GE3GEN", "T2_4PLUS_GE35PCT_GE2GEN")
    }

    full_audit = {
        "stream": "W3_p3_ladder",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds_assemble": round(time.time() - t0, 2),
        "zero_drift_gate": ref0["metrics"],
        "thinning_reach_summary_5seeds": thin_summary_agg,
        "thin50_pass2_recovery_5seeds": rec_summary,
        "dev_thinned_away_summary_5seeds_DEV_ONLY": dev_thinned_summary,
        "pass2_full_audit": p2_audit,
        "files_ready_for_checkpoint": {
            fn: {
                "bytes": (P3_WORK / fn).stat().st_size,
                "rows": pq.read_metadata(P3_WORK / fn).num_rows if fn.endswith(".parquet") else None,
                "sha256": sha256_file(P3_WORK / fn),
            }
            for fn in FROZEN_FILES if fn != "p3_audit.json"
        },
    }
    with open(P3_WORK / "p3_audit.json", "w") as f:
        json.dump(full_audit, f, indent=2)
    print(f"=== DONE W3 ASSEMBLE in {full_audit['wall_seconds_assemble']}s ===", flush=True)
    print("Thinning summary:", json.dumps(thin_summary_agg, indent=2), flush=True)
    print("Thin50 Pass-2 recovery:", json.dumps(rec_summary, indent=2), flush=True)


def mode_freeze(git_sha: str, checkpoint_verdict: str) -> None:
    t0 = time.time()
    print(f"=== [W3 FREEZE] Archiving p3_ladder to {P3_FROZEN} (git={git_sha}) ===", flush=True)
    P3_FROZEN.mkdir(parents=True, exist_ok=True)
    frozen_meta = {}
    for fn in FROZEN_FILES:
        src = P3_WORK / fn
        assert src.exists(), f"Missing file to freeze: {src}"
        dst = P3_FROZEN / fn
        shutil.copy2(src, dst)
        sh_src = sha256_file(src)
        sh_dst = sha256_file(dst)
        assert sh_src == sh_dst, f"Copy SHA mismatch for {fn}"
        frozen_meta[fn] = {
            "bytes": dst.stat().st_size,
            "rows": pq.read_metadata(dst).num_rows if fn.endswith(".parquet") else None,
            "sha256": sh_dst,
        }

    # Scratch clean-up rule: remove p3_ladder/work/ after sha256 verification on /project!
    shutil.rmtree(P3_WORK)
    assert not P3_WORK.exists()

    frz = {
        "stream": "W3_p3_ladder",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git_commit": git_sha,
        "checkpoint": checkpoint_verdict,
        "scratch_work_cleaned": True,
        "files": frozen_meta,
    }
    (P3_FROZEN / "FROZEN.json").write_text(json.dumps(frz, indent=2) + "\n")
    print(f"=== DONE W3 FREEZE in {time.time()-t0:.1f}s ===", flush=True)
    print(json.dumps(frz, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--git-sha", default="")
    ap.add_argument("--checkpoint-verdict", default="paper-p3")
    args = ap.parse_args()
    if args.freeze:
        mode_freeze(args.git_sha, args.checkpoint_verdict)
    else:
        mode_assemble()


if __name__ == "__main__":
    main()
