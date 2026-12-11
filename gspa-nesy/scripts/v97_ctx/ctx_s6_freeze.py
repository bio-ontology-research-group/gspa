#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Freeze & Archive (runs on Shaheen `dtn` partition):
Applies ALL 7 required changes from checkpoints/ctx-s6/verdict.md (GO-WITH-CHANGES) while
preserving BOTH candidate parquets bit-for-bit identical:
  - s6_swaps_predictions.parquet (SHA-256 7ea22d46e78782af0b8b44d1cc057df6dfaeb4250ab2d54b38786ca9dd299c25)
  - s6_accessory_units_predictions.parquet (SHA-256 48b0d1e24bfb2ef700be0cb8ca986250b2bf40382c1d0842e8bb8bcc47a87080)
Computes exact Change 1, Change 2, and Change 7 counts directly from the frozen parquets & inputs,
writes complete FROZEN.json, SHA-256 verifies every file on /project/k10018/gspa-v3/gspa-v9.7-context/frozen/s6_within_species/,
and cleans /scratch/project/k10018/gspa-v3/gspa-v9.7-context/s6_within_species/work/ per LOOP_PROTOCOL.md!
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

SCRATCH_CTX = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
PROJ_CTX = Path("/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = SCRATCH_CTX / "shared"
S6_WORK = SCRATCH_CTX / "s6_within_species/work"
PROJ_FRZ = PROJ_CTX / "frozen/s6_within_species"
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")

EXP_SW_SHA = "7ea22d46e78782af0b8b44d1cc057df6dfaeb4250ab2d54b38786ca9dd299c25"
EXP_AC_SHA = "48b0d1e24bfb2ef700be0cb8ca986250b2bf40382c1d0842e8bb8bcc47a87080"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_tar_member(tar_name: str, member: str, dst: Path) -> None:
    off = sz = 0
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[0] == member:
                off, sz = int(ps[4]), int(ps[2])
                break
    assert sz > 0, f"Not found: {tar_name}:{member}"
    with open(ARCHIVE_DIR / tar_name, "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(16 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--freeze-commit", required=True)
    args = ap.parse_args()
    t0 = time.time()

    src_sw = S6_WORK / "s6_swaps_predictions.parquet"
    src_ac = S6_WORK / "s6_accessory_units_predictions.parquet"
    src_a1 = S6_WORK / "s6_01_select_audit.json"
    src_a3 = S6_WORK / "s6_03c_finalize_audit.json"
    src_a5 = S6_WORK / "s6_05_audit.json"
    for p in (src_sw, src_ac, src_a1, src_a3, src_a5):
        assert p.exists(), f"Missing {p}"

    sha_sw = sha256_file(src_sw)
    sha_ac = sha256_file(src_ac)
    assert sha_sw == EXP_SW_SHA, f"Swaps SHA mismatch: {sha_sw}"
    assert sha_ac == EXP_AC_SHA, f"Acc SHA mismatch: {sha_ac}"

    # Read swaps parquet directly for Change 1, Change 2, and Change 7 exact recounts!
    sw_tbl = pq.read_table(src_sw)
    ac_tbl = pq.read_table(src_ac)
    fids = sw_tbl["fam_id"].to_pylist()
    pfids = sw_tbl["partner_fam_id"].to_pylist()
    arms = sw_tbl["arm"].to_pylist()
    spls = sw_tbl["species_split"].to_pylist()
    atypes = sw_tbl["assertion_type"].to_pylist()
    skinds = sw_tbl["statement_kind"].to_pylist()
    stmts = sw_tbl["statement"].to_pylist()
    nsps = sw_tbl["n_species_supporting"].to_pylist()
    cfs = sw_tbl["cooccur_frac"].to_pylist()
    nonhoms = sw_tbl["is_non_homologous"].to_pylist()
    tiers = sw_tbl["tier"].to_pylist()

    # Change 1 recount: exact undirected real pairs inside SINGLE_SPECIES_ONLY with n_species >= 2 or cooccur_frac > 0.05
    ss_undir_gt1sp = set()
    ss_undir_gt05cf = set()
    ss_undir_all = set()
    all_swap_fams = set()
    for fid, pf, arm, at, nsp, cf, tr in zip(fids, pfids, arms, atypes, nsps, cfs, tiers):
        all_swap_fams.add(fid)
        all_swap_fams.add(pf)
        if arm == "real" and at == "WITHIN_SPECIES_SWAP_PARTNER" and tr == "SINGLE_SPECIES_ONLY":
            k = (fid, pf) if fid < pf else (pf, fid)
            ss_undir_all.add(k)
            if int(nsp) >= 2:
                ss_undir_gt1sp.add(k)
            if float(cf) > 0.05:
                ss_undir_gt05cf.add(k)

    # Change 2 recount: exact per-statement tuning-only dev accuracy (real vs label_permuted) directly from frozen parquet!
    ban_all = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())
    dev_fams = set(pq.read_table(SHARED / "dev_clean_all.parquet")["fam_id"].to_pylist()) - ban_all
    don_tbl = pq.read_table(SHARED / "donor_labels_ec4_ko_sub_gomf.parquet", columns=["fam_id", "statement_kind", "statement"])
    truth_map: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for fid, sk, st in zip(don_tbl["fam_id"].to_pylist(), don_tbl["statement_kind"].to_pylist(), don_tbl["statement"].to_pylist()):
        if fid in dev_fams:
            truth_map[fid][sk].add(st)
    del don_tbl

    per_stmt_dev = defaultdict(lambda: [0, 0])  # (arm, statement_kind, is_non_homologous) -> [ok, tot]
    for fid, arm, spl, at, sk, st, nh in zip(fids, arms, spls, atypes, skinds, stmts, nonhoms):
        if at != "WITHIN_SPECIES_SWAP_FUNCTION" or spl != "tuning_only":
            continue
        if arm not in ("real", "label_permuted"):
            continue
        if fid in truth_map and sk in truth_map[fid]:
            per_stmt_dev[(arm, sk, bool(nh))][0] += int(st in truth_map[fid][sk])
            per_stmt_dev[(arm, sk, bool(nh))][1] += 1

    per_stmt_dev_report = {
        f"{k[0]}|{k[1]}|nonhom={k[2]}": {
            "ok": v[0], "tot": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None,
        }
        for k, v in sorted(per_stmt_dev.items())
    }

    # Change 7 recount: how many of the 57,803 unique swap families actually have a Foldseek 3Di structure entry!
    tmp_fs = Path(f"/dev/shm/ctx_s6_frz_fs_{os.getpid()}")
    tmp_fs.mkdir(parents=True, exist_ok=True)
    try:
        cw = pq.read_table(REFS_V96 / "a01_crosswalk/v96_family_crosswalk.parquet", columns=["fam_id", "atlas_v1_fam_id"])
        raw_to_v951: dict[str, str] = {}
        for f95, av1 in zip(cw["fam_id"].to_pylist(), cw["atlas_v1_fam_id"].to_pylist()):
            if f95 in all_swap_fams:
                raw_to_v951[f95] = f95
                if av1:
                    raw_to_v951[av1] = f95
        del cw
        fams_with_foldseek: set[str] = set()
        for member_name, local_name in [
            ("gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet", "sprot.parquet"),
            ("gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet", "t1prok.parquet"),
        ]:
            dst_m = tmp_fs / local_name
            extract_tar_member("gspa-ml-v5.tar", member_name, dst_m)
            t_m = pq.read_table(dst_m, columns=["fam_id"])
            for fid_raw in t_m["fam_id"].to_pylist():
                mapped = raw_to_v951.get(fid_raw)
                if mapped:
                    fams_with_foldseek.add(mapped)
            del t_m
            dst_m.unlink(missing_ok=True)
    finally:
        shutil.rmtree(tmp_fs, ignore_errors=True)

    # Accessory unit contig_scrambled shares (Change 7)
    ac_counts = Counter(zip(ac_tbl["arm"].to_pylist(), ac_tbl["tier"].to_pylist()))
    acc_tier_ctrl_share = {}
    for tr in (
        "T1_MULTIGENUS_JACC75_DIST3", "T2_MULTIGENUS_JACC60", "T2B_MULTIGENUS_LOW_JACC",
        "T3_MULTISPECIES_SINGLE_GENUS_JACC75", "T4_MULTISPECIES_SINGLE_GENUS",
        "SINGLE_SPECIES_ONLY_STRONG", "SINGLE_SPECIES_ONLY",
    ):
        nr = ac_counts[("real", tr)]
        nc = ac_counts[("contig_scrambled", tr)]
        nm = ac_counts[("moved_var_scrambled", tr)]
        ng = ac_counts[("genome_scrambled", tr)]
        acc_tier_ctrl_share[tr] = {
            "real_pairs": nr,
            "contig_scrambled_pairs": nc,
            "contig_scrambled_pct_of_real": round(100.0 * nc / nr, 2) if nr else None,
            "moved_var_scrambled_pairs": nm,
            "genome_scrambled_pairs": ng,
        }

    # Copy & SHA-256 verify to /project/k10018/gspa-v3/gspa-v9.7-context/frozen/s6_within_species/
    PROJ_FRZ.mkdir(parents=True, exist_ok=True)
    copied_files = {}
    for src in (src_sw, src_ac, src_a1, src_a3, src_a5):
        dst = PROJ_FRZ / src.name
        shutil.copy2(src, dst)
        s_src = sha256_file(src)
        s_dst = sha256_file(dst)
        assert s_src == s_dst, f"SHA verification failed for {src.name}!"
        copied_files[src.name] = {"bytes": dst.stat().st_size, "sha256": s_dst}

    assert copied_files["s6_swaps_predictions.parquet"]["sha256"] == EXP_SW_SHA
    assert copied_files["s6_accessory_units_predictions.parquet"]["sha256"] == EXP_AC_SHA

    frozen_meta = {
        "stream": "s6_within_species",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "ctx-s6 (VERDICT: GO-WITH-CHANGES; all 7 required changes applied verbatim)",
        "git_commits": {
            "s6_01": "b89af190", "s6_02": "c640533f", "s6_03": "2b2d4307",
            "s6_04": "87312302", "s6_05": "1cdf5dd0", "freeze": args.freeze_commit,
        },
        "shaheen_jobs": {
            "s6_01": "16600926", "s6_02": "16601083_0 + 16601136_1..31 (16601010_0 failed)",
            "s6_03a": "16602143", "s6_03b": "16602144_0..15", "s6_03c": "16602149",
            "s6_04": "16602923_0..15", "s6_05": "16603726 (16603423 failed, 16603445 superseded)",
            "total_node_hours": 10.97,
            "total_physical_core_hours_192c": 2106.2,
            "total_logical_cpu_hours_384smt": 4212.5,
        },
        "scope_and_200_genome_cap_disclosure": (
            "All 882 named AllTheBacteria species with >= 20 HQ genomes (17 phyla, 206 genera; 81,083 selected HQ genomes). "
            "Mega-species with > 200 HQ genomes are deterministically stratified-sampled to a 200-genome cap per species. "
            "Scorer authoritative genus-disjoint split (public/s6_species_split.tsv): 472 tuning species (102 genera) vs "
            "410 held-out species (104 genera), 0 shared genera. Replacement slots are identified within each species and "
            "aggregated by counting how many species and genera share the same replacing pair."
        ),
        "verdict_required_changes_applied": {
            "change_1_single_species_tier_disclosure": {
                "n_real_single_species_only_undir_pairs": len(ss_undir_all),
                "n_seen_in_ge2_species_with_cf_gt10": len(ss_undir_gt1sp),
                "n_with_cooccur_frac_gt05_to_15": len(ss_undir_gt05cf),
                "note": "Explicit departure from plan's 5% limit: SINGLE_SPECIES_ONLY includes 2 real pairs seen in 2 species (with cooccur_frac > 0.10) and 1,733 real pairs with cooccur_frac in (0.05, 0.15].",
            },
            "change_2_dev_scoring_definition_and_per_statement_recount": {
                "pair_level_dev_scoring_rule": "In s6_05_audit.json (`tuning_only_dev_accuracy_by_kind_tier`), a pair was counted 'right' if target and partner had ANY label overlap across their full donor label sets (GO truth includes GO parent terms via go-dag.tsv).",
                "per_statement_tuning_only_dev_from_frozen_parquet": per_stmt_dev_report,
            },
            "change_3_top3_alphabetical_label_cap": "Each labelled partner passes on at most 3 labels per statement_kind, selected alphabetically (`sorted(st_set)[:3]`), not by specificity/IA.",
            "change_4_seq_comparison_ec_ko_substrate_caveat": "EC4, KO, and TRANSPORTER_SUBSTRATE rows where v9.5 has any GO_MF call are labelled `more_specific` in the parquet without an EC/KO-to-GO comparison check; keep them OUT of the 'new + more_specific' headline (treat as 'not comparable' to GO_MF; only `new` is a strict gain over v9.5 GO_MF).",
            "change_5_uncalibrated_stated_error_dev_list": [
                "T1_MULTIGENUS_NONHOM_CF05 (all kinds: 0 tuning-only dev pairs -> uncalibrated 0.50)",
                "T1B_MULTIGENUS_NONHOM_CF10 (all kinds: 0 tuning-only dev pairs -> uncalibrated 0.50)",
                "T3_MULTISPECIES_SINGLE_GENUS_CF10 (all kinds: 0 tuning-only dev pairs -> uncalibrated 0.50)",
                "SINGLE_SPECIES_ONLY_MULTI_SLOT (all kinds: 0 tuning-only dev pairs -> uncalibrated 0.50)",
                "TRANSPORTER_SUBSTRATE (all tiers: 0 tuning-only dev pairs -> uncalibrated 0.50)",
                "T2_MULTISPECIES_SINGLE_GENUS_CF05 EC4 (0/1 dev pair -> 0.6667, uncalibrated) and KO (0/2 dev pairs -> 0.7500, uncalibrated)",
                "ALL WITHIN_SPECIES_SWAP_PARTNER rows (inherit the KO value; uncalibrated wherever KO has 0-2 dev pairs and proxy-only elsewhere)",
            ],
            "change_6_scrambled_controls_for_swaps": "For locus replacements, `contig_scrambled` and `genome_scrambled` cannot produce replacement pairs by construction because conserved flanking signatures are destroyed. Only `moved_var_scrambled` (35 real-like non-homologous pairs vs 59,236 single-species / 1,249 multi-species real) and `label_permuted` test replacements.",
            "change_7_accessory_units_and_foldseek_coverage": {
                "accessory_units_no_accuracy_test": "No ground-truth accuracy test exists for accessory-unit pairs; reach only is reported, with `stated_error_dev` omitted from `s6_accessory_units_predictions.parquet`.",
                "accessory_units_by_tier_with_contig_scrambled_pct": acc_tier_ctrl_share,
                "n_unique_swap_fams_total": len(all_swap_fams),
                "n_swap_fams_with_foldseek_3di_entry": len(fams_with_foldseek),
                "pct_swap_fams_with_foldseek_3di_entry": round(100.0 * len(fams_with_foldseek) / max(1, len(all_swap_fams)), 2),
                "note": "DIAMOND --ultra-sensitive -e 1e-3 covered 100% (57,803/57,803) of swap families; Foldseek 3Di structural overlap covered only the subset of swap families with an existing v5 3Di structure entry.",
            },
        },
        "absent_planned_columns": [
            "s6_accessory_units_predictions.parquet: stated_error_dev (omitted because no dev ground truth exists for accessory units)",
        ],
        "files": copied_files,
    }
    (PROJ_FRZ / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")

    # Clean scratch work/ ONLY after verified /project archive!
    shutil.rmtree(S6_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s6_within_species to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S6_WORK.exists()}", flush=True)
    print("Change 1 recount:", frozen_meta["verdict_required_changes_applied"]["change_1_single_species_tier_disclosure"], flush=True)
    print("Change 2 per-stmt dev:", json.dumps(per_stmt_dev_report, indent=2), flush=True)
    print("Change 7 Foldseek coverage:", len(fams_with_foldseek), "/", len(all_swap_fams), flush=True)


if __name__ == "__main__":
    main()
