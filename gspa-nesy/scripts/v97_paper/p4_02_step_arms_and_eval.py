#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Stream W4 Step 02: Pathway x Structure -> Step (Arms A, B, C + 3 Controls + 2 Baselines).

Runs strictly on the zero-leak (<30% id, 165,902-banlist) W4 target universe built by p4_01:
  - Arm A (arm_A_unique_ec3): |C(M, EC3)| == 1 (unique enzyme KO in called module M matching fold-only EC3).
  - Arm B (arm_B_ranked_ec4): |C(M, EC3)| >= 1 ranked by best non-banned <30%-id 4-digit structure hit bit-score
    (top 5, flagging has_4digit_struct_tiebreak cleanly so unique / tie-broken / unranked are separated).
  - Arm C (arm_C_from_A, arm_C_from_B): subset of Arm A / Arm B where module M lacks candidate KO K in >= 50% of
    the target's GTDB lineages (self-excluding! target's own KO NEVER contaminates Arm C; 0 banned donors; n_lineages >= 2 & n_genera >= 2).
  - 3 Controls through the exact same code:
      1. ctrl_perm_ec3_same_ec1_{A,B,C_from_A}: permute struct_ec3 across targets within the same EC1 digit.
      2. ctrl_perm_module_{A,B,C_from_A}: permute called module_id across targets within the same pathway_tier_group.
      3. ctrl_random_module_step: uniformly random enzyme KO of called module M.
  - 2 Baselines on the exact same target families:
      1. baseline_struct_ec4_alone: rebuilt zero-leak v9.6 fold_only_hi300 4-digit EC call (with exact v9.6 tiers).
      2. baseline_pathway_alone: enzyme KOs of called module M in deterministic uniform random order (top 5).

Fits per-stratum stated_error_dev (exact KO) and stated_error_ec4_dev (lenient 4-digit EC) strictly on dev_train,
verifies on dev_val, and emits full per-stratum dev audit (honest whether positive or negative!).

Pre-registered plan: /mnt/data2/leechuck/tmp/gspa-v96-coord/plans/paper_p4.md
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import random
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
ATLAS_REFS = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs")
P4_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p4_step/work")
DUCKDB = "/project/k10018/sw/bin/duckdb"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
EC_BRACKET_RE = re.compile(r"\[EC:([^\]]+)\]")
KO_RE = re.compile(r"^K\d{5}$")
MOD_RE = re.compile(r"^M\d{5}$")


def wilson_ci(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 0.0]
    z = 1.959963984540054
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    hw = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return [round(max(0.0, ctr - hw), 4), round(min(1.0, ctr + hw), 4)]


def det_hash(s: str) -> int:
    return int.from_bytes(hashlib.blake2b(s.encode("utf-8"), digest_size=8).digest(), "little")


def parse_ec_tokens(raw: str) -> tuple[set[str], set[str]]:
    ec3s, ec4s = set(), set()
    if not raw:
        return ec3s, ec4s
    for tok in re.split(r"[;,\s]+", raw.strip()):
        tok = tok.replace("EC:", "").replace("ec:", "").strip()
        if not tok:
            continue
        m4 = EC4_RE.match(tok)
        if m4:
            ec4s.add(tok)
            ec3s.add(f"{m4.group(1)}.{m4.group(2)}.{m4.group(3)}.-")
        else:
            m3 = EC3_RE.match(tok)
            if m3:
                ec3s.add(f"{m3.group(1)}.{m3.group(2)}.{m3.group(3)}.-")
    return ec3s, ec4s


def load_kegg_module_step_maps() -> dict:
    ko_to_ec3: dict[str, set[str]] = defaultdict(set)
    ko_to_ec4: dict[str, set[str]] = defaultdict(set)
    ec4_to_kos: dict[str, set[str]] = defaultdict(set)

    with open(CTX_REFS / "refs_ctx/ko_ec.tsv") as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                if KO_RE.match(ko):
                    e3, e4 = parse_ec_tokens(ps[1].replace("ec:", "").strip())
                    ko_to_ec3[ko] |= e3
                    ko_to_ec4[ko] |= e4
    with open(ATLAS_REFS / "kegg_list_ko.tsv") as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                if KO_RE.match(ko):
                    for m in EC_BRACKET_RE.finditer(ps[1]):
                        e3, e4 = parse_ec_tokens(m.group(1))
                        ko_to_ec3[ko] |= e3
                        ko_to_ec4[ko] |= e4
    for ko, e4s in ko_to_ec4.items():
        for e4 in e4s:
            ec4_to_kos[e4].add(ko)

    # Module -> KOs, Module x EC3 -> sorted KOs, Module -> sorted enzyme KOs (any EC)
    mod_to_all_kos: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "kegg_link_ko_module.tsv") as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                md = ps[1].replace("md:", "").strip()
                if KO_RE.match(ko) and MOD_RE.match(md):
                    mod_to_all_kos[md].add(ko)

    mod_ec3_to_kos: dict[tuple[str, str], list[str]] = {}
    mod_to_enzyme_kos: dict[str, list[str]] = {}
    for md, kos in mod_to_all_kos.items():
        enz = sorted(k for k in kos if ko_to_ec3.get(k))
        if enz:
            mod_to_enzyme_kos[md] = enz
        by_ec3: dict[str, set[str]] = defaultdict(set)
        for k in enz:
            for e3 in ko_to_ec3[k]:
                by_ec3[e3].add(k)
        for e3, ks in by_ec3.items():
            mod_ec3_to_kos[(md, e3)] = sorted(ks)

    return {
        "ko_to_ec3": ko_to_ec3,
        "ko_to_ec4": ko_to_ec4,
        "ec4_to_kos": ec4_to_kos,
        "mod_ec3_to_kos": mod_ec3_to_kos,
        "mod_to_enzyme_kos": mod_to_enzyme_kos,
    }


def compute_arm_c_missing_step(
    pair_keys: set[tuple[int, str]],
    shm_dir: Path,
    ddb_tmp: Path,
) -> dict[tuple[int, str], tuple[float, int, int]]:
    """Self-excluding, zero-banned-leak Arm C lineage-gap check via DuckDB.

    For each (target_fam_int, candidate_ko), computes:
      frac_missing = 1.0 - (n_lineages_where_another_nonbanned_fam_has_ko / n_lineages_obs)
    Returns {(fam_int, ko): (frac_missing, n_lin_obs, n_lin_present_other)}.
    """
    t0 = time.time()
    p_pairs = shm_dir / "armc_query_pairs.tsv"
    with open(p_pairs, "wt") as f:
        f.write("fam_int\tko_id\n")
        for fi, ko in sorted(pair_keys):
            f.write(f"{fi}\t{ko}\n")
    p_out = shm_dir / "armc_results.parquet"
    p_chk = shm_dir / "armc_check.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE q_pairs AS SELECT fam_int::INTEGER AS fam_int, ko_id FROM read_csv('{p_pairs}', delim='\t', header=true);
CREATE TEMP TABLE q_fams AS SELECT DISTINCT fam_int FROM q_pairs;
CREATE TEMP TABLE q_kos AS SELECT DISTINCT ko_id FROM q_pairs;
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');

-- Non-banned KO donors restricted strictly to candidate KOs (0 banned leaks asserted!)
CREATE TEMP TABLE clean_ko_donors AS
SELECT d.fam_int, d.statement AS ko_id
FROM read_parquet('{PAPER_SHARED}/donor_labels_ko_ec.parquet') d
INNER JOIN q_kos qk ON d.statement = qk.ko_id
LEFT JOIN ban_all bn ON d.fam_id = bn.fam_id
WHERE d.statement_kind = 'KO' AND bn.fam_id IS NULL;

COPY (
    SELECT COUNT(*)::BIGINT AS banned_ko_donors_ASSERT0
    FROM clean_ko_donors c
    INNER JOIN read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet') v ON c.fam_int = v.fam_int
    INNER JOIN ban_all bn ON v.fam_id = bn.fam_id
) TO '{p_chk}' (HEADER true, DELIMITER '\t');

-- Exact self-excluding lineage presence for every relevant KO:
-- (ko_id, lineage_idx, n_fams_with_ko, sole_fam_int)
CREATE TEMP TABLE ko_lin_pres AS
SELECT
    d.ko_id,
    lp.lineage_idx,
    COUNT(DISTINCT d.fam_int)::INTEGER AS n_fams_with_ko,
    MIN(d.fam_int)::INTEGER AS sole_fam_int
FROM read_parquet('{PAPER_SHARED}/fam_lineage_presence_all.parquet') lp
INNER JOIN clean_ko_donors d ON lp.fam_int = d.fam_int
GROUP BY 1, 2;

-- Target family lineages
CREATE TEMP TABLE tg_lin AS
SELECT lp.fam_int, lp.lineage_idx
FROM read_parquet('{PAPER_SHARED}/fam_lineage_presence_all.parquet') lp
INNER JOIN q_fams qf ON lp.fam_int = qf.fam_int;

COPY (
    SELECT
        qp.fam_int,
        qp.ko_id,
        COUNT(*)::INTEGER AS n_lin_obs,
        COUNT(*) FILTER (
            WHERE kl.n_fams_with_ko >= 2 OR (kl.n_fams_with_ko = 1 AND kl.sole_fam_int != qp.fam_int)
        )::INTEGER AS n_lin_present_other
    FROM q_pairs qp
    INNER JOIN tg_lin tl ON qp.fam_int = tl.fam_int
    LEFT JOIN ko_lin_pres kl ON qp.ko_id = kl.ko_id AND tl.lineage_idx = kl.lineage_idx
    GROUP BY 1, 2
) TO '{p_out}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
    n_bad = int(next(csv.DictReader(open(p_chk), delimiter="\t"))["banned_ko_donors_ASSERT0"])
    assert n_bad == 0, f"FATAL LEAK in Arm C KO donors: {n_bad}"

    tbl = pq.read_table(p_out)
    res: dict[tuple[int, str], tuple[float, int, int]] = {}
    for fi, ko, n_obs, n_pres in zip(
        tbl["fam_int"].to_pylist(), tbl["ko_id"].to_pylist(),
        tbl["n_lin_obs"].to_pylist(), tbl["n_lin_present_other"].to_pylist(),
    ):
        frac_miss = round(1.0 - (n_pres / n_obs), 4) if n_obs > 0 else 0.0
        res[(int(fi), str(ko))] = (frac_miss, int(n_obs), int(n_pres))
    print(f"  Computed Arm C missing-step lineage check for {len(res):,} (fam, KO) pairs in {time.time()-t0:.1f}s", flush=True)
    return res


def choose_ec4_for_ko(ko: str, target_ec3: str, ko_to_ec4: dict[str, set[str]], fam_ec4_hits: dict[str, tuple[float, int]]) -> tuple[str | None, float, int]:
    """Return (best_ec4_str_with_EC_prefix_or_None, max_bits_for_ko, n_hits_for_ko)."""
    ec3_pref = target_ec3[:-1]  # '1.2.3.'
    matching_e4s = sorted(e4 for e4 in ko_to_ec4.get(ko, ()) if e4.startswith(ec3_pref))
    if not matching_e4s:
        return None, 0.0, 0
    best_bits = 0.0
    best_nh = 0
    best_e4 = matching_e4s[0]
    for e4 in matching_e4s:
        b, nh = fam_ec4_hits.get(e4, (0.0, 0))
        if (b, nh) > (best_bits, best_nh):
            best_bits, best_nh, best_e4 = b, nh, e4
    return f"EC:{best_e4}", best_bits, best_nh


def main() -> None:
    t0 = time.time()
    shm_dir = Path(f"/dev/shm/p4_arms_{os.getpid()}")
    ddb_tmp = shm_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        print("=== [W4 02 1/5] Loading W4 fold-only targets, EC4 hits, baselines, & official KEGG step maps ===", flush=True)
        kegg = load_kegg_module_step_maps()
        ko_to_ec4 = kegg["ko_to_ec4"]
        ec4_to_kos = kegg["ec4_to_kos"]
        mod_ec3_to_kos = kegg["mod_ec3_to_kos"]
        mod_to_enzyme_kos = kegg["mod_to_enzyme_kos"]

        t_wt = pq.read_table(P4_WORK / "p4_struct_targets_fold_only.parquet")
        targets = t_wt.to_pylist()
        target_fints = {int(r["fam_int"]) for r in targets}

        # Load fam_lineage_stats for W4 targets (exact n_lineages, n_genera)
        lin_stats: dict[int, tuple[int, int]] = {}
        pf_ls = pq.ParquetFile(CTX_REFS / "fam_lineage_stats.parquet")
        for batch in pf_ls.iter_batches(batch_size=500_000, columns=["fam_int", "n_lineages", "n_genera"]):
            for fi, nl, ng in zip(batch["fam_int"].to_pylist(), batch["n_lineages"].to_pylist(), batch["n_genera"].to_pylist()):
                if fi in target_fints:
                    lin_stats[int(fi)] = (int(nl), int(ng))

        # Load per-family EC4 candidate structure hits
        fam_ec4_hits: dict[str, dict[str, tuple[float, int]]] = defaultdict(dict)
        t_c4 = pq.read_table(P4_WORK / "p4_struct_ec4_candidate_hits.parquet", columns=["fam_id", "ec4", "max_bits_ec4", "n_hits_ec4"])
        for fid, e4, b, nh in zip(t_c4["fam_id"].to_pylist(), t_c4["ec4"].to_pylist(), t_c4["max_bits_ec4"].to_pylist(), t_c4["n_hits_ec4"].to_pylist()):
            fam_ec4_hits[fid][e4] = (float(b), int(nh))
        del t_c4

        # Load rebuilt zero-leak fold_only_hi300 EC4 baseline
        base_ec4_map: dict[str, dict] = {}
        for r in pq.read_table(P4_WORK / "p4_baseline_struct_ec4_hi300.parquet").to_pylist():
            base_ec4_map[r["fam_id"]] = r

        print(f"  Loaded {len(targets):,} W4 fold-only targets, {len(base_ec4_map):,} hi300 EC4 baseline calls ({time.time()-t0:.1f}s)", flush=True)

        # Build deterministic permutations for Controls 1 & 2!
        # Control 1: permute struct_ec3 across targets sharing the same struct_ec1
        by_ec1: dict[str, list[int]] = defaultdict(list)
        for idx, r in enumerate(targets):
            by_ec1[r["struct_ec1"]].append(idx)
        perm_ec3: list[str] = [r["struct_ec3"] for r in targets]
        rng1 = random.Random(2026121211)
        for ec1, idxs in sorted(by_ec1.items()):
            vals = [targets[i]["struct_ec3"] for i in idxs]
            rng1.shuffle(vals)
            for i, v in zip(idxs, vals):
                perm_ec3[i] = v

        # Control 2: permute module_id across targets within the same pathway_tier_group
        by_ptg: dict[str, list[int]] = defaultdict(list)
        for idx, r in enumerate(targets):
            by_ptg[r["pathway_tier_group"]].append(idx)
        perm_mod: list[str] = [r["module_id"] for r in targets]
        rng2 = random.Random(2026121213)
        for ptg, idxs in sorted(by_ptg.items()):
            vals = [targets[i]["module_id"] for i in idxs]
            rng2.shuffle(vals)
            for i, v in zip(idxs, vals):
                perm_mod[i] = v

        # Helper to emit Arm A & Arm B candidate rows given (target_row, use_mod, use_ec3, arm_prefix)
        def generate_ab_rows(arm_prefix: str, use_perm_ec3: bool, use_perm_mod: bool) -> list[dict]:
            rows: list[dict] = []
            for idx, r in enumerate(targets):
                fid = r["fam_id"]
                fi = int(r["fam_int"])
                md = perm_mod[idx] if use_perm_mod else r["module_id"]
                ec3 = perm_ec3[idx] if use_perm_ec3 else r["struct_ec3"]
                cands = mod_ec3_to_kos.get((md, ec3), [])
                if not cands:
                    continue
                n_cand = len(cands)
                f_hits = fam_ec4_hits.get(fid, {})
                scored_cands = []
                for ko in cands:
                    ce4, b4, nh4 = choose_ec4_for_ko(ko, ec3, ko_to_ec4, f_hits)
                    scored_cands.append((b4, nh4, -det_hash(f"{fid}|{ko}|p4b"), ko, ce4))
                scored_cands.sort(reverse=True)
                has_tiebreak = (n_cand >= 2 and scored_cands[0][0] > 0.0 and scored_cands[0][0] > scored_cands[1][0])

                nl_fam, ng_fam = lin_stats.get(fi, (1, 1))
                b_rec = base_ec4_map.get(fid)
                has_b = b_rec is not None
                b_tier = b_rec["baseline_ec4_tier"] if has_b else None
                b_ec4 = b_rec["baseline_ec4"] if has_b else None

                sup_short = "sprot" if r["struct_supplier_type"] == "reviewed_sprot" else "t1prok"
                ptg = r["pathway_tier_group"]

                # Arm A (unique EC3 match in module)
                if n_cand == 1:
                    _, _, _, ko0, ce4_0 = scored_cands[0]
                    rows.append({
                        "fam_int": fi, "fam_id": fid, "stratum": r["stratum"],
                        "arm": f"{arm_prefix}_A" if arm_prefix != "real" else "arm_A_unique_ec3",
                        "pathway_tier": r["pathway_tier"], "pathway_tier_group": ptg,
                        "module_id": md, "struct_ec3": ec3,
                        "struct_supplier_type": r["struct_supplier_type"],
                        "struct_best_fident": float(r["struct_best_fident"]),
                        "struct_score_b2": float(r["struct_score_b2"]),
                        "n_candidates_in_ec3": 1, "has_4digit_struct_tiebreak": False,
                        "called_ko": ko0, "called_ec4": ce4_0, "rank": 1,
                        "tier": f"{ptg}|{sup_short}|unique_ec3",
                        "n_lineages_fam": nl_fam, "n_genera_fam": ng_fam,
                        "has_baseline_ec4": has_b, "baseline_ec4_tier": b_tier, "baseline_ec4": b_ec4,
                    })

                # Arm B (all |C| >= 1, ranked top 5)
                b_sub = "unique_ec3" if n_cand == 1 else ("multi_ec4_tiebreak" if has_tiebreak else "multi_unranked")
                for rk, (b4, _nh4, _dh, ko_k, ce4_k) in enumerate(scored_cands[:5], start=1):
                    rows.append({
                        "fam_int": fi, "fam_id": fid, "stratum": r["stratum"],
                        "arm": f"{arm_prefix}_B" if arm_prefix != "real" else "arm_B_ranked_ec4",
                        "pathway_tier": r["pathway_tier"], "pathway_tier_group": ptg,
                        "module_id": md, "struct_ec3": ec3,
                        "struct_supplier_type": r["struct_supplier_type"],
                        "struct_best_fident": float(r["struct_best_fident"]),
                        "struct_score_b2": float(r["struct_score_b2"]),
                        "n_candidates_in_ec3": n_cand, "has_4digit_struct_tiebreak": has_tiebreak,
                        "called_ko": ko_k, "called_ec4": ce4_k, "rank": rk,
                        "tier": f"{ptg}|{sup_short}|{b_sub}",
                        "n_lineages_fam": nl_fam, "n_genera_fam": ng_fam,
                        "has_baseline_ec4": has_b, "baseline_ec4_tier": b_tier, "baseline_ec4": b_ec4,
                    })
            return rows

        print("=== [W4 02 2/5] Generating Arm A/B, 3 Controls, & 2 Baselines ===", flush=True)
        rows_real_ab = generate_ab_rows("real", False, False)
        rows_ctrl_ec3 = generate_ab_rows("ctrl_perm_ec3_same_ec1", True, False)
        rows_ctrl_mod = generate_ab_rows("ctrl_perm_module", False, True)

        # Control 3 + Baseline 2 (pathway alone / random enzyme step of module M)
        rows_rand_step: list[dict] = []
        rows_base_pw: list[dict] = []
        rows_base_ec4: list[dict] = []

        for r in targets:
            fid = r["fam_id"]
            fi = int(r["fam_int"])
            md = r["module_id"]
            ec3 = r["struct_ec3"]
            nl_fam, ng_fam = lin_stats.get(fi, (1, 1))
            b_rec = base_ec4_map.get(fid)
            has_b = b_rec is not None
            b_tier = b_rec["baseline_ec4_tier"] if has_b else None
            b_ec4 = b_rec["baseline_ec4"] if has_b else None
            ptg = r["pathway_tier_group"]

            enz_kos = mod_to_enzyme_kos.get(md, [])
            if enz_kos:
                ord_kos = sorted(enz_kos, key=lambda k: det_hash(f"{fid}|{md}|{k}|2026121217"))
                k0 = ord_kos[0]
                e4s0 = sorted(ko_to_ec4.get(k0, ()))
                rows_rand_step.append({
                    "fam_int": fi, "fam_id": fid, "stratum": r["stratum"],
                    "arm": "ctrl_random_module_step",
                    "pathway_tier": r["pathway_tier"], "pathway_tier_group": ptg,
                    "module_id": md, "struct_ec3": ec3,
                    "struct_supplier_type": r["struct_supplier_type"],
                    "struct_best_fident": float(r["struct_best_fident"]),
                    "struct_score_b2": float(r["struct_score_b2"]),
                    "n_candidates_in_ec3": len(enz_kos), "has_4digit_struct_tiebreak": False,
                    "called_ko": k0, "called_ec4": f"EC:{e4s0[0]}" if e4s0 else None, "rank": 1,
                    "tier": f"{ptg}|random_step",
                    "n_lineages_fam": nl_fam, "n_genera_fam": ng_fam,
                    "has_baseline_ec4": has_b, "baseline_ec4_tier": b_tier, "baseline_ec4": b_ec4,
                })
                for rk, kk in enumerate(ord_kos[:5], start=1):
                    e4sk = sorted(ko_to_ec4.get(kk, ()))
                    rows_base_pw.append({
                        "fam_int": fi, "fam_id": fid, "stratum": r["stratum"],
                        "arm": "baseline_pathway_alone",
                        "pathway_tier": r["pathway_tier"], "pathway_tier_group": ptg,
                        "module_id": md, "struct_ec3": ec3,
                        "struct_supplier_type": r["struct_supplier_type"],
                        "struct_best_fident": float(r["struct_best_fident"]),
                        "struct_score_b2": float(r["struct_score_b2"]),
                        "n_candidates_in_ec3": len(enz_kos), "has_4digit_struct_tiebreak": False,
                        "called_ko": kk, "called_ec4": f"EC:{e4sk[0]}" if e4sk else None, "rank": rk,
                        "tier": f"{ptg}|pathway_alone",
                        "n_lineages_fam": nl_fam, "n_genera_fam": ng_fam,
                        "has_baseline_ec4": has_b, "baseline_ec4_tier": b_tier, "baseline_ec4": b_ec4,
                    })

            if has_b:
                raw_e4 = b_ec4.replace("EC:", "")
                mapped_kos = sorted(ec4_to_kos.get(raw_e4, ()))
                uniq_ko = mapped_kos[0] if len(mapped_kos) == 1 else None
                rows_base_ec4.append({
                    "fam_int": fi, "fam_id": fid, "stratum": r["stratum"],
                    "arm": "baseline_struct_ec4_alone",
                    "pathway_tier": r["pathway_tier"], "pathway_tier_group": ptg,
                    "module_id": md, "struct_ec3": ec3,
                    "struct_supplier_type": r["struct_supplier_type"],
                    "struct_best_fident": float(r["struct_best_fident"]),
                    "struct_score_b2": float(r["struct_score_b2"]),
                    "n_candidates_in_ec3": len(mapped_kos), "has_4digit_struct_tiebreak": True,
                    "called_ko": uniq_ko, "called_ec4": b_ec4, "rank": 1,
                    "tier": b_tier,
                    "n_lineages_fam": nl_fam, "n_genera_fam": ng_fam,
                    "has_baseline_ec4": True, "baseline_ec4_tier": b_tier, "baseline_ec4": b_ec4,
                })

        # Step 3: Self-excluding Arm C missing-step lineage check across real A/B + controls A!
        print("=== [W4 02 3/5] Running self-excluding Arm C missing-step lineage check ===", flush=True)
        pair_keys: set[tuple[int, str]] = set()
        for row in rows_real_ab + rows_ctrl_ec3 + rows_ctrl_mod:
            if row["called_ko"] is not None:
                pair_keys.add((row["fam_int"], row["called_ko"]))
        armc_map = compute_arm_c_missing_step(pair_keys, shm_dir, ddb_tmp)

        rows_arm_c: list[dict] = []
        for row in rows_real_ab + rows_ctrl_ec3 + rows_ctrl_mod:
            fm, _n_obs, _n_pres = armc_map.get((row["fam_int"], row["called_ko"]), (0.0, 0, 0))
            row["frac_lineages_missing_step"] = fm
            if row["n_lineages_fam"] >= 2 and row["n_genera_fam"] >= 2 and fm >= 0.50:
                if row["arm"] == "arm_A_unique_ec3":
                    c_arm = "arm_C_from_A"
                elif row["arm"] == "arm_B_ranked_ec4":
                    c_arm = "arm_C_from_B"
                elif row["arm"] == "ctrl_perm_ec3_same_ec1_A":
                    c_arm = "ctrl_perm_ec3_same_ec1_C_from_A"
                elif row["arm"] == "ctrl_perm_ec3_same_ec1_B":
                    c_arm = "ctrl_perm_ec3_same_ec1_C_from_B"
                elif row["arm"] == "ctrl_perm_module_A":
                    c_arm = "ctrl_perm_module_C_from_A"
                elif row["arm"] == "ctrl_perm_module_B":
                    c_arm = "ctrl_perm_module_C_from_B"
                else:
                    c_arm = None
                if c_arm is not None:
                    c_row = dict(row)
                    c_row["arm"] = c_arm
                    rows_arm_c.append(c_row)

        for row in rows_rand_step + rows_base_pw + rows_base_ec4:
            row["frac_lineages_missing_step"] = None

        all_rows = rows_real_ab + rows_arm_c + rows_ctrl_ec3 + rows_ctrl_mod + rows_rand_step + rows_base_pw + rows_base_ec4

        # Step 4: Dev calibration (strictly on dev_train, verified on dev_val; exact KO AND lenient EC4!)
        print(f"=== [W4 02 4/5] Calibrating stated_error_dev on dev_clean_all ({len(all_rows):,} total rows) ===", flush=True)
        ban_set = set(pq.read_table(CTX_REFS / "banlist_all_165902.parquet")["fam_id"].to_pylist())
        dev_tbl = pq.read_table(CTX_REFS / "dev_clean_all.parquet")
        dev_meta: dict[str, tuple[str, str, bool]] = {}
        for fid, st, fl, ic in zip(
            dev_tbl["fam_id"].to_pylist(), dev_tbl["stratum"].to_pylist(),
            dev_tbl["dev_fold"].to_pylist(), dev_tbl["in_ctx_dev"].to_pylist(),
        ):
            assert fid not in ban_set
            dev_meta[fid] = (st, fl, bool(ic))

        # Load curated KO and EC4 truth ONLY for non-banned dev_clean_all families!
        dev_ko_truth: dict[str, set[str]] = defaultdict(set)
        dev_ec4_truth: dict[str, set[str]] = defaultdict(set)
        pf_ko = pq.ParquetFile(PAPER_SHARED / "donor_labels_ko_ec.parquet")
        for batch in pf_ko.iter_batches(batch_size=500_000, columns=["fam_id", "statement_kind", "statement"]):
            for fid, sk, stmt in zip(batch["fam_id"].to_pylist(), batch["statement_kind"].to_pylist(), batch["statement"].to_pylist()):
                if fid in dev_meta:
                    if sk == "KO":
                        dev_ko_truth[fid].add(stmt)
                    elif sk == "EC4":
                        dev_ec4_truth[fid].add(stmt)

        # Accumulate dev_train & dev_val stats for rank == 1 calls!
        # Track BOTH KO accuracy (on dev families with true KO) AND EC4 accuracy (on dev families with true EC4)
        ko_tr_pool: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        ko_va_pool: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        ko_tr_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])
        ko_va_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])

        ec4_tr_pool: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        ec4_va_pool: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        ec4_tr_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])
        ec4_va_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])

        arm_overall_dev_ko: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        arm_overall_dev_ec4: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        arm_a_vs_base_dev: dict[str, list[int]] = defaultdict(lambda: [0, 0])  # [right, n]

        for row in all_rows:
            if row["rank"] != 1:
                continue
            fid = row["fam_id"]
            dm = dev_meta.get(fid)
            if dm is None:
                continue
            st, fl, _ic = dm
            arm = row["arm"]
            tier = row["tier"]
            t_kos = dev_ko_truth.get(fid)
            t_ec4s = dev_ec4_truth.get(fid)

            if t_kos and row["called_ko"] is not None:
                ok_ko = int(row["called_ko"] in t_kos)
                arm_overall_dev_ko[(arm, st)][0] += ok_ko
                arm_overall_dev_ko[(arm, st)][1] += 1
                arm_overall_dev_ko[(arm, "ALL")][0] += ok_ko
                arm_overall_dev_ko[(arm, "ALL")][1] += 1
                if fl == "dev_train":
                    ko_tr_pool[(arm, tier)][0] += ok_ko
                    ko_tr_pool[(arm, tier)][1] += 1
                    ko_tr_strat[(arm, tier, st)][0] += ok_ko
                    ko_tr_strat[(arm, tier, st)][1] += 1
                else:
                    ko_va_pool[(arm, tier)][0] += ok_ko
                    ko_va_pool[(arm, tier)][1] += 1
                    ko_va_strat[(arm, tier, st)][0] += ok_ko
                    ko_va_strat[(arm, tier, st)][1] += 1

            if t_ec4s and row["called_ec4"] is not None:
                ok_e4 = int(row["called_ec4"] in t_ec4s)
                arm_overall_dev_ec4[(arm, st)][0] += ok_e4
                arm_overall_dev_ec4[(arm, st)][1] += 1
                arm_overall_dev_ec4[(arm, "ALL")][0] += ok_e4
                arm_overall_dev_ec4[(arm, "ALL")][1] += 1
                if fl == "dev_train":
                    ec4_tr_pool[(arm, tier)][0] += ok_e4
                    ec4_tr_pool[(arm, tier)][1] += 1
                    ec4_tr_strat[(arm, tier, st)][0] += ok_e4
                    ec4_tr_strat[(arm, tier, st)][1] += 1
                else:
                    ec4_va_pool[(arm, tier)][0] += ok_e4
                    ec4_va_pool[(arm, tier)][1] += 1
                    ec4_va_strat[(arm, tier, st)][0] += ok_e4
                    ec4_va_strat[(arm, tier, st)][1] += 1

                if arm == "arm_A_unique_ec3":
                    bt = row["baseline_ec4_tier"] or "no_hi300_ec4"
                    arm_a_vs_base_dev[f"armA_ec4|{bt}"][0] += ok_e4
                    arm_a_vs_base_dev[f"armA_ec4|{bt}"][1] += 1
                    if row["has_baseline_ec4"]:
                        ok_base = int(row["baseline_ec4"] in t_ec4s)
                        arm_a_vs_base_dev[f"baseEC4_on_armA|{bt}"][0] += ok_base
                        arm_a_vs_base_dev[f"baseEC4_on_armA|{bt}"][1] += 1

        # Fit Laplace-smoothed stated_error_dev (exact KO) & stated_error_ec4_dev strictly on dev_train!
        def fit_err_maps(tr_pool, tr_strat):
            p_map: dict[tuple[str, str], float] = {}
            s_map: dict[tuple[str, str, str], float] = {}
            for k, (r_tr, n_tr) in tr_pool.items():
                p_map[k] = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
            for (a, t, st), (r_tr, n_tr) in tr_strat.items():
                if n_tr >= 20:
                    s_map[(a, t, st)] = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
                else:
                    s_map[(a, t, st)] = p_map.get((a, t), 0.5)
            return p_map, s_map

        ko_p_err, ko_s_err = fit_err_maps(ko_tr_pool, ko_tr_strat)
        ec4_p_err, ec4_s_err = fit_err_maps(ec4_tr_pool, ec4_tr_strat)

        # Attach calibrated errors & write final parquet!
        print("=== [W4 02 5/5] Writing p4_step_predictions.parquet & p4_audit.json ===", flush=True)
        out_schema = pa.schema([
            ("fam_id", pa.string()),
            ("stratum", pa.string()),
            ("arm", pa.string()),
            ("pathway_tier", pa.string()),
            ("pathway_tier_group", pa.string()),
            ("module_id", pa.string()),
            ("struct_ec3", pa.string()),
            ("struct_supplier_type", pa.string()),
            ("struct_best_fident", pa.float32()),
            ("struct_score_b2", pa.float32()),
            ("n_candidates_in_ec3", pa.int32()),
            ("has_4digit_struct_tiebreak", pa.bool_()),
            ("called_ko", pa.string()),
            ("called_ec4", pa.string()),
            ("rank", pa.int16()),
            ("tier", pa.string()),
            ("stated_error_dev", pa.float32()),
            ("stated_error_ec4_dev", pa.float32()),
            ("frac_lineages_missing_step", pa.float32()),
            ("n_lineages_fam", pa.int32()),
            ("n_genera_fam", pa.int32()),
            ("has_baseline_ec4", pa.bool_()),
            ("baseline_ec4_tier", pa.string()),
            ("baseline_ec4", pa.string()),
        ])

        all_rows.sort(key=lambda r: (r["arm"], r["fam_id"], r["rank"]))
        cols_out: dict[str, list] = {f.name: [] for f in out_schema}

        reach_by_arm_stratum = Counter()
        reach_by_arm_cat_excl_ban = Counter()
        reach_by_arm_tier = Counter()
        reach_armA_vs_base = Counter()

        for r in all_rows:
            a, t, st = r["arm"], r["tier"], r["stratum"]
            se_ko = ko_s_err.get((a, t, st), ko_p_err.get((a, t), 0.5))
            se_e4 = ec4_s_err.get((a, t, st), ec4_p_err.get((a, t), 0.5))
            r["stated_error_dev"] = se_ko
            r["stated_error_ec4_dev"] = se_e4
            for f in out_schema:
                cols_out[f.name].append(r[f.name])
            if r["rank"] == 1:
                reach_by_arm_stratum[(a, st)] += 1
                reach_by_arm_stratum[(a, "ALL")] += 1
                reach_by_arm_tier[(a, t)] += 1
                if r["fam_id"] not in ban_set:
                    reach_by_arm_cat_excl_ban[(a, st)] += 1
                    reach_by_arm_cat_excl_ban[(a, "ALL")] += 1
                if a == "arm_A_unique_ec3":
                    reach_armA_vs_base[r["baseline_ec4_tier"] or "no_hi300_ec4"] += 1

        out_pq = P4_WORK / "p4_step_predictions.parquet"
        pq.write_table(
            pa.Table.from_arrays([pa.array(cols_out[f.name], type=f.type) for f in out_schema], schema=out_schema),
            out_pq,
            compression="zstd",
        )

        # Build comprehensive audit JSON (reporting ALL strata & dev_train/dev_val honestly!)
        p4_01_audit = json.loads((P4_WORK / "p4_01_audit.json").read_text())
        audit = {
            "stream": "W4_p4_step",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds_step02": round(time.time() - t0, 2),
            "step01_struct_rebuild": p4_01_audit["metrics"],
            "output_parquet": {
                "path": str(out_pq),
                "bytes": out_pq.stat().st_size,
                "total_rows": len(all_rows),
            },
            "reach_rank1_all_incl_hidden": {f"{a}|{st}": v for (a, st), v in sorted(reach_by_arm_stratum.items())},
            "reach_rank1_catalog_excl_ban": {f"{a}|{st}": v for (a, st), v in sorted(reach_by_arm_cat_excl_ban.items())},
            "reach_rank1_by_arm_tier": {f"{a}|{t}": v for (a, t), v in sorted(reach_by_arm_tier.items())},
            "arm_A_vs_baseline_ec4_reach": dict(sorted(reach_armA_vs_base.items())),
            "dev_accuracy_ko_by_arm_stratum": {
                f"{a}|{st}": {"right": v[0], "n": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None, "ci95": wilson_ci(v[0], v[1])}
                for (a, st), v in sorted(arm_overall_dev_ko.items())
            },
            "dev_accuracy_ec4_by_arm_stratum": {
                f"{a}|{st}": {"right": v[0], "n": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None, "ci95": wilson_ci(v[0], v[1])}
                for (a, st), v in sorted(arm_overall_dev_ec4.items())
            },
            "dev_head_to_head_armA_vs_baseEC4": {
                k: {"right": v[0], "n": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None, "ci95": wilson_ci(v[0], v[1])}
                for k, v in sorted(arm_a_vs_base_dev.items())
            },
            "dev_calibration_ko_train_vs_val": {
                f"{a}|{t}": {
                    "dev_train_right": ko_tr_pool[(a, t)][0], "dev_train_n": ko_tr_pool[(a, t)][1],
                    "stated_error_dev_pooled": ko_p_err[(a, t)],
                    "dev_val_right": ko_va_pool.get((a, t), [0, 0])[0], "dev_val_n": ko_va_pool.get((a, t), [0, 0])[1],
                    "dev_val_acc": round(ko_va_pool[(a, t)][0] / ko_va_pool[(a, t)][1], 4) if ko_va_pool.get((a, t), [0, 0])[1] else None,
                }
                for (a, t) in sorted(ko_tr_pool.keys())
            },
        }
        (P4_WORK / "p4_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(f"=== DONE p4_02_step_arms_and_eval in {audit['wall_seconds_step02']}s ===", flush=True)
        for a in (
            "arm_A_unique_ec3", "arm_B_ranked_ec4", "arm_C_from_A", "arm_C_from_B",
            "ctrl_perm_ec3_same_ec1_A", "ctrl_perm_module_A", "ctrl_random_module_step",
            "baseline_struct_ec4_alone", "baseline_pathway_alone",
        ):
            r_all = reach_by_arm_stratum.get((a, "ALL"), 0)
            dk = arm_overall_dev_ko.get((a, "ALL"), [0, 0])
            de = arm_overall_dev_ec4.get((a, "ALL"), [0, 0])
            print(
                f"  {a:30s} reach_r1={r_all:7,d} | dev_KO={dk[0]:4d}/{dk[1]:4d} ({(dk[0]/dk[1] if dk[1] else 0):.3f}) "
                f"| dev_EC4={de[0]:4d}/{de[1]:4d} ({(de[0]/de[1] if de[1] else 0):.3f})",
                flush=True,
            )
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
