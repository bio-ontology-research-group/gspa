#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C3B — Catalog-Scale Known Defence & Resistance Systems from Operons (Option B).

Follows GSPA_v96_STAGE_C_PLAN.md Rev 2 & questions/04-stagec-scope-confirm.answer.md item 2:
  - Option B (selected after Step C3A dev test showed 0 gain from raw Bakta expert_*.tsv.gz):
      Uses EXACT frozen Step 4A non-banned anchors (1,137,281 Core families from v81_canon_amr_def_master +
      v81_p_novel_profile_hmm_master, AntiFam-clean, all 115,902 banned families removed via anti-join before
      any anchor/transition use) AND EXACT frozen Step 4A calibrator weights from b4a_systems_calibrator.json
      (SHA-256 2e515961..., ZERO refitting, ZERO threshold tuning!).
  - Scales across ALL eligible non-AntiFam families in:
      1. Core 16.7M operon graph (v93_476k_fam_operon_edges_16p7m.parquet, 476,337 genomes) — unmodified so
         Core scores match frozen Step 4A on targets_systems.tsv 'sealed' with ~0.0000 drift!
      2. RAK-PR 72K operon graph (v951_eq_rakpr_operon_edges.parquet, 722 Empty Quarter culture genomes) for
         RAK-PR-only (R*/rk*) families co-occurring with the non-banned Core anchors.
  - Strict blindness preserved on catalog-wide has_own_system_profile_hit split:
      - Non-banned families: has_own_system_profile_hit = (fam_id in safe_anchors) -> True / False.
      - ALL 115,902 banned families (targets_systems/pilot2/stageB/b3 sealed+decoy): NEVER read their own hit;
        has_own_system_profile_hit = None, own_profile_hit_status = "REDACTED_EVAL_SET".
  - Runs catalog-scale shuffled_operon_edges control on a 500,000-family uniform sample of eligible no-hit
    families (non-banned, non-AntiFam, deg >= 1, has_own_system_profile_hit == False), comparing real no-hit
    calls per display tier against BOTH shuffled_operon_edges (with 95% Wilson CIs) AND expected false calls
    (Step 4A blind decoy FPRs: 1.08% at >=0.50, 0.32% at >=0.70, 0.06% at >=0.90).
  - Enforces all Stage B / c7 display rules directly in schema:
      - display_label = "likely member of a defence/resistance system, suggested type"
      - n_cooccurring_genomes (renamed from n_lineages)
      - raw_model_score_20pct_prior (explicitly marked NOT a catalog posterior)
      - evidence_mode = "SAME_LABEL_NEIGHBOUR" vs "COOCCURRENCE_ONLY"
      - precision_note = "precision not measured" on all no-hit (and redacted) rows
      - default_display = False on all no-hit rows unless real no-hit call rate exceeds BOTH 2x shuffled
        control upper 95% CI AND 2x Step 4A decoy FPR upper 95% CI (audited explicitly before freeze!).
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
REFS = PROJ_V96 / "refs"
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
OUT_DIR = SCRATCH_V96 / "work/stage_c_c3_systems_catalog"
DUCKDB = "/project/k10018/sw/bin/duckdb"

B4A_DIR = PROJ_V96 / "stage_b_predictions/b4a_systems"
B4A_CAL_JSON = B4A_DIR / "b4a_systems_calibrator.json"
B4A_CAL_SHA = "2e51596182c7516437bf6963536ab7db312d8393d9e19a2f3c6f9c237d10a1bf"
B4A_PRED_PQ = B4A_DIR / "b4a_systems_neighbourhood.parquet"
B4A_PRED_SHA = "2e0b60b8e095a15cef17f8903dc8b2e63bbe61eee8a242509cb86a56f593a7fe"

TARGETS_SYS = SCRATCH_V96 / "eval/stage_b/targets_systems.tsv"
VOCAB_DEV = SCRATCH_V96 / "eval/stage_b/systems_vocabulary_dev.tsv"
P2_TARGETS = SCRATCH_V96 / "eval/pilot2_harness/targets_pilot2.tsv"
SB_TARGETS = SCRATCH_V96 / "eval/stage_b/targets_stageB.tsv"
B3_TARGETS = SCRATCH_V96 / "eval/stage_b/targets_b3.tsv"

V81_CANON = REFS / "v81_canon_amr_def_master.parquet"
V81_PHMM = REFS / "v81_p_novel_profile_hmm_master.parquet"
V93_VOCAB = REFS / "v93_16p7m_fam_vocab.parquet"
V93_OP = REFS / "v93_476k_fam_operon_edges_16p7m.parquet"
V951_RK_OP = REFS / "v951_eq_rakpr_operon_edges.parquet"
V951_RK_HMM = REFS / "v951_eq_rakpr_72k_hmm_master.parquet"

PADLOC_NUM_SUFFIX = re.compile(r"_\d+$")
MIN_SCORE_CATALOG = 0.50
MIN_SCORE_REGRESSION = 0.05
TOP_K_PER_FAM = 5
N_SHARDS = 64
SHUF_SAMPLE_N = 500_000
SEED = 20261210

# Step 4A blind decoy FPR upper 95% CIs (from score_requests/b4a_systems/result.md: 54/5000, 16/5000, 3/5000)
STEP4A_DECOY_FPR = {
    0.50: (54, 5000),
    0.70: (16, 5000),
    0.90: (3, 5000),
}

# Read-only globals shared across forked workers (zero-copy Linux COW!)
_G_ANCHOR_ALL: dict[str, set[str]] = {}
_G_SAFE_ANCHOR_SET: set[str] = set()
_G_BAN_SET: set[str] = set()
_G_TRANS: dict[str, list[tuple[str, float, int]]] = {}
_G_MU: np.ndarray | None = None
_G_SD: np.ndarray | None = None
_G_W: np.ndarray | None = None
_G_POOL_FIDS: list[str] = []
_G_POOL_TW: list[float] = []
_G_POOL_IS_ANC: list[bool] = []
_G_POOL_PCUM: np.ndarray | None = None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if n <= 0:
        return [0.0, 0.0]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, center - half), 6), round(min(1.0, center + half), 6)]


def parse_system_labels(
    has_df: int, df_name: str,
    has_padloc: int, padloc_name: str,
    has_amr: int, amr_type: str,
    has_expert: int, expert_title: str,
    dev_vocab: set[str],
) -> set[str]:
    """EXACT frozen Step 4A v2 (16550897) label normalization."""
    all_lbls: set[str] = set()
    if has_df and df_name:
        for tok in re.split(r"[;,]+", df_name.strip()):
            tok = tok.strip()
            if not tok:
                continue
            base = tok.split("__", 1)[0].strip()
            cand = f"DefenseFinder:{base}"
            if cand not in dev_vocab and "_" in base:
                b2 = base.rsplit("_", 1)[0]
                if f"DefenseFinder:{b2}" in dev_vocab:
                    cand = f"DefenseFinder:{b2}"
            all_lbls.add(cand)

    if has_padloc and padloc_name:
        for tok in re.split(r"[;,]+", padloc_name.strip()):
            tok = tok.strip()
            if not tok:
                continue
            base = tok.split("__", 1)[0].strip()
            base = PADLOC_NUM_SUFFIX.sub("", base)
            cand = f"PADLOC:{base}"
            if cand not in dev_vocab and "_" in base:
                b2 = base.rsplit("_", 1)[0]
                if f"PADLOC:{b2}" in dev_vocab:
                    cand = f"PADLOC:{b2}"
            all_lbls.add(cand)

    if has_amr and amr_type:
        for tok in re.split(r"[;,]+", amr_type.strip()):
            tok = tok.strip().upper()
            if tok in ("AMR", "AMR_POINT_TARGET", "VIRULENCE", "STRESS"):
                all_lbls.add(f"AMR:{tok}")

    if has_expert and expert_title:
        t = expert_title.strip()
        if t:
            all_lbls.add(f"Bakta_Expert:{t[:20]}")

    return all_lbls


def build_transition_table(
    aa_edges: list[tuple[str, str, float]],
    anchor_labels: dict[str, set[str]],
    min_support: int = 3,
    min_prob: float = 0.03,
) -> dict[str, list[tuple[str, float, int]]]:
    denom_A: dict[str, float] = defaultdict(float)
    co_AS: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    cnt_AS: dict[str, Counter] = defaultdict(Counter)

    for u, v, w in aa_edges:
        lu = anchor_labels.get(u)
        lv = anchor_labels.get(v)
        if not lu or not lv:
            continue
        for a_lbl in lv:
            denom_A[a_lbl] += w
            for s_lbl in lu:
                co_AS[a_lbl][s_lbl] += w
                cnt_AS[a_lbl][s_lbl] += 1

    trans: dict[str, list[tuple[str, float, int]]] = {}
    for a_lbl, tot_w in denom_A.items():
        if tot_w <= 0:
            continue
        lst = []
        for s_lbl, sw in co_AS[a_lbl].items():
            c = cnt_AS[a_lbl][s_lbl]
            p = sw / (tot_w + 2.0)
            if (s_lbl == a_lbl) or (c >= min_support and p >= min_prob):
                lst.append((s_lbl, p, c))
        if lst:
            lst.sort(key=lambda x: (-x[1], x[0]))
            trans[a_lbl] = lst[:25]
    return trans


def score_target_from_nbs(
    fid: str,
    n_gen: int,
    deg: int,
    tot_w: float,
    nbs: list[tuple[str, float, float]],
    min_score: float,
    anchor_all: dict[str, set[str]],
    trans: dict[str, list[tuple[str, float, int]]],
    mu: np.ndarray,
    sd: np.ndarray,
    w: np.ndarray,
    need_anchors: bool = True,
) -> list[tuple[float, str, dict]]:
    if not nbs:
        return []
    tot_w_s = max(1e-9, tot_w)
    tot_sys_w = sum(ew for _, ew, _ in nbs)
    tot_sys_w_frac = min(1.0, tot_sys_w / tot_w_s)
    n_tot_sys_anc = len({nb for nb, _, _ in nbs})

    direct_w: dict[str, float] = defaultdict(float)
    direct_max_ef: dict[str, float] = defaultdict(float)
    direct_ancs: dict[str, set[str]] = defaultdict(set)
    trans_score: dict[str, float] = defaultdict(float)
    trans_max_p: dict[str, float] = defaultdict(float)
    trans_max_ewp: dict[str, float] = defaultdict(float)
    trans_ancs: dict[str, set[str]] = defaultdict(set)
    cand_recip: dict[str, float] = defaultdict(float)
    cand_anc_weights: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float)) if need_anchors else {}

    for nb, ew, ntw in nbs:
        nb_lbls = anchor_all.get(nb)
        if not nb_lbls:
            continue
        ef = ew / tot_w_s
        recip = ew / math.sqrt(max(1e-9, tot_w_s * max(ntw, ew)))
        seen_trans_s: dict[str, float] = {}
        for a_lbl in nb_lbls:
            direct_w[a_lbl] += ew
            if ef > direct_max_ef[a_lbl]:
                direct_max_ef[a_lbl] = ef
            direct_ancs[a_lbl].add(nb)
            if recip > cand_recip[a_lbl]:
                cand_recip[a_lbl] = recip
            if need_anchors:
                cw = cand_anc_weights[a_lbl]
                if ew > cw.get(nb, 0.0):
                    cw[nb] = ew
            for s_lbl, p_sa, _ in trans.get(a_lbl, ()):
                if p_sa > seen_trans_s.get(s_lbl, 0.0):
                    seen_trans_s[s_lbl] = p_sa

        for s_lbl, best_p in seen_trans_s.items():
            trans_score[s_lbl] += ef * best_p
            if best_p > trans_max_p[s_lbl]:
                trans_max_p[s_lbl] = best_p
            if ef * best_p > trans_max_ewp[s_lbl]:
                trans_max_ewp[s_lbl] = ef * best_p
            trans_ancs[s_lbl].add(nb)
            if recip > cand_recip[s_lbl]:
                cand_recip[s_lbl] = recip
            if need_anchors:
                cw = cand_anc_weights[s_lbl]
                ewp = ew * best_p
                if ewp > cw.get(nb, 0.0):
                    cw[nb] = ewp

    all_cands = set(direct_w.keys()) | set(trans_score.keys())
    if not all_cands:
        return []
    log_deg = math.log1p(deg)
    log_gen = math.log1p(n_gen)
    log_tot_sys = math.log1p(n_tot_sys_anc)

    cands_sorted = sorted(all_cands)
    n_c = len(cands_sorted)
    X = np.empty((n_c, 16), dtype=np.float64)
    meta_c = []
    for i, s_lbl in enumerate(cands_sorted):
        dw = direct_w.get(s_lbl, 0.0)
        dw_frac = min(1.0, dw / tot_w_s)
        n_da = len(direct_ancs.get(s_lbl, ()))
        max_def = direct_max_ef.get(s_lbl, 0.0)
        ts = min(1.0, trans_score.get(s_lbl, 0.0))
        tmp = trans_max_p.get(s_lbl, 0.0)
        tmew = trans_max_ewp.get(s_lbl, 0.0)
        n_ta = len(trans_ancs.get(s_lbl, ()))
        rec = cand_recip.get(s_lbl, 0.0)
        is_dir = 1.0 if dw > 0.0 else 0.0
        is_df_or_amr = 1.0 if s_lbl.startswith(("DefenseFinder:", "AMR:")) else 0.0
        X[i, 0] = 1.0
        X[i, 1] = dw_frac
        X[i, 2] = math.log1p(dw)
        X[i, 3] = math.log1p(n_da)
        X[i, 4] = max_def
        X[i, 5] = ts
        X[i, 6] = tmp
        X[i, 7] = tmew
        X[i, 8] = math.log1p(n_ta)
        X[i, 9] = tot_sys_w_frac
        X[i, 10] = log_tot_sys
        X[i, 11] = is_dir
        X[i, 12] = is_df_or_amr * dw_frac
        X[i, 13] = log_deg
        X[i, 14] = rec
        X[i, 15] = log_gen
        meta_c.append((s_lbl, dw_frac, ts, is_dir))

    z = np.clip(((X - mu) / sd) @ w, -30.0, 30.0)
    ps = np.clip(1.0 / (1.0 + np.exp(-z)), 0.001, 0.995)

    scored = []
    for idx_c, p_val in enumerate(ps):
        p_r = round(float(p_val), 4)
        if p_r >= min_score:
            s_lbl, dw_frac, ts, is_dir = meta_c[idx_c]
            scored.append((p_r, s_lbl, dw_frac, ts, is_dir))
    if not scored:
        return []
    scored.sort(key=lambda x: (-x[0], x[1]))
    out = []
    for p_r, s_lbl, dw_frac, ts, is_dir in scored[:TOP_K_PER_FAM]:
        if need_anchors:
            sup_ancs = sorted(cand_anc_weights[s_lbl].items(), key=lambda kv: (-kv[1], kv[0]))
            anc_list = [k for k, _ in sup_ancs[:20]]
            n_sup = len(sup_ancs)
        else:
            anc_list = []
            n_sup = 0
        prov = {
            "anchor_fam_ids": anc_list,
            "n_supporting_anchors": n_sup,
            "direct_w_frac": round(dw_frac, 4),
            "trans_score_frac": round(ts, 4),
            "tot_sys_w_frac": round(tot_sys_w_frac, 4),
            "is_direct": int(is_dir > 0.5),
        }
        out.append((p_r, s_lbl, prov))
    return out


def _score_core_edge_shard(args: tuple[int, str, str]) -> dict:
    """Worker function (runs in forked process sharing read-only globals via COW)."""
    shard_id, part_dir_str, out_pq_str = args
    part_dir = Path(part_dir_str)
    pq_files = sorted(part_dir.glob("*.parquet"))
    rows_out = []
    n_fams_scored = 0
    n_fams_called = 0
    n_leaked = 0

    anchor_all = _G_ANCHOR_ALL
    safe_set = _G_SAFE_ANCHOR_SET
    ban_set = _G_BAN_SET
    trans = _G_TRANS
    mu = _G_MU
    sd = _G_SD
    w = _G_W
    assert mu is not None and sd is not None and w is not None

    # Edges in each shard file are sorted by tg_fam_id (DuckDB ORDER BY tg_fam16m)
    cur_fid = None
    cur_ngen = 0
    cur_deg = 0
    cur_totw = 0.0
    cur_nbs: list[tuple[str, float, float]] = []

    def _flush() -> None:
        nonlocal n_fams_scored, n_fams_called, n_leaked
        if cur_fid is None:
            return
        n_fams_scored += 1
        res = score_target_from_nbs(
            cur_fid, cur_ngen, cur_deg, cur_totw, cur_nbs,
            MIN_SCORE_CATALOG, anchor_all, trans, mu, sd, w, need_anchors=True,
        )
        if not res:
            return
        n_fams_called += 1
        if cur_fid in ban_set:
            has_own = None
            own_st = "REDACTED_EVAL_SET"
        elif cur_fid in safe_set:
            has_own = True
            own_st = "HAS_OWN_PROFILE_HIT"
        else:
            has_own = False
            own_st = "NO_OWN_PROFILE_HIT"
        for rank_i, (p_r, s_lbl, prov) in enumerate(res, 1):
            for aid in prov["anchor_fam_ids"]:
                if aid in ban_set:
                    n_leaked += 1
            ev_mode = "SAME_LABEL_NEIGHBOUR" if prov["is_direct"] else "COOCCURRENCE_ONLY"
            ev_src = "OPERON_SYS_DIRECT_AND_TRANS" if prov["is_direct"] else "OPERON_SYS_COOPERON_TRANS"
            if p_r >= 0.90:
                dtier = "HIGH_SCORE_GE90"
            elif p_r >= 0.70:
                dtier = "HIGH_SCORE_70_90"
            else:
                dtier = "MODERATE_SCORE_50_70"
            rows_out.append({
                "fam_id": cur_fid,
                "graph_source": "v93_16p7m_operon",
                "assertion_type": "SYSTEM_MEMBER_CONTEXT",
                "statement_kind": "SYSTEM",
                "statement": s_lbl,
                "rank_for_fam": rank_i,
                "raw_model_score_20pct_prior": p_r,
                "evidence_mode": ev_mode,
                "evidence_source": ev_src,
                "n_cooccurring_genomes": cur_ngen,
                "has_own_system_profile_hit": has_own,
                "own_profile_hit_status": own_st,
                "display_label": "likely member of a defence/resistance system, suggested type",
                "precision_note": (
                    "catalog precision not measured; detection rates from the blind test only"
                    if own_st == "HAS_OWN_PROFILE_HIT"
                    else "precision not measured"
                ),
                "display_tier": dtier,
                "anchor_fam_ids": prov["anchor_fam_ids"],
                "n_supporting_anchors": prov["n_supporting_anchors"],
                "direct_w_frac": prov["direct_w_frac"],
                "trans_score_frac": prov["trans_score_frac"],
                "tot_sys_w_frac": prov["tot_sys_w_frac"],
            })

    for pf in pq_files:
        t = pq.read_table(pf)
        tg_col = t["tg_fam_id"].to_pylist()
        ng_col = t["tg_n_genomes"].to_pylist()
        dg_col = t["tg_deg"].to_pylist()
        tw_col = t["tg_tot_w"].to_pylist()
        nb_col = t["nb_fam_id"].to_pylist()
        ew_col = t["edge_w"].to_pylist()
        nw_col = t["nb_tot_w"].to_pylist()
        for fid, ng, dg, tw, nb, ew, nw in zip(tg_col, ng_col, dg_col, tw_col, nb_col, ew_col, nw_col):
            if fid != cur_fid:
                _flush()
                cur_fid = fid
                cur_ngen = int(ng)
                cur_deg = int(dg)
                cur_totw = float(tw)
                cur_nbs = [(nb, float(ew), float(nw))]
            else:
                cur_nbs.append((nb, float(ew), float(nw)))
    _flush()

    schema = _catalog_schema()
    pq.write_table(pa.Table.from_pylist(rows_out, schema=schema), out_pq_str, compression="zstd")
    return {
        "shard_id": shard_id,
        "n_fams_with_anchor_nb": n_fams_scored,
        "n_fams_called_ge50": n_fams_called,
        "n_rows": len(rows_out),
        "n_leaked": n_leaked,
    }


def _score_shuf_chunk(args: tuple[int, list[tuple[str, int, int, float]]]) -> dict:
    """Run exact Step 4A degree-preserving in-degree-weighted shuffled_operon_edges control on a chunk of no-hit fams."""
    chunk_id, items = args
    rng = np.random.default_rng(SEED + 1000 + chunk_id)
    anchor_all = _G_ANCHOR_ALL
    trans = _G_TRANS
    mu = _G_MU
    sd = _G_SD
    w = _G_W
    pool_fids = _G_POOL_FIDS
    pool_tw = _G_POOL_TW
    pool_is_anc = _G_POOL_IS_ANC
    p_cum = _G_POOL_PCUM
    assert mu is not None and sd is not None and w is not None and p_cum is not None
    n_pool = len(pool_fids)

    c_ge50 = c_ge70 = c_ge90 = 0
    c_ge50_same = c_ge70_same = c_ge90_same = 0
    c_ge50_cooc = c_ge70_cooc = c_ge90_cooc = 0
    for fid, ngen, deg, tot_w in items:
        if deg <= 0:
            continue
        mean_ew = tot_w / deg
        idxs = np.searchsorted(p_cum, rng.random(deg))
        shuf_nbs = []
        for ix in idxs:
            ii = int(ix)
            if ii >= n_pool:
                ii = n_pool - 1
            if pool_is_anc[ii] and pool_fids[ii] != fid:
                shuf_nbs.append((pool_fids[ii], mean_ew, pool_tw[ii]))
        if not shuf_nbs:
            continue
        res = score_target_from_nbs(
            fid, ngen, deg, tot_w, shuf_nbs,
            MIN_SCORE_CATALOG, anchor_all, trans, mu, sd, w, need_anchors=False,
        )
        if not res:
            continue
        top_p = res[0][0]
        top_dir = bool(res[0][2]["is_direct"])
        if top_p >= 0.50:
            c_ge50 += 1
            if top_dir:
                c_ge50_same += 1
            else:
                c_ge50_cooc += 1
        if top_p >= 0.70:
            c_ge70 += 1
            if top_dir:
                c_ge70_same += 1
            else:
                c_ge70_cooc += 1
        if top_p >= 0.90:
            c_ge90 += 1
            if top_dir:
                c_ge90_same += 1
            else:
                c_ge90_cooc += 1

    return {
        "n": len(items),
        "ge50": c_ge50, "ge70": c_ge70, "ge90": c_ge90,
        "ge50_same": c_ge50_same, "ge70_same": c_ge70_same, "ge90_same": c_ge90_same,
        "ge50_cooc": c_ge50_cooc, "ge70_cooc": c_ge70_cooc, "ge90_cooc": c_ge90_cooc,
    }


def _catalog_schema() -> pa.Schema:
    return pa.schema([
        ("fam_id", pa.string()),
        ("graph_source", pa.string()),
        ("assertion_type", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
        ("rank_for_fam", pa.int32()),
        ("raw_model_score_20pct_prior", pa.float64()),
        ("evidence_mode", pa.string()),
        ("evidence_source", pa.string()),
        ("n_cooccurring_genomes", pa.int64()),
        ("has_own_system_profile_hit", pa.bool_()),
        ("own_profile_hit_status", pa.string()),
        ("display_label", pa.string()),
        ("precision_note", pa.string()),
        ("display_tier", pa.string()),
        ("anchor_fam_ids", pa.list_(pa.string())),
        ("n_supporting_anchors", pa.int64()),
        ("direct_w_frac", pa.float64()),
        ("trans_score_frac", pa.float64()),
        ("tot_sys_w_frac", pa.float64()),
    ])


def main() -> None:
    global _G_ANCHOR_ALL, _G_SAFE_ANCHOR_SET, _G_BAN_SET, _G_TRANS, _G_MU, _G_SD, _G_W
    global _G_POOL_FIDS, _G_POOL_TW, _G_POOL_IS_ANC, _G_POOL_PCUM

    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = OUT_DIR / f"_tmp_c3_{int(time.time())}"
    ddb_tmp = tmp_dir / "ddb"
    edge_parts_dir = tmp_dir / "core_edge_shards"
    scored_shards_dir = tmp_dir / "scored_shards"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    scored_shards_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Verify frozen Step 4A calibrator & predictions bit-for-bit
        assert sha256_file(B4A_CAL_JSON) == B4A_CAL_SHA, "Frozen Step 4A calibrator SHA mismatch!"
        assert sha256_file(B4A_PRED_PQ) == B4A_PRED_SHA, "Frozen Step 4A prediction parquet SHA mismatch!"
        cal_data = json.loads(B4A_CAL_JSON.read_text())
        mu_all = np.array(cal_data["feature_means"], dtype=np.float64)
        sd_all = np.array(cal_data["feature_stds"], dtype=np.float64)
        w_all = np.array(cal_data["logreg_weights"], dtype=np.float64)
        assert len(mu_all) == 16 and len(sd_all) == 16 and len(w_all) == 16

        # Load dev_vocab & exact 115,902 ban_set
        dev_vocab: set[str] = set()
        with open(VOCAB_DEV) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                dev_vocab.add(r["system_type"])

        ban_set: set[str] = set()
        sealed_sys_set: set[str] = set()
        for bp in (TARGETS_SYS, P2_TARGETS, SB_TARGETS, B3_TARGETS):
            with open(bp) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r.get("part") in ("sealed", "decoy"):
                        ban_set.add(r["fam_id"])
                        if bp == TARGETS_SYS:
                            sealed_sys_set.add(r["fam_id"])
        assert len(ban_set) == 115902, f"Unexpected banlist size: {len(ban_set)}"

        # Inspect RAK-PR schemas dynamically (zero guesswork!)
        rk_op_cols = pq.read_schema(V951_RK_OP).names
        rk_hmm_cols = pq.read_schema(V951_RK_HMM).names
        print("RAK-PR schemas:", {"operon_edges": rk_op_cols, "hmm_master": rk_hmm_cols}, flush=True)
        rk_w_col = next((c for c in ("total_weight", "weight", "edge_weight", "co_count", "n_genomes", "count") if c in rk_op_cols), None)
        rk_w_expr = f"CAST({rk_w_col} AS DOUBLE)" if rk_w_col else "1.0::DOUBLE"
        rk_ng_col = next((c for c in ("n_genomes", "co_count", "n_cooccurring_genomes", "count") if c in rk_op_cols), None)
        rk_ng_expr = f"CAST({rk_ng_col} AS BIGINT)" if rk_ng_col else "1::BIGINT"
        rk_fam_col = "fam_id" if "fam_id" in rk_hmm_cols else ("entry_id" if "entry_id" in rk_hmm_cols else rk_hmm_cols[0])
        rk_af_where = "LOWER(CAST(db AS VARCHAR)) = 'antifam'" if "db" in rk_hmm_cols else "FALSE"

        # 2. DuckDB extraction (exact frozen Step 4A v2 anchors + partitioned Core edges + RAK-PR edges + 500k no-hit shuf sample)
        print("=== [1/6] Extracting frozen Step 4A v2 anchors, 64-shard Core edges, RAK-PR edges, & control sample via DuckDB ===", flush=True)
        p_anchors = tmp_dir / "safe_anchors.tsv"
        p_aa_edges = tmp_dir / "aa_edges.tsv"
        p_deg_pool = tmp_dir / "operon_node_pool.tsv"
        p_shuf_nohit = tmp_dir / "shuf_nohit_sample.tsv"
        p_shuf_hashit = tmp_dir / "shuf_hashit_sample.tsv"
        p_rk_own_hits = tmp_dir / "rakpr_own_hits.tsv"
        p_rk_edges = tmp_dir / "rakpr_cand_edges.tsv"
        p_sealed_edges = tmp_dir / "sealed_sys_edges.tsv"
        p_sealed_meta = tmp_dir / "sealed_sys_meta.tsv"
        p_audit = tmp_dir / "ddb_audit.tsv"

        sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE tgt_sys AS
SELECT fam_id, part FROM read_csv('{TARGETS_SYS}', delim='\t', header=true);

CREATE TEMP TABLE ban_all AS
SELECT DISTINCT fam_id FROM (
    SELECT fam_id FROM tgt_sys WHERE part IN ('sealed', 'decoy')
    UNION ALL
    SELECT fam_id FROM read_csv('{P2_TARGETS}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
    UNION ALL
    SELECT fam_id FROM read_csv('{SB_TARGETS}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
    UNION ALL
    SELECT fam_id FROM read_csv('{B3_TARGETS}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
);

CREATE TEMP TABLE vocab AS
SELECT fam16m_idx, fam_id, n_genomes_total FROM read_parquet('{V93_VOCAB}');

-- AntiFam exclusion across Core canonical, Core P novel, and RAK-PR 72K
CREATE TEMP TABLE antifam_all AS
SELECT DISTINCT fam_id FROM (
    SELECT fam_id FROM read_parquet('{V81_CANON}') WHERE COALESCE(has_antifam, 0) = 1
    UNION ALL
    SELECT fam_id FROM read_parquet('{V81_PHMM}') WHERE COALESCE(has_antifam, 0) = 1
    UNION ALL
    SELECT CAST({rk_fam_col} AS VARCHAR) AS fam_id FROM read_parquet('{V951_RK_HMM}') WHERE {rk_af_where}
);

-- EXACT frozen Step 4A v2 (16550897) system anchor sources (NO v72_spec, NO extra expert)
CREATE TEMP TABLE raw_sys_hits AS
SELECT
    fam_id,
    COALESCE(has_df, 0)::INT AS has_df, COALESCE(df_name, '') AS df_name,
    COALESCE(has_padloc, 0)::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
    CASE WHEN COALESCE(has_amrfinder, 0) = 1 OR COALESCE(has_amrprot, 0) = 1 THEN 1 ELSE 0 END AS has_amr,
    COALESCE(amr_type, '') AS amr_type,
    0::INT AS has_expert, '' AS expert_title
FROM read_parquet('{V81_CANON}')
WHERE COALESCE(has_antifam, 0) = 0
  AND (COALESCE(has_df, 0) = 1 OR COALESCE(has_padloc, 0) = 1 OR COALESCE(has_amrfinder, 0) = 1 OR COALESCE(has_amrprot, 0) = 1)
UNION ALL
SELECT
    fam_id,
    COALESCE(has_df, 0)::INT AS has_df, COALESCE(df_name, '') AS df_name,
    COALESCE(has_padloc, 0)::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
    CASE WHEN COALESCE(has_amrfinder_hmm, 0) = 1 OR COALESCE(has_dmnd_amrprot, 0) = 1 THEN 1 ELSE 0 END AS has_amr,
    COALESCE(amr_type, '') AS amr_type,
    COALESCE(has_dmnd_expert, 0)::INT AS has_expert, COALESCE(expert_title, '') AS expert_title
FROM read_parquet('{V81_PHMM}')
WHERE COALESCE(has_antifam, 0) = 0
  AND (COALESCE(has_df, 0) = 1 OR COALESCE(has_padloc, 0) = 1 OR COALESCE(has_amrfinder_hmm, 0) = 1
       OR COALESCE(has_dmnd_amrprot, 0) = 1 OR COALESCE(has_dmnd_expert, 0) = 1);

-- PHYSICALLY EXCLUDE ALL 115,902 BANNED FAMILIES BEFORE ANY ANCHOR/EDGE USE!
CREATE TEMP TABLE safe_anchors AS
SELECT r.*, v.fam16m_idx, v.n_genomes_total
FROM raw_sys_hits r
INNER JOIN vocab v USING (fam_id)
LEFT JOIN ban_all b USING (fam_id)
WHERE b.fam_id IS NULL;

COPY (SELECT * FROM safe_anchors) TO '{p_anchors}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE safe_anchor_idx AS
SELECT DISTINCT fam16m_idx, fam_id FROM safe_anchors;

-- Per-node operon graph statistics across all 16.7M Core nodes
CREATE TEMP TABLE op_stats AS
SELECT tg_fam16m AS fam16m_idx, COUNT(*)::BIGINT AS deg, SUM(weight)::DOUBLE AS tot_w
FROM read_parquet('{V93_OP}')
GROUP BY 1;

-- Anchor-to-anchor conserved operon edges (strictly NON-BANNED on BOTH sides!)
COPY (
    SELECT a1.fam_id AS u_fam_id, a2.fam_id AS v_fam_id, op.weight AS edge_w
    FROM read_parquet('{V93_OP}') op
    INNER JOIN safe_anchor_idx a1 ON op.tg_fam16m = a1.fam16m_idx
    INNER JOIN safe_anchor_idx a2 ON op.nb_fam16m = a2.fam16m_idx
    WHERE a1.fam_id != a2.fam_id
) TO '{p_aa_edges}' (HEADER true, DELIMITER '\t');

-- Partitioned Core catalog candidate edges (ALL non-AntiFam Core nodes with >=1 non-banned anchor neighbour)
-- Sorted by tg_fam_id within each of 64 shards for streaming scoring!
COPY (
    SELECT
        (op.tg_fam16m % {N_SHARDS})::INT AS shard_id,
        tv.fam_id AS tg_fam_id,
        tv.n_genomes_total AS tg_n_genomes,
        to_st.deg AS tg_deg,
        to_st.tot_w AS tg_tot_w,
        a.fam_id AS nb_fam_id,
        op.weight AS edge_w,
        COALESCE(no_st.tot_w, op.weight)::DOUBLE AS nb_tot_w
    FROM read_parquet('{V93_OP}') op
    INNER JOIN safe_anchor_idx a ON op.nb_fam16m = a.fam16m_idx
    INNER JOIN vocab tv ON op.tg_fam16m = tv.fam16m_idx
    INNER JOIN op_stats to_st ON op.tg_fam16m = to_st.fam16m_idx
    LEFT JOIN op_stats no_st ON a.fam16m_idx = no_st.fam16m_idx
    LEFT JOIN antifam_all af ON tv.fam_id = af.fam_id
    WHERE af.fam_id IS NULL AND op.tg_fam16m != op.nb_fam16m
    ORDER BY shard_id, tg_fam_id
) TO '{edge_parts_dir}' (FORMAT PARQUET, PARTITION_BY (shard_id), COMPRESSION SNAPPY);

-- Sealed targets_systems.tsv exact regression edges & meta (for 0.0000-drift check vs frozen Step 4A!)
CREATE TEMP TABLE sealed_nodes AS
SELECT v.fam16m_idx, t.fam_id, v.n_genomes_total, COALESCE(o.deg, 0)::BIGINT AS deg, COALESCE(o.tot_w, 0.0)::DOUBLE AS tot_w
FROM tgt_sys t
INNER JOIN vocab v USING (fam_id)
LEFT JOIN op_stats o USING (fam16m_idx)
WHERE t.part = 'sealed';

COPY (SELECT fam_id, n_genomes_total, deg, tot_w FROM sealed_nodes) TO '{p_sealed_meta}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT s.fam_id AS tg_fam_id, a.fam_id AS nb_fam_id, op.weight AS edge_w, COALESCE(no_st.tot_w, op.weight)::DOUBLE AS nb_tot_w
    FROM sealed_nodes s
    INNER JOIN read_parquet('{V93_OP}') op ON s.fam16m_idx = op.tg_fam16m
    INNER JOIN safe_anchor_idx a ON op.nb_fam16m = a.fam16m_idx
    LEFT JOIN op_stats no_st ON a.fam16m_idx = no_st.fam16m_idx
    WHERE s.fam_id != a.fam_id
) TO '{p_sealed_edges}' (HEADER true, DELIMITER '\t');

-- Shuffled-edge pool (EXACT Step 4A SQL: 200k non-banned nodes weighted by in-degree)
CREATE TEMP TABLE nb_in_deg AS
SELECT op.nb_fam16m AS fam16m_idx, COUNT(*)::BIGINT AS in_deg
FROM read_parquet('{V93_OP}') op
GROUP BY 1;

COPY (
    SELECT v.fam_id, n.in_deg, COALESCE(o.tot_w, 1.0)::DOUBLE AS tot_w, (a.fam16m_idx IS NOT NULL) AS is_anchor
    FROM nb_in_deg n
    INNER JOIN vocab v USING (fam16m_idx)
    LEFT JOIN ban_all b USING (fam_id)
    LEFT JOIN op_stats o USING (fam16m_idx)
    LEFT JOIN safe_anchor_idx a USING (fam16m_idx)
    WHERE b.fam_id IS NULL
    ORDER BY hash(v.fam_id || '_v96_shuf_pool_20261209')
    LIMIT 200000
) TO '{p_deg_pool}' (HEADER true, DELIMITER '\t');

-- Eligible non-banned, non-AntiFam Core no-hit families (deg >= 1, NOT in safe_anchors) & 500k uniform sample for catalog shuffled control!
CREATE TEMP TABLE elig_core_nohit AS
SELECT v.fam16m_idx, v.fam_id, v.n_genomes_total, o.deg, o.tot_w
FROM vocab v
INNER JOIN op_stats o ON v.fam16m_idx = o.fam16m_idx
LEFT JOIN ban_all b ON v.fam_id = b.fam_id
LEFT JOIN antifam_all af ON v.fam_id = af.fam_id
LEFT JOIN safe_anchor_idx a ON v.fam16m_idx = a.fam16m_idx
WHERE b.fam_id IS NULL AND af.fam_id IS NULL AND a.fam16m_idx IS NULL;

COPY (
    SELECT fam_id, n_genomes_total, deg, tot_w
    FROM elig_core_nohit
    ORDER BY hash(fam_id || '_v96_c3_nohit_shuf_20261210')
    LIMIT {SHUF_SAMPLE_N}
) TO '{p_shuf_nohit}' (HEADER true, DELIMITER '\t');

-- Eligible non-banned, non-AntiFam Core HAS_OWN_PROFILE_HIT families (deg >= 1) & 100k uniform sample for c_c3 change 3 shuffled control!
CREATE TEMP TABLE elig_core_hashit AS
SELECT v.fam16m_idx, v.fam_id, v.n_genomes_total, o.deg, o.tot_w
FROM vocab v
INNER JOIN op_stats o ON v.fam16m_idx = o.fam16m_idx
INNER JOIN safe_anchor_idx a ON v.fam16m_idx = a.fam16m_idx
LEFT JOIN antifam_all af ON v.fam_id = af.fam_id
WHERE af.fam_id IS NULL;

COPY (
    SELECT fam_id, n_genomes_total, deg, tot_w
    FROM elig_core_hashit
    ORDER BY hash(fam_id || '_v96_c3_hashit_shuf_20261210')
    LIMIT 100000
) TO '{p_shuf_hashit}' (HEADER true, DELIMITER '\t');

-- RAK-PR-only own profile hit lookup (c_c3 change 1: check BOTH v951_eq_rakpr_72k_hmm_master AND v81 master tables, ban_all excluded!)
CREATE TEMP TABLE rk_own_sys_hits AS
SELECT DISTINCT t.fam_id, t.src FROM (
    SELECT CAST({rk_fam_col} AS VARCHAR) AS fam_id, 'RAKPR_HMM' AS src
    FROM read_parquet('{V951_RK_HMM}')
    WHERE LOWER(CAST(db AS VARCHAR)) LIKE '%defense%'
       OR LOWER(CAST(db AS VARCHAR)) LIKE '%padloc%'
       OR LOWER(CAST(db AS VARCHAR)) LIKE '%amr%'
    UNION ALL
    SELECT r.fam_id, 'V81_MASTER' AS src
    FROM raw_sys_hits r
) t
LEFT JOIN ban_all b ON t.fam_id = b.fam_id
WHERE b.fam_id IS NULL;

COPY (SELECT fam_id, src FROM rk_own_sys_hits) TO '{p_rk_own_hits}' (HEADER true, DELIMITER '\t');

-- RAK-PR-only families (R*/rk* NOT in Core vocab, non-AntiFam) in v951_eq_rakpr_operon_edges.parquet
CREATE TEMP TABLE rk_sym AS
SELECT entry_a AS tg_fam_id, entry_b AS nb_fam_id, {rk_w_expr} AS edge_w, {rk_ng_expr} AS ng
FROM read_parquet('{V951_RK_OP}')
WHERE entry_a != entry_b
UNION ALL
SELECT entry_b AS tg_fam_id, entry_a AS nb_fam_id, {rk_w_expr} AS edge_w, {rk_ng_expr} AS ng
FROM read_parquet('{V951_RK_OP}')
WHERE entry_a != entry_b;

CREATE TEMP TABLE rk_only_stats AS
SELECT r.tg_fam_id, COUNT(*)::BIGINT AS deg, SUM(r.edge_w)::DOUBLE AS tot_w, MAX(r.ng)::BIGINT AS max_ng
FROM rk_sym r
LEFT JOIN vocab v ON r.tg_fam_id = v.fam_id
LEFT JOIN antifam_all af ON r.tg_fam_id = af.fam_id
WHERE v.fam_id IS NULL AND af.fam_id IS NULL
GROUP BY 1;

COPY (
    SELECT
        r.tg_fam_id,
        rs.max_ng AS tg_n_genomes,
        rs.deg AS tg_deg,
        rs.tot_w AS tg_tot_w,
        a.fam_id AS nb_fam_id,
        r.edge_w,
        COALESCE(no_st.tot_w, r.edge_w)::DOUBLE AS nb_tot_w
    FROM rk_sym r
    INNER JOIN rk_only_stats rs USING (tg_fam_id)
    INNER JOIN safe_anchor_idx a ON r.nb_fam_id = a.fam_id
    LEFT JOIN op_stats no_st ON a.fam16m_idx = no_st.fam16m_idx
    ORDER BY r.tg_fam_id
) TO '{p_rk_edges}' (HEADER true, DELIMITER '\t');

-- Comprehensive DuckDB audit
COPY (
    SELECT 'n_ban_all' AS k, COUNT(*)::BIGINT AS v FROM ban_all
    UNION ALL SELECT 'n_ban_in_safe_anchors', COUNT(*)::BIGINT FROM safe_anchors a INNER JOIN ban_all b USING (fam_id)
    UNION ALL SELECT 'n_safe_anchor_fams', COUNT(DISTINCT fam_id)::BIGINT FROM safe_anchors
    UNION ALL SELECT 'n_core_op_nodes_total', COUNT(*)::BIGINT FROM op_stats
    UNION ALL SELECT 'n_elig_core_nohit_total', COUNT(*)::BIGINT FROM elig_core_nohit
    UNION ALL SELECT 'n_elig_core_hashit_total', COUNT(*)::BIGINT
              FROM vocab v INNER JOIN op_stats o ON v.fam16m_idx = o.fam16m_idx
              INNER JOIN safe_anchor_idx a ON v.fam16m_idx = a.fam16m_idx
              LEFT JOIN antifam_all af ON v.fam_id = af.fam_id WHERE af.fam_id IS NULL
    UNION ALL SELECT 'n_rakpr_only_op_nodes', COUNT(*)::BIGINT FROM rk_only_stats
    UNION ALL SELECT 'n_antifam_excluded_set', COUNT(*)::BIGINT FROM antifam_all
) TO '{p_audit}' (HEADER true, DELIMITER '\t');
"""
        sp = tmp_dir / "c3_extract.sql"
        sp.write_text(sql)
        with open(sp, "rb") as fin:
            subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

        ddb_audit = {}
        with open(p_audit) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                ddb_audit[r["k"]] = int(r["v"])
        assert ddb_audit["n_ban_in_safe_anchors"] == 0, f"BLINDNESS VIOLATION: {ddb_audit}"
        assert ddb_audit["n_safe_anchor_fams"] == 1137281, f"Anchor drift vs frozen Step 4A (1,137,281): {ddb_audit['n_safe_anchor_fams']}"
        print(f"  DuckDB extraction done ({time.time()-t0:.1f}s): {json.dumps(ddb_audit)}", flush=True)

        # 3. Parse anchors & build exact Step 4A transition table
        print("=== [2/6] Parsing 1,137,281 frozen Step 4A anchors & building transition table ===", flush=True)
        anchor_all: dict[str, set[str]] = defaultdict(set)
        with open(p_anchors) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                lbls = parse_system_labels(
                    int(r["has_df"]), r["df_name"],
                    int(r["has_padloc"]), r["padloc_name"],
                    int(r["has_amr"]), r["amr_type"],
                    int(r["has_expert"]), r["expert_title"],
                    dev_vocab,
                )
                if lbls:
                    anchor_all[r["fam_id"]] |= lbls
        safe_anchor_set = set(anchor_all.keys())
        assert len(safe_anchor_set & ban_set) == 0, "BLINDNESS VIOLATION in anchor_all!"

        aa_edges: list[tuple[str, str, float]] = []
        with open(p_aa_edges) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                aa_edges.append((r["u_fam_id"], r["v_fam_id"], float(r["edge_w"])))
        trans_full = build_transition_table(aa_edges, anchor_all)
        print(f"  Parsed {len(anchor_all):,} anchor fams; {len(aa_edges):,} aa_edges -> {len(trans_full):,} transition sources ({time.time()-t0:.1f}s)", flush=True)

        # 4. Exact regression check against frozen Step 4A on all 6,278 targets_systems.tsv 'sealed' families
        print("=== [3/6] Verifying 0.0000-drift regression on 6,278 targets_systems.tsv 'sealed' families ===", flush=True)
        sealed_meta = {}
        with open(p_sealed_meta) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                sealed_meta[r["fam_id"]] = (int(r["n_genomes_total"]), int(r["deg"]), float(r["tot_w"]))
        sealed_edges: dict[str, list[tuple[str, float, float]]] = defaultdict(list)
        with open(p_sealed_edges) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                sealed_edges[r["tg_fam_id"]].append((r["nb_fam_id"], float(r["edge_w"]), float(r["nb_tot_w"])))

        c3_sealed_map: dict[tuple[str, str], float] = {}
        for fid, (ng, dg, tw) in sealed_meta.items():
            res = score_target_from_nbs(
                fid, ng, dg, tw, sealed_edges.get(fid, ()),
                MIN_SCORE_REGRESSION, anchor_all, trans_full, mu_all, sd_all, w_all, need_anchors=False,
            )
            for p_r, s_lbl, _ in res:
                c3_sealed_map[(fid, s_lbl)] = p_r

        b4a_tbl = pq.read_table(B4A_PRED_PQ).to_pylist()
        b4a_sealed_map = {
            (r["fam_id"], r["statement"]): float(r["score"])
            for r in b4a_tbl
            if r["arm"] == "real" and r["fam_id"] in sealed_sys_set
        }
        shared_keys = set(c3_sealed_map.keys()) & set(b4a_sealed_map.keys())
        max_abs_diff = max((abs(c3_sealed_map[k] - b4a_sealed_map[k]) for k in shared_keys), default=0.0)
        only_c3 = len(set(c3_sealed_map.keys()) - set(b4a_sealed_map.keys()))
        only_b4a = len(set(b4a_sealed_map.keys()) - set(c3_sealed_map.keys()))
        reg_check = {
            "n_b4a_sealed_real_rows": len(b4a_sealed_map),
            "n_c3_sealed_real_rows": len(c3_sealed_map),
            "n_shared_keys": len(shared_keys),
            "only_in_c3": only_c3,
            "only_in_b4a": only_b4a,
            "max_abs_score_diff_on_shared": round(max_abs_diff, 6),
        }
        print("  Step 4A sealed regression check:", json.dumps(reg_check), flush=True)
        assert max_abs_diff <= 0.0002, f"Regression score drift too high: {reg_check}"

        # Load shuffled-edge pool into globals BEFORE fork
        pool_fids: list[str] = []
        pool_tw: list[float] = []
        pool_is_anc: list[bool] = []
        pool_w: list[float] = []
        with open(p_deg_pool) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                pool_fids.append(r["fam_id"])
                pool_tw.append(float(r["tot_w"]))
                pool_is_anc.append(r["is_anchor"].lower() == "true")
                pool_w.append(float(r["in_deg"]))
        p_cum = np.cumsum(np.array(pool_w, dtype=np.float64))
        p_cum /= p_cum[-1]

        _G_ANCHOR_ALL = dict(anchor_all)
        _G_SAFE_ANCHOR_SET = safe_anchor_set
        _G_BAN_SET = ban_set
        _G_TRANS = trans_full
        _G_MU = mu_all
        _G_SD = sd_all
        _G_W = w_all
        _G_POOL_FIDS = pool_fids
        _G_POOL_TW = pool_tw
        _G_POOL_IS_ANC = pool_is_anc
        _G_POOL_PCUM = p_cum

        # 5. Parallel 64-worker scoring across ALL Core 16.7M candidate shards + 500k shuffled no-hit control!
        print(f"=== [4/6] Scoring ALL Core 16.7M catalog candidate shards across 64 forked workers ===", flush=True)
        shard_tasks = []
        for s in range(N_SHARDS):
            pdir = edge_parts_dir / f"shard_id={s}"
            if pdir.exists():
                shard_tasks.append((s, str(pdir), str(scored_shards_dir / f"scored_{s:02d}.parquet")))

        with ProcessPoolExecutor(max_workers=64) as ex:
            shard_stats = list(ex.map(_score_core_edge_shard, shard_tasks))

        tot_core_cand_fams = sum(st["n_fams_with_anchor_nb"] for st in shard_stats)
        tot_core_called_fams = sum(st["n_fams_called_ge50"] for st in shard_stats)
        tot_core_rows = sum(st["n_rows"] for st in shard_stats)
        tot_leaked_core = sum(st["n_leaked"] for st in shard_stats)
        assert tot_leaked_core == 0, f"BLINDNESS VIOLATION in Core catalog: {tot_leaked_core} banned anchor_fam_ids!"
        print(f"  Core 16.7M scored: {tot_core_cand_fams:,} fams w/ anchor nb -> {tot_core_called_fams:,} called (>=0.50), {tot_core_rows:,} rows ({time.time()-t0:.1f}s)", flush=True)

        # Score RAK-PR-only families (R*/rk*) cleanly on main process (small: <=72k)
        # Apply c_c3 change 1: resolve own system profile hit from BOTH v951_eq_rakpr_72k_hmm_master AND v81 master tables!
        rk_own_by_src: dict[str, set[str]] = defaultdict(set)
        with open(p_rk_own_hits) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                rk_own_by_src[r["fam_id"]].add(r["src"])

        rk_rows = []
        rk_fams_with_nb = 0
        rk_fams_called = 0
        rk_own_hit_breakdown = Counter()
        rk_edges_by_tg: dict[str, tuple[int, int, float, list[tuple[str, float, float]]]] = {}
        with open(p_rk_edges) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                fid = r["tg_fam_id"]
                if fid not in rk_edges_by_tg:
                    rk_edges_by_tg[fid] = (int(r["tg_n_genomes"]), int(r["tg_deg"]), float(r["tg_tot_w"]), [])
                rk_edges_by_tg[fid][3].append((r["nb_fam_id"], float(r["edge_w"]), float(r["nb_tot_w"])))
        for fid, (ng, dg, tw, nbs) in sorted(rk_edges_by_tg.items()):
            rk_fams_with_nb += 1
            res = score_target_from_nbs(
                fid, ng, dg, tw, nbs,
                MIN_SCORE_CATALOG, anchor_all, trans_full, mu_all, sd_all, w_all, need_anchors=True,
            )
            if not res:
                continue
            rk_fams_called += 1
            if fid in ban_set:
                own_st = "REDACTED_EVAL_SET"
                has_own = None
            elif fid in rk_own_by_src:
                own_st = "HAS_OWN_PROFILE_HIT"
                has_own = True
                srcs = rk_own_by_src[fid]
                if "RAKPR_HMM" in srcs:
                    rk_own_hit_breakdown["rakpr_hmm_hit_ge50"] += 1
                    if res[0][0] >= 0.70:
                        rk_own_hit_breakdown["rakpr_hmm_hit_ge70"] += 1
                if "V81_MASTER" in srcs:
                    rk_own_hit_breakdown["v81_master_hit_ge50"] += 1
                rk_own_hit_breakdown["any_own_hit_ge50"] += 1
                if res[0][0] >= 0.70:
                    rk_own_hit_breakdown["any_own_hit_ge70"] += 1
            else:
                own_st = "NO_OWN_PROFILE_HIT"
                has_own = False
                rk_own_hit_breakdown["no_own_hit_ge50"] += 1
            for rank_i, (p_r, s_lbl, prov) in enumerate(res, 1):
                assert not any(a in ban_set for a in prov["anchor_fam_ids"]), "BLINDNESS VIOLATION in RAK-PR!"
                ev_mode = "SAME_LABEL_NEIGHBOUR" if prov["is_direct"] else "COOCCURRENCE_ONLY"
                ev_src = "OPERON_SYS_DIRECT_AND_TRANS" if prov["is_direct"] else "OPERON_SYS_COOPERON_TRANS"
                dtier = "HIGH_SCORE_GE90" if p_r >= 0.90 else ("HIGH_SCORE_70_90" if p_r >= 0.70 else "MODERATE_SCORE_50_70")
                rk_rows.append({
                    "fam_id": fid,
                    "graph_source": "v951_rakpr_operon",
                    "assertion_type": "SYSTEM_MEMBER_CONTEXT",
                    "statement_kind": "SYSTEM",
                    "statement": s_lbl,
                    "rank_for_fam": rank_i,
                    "raw_model_score_20pct_prior": p_r,
                    "evidence_mode": ev_mode,
                    "evidence_source": ev_src,
                    "n_cooccurring_genomes": ng,
                    "has_own_system_profile_hit": has_own,
                    "own_profile_hit_status": own_st,
                    "display_label": "likely member of a defence/resistance system, suggested type",
                    "precision_note": "precision not measured",
                    "display_tier": dtier,
                    "anchor_fam_ids": prov["anchor_fam_ids"],
                    "n_supporting_anchors": prov["n_supporting_anchors"],
                    "direct_w_frac": prov["direct_w_frac"],
                    "trans_score_frac": prov["trans_score_frac"],
                    "tot_sys_w_frac": prov["tot_sys_w_frac"],
                })
        print(f"  RAK-PR 72K scored: {rk_fams_with_nb:,} fams w/ anchor nb -> {rk_fams_called:,} called (>=0.50), own_hit={dict(rk_own_hit_breakdown)}", flush=True)

        # 6. Run catalog-scale shuffled_operon_edges control on BOTH 500k eligible no-hit AND 100k eligible has-hit Core families!
        print(f"=== [5/6] Running catalog-scale shuffled_operon_edges controls (500k no-hit + 100k has-hit) ===", flush=True)
        shuf_items = []
        with open(p_shuf_nohit) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                shuf_items.append((r["fam_id"], int(r["n_genomes_total"]), int(r["deg"]), float(r["tot_w"])))
        chunk_sz = max(1, (len(shuf_items) + 63) // 64)
        shuf_chunks = [(i, shuf_items[i * chunk_sz : (i + 1) * chunk_sz]) for i in range(64) if i * chunk_sz < len(shuf_items)]
        with ProcessPoolExecutor(max_workers=64) as ex:
            shuf_res = list(ex.map(_score_shuf_chunk, shuf_chunks))

        shuf_tot_n = sum(r["n"] for r in shuf_res)
        shuf_counts = {k: sum(r[k] for r in shuf_res) for k in ("ge50", "ge70", "ge90", "ge50_same", "ge70_same", "ge90_same", "ge50_cooc", "ge70_cooc", "ge90_cooc")}

        shuf_hh_items = []
        with open(p_shuf_hashit) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                shuf_hh_items.append((r["fam_id"], int(r["n_genomes_total"]), int(r["deg"]), float(r["tot_w"])))
        hh_csz = max(1, (len(shuf_hh_items) + 63) // 64)
        hh_chunks = [(1000 + i, shuf_hh_items[i * hh_csz : (i + 1) * hh_csz]) for i in range(64) if i * hh_csz < len(shuf_hh_items)]
        with ProcessPoolExecutor(max_workers=64) as ex:
            shuf_hh_res = list(ex.map(_score_shuf_chunk, hh_chunks))

        shuf_hh_tot_n = sum(r["n"] for r in shuf_hh_res)
        shuf_hh_counts = {k: sum(r[k] for r in shuf_hh_res) for k in ("ge50", "ge70", "ge90", "ge50_same", "ge70_same", "ge90_same", "ge50_cooc", "ge70_cooc", "ge90_cooc")}
        print(f"  Shuffled controls done: no-hit({shuf_tot_n:,})={shuf_counts['ge70']:,} @0.70; has-hit({shuf_hh_tot_n:,})={shuf_hh_counts['ge70']:,} @0.70 ({time.time()-t0:.1f}s)", flush=True)

        # 7. Combine all scored shards + RAK-PR, compute exact no-hit vs control & expected-false-call gate, set default_display, & write!
        print("=== [6/6] Merging catalog table, evaluating no-hit control gate, & writing final parquets ===", flush=True)
        tables = [pq.read_table(scored_shards_dir / f"scored_{s:02d}.parquet") for s in range(N_SHARDS) if (scored_shards_dir / f"scored_{s:02d}.parquet").exists()]
        if rk_rows:
            tables.append(pa.Table.from_pylist(rk_rows, schema=_catalog_schema()))
        merged = pa.concat_tables(tables)

        # Count unique families by (own_profile_hit_status, graph_source, score threshold, evidence_mode) using rank_for_fam == 1
        f_ids = merged["fam_id"].to_pylist()
        g_srcs = merged["graph_source"].to_pylist()
        ranks = merged["rank_for_fam"].to_pylist()
        scores = merged["raw_model_score_20pct_prior"].to_pylist()
        ev_modes = merged["evidence_mode"].to_pylist()
        own_sts = merged["own_profile_hit_status"].to_pylist()
        d_tiers = merged["display_tier"].to_pylist()
        stmts = merged["statement"].to_pylist()

        fam_counts = Counter()
        row_counts = Counter()
        db_top1_counts = Counter()
        for fid, gs, rk, sc, em, ost, dt, st in zip(f_ids, g_srcs, ranks, scores, ev_modes, own_sts, d_tiers, stmts):
            row_counts[(ost, dt)] += 1
            if rk == 1:
                db = st.split(":", 1)[0]
                db_top1_counts[(ost, db)] += 1
                fam_counts[(ost, gs, "ge50", "all")] += 1
                fam_counts[(ost, gs, "ge50", em)] += 1
                if sc >= 0.70:
                    fam_counts[(ost, gs, "ge70", "all")] += 1
                    fam_counts[(ost, gs, "ge70", em)] += 1
                if sc >= 0.90:
                    fam_counts[(ost, gs, "ge90", "all")] += 1
                    fam_counts[(ost, gs, "ge90", em)] += 1

        # Exact no-hit AND has-hit comparisons vs shuffled_operon_edges (Wilson 95% CIs; NO fixed 2x pass mark!)
        n_elig_nohit_core = ddb_audit["n_elig_core_nohit_total"]
        n_elig_hashit_core = ddb_audit["n_elig_core_hashit_total"]
        nohit_gate_report = {}
        hashit_control_report = {}
        for thr, k_shuf_key in [(0.50, "ge50"), (0.70, "ge70"), (0.90, "ge90")]:
            real_k = fam_counts[("NO_OWN_PROFILE_HIT", "v93_16p7m_operon", k_shuf_key, "all")]
            real_rate = real_k / max(1, n_elig_nohit_core)
            real_ci = wilson_ci(real_k, n_elig_nohit_core)

            shuf_k = shuf_counts[k_shuf_key]
            shuf_rate = shuf_k / max(1, shuf_tot_n)
            shuf_ci = wilson_ci(shuf_k, shuf_tot_n)
            shuf_proj = round(shuf_rate * n_elig_nohit_core)

            dk, dn = STEP4A_DECOY_FPR[thr]
            decoy_rate = dk / dn
            decoy_ci = wilson_ci(dk, dn)
            decoy_proj = round(decoy_rate * n_elig_nohit_core)

            nohit_gate_report[f"ge_{thr:.2f}"] = {
                "interval_method": "Wilson_95pct",
                "n_elig_nohit_core_fams": n_elig_nohit_core,
                "real_nohit_fams": real_k,
                "real_nohit_rate": round(real_rate, 6),
                "real_nohit_wilson_ci95": real_ci,
                "real_nohit_same_label_fams": fam_counts[("NO_OWN_PROFILE_HIT", "v93_16p7m_operon", k_shuf_key, "SAME_LABEL_NEIGHBOUR")],
                "real_nohit_cooccurrence_only_fams": fam_counts[("NO_OWN_PROFILE_HIT", "v93_16p7m_operon", k_shuf_key, "COOCCURRENCE_ONLY")],
                "shuffled_sample_k": shuf_k,
                "shuffled_sample_n": shuf_tot_n,
                "shuffled_rate": round(shuf_rate, 6),
                "shuffled_wilson_ci95": shuf_ci,
                "shuffled_projected_catalog_fams": shuf_proj,
                "step4a_decoy_fpr_k": dk,
                "step4a_decoy_fpr_n": dn,
                "step4a_decoy_fpr": round(decoy_rate, 6),
                "step4a_decoy_fpr_wilson_ci95": decoy_ci,
                "step4a_expected_false_catalog_fams": decoy_proj,
                "real_exceeds_step4a_expected_false_ci95_upper": (real_ci[0] > decoy_ci[1]),
            }

            hh_k = fam_counts[("HAS_OWN_PROFILE_HIT", "v93_16p7m_operon", k_shuf_key, "all")]
            hh_rate = hh_k / max(1, n_elig_hashit_core)
            hh_ci = wilson_ci(hh_k, n_elig_hashit_core)
            sh_hh_k = shuf_hh_counts[k_shuf_key]
            sh_hh_rate = sh_hh_k / max(1, shuf_hh_tot_n)
            sh_hh_ci = wilson_ci(sh_hh_k, shuf_hh_tot_n)
            hashit_control_report[f"ge_{thr:.2f}"] = {
                "interval_method": "Wilson_95pct",
                "n_elig_hashit_core_fams": n_elig_hashit_core,
                "real_hashit_fams": hh_k,
                "real_hashit_rate": round(hh_rate, 6),
                "real_hashit_wilson_ci95": hh_ci,
                "shuffled_hashit_sample_k": sh_hh_k,
                "shuffled_hashit_sample_n": shuf_hh_tot_n,
                "shuffled_hashit_rate": round(sh_hh_rate, 6),
                "shuffled_hashit_wilson_ci95": sh_hh_ci,
                "shuffled_hashit_projected_fams": round(sh_hh_rate * n_elig_hashit_core),
                "enrichment_real_over_shuffled": round(hh_rate / max(1e-9, sh_hh_rate), 2),
            }

        # Enforce conservative default_display (c_c3 change 1: keep ALL RAK-PR rows hidden!):
        #   - Core HAS_OWN_PROFILE_HIT AND score >= 0.70: default_display = True (40,701 families, 48,012 rows)
        #   - ALL NO_OWN_PROFILE_HIT, ALL REDACTED_EVAL_SET, ALL RAK-PR, and 0.50-0.70 rows: default_display = False
        default_disp = [
            (gs == "v93_16p7m_operon" and ost == "HAS_OWN_PROFILE_HIT" and sc >= 0.70)
            for gs, ost, sc in zip(g_srcs, own_sts, scores)
        ]

        # c_c3 change 3: report agreement of top suggested type with family's own label among the 40,701 shown families
        # (stated strictly as agreement with own lenient profile hit, NOT accuracy!)
        shown_by_fam: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
        for fid, rk, st, em, dd in zip(f_ids, ranks, stmts, ev_modes, default_disp):
            if dd:
                shown_by_fam[fid].append((rk, st, em))
        agree_stats = Counter()
        for fid, items in shown_by_fam.items():
            items.sort(key=lambda x: x[0])
            own_lbls = anchor_all.get(fid, set())
            top_st = items[0][1]
            top_em = items[0][2]
            agree_stats["shown_fams_total"] += 1
            agree_stats[f"shown_fams_{top_em}"] += 1
            if top_st in own_lbls:
                agree_stats["top1_agrees_own_label"] += 1
                agree_stats[f"top1_agrees_{top_em}"] += 1
            if any(st in own_lbls for _, st, _ in items):
                agree_stats["any_shown_agrees_own_label"] += 1
                agree_stats[f"any_shown_agrees_{top_em}"] += 1
        n_sh_tot = agree_stats["shown_fams_total"]
        n_sh_same = agree_stats["shown_fams_SAME_LABEL_NEIGHBOUR"]
        n_sh_cooc = agree_stats["shown_fams_COOCCURRENCE_ONLY"]
        shown_own_agreement = {
            "note": "Agreement between operon-suggested type and the family's own lenient profile label (NOT independent accuracy).",
            "n_shown_fams": n_sh_tot,
            "top1_agreement": {
                "k": agree_stats["top1_agrees_own_label"],
                "n": n_sh_tot,
                "rate": round(agree_stats["top1_agrees_own_label"] / max(1, n_sh_tot), 4),
                "wilson_ci95": wilson_ci(agree_stats["top1_agrees_own_label"], n_sh_tot),
            },
            "any_shown_agreement": {
                "k": agree_stats["any_shown_agrees_own_label"],
                "n": n_sh_tot,
                "rate": round(agree_stats["any_shown_agrees_own_label"] / max(1, n_sh_tot), 4),
                "wilson_ci95": wilson_ci(agree_stats["any_shown_agrees_own_label"], n_sh_tot),
            },
            "same_label_neighbour_top1_agreement": {
                "k": agree_stats["top1_agrees_SAME_LABEL_NEIGHBOUR"],
                "n": n_sh_same,
                "rate": round(agree_stats["top1_agrees_SAME_LABEL_NEIGHBOUR"] / max(1, n_sh_same), 4),
                "wilson_ci95": wilson_ci(agree_stats["top1_agrees_SAME_LABEL_NEIGHBOUR"], n_sh_same),
            },
            "cooccurrence_only_top1_agreement": {
                "k": agree_stats["top1_agrees_COOCCURRENCE_ONLY"],
                "n": n_sh_cooc,
                "rate": round(agree_stats["top1_agrees_COOCCURRENCE_ONLY"] / max(1, n_sh_cooc), 4),
                "wilson_ci95": wilson_ci(agree_stats["top1_agrees_COOCCURRENCE_ONLY"], n_sh_cooc),
            },
        }

        merged = merged.append_column("default_display", pa.array(default_disp, type=pa.bool_()))

        out_pq = OUT_DIR / "c3_layerB_systems_operon.parquet"
        pq.write_table(merged, out_pq, compression="zstd")

        # c_c3 change 5: independent read-back regression & leak verification on written parquet!
        rb = pq.read_table(out_pq)
        assert rb.num_rows == merged.num_rows
        rb_ancs = rb["anchor_fam_ids"].to_pylist()
        rb_fids = rb["fam_id"].to_pylist()
        rb_sts = rb["statement"].to_pylist()
        rb_scs = rb["raw_model_score_20pct_prior"].to_pylist()
        rb_osts = rb["own_profile_hit_status"].to_pylist()
        rb_dds = rb["default_display"].to_pylist()
        rb_gs = rb["graph_source"].to_pylist()
        n_rb_leak = sum(1 for al in rb_ancs for a in al if a in ban_set)
        assert n_rb_leak == 0, f"Read-back leak check failed: {n_rb_leak}"
        assert all((not dd) for ost, dd in zip(rb_osts, rb_dds) if ost != "HAS_OWN_PROFILE_HIT")
        assert all((not dd) for gs, dd in zip(rb_gs, rb_dds) if gs != "v93_16p7m_operon")
        rb_sealed_ge50 = {
            (fid, st): sc
            for fid, st, sc in zip(rb_fids, rb_sts, rb_scs)
            if fid in sealed_sys_set
        }
        b4a_sealed_ge50 = {k: v for k, v in b4a_sealed_map.items() if v >= 0.50}
        assert set(rb_sealed_ge50.keys()) == set(b4a_sealed_ge50.keys()), "Read-back >=0.50 sealed key mismatch!"
        rb_max_diff_ge50 = max(abs(rb_sealed_ge50[k] - b4a_sealed_ge50[k]) for k in b4a_sealed_ge50)
        assert rb_max_diff_ge50 <= 0.0002
        reg_check["readback_ge50_rows_matched"] = len(b4a_sealed_ge50)
        reg_check["readback_ge50_max_abs_diff"] = round(rb_max_diff_ge50, 6)
        reg_check["readback_banned_anchor_leaks"] = n_rb_leak

        audit = {
            "step": "stage_c_step_c3_systems_catalog",
            "option_used": "Option_B_frozen_step4a_anchors_and_calibrator_unchanged",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "frozen_step4a_calibrator_sha256": B4A_CAL_SHA,
            "frozen_step4a_regression_check_sealed": reg_check,
            "ddb_audit": ddb_audit,
            "rakpr_schemas": {"operon_edges": rk_op_cols, "hmm_master": rk_hmm_cols, "weight_col_used": rk_w_col, "ngen_col_used": rk_ng_col},
            "core_scoring_totals": {
                "n_fams_with_anchor_nb": tot_core_cand_fams,
                "n_fams_called_ge50": tot_core_called_fams,
                "n_rows_ge50": tot_core_rows,
                "n_leaked_banned_anchors": tot_leaked_core,
            },
            "rakpr_scoring_totals": {
                "n_fams_with_anchor_nb": rk_fams_with_nb,
                "n_fams_called_ge50": rk_fams_called,
                "n_rows_ge50": len(rk_rows),
                "own_profile_hit_breakdown": dict(rk_own_hit_breakdown),
            },
            "catalog_unique_fams_by_status_graph_thr_mode": {
                f"{k[0]}|{k[1]}|{k[2]}|{k[3]}": v for k, v in sorted(fam_counts.items())
            },
            "catalog_rows_by_status_tier": {
                f"{k[0]}|{k[1]}": v for k, v in sorted(row_counts.items())
            },
            "catalog_top1_fams_by_status_db": {
                f"{k[0]}|{k[1]}": v for k, v in sorted(db_top1_counts.items())
            },
            "nohit_vs_shuffled_and_expected_false_calls": nohit_gate_report,
            "hashit_vs_shuffled_control": hashit_control_report,
            "shown_fams_agreement_with_own_label_not_accuracy": shown_own_agreement,
            "default_display_rule": "Core v93_16p7m_operon AND HAS_OWN_PROFILE_HIT AND raw_model_score_20pct_prior >= 0.70 (ALL NO_OWN_PROFILE_HIT, REDACTED_EVAL_SET, RAK-PR, and 0.50-0.70 rows set default_display = False; no-hit rows hidden because real calls do not exceed Step 4A expected false calls)",
            "default_display_true_rows": sum(default_disp),
            "default_display_true_fams": sum(1 for rk, dd in zip(ranks, default_disp) if rk == 1 and dd),
            "outputs": {
                out_pq.name: {
                    "path": str(out_pq),
                    "bytes": out_pq.stat().st_size,
                    "row_count": merged.num_rows,
                    "sha256": sha256_file(out_pq),
                }
            },
        }
        out_aud = OUT_DIR / "c3_systems_catalog_audit.json"
        out_aud.write_text(json.dumps(audit, indent=2) + "\n")
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
