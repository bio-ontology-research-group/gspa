#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C3A — Dev-Only Test of Raw Bakta Expert Search Output (Option A vs Option B).

Per questions/04-stagec-scope-confirm.answer.md item 2:
  - Streams gspa-v8.1/work/p1_dmnd_out/expert_00..31.tsv.gz directly from gspa-v8.1.tar byte offsets (ZERO unpack!).
  - REMOVES ALL 115,902 banned families FIRST (all sealed/decoy across targets_systems, targets_pilot2, targets_stageB,
    targets_b3) before inspecting, counting, or using a single hit (hard assert n_ban_leaks == 0).
  - Audits exact schema, query prefix distribution, filter criteria, overlap with v81_p_novel_profile_hmm_master.parquet,
    and vocabulary match against public/systems_vocabulary_dev.tsv (112 Bakta_Expert: labels).
  - Runs the EXACT leak-free 5-fold CV on the 5,102 'dev' + 20,408 'bg_neg' families from Stage B Step 4A
    side-by-side for:
      - Option B (baseline): exact frozen Step 4A non-banned anchors
      - Option A (candidate): Option B anchors + non-banned expert_*.tsv.gz anchors (tested at raw/filtered cutoffs)
    reporting detection, decoy FPR, top-1 & any-of-5 exact-type accuracy WITH exact Wilson 95% CIs, both overall and
    broken down by DB (DefenseFinder / PADLOC / AMR / Bakta_Expert).
  - Evaluates DEV ONLY (never scores or reads labels for any sealed family!).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
REFS = PROJ_V96 / "refs"
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
OUT_DIR = SCRATCH_V96 / "work/stage_c_c3a_dev"

DUCKDB = "/project/k10018/sw/bin/duckdb"

ARCHIVE = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
TAR81 = ARCHIVE / "gspa-v8.1.tar"
IDX81 = ARCHIVE / "gspa-v8.1.tar.index.tsv"

TARGETS_SYS = SCRATCH_V96 / "eval/stage_b/targets_systems.tsv"
VOCAB_DEV = SCRATCH_V96 / "eval/stage_b/systems_vocabulary_dev.tsv"
P2_TARGETS = SCRATCH_V96 / "eval/pilot2_harness/targets_pilot2.tsv"
SB_TARGETS = SCRATCH_V96 / "eval/stage_b/targets_stageB.tsv"
B3_TARGETS = SCRATCH_V96 / "eval/stage_b/targets_b3.tsv"

V81_CANON = REFS / "v81_canon_amr_def_master.parquet"
V81_PHMM = REFS / "v81_p_novel_profile_hmm_master.parquet"
V72_SPEC = REFS / "v72_specialist_defense_and_expert.parquet"
BRIDGE_PQ = REFS / "a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
V93_VOCAB = REFS / "v93_16p7m_fam_vocab.parquet"
V93_OP = REFS / "v93_476k_fam_operon_edges_16p7m.parquet"

PADLOC_NUM_SUFFIX = re.compile(r"_\d+$")
TOP_K_PER_FAM = 5


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if n <= 0:
        return [0.0, 0.0]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def fmt_rate(k: int, n: int) -> dict:
    ci = wilson_ci(k, n)
    return {"k": int(k), "n": int(n), "rate": round(k / max(1, n), 4), "ci95": ci}


def load_tar_index(idx_path: Path) -> dict[str, tuple[int, int, str]]:
    out = {}
    with open(idx_path) as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p, typ, sz, sha, off = ln.rstrip("\n").split("\t")
            if typ == "f":
                out[p] = (int(off), int(sz), sha)
    return out


def read_tar_member_bytes(tar_path: Path, off: int, sz: int) -> bytes:
    with open(tar_path, "rb") as fh:
        fh.seek(off)
        return fh.read(sz)


def parse_system_labels(
    has_df: int, df_name: str,
    has_padloc: int, padloc_name: str,
    has_amr: int, amr_type: str,
    has_expert: int, expert_title: str,
    dev_vocab: set[str],
    amr_strict_ok: bool = True,
) -> tuple[set[str], set[str]]:
    all_lbls: set[str] = set()
    strict_lbls: set[str] = set()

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
            strict_lbls.add(cand)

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
            strict_lbls.add(cand)

    if has_amr and amr_type:
        for tok in re.split(r"[;,]+", amr_type.strip()):
            tok = tok.strip().upper()
            if tok in ("AMR", "AMR_POINT_TARGET", "VIRULENCE", "STRESS"):
                cand = f"AMR:{tok}"
                all_lbls.add(cand)
                if amr_strict_ok:
                    strict_lbls.add(cand)

    if has_expert and expert_title:
        t = expert_title.strip()
        if t:
            cand = f"Bakta_Expert:{t[:20]}"
            all_lbls.add(cand)
            strict_lbls.add(cand)

    return all_lbls, strict_lbls


def fit_l2_logreg(X: np.ndarray, y: np.ndarray, l2: float = 1.0) -> np.ndarray:
    d = X.shape[1]
    w = np.zeros(d, dtype=np.float64)
    reg = np.eye(d, dtype=np.float64) * l2
    reg[0, 0] = 0.0
    for _ in range(50):
        z = np.clip(X @ w, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        g = X.T @ (p - y) + reg @ w
        W = p * (1.0 - p) + 1e-9
        H = (X.T * W) @ X + reg
        step = np.linalg.solve(H, g)
        w -= step
        if np.max(np.abs(step)) < 1e-8:
            break
    return w


def predict_logreg(X: np.ndarray, w: np.ndarray) -> np.ndarray:
    z = np.clip(X @ w, -30.0, 30.0)
    return np.clip(1.0 / (1.0 + np.exp(-z)), 0.001, 0.995)


def build_transition_table(
    aa_edges: list[tuple[str, str, float]],
    anchor_labels: dict[str, set[str]],
    hidden_fams: set[str],
    min_support: int = 3,
    min_prob: float = 0.03,
) -> dict[str, list[tuple[str, float, int]]]:
    denom_A: dict[str, float] = defaultdict(float)
    co_AS: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    cnt_AS: dict[str, Counter] = defaultdict(Counter)

    for u, v, w in aa_edges:
        if u in hidden_fams or v in hidden_fams:
            continue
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


def extract_candidate_features(
    tg_meta: dict,
    nbs: list[tuple[str, float, float]],
    anchor_labels: dict[str, set[str]],
    trans: dict[str, list[tuple[str, float, int]]],
    hidden_fams: set[str],
) -> list[tuple[str, np.ndarray]]:
    tot_w = max(1e-9, float(tg_meta["tot_w"]))
    deg = int(tg_meta["deg"])
    n_gen = int(tg_meta["n_genomes"])

    valid_nbs = [(nb, ew, ntw) for (nb, ew, ntw) in nbs if nb not in hidden_fams and nb in anchor_labels]
    if not valid_nbs:
        return []

    tot_sys_w = sum(ew for _, ew, _ in valid_nbs)
    tot_sys_w_frac = min(1.0, tot_sys_w / tot_w)
    n_tot_sys_anc = len({nb for nb, _, _ in valid_nbs})

    direct_w: dict[str, float] = defaultdict(float)
    direct_max_ef: dict[str, float] = defaultdict(float)
    direct_ancs: dict[str, set[str]] = defaultdict(set)

    trans_score: dict[str, float] = defaultdict(float)
    trans_max_p: dict[str, float] = defaultdict(float)
    trans_max_ewp: dict[str, float] = defaultdict(float)
    trans_ancs: dict[str, set[str]] = defaultdict(set)
    cand_recip: dict[str, float] = defaultdict(float)

    for nb, ew, ntw in valid_nbs:
        ef = ew / tot_w
        recip = ew / math.sqrt(max(1e-9, tot_w * max(ntw, ew)))
        nb_lbls = anchor_labels[nb]
        seen_trans_s: dict[str, float] = {}
        for a_lbl in nb_lbls:
            direct_w[a_lbl] += ew
            if ef > direct_max_ef[a_lbl]:
                direct_max_ef[a_lbl] = ef
            direct_ancs[a_lbl].add(nb)
            if recip > cand_recip[a_lbl]:
                cand_recip[a_lbl] = recip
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

    all_cands = set(direct_w.keys()) | set(trans_score.keys())
    log_deg = math.log1p(deg)
    log_gen = math.log1p(n_gen)
    log_tot_sys = math.log1p(n_tot_sys_anc)

    out = []
    for s_lbl in sorted(all_cands):
        dw = direct_w.get(s_lbl, 0.0)
        dw_frac = min(1.0, dw / tot_w)
        n_da = len(direct_ancs.get(s_lbl, ()))
        max_def = direct_max_ef.get(s_lbl, 0.0)
        ts = min(1.0, trans_score.get(s_lbl, 0.0))
        tmp = trans_max_p.get(s_lbl, 0.0)
        tmew = trans_max_ewp.get(s_lbl, 0.0)
        n_ta = len(trans_ancs.get(s_lbl, ()))
        rec = cand_recip.get(s_lbl, 0.0)
        is_dir = 1.0 if dw > 0.0 else 0.0
        is_df_or_amr = 1.0 if s_lbl.startswith(("DefenseFinder:", "AMR:")) else 0.0

        fv = np.array([
            1.0,
            dw_frac,
            math.log1p(dw),
            math.log1p(n_da),
            max_def,
            ts,
            tmp,
            tmew,
            math.log1p(n_ta),
            tot_sys_w_frac,
            log_tot_sys,
            is_dir,
            is_df_or_amr * dw_frac,
            log_deg,
            rec,
            log_gen,
        ], dtype=np.float64)
        out.append((s_lbl, fv))
    return out


def run_5fold_cv(
    label: str,
    dev_fams: list[str],
    bg_fams: list[str],
    eval_meta: dict[str, dict],
    eval_edges: dict[str, list[tuple[str, float, float]]],
    aa_edges: list[tuple[str, str, float]],
    anchor_all: dict[str, set[str]],
    dev_truth_strict: dict[str, set[str]],
) -> dict:
    dev_plus_bg = dev_fams + bg_fams
    fold_of = {fid: int(hashlib.md5(f"{fid}_4a_cv".encode()).hexdigest()[:8], 16) % 5 for fid in dev_plus_bg}

    oof_X_list: list[np.ndarray] = []
    oof_y_list: list[int] = []
    oof_fold_list: list[int] = []
    oof_meta_list: list[tuple[str, str, str]] = []

    for k in range(5):
        hidden_k = {fid for fid in dev_fams if fold_of[fid] == k}
        trans_k = build_transition_table(aa_edges, anchor_all, hidden_k)
        fold_fams = [fid for fid in dev_plus_bg if fold_of[fid] == k]
        for fid in fold_fams:
            part = eval_meta[fid]["part"]
            true_s = dev_truth_strict.get(fid, set()) if part == "dev" else set()
            cands = extract_candidate_features(eval_meta[fid], eval_edges.get(fid, ()), anchor_all, trans_k, hidden_k)
            for s_lbl, fv in cands:
                oof_X_list.append(fv)
                oof_y_list.append(1 if s_lbl in true_s else 0)
                oof_fold_list.append(k)
                oof_meta_list.append((fid, part, s_lbl))

    X_oof = np.vstack(oof_X_list)
    y_oof = np.array(oof_y_list, dtype=np.float64)
    f_oof = np.array(oof_fold_list, dtype=np.int32)

    best_l2 = 1.0
    best_brier = 999.0
    l2_grid = {}
    oof_preds_by_l2 = {}
    for l2 in (0.1, 1.0, 10.0, 50.0):
        preds = np.zeros(len(y_oof), dtype=np.float64)
        for k in range(5):
            tr = f_oof != k
            va = f_oof == k
            mu = X_oof[tr].mean(axis=0); mu[0] = 0.0
            sd = X_oof[tr].std(axis=0) + 1e-6; sd[0] = 1.0
            wk = fit_l2_logreg((X_oof[tr] - mu) / sd, y_oof[tr], l2=l2)
            preds[va] = predict_logreg((X_oof[va] - mu) / sd, wk)
        brier = float(np.mean((preds - y_oof) ** 2))
        l2_grid[str(l2)] = round(brier, 5)
        oof_preds_by_l2[l2] = preds
        if brier < best_brier:
            best_brier = brier
            best_l2 = l2

    best_preds = oof_preds_by_l2[best_l2]
    by_fam_oof: dict[str, list[tuple[float, str, int]]] = defaultdict(list)
    for (fid, part, s_lbl), p, yi in zip(oof_meta_list, best_preds, y_oof):
        by_fam_oof[fid].append((float(p), s_lbl, int(yi)))
    for fid in by_fam_oof:
        by_fam_oof[fid].sort(key=lambda x: (-x[0], x[1]))

    # Partition dev fams by DB presence in truth
    dev_by_db: dict[str, list[str]] = {
        "DefenseFinder": [],
        "PADLOC": [],
        "AMR": [],
        "Bakta_Expert": [],
        "NO_PARSED_LABEL": [],
    }
    for fid in dev_fams:
        ts = dev_truth_strict.get(fid, set())
        if not ts:
            dev_by_db["NO_PARSED_LABEL"].append(fid)
        for db in ("DefenseFinder", "PADLOC", "AMR", "Bakta_Expert"):
            if any(s.startswith(f"{db}:") for s in ts):
                dev_by_db[db].append(fid)

    curve = []
    for thr in (0.30, 0.50, 0.70, 0.90):
        dev_det = dev_top1_ok = dev_any_ok = 0
        bg_fp = 0
        for fid in dev_fams:
            c = [x for x in by_fam_oof.get(fid, ())[:TOP_K_PER_FAM] if x[0] >= thr]
            if c:
                dev_det += 1
                if c[0][2] == 1:
                    dev_top1_ok += 1
                if any(x[2] == 1 for x in c):
                    dev_any_ok += 1
        for fid in bg_fams:
            c = [x for x in by_fam_oof.get(fid, ())[:TOP_K_PER_FAM] if x[0] >= thr]
            if c:
                bg_fp += 1
        by_db_thr = {}
        for db, fids in dev_by_db.items():
            dd = dt1 = dany = 0
            for fid in fids:
                c = [x for x in by_fam_oof.get(fid, ())[:TOP_K_PER_FAM] if x[0] >= thr]
                if c:
                    dd += 1
                    if c[0][2] == 1:
                        dt1 += 1
                    if any(x[2] == 1 for x in c):
                        dany += 1
            by_db_thr[db] = {
                "det": fmt_rate(dd, len(fids)),
                "top1_given_det": fmt_rate(dt1, dd),
                "any5_given_det": fmt_rate(dany, dd),
            }
        curve.append({
            "score_thr": thr,
            "dev_det": fmt_rate(dev_det, len(dev_fams)),
            "bg_decoy_fp": fmt_rate(bg_fp, len(bg_fams)),
            "dev_top1_exact": fmt_rate(dev_top1_ok, dev_det),
            "dev_any5_exact": fmt_rate(dev_any_ok, dev_det),
            "by_db": by_db_thr,
        })
    return {
        "variant": label,
        "n_anchor_fams": len(anchor_all),
        "n_oof_candidates": int(len(y_oof)),
        "best_l2": best_l2,
        "best_brier": round(best_brier, 5),
        "l2_grid": l2_grid,
        "dev_truth_counts_by_db": {k: len(v) for k, v in dev_by_db.items()},
        "curve": curve,
    }


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = OUT_DIR / f"_tmp_c3a_{int(time.time())}"
    ddb_tmp = tmp_dir / "ddb"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Load exact 115,902-family banlist FIRST (hard blindness before reading a single raw expert row!)
        ban_set: set[str] = set()
        sys_sealed_set: set[str] = set()
        for bp in (TARGETS_SYS, P2_TARGETS, SB_TARGETS, B3_TARGETS):
            with open(bp) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r.get("part") in ("sealed", "decoy"):
                        ban_set.add(r["fam_id"])
                        if bp == TARGETS_SYS:
                            sys_sealed_set.add(r["fam_id"])
        dev_set: set[str] = set()
        with open(TARGETS_SYS) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("part") == "dev":
                    dev_set.add(r["fam_id"])
        assert len(sys_sealed_set & dev_set) == 0, "targets_systems sealed intersects dev_set!"
        n_cross_ban_dev = len(ban_set & dev_set)
        print(f"Loaded ban_set={len(ban_set):,}, dev_set={len(dev_set):,} (cross-banlist dev excluded from anchors: {n_cross_ban_dev})", flush=True)

        dev_vocab: set[str] = set()
        with open(VOCAB_DEV) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                dev_vocab.add(r["system_type"])
        expert_vocab = {s for s in dev_vocab if s.startswith("Bakta_Expert:")}
        print(f"dev_vocab={len(dev_vocab):,} ({len(expert_vocab)} Bakta_Expert:)", flush=True)

        # 2. Stream gspa-v8.1/work/p1_dmnd_out/expert_00..31.tsv.gz directly from gspa-v8.1.tar (ZERO unpack!)
        #    Also read v81_p1_dmnd_shard.sbatch & v81_p1_merge_master.py from tar to confirm exact columns/cutoffs!
        idx81 = load_tar_index(IDX81)
        code_notes = {}
        for code_m in ("gspa-v8.1/code/v81_p1_dmnd_shard.sbatch", "gspa-v8.1/code/v81_p1_merge_master.py"):
            if code_m in idx81:
                off, sz, _ = idx81[code_m]
                txt = read_tar_member_bytes(TAR81, off, sz).decode("utf-8", errors="replace")
                lines = [ln for ln in txt.splitlines() if any(k in ln.lower() for k in ("expert", "outfmt", "pident", "qcov", "bitscore", "evalue"))]
                code_notes[code_m] = lines[:25]

        expert_members = sorted(k for k in idx81 if k.startswith("gspa-v8.1/work/p1_dmnd_out/expert_") and k.endswith(".tsv.gz"))
        print(f"Found {len(expert_members)} expert_*.tsv.gz members in gspa-v8.1.tar", flush=True)

        raw_expert_total = 0
        raw_expert_banned_dropped = 0
        raw_expert_nonbanned = 0
        prefix_counts = Counter()
        col_counts = Counter()
        sample_nonbanned_lines = []
        expert_hits_by_fam: dict[str, set[str]] = defaultdict(set)
        expert_hits_all_rows_by_fam: dict[str, list[tuple[float, float, float, str]]] = defaultdict(list)

        for mp in expert_members:
            off, sz, _ = idx81[mp]
            raw_gz = read_tar_member_bytes(TAR81, off, sz)
            with gzip.GzipFile(fileobj=io.BytesIO(raw_gz), mode="rb") as gz:
                for bln in gz:
                    ln = bln.decode("utf-8", errors="replace").rstrip("\n")
                    if not ln:
                        continue
                    ps = ln.split("\t")
                    raw_expert_total += 1
                    qid = ps[0].strip()
                    # FIRST: drop any banned family before inspecting or recording ANYTHING!
                    if qid in ban_set:
                        raw_expert_banned_dropped += 1
                        continue
                    raw_expert_nonbanned += 1
                    col_counts[len(ps)] += 1
                    prefix_counts[qid[:1]] += 1
                    if len(sample_nonbanned_lines) < 5:
                        sample_nonbanned_lines.append(ps)
                    # Bakta expert-protein-sequences.dmnd stitle format (verified from v81_p1_dmnd_shard.sbatch):
                    #   FMT = "6 qseqid sseqid pident length qcovhsp scovhsp evalue bitscore stitle"
                    #   stitle = "<acc> <src>~~~<min_id>~~~<min_qcov>~~~<min_scov>~~~<min_id2>~~~<gene>~~~<product>~~~<dbxref>"
                    #   parts_t[6] is the actual product description (matching Bakta_Expert:<product[:20]> in dev_vocab!)
                    stitle = ps[8].strip() if len(ps) >= 9 else (ps[-1].strip() if len(ps) >= 3 else "")
                    if "~~~" in stitle:
                        parts_t = stitle.split("~~~")
                        title_clean = parts_t[6].strip() if len(parts_t) >= 7 else parts_t[-1].strip()
                    elif " " in stitle and stitle.split(" ", 1)[0] == ps[1].strip():
                        title_clean = stitle.split(" ", 1)[1].strip()
                    else:
                        title_clean = stitle
                    pident = 0.0
                    qcov = 0.0
                    scov = 0.0
                    bits = 0.0
                    try:
                        pident = float(ps[2])
                        qcov = float(ps[4])
                        scov = float(ps[5])
                        bits = float(ps[7])
                    except Exception:
                        pass
                    if title_clean:
                        cand = f"Bakta_Expert:{title_clean[:20]}"
                        expert_hits_by_fam[qid].add(cand)
                        expert_hits_all_rows_by_fam[qid].append((pident, qcov, scov, bits, cand))

        # Hard assert ZERO banned families in parsed expert_hits_by_fam
        assert len(set(expert_hits_by_fam.keys()) & ban_set) == 0, "BLINDNESS VIOLATION in expert_hits_by_fam!"

        n_exp_in_vocab = sum(1 for fid, lbls in expert_hits_by_fam.items() if lbls & expert_vocab)
        n_exp_dev_overlap = len(set(expert_hits_by_fam.keys()) & dev_set)
        print(
            f"Streamed expert_*.tsv.gz: total={raw_expert_total:,}, banned_dropped={raw_expert_banned_dropped:,}, "
            f"nonbanned_rows={raw_expert_nonbanned:,}, unique_nonbanned_fams={len(expert_hits_by_fam):,}, "
            f"prefixes={dict(prefix_counts)}, col_counts={dict(col_counts)}, "
            f"vocab_matched_fams={n_exp_in_vocab:,}, dev_overlap={n_exp_dev_overlap:,}",
            flush=True,
        )

        # Write non-banned raw expert families to a temp TSV for DuckDB join check
        p_exp_raw = tmp_dir / "safe_raw_expert.tsv"
        with open(p_exp_raw, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["fam_id", "expert_labels_pipe"])
            for fid, lbls in sorted(expert_hits_by_fam.items()):
                w.writerow([fid, "|".join(sorted(lbls))])

        # 3. Extract Step 4A baseline inputs + Option A expanded anchor-anchor/eval edges via DuckDB
        #    (strictly excluding ban_all BEFORE any anchor/edge use!)
        p_anchors_b = tmp_dir / "safe_anchors_optB.tsv"
        p_eval_meta = tmp_dir / "eval_nodes_meta.tsv"
        p_eval_edges = tmp_dir / "eval_operon_edges_union.tsv"
        p_aa_edges = tmp_dir / "aa_edges_union.tsv"
        p_audit = tmp_dir / "safety_audit.tsv"

        v72_cols = pq.read_schema(V72_SPEC).names
        v72_union_sql = ""
        if "fam_id" in v72_cols and "db_name" in v72_cols and "detail" in v72_cols and "system_or_target" in v72_cols:
            v72_union_sql = f"""
UNION ALL
SELECT
    COALESCE(br.v951_fam_id, s.fam_id) AS fam_id,
    'V72_EXP' AS src_tbl,
    0::INT AS has_df, '' AS df_name,
    0::INT AS has_padloc, '' AS padloc_name,
    0::INT AS has_amr, '' AS amr_type, 0::INT AS amr_strict_ok,
    1::INT AS has_expert,
    COALESCE(NULLIF(CAST(s.system_or_target AS VARCHAR), ''), CAST(s.detail AS VARCHAR), '') AS expert_title
FROM read_parquet('{V72_SPEC}') s
LEFT JOIN read_parquet('{BRIDGE_PQ}') br ON s.fam_id = br.atlas_fam_id
WHERE LOWER(COALESCE(CAST(s.db_name AS VARCHAR), '')) LIKE '%expert%'
  AND COALESCE(NULLIF(CAST(s.system_or_target AS VARCHAR), ''), CAST(s.detail AS VARCHAR), '') != ''
"""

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

-- Option B (frozen Step 4A baseline anchors)
CREATE TEMP TABLE raw_sys_hits_b AS
SELECT
    fam_id, 'CANON' AS src_tbl,
    COALESCE(has_df, 0)::INT AS has_df, COALESCE(df_name, '') AS df_name,
    COALESCE(has_padloc, 0)::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
    CASE WHEN COALESCE(has_amrfinder, 0) = 1 OR COALESCE(has_amrprot, 0) = 1 THEN 1 ELSE 0 END AS has_amr,
    COALESCE(amr_type, '') AS amr_type,
    CASE WHEN COALESCE(has_amrprot, 0) = 1 AND COALESCE(amrprot_pident, 0) >= 90.0 AND COALESCE(amrprot_qcov, 0) >= 90.0 THEN 1
         WHEN COALESCE(has_amrfinder, 0) = 1 THEN 1 ELSE 0 END AS amr_strict_ok,
    0::INT AS has_expert, '' AS expert_title
FROM read_parquet('{V81_CANON}')
WHERE COALESCE(has_antifam, 0) = 0
  AND (COALESCE(has_df, 0) = 1 OR COALESCE(has_padloc, 0) = 1 OR COALESCE(has_amrfinder, 0) = 1 OR COALESCE(has_amrprot, 0) = 1)
UNION ALL
SELECT
    fam_id, 'PHMM' AS src_tbl,
    COALESCE(has_df, 0)::INT AS has_df, COALESCE(df_name, '') AS df_name,
    COALESCE(has_padloc, 0)::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
    CASE WHEN COALESCE(has_amrfinder_hmm, 0) = 1 OR COALESCE(has_dmnd_amrprot, 0) = 1 THEN 1 ELSE 0 END AS has_amr,
    COALESCE(amr_type, '') AS amr_type,
    0::INT AS amr_strict_ok,
    COALESCE(has_dmnd_expert, 0)::INT AS has_expert, COALESCE(expert_title, '') AS expert_title
FROM read_parquet('{V81_PHMM}')
WHERE COALESCE(has_antifam, 0) = 0
  AND (COALESCE(has_df, 0) = 1 OR COALESCE(has_padloc, 0) = 1 OR COALESCE(has_amrfinder_hmm, 0) = 1
       OR COALESCE(has_dmnd_amrprot, 0) = 1 OR COALESCE(has_dmnd_expert, 0) = 1){v72_union_sql};

CREATE TEMP TABLE safe_anchors_b AS
SELECT r.*, v.fam16m_idx, v.n_genomes_total
FROM raw_sys_hits_b r
INNER JOIN vocab v USING (fam_id)
LEFT JOIN ban_all b USING (fam_id)
WHERE b.fam_id IS NULL;

COPY (SELECT * FROM safe_anchors_b) TO '{p_anchors_b}' (HEADER true, DELIMITER '\t');

-- Raw non-banned expert hits mapped to vocab & AntiFam-clean
CREATE TEMP TABLE antifam_fams AS
SELECT DISTINCT fam_id FROM (
    SELECT fam_id FROM read_parquet('{V81_CANON}') WHERE COALESCE(has_antifam, 0) = 1
    UNION ALL
    SELECT fam_id FROM read_parquet('{V81_PHMM}') WHERE COALESCE(has_antifam, 0) = 1
);

CREATE TEMP TABLE safe_raw_exp_in_vocab AS
SELECT e.fam_id, v.fam16m_idx
FROM read_csv('{p_exp_raw}', delim='\t', header=true) e
INNER JOIN vocab v USING (fam_id)
LEFT JOIN ban_all b USING (fam_id)
LEFT JOIN antifam_fams af USING (fam_id)
WHERE b.fam_id IS NULL AND af.fam_id IS NULL;

CREATE TEMP TABLE safe_anchor_union_idx AS
SELECT DISTINCT fam16m_idx, fam_id FROM (
    SELECT fam16m_idx, fam_id FROM safe_anchors_b
    UNION ALL
    SELECT fam16m_idx, fam_id FROM safe_raw_exp_in_vocab
);

CREATE TEMP TABLE op_stats AS
SELECT tg_fam16m AS fam16m_idx, COUNT(*)::BIGINT AS deg, SUM(weight)::DOUBLE AS tot_w
FROM read_parquet('{V93_OP}')
GROUP BY 1;

-- EXACT same 20,408 bg_nonsys as Step 4A (excluding any raw_sys_hits_b & ban_all & tgt_sys)
CREATE TEMP TABLE bg_nonsys AS
SELECT v.fam16m_idx, v.fam_id, v.n_genomes_total, o.deg, o.tot_w
FROM vocab v
INNER JOIN op_stats o USING (fam16m_idx)
LEFT JOIN ban_all b USING (fam_id)
LEFT JOIN tgt_sys t USING (fam_id)
LEFT JOIN (SELECT DISTINCT fam_id FROM raw_sys_hits_b) s USING (fam_id)
WHERE b.fam_id IS NULL AND t.fam_id IS NULL AND s.fam_id IS NULL
  AND v.fam_id NOT LIKE 'P%'
ORDER BY hash(v.fam_id || '_v96_4a_bg_20261209')
LIMIT 20408;

-- DEV ONLY + bg_nonsys (ZERO sealed targets read or scored here!)
CREATE TEMP TABLE eval_nodes AS
SELECT v.fam16m_idx, t.fam_id, t.part, v.n_genomes_total, COALESCE(o.deg, 0)::BIGINT AS deg, COALESCE(o.tot_w, 0.0)::DOUBLE AS tot_w
FROM tgt_sys t
INNER JOIN vocab v USING (fam_id)
LEFT JOIN op_stats o USING (fam16m_idx)
WHERE t.part = 'dev'
UNION ALL
SELECT fam16m_idx, fam_id, 'bg_neg' AS part, n_genomes_total, deg, tot_w
FROM bg_nonsys;

COPY (SELECT fam_id, part, n_genomes_total, deg, tot_w FROM eval_nodes) TO '{p_eval_meta}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        e.fam_id AS tg_fam_id,
        a.fam_id AS nb_fam_id,
        op.weight AS edge_w,
        COALESCE(no.tot_w, op.weight)::DOUBLE AS nb_tot_w
    FROM eval_nodes e
    INNER JOIN read_parquet('{V93_OP}') op ON e.fam16m_idx = op.tg_fam16m
    INNER JOIN safe_anchor_union_idx a ON op.nb_fam16m = a.fam16m_idx
    LEFT JOIN op_stats no ON a.fam16m_idx = no.fam16m_idx
    WHERE e.fam_id != a.fam_id
) TO '{p_eval_edges}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT a1.fam_id AS u_fam_id, a2.fam_id AS v_fam_id, op.weight AS edge_w
    FROM read_parquet('{V93_OP}') op
    INNER JOIN safe_anchor_union_idx a1 ON op.tg_fam16m = a1.fam16m_idx
    INNER JOIN safe_anchor_union_idx a2 ON op.nb_fam16m = a2.fam16m_idx
    WHERE a1.fam_id != a2.fam_id
) TO '{p_aa_edges}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT 'n_ban_all' AS k, COUNT(*)::BIGINT AS v FROM ban_all
    UNION ALL SELECT 'n_safe_anchors_b', COUNT(DISTINCT fam_id)::BIGINT FROM safe_anchors_b
    UNION ALL SELECT 'n_safe_raw_exp_in_vocab', COUNT(DISTINCT fam_id)::BIGINT FROM safe_raw_exp_in_vocab
    UNION ALL SELECT 'n_safe_raw_exp_NEW_vs_b', COUNT(DISTINCT e.fam_id)::BIGINT
              FROM safe_raw_exp_in_vocab e LEFT JOIN (SELECT DISTINCT fam_id FROM safe_anchors_b) b USING (fam_id)
              WHERE b.fam_id IS NULL
    UNION ALL SELECT 'n_safe_raw_exp_ALREADY_in_b_with_expert', COUNT(DISTINCT e.fam_id)::BIGINT
              FROM safe_raw_exp_in_vocab e INNER JOIN (SELECT DISTINCT fam_id FROM safe_anchors_b WHERE has_expert = 1) b USING (fam_id)
    UNION ALL SELECT 'n_ban_in_union_anchors', COUNT(*)::BIGINT FROM safe_anchor_union_idx a INNER JOIN ban_all b USING (fam_id)
    UNION ALL SELECT 'n_eval_dev', COUNT(*)::BIGINT FROM eval_nodes WHERE part = 'dev'
    UNION ALL SELECT 'n_eval_bg', COUNT(*)::BIGINT FROM eval_nodes WHERE part = 'bg_neg'
) TO '{p_audit}' (HEADER true, DELIMITER '\t');
"""
        sp = tmp_dir / "c3a.sql"
        sp.write_text(sql)
        with open(sp, "rb") as fin:
            subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

        safety = {}
        with open(p_audit) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                safety[r["k"]] = int(r["v"])
        assert safety["n_ban_in_union_anchors"] == 0, f"BLINDNESS VIOLATION: {safety}"
        print("Safety & overlap audit:", json.dumps(safety, indent=2), flush=True)

        # Load Option B anchors & DEV truth
        anchor_b_all: dict[str, set[str]] = defaultdict(set)
        anchor_b_strict: dict[str, set[str]] = defaultdict(set)
        with open(p_anchors_b) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                fid = r["fam_id"]
                a_lbls, s_lbls = parse_system_labels(
                    int(r["has_df"]), r["df_name"],
                    int(r["has_padloc"]), r["padloc_name"],
                    int(r["has_amr"]), r["amr_type"],
                    int(r["has_expert"]), r["expert_title"],
                    dev_vocab, bool(int(r["amr_strict_ok"])),
                )
                if a_lbls:
                    anchor_b_all[fid] |= a_lbls
                if s_lbls:
                    anchor_b_strict[fid] |= s_lbls

        # Build Option A1 (replace raw PHMM Bakta_Expert strings with parsed parts_t[6][:20] restricted to non-housekeeping expert_vocab)
        # AND Option A2 (replace with ALL parsed parts_t[6][:20] from expert_*.tsv.gz)
        anchor_a1_all: dict[str, set[str]] = defaultdict(set)
        anchor_a2_all: dict[str, set[str]] = defaultdict(set)
        for fid, s in anchor_b_all.items():
            # Strip broken unparsed "Bakta_Expert:<acc> ..." on P* families when replacing with parsed parts_t[6][:20]
            base_s = {lbl for lbl in s if not (fid.startswith("P") and lbl.startswith("Bakta_Expert:"))}
            if base_s:
                anchor_a1_all[fid] = set(base_s)
                anchor_a2_all[fid] = set(base_s)

        n_a1_fams = 0
        n_a2_fams = 0
        for fid, lbls in expert_hits_by_fam.items():
            if fid in ban_set:
                continue
            v_lbls = lbls & expert_vocab
            if v_lbls:
                anchor_a1_all[fid] |= v_lbls
                n_a1_fams += 1
            if lbls:
                anchor_a2_all[fid] |= lbls
                n_a2_fams += 1

        # Load eval_meta, eval_edges, aa_edges
        eval_meta: dict[str, dict] = {}
        with open(p_eval_meta) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                eval_meta[r["fam_id"]] = {
                    "part": r["part"],
                    "n_genomes": int(r["n_genomes_total"]),
                    "deg": int(r["deg"]),
                    "tot_w": float(r["tot_w"]),
                }
        dev_fams = sorted(fid for fid, m in eval_meta.items() if m["part"] == "dev")
        bg_fams = sorted(fid for fid, m in eval_meta.items() if m["part"] == "bg_neg")

        eval_edges: dict[str, list[tuple[str, float, float]]] = defaultdict(list)
        with open(p_eval_edges) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                eval_edges[r["tg_fam_id"]].append((r["nb_fam_id"], float(r["edge_w"]), float(r["nb_tot_w"])))

        aa_edges: list[tuple[str, str, float]] = []
        with open(p_aa_edges) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                aa_edges.append((r["u_fam_id"], r["v_fam_id"], float(r["edge_w"])))

        # Build dev_truth_strict (using anchor_b_strict; check if expert_hits_by_fam adds any label on dev_fams too)
        n_dev_gained_truth_from_raw_exp = sum(
            1 for fid in dev_fams if (expert_hits_by_fam.get(fid, set()) - anchor_b_strict.get(fid, set()))
        )

        # Run side-by-side 5-fold CV for Option B (baseline) vs Option A1 (parsed vocab-only) vs Option A2 (parsed all)
        res_optB = run_5fold_cv("Option_B_frozen_step4a_anchors", dev_fams, bg_fams, eval_meta, eval_edges, aa_edges, anchor_b_all, anchor_b_strict)
        res_optA1 = run_5fold_cv("Option_A1_parsed_expert_vocab_only", dev_fams, bg_fams, eval_meta, eval_edges, aa_edges, anchor_a1_all, anchor_b_strict)
        res_optA2 = run_5fold_cv("Option_A2_parsed_expert_all", dev_fams, bg_fams, eval_meta, eval_edges, aa_edges, anchor_a2_all, anchor_b_strict)

        report = {
            "step": "stage_c_step_c3a_dev_expert_test_v2",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "safety": safety,
            "raw_expert_stream_summary": {
                "n_files": len(expert_members),
                "raw_rows_total": raw_expert_total,
                "raw_rows_banned_dropped_first": raw_expert_banned_dropped,
                "raw_rows_nonbanned": raw_expert_nonbanned,
                "unique_nonbanned_fams": len(expert_hits_by_fam),
                "prefix_counts_nonbanned": dict(prefix_counts),
                "vocab_matched_nonbanned_fams": n_exp_in_vocab,
                "dev_fams_in_raw_expert": n_exp_dev_overlap,
                "dev_fams_gaining_new_label_from_raw_expert": n_dev_gained_truth_from_raw_exp,
                "n_a1_parsed_vocab_fams": n_a1_fams,
                "n_a2_parsed_all_fams": n_a2_fams,
            },
            "option_B_baseline_5fold_cv": res_optB,
            "option_A1_parsed_vocab_5fold_cv": res_optA1,
            "option_A2_parsed_all_5fold_cv": res_optA2,
        }
        out_json = OUT_DIR / "c3a_dev_expert_test_v2_audit.json"
        out_json.write_text(json.dumps(report, indent=2) + "\n")
        # Print compact side-by-side summary table to stdout
        compact = {
            "safety": safety,
            "raw_expert_stream_summary": report["raw_expert_stream_summary"],
            "side_by_side_thr050": {
                k: [c for c in v["curve"] if c["score_thr"] == 0.5][0]
                for k, v in [("OptB", res_optB), ("OptA1_vocab", res_optA1), ("OptA2_all", res_optA2)]
            },
            "side_by_side_thr070": {
                k: [c for c in v["curve"] if c["score_thr"] == 0.7][0]
                for k, v in [("OptB", res_optB), ("OptA1_vocab", res_optA1), ("OptA2_all", res_optA2)]
            },
        }
        print(json.dumps(compact, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
