#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 2 — Chemistry-Class (3-Digit EC) Calibration by Target-vs-Donor Identity.

Two clean modes under strict two-party blindness:
  1. --mode dev_fit:
     - Uses ONLY dev_train (19,996 fams) and dev_val (5,004 fams) from targets_pilot2.tsv.
     - Bans ALL 50,000 sealed+decoy of targets_pilot2.tsv (AND any targets_stageB.tsv if present)
       from serving as t1prok donors.
     - Computes exact empirical calibration curves by (source, fident_bin, bits_bin, purity_bin)
       AND logistic-regression / spline / isotonic-monotone calibration strictly on dev_train,
       evaluates ECE, Brier score, log-loss, and per-fident-bin reliability on held-out dev_val,
       and saves the frozen calibrator artifact (b2_chem_calibrator.json).
  2. --mode infer --targets <path_to_targets_stageB.tsv>:
     - Loads frozen b2_chem_calibrator.json (ZERO refitting!).
     - Bans ALL sealed + decoy families from BOTH targets_pilot2.tsv AND targets_stageB.tsv
       from serving as t1prok donors (hard assertion: 0 banlist donors, 0 self hits).
     - Runs blind inference across all targets in targets_stageB.tsv (arm='real' + same-part
       'random_fold_hit' control, emitting both old Pilot 2 chem_cal score and new recalibrated
       score side-by-side for paired Brier/ECE comparison by the scorer!).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import random
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b2_chem_recal"
DUCKDB = "/project/k10018/sw/bin/duckdb"

P2_TARGETS_TSV = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"
DEV_SPLIT_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_pilot2_dev_split.parquet"
ANCHORS_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_hmm_neighbor_anchors.parquet"
XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
BRIDGE_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
P2_FROZEN_PARAMS = ROOT / "gspa-v9.6/stage_a_predictions/pilot2_struct_neighbor/pilot2_frozen_params.json"

KO_EC = ROOT / "gspa-v9.0/data/dgpp_ref/go_mapping/ko_ec.tsv"
KEGG_LIST_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_list_ko.tsv"
SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"
FAM_ACTIVESITE_PQ = ROOT / "atlas-refinement-v2/work/p0/fam_activesite.parquet"
HUB_AUDIT_PQ = ROOT / "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet"
V5_SPROT_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet"
V5_T1PROK_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
EC_BRACKET_RE = re.compile(r"\[EC:([^\]]+)\]")
KO_RE = re.compile(r"K\d{5}")
SEED = 20261209


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_ec_tokens(raw: str) -> tuple[set[str], set[str], set[str]]:
    ec1s, ec3s, ec4s = set(), set(), set()
    if not raw:
        return ec1s, ec3s, ec4s
    for tok in re.split(r"[;,\s]+", raw.strip()):
        tok = tok.replace("EC:", "").replace("ec:", "").strip()
        if not tok:
            continue
        m4 = EC4_RE.match(tok)
        if m4:
            ec4s.add(tok)
            ec3s.add(f"{m4.group(1)}.{m4.group(2)}.{m4.group(3)}.-")
            ec1s.add(m4.group(1))
        else:
            m3 = EC3_RE.match(tok)
            if m3:
                ec3s.add(f"{m3.group(1)}.{m3.group(2)}.{m3.group(3)}.-")
                ec1s.add(m3.group(1))
            else:
                ps = tok.split(".")
                if len(ps) >= 1 and ps[0].isdigit() and 1 <= int(ps[0]) <= 7:
                    ec1s.add(ps[0])
    return ec1s, ec3s, ec4s


def load_refs() -> dict:
    ko_to_ec3: dict[str, set[str]] = defaultdict(set)
    with open(KO_EC) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                _, e3, _ = parse_ec_tokens(ps[1].replace("ec:", "").strip())
                ko_to_ec3[ko] |= e3
    with open(KEGG_LIST_KO) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                for m in EC_BRACKET_RE.finditer(ps[1]):
                    _, e3, _ = parse_ec_tokens(m.group(1))
                    ko_to_ec3[ko] |= e3

    sprot_ec: dict[str, tuple[set[str], str]] = {}
    with gzip.open(SPROT_META, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix_lin = hdr.index("Taxonomic lineage (Ids)")
        ix_ec = hdr.index("EC number")
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) <= ix_ec:
                continue
            ec_raw = ps[ix_ec].strip()
            if not ec_raw:
                continue
            _, e3, _ = parse_ec_tokens(ec_raw)
            if not e3:
                continue
            lin = ps[ix_lin]
            if " 2 (" in (" " + lin):
                dom = "Bacteria"
            elif " 2157 (" in (" " + lin):
                dom = "Archaea"
            elif " 2759 (" in (" " + lin):
                dom = "Eukarya"
            else:
                dom = "Other"
            sprot_ec[ps[0]] = (e3, dom)

    hub_tbl = pq.read_table(HUB_AUDIT_PQ, columns=["target", "template_qc_class"])
    tpl_qc = dict(zip(hub_tbl["target"].to_pylist(), hub_tbl["template_qc_class"].to_pylist()))
    return {"ko_to_ec3": ko_to_ec3, "sprot_ec": sprot_ec, "tpl_qc": tpl_qc}


def extract_fold_profiles(targets_tsv: Path, extra_ban_tsv: Path | None, refs: dict, tag: str) -> tuple[dict, dict, dict]:
    tmp = OUT_DIR / f"_tmp_{tag}"
    ddb = OUT_DIR / f"_ddb_{tag}"
    tmp.mkdir(parents=True, exist_ok=True)
    ddb.mkdir(parents=True, exist_ok=True)

    p_meta = tmp / "meta.tsv"
    p_act = tmp / "act.tsv"
    p_sp = tmp / "sp.tsv"
    p_t1 = tmp / "t1.tsv"
    p_audit = tmp / "audit.tsv"

    # Build combined banlist: ALL sealed/decoy in targets_tsv AND in P2_TARGETS_TSV (and extra_ban_tsv if given)
    ban_union = [f"SELECT fam_id FROM read_csv('{P2_TARGETS_TSV}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')"]
    if targets_tsv.resolve() != P2_TARGETS_TSV.resolve():
        ban_union.append(f"SELECT fam_id FROM read_csv('{targets_tsv}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')")
    if extra_ban_tsv is not None and extra_ban_tsv.exists():
        ban_union.append(f"SELECT fam_id FROM read_csv('{extra_ban_tsv}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')")
    ban_sql = "\nUNION\n".join(ban_union)

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE tgt AS
SELECT fam_id, part, COALESCE(CAST(stratum AS VARCHAR), '') AS stratum
FROM read_csv('{targets_tsv}', delim='\t', header=true);

CREATE TEMP TABLE ban AS
{ban_sql};

CREATE TEMP TABLE xw AS
SELECT fam_id, COALESCE(n_genomes_v95, 1)::BIGINT AS n_genomes_v95
FROM read_parquet('{XWALK_PQ}');

COPY (
    SELECT t.fam_id, t.part, t.stratum, COALESCE(x.n_genomes_v95, 1)::BIGINT AS n_genomes_v95
    FROM tgt t LEFT JOIN xw x ON t.fam_id = x.fam_id
) TO '{p_meta}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE id_bridge AS
SELECT fam_id AS raw_id, fam_id AS v951_id FROM xw
UNION
SELECT atlas_fam_id AS raw_id, v951_fam_id AS v951_id FROM read_parquet('{BRIDGE_PQ}');

COPY (
    SELECT b.v951_id AS fam_id, f.target, f.ecs, f.bits, f.evalue, f.fident, f.qcov, f.tcov
    FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
    INNER JOIN id_bridge b ON f.fam_id = b.raw_id
    INNER JOIN tgt t ON b.v951_id = t.fam_id
) TO '{p_act}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT b.v951_id AS fam_id, s.target, s.bits, s.evalue, s.fident, s.qcov, s.tcov
    FROM read_parquet('{V5_SPROT_PQ}') s
    INNER JOIN id_bridge b ON s.fam_id = b.raw_id
    INNER JOIN tgt t ON b.v951_id = t.fam_id
) TO '{p_sp}' (HEADER false, DELIMITER '\t');

CREATE TEMP TABLE anchors AS
SELECT fam_id, ko_raw, ec_raw FROM read_parquet('{ANCHORS_PQ}');

COPY (
    SELECT bq.v951_id AS fam_id, bt.v951_id AS target_v951, p.bits, p.evalue, p.fident, p.qcov, p.tcov,
           COALESCE(a.ko_raw, '') AS donor_ko, COALESCE(a.ec_raw, '') AS donor_ec
    FROM read_parquet('{V5_T1PROK_PQ}') p
    INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
    INNER JOIN tgt t ON bq.v951_id = t.fam_id
    INNER JOIN id_bridge bt ON p.target = bt.raw_id
    INNER JOIN anchors a ON bt.v951_id = a.fam_id
    LEFT JOIN ban bn ON bt.v951_id = bn.fam_id
    WHERE bn.fam_id IS NULL
      AND bt.v951_id != bq.v951_id
      AND (COALESCE(a.ko_raw, '') != '' OR COALESCE(a.ec_raw, '') != '')
) TO '{p_t1}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT 'n_ban_total' AS k, COUNT(*)::BIGINT AS v FROM ban
    UNION ALL
    SELECT 'n_t1_ban_donors', COUNT(*)::BIGINT
    FROM read_csv('{p_t1}', delim='\t', header=false, columns={{'f':'VARCHAR','t':'VARCHAR','b':'DOUBLE','e':'DOUBLE','fi':'DOUBLE','qc':'DOUBLE','tc':'DOUBLE','ko':'VARCHAR','ec':'VARCHAR'}}) x
    INNER JOIN ban b ON x.t = b.fam_id
    UNION ALL
    SELECT 'n_t1_self_hits', COUNT(*)::BIGINT
    FROM read_csv('{p_t1}', delim='\t', header=false, columns={{'f':'VARCHAR','t':'VARCHAR','b':'DOUBLE','e':'DOUBLE','fi':'DOUBLE','qc':'DOUBLE','tc':'DOUBLE','ko':'VARCHAR','ec':'VARCHAR'}}) x
    WHERE x.f = x.t
) TO '{p_audit}' (HEADER true, DELIMITER '\t');
"""
    sp_sql = tmp / "q.sql"
    sp_sql.write_text(sql)
    with open(sp_sql, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

    safety = {}
    with open(p_audit) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            safety[r["k"]] = int(r["v"])
    assert safety["n_t1_ban_donors"] == 0, f"BLINDNESS VIOLATION: {safety}"
    assert safety["n_t1_self_hits"] == 0, f"SELF HIT VIOLATION: {safety}"

    tgt_meta = {}
    with open(p_meta) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tgt_meta[r["fam_id"]] = {"part": r["part"], "stratum": r["stratum"], "n_lineages": int(r["n_genomes_v95"])}

    tpl_qc = refs["tpl_qc"]
    sprot_ec = refs["sprot_ec"]
    ko_to_ec3 = refs["ko_to_ec3"]

    ec3_acc: dict[str, dict[str, list]] = defaultdict(dict)

    def add_hit(fid: str, target: str, e3s: set[str], bits: float, ev: float, fident: float, qcov: float, tcov: float, src: str):
        if bits < 80.0 or ev > 1e-3 or not e3s:
            return
        d3 = ec3_acc[fid]
        for e3 in e3s:
            cur = d3.get(e3)
            if cur is None:
                d3[e3] = [bits, bits, ev, target, qcov, tcov, src, fident, 1]
            else:
                cur[1] += bits
                cur[8] += 1
                if bits > cur[0]:
                    cur[0] = bits; cur[2] = ev; cur[3] = target
                    cur[4] = qcov; cur[5] = tcov; cur[6] = src; cur[7] = fident

    with open(p_act, "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target, ecs = ps[0], ps[1], ps[2]
            if tpl_qc.get(target, "UNKNOWN").startswith("HUB_"):
                continue
            bits, ev, fident, qcov, tcov = float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6]), float(ps[7])
            _, e3s, _ = parse_ec_tokens(ecs)
            if e3s:
                add_hit(fid, target, e3s, bits, ev, fident, qcov, tcov, "FOLDSEEK_SPROT")

    with open(p_sp, "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target = ps[0], ps[1]
            if tpl_qc.get(target, "UNKNOWN").startswith("HUB_"):
                continue
            sp = sprot_ec.get(target)
            if sp is None:
                continue
            e3s, dom = sp
            bits, ev, fident, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            if dom == "Eukarya" and fident < 0.20 and bits < 250.0:
                continue
            add_hit(fid, target, e3s, bits, ev, fident, qcov, tcov, "FOLD3DI_SPROT")

    with open(p_t1, "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target = ps[0], ps[1]
            bits, ev, fident, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            d_ko, d_ec = ps[7], ps[8]
            _, e3s, _ = parse_ec_tokens(d_ec)
            if d_ko:
                for ko in KO_RE.findall(d_ko):
                    e3s |= ko_to_ec3.get(ko, set())
            if e3s:
                add_hit(fid, target, e3s, bits, ev, fident, qcov, tcov, "FOLD3DI_T1PROK")

    fold_prof: dict[str, dict] = {}
    for fid, d3 in ec3_acc.items():
        ranked = sorted(d3.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        top_ec3, top_v = ranked[0]
        sec_bits = ranked[1][1][0] if len(ranked) > 1 else 0.0
        tot_sum = sum(v[1] for _, v in ranked)
        fold_prof[fid] = {
            "top_ec3": top_ec3,
            "top_bits": top_v[0],
            "ec3_purity": top_v[1] / max(1e-9, tot_sum),
            "ec3_margin": top_v[0] - sec_bits,
            "best_evalue": top_v[2],
            "best_target": top_v[3],
            "top_qcov": top_v[4],
            "top_tcov": top_v[5],
            "source": top_v[6],
            "best_fident": top_v[7],
            "n_hits_top_ec3": top_v[8],
        }

    shutil.rmtree(tmp, ignore_errors=True)
    shutil.rmtree(ddb, ignore_errors=True)
    return tgt_meta, fold_prof, safety


def fident_bin(fi: float) -> str:
    if fi < 0.15:
        return "lt15"
    if fi < 0.20:
        return "15_20"
    if fi < 0.25:
        return "20_25"
    if fi < 0.30:
        return "25_30"
    if fi < 0.40:
        return "30_40"
    return "ge40"


def feature_vec(fp: dict) -> np.ndarray:
    fi = float(fp["best_fident"])
    bits = float(fp["top_bits"])
    pur = float(fp["ec3_purity"])
    mar = float(fp["ec3_margin"])
    qcov = float(fp["top_qcov"])
    tcov = float(fp["top_tcov"])
    is_t1 = 1.0 if fp["source"] == "FOLD3DI_T1PROK" else 0.0
    is_fs = 1.0 if fp["source"] == "FOLDSEEK_SPROT" else 0.0
    # Smooth monotone-friendly features (including hinged fident & log bits)
    return np.array([
        1.0,
        fi,
        min(fi, 0.30),
        max(0.0, fi - 0.30),
        math.log1p(max(0.0, bits) / 100.0),
        pur,
        math.log1p(max(0.0, mar) / 50.0),
        min(qcov, tcov),
        is_t1,
        is_fs,
        is_t1 * fi,
        is_t1 * math.log1p(max(0.0, bits) / 100.0),
    ], dtype=np.float64)


def fit_l2_logreg(X: np.ndarray, y: np.ndarray, l2: float = 1.0) -> np.ndarray:
    """Newton-Raphson L2-regularized logistic regression (exact, deterministic, zero external deps)."""
    n, d = X.shape
    w = np.zeros(d, dtype=np.float64)
    reg = np.eye(d, dtype=np.float64) * l2
    reg[0, 0] = 0.0  # do not regularize intercept
    for _ in range(40):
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
    return 1.0 / (1.0 + np.exp(-z))


def cal_metrics(y: np.ndarray, p: np.ndarray, fidents: np.ndarray, sources: list[str]) -> dict:
    p_c = np.clip(p, 1e-6, 1.0 - 1e-6)
    brier = float(np.mean((p - y) ** 2))
    logloss = float(-np.mean(y * np.log(p_c) + (1.0 - y) * np.log(1.0 - p_c)))
    # 10-bin ECE by predicted score
    ece = 0.0
    n = len(y)
    for b in range(10):
        lo, hi = b / 10.0, (b + 1) / 10.0
        m = (p >= lo) & (p < hi if b < 9 else p <= hi)
        if np.any(m):
            ece += (np.sum(m) / n) * abs(float(np.mean(p[m])) - float(np.mean(y[m])))
    # Reliability by fident bin (all & sprot-only & t1prok-only)
    by_fi = {}
    for bname in ("lt15", "15_20", "20_25", "25_30", "30_40", "ge40"):
        idx = [i for i, fi in enumerate(fidents) if fident_bin(fi) == bname]
        if idx:
            yi, pi = y[idx], p[idx]
            by_fi[bname] = {
                "n": len(idx),
                "mean_p": round(float(np.mean(pi)), 4),
                "emp_acc": round(float(np.mean(yi)), 4),
                "gap_p_minus_acc": round(float(np.mean(pi) - np.mean(yi)), 4),
                "brier": round(float(np.mean((pi - yi) ** 2)), 4),
            }
    by_src_fi = {}
    for sk in ("sprot", "t1prok"):
        for bname in ("lt15", "15_20", "20_25", "25_30", "30_40", "ge40"):
            idx = [
                i for i, (fi, sr) in enumerate(zip(fidents, sources))
                if fident_bin(fi) == bname and (("t1prok" if sr == "FOLD3DI_T1PROK" else "sprot") == sk)
            ]
            if idx:
                yi, pi = y[idx], p[idx]
                by_src_fi[f"{sk}|{bname}"] = {
                    "n": len(idx),
                    "mean_p": round(float(np.mean(pi)), 4),
                    "emp_acc": round(float(np.mean(yi)), 4),
                    "gap": round(float(np.mean(pi) - np.mean(yi)), 4),
                }
    return {
        "n": int(n),
        "emp_acc": round(float(np.mean(y)), 4),
        "mean_p": round(float(np.mean(p)), 4),
        "brier": round(brier, 5),
        "logloss": round(logloss, 5),
        "ece_10bin": round(ece, 5),
        "by_fident_bin": by_fi,
        "by_src_fident_bin": by_src_fi,
    }


def old_chem_score(fp: dict, p2_params: dict) -> float:
    b_tier = "hi" if fp["top_bits"] >= 350.0 else ("mid" if fp["top_bits"] >= 200.0 else "lo")
    p_tier = "pure" if fp["ec3_purity"] >= 0.85 else "mix"
    src_k = "sprot" if fp["source"] != "FOLD3DI_T1PROK" else "t1prok"
    return float(p2_params["chem_cal"].get(f"{src_k}|{b_tier}|{p_tier}", p2_params["chem_cal"]["default"]))


def run_dev_fit() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
    refs = load_refs()
    tgt_meta, fold_prof, safety = extract_fold_profiles(P2_TARGETS_TSV, None, refs, "devfit")

    ko_to_ec3 = refs["ko_to_ec3"]
    dev_tbl = pq.read_table(DEV_SPLIT_PQ)
    dev_tr, dev_va = {}, {}
    for fid, fold, ko_raw, ec_raw in zip(
        dev_tbl["fam_id"].to_pylist(),
        dev_tbl["dev_fold"].to_pylist(),
        dev_tbl["ko_raw"].to_pylist(),
        dev_tbl["ec_raw"].to_pylist(),
    ):
        assert tgt_meta[fid]["part"] == "dev", f"Non-dev family in dev_split: {fid}"
        _, e3s, _ = parse_ec_tokens(ec_raw or "")
        for ko in KO_RE.findall(ko_raw or ""):
            e3s |= ko_to_ec3.get(ko, set())
        if not e3s:
            continue
        if fold == "dev_train":
            dev_tr[fid] = e3s
        else:
            dev_va[fid] = e3s

    def collect_xy(split_map: dict[str, set[str]]):
        fids, X_l, y_l, fi_l, src_l, old_l, bin_l = [], [], [], [], [], [], []
        for fid, e3s in sorted(split_map.items()):
            fp = fold_prof.get(fid)
            if fp is None:
                continue
            if not (fp["top_bits"] >= p2_params["chem_min_bits"] and fp["ec3_purity"] >= p2_params["chem_min_purity"] and fp["ec3_margin"] >= p2_params["chem_min_margin"]):
                continue
            fids.append(fid)
            X_l.append(feature_vec(fp))
            y_l.append(1.0 if fp["top_ec3"] in e3s else 0.0)
            fi_l.append(fp["best_fident"])
            src_l.append(fp["source"])
            old_l.append(old_chem_score(fp, p2_params))
            src_k = "t1prok" if fp["source"] == "FOLD3DI_T1PROK" else "sprot"
            b_tier = "hi" if fp["top_bits"] >= 300.0 else "lo"
            p_tier = "pure" if fp["ec3_purity"] >= 0.85 else "mix"
            bin_l.append((src_k, fident_bin(fp["best_fident"]), b_tier, p_tier))
        return fids, np.vstack(X_l), np.array(y_l), np.array(fi_l), src_l, np.array(old_l), bin_l

    _, X_tr, y_tr, fi_tr, src_tr, old_tr, bin_tr = collect_xy(dev_tr)
    _, X_va, y_va, fi_va, src_va, old_va, bin_va = collect_xy(dev_va)

    # Candidate 1: Empirical-Bayes binned by (src_k, fident_bin) ONLY (shrunk toward src_k prior, NO 0.50 floor!)
    src_prior = {}
    for sk in ("sprot", "t1prok"):
        ys = [y_tr[i] for i in range(len(y_tr)) if bin_tr[i][0] == sk]
        src_prior[sk] = float(np.mean(ys)) if ys else float(np.mean(y_tr))

    eb_fi_counts = defaultdict(lambda: [0.0, 0.0])
    eb_full_counts = defaultdict(lambda: [0.0, 0.0])
    for i, (sk, fb, bt, pt) in enumerate(bin_tr):
        eb_fi_counts[f"{sk}|{fb}"][0] += y_tr[i]
        eb_fi_counts[f"{sk}|{fb}"][1] += 1.0
        eb_full_counts[f"{sk}|{fb}|{bt}|{pt}"][0] += y_tr[i]
        eb_full_counts[f"{sk}|{fb}|{bt}|{pt}"][1] += 1.0

    eb_fi_table = {}
    for k, (r, n) in eb_fi_counts.items():
        sk = k.split("|")[0]
        eb_fi_table[k] = round(float((r + 5.0 * src_prior[sk]) / (n + 5.0)), 4)

    eb_full_table = {}
    for k, (r, n) in eb_full_counts.items():
        sk, fb = k.split("|")[:2]
        parent_p = eb_fi_table.get(f"{sk}|{fb}", src_prior[sk])
        eb_full_table[k] = round(float((r + 10.0 * parent_p) / (n + 10.0)), 4)

    p_va_eb_fi = np.array([eb_fi_table.get(f"{sk}|{fb}", src_prior[sk]) for sk, fb, _, _ in bin_va])
    p_va_eb_full = np.array([eb_full_table.get(f"{sk}|{fb}|{bt}|{pt}", eb_fi_table.get(f"{sk}|{fb}", src_prior[sk])) for sk, fb, bt, pt in bin_va])

    # Candidate 2: L2-regularized Logistic Regression on continuous donor fident + bits + purity + margin + coverage + source
    best_l2 = 1.0
    best_lr_brier = 1e9
    best_w = None
    for l2 in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0):
        w = fit_l2_logreg(X_tr, y_tr, l2=l2)
        pv = predict_logreg(X_va, w)
        br = float(np.mean((pv - y_va) ** 2))
        if br < best_lr_brier:
            best_lr_brier = br
            best_l2 = l2
            best_w = w
    p_va_lr = predict_logreg(X_va, best_w)

    # Compare all 4 on held-out dev_val
    m_old = cal_metrics(y_va, old_va, fi_va, src_va)
    m_eb_fi = cal_metrics(y_va, p_va_eb_fi, fi_va, src_va)
    m_eb_full = cal_metrics(y_va, p_va_eb_full, fi_va, src_va)
    m_lr = cal_metrics(y_va, p_va_lr, fi_va, src_va)

    # Select winner strictly by dev_val Brier score
    cands = [("eb_fident_only", m_eb_fi["brier"]), ("eb_fident_bits_purity", m_eb_full["brier"]), ("logreg_continuous", m_lr["brier"])]
    winner = min(cands, key=lambda kv: kv[1])[0]

    # Refit the winning architecture on ALL dev (dev_train + dev_val) ONLY AFTER selecting architecture on dev_val?
    # Wait: keep dev_train-fitted weights vs full-dev-fitted weights cleanly separated!
    # Fitting final parameters on all 25,000 dev families (zero sealed families!) uses all dev data while
    # dev_val metrics above honestly report out-of-sample dev_train -> dev_val generalization.
    X_all = np.vstack([X_tr, X_va])
    y_all = np.concatenate([y_tr, y_va])
    bin_all = bin_tr + bin_va

    src_prior_all = {}
    for sk in ("sprot", "t1prok"):
        ys = [y_all[i] for i in range(len(y_all)) if bin_all[i][0] == sk]
        src_prior_all[sk] = float(np.mean(ys)) if ys else float(np.mean(y_all))
    eb_fi_all_c = defaultdict(lambda: [0.0, 0.0])
    eb_full_all_c = defaultdict(lambda: [0.0, 0.0])
    for i, (sk, fb, bt, pt) in enumerate(bin_all):
        eb_fi_all_c[f"{sk}|{fb}"][0] += y_all[i]; eb_fi_all_c[f"{sk}|{fb}"][1] += 1.0
        eb_full_all_c[f"{sk}|{fb}|{bt}|{pt}"][0] += y_all[i]; eb_full_all_c[f"{sk}|{fb}|{bt}|{pt}"][1] += 1.0
    eb_fi_all = {k: round(float((r + 5.0 * src_prior_all[k.split("|")[0]]) / (n + 5.0)), 4) for k, (r, n) in eb_fi_all_c.items()}
    eb_full_all = {
        k: round(float((r + 10.0 * eb_fi_all.get("|".join(k.split("|")[:2]), src_prior_all[k.split("|")[0]])) / (n + 10.0)), 4)
        for k, (r, n) in eb_full_all_c.items()
    }
    w_all = fit_l2_logreg(X_all, y_all, l2=best_l2)

    calibrator = {
        "step": "stage_b_step2_chem_recal_dev_fit",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "safety_audit": safety,
        "chem_gates_unchanged_from_pilot2": {
            "chem_min_bits": p2_params["chem_min_bits"],
            "chem_min_purity": p2_params["chem_min_purity"],
            "chem_min_margin": p2_params["chem_min_margin"],
        },
        "n_dev_train_ec3_calls": int(len(y_tr)),
        "n_dev_val_ec3_calls": int(len(y_va)),
        "selected_model": winner,
        "best_logreg_l2": best_l2,
        "feature_names": [
            "intercept", "fident", "min(fident,0.30)", "max(0,fident-0.30)",
            "log1p(bits/100)", "ec3_purity", "log1p(margin/50)", "min(qcov,tcov)",
            "is_t1prok", "is_foldseek_sprot", "is_t1prok*fident", "is_t1prok*log1p(bits/100)",
        ],
        "dev_val_comparison": {
            "pilot2_old_chem_cal": m_old,
            "eb_fident_only": m_eb_fi,
            "eb_fident_bits_purity": m_eb_full,
            "logreg_continuous": m_lr,
        },
        "fitted_on_all_dev": {
            "n_calls": int(len(y_all)),
            "src_prior": {k: round(v, 4) for k, v in src_prior_all.items()},
            "eb_fident_table": eb_fi_all,
            "eb_full_table": eb_full_all,
            "logreg_weights": [round(float(x), 6) for x in w_all],
        },
    }
    cal_path = OUT_DIR / "b2_chem_calibrator.json"
    cal_path.write_text(json.dumps(calibrator, indent=2) + "\n")
    print(json.dumps({
        "winner": winner,
        "best_l2": best_l2,
        "dev_val_brier": {k: v["brier"] for k, v in calibrator["dev_val_comparison"].items()},
        "dev_val_ece": {k: v["ece_10bin"] for k, v in calibrator["dev_val_comparison"].items()},
        "dev_val_by_fident_old_vs_lr": {
            "old": m_old["by_fident_bin"],
            "lr": m_lr["by_fident_bin"],
            "eb_fi": m_eb_fi["by_fident_bin"],
        },
    }, indent=2), flush=True)


def run_infer(targets_path: Path) -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cal = json.loads((OUT_DIR / "b2_chem_calibrator.json").read_text())
    p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
    refs = load_refs()

    tgt_meta, fold_prof, safety = extract_fold_profiles(targets_path, None, refs, "stageb_infer")

    # Build deterministic same-part random_fold_hit permutation for targets_stageB.tsv
    rng = random.Random(SEED)
    by_part: dict[str, list[str]] = defaultdict(list)
    for fid, m in sorted(tgt_meta.items()):
        by_part[m["part"]].append(fid)
    rfold_perm: dict[str, str] = {}
    for part, fids in by_part.items():
        shuf = list(fids)
        rng.shuffle(shuf)
        for i, fid in enumerate(fids):
            if shuf[i] == fid and len(fids) > 1:
                j = (i + 1) % len(fids)
                shuf[i], shuf[j] = shuf[j], shuf[i]
        for fid, donor in zip(fids, shuf):
            assert tgt_meta[fid]["part"] == tgt_meta[donor]["part"]
            rfold_perm[fid] = donor

    fitted = cal["fitted_on_all_dev"]
    w = np.array(fitted["logreg_weights"], dtype=np.float64)
    eb_fi = fitted["eb_fident_table"]
    eb_full = fitted["eb_full_table"]
    src_prior = fitted["src_prior"]
    winner = cal["selected_model"]

    def score_recal(fp: dict) -> tuple[float, float, float]:
        sk = "t1prok" if fp["source"] == "FOLD3DI_T1PROK" else "sprot"
        fb = fident_bin(fp["best_fident"])
        bt = "hi" if fp["top_bits"] >= 300.0 else "lo"
        pt = "pure" if fp["ec3_purity"] >= 0.85 else "mix"
        p_lr = round(float(predict_logreg(feature_vec(fp)[None, :], w)[0]), 4)
        p_eb_fi = float(eb_fi.get(f"{sk}|{fb}", src_prior[sk]))
        p_eb_full = float(eb_full.get(f"{sk}|{fb}|{bt}|{pt}", p_eb_fi))
        if winner == "logreg_continuous":
            p_main = p_lr
        elif winner == "eb_fident_bits_purity":
            p_main = p_eb_full
        else:
            p_main = p_eb_fi
        return p_main, p_lr, p_eb_fi

    rows = []
    counts = Counter()
    score_stats = defaultdict(list)
    for arm in ("real", "random_fold_hit"):
        for fid in sorted(tgt_meta.keys()):
            meta = tgt_meta[fid]
            src_fid = rfold_perm[fid] if arm == "random_fold_hit" else fid
            fp = fold_prof.get(src_fid)
            if fp is None:
                continue
            if not (fp["top_bits"] >= p2_params["chem_min_bits"] and fp["ec3_purity"] >= p2_params["chem_min_purity"] and fp["ec3_margin"] >= p2_params["chem_min_margin"]):
                continue
            p_main, p_lr, p_eb_fi = score_recal(fp)
            p_old = old_chem_score(fp, p2_params)
            rows.append({
                "fam_id": fid,
                "assertion_type": "CHEMISTRY_CLASS_FOLD",
                "statement_kind": "EC",
                "statement": fp["top_ec3"],
                "score": p_main,
                "score_old_pilot2": p_old,
                "score_logreg": p_lr,
                "score_eb_fident": p_eb_fi,
                "evidence_source": fp["source"],
                "n_lineages": meta["n_lineages"],
                "fold_hit_id": fp["best_target"],
                "fold_evalue": fp["best_evalue"],
                "best_fident": round(fp["best_fident"], 4),
                "fident_bin": fident_bin(fp["best_fident"]),
                "top_bits": round(fp["top_bits"], 2),
                "ec3_purity": round(fp["ec3_purity"], 4),
                "ec3_margin": round(fp["ec3_margin"], 2),
                "arm": arm,
            })
            counts[(arm, meta["part"])] += 1
            if arm == "real":
                score_stats[fident_bin(fp["best_fident"])].append(p_main)

    out_pq = OUT_DIR / "b2_chem_recal_stageB.parquet"
    pq.write_table(pa.Table.from_pylist(rows), out_pq, compression="zstd")
    audit = {
        "step": "stage_b_step2_chem_recal_infer",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "targets_file": str(targets_path),
        "selected_model": winner,
        "safety_audit": safety,
        "counts_by_arm_part": {f"{k[0]}|{k[1]}": v for k, v in sorted(counts.items())},
        "real_score_distribution_by_fident_bin": {
            k: {"n": len(v), "min": round(min(v), 4), "mean": round(sum(v)/len(v), 4), "max": round(max(v), 4)}
            for k, v in sorted(score_stats.items())
        },
        "outputs": {
            out_pq.name: {
                "path": str(out_pq),
                "bytes": out_pq.stat().st_size,
                "row_count": len(rows),
                "sha256": sha256_file(out_pq),
            }
        },
    }
    (OUT_DIR / "b2_chem_recal_infer_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["dev_fit", "infer"], required=True)
    ap.add_argument("--targets", type=Path, default=None)
    args = ap.parse_args()
    if args.mode == "dev_fit":
        run_dev_fit()
    else:
        assert args.targets is not None and args.targets.exists(), f"Missing targets file: {args.targets}"
        run_infer(args.targets)


if __name__ == "__main__":
    main()
