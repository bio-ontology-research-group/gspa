#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 2 — Chemistry-Class (3-Digit EC) Calibration by Target-vs-Donor Identity.

Implements LOOP_PROTOCOL.md Step 2 + public/README_targets_stageB.md + public/FORMAT_pilot2.md:
  - Combined banlist = ALL 100,000 sealed + decoy families across BOTH targets_pilot2.tsv
    (50,000) AND targets_stageB.tsv (50,000). Hard assertions: 0 banlist families in dev fit,
    0 banlist families as t1prok donors, 0 self-hits.
  - Fits calibrators STRICTLY on dev families ONLY (targets_pilot2.tsv dev + targets_stageB.tsv dev),
    with a deterministic 80/20 stratified dev_train / dev_val split (reporting held-out dev_val
    Brier, log-loss, ECE, and per-fident-bin reliability BOTH overall and on the distribution-matched
    targets_stageB dev_val subset!).
  - Evaluates candidate calibrators on dev_val:
      1. pilot2_old_chem_cal (baseline from Stage A)
      2. eb_fident_only (Empirical Bayes by source x fident_bin, no 0.50 floor)
      3. eb_fident_bits_purity (hierarchical EB by source x fident_bin x bits x purity)
      4. logreg_continuous (L2-regularized logistic regression on donor fident + bits + evalue +
         purity + margin + coverage + hit_count + source interactions)
      5. isotonic_monotone_fident_logreg (PAV isotonic post-calibration per source on logreg score,
         or direct winner by dev_val Brier/ECE)
  - Refits winning model on all dev (targets_pilot2 dev + targets_stageB dev; ZERO sealed families)
    and runs blind inference on targets_stageB.tsv (75,000 families) across arm='real' and
    same-part arm='random_fold_hit', emitting FORMAT_pilot2.md-compliant parquets:
      - b2_chem_recal_typed.parquet
      - b2_chem_recal_go_additive.parquet (v9.5.1 Core GO + recalibrated EC3 -> GO, 0 DAG violations)
      - b2_chem_calibrator.json
      - b2_chem_recal_audit.json
"""
from __future__ import annotations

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
SB_TARGETS_TSV = ROOT / "gspa-v9.6/eval/stage_b/targets_stageB.tsv"
ANCHORS_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_hmm_neighbor_anchors.parquet"
XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
BRIDGE_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
STMT_GO_PQ = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_statement_to_go_map.parquet"
P2_FROZEN_PARAMS = ROOT / "gspa-v9.6/stage_a_predictions/pilot2_struct_neighbor/pilot2_frozen_params.json"

GO_DAG_TSV = ROOT / "gspa-v9.0/data/dgpp_ref/go-dag.tsv"
KO_EC = ROOT / "gspa-v9.0/data/dgpp_ref/go_mapping/ko_ec.tsv"
KEGG_LIST_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_list_ko.tsv"
SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"
FAM_ACTIVESITE_PQ = ROOT / "atlas-refinement-v2/work/p0/fam_activesite.parquet"
HUB_AUDIT_PQ = ROOT / "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet"
V5_SPROT_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet"
V5_T1PROK_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet"
V95_CORE_GO = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
EC_BRACKET_RE = re.compile(r"\[EC:([^\]]+)\]")
KO_RE = re.compile(r"K\d{5}")
GO_ROOTS = {"GO:0003674", "GO:0008150", "GO:0005575"}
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
    dag_anc: dict[str, set[str]] = defaultdict(set)
    with open(GO_DAG_TSV) as f:
        for ln in f:
            if ln.startswith("#") or not ln.strip():
                continue
            c, a = ln.rstrip("\n").split("\t")[:2]
            dag_anc[c].add(a)

    s2go_tbl = pq.read_table(STMT_GO_PQ)
    ec3_to_gos: dict[str, list[str]] = defaultdict(list)
    for st, sid, gid in zip(
        s2go_tbl["statement_type"].to_pylist(),
        s2go_tbl["statement_id"].to_pylist(),
        s2go_tbl["go_id"].to_pylist(),
    ):
        if st == "EC3":
            ec3_to_gos[sid].append(gid)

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
    return {
        "dag_anc": dag_anc,
        "ec3_to_gos": ec3_to_gos,
        "ko_to_ec3": ko_to_ec3,
        "sprot_ec": sprot_ec,
        "tpl_qc": tpl_qc,
    }


def extract_all_duckdb() -> tuple[dict, dict, dict, dict, Path, dict]:
    """Extract fold hits for BOTH old dev (25k) + all targets_stageB (75k), while strictly banning
    ALL 100,000 sealed+decoy families across BOTH target lists from donors AND from dev labels."""
    tmp = OUT_DIR / "_tmp_b2"
    ddb = OUT_DIR / "_ddb_b2"
    tmp.mkdir(parents=True, exist_ok=True)
    ddb.mkdir(parents=True, exist_ok=True)

    p_sb_meta = tmp / "sb_meta.tsv"
    p_dev_labels = tmp / "dev_labels.tsv"
    p_act = tmp / "act.tsv"
    p_sp = tmp / "sp.tsv"
    p_t1 = tmp / "t1.tsv"
    p_v95 = tmp / "sb_v95_go_ge20.parquet"
    p_audit = tmp / "safety_audit.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE p2_t AS
SELECT fam_id, part, COALESCE(CAST(stratum AS VARCHAR), '') AS stratum
FROM read_csv('{P2_TARGETS_TSV}', delim='\t', header=true);

CREATE TEMP TABLE sb_t AS
SELECT fam_id, part, COALESCE(CAST(stratum AS VARCHAR), '') AS stratum
FROM read_csv('{SB_TARGETS_TSV}', delim='\t', header=true);

-- Hard combined banlist: ALL 100,000 sealed + decoy across BOTH target lists
CREATE TEMP TABLE ban AS
SELECT fam_id FROM p2_t WHERE part IN ('sealed', 'decoy')
UNION
SELECT fam_id FROM sb_t WHERE part IN ('sealed', 'decoy');

-- Query set = all 75,000 targets_stageB + 25,000 old targets_pilot2 dev (= 100,000 fams; ZERO old sealed/decoy queried)
CREATE TEMP TABLE qset AS
SELECT fam_id FROM sb_t
UNION
SELECT fam_id FROM p2_t WHERE part = 'dev';

CREATE TEMP TABLE xw AS
SELECT fam_id, COALESCE(n_genomes_v95, 1)::BIGINT AS n_genomes_v95
FROM read_parquet('{XWALK_PQ}');

COPY (
    SELECT t.fam_id, t.part, t.stratum, COALESCE(x.n_genomes_v95, 1)::BIGINT AS n_genomes_v95
    FROM sb_t t LEFT JOIN xw x ON t.fam_id = x.fam_id
) TO '{p_sb_meta}' (HEADER true, DELIMITER '\t');

-- STRICTLY dev labels ONLY (part = 'dev' from p2_t and sb_t, anti-joined against ban!)
CREATE TEMP TABLE anchors AS
SELECT fam_id, ko_raw, ec_raw FROM read_parquet('{ANCHORS_PQ}');

COPY (
    SELECT d.fam_id, d.src_set, d.stratum,
           COALESCE(a.ko_raw, '') AS ko_raw, COALESCE(a.ec_raw, '') AS ec_raw
    FROM (
        SELECT fam_id, 'old_dev' AS src_set, stratum FROM p2_t WHERE part = 'dev'
        UNION ALL
        SELECT fam_id, 'stageB_dev' AS src_set, stratum FROM sb_t WHERE part = 'dev'
    ) d
    LEFT JOIN ban b ON d.fam_id = b.fam_id
    LEFT JOIN anchors a ON d.fam_id = a.fam_id
    WHERE b.fam_id IS NULL
) TO '{p_dev_labels}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE id_bridge AS
SELECT fam_id AS raw_id, fam_id AS v951_id FROM xw
UNION
SELECT atlas_fam_id AS raw_id, v951_fam_id AS v951_id FROM read_parquet('{BRIDGE_PQ}');

COPY (
    SELECT b.v951_id AS fam_id, f.target, f.ecs, f.bits, f.evalue, f.fident, f.qcov, f.tcov
    FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
    INNER JOIN id_bridge b ON f.fam_id = b.raw_id
    INNER JOIN qset q ON b.v951_id = q.fam_id
) TO '{p_act}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT b.v951_id AS fam_id, s.target, s.bits, s.evalue, s.fident, s.qcov, s.tcov
    FROM read_parquet('{V5_SPROT_PQ}') s
    INNER JOIN id_bridge b ON s.fam_id = b.raw_id
    INNER JOIN qset q ON b.v951_id = q.fam_id
) TO '{p_sp}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT bq.v951_id AS fam_id, bt.v951_id AS target_v951, p.bits, p.evalue, p.fident, p.qcov, p.tcov,
           COALESCE(a.ko_raw, '') AS donor_ko, COALESCE(a.ec_raw, '') AS donor_ec
    FROM read_parquet('{V5_T1PROK_PQ}') p
    INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
    INNER JOIN qset q ON bq.v951_id = q.fam_id
    INNER JOIN id_bridge bt ON p.target = bt.raw_id
    INNER JOIN anchors a ON bt.v951_id = a.fam_id
    LEFT JOIN ban bn ON bt.v951_id = bn.fam_id
    WHERE bn.fam_id IS NULL
      AND bt.v951_id != bq.v951_id
      AND (COALESCE(a.ko_raw, '') != '' OR COALESCE(a.ec_raw, '') != '')
) TO '{p_t1}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT g.fam_id, g.go_id, g.prob_v95_p3::DOUBLE AS p
    FROM read_parquet('{V95_CORE_GO}') g
    INNER JOIN sb_t t ON g.fam_id = t.fam_id
    WHERE g.prob_v95_p3 >= 0.20
) TO '{p_v95}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT 'n_ban_total' AS k, COUNT(*)::BIGINT AS v FROM ban
    UNION ALL
    SELECT 'n_overlap_p2_sb', COUNT(*)::BIGINT FROM p2_t a INNER JOIN sb_t b USING (fam_id)
    UNION ALL
    SELECT 'n_dev_in_ban', COUNT(*)::BIGINT
    FROM read_csv('{p_dev_labels}', delim='\t', header=true) d INNER JOIN ban b USING (fam_id)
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
    sp_sql = tmp / "extract_b2.sql"
    sp_sql.write_text(sql)
    with open(sp_sql, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

    safety = {}
    with open(p_audit) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            safety[r["k"]] = int(r["v"])
    assert safety["n_ban_total"] == 100000, f"Expected 100,000 banned fams, got {safety}"
    assert safety["n_overlap_p2_sb"] == 0, f"Overlap between p2 and stageB: {safety}"
    assert safety["n_dev_in_ban"] == 0, f"BLINDNESS VIOLATION (dev in ban): {safety}"
    assert safety["n_t1_ban_donors"] == 0, f"BLINDNESS VIOLATION (t1 ban donors): {safety}"
    assert safety["n_t1_self_hits"] == 0, f"SELF HIT VIOLATION: {safety}"

    sb_meta = {}
    with open(p_sb_meta) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sb_meta[r["fam_id"]] = {"part": r["part"], "stratum": r["stratum"], "n_lineages": int(r["n_genomes_v95"])}

    dev_labels = {}
    with open(p_dev_labels) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            dev_labels[r["fam_id"]] = {
                "src_set": r["src_set"],
                "stratum": r["stratum"],
                "ko_raw": r["ko_raw"],
                "ec_raw": r["ec_raw"],
            }

    return sb_meta, dev_labels, {"act": p_act, "sp": p_sp, "t1": p_t1}, safety, p_v95, {"tmp": tmp, "ddb": ddb}


def build_fold_profiles(hit_paths: dict[str, Path], refs: dict) -> dict[str, dict]:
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

    with open(hit_paths["act"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target, ecs = ps[0], ps[1], ps[2]
            if tpl_qc.get(target, "UNKNOWN").startswith("HUB_"):
                continue
            bits, ev, fident, qcov, tcov = float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6]), float(ps[7])
            _, e3s, _ = parse_ec_tokens(ecs)
            if e3s:
                add_hit(fid, target, e3s, bits, ev, fident, qcov, tcov, "FOLDSEEK_SPROT")

    with open(hit_paths["sp"], "rt", buffering=8 << 20) as f:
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

    with open(hit_paths["t1"], "rt", buffering=8 << 20) as f:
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
    return fold_prof


def fident_bin(fi: float) -> str:
    if fi < 0.12:
        return "lt12"
    if fi < 0.15:
        return "12_15"
    if fi < 0.20:
        return "15_20"
    if fi < 0.25:
        return "20_25"
    if fi < 0.30:
        return "25_30"
    if fi < 0.40:
        return "30_40"
    return "ge40"


FIDENT_BINS = ("lt12", "12_15", "15_20", "20_25", "25_30", "30_40", "ge40")


def feature_vec(fp: dict) -> np.ndarray:
    fi = float(fp["best_fident"])
    bits = float(fp["top_bits"])
    pur = float(fp["ec3_purity"])
    mar = float(fp["ec3_margin"])
    qcov = float(fp["top_qcov"])
    tcov = float(fp["top_tcov"])
    ev = max(1e-300, float(fp["best_evalue"]))
    neg_log10_ev = min(50.0, -math.log10(ev)) / 20.0
    n_hits = math.log1p(float(fp["n_hits_top_ec3"]))
    is_t1 = 1.0 if fp["source"] == "FOLD3DI_T1PROK" else 0.0
    is_fs = 1.0 if fp["source"] == "FOLDSEEK_SPROT" else 0.0
    # Hinged fident splines + alignment strength + source interactions
    return np.array([
        1.0,
        fi,
        min(fi, 0.15),
        max(0.0, min(fi, 0.30) - 0.15),
        max(0.0, fi - 0.30),
        math.log1p(max(0.0, bits) / 100.0),
        neg_log10_ev,
        pur,
        math.log1p(max(0.0, mar) / 50.0),
        min(qcov, tcov),
        n_hits,
        is_t1,
        is_fs,
        is_t1 * fi,
        is_t1 * math.log1p(max(0.0, bits) / 100.0),
        is_fs * fi,
    ], dtype=np.float64)


FEATURE_NAMES = [
    "intercept", "fident", "min(fident,0.15)", "hinge_15_30", "max(0,fident-0.30)",
    "log1p(bits/100)", "clamped_neglog10_ev/20", "ec3_purity", "log1p(margin/50)",
    "min(qcov,tcov)", "log1p(n_hits)", "is_t1prok", "is_foldseek_sprot",
    "is_t1prok*fident", "is_t1prok*log1p(bits/100)", "is_foldseek_sprot*fident",
]


def fit_l2_logreg(X: np.ndarray, y: np.ndarray, l2: float = 1.0) -> np.ndarray:
    n, d = X.shape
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
    return np.clip(1.0 / (1.0 + np.exp(-z)), 0.01, 0.995)


def fit_pav_isotonic(scores: np.ndarray, y: np.ndarray) -> list[tuple[float, float, float]]:
    """Pool-Adjacent-Violators monotone non-decreasing calibration. Returns sorted blocks (x_lo, x_hi, p_val)."""
    order = np.argsort(scores, kind="mergesort")
    xs = scores[order]
    ys = y[order]
    # Blocks: [x_lo, x_hi, sum_y, count]
    blocks: list[list[float]] = []
    for x, yi in zip(xs, ys):
        blocks.append([float(x), float(x), float(yi), 1.0])
        while len(blocks) >= 2 and (blocks[-2][2] / blocks[-2][3]) > (blocks[-1][2] / blocks[-1][3]):
            b2 = blocks.pop()
            b1 = blocks[-1]
            b1[1] = b2[1]
            b1[2] += b2[2]
            b1[3] += b2[3]
    # Slight Laplace smoothing (0.5/1.0) to avoid exact 0.0 or 1.0 probabilities
    return [(b[0], b[1], round(float((b[2] + 0.5) / (b[3] + 1.0)), 4)) for b in blocks]


def apply_pav_isotonic(scores: np.ndarray, blocks: list[tuple[float, float, float]]) -> np.ndarray:
    mids = np.array([0.5 * (b[0] + b[1]) for b in blocks], dtype=np.float64)
    vals = np.array([b[2] for b in blocks], dtype=np.float64)
    return np.interp(scores, mids, vals)


def old_chem_score(fp: dict, p2_params: dict) -> float:
    b_tier = "hi" if fp["top_bits"] >= 350.0 else ("mid" if fp["top_bits"] >= 200.0 else "lo")
    p_tier = "pure" if fp["ec3_purity"] >= 0.85 else "mix"
    src_k = "sprot" if fp["source"] != "FOLD3DI_T1PROK" else "t1prok"
    return float(p2_params["chem_cal"].get(f"{src_k}|{b_tier}|{p_tier}", p2_params["chem_cal"]["default"]))


def cal_metrics(y: np.ndarray, p: np.ndarray, fidents: np.ndarray, sources: list[str]) -> dict:
    p_c = np.clip(p, 1e-6, 1.0 - 1e-6)
    brier = float(np.mean((p - y) ** 2))
    logloss = float(-np.mean(y * np.log(p_c) + (1.0 - y) * np.log(1.0 - p_c)))
    ece = 0.0
    n = len(y)
    for b in range(10):
        lo, hi = b / 10.0, (b + 1) / 10.0
        m = (p >= lo) & (p < hi if b < 9 else p <= hi)
        if np.any(m):
            ece += (np.sum(m) / n) * abs(float(np.mean(p[m])) - float(np.mean(y[m])))
    by_fi = {}
    for bname in FIDENT_BINS:
        idx = [i for i, fi in enumerate(fidents) if fident_bin(fi) == bname]
        if idx:
            yi, pi = y[idx], p[idx]
            by_fi[bname] = {
                "n": len(idx),
                "mean_p": round(float(np.mean(pi)), 4),
                "emp_acc": round(float(np.mean(yi)), 4),
                "gap": round(float(np.mean(pi) - np.mean(yi)), 4),
                "brier": round(float(np.mean((pi - yi) ** 2)), 4),
            }
    by_sprot_fi = {}
    for bname in FIDENT_BINS:
        idx = [i for i, (fi, sr) in enumerate(zip(fidents, sources)) if fident_bin(fi) == bname and sr != "FOLD3DI_T1PROK"]
        if idx:
            yi, pi = y[idx], p[idx]
            by_sprot_fi[bname] = {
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
        "sprot_by_fident_bin": by_sprot_fi,
    }


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
    refs = load_refs()
    sb_meta, dev_labels, hit_paths, safety, p_v95, cleanup = extract_all_duckdb()
    fold_prof = build_fold_profiles(hit_paths, refs)

    # 1. Build dev calibration dataset (80/20 deterministic hash split by fam_id; ZERO sealed families!)
    ko_to_ec3 = refs["ko_to_ec3"]
    rows_tr, rows_va = [], []
    for fid, info in sorted(dev_labels.items()):
        fp = fold_prof.get(fid)
        if fp is None:
            continue
        if not (fp["top_bits"] >= p2_params["chem_min_bits"] and fp["ec3_purity"] >= p2_params["chem_min_purity"] and fp["ec3_margin"] >= p2_params["chem_min_margin"]):
            continue
        _, e3s, _ = parse_ec_tokens(info["ec_raw"])
        for ko in KO_RE.findall(info["ko_raw"]):
            e3s |= ko_to_ec3.get(ko, set())
        if not e3s:
            continue
        y = 1.0 if fp["top_ec3"] in e3s else 0.0
        h = int(hashlib.md5(f"{SEED}|{fid}".encode()).hexdigest()[:8], 16) % 5
        rec = (fid, info["src_set"], fp, y)
        if h == 0:
            rows_va.append(rec)
        else:
            rows_tr.append(rec)

    def unpack(recs):
        X = np.vstack([feature_vec(r[2]) for r in recs])
        y = np.array([r[3] for r in recs], dtype=np.float64)
        fi = np.array([r[2]["best_fident"] for r in recs], dtype=np.float64)
        src = [r[2]["source"] for r in recs]
        old = np.array([old_chem_score(r[2], p2_params) for r in recs], dtype=np.float64)
        src_sets = [r[1] for r in recs]
        bins = [
            ("t1prok" if r[2]["source"] == "FOLD3DI_T1PROK" else "sprot",
             fident_bin(r[2]["best_fident"]),
             "hi" if r[2]["top_bits"] >= 300.0 else "lo",
             "pure" if r[2]["ec3_purity"] >= 0.85 else "mix")
            for r in recs
        ]
        return X, y, fi, src, old, src_sets, bins

    X_tr, y_tr, fi_tr, src_tr, old_tr, ss_tr, bin_tr = unpack(rows_tr)
    X_va, y_va, fi_va, src_va, old_va, ss_va, bin_va = unpack(rows_va)
    sb_va_mask = np.array([s == "stageB_dev" for s in ss_va])

    # Candidate A: EB by (source, fident_bin)
    def fit_eb(y_arr, bin_list):
        sp_prior = {}
        for sk in ("sprot", "t1prok"):
            ys = [y_arr[i] for i in range(len(y_arr)) if bin_list[i][0] == sk]
            sp_prior[sk] = float(np.mean(ys)) if ys else float(np.mean(y_arr))
        c_fi = defaultdict(lambda: [0.0, 0.0])
        c_full = defaultdict(lambda: [0.0, 0.0])
        for i, (sk, fb, bt, pt) in enumerate(bin_list):
            c_fi[f"{sk}|{fb}"][0] += y_arr[i]; c_fi[f"{sk}|{fb}"][1] += 1.0
            c_full[f"{sk}|{fb}|{bt}|{pt}"][0] += y_arr[i]; c_full[f"{sk}|{fb}|{bt}|{pt}"][1] += 1.0
        t_fi = {k: round(float((r + 5.0 * sp_prior[k.split("|")[0]]) / (n + 5.0)), 4) for k, (r, n) in c_fi.items()}
        t_full = {
            k: round(float((r + 10.0 * t_fi.get("|".join(k.split("|")[:2]), sp_prior[k.split("|")[0]])) / (n + 10.0)), 4)
            for k, (r, n) in c_full.items()
        }
        return sp_prior, t_fi, t_full

    sp_pr, eb_fi_tr, eb_full_tr = fit_eb(y_tr, bin_tr)
    p_va_eb_fi = np.array([eb_fi_tr.get(f"{sk}|{fb}", sp_pr[sk]) for sk, fb, _, _ in bin_va])
    p_va_eb_full = np.array([eb_full_tr.get(f"{sk}|{fb}|{bt}|{pt}", eb_fi_tr.get(f"{sk}|{fb}", sp_pr[sk])) for sk, fb, bt, pt in bin_va])

    # Candidate B: L2-regularized Logistic Regression (choose l2 by dev_val Brier)
    best_l2 = 1.0
    best_br = 1e9
    best_w = None
    for l2 in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0):
        w = fit_l2_logreg(X_tr, y_tr, l2=l2)
        pv = predict_logreg(X_va, w)
        br = float(np.mean((pv - y_va) ** 2))
        if br < best_br:
            best_br = br; best_l2 = l2; best_w = w
    p_va_lr = predict_logreg(X_va, best_w)

    # Candidate C: Logistic Regression + PAV isotonic calibration fitted on dev_train out-of-fold (5-fold CV inside dev_train!)
    oof_lr = np.zeros(len(y_tr), dtype=np.float64)
    for kfold in range(5):
        m_val = np.array([(i % 5) == kfold for i in range(len(y_tr))])
        wk = fit_l2_logreg(X_tr[~m_val], y_tr[~m_val], l2=best_l2)
        oof_lr[m_val] = predict_logreg(X_tr[m_val], wk)
    pav_tr = fit_pav_isotonic(oof_lr, y_tr)
    p_va_iso = apply_pav_isotonic(p_va_lr, pav_tr)

    # Evaluate all 5 on BOTH full dev_val AND distribution-matched stageB_dev_val
    def eval_all(mask):
        idx = np.where(mask)[0]
        src_s = [src_va[i] for i in idx]
        return {
            "pilot2_old_chem_cal": cal_metrics(y_va[idx], old_va[idx], fi_va[idx], src_s),
            "eb_fident_only": cal_metrics(y_va[idx], p_va_eb_fi[idx], fi_va[idx], src_s),
            "eb_fident_bits_purity": cal_metrics(y_va[idx], p_va_eb_full[idx], fi_va[idx], src_s),
            "logreg_continuous": cal_metrics(y_va[idx], p_va_lr[idx], fi_va[idx], src_s),
            "logreg_plus_isotonic": cal_metrics(y_va[idx], p_va_iso[idx], fi_va[idx], src_s),
        }

    va_all = eval_all(np.ones(len(y_va), dtype=bool))
    va_sb = eval_all(sb_va_mask)

    # Select winner strictly by full dev_val Brier score (among the 4 new models)
    new_names = ("eb_fident_only", "eb_fident_bits_purity", "logreg_continuous", "logreg_plus_isotonic")
    winner = min(new_names, key=lambda k: va_all[k]["brier"])

    # Refit final parameters on ALL dev (dev_train + dev_val; ZERO sealed families!)
    X_all = np.vstack([X_tr, X_va])
    y_all = np.concatenate([y_tr, y_va])
    bin_all = bin_tr + bin_va
    sp_pr_all, eb_fi_all, eb_full_all = fit_eb(y_all, bin_all)
    w_all = fit_l2_logreg(X_all, y_all, l2=best_l2)
    oof_all = np.zeros(len(y_all), dtype=np.float64)
    for kfold in range(5):
        m_val = np.array([(i % 5) == kfold for i in range(len(y_all))])
        wk = fit_l2_logreg(X_all[~m_val], y_all[~m_val], l2=best_l2)
        oof_all[m_val] = predict_logreg(X_all[m_val], wk)
    pav_all = fit_pav_isotonic(oof_all, y_all)

    calibrator = {
        "step": "stage_b_step2_chem_recal",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "safety_audit": safety,
        "chem_gates_unchanged_from_pilot2": {
            "chem_min_bits": p2_params["chem_min_bits"],
            "chem_min_purity": p2_params["chem_min_purity"],
            "chem_min_margin": p2_params["chem_min_margin"],
        },
        "dev_counts": {
            "n_dev_train": int(len(y_tr)),
            "n_dev_val_all": int(len(y_va)),
            "n_dev_val_stageB_dev": int(np.sum(sb_va_mask)),
            "n_all_dev_refit": int(len(y_all)),
        },
        "selected_model": winner,
        "best_logreg_l2": best_l2,
        "feature_names": FEATURE_NAMES,
        "dev_val_all_comparison": va_all,
        "dev_val_stageB_dev_only_comparison": va_sb,
        "fitted_on_all_dev": {
            "src_prior": {k: round(v, 4) for k, v in sp_pr_all.items()},
            "eb_fident_table": eb_fi_all,
            "eb_full_table": eb_full_all,
            "logreg_weights": [round(float(x), 6) for x in w_all],
            "pav_isotonic_blocks": pav_all,
        },
    }
    cal_path = OUT_DIR / "b2_chem_calibrator.json"
    cal_path.write_text(json.dumps(calibrator, indent=2) + "\n")

    # 2. Blind inference on targets_stageB.tsv (75,000 families x 2 arms: real + same-part random_fold_hit)
    rng = random.Random(SEED)
    by_part: dict[str, list[str]] = defaultdict(list)
    for fid, m in sorted(sb_meta.items()):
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
            assert sb_meta[fid]["part"] == sb_meta[donor]["part"]
            assert fid != donor
            rfold_perm[fid] = donor

    # Load v9.5.1 Core GO baseline for targets_stageB.tsv
    v95_tbl = pq.read_table(p_v95)
    v95_by_fam: dict[str, list[tuple[str, float]]] = defaultdict(list)
    for fid, gid, p in zip(v95_tbl["fam_id"].to_pylist(), v95_tbl["go_id"].to_pylist(), v95_tbl["p"].to_pylist()):
        v95_by_fam[fid].append((gid, float(p)))

    def score_all_models(fp: dict) -> tuple[float, float, float, float]:
        sk = "t1prok" if fp["source"] == "FOLD3DI_T1PROK" else "sprot"
        fb = fident_bin(fp["best_fident"])
        bt = "hi" if fp["top_bits"] >= 300.0 else "lo"
        pt = "pure" if fp["ec3_purity"] >= 0.85 else "mix"
        p_lr = round(float(predict_logreg(feature_vec(fp)[None, :], w_all)[0]), 4)
        p_iso = round(float(apply_pav_isotonic(np.array([p_lr]), pav_all)[0]), 4)
        p_eb_fi = float(eb_fi_all.get(f"{sk}|{fb}", sp_pr_all[sk]))
        p_eb_full = float(eb_full_all.get(f"{sk}|{fb}|{bt}|{pt}", p_eb_fi))
        m_map = {
            "eb_fident_only": p_eb_fi,
            "eb_fident_bits_purity": p_eb_full,
            "logreg_continuous": p_lr,
            "logreg_plus_isotonic": p_iso,
        }
        return m_map[winner], p_lr, p_iso, p_eb_fi

    ec3_to_gos = refs["ec3_to_gos"]
    dag_anc = refs["dag_anc"]
    typed_pq = OUT_DIR / "b2_chem_recal_typed.parquet"
    go_add_pq = OUT_DIR / "b2_chem_recal_go_additive.parquet"

    typed_schema = pa.schema([
        ("fam_id", pa.string()),
        ("assertion_type", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
        ("score", pa.float64()),
        ("evidence_source", pa.string()),
        ("n_lineages", pa.int64()),
        ("fold_hit_id", pa.string()),
        ("fold_evalue", pa.float64()),
        ("n_neighbour_votes", pa.int64()),
        ("arm", pa.string()),
        ("score_old_pilot2", pa.float64()),
        ("score_logreg", pa.float64()),
        ("score_logreg_iso", pa.float64()),
        ("score_eb_fident", pa.float64()),
        ("best_fident", pa.float64()),
        ("fident_bin", pa.string()),
        ("top_bits", pa.float64()),
        ("ec3_purity", pa.float64()),
        ("ec3_margin", pa.float64()),
    ])
    go_schema = pa.schema([
        ("fam_id", pa.string()),
        ("go_id", pa.string()),
        ("p", pa.float64()),
        ("arm", pa.string()),
    ])

    counts = Counter()
    score_dist = defaultdict(list)
    n_go_rows = Counter()
    fids_sorted = sorted(sb_meta.keys())

    with (
        pq.ParquetWriter(typed_pq, typed_schema, compression="zstd") as w_ty,
        pq.ParquetWriter(go_add_pq, go_schema, compression="zstd") as w_go,
    ):
        for arm in ("real", "random_fold_hit"):
            ty_cols = {k: [] for k in typed_schema.names}
            go_f, go_g, go_p = [], [], []
            for fid in fids_sorted:
                meta = sb_meta[fid]
                src_fid = rfold_perm[fid] if arm == "random_fold_hit" else fid
                fp = fold_prof.get(src_fid)
                fired = (
                    fp is not None
                    and fp["top_bits"] >= p2_params["chem_min_bits"]
                    and fp["ec3_purity"] >= p2_params["chem_min_purity"]
                    and fp["ec3_margin"] >= p2_params["chem_min_margin"]
                )
                add_map = {g: p for g, p in v95_by_fam.get(fid, [])}
                if fired:
                    p_main, p_lr, p_iso, p_eb_fi = score_all_models(fp)
                    p_old = old_chem_score(fp, p2_params)
                    ty_cols["fam_id"].append(fid)
                    ty_cols["assertion_type"].append("CHEMISTRY_CLASS_FOLD")
                    ty_cols["statement_kind"].append("EC")
                    ty_cols["statement"].append(fp["top_ec3"])
                    ty_cols["score"].append(p_main)
                    ty_cols["evidence_source"].append(fp["source"])
                    ty_cols["n_lineages"].append(meta["n_lineages"])
                    ty_cols["fold_hit_id"].append(fp["best_target"])
                    ty_cols["fold_evalue"].append(float(fp["best_evalue"]))
                    ty_cols["n_neighbour_votes"].append(0)
                    ty_cols["arm"].append(arm)
                    ty_cols["score_old_pilot2"].append(p_old)
                    ty_cols["score_logreg"].append(p_lr)
                    ty_cols["score_logreg_iso"].append(p_iso)
                    ty_cols["score_eb_fident"].append(p_eb_fi)
                    ty_cols["best_fident"].append(round(fp["best_fident"], 4))
                    ty_cols["fident_bin"].append(fident_bin(fp["best_fident"]))
                    ty_cols["top_bits"].append(round(fp["top_bits"], 2))
                    ty_cols["ec3_purity"].append(round(fp["ec3_purity"], 4))
                    ty_cols["ec3_margin"].append(round(fp["ec3_margin"], 2))
                    counts[(arm, meta["part"])] += 1
                    if arm == "real":
                        score_dist[fident_bin(fp["best_fident"])].append(p_main)

                    # Propagate EC3 -> GO (no aspect roots, upward DAG monotonicity enforced)
                    for dg in ec3_to_gos.get(fp["top_ec3"], []):
                        for anc in dag_anc.get(dg, {dg}):
                            if anc in GO_ROOTS:
                                continue
                            if p_main > add_map.get(anc, 0.0):
                                add_map[anc] = p_main
                    for c_go, c_p in list(add_map.items()):
                        for anc in dag_anc.get(c_go, ()):
                            if anc in add_map and c_p > add_map[anc]:
                                add_map[anc] = c_p

                for g, p in add_map.items():
                    if p >= 0.20:
                        go_f.append(fid); go_g.append(g); go_p.append(p)

            if ty_cols["fam_id"]:
                w_ty.write_table(pa.table(ty_cols, schema=typed_schema))
            if go_f:
                w_go.write_table(pa.table({"fam_id": go_f, "go_id": go_g, "p": go_p, "arm": [arm] * len(go_f)}, schema=go_schema))
            n_go_rows[arm] = len(go_f)

    # Verify 0 GO DAG monotonicity violations on real arm!
    mono_viol = 0
    go_real_tbl = pq.read_table(go_add_pq, filters=[("arm", "=", "real")])
    by_f: dict[str, dict[str, float]] = defaultdict(dict)
    for f, g, p in zip(go_real_tbl["fam_id"].to_pylist(), go_real_tbl["go_id"].to_pylist(), go_real_tbl["p"].to_pylist()):
        by_f[f][g] = p
    for f, gmap in by_f.items():
        for g, p in gmap.items():
            for anc in dag_anc.get(g, ()):
                if anc in gmap and gmap[anc] + 1e-9 < p:
                    mono_viol += 1
    assert mono_viol == 0, f"GO DAG monotonicity violation: {mono_viol}"

    shutil.rmtree(cleanup["tmp"], ignore_errors=True)
    shutil.rmtree(cleanup["ddb"], ignore_errors=True)

    audit = {
        "step": "stage_b_step2_chem_recal",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "safety_audit": safety,
        "selected_model": winner,
        "best_logreg_l2": best_l2,
        "go_dag_monotonicity_violations_real": mono_viol,
        "dev_val_all_summary": {k: {"brier": v["brier"], "logloss": v["logloss"], "ece_10bin": v["ece_10bin"]} for k, v in va_all.items()},
        "dev_val_stageB_dev_summary": {k: {"brier": v["brier"], "logloss": v["logloss"], "ece_10bin": v["ece_10bin"]} for k, v in va_sb.items()},
        "blind_counts_by_arm_part": {f"{k[0]}|{k[1]}": v for k, v in sorted(counts.items())},
        "go_additive_rows_by_arm": dict(n_go_rows),
        "real_score_distribution_by_fident_bin": {
            k: {"n": len(v), "min": round(min(v), 4), "mean": round(sum(v) / len(v), 4), "max": round(max(v), 4)}
            for k, v in sorted(score_dist.items())
        },
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in [typed_pq, go_add_pq, cal_path]
        },
    }
    (OUT_DIR / "b2_chem_recal_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
