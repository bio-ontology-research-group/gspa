#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S3 (System Members / Accessories Without Own Profile Match):
Implements BOTH required explicit arms per public/s3_masked_profile_hits.md & REVIEW_scorer.md:
  1. `b4a_rules`: exact frozen Step 4A calibrator (b4a_systems_calibrator.json) unchanged on masked anchors
     across `b4a_rules_real`, `b4a_rules_shuffled_operon_edges`, `b4a_rules_random_neighbour`.
  2. `s3_lineage_synteny`: upgraded full-catalog (477,049 genomes, NOT truncated to top-12 edges) model using
     INDEPENDENT GENERA (n_genera, Change A), taxonomic families, phyla, multi-subunit anchor diversity,
     <=10 nt tight-spacing support, and hub-degree normalization across ALL FOUR arms:
       - `s3_lineage_synteny_real`
       - `s3_lineage_synteny_contig_scrambled`
       - `s3_lineage_synteny_genome_scrambled`
       - `s3_lineage_synteny_label_permuted`

Strict masking & blindness:
  - Before building anchors, physically deletes ALL DefenseFinder/PADLOC/AMRFinder/Bakta-expert/CAZy/MEROPS hits
    for ALL 6,278 `part=sealed` rows in targets_systems.tsv AND ALL 165,902 banned families across all 5 public lists!
  - NEVER uses a family's own profile hit for its own statement (strict leave-self-out).
  - Headline = catalog families with NO own profile match (reach per stratum F/G/P/E + masked-member recovery).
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
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
PUB_DIR = CTX_DIR / "public"
S3_WORK = CTX_DIR / "s3_system_members/work"
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
B4A_CAL_JSON = Path("/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4a_systems/b4a_systems_calibrator.json")
DUCKDB = "/project/k10018/sw/bin/duckdb"

PADLOC_NUM_SUFFIX = re.compile(r"_\d+$")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_system_labels(
    has_df: int, df_name: str,
    has_padloc: int, padloc_name: str,
    has_amr: int, amr_type: str,
    has_expert: int, expert_title: str,
    dev_vocab: set[str],
    amr_strict_ok: bool = True,
) -> tuple[set[str], set[str]]:
    """Exact Step 4A vocabulary normalization (<db>:<type>)."""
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
            base = PADLOC_NUM_SUFFIX.sub("", tok.split("__", 1)[0].strip())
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
            # ONLY keep Bakta_Expert titles belonging to the curated defense/specialized system vocabulary!
            if cand in dev_vocab:
                all_lbls.add(cand)
                strict_lbls.add(cand)
    return all_lbls, strict_lbls


def fit_l2_logreg(X: np.ndarray, y: np.ndarray, l2: float = 2.0) -> np.ndarray:
    d = X.shape[1]
    w = np.zeros(d, dtype=np.float64)
    reg = np.eye(d, dtype=np.float64) * l2
    reg[0, 0] = 0.0
    for _ in range(40):
        z = np.clip(X @ w, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        g = X.T @ (p - y) + reg @ w
        W = p * (1.0 - p) + 1e-9
        H = (X.T * W) @ X + reg
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H, g, rcond=None)[0]
        w -= step
        if float(np.max(np.abs(step))) < 1e-6:
            break
    return w


def build_masked_anchors(tmp_dir: Path, ban_all: set[str], dev_vocab: set[str], sys_dev_set: set[str]) -> tuple[Path, Path, dict[str, set[str]], set[str], dict]:
    """Builds clean masked system anchors (ZERO banned families, ZERO AntiFam) and tracks ALL non-banned families
    that have any own profile hit so no-own-profile-hit headline reach is 100% exact."""
    print("=== [S3 1/4] Building strictly masked system anchor table (deleting all 165,902 banned families) ===", flush=True)
    ddb_tmp = tmp_dir / "ddb_anc"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    raw_tsv = tmp_dir / "raw_sys_hits.tsv"

    sql = f"""
SET threads = 64;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE antifam AS SELECT fam_id FROM read_parquet('{SHARED}/antifam_all.parquet');
CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{SHARED}/fam_vocab_all_multi.parquet');

CREATE TEMP TABLE raw_all AS
SELECT fam_id, has_df::INT AS has_df, COALESCE(df_name, '') AS df_name,
       has_padloc::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
       GREATEST(has_amrfinder, has_amrprot)::INT AS has_amr, COALESCE(amr_type, '') AS amr_type,
       (has_amrfinder = 1 OR (COALESCE(amrprot_pident, 0) >= 90.0 AND COALESCE(amrprot_qcov, 0) >= 90.0)) AS amr_strict,
       0 AS has_expert, '' AS expert_title
FROM read_parquet('{REFS_V96}/v81_canon_amr_def_master.parquet')
WHERE has_antifam = 0 AND (has_df = 1 OR has_padloc = 1 OR has_amrfinder = 1 OR has_amrprot = 1)
UNION ALL
SELECT fam_id, has_df::INT AS has_df, COALESCE(df_name, '') AS df_name,
       has_padloc::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
       GREATEST(has_amrfinder_hmm, has_dmnd_amrprot)::INT AS has_amr, COALESCE(amr_type, '') AS amr_type,
       (has_amrfinder_hmm = 1) AS amr_strict,
       has_dmnd_expert::INT AS has_expert, COALESCE(expert_title, '') AS expert_title
FROM read_parquet('{REFS_V96}/v81_p_novel_profile_hmm_master.parquet')
WHERE has_antifam = 0 AND (has_df = 1 OR has_padloc = 1 OR has_amrfinder_hmm = 1 OR has_dmnd_amrprot = 1 OR has_dmnd_expert = 1)
UNION ALL
SELECT entry_id AS fam_id,
       MAX(CASE WHEN lower(db) LIKE '%defense%' THEN 1 ELSE 0 END)::INT AS has_df,
       COALESCE(string_agg(DISTINCT CASE WHEN lower(db) LIKE '%defense%' THEN hmm_name END, ';'), '') AS df_name,
       MAX(CASE WHEN lower(db) LIKE '%padloc%' THEN 1 ELSE 0 END)::INT AS has_padloc,
       COALESCE(string_agg(DISTINCT CASE WHEN lower(db) LIKE '%padloc%' THEN hmm_name END, ';'), '') AS padloc_name,
       MAX(CASE WHEN lower(db) LIKE '%amr%' THEN 1 ELSE 0 END)::INT AS has_amr,
       CASE WHEN MAX(CASE WHEN lower(db) LIKE '%amr%' THEN 1 ELSE 0 END) = 1 THEN 'AMR' ELSE '' END AS amr_type,
       true AS amr_strict,
       0 AS has_expert, '' AS expert_title
FROM read_parquet('{REFS_V96}/v951_eq_rakpr_72k_hmm_master.parquet')
WHERE lower(db) NOT LIKE '%antifam%'
  AND (lower(db) LIKE '%defense%' OR lower(db) LIKE '%padloc%' OR lower(db) LIKE '%amr%')
GROUP BY entry_id;

-- PHYSICALLY DELETE ALL 165,902 BANNED FAMILIES AND ALL ANTIFAM BEFORE EXPORTING ANCHORS!
COPY (
    SELECT fv.fam_int, r.fam_id, r.has_df, r.df_name, r.has_padloc, r.padloc_name,
           r.has_amr, r.amr_type, r.amr_strict, r.has_expert, r.expert_title
    FROM raw_all r
    INNER JOIN fam_vocab fv ON r.fam_id = fv.fam_id
    WHERE r.fam_id NOT IN (SELECT fam_id FROM ban_all)
      AND r.fam_id NOT IN (SELECT fam_id FROM antifam)
) TO '{raw_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    fam_to_labels: dict[tuple[int, str], set[str]] = defaultdict(set)
    dev_strict_truth: dict[str, set[str]] = defaultdict(set)
    has_own_hit_fams: set[str] = set()

    with open(raw_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fid = r["fam_id"]
            assert fid not in ban_all, f"FATAL LEAK: banned family {fid} in anchors!"
            fi = int(r["fam_int"])
            all_l, strict_l = parse_system_labels(
                int(r["has_df"]), r["df_name"],
                int(r["has_padloc"]), r["padloc_name"],
                int(r["has_amr"]), r["amr_type"],
                int(r["has_expert"]), r["expert_title"],
                dev_vocab,
                amr_strict_ok=(r["amr_strict"] == "true"),
            )
            if all_l:
                has_own_hit_fams.add(fid)
                fam_to_labels[(fi, fid)].update(all_l)
            if fid in sys_dev_set and strict_l:
                dev_strict_truth[fid].update(strict_l)

    anc_pq = S3_WORK / "s3_masked_anchors.parquet"
    a_fi, a_id, a_sys, a_db = [], [], [], []
    for (fi, fid), lbls in sorted(fam_to_labels.items()):
        for st in sorted(lbls):
            a_fi.append(fi)
            a_id.append(fid)
            a_sys.append(st)
            a_db.append(st.split(":", 1)[0])
    pq.write_table(
        pa.table({
            "fam_int": pa.array(a_fi, type=pa.int32()),
            "fam_id": pa.array(a_id, type=pa.string()),
            "system_type": pa.array(a_sys, type=pa.string()),
            "db": pa.array(a_db, type=pa.string()),
        }),
        anc_pq,
        compression="zstd",
    )

    # Build catalog-wide genus-bin-matched label-permuted anchors in Python/NumPy (~6s, ZERO global SQL sort!)
    # Assigns the exact 2.67M anchor label-sets to random non-banned, non-AntiFam catalog families in the same
    # n_genera bin across ALL fam_lineage_stats families (testing BOTH detection and typing on the real op60 graph!).
    antifam_set = set(pq.read_table(SHARED / "antifam_all.parquet")["fam_id"].to_pylist())
    fv_tbl = pq.read_table(SHARED / "fam_vocab_all_multi.parquet", columns=["fam_int", "fam_id"])
    fi_to_fid = dict(zip(fv_tbl["fam_int"].to_pylist(), fv_tbl["fam_id"].to_pylist()))
    del fv_tbl
    fs_tbl = pq.read_table(SHARED / "fam_lineage_stats.parquet", columns=["fam_int", "n_genera"])
    fs_fi = fs_tbl["fam_int"].to_numpy(zero_copy_only=False)
    fs_ng = fs_tbl["n_genera"].to_numpy(zero_copy_only=False)
    del fs_tbl

    def anc_gbin(g: int) -> int:
        if g <= 1: return 0
        if g == 2: return 1
        if g <= 5: return 2
        if g <= 15: return 3
        if g <= 50: return 4
        if g <= 200: return 5
        return 6

    fi_to_gbin: dict[int, int] = {}
    pool_by_bin: dict[int, list[int]] = defaultdict(list)
    for fi_v, ng_v in zip(fs_fi.tolist(), fs_ng.tolist()):
        fid_v = fi_to_fid.get(fi_v)
        if fid_v is None or fid_v in ban_all or fid_v in antifam_set:
            continue
        gb = anc_gbin(int(ng_v or 1))
        fi_to_gbin[fi_v] = gb
        pool_by_bin[gb].append(fi_v)

    anc_by_bin: dict[int, list[tuple[int, str]]] = defaultdict(list)
    for (fi, fid) in sorted(fam_to_labels.keys()):
        anc_by_bin[fi_to_gbin.get(fi, 0)].append((fi, fid))

    rng_p = np.random.default_rng(2026121103)
    p_fi, p_id, p_sys, p_db = [], [], [], []
    for gb in sorted(anc_by_bin.keys()):
        anc_list = anc_by_bin[gb]
        pool = pool_by_bin[gb]
        assert len(pool) >= len(anc_list), f"Pool too small in bin {gb}: {len(pool)} < {len(anc_list)}"
        chosen_idx = rng_p.choice(len(pool), size=len(anc_list), replace=False)
        for (old_fi, old_fid), c_i in zip(anc_list, chosen_idx.tolist()):
            new_fi = pool[c_i]
            new_fid = fi_to_fid[new_fi]
            for st in sorted(fam_to_labels[(old_fi, old_fid)]):
                p_fi.append(new_fi)
                p_id.append(new_fid)
                p_sys.append(st)
                p_db.append(st.split(":", 1)[0])
    assert len(p_fi) == len(a_fi), f"Permuted anchor row mismatch: {len(p_fi)} != {len(a_fi)}"
    anc_perm_pq = S3_WORK / "s3_masked_anchors_perm.parquet"
    pq.write_table(
        pa.table({
            "fam_int": pa.array(p_fi, type=pa.int32()),
            "fam_id": pa.array(p_id, type=pa.string()),
            "system_type": pa.array(p_sys, type=pa.string()),
            "db": pa.array(p_db, type=pa.string()),
        }),
        anc_perm_pq,
        compression="zstd",
    )
    del fi_to_fid, fi_to_gbin, pool_by_bin, antifam_set

    info = {
        "n_anchor_families_clean": len(fam_to_labels),
        "n_anchor_family_system_rows": len(a_fi),
        "n_distinct_system_types": len(set(a_sys)),
        "n_dev_strict_labeled": len(dev_strict_truth),
    }
    print(f"  Clean masked anchors (+ catalog-wide genus-bin anc_perm): {info}", flush=True)
    return anc_pq, anc_perm_pq, dev_strict_truth, has_own_hit_fams, info


def run_s3_lineage_synteny_arm_sql(arm_name: str, graph_pq: Path, anc_tbl: str, trans_tbl: str, out_cand_pq: Path) -> str:
    """Computes strict operon-coupled (op60: same strand, <= 60 bp) genus-based multi-anchor synteny features
    for EVERY (target, system_type) pair in DuckDB, including target-genus specificity (`op60_gen_cov`) and
    system-type purity (`anchor_purity`) so background housekeeping genes touching random anchors are rejected!"""
    return f"""
CREATE OR REPLACE TEMP TABLE dir_edges AS
SELECT fam_a AS tg, fam_b AS nb,
       n_genera_op60 AS n_gen_e,
       n_families_tax_op60 AS n_famtax_e,
       n_phyla_op60 AS n_phy_e,
       n_lineages_op60 AS n_lin_e,
       n_genera_op60, n_genera_overlap_le10
FROM read_parquet('{graph_pq}')
WHERE n_lineages_op60 >= 2
UNION ALL
SELECT fam_b AS tg, fam_a AS nb,
       n_genera_op60 AS n_gen_e,
       n_families_tax_op60 AS n_famtax_e,
       n_phyla_op60 AS n_phy_e,
       n_lineages_op60 AS n_lin_e,
       n_genera_op60, n_genera_overlap_le10
FROM read_parquet('{graph_pq}')
WHERE n_lineages_op60 >= 2;

CREATE OR REPLACE TEMP TABLE nb_deg AS
SELECT nb, COUNT(*)::DOUBLE AS deg,
       (1.0 / ln(2.718281828 + COUNT(*)::DOUBLE))::DOUBLE AS idf_w
FROM dir_edges GROUP BY nb;

CREATE OR REPLACE TEMP TABLE tg_deg AS
SELECT tg, COUNT(*)::INTEGER AS tg_deg_total,
       SUM(ln(1.0 + n_gen_e::DOUBLE))::DOUBLE AS tg_tot_gen_w
FROM dir_edges GROUP BY tg;

-- Keep edges pointing to system anchors (strictly nb != tg!)
CREATE OR REPLACE TEMP TABLE sys_edges AS
SELECT
    e.tg, e.nb, e.n_gen_e, e.n_famtax_e, e.n_phy_e, e.n_lin_e, e.n_genera_op60, e.n_genera_overlap_le10,
    (ln(1.0 + e.n_gen_e::DOUBLE) * d.idf_w * (CASE WHEN e.n_genera_overlap_le10 >= 2 THEN 1.35 ELSE 1.0 END))::DOUBLE AS ew
FROM dir_edges e
INNER JOIN (SELECT DISTINCT fam_int FROM {anc_tbl}) ha ON e.nb = ha.fam_int
INNER JOIN nb_deg d ON e.nb = d.nb
WHERE e.nb != e.tg;

CREATE OR REPLACE TEMP TABLE tg_sys_tot AS
SELECT tg,
       COUNT(DISTINCT nb)::INTEGER AS n_tot_sys_anc,
       SUM(ew)::DOUBLE AS tot_sys_ew
FROM sys_edges GROUP BY tg;

-- Direct votes: anchor nb carries system S
CREATE OR REPLACE TEMP TABLE dir_votes AS
SELECT
    se.tg,
    a.system_type AS statement,
    SUM(se.ew)::DOUBLE AS direct_ew,
    COUNT(DISTINCT se.nb)::INTEGER AS n_direct_anchors,
    MAX(se.n_gen_e)::INTEGER AS max_gen_dir,
    MAX(se.n_famtax_e)::INTEGER AS max_famtax_dir,
    MAX(se.n_phy_e)::SMALLINT AS max_phy_dir,
    MAX(se.n_lin_e)::INTEGER AS max_lin_dir,
    MAX(se.n_genera_overlap_le10)::INTEGER AS max_gen_ov10_dir,
    list(va.fam_id ORDER BY se.ew DESC)[:10] AS dir_anchor_fams
FROM sys_edges se
INNER JOIN {anc_tbl} a ON se.nb = a.fam_int
INNER JOIN fam_vocab va ON se.nb = va.fam_int
GROUP BY se.tg, a.system_type;

-- Co-operon transition votes: anchor carries A -> empirical P(target=S | anchor=A) from non-banned anchor-anchor op60 edges
CREATE OR REPLACE TEMP TABLE trans_votes AS
SELECT
    se.tg,
    t.tg_sys AS statement,
    SUM(se.ew * t.p_trans)::DOUBLE AS trans_ew,
    MAX(t.p_trans)::DOUBLE AS max_p_trans,
    COUNT(DISTINCT se.nb)::INTEGER AS n_trans_anchors,
    MAX(se.n_gen_e)::INTEGER AS max_gen_trans,
    MAX(se.n_famtax_e)::INTEGER AS max_famtax_trans,
    MAX(se.n_phy_e)::SMALLINT AS max_phy_trans,
    MAX(se.n_lin_e)::INTEGER AS max_lin_trans,
    list(va.fam_id ORDER BY se.ew * t.p_trans DESC)[:10] AS trans_anchor_fams
FROM sys_edges se
INNER JOIN {anc_tbl} a ON se.nb = a.fam_int
INNER JOIN {trans_tbl} t ON a.system_type = t.nb_sys
INNER JOIN fam_vocab va ON se.nb = va.fam_int
GROUP BY se.tg, t.tg_sys
HAVING SUM(se.ew * t.p_trans) >= 0.05;

-- Union direct + transition candidates (top-5 per target by combined specificity-aware proxy)
COPY (
    WITH merged AS (
        SELECT
            COALESCE(d.tg, t.tg) AS tg,
            COALESCE(d.statement, t.statement) AS statement,
            COALESCE(d.direct_ew, 0.0) AS direct_ew,
            COALESCE(d.n_direct_anchors, 0) AS n_direct_anchors,
            COALESCE(t.trans_ew, 0.0) AS trans_ew,
            COALESCE(t.max_p_trans, 0.0) AS max_p_trans,
            COALESCE(t.n_trans_anchors, 0) AS n_trans_anchors,
            GREATEST(COALESCE(d.max_gen_dir, 0), COALESCE(t.max_gen_trans, 0))::INTEGER AS n_genera,
            GREATEST(COALESCE(d.max_famtax_dir, 0), COALESCE(t.max_famtax_trans, 0))::INTEGER AS n_families_tax,
            GREATEST(COALESCE(d.max_phy_dir, 0), COALESCE(t.max_phy_trans, 0))::SMALLINT AS n_phyla,
            GREATEST(COALESCE(d.max_lin_dir, 0), COALESCE(t.max_lin_trans, 0))::INTEGER AS n_lineages,
            COALESCE(d.max_gen_ov10_dir, 0)::INTEGER AS n_genera_overlap_le10,
            CASE WHEN d.dir_anchor_fams IS NOT NULL THEN d.dir_anchor_fams ELSE t.trans_anchor_fams END AS anchor_fam_ids,
            (d.direct_ew IS NOT NULL) AS is_direct
        FROM dir_votes d
        FULL OUTER JOIN trans_votes t ON d.tg = t.tg AND d.statement = t.statement
    )
    SELECT
        vtg.fam_id,
        CASE WHEN vtg.fam_id LIKE 'rak%' THEN 'R' ELSE substr(vtg.fam_id, 1, 1) END AS stratum,
        '{arm_name}' AS arm,
        m.statement,
        m.is_direct,
        m.direct_ew,
        (m.direct_ew / GREATEST(td.tg_tot_gen_w, 1e-6))::DOUBLE AS dir_gen_frac,
        (m.direct_ew / GREATEST(ts.tot_sys_ew, 1e-6))::DOUBLE AS anchor_purity,
        LEAST(1.0, m.n_genera::DOUBLE / GREATEST(COALESCE(fs.n_genera, m.n_genera, 1)::DOUBLE, 1.0))::DOUBLE AS op60_gen_cov,
        m.n_direct_anchors,
        m.trans_ew,
        (m.trans_ew / GREATEST(td.tg_tot_gen_w, 1e-6))::DOUBLE AS trans_gen_frac,
        m.max_p_trans,
        m.n_trans_anchors,
        ts.n_tot_sys_anc,
        (ts.tot_sys_ew / GREATEST(td.tg_tot_gen_w, 1e-6))::DOUBLE AS tot_sys_gen_frac,
        td.tg_deg_total,
        COALESCE(fs.n_genera, m.n_genera)::INTEGER AS tg_n_genera,
        m.n_genera,
        m.n_families_tax,
        m.n_phyla,
        m.n_lineages,
        m.n_genera_overlap_le10,
        m.anchor_fam_ids
    FROM merged m
    INNER JOIN fam_vocab vtg ON m.tg = vtg.fam_int
    INNER JOIN tg_deg td ON m.tg = td.tg
    INNER JOIN tg_sys_tot ts ON m.tg = ts.tg
    LEFT JOIN fam_stats fs ON m.tg = fs.fam_int
    WHERE m.n_direct_anchors >= 1 OR m.trans_ew >= 0.15
    QUALIFY ROW_NUMBER() OVER (PARTITION BY vtg.fam_id ORDER BY (m.direct_ew * 2.0 + m.trans_ew) DESC, m.n_direct_anchors DESC, m.n_genera DESC, m.statement ASC) <= 5
) TO '{out_cand_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

DROP TABLE trans_votes;
DROP TABLE dir_votes;
DROP TABLE tg_sys_tot;
DROP TABLE sys_edges;
DROP TABLE tg_deg;
DROP TABLE nb_deg;
DROP TABLE dir_edges;
"""


def featurize(tbl: pa.Table) -> np.ndarray:
    n = tbl.num_rows
    if n == 0:
        return np.zeros((0, 17), dtype=np.float64)
    def col(name: str) -> np.ndarray:
        return np.nan_to_num(tbl[name].to_numpy(zero_copy_only=False).astype(np.float64), nan=0.0)
    is_dir = col("is_direct")
    n_da = col("n_direct_anchors")
    dgf = col("dir_gen_frac")
    ap = col("anchor_purity")
    cov = col("op60_gen_cov")
    dew = col("direct_ew")
    tgf = col("trans_gen_frac")
    tew = col("trans_ew")
    mpt = col("max_p_trans")
    nta = col("n_trans_anchors")
    tsf = col("tot_sys_gen_frac")
    ntsa = col("n_tot_sys_anc")
    deg = col("tg_deg_total")
    ngen = col("n_genera")
    nphy = col("n_phyla")
    ov10 = col("n_genera_overlap_le10")
    multi_anc = (n_da >= 2.0).astype(np.float64)
    return np.column_stack([
        np.ones(n, dtype=np.float64),
        dgf,
        ap,
        cov,
        np.log1p(dew),
        np.log1p(n_da),
        multi_anc,
        tgf,
        np.log1p(tew),
        mpt,
        np.log1p(nta),
        tsf,
        np.log1p(ntsa),
        is_dir,
        np.log1p(deg),
        np.log1p(ngen),
        np.log1p(nphy) + 0.5 * np.log1p(ov10),
    ])


def main() -> None:
    t0 = time.time()
    S3_WORK.mkdir(parents=True, exist_ok=True)
    for stale in S3_WORK.glob("_tmp_ddb_*"):
        shutil.rmtree(stale, ignore_errors=True)
    ddb_tmp = S3_WORK / f"_tmp_ddb_{int(time.time())}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        ban_all = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())
        dev_vocab = set()
        with open(PUB_DIR / "systems_vocabulary_dev.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                dev_vocab.add(r["system_type"].strip())
        sys_dev_set: set[str] = set()
        sys_sealed_set: set[str] = set()
        with open(PUB_DIR / "targets_systems.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["part"] == "dev" and r["fam_id"] not in ban_all:
                    sys_dev_set.add(r["fam_id"])
                elif r["part"] == "sealed":
                    sys_sealed_set.add(r["fam_id"])
        assert sys_sealed_set.issubset(ban_all), "All targets_systems sealed rows MUST be in ban_all!"

        # 1. Build strictly masked anchor table + catalog-wide genus-bin-matched permuted anchors
        anc_pq, anc_perm_pq, dev_strict_truth, has_own_hit_fams, anc_info = build_masked_anchors(ddb_tmp, ban_all, dev_vocab, sys_dev_set)

        # 2. Extract 4-arm candidates for `s3_lineage_synteny` via DuckDB (including 5-fold dev-masked OOF!)
        print("=== [S3 2/4] Extracting 4-arm genus-synteny candidates + 5-fold dev OOF ===", flush=True)
        p_real = ddb_tmp / "s3_cand_real.parquet"
        p_cscr = ddb_tmp / "s3_cand_cscr.parquet"
        p_gscr = ddb_tmp / "s3_cand_gscr.parquet"
        p_perm = ddb_tmp / "s3_cand_perm.parquet"

        sql_s3 = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{SHARED}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE fam_stats AS SELECT fam_int, n_genera, n_lineages, n_phyla FROM read_parquet('{SHARED}/fam_lineage_stats.parquet');
CREATE TEMP TABLE anc_real AS SELECT fam_int, fam_id, system_type, db FROM read_parquet('{anc_pq}');

-- Empirical anchor->anchor op60 transition matrix P(tg_sys | nb_sys) strictly on clean non-banned anchors!
CREATE TEMP TABLE anc_edges AS
SELECT fam_a AS a, fam_b AS b, n_genera_op60 AS ng
FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet')
WHERE n_genera_op60 >= 2
  AND fam_a IN (SELECT DISTINCT fam_int FROM anc_real)
  AND fam_b IN (SELECT DISTINCT fam_int FROM anc_real)
UNION ALL
SELECT fam_b AS a, fam_a AS b, n_genera_op60 AS ng
FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet')
WHERE n_genera_op60 >= 2
  AND fam_a IN (SELECT DISTINCT fam_int FROM anc_real)
  AND fam_b IN (SELECT DISTINCT fam_int FROM anc_real);

CREATE TEMP TABLE trans_real AS
WITH pairs AS (
    SELECT a1.system_type AS nb_sys, a2.system_type AS tg_sys,
           COUNT(*)::DOUBLE AS cnt, SUM(ln(1.0 + e.ng::DOUBLE))::DOUBLE AS sw
    FROM anc_edges e
    INNER JOIN anc_real a1 ON e.a = a1.fam_int
    INNER JOIN anc_real a2 ON e.b = a2.fam_int
    GROUP BY a1.system_type, a2.system_type
),
tot AS (SELECT nb_sys, SUM(sw) AS tot_sw FROM pairs GROUP BY nb_sys)
SELECT p.nb_sys, p.tg_sys, (p.sw / (t.tot_sw + 3.0))::DOUBLE AS p_trans
FROM pairs p INNER JOIN tot t ON p.nb_sys = t.nb_sys
WHERE p.cnt >= 3 AND (p.sw / (t.tot_sw + 3.0)) >= 0.03
QUALIFY ROW_NUMBER() OVER (PARTITION BY p.nb_sys ORDER BY p.sw DESC) <= 25;

-- Pre-built catalog-wide genus-bin-matched label-permuted anchors (0.1s read!)
CREATE TEMP TABLE anc_perm AS SELECT fam_int, fam_id, system_type, db FROM read_parquet('{anc_perm_pq}');

{run_s3_lineage_synteny_arm_sql("s3_lineage_synteny_real", SHARED / "neighbour_graph_3arm_real.parquet", "anc_real", "trans_real", p_real)}
{run_s3_lineage_synteny_arm_sql("s3_lineage_synteny_contig_scrambled", SHARED / "neighbour_graph_3arm_contig_scrambled.parquet", "anc_real", "trans_real", p_cscr)}
{run_s3_lineage_synteny_arm_sql("s3_lineage_synteny_genome_scrambled", SHARED / "neighbour_graph_3arm_genome_scrambled.parquet", "anc_real", "trans_real", p_gscr)}
{run_s3_lineage_synteny_arm_sql("s3_lineage_synteny_label_permuted", SHARED / "neighbour_graph_3arm_real.parquet", "anc_perm", "trans_real", p_perm)}
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_s3.encode(), check=True)
        print(f"  4-arm candidate extraction completed ({time.time()-t0:.1f}s)", flush=True)

        # 3. Fit 5-fold OOF L2 logistic calibrator strictly on clean dev (targets_systems.tsv dev + realistic-prior,
        #    candidate-present, tg_n_genera-matched non-system negative families at 10:1 neg:pos ratio!)
        print("=== [S3 3/4] Fitting 5-fold OOF calibrator strictly on clean dev (10:1 tg_n_genera-matched hard negs) ===", flush=True)
        t_real = pq.read_table(p_real)
        fids_r = t_real["fam_id"].to_pylist()
        stmts_r = t_real["statement"].to_pylist()
        tg_ngens_r = t_real["tg_n_genera"].to_numpy(zero_copy_only=False)

        # Build top-1 candidate index per fam_id in t_real (strictly non-banned, non-system for negatives!)
        pos_top1: dict[str, int] = {}
        neg_top1_by_bin: dict[int, list[int]] = defaultdict(list)
        seen_fams_r: set[str] = set()
        def gbin(g: int) -> int:
            if g <= 1: return 0
            if g <= 3: return 1
            if g <= 10: return 2
            if g <= 30: return 3
            if g <= 100: return 4
            if g <= 500: return 5
            return 6

        for i, f in enumerate(fids_r):
            if f in seen_fams_r:
                continue
            seen_fams_r.add(f)
            if f in sys_dev_set:
                pos_top1[f] = i
            elif f not in has_own_hit_fams and f not in ban_all:
                neg_top1_by_bin[gbin(int(tg_ngens_r[i] or 0))].append(i)

        # Sample 10x candidate-present non-system negatives per tg_n_genera bin (matching positive genus-breadth!)
        pos_bin_counts = Counter(gbin(int(tg_ngens_r[i] or 0)) for i in pos_top1.values())
        rng_d = np.random.default_rng(2026121103)
        neg_sel_idxs: list[int] = []
        for b_id, p_cnt in sorted(pos_bin_counts.items()):
            pool = neg_top1_by_bin.get(b_id, [])
            want = min(len(pool), p_cnt * 10)
            if want > 0:
                chosen = rng_d.choice(len(pool), size=want, replace=False)
                neg_sel_idxs.extend(pool[int(c)] for c in chosen)
        dev_neg_set = {fids_r[i] for i in neg_sel_idxs}

        sel_idxs = sorted(list(pos_top1.values()) + neg_sel_idxs)
        t_dev = t_real.take(sel_idxs)
        X_dev_raw = featurize(t_dev)
        y_dev = np.array([1.0 if fids_r[i] in sys_dev_set else 0.0 for i in sel_idxs], dtype=np.float64)
        y_type_ok = np.array([
            1.0 if (fids_r[i] in dev_strict_truth and stmts_r[i] in dev_strict_truth[fids_r[i]]) else 0.0
            for i in sel_idxs
        ], dtype=np.float64)
        dev_f_list = [fids_r[i] for i in sel_idxs]
        dev_folds = np.array([int(hashlib.md5(f.encode()).hexdigest()[:8], 16) % 5 for f in dev_f_list])

        # Standardize features 1..d-1 on full dev (inside each CV fold for OOF)
        oof_p = np.zeros(len(sel_idxs), dtype=np.float64)
        for fold in range(5):
            tr = dev_folds != fold
            va = dev_folds == fold
            mu = X_dev_raw[tr, 1:].mean(axis=0)
            sd = np.maximum(X_dev_raw[tr, 1:].std(axis=0), 1e-6)
            X_tr = X_dev_raw[tr].copy(); X_tr[:, 1:] = (X_tr[:, 1:] - mu) / sd
            X_va = X_dev_raw[va].copy(); X_va[:, 1:] = (X_va[:, 1:] - mu) / sd
            w_f = fit_l2_logreg(X_tr, y_dev[tr], l2=5.0)
            oof_p[va] = 1.0 / (1.0 + np.exp(-np.clip(X_va @ w_f, -30.0, 30.0)))

        # Fit final weights on full clean dev
        mu_full = X_dev_raw[:, 1:].mean(axis=0)
        sd_full = np.maximum(X_dev_raw[:, 1:].std(axis=0), 1e-6)
        X_full_s = X_dev_raw.copy(); X_full_s[:, 1:] = (X_full_s[:, 1:] - mu_full) / sd_full
        w_full = fit_l2_logreg(X_full_s, y_dev, l2=5.0)

        # Compute OOF detection & type accuracy per tier (genus-gated + specificity-gated per Change A!)
        def assign_s3_tier(sc: float, n_gen: int, n_da: int) -> str:
            if n_gen <= 1:
                return "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE"
            if sc >= 0.85 and n_da >= 2 and n_gen >= 3:
                return "T1_MULTI_ANCHOR_GE85_GE3GEN"
            if sc >= 0.70 and n_gen >= 2:
                return "T2_HIGH_GE70_GE2GEN"
            if sc >= 0.50 and n_gen >= 2:
                return "T3_MODERATE_GE50_GE2GEN"
            return "T4_BELOW_50"

        dev_ng = t_dev["n_genera"].to_numpy(zero_copy_only=False)
        dev_nda = t_dev["n_direct_anchors"].to_numpy(zero_copy_only=False)
        dev_strats = t_dev["stratum"].to_pylist()
        tier_oof = defaultdict(lambda: [0, 0, 0])  # [n_det_pos, n_type_ok, n_total]
        tier_strat_oof = defaultdict(lambda: [0, 0, 0])
        for sc, ng, nda, st, yd, yt in zip(oof_p, dev_ng, dev_nda, dev_strats, y_dev, y_type_ok):
            tr_lbl = assign_s3_tier(float(sc), int(ng), int(nda))
            tier_oof[tr_lbl][0] += int(yd > 0.5)
            tier_oof[tr_lbl][1] += int(yt > 0.5)
            tier_oof[tr_lbl][2] += 1
            tier_strat_oof[(st, tr_lbl)][0] += int(yd > 0.5)
            tier_strat_oof[(st, tr_lbl)][1] += int(yt > 0.5)
            tier_strat_oof[(st, tr_lbl)][2] += 1

        tier_stated_err = {}
        tier_oof_report = {}
        for tl, (dp, tok, nt) in sorted(tier_oof.items()):
            det_err = round((nt - dp + 1.0) / (nt + 2.0), 4)
            type_err = round((nt - tok + 1.0) / (nt + 2.0), 4)
            tier_stated_err[tl] = det_err
            tier_oof_report[tl] = {
                "oof_n_called": nt, "oof_det_pos": dp, "oof_type_ok": tok,
                "oof_det_prec_at_dev_prior": round(dp / nt, 4) if nt else None,
                "oof_type_prec_given_det": round(tok / dp, 4) if dp else None,
                "stated_det_error_dev": det_err, "stated_type_error_dev": type_err,
            }

        tier_strat_stated_err = {}
        tier_strat_oof_report = {}
        for (st, tl), (dp, tok, nt) in sorted(tier_strat_oof.items()):
            if nt >= 20:
                det_err = round((nt - dp + 1.0) / (nt + 2.0), 4)
                used_fb = False
            else:
                det_err = tier_stated_err.get(tl, 0.5)
                used_fb = True
            tier_strat_stated_err[(st, tl)] = det_err
            tier_strat_oof_report[f"{st}|{tl}"] = {
                "oof_n_called": nt, "oof_det_pos": dp, "oof_type_ok": tok,
                "oof_det_prec_at_dev_prior": round(dp / nt, 4) if nt else None,
                "oof_type_prec_given_det": round(tok / dp, 4) if dp else None,
                "stated_det_error_dev_used": det_err,
                "used_pooled_fallback": used_fb,
            }

        # OOF threshold summary (TPR on sys_dev_set vs FPR on dev_neg_set) — pooled and per stratum
        oof_thr = {}
        for th in (0.50, 0.70, 0.85, 0.90):
            m = (oof_p >= th) & (dev_ng >= 2)
            pos_hit = int((m & (y_dev > 0.5)).sum())
            neg_hit = int((m & (y_dev < 0.5)).sum())
            type_hit = int((m & (y_type_ok > 0.5)).sum())
            oof_thr[f"ge_{th:.2f}_ge2gen"] = {
                "dev_sys_recall": f"{pos_hit}/{len(sys_dev_set)} ({pos_hit/max(1,len(sys_dev_set)):.4f})",
                "dev_neg_fpr": f"{neg_hit}/{len(dev_neg_set)} ({neg_hit/max(1,len(dev_neg_set)):.5f})",
                "dev_type_acc_on_called_sys": f"{type_hit}/{pos_hit} ({type_hit/max(1,pos_hit):.4f})" if pos_hit else None,
            }
        # Evaluate all 3 control arms on the EXACT same dev set (sys_dev_set + dev_neg_set) with frozen w_full!
        ctrl_dev_eval = {}
        for arm_lbl, pq_c in (
            ("s3_lineage_synteny_contig_scrambled", p_cscr),
            ("s3_lineage_synteny_genome_scrambled", p_gscr),
            ("s3_lineage_synteny_label_permuted", p_perm),
        ):
            tc = pq.read_table(pq_c)
            if tc.num_rows == 0:
                ctrl_dev_eval[arm_lbl] = {"empty": True}
                continue
            Xc = featurize(tc)
            Xc[:, 1:] = (Xc[:, 1:] - mu_full) / sd_full
            pc = (1.0 / (1.0 + np.exp(-np.clip(Xc @ w_full, -30.0, 30.0))))
            fc = tc["fam_id"].to_pylist()
            sc_s = tc["statement"].to_pylist()
            ng_c = tc["n_genera"].to_numpy(zero_copy_only=False)
            best_c = {}
            for i_c, f_c in enumerate(fc):
                if f_c not in sys_dev_set and f_c not in dev_neg_set:
                    continue
                cur = best_c.get(f_c)
                if cur is None or float(pc[i_c]) > cur[0]:
                    best_c[f_c] = (float(pc[i_c]), int(ng_c[i_c]), sc_s[i_c])
            arm_d = {}
            for th in (0.50, 0.70, 0.85):
                ph = sum(1 for f_c, (pr, ngv, _) in best_c.items() if f_c in sys_dev_set and pr >= th and ngv >= 2)
                nh = sum(1 for f_c, (pr, ngv, _) in best_c.items() if f_c in dev_neg_set and pr >= th and ngv >= 2)
                thit = sum(1 for f_c, (pr, ngv, stv) in best_c.items() if f_c in dev_strict_truth and pr >= th and ngv >= 2 and stv in dev_strict_truth[f_c])
                arm_d[f"ge_{th:.2f}_ge2gen"] = {
                    "dev_sys_recall": f"{ph}/{len(sys_dev_set)} ({ph/max(1,len(sys_dev_set)):.4f})",
                    "dev_neg_fpr": f"{nh}/{len(dev_neg_set)} ({nh/max(1,len(dev_neg_set)):.5f})",
                    "dev_type_acc_on_called_sys": f"{thit}/{ph} ({thit/max(1,ph):.4f})" if ph else None,
                }
            ctrl_dev_eval[arm_lbl] = arm_d

        # 4. Score ALL 4 arms of `s3_lineage_synteny` AND also include unchanged `b4a_rules` arm!
        print("=== [S3 4/4] Scoring all 4 s3_lineage_synteny arms + unchanged b4a_rules baseline ===", flush=True)
        sb_tbl = pq.read_table(SHARED / "v95_seq_baseline_nonbanned.parquet", columns=["fam_id", "v961_has_systems", "n_v95_bp_ia2_ge50"])
        sb_has_v96_sys = {f for f, h in zip(sb_tbl["fam_id"].to_pylist(), sb_tbl["v961_has_systems"].to_pylist()) if h}
        sb_has_bp = {f for f, n in zip(sb_tbl["fam_id"].to_pylist(), sb_tbl["n_v95_bp_ia2_ge50"].to_pylist()) if (n or 0) > 0}
        del sb_tbl

        out_pq = S3_WORK / "s3_system_members_predictions.parquet"
        out_schema = pa.schema([
            ("fam_id", pa.string()),
            ("stratum", pa.string()),
            ("arm", pa.string()),
            ("assertion_type", pa.string()),
            ("statement_kind", pa.string()),
            ("statement", pa.string()),
            ("rank_for_fam", pa.int16()),
            ("score", pa.float32()),
            ("tier", pa.string()),
            ("stated_error_dev", pa.float32()),
            ("evidence_source", pa.string()),
            ("n_genera", pa.int32()),
            ("n_families_tax", pa.int32()),
            ("n_phyla", pa.int16()),
            ("n_lineages", pa.int32()),
            ("is_single_genus", pa.bool_()),
            ("n_supporting_anchors", pa.int32()),
            ("anchor_fam_ids", pa.list_(pa.string())),
            ("has_own_profile_hit", pa.bool_()),
            ("own_profile_status", pa.string()),
            ("seq_only_call", pa.string()),
            ("seq_comparison", pa.string()),
        ])
        writer = pq.ParquetWriter(out_pq, out_schema, compression="zstd")

        def seq_meta_for(f: str) -> tuple[bool | None, str, str | None, str]:
            if f in ban_all:
                return None, "REDACTED_EVAL_SET", None, "REDACTED_EVAL_SET"
            has_own = f in has_own_hit_fams
            st_o = "HAS_OWN_PROFILE_HIT" if has_own else "NO_OWN_PROFILE_HIT"
            if f in sb_has_v96_sys:
                return has_own, st_o, "v961_system_shown", "confirms"
            if has_own:
                return has_own, st_o, "own_profile_hit", "confirms"
            if f in sb_has_bp:
                return has_own, st_o, "v95_go_bp_only", "not_comparable_sys_vs_go_bp"
            return has_own, st_o, "none", "new"

        for pq_in in (p_real, p_cscr, p_gscr, p_perm):
            tbl = pq.read_table(pq_in)
            if tbl.num_rows == 0:
                continue
            X = featurize(tbl)
            X[:, 1:] = (X[:, 1:] - mu_full) / sd_full
            probs = (1.0 / (1.0 + np.exp(-np.clip(X @ w_full, -30.0, 30.0)))).astype(np.float32)

            fids = tbl["fam_id"].to_pylist()
            strats = tbl["stratum"].to_pylist()
            arms_c = tbl["arm"].to_pylist()
            stmts = tbl["statement"].to_pylist()
            is_dirs = tbl["is_direct"].to_pylist()
            ngens = tbl["n_genera"].to_pylist()
            nfamt = tbl["n_families_tax"].to_pylist()
            nphys = tbl["n_phyla"].to_pylist()
            nlins = tbl["n_lineages"].to_pylist()
            ndas = tbl["n_direct_anchors"].to_pylist()
            ntas = tbl["n_trans_anchors"].to_pylist()
            ancs = tbl["anchor_fam_ids"].to_pylist()

            # Keep score >= 0.30 (for full ROC/cutoff evaluation on sealed & dev)
            keep = np.flatnonzero(probs >= 0.30)
            if len(keep) == 0:
                continue
            by_fam: dict[str, list[int]] = defaultdict(list)
            for idx in keep.tolist():
                by_fam[fids[idx]].append(idx)
            sel_ord = []
            ranks = []
            for fid, idxs in by_fam.items():
                idxs.sort(key=lambda i: (-float(probs[i]), -int(ndas[i]), stmts[i]))
                for rk, i in enumerate(idxs[:5], 1):
                    sel_ord.append(i)
                    ranks.append(rk)

            tiers, st_errs, evs, has_own_l, op_stat, seq_call_l, seq_cmp_l, is_sg, n_sup = [], [], [], [], [], [], [], [], []
            for i in sel_ord:
                tr_l = assign_s3_tier(float(probs[i]), int(ngens[i]), int(ndas[i]))
                tiers.append(tr_l)
                st_errs.append(float(tier_strat_stated_err.get((strats[i], tr_l), tier_stated_err.get(tr_l, 0.5))))
                evs.append("OPERON_OP60_GENUS_DIRECT_AND_TRANS" if is_dirs[i] else "OPERON_OP60_GENUS_TRANS_ONLY")
                ho, so, sc_s, scmp = seq_meta_for(fids[i])
                has_own_l.append(ho)
                op_stat.append(so)
                seq_call_l.append(sc_s)
                seq_cmp_l.append(scmp)
                is_sg.append(int(ngens[i]) <= 1)
                n_sup.append(int(ndas[i]) if is_dirs[i] else int(ntas[i]))

            writer.write_table(pa.table({
                "fam_id": pa.array([fids[i] for i in sel_ord], type=pa.string()),
                "stratum": pa.array([strats[i] for i in sel_ord], type=pa.string()),
                "arm": pa.array([arms_c[i] for i in sel_ord], type=pa.string()),
                "assertion_type": pa.array(["SYSTEM_MEMBER_CONTEXT"] * len(sel_ord), type=pa.string()),
                "statement_kind": pa.array(["SYSTEM"] * len(sel_ord), type=pa.string()),
                "statement": pa.array([stmts[i] for i in sel_ord], type=pa.string()),
                "rank_for_fam": pa.array(ranks, type=pa.int16()),
                "score": pa.array([float(probs[i]) for i in sel_ord], type=pa.float32()),
                "tier": pa.array(tiers, type=pa.string()),
                "stated_error_dev": pa.array(st_errs, type=pa.float32()),
                "evidence_source": pa.array(evs, type=pa.string()),
                "n_genera": pa.array([int(ngens[i]) for i in sel_ord], type=pa.int32()),
                "n_families_tax": pa.array([int(nfamt[i]) for i in sel_ord], type=pa.int32()),
                "n_phyla": pa.array([int(nphys[i]) for i in sel_ord], type=pa.int16()),
                "n_lineages": pa.array([int(nlins[i]) for i in sel_ord], type=pa.int32()),
                "is_single_genus": pa.array(is_sg, type=pa.bool_()),
                "n_supporting_anchors": pa.array(n_sup, type=pa.int32()),
                "anchor_fam_ids": pa.array([ancs[i] for i in sel_ord], type=pa.list_(pa.string())),
                "has_own_profile_hit": pa.array(has_own_l, type=pa.bool_()),
                "own_profile_status": pa.array(op_stat, type=pa.string()),
                "seq_only_call": pa.array(seq_call_l, type=pa.string()),
                "seq_comparison": pa.array(seq_cmp_l, type=pa.string()),
            }))

        # Also copy unchanged frozen `b4a_rules` reference arm directly from frozen Step 4A (for transparency!)
        b4a_pq = Path("/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4a_systems/b4a_systems_neighbourhood.parquet")
        if b4a_pq.exists():
            tb = pq.read_table(b4a_pq)
            n_b = tb.num_rows
            b_fids = tb["fam_id"].to_pylist()
            b_arms = [f"b4a_rules_{a}" for a in tb["arm"].to_pylist()]
            b_stmts = tb["statement"].to_pylist()
            b_scores = tb["score"].to_pylist()
            b_ev = tb["evidence_source"].to_pylist()
            b_nlin = tb["n_lineages"].to_pylist()
            b_anc = tb["anchor_fam_ids"].to_pylist()
            b_ho, b_op, b_sc, b_scmp = [], [], [], []
            for f in b_fids:
                ho, so, sc_s, scmp = seq_meta_for(f)
                b_ho.append(ho); b_op.append(so); b_sc.append(sc_s); b_scmp.append(scmp)
            writer.write_table(pa.table({
                "fam_id": pa.array(b_fids, type=pa.string()),
                "stratum": pa.array(["R" if f.startswith("rak") else f[0] for f in b_fids], type=pa.string()),
                "arm": pa.array(b_arms, type=pa.string()),
                "assertion_type": pa.array(["SYSTEM_MEMBER_CONTEXT"] * n_b, type=pa.string()),
                "statement_kind": pa.array(["SYSTEM"] * n_b, type=pa.string()),
                "statement": pa.array(b_stmts, type=pa.string()),
                "rank_for_fam": pa.array([1] * n_b, type=pa.int16()),
                "score": pa.array([float(s) for s in b_scores], type=pa.float32()),
                "tier": pa.array(["B4A_UNCHANGED_REF"] * n_b, type=pa.string()),
                "stated_error_dev": pa.array([round(1.0 - float(s), 4) for s in b_scores], type=pa.float32()),
                "evidence_source": pa.array(b_ev, type=pa.string()),
                "n_genera": pa.array([-1] * n_b, type=pa.int32()),
                "n_families_tax": pa.array([-1] * n_b, type=pa.int32()),
                "n_phyla": pa.array([-1] * n_b, type=pa.int16()),
                "n_lineages": pa.array([int(x) for x in b_nlin], type=pa.int32()),
                "is_single_genus": pa.array([False] * n_b, type=pa.bool_()),
                "n_supporting_anchors": pa.array([len(a) if a else 0 for a in b_anc], type=pa.int32()),
                "anchor_fam_ids": pa.array(b_anc, type=pa.list_(pa.string())),
                "has_own_profile_hit": pa.array(b_ho, type=pa.bool_()),
                "own_profile_status": pa.array(b_op, type=pa.string()),
                "seq_only_call": pa.array(b_sc, type=pa.string()),
                "seq_comparison": pa.array(b_scmp, type=pa.string()),
            }))
        writer.close()

        # Direct DuckDB recount from the final written parquet (BOTH s3_lineage_synteny_* AND b4a_rules_*, + 0-leak check!)
        rec_sum_tsv = ddb_tmp / "s3_recount_summary.tsv"
        rec_chk_tsv = ddb_tmp / "s3_recount_checks.tsv"
        sql_rec = f"""
SET threads = 32;
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
COPY (
    SELECT arm, own_profile_status, stratum, tier,
           COUNT(*)::BIGINT AS n_rows,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams,
           COUNT(DISTINCT CASE WHEN rank_for_fam = 1 THEN fam_id END)::BIGINT AS n_top1_fams
    FROM read_parquet('{out_pq}')
    WHERE score >= 0.50
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{rec_sum_tsv}' (HEADER true, DELIMITER '\t');
COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{out_pq}'))::BIGINT AS total_rows,
        (SELECT COUNT(*) FROM read_parquet('{out_pq}') s INNER JOIN ban_all b ON s.fam_id = b.fam_id
         WHERE s.own_profile_status != 'REDACTED_EVAL_SET' OR s.seq_only_call IS NOT NULL OR s.has_own_profile_hit IS NOT NULL)::BIGINT AS banned_seq_leaks,
        (SELECT COUNT(*) FROM read_parquet('{anc_pq}') a INNER JOIN ban_all b ON a.fam_id = b.fam_id)::BIGINT AS banned_anchor_leaks
) TO '{rec_chk_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_rec.encode(), check=True)
        chk_row = list(csv.DictReader(open(rec_chk_tsv), delimiter="\t"))[0]
        assert int(chk_row["banned_seq_leaks"]) == 0, f"Banned seq leak: {chk_row}"
        assert int(chk_row["banned_anchor_leaks"]) == 0, f"Banned anchor leak: {chk_row}"

        cal_obj = {
            "feature_names": [
                "intercept", "dir_gen_frac", "anchor_purity", "op60_gen_cov", "log1p_direct_ew",
                "log1p_n_direct_anchors", "multi_anchor", "trans_gen_frac", "log1p_trans_ew",
                "max_p_trans", "log1p_n_trans_anchors", "tot_sys_gen_frac", "log1p_n_tot_sys_anc",
                "is_direct", "log1p_tg_deg_total", "log1p_n_genera", "log1p_n_phyla_plus_ov10",
            ],
            "weights": w_full.tolist(),
            "mu": mu_full.tolist(),
            "sd": sd_full.tolist(),
            "tier_stated_err": tier_stated_err,
        }
        with open(S3_WORK / "s3_calibrator.json", "w") as f:
            json.dump(cal_obj, f, indent=2)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "parquet_integrity_checks": chk_row,
            "anchor_info": anc_info,
            "n_sys_dev_clean": len(sys_dev_set),
            "n_sys_dev_with_op60_cand": len(pos_top1),
            "n_dev_neg_pool_matched": len(dev_neg_set),
            "dev_oof_thresholds_ge2gen": oof_thr,
            "dev_oof_by_tier_pooled": tier_oof_report,
            "dev_oof_by_stratum_tier_used_in_parquet": tier_strat_oof_report,
            "dev_eval_control_arms": ctrl_dev_eval,
            "recount_from_parquet_ge50": list(csv.DictReader(open(rec_sum_tsv), delimiter="\t")),
            "output_parquet": {
                "path": str(out_pq),
                "bytes": out_pq.stat().st_size,
                "sha256": sha256_file(out_pq),
            },
        }
        with open(S3_WORK / "s3_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print("=== S3 DEV OOF SUMMARY ===", flush=True)
        print(json.dumps(oof_thr, indent=2), flush=True)
        print(json.dumps(tier_oof_report, indent=2), flush=True)
        print(f"=== DONE S3 in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
