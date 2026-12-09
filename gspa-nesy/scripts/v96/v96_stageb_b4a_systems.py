#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4A — Known Systems from Genomic Neighbourhood (Blind Two-Party Pilot).

Implements public/FORMAT_systems.md & questions/03-step4-proposals.answer.md item 3 strictly under blindness:
  - Hard banlist: ALL 6,278 'sealed' families of eval/stage_b/targets_systems.tsv PLUS all 109,671 'sealed'+'decoy'
    families of targets_pilot2, targets_stageB, and targets_b3 (115,902 unique banned families).
  - For EVERY banned family: NEVER reads its DefenseFinder/PADLOC/AMRFinder/Bakta-expert/CAZy/MEROPS hit,
    product text, or v9.5.1 terms, and NEVER uses it as an anchor (hard assertion n_ban_in_anchors == 0).
  - Builds non-banned system anchors from v81_canon_amr_def_master.parquet and v81_p_novel_profile_hmm_master.parquet
    (excluding has_antifam = 1), normalized strictly to '<db>:<type>' matching public/systems_vocabulary_dev.tsv.
  - Tunes a 14-feature L2 logistic regression calibrator strictly on 5-fold CV over the 5,102 'dev' families +
    20,408 (4:1) non-system background families in the v9.3 operon graph, hiding each held-out fold from both the
    anchor table AND the empirical co-operon subunit-transition matrix P(target=S | anchor=A) in the exact same way
    as 'sealed' targets. Fits final calibrator weights on the leak-free 5-fold OOF features (zero train/test shift!).
  - Produces frozen candidate table across 3 arms (same 11,380 families in each):
      1. real
      2. shuffled_operon_edges (degree-bucket-preserving random neighbour draw from v9.3 operon graph)
      3. random_neighbour (same-part one-to-one derangement)
  - Typed statements ONLY (assertion_type = SYSTEM_MEMBER_CONTEXT, statement_kind = SYSTEM).
"""
from __future__ import annotations

import csv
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
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4a_systems_v4"
DUCKDB = "/project/k10018/sw/bin/duckdb"

TARGETS_SYS = ROOT / "gspa-v9.6/eval/stage_b/targets_systems.tsv"
VOCAB_DEV = ROOT / "gspa-v9.6/eval/stage_b/systems_vocabulary_dev.tsv"
P2_TARGETS = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"
SB_TARGETS = ROOT / "gspa-v9.6/eval/stage_b/targets_stageB.tsv"
B3_TARGETS = ROOT / "gspa-v9.6/eval/stage_b/targets_b3.tsv"

V81_CANON = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V81_PHMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
V72_SPEC = ROOT / "gspa-v7.2/release/v72_specialist_defense_and_expert.parquet"
BRIDGE_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
V93_VOCAB = ROOT / "gspa-v9.3/release/v93_16p7m_fam_vocab.parquet"
V93_OP = ROOT / "gspa-v9.3/release/v93_476k_fam_operon_edges_16p7m.parquet"

SEED = 20261209
PADLOC_NUM_SUFFIX = re.compile(r"_\d+$")
MIN_SCORE_EMIT = 0.05
TOP_K_PER_FAM = 5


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
    """Return (all_labels, strict_labels) in '<db>:<type>' format matching systems_vocabulary_dev.tsv."""
    all_lbls: set[str] = set()
    strict_lbls: set[str] = set()

    if has_df and df_name:
        for tok in re.split(r"[;,]+", df_name.strip()):
            tok = tok.strip()
            if not tok:
                continue
            # DefenseFinder HMM names are typically '<System>__<Gene>' (e.g. 'Gabija__GajA', 'RM_Type_IIG__RM_Type_IIG')
            base = tok.split("__", 1)[0].strip()
            cand = f"DefenseFinder:{base}"
            if cand not in dev_vocab and "_" in base:
                # Fallback if single underscore separates system and gene (e.g. 'CBASS_Cyclase')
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
            # Strip '__<subunit>' (e.g. Lamassu-Fam__LmuB_..., Menshen__NsnA, Mokosh_TypeI__MkoA, Tiamat__TmtA_...)
            base = tok.split("__", 1)[0].strip()
            # Strip trailing _<digits> (e.g. mads_6 -> mads, retron_..._cluster2_1 -> ..._cluster2, GajA_00001 -> GajA)
            # Preserves _WP_036366335.1 accessions (ends in .1, not _\d+$)
            base = PADLOC_NUM_SUFFIX.sub("", base)
            cand = f"PADLOC:{base}"
            if cand not in dev_vocab and "_" in base:
                # Fallback for domain/subunit suffixes (e.g. bir_HNH -> bir, cas_csx13_N -> cas_csx13, cas_Cas5d -> cas)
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


def extract_duckdb_inputs(tmp_dir: Path, ddb_tmp: Path) -> dict[str, Path]:
    p_anchors = tmp_dir / "safe_sys_anchors.tsv"
    p_bg_neg = tmp_dir / "bg_nonsys_fams.tsv"
    p_eval_edges = tmp_dir / "eval_operon_edges.tsv"
    p_aa_edges = tmp_dir / "anchor_anchor_edges.tsv"
    p_deg_pool = tmp_dir / "operon_node_pool.tsv"
    p_audit = tmp_dir / "safety_audit.tsv"

    # Inspect V72_SPEC schema metadata only (0 rows read) to optionally include Bakta_Expert anchors on E/F/G
    v72_union_sql = ""
    v72_cols = pq.read_schema(V72_SPEC).names if V72_SPEC.exists() else []
    print("  V72_SPEC schema:", v72_cols, flush=True)
    if "fam_id" in v72_cols:
        if "db_name" in v72_cols and "detail" in v72_cols and "system_or_target" in v72_cols:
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
        elif "expert_title" in v72_cols:
            v72_union_sql = f"""
UNION ALL
SELECT
    COALESCE(br.v951_fam_id, s.fam_id) AS fam_id,
    'V72_EXP' AS src_tbl,
    0::INT AS has_df, '' AS df_name,
    0::INT AS has_padloc, '' AS padloc_name,
    0::INT AS has_amr, '' AS amr_type, 0::INT AS amr_strict_ok,
    1::INT AS has_expert, COALESCE(CAST(s.expert_title AS VARCHAR), '') AS expert_title
FROM read_parquet('{V72_SPEC}') s
LEFT JOIN read_parquet('{BRIDGE_PQ}') br ON s.fam_id = br.atlas_fam_id
WHERE COALESCE(CAST(s.expert_title AS VARCHAR), '') != ''
"""
        elif any(c in v72_cols for c in ("db", "source", "tool", "specialist_db")) and any(c in v72_cols for c in ("title", "product", "annotation", "hit_name", "description", "system_name")):
            c_db = next(c for c in ("db", "source", "tool", "specialist_db") if c in v72_cols)
            c_tit = next(c for c in ("title", "product", "annotation", "hit_name", "description", "system_name") if c in v72_cols)
            v72_union_sql = f"""
UNION ALL
SELECT
    COALESCE(br.v951_fam_id, s.fam_id) AS fam_id,
    'V72_EXP' AS src_tbl,
    0::INT AS has_df, '' AS df_name,
    0::INT AS has_padloc, '' AS padloc_name,
    0::INT AS has_amr, '' AS amr_type, 0::INT AS amr_strict_ok,
    1::INT AS has_expert, COALESCE(CAST(s.{c_tit} AS VARCHAR), '') AS expert_title
FROM read_parquet('{V72_SPEC}') s
LEFT JOIN read_parquet('{BRIDGE_PQ}') br ON s.fam_id = br.atlas_fam_id
WHERE LOWER(COALESCE(CAST(s.{c_db} AS VARCHAR), '')) LIKE '%expert%'
  AND COALESCE(CAST(s.{c_tit} AS VARCHAR), '') != ''
"""

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE tgt_sys AS
SELECT fam_id, part FROM read_csv('{TARGETS_SYS}', delim='\t', header=true);

-- IMMUTABLE BANLIST across ALL FOUR target lists (sealed systems + pilot2/stageB/b3 sealed+decoy)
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

-- Non-banned system anchors (from v81_canon_amr_def_master + v81_p_novel_profile_hmm_master; ZERO sealed rows!)
CREATE TEMP TABLE raw_sys_hits AS
SELECT
    fam_id,
    'CANON' AS src_tbl,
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
    fam_id,
    'PHMM' AS src_tbl,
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

-- PHYSICALLY EXCLUDE ALL BANNED FAMILIES BEFORE ANY ANCHOR/EDGE READ!
CREATE TEMP TABLE safe_anchors AS
SELECT r.*, v.fam16m_idx, v.n_genomes_total
FROM raw_sys_hits r
INNER JOIN vocab v USING (fam_id)
LEFT JOIN ban_all b USING (fam_id)
WHERE b.fam_id IS NULL;

COPY (SELECT * FROM safe_anchors) TO '{p_anchors}' (HEADER true, DELIMITER '\t');

-- Compute per-node total outgoing operon weight and degree in v9.3 operon graph
CREATE TEMP TABLE op_stats AS
SELECT tg_fam16m AS fam16m_idx, COUNT(*)::BIGINT AS deg, SUM(weight)::DOUBLE AS tot_w
FROM read_parquet('{V93_OP}')
GROUP BY 1;

-- Sample 20,408 (4:1 vs 5,102 dev) non-banned background families in operon graph with ZERO system hits
-- (strictly excluding targets_systems, ban_all, and any family in raw_sys_hits!)
CREATE TEMP TABLE bg_nonsys AS
SELECT v.fam16m_idx, v.fam_id, v.n_genomes_total, o.deg, o.tot_w
FROM vocab v
INNER JOIN op_stats o USING (fam16m_idx)
LEFT JOIN ban_all b USING (fam_id)
LEFT JOIN tgt_sys t USING (fam_id)
LEFT JOIN (SELECT DISTINCT fam_id FROM raw_sys_hits) s USING (fam_id)
WHERE b.fam_id IS NULL AND t.fam_id IS NULL AND s.fam_id IS NULL
  AND v.fam_id NOT LIKE 'P%'  -- match E/F/G prefix mix of targets_systems
ORDER BY hash(v.fam_id || '_v96_4a_bg_20261209')
LIMIT 20408;

COPY (SELECT fam_id, n_genomes_total, deg, tot_w FROM bg_nonsys) TO '{p_bg_neg}' (HEADER true, DELIMITER '\t');

-- Union of evaluation targets (targets_systems: dev + sealed) AND bg_nonsys for fast single-pass edge extraction
CREATE TEMP TABLE eval_nodes AS
SELECT v.fam16m_idx, t.fam_id, t.part, v.n_genomes_total, COALESCE(o.deg, 0)::BIGINT AS deg, COALESCE(o.tot_w, 0.0)::DOUBLE AS tot_w
FROM tgt_sys t
INNER JOIN vocab v USING (fam_id)
LEFT JOIN op_stats o USING (fam16m_idx)
UNION ALL
SELECT fam16m_idx, fam_id, 'bg_neg' AS part, n_genomes_total, deg, tot_w
FROM bg_nonsys;

-- Extract ONLY edges from eval_nodes to NON-BANNED system anchors (plus eval_node metadata)
CREATE TEMP TABLE safe_anchor_idx AS
SELECT DISTINCT fam16m_idx, fam_id FROM safe_anchors;

COPY (
    SELECT
        e.fam_id AS tg_fam_id,
        e.part AS tg_part,
        e.n_genomes_total AS tg_n_genomes,
        e.deg AS tg_deg,
        e.tot_w AS tg_tot_w,
        a.fam_id AS nb_fam_id,
        op.weight AS edge_w,
        COALESCE(no.tot_w, op.weight)::DOUBLE AS nb_tot_w
    FROM eval_nodes e
    LEFT JOIN read_parquet('{V93_OP}') op ON e.fam16m_idx = op.tg_fam16m
    INNER JOIN safe_anchor_idx a ON op.nb_fam16m = a.fam16m_idx
    LEFT JOIN op_stats no ON a.fam16m_idx = no.fam16m_idx
    WHERE e.fam_id != a.fam_id
) TO '{p_eval_edges}' (HEADER true, DELIMITER '\t');

-- Also dump eval_nodes metadata (including targets with 0 anchor neighbours)
COPY (SELECT fam_id, part, n_genomes_total, deg, tot_w FROM eval_nodes) TO '{tmp_dir}/eval_nodes_meta.tsv' (HEADER true, DELIMITER '\t');

-- Anchor-to-anchor conserved operon edges (strictly NON-BANNED on BOTH sides!) for empirical subunit transitions P(S|A)
COPY (
    SELECT a1.fam_id AS u_fam_id, a2.fam_id AS v_fam_id, op.weight AS edge_w
    FROM read_parquet('{V93_OP}') op
    INNER JOIN safe_anchor_idx a1 ON op.tg_fam16m = a1.fam16m_idx
    INNER JOIN safe_anchor_idx a2 ON op.nb_fam16m = a2.fam16m_idx
    WHERE a1.fam_id != a2.fam_id
) TO '{p_aa_edges}' (HEADER true, DELIMITER '\t');

-- Pool of operon graph nodes (non-banned) + whether they are a safe anchor, for shuffled_operon_edges control!
-- Sample 200,000 non-banned nodes proportionally to their in-degree in the operon graph so shuffled edges draw
-- realistic background anchor hit rate!
CREATE TEMP TABLE nb_in_deg AS
SELECT op.nb_fam16m AS fam16m_idx, COUNT(*)::BIGINT AS in_deg, AVG(op.weight)::DOUBLE AS avg_w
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

-- Hard blindness audit
COPY (
    SELECT 'n_ban_all' AS k, COUNT(*)::BIGINT AS v FROM ban_all
    UNION ALL
    SELECT 'n_ban_in_safe_anchors', COUNT(*)::BIGINT FROM safe_anchors a INNER JOIN ban_all b USING (fam_id)
    UNION ALL
    SELECT 'n_ban_in_eval_edge_nbs', COUNT(*)::BIGINT
    FROM read_csv('{p_eval_edges}', delim='\t', header=true) e INNER JOIN ban_all b ON e.nb_fam_id = b.fam_id
    UNION ALL
    SELECT 'n_ban_in_aa_edges', COUNT(*)::BIGINT
    FROM read_csv('{p_aa_edges}', delim='\t', header=true) e
    WHERE e.u_fam_id IN (SELECT fam_id FROM ban_all) OR e.v_fam_id IN (SELECT fam_id FROM ban_all)
    UNION ALL
    SELECT 'n_safe_anchor_fams', COUNT(DISTINCT fam_id)::BIGINT FROM safe_anchors
    UNION ALL
    SELECT 'n_eval_tgt_sys', COUNT(*)::BIGINT FROM eval_nodes WHERE part IN ('dev', 'sealed')
) TO '{p_audit}' (HEADER true, DELIMITER '\t');
"""
    sp = tmp_dir / "b4a_extract.sql"
    sp.write_text(sql)
    with open(sp, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

    safety = {}
    with open(p_audit) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            safety[r["k"]] = int(r["v"])
    assert safety["n_ban_in_safe_anchors"] == 0, f"BLINDNESS VIOLATION: {safety}"
    assert safety["n_ban_in_eval_edge_nbs"] == 0, f"BLINDNESS VIOLATION: {safety}"
    assert safety["n_ban_in_aa_edges"] == 0, f"BLINDNESS VIOLATION: {safety}"
    return {
        "anchors": p_anchors,
        "bg_neg": p_bg_neg,
        "eval_edges": p_eval_edges,
        "eval_meta": tmp_dir / "eval_nodes_meta.tsv",
        "aa_edges": p_aa_edges,
        "deg_pool": p_deg_pool,
        "safety": safety,
    }


def build_transition_table(
    aa_edges: list[tuple[str, str, float]],
    anchor_labels: dict[str, set[str]],
    hidden_fams: set[str],
    min_support: int = 3,
    min_prob: float = 0.03,
) -> dict[str, list[tuple[str, float, int]]]:
    """Compute empirical P(target=S | anchor=A) strictly excluding hidden_fams on BOTH sides of every edge."""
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
        # Direction: v is the anchor neighbour predicting target u (edge u -> v)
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
            # Empirical Bayes shrinkage (alpha = 2.0) to prevent small-n transition spikes
            p = sw / (tot_w + 2.0)
            if (s_lbl == a_lbl) or (c >= min_support and p >= min_prob):
                lst.append((s_lbl, p, c))
        if lst:
            lst.sort(key=lambda x: (-x[1], x[0]))
            trans[a_lbl] = lst[:25]
    return trans


def extract_candidate_features(
    tg_meta: dict,
    nbs: list[tuple[str, float, float]],  # (nb_fam_id, edge_w, nb_tot_w)
    anchor_labels: dict[str, set[str]],
    trans: dict[str, list[tuple[str, float, int]]],
    hidden_fams: set[str],
) -> list[tuple[str, np.ndarray, dict]]:
    """Generate candidate (system_type, feature_vec[15], provenance_dict) for one target family."""
    tot_w = max(1e-9, float(tg_meta["tot_w"]))
    deg = int(tg_meta["deg"])
    n_gen = int(tg_meta["n_genomes"])

    valid_nbs = [(nb, ew, ntw) for (nb, ew, ntw) in nbs if nb not in hidden_fams and nb in anchor_labels]
    if not valid_nbs:
        return []

    tot_sys_w = sum(ew for _, ew, _ in valid_nbs)
    tot_sys_w_frac = min(1.0, tot_sys_w / tot_w)
    n_tot_sys_anc = len({nb for nb, _, _ in valid_nbs})

    # Accumulate per candidate system S
    direct_w: dict[str, float] = defaultdict(float)
    direct_max_ef: dict[str, float] = defaultdict(float)
    direct_ancs: dict[str, set[str]] = defaultdict(set)

    trans_score: dict[str, float] = defaultdict(float)
    trans_max_p: dict[str, float] = defaultdict(float)
    trans_max_ewp: dict[str, float] = defaultdict(float)
    trans_ancs: dict[str, set[str]] = defaultdict(set)
    cand_recip: dict[str, float] = defaultdict(float)
    cand_anc_weights: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))

    for nb, ew, ntw in valid_nbs:
        ef = ew / tot_w
        recip = ew / math.sqrt(max(1e-9, tot_w * max(ntw, ew)))
        nb_lbls = anchor_labels[nb]
        # Avoid double-counting edge weight across multiple labels on same neighbour
        seen_trans_s: dict[str, float] = {}
        for a_lbl in nb_lbls:
            direct_w[a_lbl] += ew
            if ef > direct_max_ef[a_lbl]:
                direct_max_ef[a_lbl] = ef
            direct_ancs[a_lbl].add(nb)
            if recip > cand_recip[a_lbl]:
                cand_recip[a_lbl] = recip
            cand_anc_weights[a_lbl][nb] = max(cand_anc_weights[a_lbl][nb], ew)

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
            cand_anc_weights[s_lbl][nb] = max(cand_anc_weights[s_lbl][nb], ew * best_p)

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
        # DB indicator: DefenseFinder/AMR (system-level) vs PADLOC (subunit-level)
        is_df_or_amr = 1.0 if s_lbl.startswith(("DefenseFinder:", "AMR:")) else 0.0
        # Top supporting anchor IDs (sorted by contribution, capped at 20 for clean parquet size)
        sup_ancs = sorted(cand_anc_weights[s_lbl].items(), key=lambda kv: (-kv[1], kv[0]))
        anc_list = [k for k, _ in sup_ancs[:20]]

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
        prov = {
            "anchor_fam_ids": anc_list,
            "n_supporting_anchors": len(sup_ancs),
            "direct_w_frac": round(dw_frac, 4),
            "trans_score_frac": round(ts, 4),
            "tot_sys_w_frac": round(tot_sys_w_frac, 4),
            "is_direct": int(dw > 0.0),
        }
        out.append((s_lbl, fv, prov))
    return out


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = OUT_DIR / f"_tmp_b4a_{int(time.time())}"
    ddb_tmp = tmp_dir / "ddb"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    # Load public dev vocabulary
    dev_vocab: set[str] = set()
    dev_vocab_counts: dict[str, int] = {}
    with open(VOCAB_DEV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            dev_vocab.add(r["system_type"])
            dev_vocab_counts[r["system_type"]] = int(r["n_dev_families"])

    print("=== [1/5] Extracting blind-safe system anchors & operon edges via DuckDB ===", flush=True)
    ext = extract_duckdb_inputs(tmp_dir, ddb_tmp)
    print("  Safety audit:", json.dumps(ext["safety"]), flush=True)

    # Parse non-banned system anchor labels
    print("=== [2/5] Parsing system labels & verifying DEV vocabulary match ===", flush=True)
    anchor_all: dict[str, set[str]] = defaultdict(set)
    anchor_strict: dict[str, set[str]] = defaultdict(set)
    with open(ext["anchors"]) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fid = r["fam_id"]
            a_lbls, s_lbls = parse_system_labels(
                int(r["has_df"]), r["df_name"],
                int(r["has_padloc"]), r["padloc_name"],
                int(r["has_amr"]), r["amr_type"],
                int(r["has_expert"]), r["expert_title"],
                dev_vocab,
                bool(int(r["amr_strict_ok"])),
            )
            if a_lbls:
                anchor_all[fid] |= a_lbls
            if s_lbls:
                anchor_strict[fid] |= s_lbls

    # Load eval node metadata (targets_systems dev + sealed, plus bg_neg)
    eval_meta: dict[str, dict] = {}
    with open(ext["eval_meta"]) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            eval_meta[r["fam_id"]] = {
                "part": r["part"],
                "n_genomes": int(r["n_genomes_total"]),
                "deg": int(r["deg"]),
                "tot_w": float(r["tot_w"]),
            }

    dev_fams = sorted(fid for fid, m in eval_meta.items() if m["part"] == "dev")
    sealed_fams = sorted(fid for fid, m in eval_meta.items() if m["part"] == "sealed")
    bg_fams = sorted(fid for fid, m in eval_meta.items() if m["part"] == "bg_neg")

    # Verify how cleanly parsed DEV labels match public systems_vocabulary_dev.tsv
    n_dev_has_lbl = sum(1 for fid in dev_fams if fid in anchor_strict)
    n_dev_in_vocab = sum(1 for fid in dev_fams if anchor_strict.get(fid, set()) & dev_vocab)
    print(f"  Anchor fams parsed: {len(anchor_all):,} total; DEV matched: {n_dev_has_lbl:,}/{len(dev_fams):,} (in dev_vocab: {n_dev_in_vocab:,})", flush=True)

    # Load eval edges & anchor-anchor edges
    eval_edges: dict[str, list[tuple[str, float, float]]] = defaultdict(list)
    with open(ext["eval_edges"]) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            eval_edges[r["tg_fam_id"]].append((r["nb_fam_id"], float(r["edge_w"]), float(r["nb_tot_w"])))

    aa_edges: list[tuple[str, str, float]] = []
    with open(ext["aa_edges"]) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            aa_edges.append((r["u_fam_id"], r["v_fam_id"], float(r["edge_w"])))
    print(f"  Loaded {len(aa_edges):,} non-banned anchor-anchor operon edges; {sum(len(v) for v in eval_edges.values()):,} eval->anchor edges", flush=True)

    # 3. 5-fold CV on DEV (5,102 strict system families) + BG_NEG (20,408 non-system families, 4:1 decoy mix)
    #    Each fold hides its held-out DEV families from BOTH anchor_all AND transition counts!
    print("=== [3/5] Running leak-free 5-fold CV on DEV + 4:1 background non-system decoys ===", flush=True)
    dev_plus_bg = dev_fams + bg_fams
    fold_of: dict[str, int] = {}
    for fid in dev_plus_bg:
        h = int(hashlib.md5(f"{fid}_4a_cv".encode()).hexdigest()[:8], 16)
        fold_of[fid] = h % 5

    oof_X_list: list[np.ndarray] = []
    oof_y_list: list[int] = []
    oof_fold_list: list[int] = []
    oof_meta_list: list[tuple[str, str, str]] = []  # (fid, part, s_lbl)

    # Cache per-fold transition tables & OOF candidate features
    for k in range(5):
        hidden_k = {fid for fid in dev_fams if fold_of[fid] == k}
        trans_k = build_transition_table(aa_edges, anchor_all, hidden_k)
        fold_fams = [fid for fid in dev_plus_bg if fold_of[fid] == k]
        for fid in fold_fams:
            part = eval_meta[fid]["part"]
            true_s = anchor_strict.get(fid, set()) if part == "dev" else set()
            cands = extract_candidate_features(eval_meta[fid], eval_edges.get(fid, ()), anchor_all, trans_k, hidden_k)
            for s_lbl, fv, _ in cands:
                oof_X_list.append(fv)
                oof_y_list.append(1 if s_lbl in true_s else 0)
                oof_fold_list.append(k)
                oof_meta_list.append((fid, part, s_lbl))

    X_oof = np.vstack(oof_X_list)
    y_oof = np.array(oof_y_list, dtype=np.float64)
    f_oof = np.array(oof_fold_list, dtype=np.int32)

    # Standardize features (computed strictly on train folds inside CV, then full OOF for final inference)
    best_l2 = 1.0
    best_brier = 999.0
    l2_grid_res = {}
    oof_preds_by_l2 = {}
    for l2 in (0.1, 1.0, 10.0, 50.0):
        preds = np.zeros(len(y_oof), dtype=np.float64)
        for k in range(5):
            tr = f_oof != k
            va = f_oof == k
            mu = X_oof[tr].mean(axis=0); mu[0] = 0.0
            sd = X_oof[tr].std(axis=0) + 1e-6; sd[0] = 1.0
            X_tr_s = (X_oof[tr] - mu) / sd
            X_va_s = (X_oof[va] - mu) / sd
            wk = fit_l2_logreg(X_tr_s, y_oof[tr], l2=l2)
            preds[va] = predict_logreg(X_va_s, wk)
        brier = float(np.mean((preds - y_oof) ** 2))
        l2_grid_res[str(l2)] = round(brier, 5)
        oof_preds_by_l2[l2] = preds
        if brier < best_brier:
            best_brier = brier
            best_l2 = l2

    # Compute honest 5-fold CV detection & exact-type metrics on DEV vs BG_NEG
    best_preds = oof_preds_by_l2[best_l2]
    by_fam_oof: dict[str, list[tuple[float, str, int]]] = defaultdict(list)
    for (fid, part, s_lbl), p, yi in zip(oof_meta_list, best_preds, y_oof):
        by_fam_oof[fid].append((float(p), s_lbl, int(yi)))
    for fid in by_fam_oof:
        by_fam_oof[fid].sort(key=lambda x: (-x[0], x[1]))

    cv_curve = []
    for thr in (0.05, 0.10, 0.20, 0.30, 0.50, 0.70):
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
        cv_curve.append({
            "score_thr": thr,
            "dev_detected": dev_det,
            "dev_det_rate": round(dev_det / len(dev_fams), 4),
            "bg_decoy_fp": bg_fp,
            "bg_decoy_fp_rate": round(bg_fp / len(bg_fams), 4),
            "dev_top1_exact_prec": round(dev_top1_ok / max(1, dev_det), 4),
            "dev_any_exact_prec": round(dev_any_ok / max(1, dev_det), 4),
        })
    print("  DEV+BG 5-fold CV summary:", json.dumps({"best_l2": best_l2, "l2_brier": l2_grid_res, "curve": cv_curve}, indent=2), flush=True)

    # Fit final calibrator on ALL OOF features (zero train/test shift!)
    mu_all = X_oof.mean(axis=0); mu_all[0] = 0.0
    sd_all = X_oof.std(axis=0) + 1e-6; sd_all[0] = 1.0
    w_all = fit_l2_logreg((X_oof - mu_all) / sd_all, y_oof, l2=best_l2)

    # Build final transition table on ALL non-banned anchor-anchor edges (sealed is permanently excluded!)
    trans_full = build_transition_table(aa_edges, anchor_all, set())

    # 4. Build control arms (shuffled_operon_edges + random_neighbour) for ALL 11,380 targets_systems rows
    print("=== [4/5] Building real, shuffled_operon_edges, & random_neighbour arms ===", flush=True)
    # Load 200,000-node pool for shuffled_operon_edges (weighted by in-degree -> realistic anchor density!)
    pool_fids = []
    pool_tw = []
    pool_is_anc = []
    pool_weights = []
    with open(ext["deg_pool"]) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pool_fids.append(r["fam_id"])
            pool_tw.append(float(r["tot_w"]))
            pool_is_anc.append(r["is_anchor"].lower() == "true")
            pool_weights.append(float(r["in_deg"]))
    # Cumulative distribution for O(log N) in-degree-weighted random draws
    p_cum = np.cumsum(np.array(pool_weights, dtype=np.float64))
    p_cum /= p_cum[-1]
    n_pool_anc = sum(pool_is_anc)
    print(f"  Shuffled-edge node pool: {len(pool_fids):,} non-banned operon nodes ({n_pool_anc:,} system anchors)", flush=True)

    rng = random.Random(SEED)
    np_rng = np.random.default_rng(SEED)

    # Same-part one-to-one derangement for random_neighbour
    rand_nb_map: dict[str, str] = {}
    for grp_fams in (dev_fams, sealed_fams):
        sh = list(grp_fams)
        rng.shuffle(sh)
        for i, fid in enumerate(grp_fams):
            if sh[i] == fid and len(grp_fams) > 1:
                j = (i + 1) % len(grp_fams)
                sh[i], sh[j] = sh[j], sh[i]
        for fid, donor in zip(grp_fams, sh):
            assert fid != donor
            assert eval_meta[fid]["part"] == eval_meta[donor]["part"]
            rand_nb_map[fid] = donor

    all_targets = sorted(dev_fams + sealed_fams)

    # Pre-load exact banlist for hard zero-leak assertion on emitted anchor_fam_ids
    ban_set: set[str] = set()
    for bp in (TARGETS_SYS, P2_TARGETS, SB_TARGETS, B3_TARGETS):
        with open(bp) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("part") in ("sealed", "decoy"):
                    ban_set.add(r["fam_id"])

    # Helper to score one target under a given neighbour list + hidden set
    def score_one(fid: str, meta_row: dict, nb_list: list[tuple[str, float, float]], trans_tbl: dict, hidden_set: set[str], arm: str) -> list[dict]:
        cands = extract_candidate_features(meta_row, nb_list, anchor_all, trans_tbl, hidden_set)
        if not cands:
            return []
        Xm = np.vstack([c[1] for c in cands])
        ps = predict_logreg((Xm - mu_all) / sd_all, w_all)
        scored = []
        for (s_lbl, _, prov), p_val in zip(cands, ps):
            p_r = round(float(p_val), 4)
            if p_r >= MIN_SCORE_EMIT:
                scored.append((p_r, s_lbl, prov))
        scored.sort(key=lambda x: (-x[0], x[1]))
        rows = []
        for p_r, s_lbl, prov in scored[:TOP_K_PER_FAM]:
            ev_src = "OPERON_SYS_DIRECT_AND_TRANS" if prov["is_direct"] else "OPERON_SYS_COOPERON_TRANS"
            rows.append({
                "fam_id": fid,
                "assertion_type": "SYSTEM_MEMBER_CONTEXT",
                "statement_kind": "SYSTEM",
                "statement": s_lbl,
                "score": p_r,
                "evidence_source": ev_src,
                "n_lineages": int(meta_row["n_genomes"]),
                "anchor_fam_ids": prov["anchor_fam_ids"],
                "arm": arm,
                "n_supporting_anchors": prov["n_supporting_anchors"],
                "direct_w_frac": prov["direct_w_frac"],
                "trans_score_frac": prov["trans_score_frac"],
                "tot_sys_w_frac": prov["tot_sys_w_frac"],
            })
        return rows

    out_rows: list[dict] = []
    arm_counts = Counter()
    arm_fams = defaultdict(set)

    # Note: for dev rows on the frozen table, hide each dev family's OWN fold (so dev rows in the table are OOF too!),
    # while for sealed rows use trans_full (sealed is already permanently excluded from anchor_all and trans_full).
    trans_by_fold = {k: build_transition_table(aa_edges, anchor_all, {fid for fid in dev_fams if fold_of[fid] == k}) for k in range(5)}

    for fid in all_targets:
        m = eval_meta[fid]
        part = m["part"]
        hid = ({f for f in dev_fams if fold_of[f] == fold_of[fid]} if part == "dev" else set())
        t_use = trans_by_fold[fold_of[fid]] if part == "dev" else trans_full

        # Arm 1: real
        r_real = score_one(fid, m, eval_edges.get(fid, ()), t_use, hid, "real")
        out_rows.extend(r_real)

        # Arm 2: shuffled_operon_edges — draw exact same degree (deg) random neighbours from operon graph pool,
        # preserving target's total weight scale (mean edge weight = tot_w / deg)
        deg = int(m["deg"])
        shuf_nbs = []
        if deg > 0:
            mean_ew = float(m["tot_w"]) / max(1, deg)
            idxs = np.searchsorted(p_cum, np_rng.random(deg))
            for ix in idxs:
                ix_i = min(int(ix), len(pool_fids) - 1)
                if pool_is_anc[ix_i] and pool_fids[ix_i] != fid:
                    shuf_nbs.append((pool_fids[ix_i], mean_ew, pool_tw[ix_i]))
        r_shuf = score_one(fid, m, shuf_nbs, t_use, hid, "shuffled_operon_edges")
        out_rows.extend(r_shuf)

        # Arm 3: random_neighbour — use operon neighbourhood of same-part permuted donor family
        donor = rand_nb_map[fid]
        dm = eval_meta[donor]
        m_donor_view = {"n_genomes": m["n_genomes"], "deg": dm["deg"], "tot_w": dm["tot_w"]}
        r_rand = score_one(fid, m_donor_view, eval_edges.get(donor, ()), t_use, hid | {donor}, "random_neighbour")
        out_rows.extend(r_rand)

        for arm_name, rlist in (("real", r_real), ("shuffled_operon_edges", r_shuf), ("random_neighbour", r_rand)):
            if rlist:
                arm_counts[(arm_name, part, "rows")] += len(rlist)
                arm_fams[(arm_name, part)].add(fid)

    # Hard check: ZERO banned anchor_fam_ids anywhere in out_rows!
    n_leaked_anc = 0
    for r in out_rows:
        for aid in r["anchor_fam_ids"]:
            if aid in ban_set:
                n_leaked_anc += 1
    assert n_leaked_anc == 0, f"BLINDNESS VIOLATION: {n_leaked_anc} banned anchor_fam_ids!"

    # 5. Write parquet, calibrator JSON, audit JSON, & clean tmp
    print("=== [5/5] Writing outputs & cleaning intermediates ===", flush=True)
    schema = pa.schema([
        ("fam_id", pa.string()),
        ("assertion_type", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
        ("score", pa.float64()),
        ("evidence_source", pa.string()),
        ("n_lineages", pa.int64()),
        ("anchor_fam_ids", pa.list_(pa.string())),
        ("arm", pa.string()),
        ("n_supporting_anchors", pa.int64()),
        ("direct_w_frac", pa.float64()),
        ("trans_score_frac", pa.float64()),
        ("tot_sys_w_frac", pa.float64()),
    ])
    pred_pq = OUT_DIR / "b4a_systems_neighbourhood.parquet"
    pq.write_table(pa.Table.from_pylist(out_rows, schema=schema), pred_pq, compression="zstd")

    cal_json = OUT_DIR / "b4a_systems_calibrator.json"
    cal_data = {
        "step": "stage_b_step4a_systems_neighbourhood",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "best_l2": best_l2,
        "l2_cv_brier": l2_grid_res,
        "min_score_emit": MIN_SCORE_EMIT,
        "top_k_per_fam": TOP_K_PER_FAM,
        "dev_5fold_cv_curve_vs_4to1_bg_decoys": cv_curve,
        "feature_means": [round(float(x), 6) for x in mu_all],
        "feature_stds": [round(float(x), 6) for x in sd_all],
        "logreg_weights": [round(float(x), 6) for x in w_all],
    }
    cal_json.write_text(json.dumps(cal_data, indent=2) + "\n")

    shutil.rmtree(tmp_dir, ignore_errors=True)

    # Breakdown of score thresholds on sealed (counts ONLY — zero labels!)
    sealed_reach = {}
    for arm_name in ("real", "shuffled_operon_edges", "random_neighbour"):
        sealed_reach[arm_name] = {}
        for thr in (0.05, 0.10, 0.20, 0.30, 0.50, 0.70):
            fset = {r["fam_id"] for r in out_rows if r["arm"] == arm_name and eval_meta[r["fam_id"]]["part"] == "sealed" and r["score"] >= thr}
            sealed_reach[arm_name][f"ge_{thr:.2f}"] = len(fset)

    audit = {
        "step": "stage_b_step4a_systems_neighbourhood",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "safety_audit": ext["safety"],
        "n_leaked_anchor_fam_ids_in_output": n_leaked_anc,
        "targets": {"n_dev": len(dev_fams), "n_sealed": len(sealed_fams), "n_bg_neg_for_dev_cv": len(bg_fams)},
        "dev_label_vocab_match": {"n_dev_with_parsed_label": n_dev_has_lbl, "n_dev_matching_public_vocab": n_dev_in_vocab},
        "arm_summary": {
            f"{arm}|{part}": {"rows": arm_counts[(arm, part, "rows")], "unique_fams": len(arm_fams[(arm, part)])}
            for arm in ("real", "shuffled_operon_edges", "random_neighbour")
            for part in ("dev", "sealed")
        },
        "sealed_unique_fams_by_score_thr": sealed_reach,
        "dev_5fold_cv_curve": cv_curve,
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in [pred_pq, cal_json]
        },
    }
    (OUT_DIR / "b4a_systems_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
