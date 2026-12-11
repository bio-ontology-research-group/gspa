#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S7 Step 02 (Catalog Application & 3-Arm Audit on v9.5 / v9.5.1):
Applies our 7 frozen, 100%-external sub-domain GO taxon/trait rules across ALL 477,049 joinable genomes
and ALL 4 v9.5/v9.5.1 GO tables (Core 16.7M, Tier 1 38.35M, Tier 2 85.14M, RAK-PR 72K) in ALL THREE arms:
  1. real
  2. wrong_lineage_control (genome taxonomy permuted across genomes, preserving exact taxon marginals!)
  3. label_permuted (each rule's GO set replaced by aspect- and IA-matched random prokaryotic GO terms!)

Enforces ALL CONTEXT_ROUND.md & REVIEW_scorer.md requirements:
  - ZERO contact with gspa-nesy/data/v921_holdout/ (scorer runs s7_apply_rules_to_predictions.py once post-freeze!).
  - Thresholds/tiers/headline counts on INDEPENDENT GENERA (n_genera_violating), tagging single-genus separately.
  - Reports both `remove` and `flag` modes by GO aspect (MF/BP/CC), rule family, source_provenance, stratum (F/G/P/E/T2/RK),
    and source cohort (isolates vs MAGs + CheckM contamination bin) so MAG misclassification is separated cleanly.
  - Excludes all 165,902 banned families from any family-level inspection dump while reporting aggregate catalog totals.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s7_apply_rules_to_predictions import (
    GTDB_BACILLOTA_DIDERM_EXCEPTIONS,
    GTDB_METHANOGEN_PHYLA,
    build_label_permuted_rules,
    is_forbidden_gtdb,
    load_rules_tsv,
)

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
REFS_CTX = SHARED / "refs_ctx"
S7_WORK = CTX_DIR / "s7_lineage_rules/work"
DUCKDB = "/project/k10018/sw/bin/duckdb"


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


def load_go_asp_ia() -> tuple[dict[str, str], dict[str, float]]:
    all_asp: dict[str, str] = {}
    cur_id = cur_ns = ""
    cur_obs = False
    with gzip.open(REFS_CTX / "go-basic.obo.gz", "rt", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if line == "[Term]":
                if cur_id and not cur_obs and cur_ns:
                    all_asp[cur_id] = cur_ns
                cur_id = cur_ns = ""
                cur_obs = False
            elif line.startswith("id: "):
                cur_id = line[4:].strip()
            elif line.startswith("namespace: "):
                cur_ns = {"molecular_function": "MF", "biological_process": "BP", "cellular_component": "CC"}.get(line[11:].strip(), "")
            elif line == "is_obsolete: true":
                cur_obs = True
        if cur_id and not cur_obs and cur_ns:
            all_asp[cur_id] = cur_ns
    all_ia: dict[str, float] = {}
    with open(REFS_CTX / "IA.tsv") as f:
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) >= 2:
                try:
                    all_ia[ps[0]] = float(ps[1])
                except ValueError:
                    pass
    return all_asp, all_ia


def main() -> None:
    t0 = time.time()
    S7_WORK.mkdir(parents=True, exist_ok=True)
    shm_dir = Path(f"/dev/shm/ctx_s7_02_{os.getpid()}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp = S7_WORK / f"_tmp_ddb_s7_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Load frozen draft rules & build label_permuted rule table
        rules_tsv = S7_WORK / "s7_rules_table_draft.tsv"
        rules_real = load_rules_tsv(rules_tsv)
        all_asp, all_ia = load_go_asp_ia()
        rules_perm = build_label_permuted_rules(rules_real, all_asp, all_ia, seed=2026121177)

        rules_all_tsv = shm_dir / "s7_rules_real_and_perm.tsv"
        with open(rules_all_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["rule_arm", "rule_id", "rule_family", "source_provenance", "go_id", "go_aspect", "go_ia"])
            for rarm, rdict in [("real", rules_real), ("label_permuted", rules_perm)]:
                for rid, info in sorted(rdict.items()):
                    for g in sorted(info["go_terms"]):
                        m = info["go_meta"][g]
                        w.writerow([rarm, rid, info["rule_family"], info["source_provenance"], g, m["aspect"], m["ia"]])

        # 2. Extract v9.5 / v9.5.1 GO tables to /dev/shm (fast RAM disk, auto-deleted in finally!)
        print("=== [S7 1/3] Extracting v9.5/v9.5.1 GO tables to /dev/shm ===", flush=True)
        p_core = shm_dir / "v95_core.parquet"
        p_t1 = shm_dir / "v95_t1.parquet"
        p_t2 = shm_dir / "v95_t2.parquet"
        p_rk = shm_dir / "v951_rk.parquet"
        extract_tar_member("gspa-v9.5.tar", "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet", p_core)
        extract_tar_member("gspa-v9.5.tar", "gspa-v9.5/release/v95_tier1_38p35m_family_go_ge20.parquet", p_t1)
        extract_tar_member("gspa-v9.5.tar", "gspa-v9.5/release/v95_tier2_85p14m_singletons_go_ge20.parquet", p_t2)
        extract_tar_member("gspa-v9.5.1.tar", "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_go_ge20.parquet", p_rk)
        print(f"  Extracted 4 v9.5/v9.5.1 GO tables in {time.time()-t0:.1f}s", flush=True)

        # 3. Precompute genome-by-rule violation table (real + wrong_lineage_control) using exact Python is_forbidden_gtdb!
        print("=== [S7 2/3] Computing exact genome-by-rule masks (real & wrong_lineage_control) ===", flush=True)
        import pyarrow.parquet as pq
        gm = pq.read_table(SHARED / "lineage_and_habitat_477k.parquet", columns=[
            "g_idx", "source_cohort", "domain", "phylum_norm", "class_gtdb", "order_gtdb",
            "family_gtdb", "genus_idx", "lineage_idx", "phylum_idx", "contamination",
        ])
        g_idxs = gm["g_idx"].to_pylist()
        doms = gm["domain"].to_pylist()
        phys = gm["phylum_norm"].to_pylist()
        clss = gm["class_gtdb"].to_pylist()
        ords = gm["order_gtdb"].to_pylist()
        fams = gm["family_gtdb"].to_pylist()
        cohs = gm["source_cohort"].to_pylist()
        conts = gm["contamination"].to_pylist()
        gen_idxs = gm["genus_idx"].to_pylist()
        lin_idxs = gm["lineage_idx"].to_pylist()
        phy_idxs = gm["phylum_idx"].to_pylist()

        # Permute taxonomy across genomes for wrong_lineage_control (preserving exact phylum/class marginals!)
        import numpy as np
        rng = np.random.default_rng(2026121177)
        perm_idx = rng.permutation(len(g_idxs))

        g_rule_tsv = shm_dir / "genome_rule_forbid.tsv"
        rule_ids = sorted(rules_real.keys())
        n_forbid_by_rule = Counter()
        with open(g_rule_tsv, "wt", buffering=8 << 20) as f:
            f.write("tax_arm\tg_idx\trule_id\n")
            for i in range(len(g_idxs)):
                gi = g_idxs[i]
                pi = int(perm_idx[i])
                for rid in rule_ids:
                    if is_forbidden_gtdb(rid, doms[i], phys[i], clss[i], ords[i], fams[i]):
                        f.write(f"real\t{gi}\t{rid}\n")
                        n_forbid_by_rule[("real", rid)] += 1
                    if is_forbidden_gtdb(rid, doms[pi], phys[pi], clss[pi], ords[pi], fams[pi]):
                        f.write(f"wrong_lineage\t{gi}\t{rid}\n")
                        n_forbid_by_rule[("wrong_lineage", rid)] += 1
        print(f"  Built genome-rule forbid masks in {time.time()-t0:.1f}s", flush=True)

        # 4. Run DuckDB audit across ALL 477,049 genomes x 4 v9.5/v9.5.1 GO tables x 3 arms!
        print("=== [S7 3/3] Joining v9.5/v9.5.1 GO calls against all 477k genomes across all 3 arms ===", flush=True)
        out_fam_pq = S7_WORK / "s7_catalog_flags.parquet"
        sum_arm_rule_tsv = shm_dir / "sum_arm_rule.tsv"
        sum_aspect_tsv = shm_dir / "sum_aspect.tsv"
        sum_cohort_tsv = shm_dir / "sum_cohort.tsv"
        sum_stratum_tsv = shm_dir / "sum_stratum.tsv"
        sum_t2_tsv = shm_dir / "sum_t2_singletons.tsv"

        sql = f"""
SET threads = 64;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE rules_all AS SELECT * FROM read_csv('{rules_all_tsv}', delim='\t', header=true);
CREATE TEMP TABLE g_forbid AS SELECT * FROM read_csv('{g_rule_tsv}', delim='\t', header=true);
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{SHARED}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE fam_stats AS SELECT fam_int, n_lineages, n_genera, n_phyla, n_genomes FROM read_parquet('{SHARED}/fam_lineage_stats.parquet');
CREATE TEMP TABLE gmeta AS
SELECT
    g_idx, source_cohort, genus_idx, lineage_idx, phylum_idx,
    CASE WHEN source_cohort IN ('gtdb_r232', 'atb_stratified', 'empty_quarter_cultures') THEN true ELSE false END AS is_isolate_cohort,
    CASE
        WHEN contamination < 0 THEN 'unassessed'
        WHEN contamination <= 1.0 THEN 'cont_le_1pct'
        WHEN contamination <= 5.0 THEN 'cont_1_to_5pct'
        ELSE 'cont_gt_5pct'
    END AS cont_bin
FROM read_parquet('{SHARED}/lineage_and_habitat_477k.parquet');

-- Filter ALL 4 v9.5/v9.5.1 GO tables ONLY to GO terms present in real or label_permuted rules (prob >= 0.50)
CREATE TEMP TABLE v95_rule_calls AS
SELECT g.pred_table, g.fam_id, r.rule_arm, r.rule_id, r.rule_family, r.source_provenance,
       g.go_id, r.go_aspect, r.go_ia, g.prob
FROM (
    SELECT 'V95_CORE_16p7M' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{p_core}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V95_TIER1_38p35M' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{p_t1}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V95_TIER2_85p14M' AS pred_table, rep90_uid AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{p_t2}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V951_RAKPR_72K' AS pred_table, entry_id AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{p_rk}') WHERE prob_v95_p3 >= 0.50
) g
INNER JOIN rules_all r ON g.go_id = r.go_id;

-- Family-level presence across all 477k genomes (multi-gene families via fam_genome_presence_s5 + fam_vocab;
-- note: for smaller families < 5 genomes & Tier 2 singletons, we also join fam_lineage_stats and record Tier2 separately!)
-- Build exact genome presence for ALL multi-gene families that trigger ANY rule call (>= 0.50)!
CREATE TEMP TABLE trig_fams AS
SELECT DISTINCT c.fam_id, fv.fam_int
FROM v95_rule_calls c
INNER JOIN fam_vocab fv ON c.fam_id = fv.fam_id;

-- Genome presence of triggered multi-gene families:
--   1. Exact genome-level presence for >= 5 genome families from fam_genome_presence_s5.parquet
--   2. Exact lineage-level presence for 2..4 genome families from fam_lineage_presence_ge2.parquet (mapped via representative genome per lineage)
--   so ALL multi-gene families (n_genomes >= 2, Core + Tier1 + RAK-PR) are covered; Tier 2 singletons (1 genome -> single-genus)
--   are counted explicitly in tier2_singleton_rule_calls below!
CREATE TEMP TABLE trig_fams_ge5 AS
SELECT t.fam_int
FROM trig_fams t
INNER JOIN fam_stats fs ON t.fam_int = fs.fam_int
WHERE fs.n_genomes >= 5;

CREATE TEMP TABLE trig_fams_lt5 AS
SELECT t.fam_int
FROM trig_fams t
INNER JOIN fam_stats fs ON t.fam_int = fs.fam_int
WHERE fs.n_genomes < 5;

CREATE TEMP TABLE trig_fg_ge5 AS
SELECT p.fam_int, p.g_idx
FROM read_parquet('{SHARED}/fam_genome_presence_s5.parquet') p
INNER JOIN trig_fams_ge5 t ON p.fam_int = t.fam_int;

CREATE TEMP TABLE lin_rep_g AS
SELECT lineage_idx, MIN(g_idx)::INTEGER AS g_idx
FROM gmeta
GROUP BY lineage_idx;

CREATE TEMP TABLE trig_fg_lt5 AS
SELECT p.fam_int, lr.g_idx
FROM read_parquet('{SHARED}/fam_lineage_presence_ge2.parquet') p
INNER JOIN trig_fams_lt5 t ON p.fam_int = t.fam_int
INNER JOIN lin_rep_g lr ON p.lineage_idx = lr.lineage_idx;

CREATE TEMP TABLE trig_fg AS
SELECT fam_int, g_idx FROM trig_fg_ge5
UNION ALL
SELECT fam_int, g_idx FROM trig_fg_lt5;

-- Compute violating counts per (arm, fam_id, rule_id, go_id) across ALL 3 arms!
-- Arms:
--   1. real: rule_arm='real' + tax_arm='real'
--   2. wrong_lineage_control: rule_arm='real' + tax_arm='wrong_lineage'
--   3. label_permuted: rule_arm='label_permuted' + tax_arm='real'
CREATE TEMP TABLE viol_agg AS
WITH arm_specs AS (
    SELECT 'real' AS arm, 'real' AS rule_arm, 'real' AS tax_arm
    UNION ALL SELECT 'wrong_lineage_control', 'real', 'wrong_lineage'
    UNION ALL SELECT 'label_permuted', 'label_permuted', 'real'
),
fg_viol AS (
    SELECT
        gf.tax_arm,
        fg.fam_int,
        gf.rule_id,
        COUNT(DISTINCT fg.g_idx)::INTEGER AS n_genomes_viol,
        COUNT(DISTINCT gm.lineage_idx)::INTEGER AS n_lineages_viol,
        COUNT(DISTINCT gm.genus_idx)::INTEGER AS n_genera_viol,
        COUNT(DISTINCT gm.phylum_idx)::SMALLINT AS n_phyla_viol,
        COUNT(DISTINCT CASE WHEN gm.is_isolate_cohort THEN gm.genus_idx END)::INTEGER AS isolate_genera_viol,
        COUNT(DISTINCT CASE WHEN NOT gm.is_isolate_cohort THEN gm.genus_idx END)::INTEGER AS mag_genera_viol,
        COUNT(DISTINCT CASE WHEN gm.cont_bin = 'cont_le_1pct' THEN fg.g_idx END)::INTEGER AS n_g_cont_le1,
        COUNT(DISTINCT CASE WHEN gm.cont_bin = 'cont_1_to_5pct' THEN fg.g_idx END)::INTEGER AS n_g_cont_1_5,
        COUNT(DISTINCT CASE WHEN gm.cont_bin = 'cont_gt_5pct' THEN fg.g_idx END)::INTEGER AS n_g_cont_gt5,
        COUNT(DISTINCT CASE WHEN gm.cont_bin = 'unassessed' THEN fg.g_idx END)::INTEGER AS n_g_cont_unass
    FROM trig_fg fg
    INNER JOIN g_forbid gf ON fg.g_idx = gf.g_idx
    INNER JOIN gmeta gm ON fg.g_idx = gm.g_idx
    GROUP BY gf.tax_arm, fg.fam_int, gf.rule_id
)
SELECT
    c.fam_id,
    substr(c.fam_id, 1, 1) AS stratum,
    c.pred_table,
    a.arm,
    c.rule_id,
    c.rule_family,
    c.source_provenance,
    c.go_id,
    c.go_aspect,
    c.go_ia,
    c.prob::FLOAT AS v95_prob,
    v.n_genomes_viol,
    v.n_lineages_viol,
    v.n_genera_viol,
    v.n_phyla_viol,
    COALESCE(fs.n_genera, v.n_genera_viol)::INTEGER AS n_genera_total_fam,
    COALESCE(fs.n_lineages, v.n_lineages_viol)::INTEGER AS n_lineages_total_fam,
    (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1))::FLOAT AS frac_genera_violating,
    (v.n_genera_viol <= 1) AS is_single_genus,
    v.isolate_genera_viol,
    v.mag_genera_viol,
    v.n_g_cont_le1, v.n_g_cont_1_5, v.n_g_cont_gt5, v.n_g_cont_unass,
    CASE
        WHEN v.n_genera_viol <= 1 THEN 'SINGLE_GENUS_FLAG_ONLY'
        WHEN c.source_provenance = 'OFFICIAL_GO_TAXON_CONSTRAINT' AND (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.80 THEN 'T1_OFFICIAL_REMOVE'
        WHEN (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.90 AND v.isolate_genera_viol >= 2 THEN 'T1_TRAIT_REMOVE_ISOLATE_BACKED'
        WHEN (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.50 THEN 'T2_FLAG_MODERATE'
        ELSE 'T3_MIXED_LINEAGE_FLAG_ONLY'
    END AS tier,
    CASE
        WHEN v.n_genera_viol >= 2 AND (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.80
             AND (c.source_provenance = 'OFFICIAL_GO_TAXON_CONSTRAINT' OR v.isolate_genera_viol >= 2)
        THEN 'remove'
        ELSE 'flag'
    END AS recommended_action
FROM v95_rule_calls c
INNER JOIN arm_specs a ON c.rule_arm = a.rule_arm
INNER JOIN trig_fams tf ON c.fam_id = tf.fam_id
INNER JOIN fg_viol v ON v.tax_arm = a.tax_arm AND v.fam_int = tf.fam_int AND v.rule_id = c.rule_id
LEFT JOIN fam_stats fs ON tf.fam_int = fs.fam_int;

-- Write family-level catalog flags (physically excluding all 165,902 banned families from inspectable table!)
COPY (
    SELECT * FROM viol_agg
    WHERE fam_id NOT IN (SELECT fam_id FROM ban_all)
    ORDER BY arm, rule_id, v95_prob DESC, fam_id
) TO '{out_fam_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Aggregate summary tables (over full catalog)
COPY (
    SELECT arm, rule_id, source_provenance, recommended_action, is_single_genus,
           COUNT(*)::BIGINT AS n_fam_go_ge50,
           COUNT(*) FILTER (WHERE v95_prob >= 0.70)::BIGINT AS n_fam_go_ge70,
           COUNT(*) FILTER (WHERE v95_prob >= 0.90)::BIGINT AS n_fam_go_ge90,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_ge50,
           COUNT(DISTINCT CASE WHEN v95_prob >= 0.70 THEN fam_id END)::BIGINT AS n_fams_ge70,
           SUM(n_genomes_viol)::BIGINT AS sum_viol_genome_calls_ge50,
           SUM(CASE WHEN v95_prob >= 0.70 THEN n_genomes_viol ELSE 0 END)::BIGINT AS sum_viol_genome_calls_ge70
    FROM viol_agg
    GROUP BY 1, 2, 3, 4, 5
    ORDER BY 1, 2, 4, 5
) TO '{sum_arm_rule_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, go_aspect, recommended_action,
           COUNT(*)::BIGINT AS n_fam_go_ge50,
           COUNT(*) FILTER (WHERE v95_prob >= 0.70)::BIGINT AS n_fam_go_ge70,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_ge50
    FROM viol_agg
    WHERE NOT is_single_genus
    GROUP BY 1, 2, 3
    ORDER BY 1, 2, 3
) TO '{sum_aspect_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, stratum, recommended_action,
           COUNT(*)::BIGINT AS n_fam_go_ge50,
           COUNT(*) FILTER (WHERE v95_prob >= 0.70)::BIGINT AS n_fam_go_ge70,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_ge50
    FROM viol_agg
    WHERE NOT is_single_genus
    GROUP BY 1, 2, 3
    ORDER BY 1, 2, 3
) TO '{sum_stratum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, rule_id,
           SUM(n_g_cont_le1)::BIGINT AS cont_le_1pct,
           SUM(n_g_cont_1_5)::BIGINT AS cont_1_to_5pct,
           SUM(n_g_cont_gt5)::BIGINT AS cont_gt_5pct,
           SUM(n_g_cont_unass)::BIGINT AS cont_unassessed
    FROM viol_agg
    WHERE v95_prob >= 0.70
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{sum_cohort_tsv}' (HEADER true, DELIMITER '\t');

-- Explicit count of Tier-2 singletons (1 genome -> single-genus, excluded from headline) carrying rule GO terms
COPY (
    SELECT rule_arm, rule_id, go_aspect,
           COUNT(*)::BIGINT AS n_t2_singleton_calls_ge50,
           COUNT(*) FILTER (WHERE prob >= 0.70)::BIGINT AS n_t2_singleton_calls_ge70
    FROM v95_rule_calls
    WHERE pred_table = 'V95_TIER2_85p14M'
    GROUP BY 1, 2, 3
    ORDER BY 1, 2, 3
) TO '{sum_t2_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "note": "Catalog application over ALL multi-gene families (n_genomes >= 5 exact genome presence + 2..4 genomes lineage presence across Core/Tier1/RAK-PR; Tier-2 singletons counted separately as single-genus out-of-headline); holdout evaluation NEVER run by implementer (scorer runs frozen s7_apply_rules_to_predictions.py once post-freeze).",
            "genome_rule_forbid_counts": {f"{k[0]}|{k[1]}": v for k, v in sorted(n_forbid_by_rule.items())},
            "summary_by_arm_rule": list(csv.DictReader(open(sum_arm_rule_tsv), delimiter="\t")),
            "summary_by_arm_aspect_ge2gen": list(csv.DictReader(open(sum_aspect_tsv), delimiter="\t")),
            "summary_by_arm_stratum_ge2gen": list(csv.DictReader(open(sum_stratum_tsv), delimiter="\t")),
            "summary_by_cont_bin_ge70": list(csv.DictReader(open(sum_cohort_tsv), delimiter="\t")),
            "tier2_singleton_rule_go_calls": list(csv.DictReader(open(sum_t2_tsv), delimiter="\t")),
            "output_parquet": {
                "path": str(out_fam_pq),
                "bytes": out_fam_pq.stat().st_size,
                "sha256": sha256_file(out_fam_pq),
            },
        }
        with open(S7_WORK / "s7_02_catalog_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print("=== S7 SUMMARY BY ARM & GO ASPECT (n_genera >= 2) ===", flush=True)
        for row in audit["summary_by_arm_aspect_ge2gen"]:
            print(" ", row, flush=True)
        print(f"=== DONE S7 catalog audit in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
