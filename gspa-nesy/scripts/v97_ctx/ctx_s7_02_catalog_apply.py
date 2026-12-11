#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S7 Step 02 (Catalog Application & Multi-Seed Controls for BOTH v1_combined & v2_split):
Implements ALL 8 required changes of checkpoints/ctx-s7/verdict.md:
  - Evaluates BOTH frozen rule sets:
      1. `v1_combined` (exact 7-rule set of commit a3c9805e / job 16601650)
      2. `v2_split` (8-rule set splitting LPS from outer membrane with Mycobacteriales & Desulfitobacteriia exemptions
         and adding p__Korarchaeota to allowed methanogenic archaea)
  - Repaired `label_permuted` control: 5 independent seeds (`label_permuted_s0..s4`) drawing replacement GO terms STRICTLY
    from GO terms actually called at prob >= 0.50 in the multi-gene v9.5/v9.5.1 catalog, matched on GO aspect AND empirical
    call-count decile!
  - Explicitly excludes the 85.14M Tier-2 single-genome sequences (`V95_TIER2_85p14M`, not covered by lineage check;
    single-genus by definition, outside Change A multi-genus headline).
  - Never labels `gtdb_r232` as isolates: uses `hq_lowcontam_genera_viol` (verified CheckM 0 <= contamination <= 1.0
    AND completeness >= 95.0) with fixed pre-specified cut-offs (0.80 / 0.90 / 0.50, not tuned on dev; no stated_error_dev).
  - ZERO contact with gspa-nesy/data/v921_holdout/!
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s7_apply_rules_to_predictions import (
    build_freq_matched_permuted_rules,
    is_forbidden_gtdb,
    load_rules_tsv,
)

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
REFS_CTX = SHARED / "refs_ctx"
S7_WORK = CTX_DIR / "s7_lineage_rules/work"
DUCKDB = "/project/k10018/sw/bin/duckdb"
N_PERM_SEEDS = 5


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


def load_go_aspect_map() -> dict[str, str]:
    import gzip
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
    return all_asp


def main() -> None:
    t0 = time.time()
    S7_WORK.mkdir(parents=True, exist_ok=True)
    shm_dir = Path(f"/dev/shm/ctx_s7_02_{os.getpid()}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp = S7_WORK / f"_tmp_ddb_s7_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Extract multi-gene v9.5/v9.5.1 GO tables (Tier-2 85.14M singletons explicitly NOT covered by lineage check!)
        print("=== [S7 1/4] Extracting multi-gene v9.5/v9.5.1 GO tables (Core 16.7M, Tier1 38.35M, RAK-PR 72K) ===", flush=True)
        p_core = shm_dir / "v95_core.parquet"
        p_t1 = shm_dir / "v95_t1.parquet"
        p_rk = shm_dir / "v951_rk.parquet"
        extract_tar_member("gspa-v9.5.tar", "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet", p_core)
        extract_tar_member("gspa-v9.5.tar", "gspa-v9.5/release/v95_tier1_38p35m_family_go_ge20.parquet", p_t1)
        extract_tar_member("gspa-v9.5.1.tar", "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_go_ge20.parquet", p_rk)
        print(f"  Extracted 3 multi-gene GO tables in {time.time()-t0:.1f}s", flush=True)

        # 2. Compute empirical GO call frequencies across multi-gene v9.5/v9.5.1 (prob >= 0.50) for repaired label_permuted!
        print("=== [S7 2/4] Computing empirical multi-gene GO call frequencies for frequency-matched 5-seed label_permuted ===", flush=True)
        freq_tsv = shm_dir / "go_call_freq.tsv"
        sql_freq = f"""
SET threads = 64;
SET memory_limit = '180GB';
COPY (
    SELECT go_id, COUNT(*)::BIGINT AS n_calls
    FROM (
        SELECT go_id FROM read_parquet('{p_core}') WHERE prob_v95_p3 >= 0.50
        UNION ALL SELECT go_id FROM read_parquet('{p_t1}') WHERE prob_v95_p3 >= 0.50
        UNION ALL SELECT go_id FROM read_parquet('{p_rk}') WHERE prob_v95_p3 >= 0.50
    ) GROUP BY go_id
) TO '{freq_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_freq.encode(), check=True)
        called_go_counts: dict[str, int] = {}
        with open(freq_tsv) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                called_go_counts[r["go_id"]] = int(r["n_calls"])
        all_asp = load_go_aspect_map()
        called_go_aspect = {g: all_asp[g] for g in called_go_counts if g in all_asp}
        print(f"  Empirical called GO terms (>=0.50): {len(called_go_counts):,} ({time.time()-t0:.1f}s)", flush=True)

        # Load BOTH rule sets (v1_combined & v2_split) and build 5-seed frequency-matched label_permuted rules for BOTH!
        rules_v1 = load_rules_tsv(S7_WORK / "s7_rules_table_v1_combined.tsv")
        rules_v2 = load_rules_tsv(S7_WORK / "s7_rules_table_v2_split.tsv")
        all_rule_ids = sorted(set(rules_v1.keys()) | set(rules_v2.keys()))

        rules_all_tsv = shm_dir / "s7_rules_both_arms_and_perms.tsv"
        with open(rules_all_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["rule_set", "rule_arm", "rule_id", "rule_family", "source_provenance", "go_id", "go_aspect", "go_ia"])
            for rset_name, rdict in [("v1_combined", rules_v1), ("v2_split", rules_v2)]:
                for rid, info in sorted(rdict.items()):
                    for g in sorted(info["go_terms"]):
                        m = info["go_meta"][g]
                        w.writerow([rset_name, "real", rid, info["rule_family"], info["source_provenance"], g, m["aspect"], m["ia"]])
                for s_i in range(N_PERM_SEEDS):
                    pr = build_freq_matched_permuted_rules(rdict, called_go_counts, called_go_aspect, seed=2026121177 + s_i * 1009)
                    for rid, info in sorted(pr.items()):
                        for g in sorted(info["go_terms"]):
                            m = info["go_meta"][g]
                            w.writerow([rset_name, f"label_permuted_s{s_i}", rid, info["rule_family"], info["source_provenance"], g, m["aspect"], m["ia"]])

        # 3. Precompute genome-by-rule violation masks (real + wrong_lineage_control) for ALL rule IDs!
        print("=== [S7 3/4] Computing exact genome-by-rule masks (all 477,050 metadata rows; real & wrong_lineage_control) ===", flush=True)
        gm = pq.read_table(SHARED / "lineage_and_habitat_477k.parquet", columns=[
            "g_idx", "domain", "phylum_norm", "class_gtdb", "order_gtdb", "family_gtdb",
        ])
        g_idxs = gm["g_idx"].to_pylist()
        doms = gm["domain"].to_pylist()
        phys = gm["phylum_norm"].to_pylist()
        clss = gm["class_gtdb"].to_pylist()
        ords = gm["order_gtdb"].to_pylist()
        fams = gm["family_gtdb"].to_pylist()

        rng = np.random.default_rng(2026121177)
        perm_idx = rng.permutation(len(g_idxs))
        g_rule_tsv = shm_dir / "genome_rule_forbid.tsv"
        n_forbid_by_rule = Counter()
        with open(g_rule_tsv, "wt", buffering=8 << 20) as f:
            f.write("tax_arm\tg_idx\trule_id\n")
            for i in range(len(g_idxs)):
                gi = g_idxs[i]
                pi = int(perm_idx[i])
                for rid in all_rule_ids:
                    if is_forbidden_gtdb(rid, doms[i], phys[i], clss[i], ords[i], fams[i]):
                        f.write(f"real\t{gi}\t{rid}\n")
                        n_forbid_by_rule[("real", rid)] += 1
                    if is_forbidden_gtdb(rid, doms[pi], phys[pi], clss[pi], ords[pi], fams[pi]):
                        f.write(f"wrong_lineage\t{gi}\t{rid}\n")
                        n_forbid_by_rule[("wrong_lineage", rid)] += 1
        print(f"  Built genome-rule forbid masks in {time.time()-t0:.1f}s", flush=True)

        # 4. Run DuckDB audit across BOTH rule sets x (real, wrong_lineage_control, label_permuted_s0..s4)!
        print("=== [S7 4/4] Joining multi-gene v9.5/v9.5.1 GO calls against all 477,049 gene-bearing genomes ===", flush=True)
        out_fam_pq = S7_WORK / "s7_catalog_flags.parquet"
        sum_arm_rule_tsv = shm_dir / "sum_arm_rule.tsv"
        sum_aspect_tsv = shm_dir / "sum_aspect.tsv"
        sum_stratum_tsv = shm_dir / "sum_stratum.tsv"
        sum_cohort_ge2gen_tsv = shm_dir / "sum_cohort_ge2gen.tsv"
        sum_cohort_all_tsv = shm_dir / "sum_cohort_all.tsv"
        sum_baseline_cont_tsv = shm_dir / "sum_baseline_cont.tsv"
        sum_dropped_tsv = shm_dir / "sum_dropped.tsv"
        sum_cutoff_cmp_tsv = shm_dir / "sum_cutoff_cmp.tsv"

        arm_union_sql = "\n    UNION ALL ".join(
            [
                "SELECT 'real' AS arm, 'real' AS rule_arm, 'real' AS tax_arm",
                "SELECT 'wrong_lineage_control', 'real', 'wrong_lineage'",
            ]
            + [f"SELECT 'label_permuted_s{i}', 'label_permuted_s{i}', 'real'" for i in range(N_PERM_SEEDS)]
        )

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
    (contamination >= 0.0 AND contamination <= 1.0 AND completeness >= 95.0) AS is_hq_lowcontam,
    CASE
        WHEN contamination < 0 THEN 'unassessed'
        WHEN contamination <= 1.0 THEN 'cont_le_1pct'
        WHEN contamination <= 5.0 THEN 'cont_1_to_5pct'
        ELSE 'cont_gt_5pct'
    END AS cont_bin
FROM read_parquet('{SHARED}/lineage_and_habitat_477k.parquet');

CREATE TEMP TABLE v95_rule_calls AS
SELECT g.pred_table, g.fam_id, r.rule_set, r.rule_arm, r.rule_id, r.rule_family, r.source_provenance,
       g.go_id, r.go_aspect, r.go_ia, g.prob
FROM (
    SELECT 'V95_CORE_16p7M' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{p_core}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V95_TIER1_38p35M' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{p_t1}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V951_RAKPR_72K' AS pred_table, entry_id AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{p_rk}') WHERE prob_v95_p3 >= 0.50
) g
INNER JOIN rules_all r ON g.go_id = r.go_id
WHERE g.fam_id NOT IN (SELECT fam_id FROM ban_all);

CREATE TEMP TABLE arm_specs AS
{arm_union_sql};

CREATE TEMP TABLE trig_fams AS
SELECT DISTINCT c.fam_id, fv.fam_int
FROM v95_rule_calls c
INNER JOIN fam_vocab fv ON c.fam_id = fv.fam_id;

CREATE TEMP TABLE trig_fam_tax_rules AS
SELECT DISTINCT a.tax_arm, tf.fam_int, c.rule_id
FROM v95_rule_calls c
INNER JOIN arm_specs a ON c.rule_arm = a.rule_arm
INNER JOIN trig_fams tf ON c.fam_id = tf.fam_id;

CREATE TEMP TABLE trig_fams_ge5 AS
SELECT t.fam_int FROM trig_fams t INNER JOIN fam_stats fs ON t.fam_int = fs.fam_int WHERE fs.n_genomes >= 5;

CREATE TEMP TABLE trig_fams_lt5 AS
SELECT t.fam_int FROM trig_fams t INNER JOIN fam_stats fs ON t.fam_int = fs.fam_int WHERE fs.n_genomes < 5;

CREATE TEMP TABLE lin_rep_g AS
SELECT lineage_idx, MIN(g_idx)::INTEGER AS g_idx FROM gmeta GROUP BY lineage_idx;

CREATE TEMP TABLE trig_fg AS
SELECT p.fam_int, p.g_idx FROM read_parquet('{SHARED}/fam_genome_presence_s5.parquet') p INNER JOIN trig_fams_ge5 t ON p.fam_int = t.fam_int
UNION ALL
SELECT p.fam_int, lr.g_idx FROM read_parquet('{SHARED}/fam_lineage_presence_ge2.parquet') p INNER JOIN trig_fams_lt5 t ON p.fam_int = t.fam_int INNER JOIN lin_rep_g lr ON p.lineage_idx = lr.lineage_idx;

CREATE TEMP TABLE fg_viol AS
SELECT
    tfr.tax_arm, fg.fam_int, tfr.rule_id,
    COUNT(DISTINCT fg.g_idx)::INTEGER AS n_genomes_viol,
    COUNT(DISTINCT gm.lineage_idx)::INTEGER AS n_lineages_viol,
    COUNT(DISTINCT gm.genus_idx)::INTEGER AS n_genera_viol,
    COUNT(DISTINCT gm.phylum_idx)::SMALLINT AS n_phyla_viol,
    COUNT(DISTINCT CASE WHEN gm.is_hq_lowcontam THEN gm.genus_idx END)::INTEGER AS hq_lowcontam_genera_viol,
    COUNT(DISTINCT CASE WHEN gm.cont_bin = 'cont_le_1pct' THEN fg.g_idx END)::INTEGER AS n_g_cont_le1,
    COUNT(DISTINCT CASE WHEN gm.cont_bin = 'cont_1_to_5pct' THEN fg.g_idx END)::INTEGER AS n_g_cont_1_5,
    COUNT(DISTINCT CASE WHEN gm.cont_bin = 'cont_gt_5pct' THEN fg.g_idx END)::INTEGER AS n_g_cont_gt5,
    COUNT(DISTINCT CASE WHEN gm.cont_bin = 'unassessed' THEN fg.g_idx END)::INTEGER AS n_g_cont_unass
FROM trig_fg fg
INNER JOIN trig_fam_tax_rules tfr ON fg.fam_int = tfr.fam_int
INNER JOIN g_forbid gf ON gf.tax_arm = tfr.tax_arm AND gf.g_idx = fg.g_idx AND gf.rule_id = tfr.rule_id
INNER JOIN gmeta gm ON fg.g_idx = gm.g_idx
GROUP BY tfr.tax_arm, fg.fam_int, tfr.rule_id;

COPY (
SELECT
    c.rule_set,
    c.fam_id,
    CASE WHEN c.fam_id LIKE 'rak%' THEN 'R' ELSE substr(c.fam_id, 1, 1) END AS stratum,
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
    v.hq_lowcontam_genera_viol,
    v.n_g_cont_le1, v.n_g_cont_1_5, v.n_g_cont_gt5, v.n_g_cont_unass,
    CASE
        WHEN v.n_genera_viol <= 1 THEN 'SINGLE_GENUS_FLAG_ONLY'
        WHEN c.source_provenance = 'OFFICIAL_GO_TAXON_CONSTRAINT' AND (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.80 THEN 'T1_OFFICIAL_REMOVE'
        WHEN (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.90 AND v.hq_lowcontam_genera_viol >= 2 THEN 'T1_TRAIT_REMOVE_HQ_GENOME_BACKED'
        WHEN (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.50 THEN 'T2_FLAG_MODERATE'
        ELSE 'T3_MIXED_LINEAGE_FLAG_ONLY'
    END AS tier,
    CASE
        WHEN v.n_genera_viol >= 2 AND c.source_provenance = 'OFFICIAL_GO_TAXON_CONSTRAINT'
             AND (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.80
        THEN 'remove'
        WHEN v.n_genera_viol >= 2 AND c.source_provenance != 'OFFICIAL_GO_TAXON_CONSTRAINT'
             AND (v.n_genera_viol::DOUBLE / GREATEST(COALESCE(fs.n_genera, v.n_genera_viol), 1)) >= 0.90
             AND v.hq_lowcontam_genera_viol >= 2
        THEN 'remove'
        ELSE 'flag'
    END AS recommended_action
FROM v95_rule_calls c
INNER JOIN arm_specs a ON c.rule_arm = a.rule_arm
INNER JOIN trig_fams tf ON c.fam_id = tf.fam_id
INNER JOIN fg_viol v ON v.tax_arm = a.tax_arm AND v.fam_int = tf.fam_int AND v.rule_id = c.rule_id
LEFT JOIN fam_stats fs ON tf.fam_int = fs.fam_int
ORDER BY c.rule_set, a.arm, c.rule_id, c.prob DESC, c.fam_id
) TO '{out_fam_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT rule_set, arm, rule_id, source_provenance, recommended_action, is_single_genus,
           COUNT(*)::BIGINT AS n_fam_go_ge50,
           COUNT(*) FILTER (WHERE v95_prob >= 0.70)::BIGINT AS n_fam_go_ge70,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_ge50,
           SUM(n_genomes_viol)::BIGINT AS sum_viol_genome_calls_ge50
    FROM read_parquet('{out_fam_pq}')
    GROUP BY 1, 2, 3, 4, 5, 6
    ORDER BY 1, 2, 3, 5, 6
) TO '{sum_arm_rule_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT rule_set, arm, go_aspect, recommended_action,
           COUNT(*)::BIGINT AS n_fam_go_ge50,
           COUNT(*) FILTER (WHERE v95_prob >= 0.70)::BIGINT AS n_fam_go_ge70,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_ge50
    FROM read_parquet('{out_fam_pq}')
    WHERE NOT is_single_genus
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{sum_aspect_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT rule_set, arm, stratum, recommended_action,
           COUNT(*)::BIGINT AS n_fam_go_ge50,
           COUNT(*) FILTER (WHERE v95_prob >= 0.70)::BIGINT AS n_fam_go_ge70,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_ge50
    FROM read_parquet('{out_fam_pq}')
    WHERE NOT is_single_genus
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{sum_stratum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT rule_set, arm, rule_id,
           SUM(n_g_cont_le1)::BIGINT AS cont_le_1pct,
           SUM(n_g_cont_1_5)::BIGINT AS cont_1_to_5pct,
           SUM(n_g_cont_gt5)::BIGINT AS cont_gt_5pct,
           SUM(n_g_cont_unass)::BIGINT AS cont_unassessed
    FROM read_parquet('{out_fam_pq}')
    WHERE v95_prob >= 0.70 AND NOT is_single_genus
    GROUP BY 1, 2, 3
    ORDER BY 1, 2, 3
) TO '{sum_cohort_ge2gen_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT rule_set, arm, rule_id,
           SUM(n_g_cont_le1)::BIGINT AS cont_le_1pct,
           SUM(n_g_cont_1_5)::BIGINT AS cont_1_to_5pct,
           SUM(n_g_cont_gt5)::BIGINT AS cont_gt_5pct,
           SUM(n_g_cont_unass)::BIGINT AS cont_unassessed
    FROM read_parquet('{out_fam_pq}')
    WHERE v95_prob >= 0.70
    GROUP BY 1, 2, 3
    ORDER BY 1, 2, 3
) TO '{sum_cohort_all_tsv}' (HEADER true, DELIMITER '\t');

-- Exact Bacillota + Actinomycetota genome contamination baseline (Change 5!)
COPY (
    SELECT
        CASE
            WHEN contamination < 0 THEN 'unassessed'
            WHEN contamination <= 1.0 THEN 'cont_le_1pct'
            WHEN contamination <= 5.0 THEN 'cont_1_to_5pct'
            ELSE 'cont_gt_5pct'
        END AS cont_bin,
        COUNT(*)::BIGINT AS n_genomes_bacillota_actino
    FROM read_parquet('{SHARED}/lineage_and_habitat_477k.parquet')
    WHERE phylum_norm IN ('p__Bacillota', 'p__Bacillota_A', 'p__Bacillota_B', 'p__Bacillota_C', 'p__Bacillota_D', 'p__Bacillota_E', 'p__Bacillota_F', 'p__Bacillota_G', 'p__Bacillota_H', 'p__Bacillota_I', 'p__Actinomycetota')
    GROUP BY 1 ORDER BY 1
) TO '{sum_baseline_cont_tsv}' (HEADER true, DELIMITER '\t');

-- Exact dropped single-genome / unmapped family counts per table for real v2_split rule terms (Change 4!)
COPY (
    WITH real_calls AS (
        SELECT DISTINCT pred_table, fam_id
        FROM v95_rule_calls
        WHERE rule_set = 'v2_split' AND rule_arm = 'real'
    ),
    checked AS (
        SELECT DISTINCT fam_id FROM trig_fg t INNER JOIN fam_vocab fv ON t.fam_int = fv.fam_int
    )
    SELECT
        r.pred_table,
        COUNT(*)::BIGINT AS n_fams_with_real_rule_term_ge50,
        COUNT(*) FILTER (WHERE c.fam_id IS NOT NULL)::BIGINT AS n_fams_checked_with_lineage,
        COUNT(*) FILTER (WHERE c.fam_id IS NULL)::BIGINT AS n_fams_dropped_no_lineage_or_singleton
    FROM real_calls r
    LEFT JOIN checked c ON r.fam_id = c.fam_id
    GROUP BY 1 ORDER BY 1
) TO '{sum_dropped_tsv}' (HEADER true, DELIMITER '\t');

-- Report BOTH 0.90 (canonical consistent cut-off) and 0.80 (legacy action cut-off) removal counts side-by-side (Change 3!)
COPY (
    SELECT
        rule_set, arm,
        COUNT(*) FILTER (WHERE recommended_action = 'remove')::BIGINT AS n_remove_consistent_090_trait_080_off,
        COUNT(*) FILTER (WHERE NOT is_single_genus AND frac_genera_violating >= 0.80
                         AND (source_provenance = 'OFFICIAL_GO_TAXON_CONSTRAINT' OR hq_lowcontam_genera_viol >= 2))::BIGINT AS n_remove_legacy_080_all,
        COUNT(*) FILTER (WHERE recommended_action = 'remove' AND tier NOT IN ('T1_OFFICIAL_REMOVE', 'T1_TRAIT_REMOVE_HQ_GENOME_BACKED'))::BIGINT AS n_action_tier_mismatch
    FROM read_parquet('{out_fam_pq}')
    WHERE arm IN ('real', 'wrong_lineage_control')
    GROUP BY 1, 2 ORDER BY 1, 2
) TO '{sum_cutoff_cmp_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        cutoff_rows = list(csv.DictReader(open(sum_cutoff_cmp_tsv), delimiter="\t"))
        for r in cutoff_rows:
            assert int(r["n_action_tier_mismatch"]) == 0, f"Action/tier mismatch: {r}"

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "scope_note": (
                "Evaluates BOTH v1_combined (commit a3c9805e) and v2_split (Mycobacteriales + Desulfitobacteriia split) "
                "over multi-gene families with >= 2 genomes/lineages across V95_CORE_16p7M, V95_TIER1_38p35M, and V951_RAKPR_72K "
                "(477,050 catalog metadata / 477,049 gene-bearing genomes). Single-genome entries in those tables (which lack a "
                "multi-genome lineage presence row) and the 85.14M Tier-2 single-genome sequences (V95_TIER2_85p14M) are NOT "
                "checked by this lineage filter (exact dropped counts per table in `dropped_single_genome_fams_per_table`). "
                "Three rules (TRAIT_ENDOSPORE_BACILLOTA_ONLY, TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY, "
                "OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117) have 0 called terms >= 0.50 in ALL arms including controls and are "
                "therefore UNTESTED on the catalog ('0 violations' is not evidence that v9.5 respects those boundaries). "
                "Action thresholds (0.80 official GO, 0.90 + >=2 hq_lowcontam_genera_viol trait rules; single consistent cut-off "
                "with 0 action/tier mismatches) are fixed pre-specified rules, not tuned on dev; no stated_error_dev column. "
                "Holdout evaluation NEVER run by implementer (scorer runs frozen s7_apply_rules_to_predictions.py once per rule set)."
            ),
            "genome_rule_forbid_counts": {f"{k[0]}|{k[1]}": v for k, v in sorted(n_forbid_by_rule.items())},
            "remove_cutoff_090_vs_080_check": cutoff_rows,
            "dropped_single_genome_fams_per_table": list(csv.DictReader(open(sum_dropped_tsv), delimiter="\t")),
            "bacillota_actinomycetota_cont_baseline": list(csv.DictReader(open(sum_baseline_cont_tsv), delimiter="\t")),
            "summary_by_arm_rule": list(csv.DictReader(open(sum_arm_rule_tsv), delimiter="\t")),
            "summary_by_arm_aspect_ge2gen": list(csv.DictReader(open(sum_aspect_tsv), delimiter="\t")),
            "summary_by_arm_stratum_ge2gen": list(csv.DictReader(open(sum_stratum_tsv), delimiter="\t")),
            "summary_by_cont_bin_ge70_ge2gen": list(csv.DictReader(open(sum_cohort_ge2gen_tsv), delimiter="\t")),
            "summary_by_cont_bin_ge70_all_genera": list(csv.DictReader(open(sum_cohort_all_tsv), delimiter="\t")),
            "output_parquet": {
                "path": str(out_fam_pq),
                "bytes": out_fam_pq.stat().st_size,
                "sha256": sha256_file(out_fam_pq),
            },
        }
        with open(S7_WORK / "s7_02_catalog_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print("=== S7 SUMMARY BY RULE_SET, ARM & ASPECT (real vs wrong_lineage vs label_permuted_s0; n_genera>=2) ===", flush=True)
        for row in audit["summary_by_arm_aspect_ge2gen"]:
            if row["arm"] in ("real", "wrong_lineage_control", "label_permuted_s0"):
                print(" ", row, flush=True)
        print(f"=== DONE S7 catalog audit (both rule sets, 5 perm seeds) in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
