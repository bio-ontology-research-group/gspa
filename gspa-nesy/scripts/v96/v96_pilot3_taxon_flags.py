#!/usr/bin/env python3
"""GSPA v9.6 Pilot 3 (A3, r2 + GO-WITH-CHANGES) — Taxon-2.0 Non-Destructive Lineage & Physiology Flags on v9.5.1.

100% read-only audit on frozen GSPA v9.5.1 (477,050 catalog genomes; 477,049 joinable; 1 SPIRE entry
spire_v1_095_000684198 cannot be joined because its alt_id is a malformed concatenation of two broken halves).
Never modifies v9.5.1 and is NEVER an input to Pilot 1 or Pilot 2.

Incorporates all 9 changes from c4-taxon-flags + all 4 required changes from c4-taxon-flags-r2/verdict.md:
  - Joins all 4 prediction tables (V95_CORE_GO, V95_T1_GO, V95_T2_GO, V951_RK_GO) including Tier-2
    single-sequence entries via COALESCE(NULLIF(g.fam_id, ''), g.gene_uid), with a hard assertion
    verifying every one of the 4 prediction tables links to >0 genes.
  - Unambiguous alt_id mapping (only unique alt_ids) recovering all 92,063 joinable SPIRE spire_mag_...
    genomes; reports the 1 unjoinable SPIRE entry transparently (not as gene-less).
  - Splits eligible-genome rate denominators strictly by (flag_name, source_cohort, in_exception_clade_list).
  - Adds explicit ge70_testable and ge90_testable booleans from full-catalog reachability (marking
    SPORULATION, PEPTIDOGLYCAN_WALLESS, OFFICIAL_CYANOBACT_ONLY, OFFICIAL_BACT_PLANTS_ONLY as untestable at >=0.70).
  - Removes all Pilot-2 sealed & decoy families from v96_pilot3_taxon_flag_families.parquet (asserts 0 remain).
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import subprocess
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/pilot3_taxon_flags"
TMP_DIR = OUT_DIR / "_tmp_r2final"
DDB_TMP = OUT_DIR / "_tmp_ddb_r2final"
DUCKDB = "/project/k10018/sw/bin/duckdb"

GO_DAG_TSV = ROOT / "gspa-v9.0/data/dgpp_ref/go-dag.tsv"
GO_CONSTRAINTS = ROOT / "gspa-v9.0/data/constraints/go_taxon_constraints_updated.tsv"
V95_CORE_GO = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet"
V95_T1_GO = ROOT / "gspa-v9.5/release/v95_tier1_38p35m_family_go_ge20.parquet"
V95_T2_GO = ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_go_ge20.parquet"
V951_RK_GO = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_go_ge20.parquet"
V951_GO_IA2 = ROOT / "gspa-v9.5.1/release/v951_planetary_140p26m_go_ia2_ge50.parquet"
V951_GENOMES = ROOT / "gspa-v9.5.1/release/v951_477k_genomes_meta.parquet"
V951_RAKPR_GENES = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_722_genes.parquet"
ALL_V8_GENES = ROOT / "gspa-v8.0/work/all_v8_genes"
P2_TARGETS = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_flag_go_sets() -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    print("=== [1/3] Expanding Taxon-2.0 rule GO sets via go-dag.tsv ===", flush=True)
    anc_to_desc: dict[str, set[str]] = defaultdict(set)
    with open(GO_DAG_TSV) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c, a = line.rstrip("\n").split("\t")[:2]
            anc_to_desc[a].add(c)

    cyano_only_roots: set[str] = set()
    bact_plants_roots: set[str] = set()
    with open(GO_CONSTRAINTS) as f:
        next(f)
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) < 3 or ps[1] != "only_in_taxon":
                continue
            if ps[2] in {"NCBITaxon_1117", "NCBITaxon_Union_0000002"}:
                cyano_only_roots.add(ps[0])
            elif ps[2] == "NCBITaxon_Union_0000007":
                bact_plants_roots.add(ps[0])

    rule_roots: dict[str, set[str]] = {
        "TAXON_FLAG_OFFICIAL_CYANOBACT_ONLY": cyano_only_roots,
        "TAXON_FLAG_OFFICIAL_BACT_PLANTS_ONLY": bact_plants_roots,
        "TAXON_FLAG_MONODERM_OM_LPS": {"GO:0009103", "GO:0015920", "GO:0009279", "GO:0043165"},
        "TAXON_FLAG_OXYGENIC_PHOTO": {"GO:0009522", "GO:0009523", "GO:0030089", "GO:0015995"},
        "TAXON_FLAG_SPORULATION": {"GO:0030435"},
        "TAXON_FLAG_PEPTIDOGLYCAN_WALLESS": {"GO:0009252"},
    }
    reach_only_roots: dict[str, set[str]] = {
        "CHECK_ONLY_METHANOGENESIS": {"GO:0015948", "GO:0044679"},
    }

    rule_terms: dict[str, set[str]] = {}
    out_rows = []
    for flag_name, roots in rule_roots.items():
        desc: set[str] = set()
        for r in roots:
            desc |= anc_to_desc.get(r, {r})
        rule_terms[flag_name] = desc
        for gid in sorted(desc):
            out_rows.append({"flag_name": flag_name, "go_id": gid, "is_root": int(gid in roots)})
        print(f"  {flag_name:38s}: {len(roots):3d} roots -> {len(desc):4d} GO terms", flush=True)

    reach_terms: dict[str, set[str]] = {}
    for flag_name, roots in reach_only_roots.items():
        desc = set()
        for r in roots:
            desc |= anc_to_desc.get(r, {r})
        reach_terms[flag_name] = desc

    rules_tsv = OUT_DIR / "v96_taxon_flag_rules_go_terms.tsv"
    with open(rules_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["flag_name", "go_id", "is_root"], delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    reach_tsv = TMP_DIR / "reach_only_go_terms.tsv"
    with open(reach_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["flag_name", "go_id"], delimiter="\t")
        w.writeheader()
        for fn, terms in reach_terms.items():
            for gid in sorted(terms):
                w.writerow({"flag_name": fn, "go_id": gid})

    return rule_terms, reach_terms


def run_duckdb_audit() -> dict:
    print("=== [2/3] Scanning all 477,049 joinable genomes x all 4 v9.5.1 GO tables (incl. Tier-2 singletons) ===", flush=True)
    t0 = time.time()
    rules_tsv = OUT_DIR / "v96_taxon_flag_rules_go_terms.tsv"
    reach_tsv = TMP_DIR / "reach_only_go_terms.tsv"
    sum_tsv = OUT_DIR / "v96_pilot3_taxon_flag_summary.tsv"
    cont_tsv = OUT_DIR / "v96_pilot3_taxon_flag_by_contamination.tsv"
    top_tsv = OUT_DIR / "v96_pilot3_taxon_flag_top_go_terms.tsv"
    fam_pq = OUT_DIR / "v96_pilot3_taxon_flag_families.parquet"

    join_audit_tsv = TMP_DIR / "genome_join_audit.tsv"
    table_link_tsv = TMP_DIR / "pred_table_linkage_audit.tsv"
    rule_reach_tsv = TMP_DIR / "rule_v951_reach.tsv"
    excl_audit_tsv = TMP_DIR / "sealed_exclusion_audit.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{DDB_TMP}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE rule_go AS
SELECT flag_name, go_id FROM read_csv('{rules_tsv}', delim='\t', header=true);

CREATE TEMP TABLE all_rule_go AS
SELECT flag_name, go_id FROM rule_go
UNION ALL
SELECT flag_name, go_id FROM read_csv('{reach_tsv}', delim='\t', header=true);

CREATE TEMP TABLE ia2_set AS
SELECT DISTINCT go_id FROM read_parquet('{V951_GO_IA2}');

CREATE TEMP TABLE p2_ban AS
SELECT fam_id, part
FROM read_csv('{P2_TARGETS}', delim='\t', header=true)
WHERE part IN ('sealed', 'decoy');

-- Tag each of the 4 frozen v9.5/v9.5.1 prediction tables explicitly so we can assert all 4 link to genes!
CREATE TEMP TABLE v951_all_rule_hits AS
SELECT g.pred_table, g.fam_id, r.flag_name, g.go_id, g.prob, (i.go_id IS NOT NULL) AS in_ia2_ge50
FROM (
    SELECT 'V95_CORE_GO' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_CORE_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V95_T1_GO' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_T1_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V95_T2_GO' AS pred_table, rep90_uid AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_T2_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V951_RK_GO' AS pred_table, entry_id AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V951_RK_GO}') WHERE prob_v95_p3 >= 0.50
) g
INNER JOIN all_rule_go r ON g.go_id = r.go_id
LEFT JOIN ia2_set i ON g.go_id = i.go_id;

CREATE TEMP TABLE rule_reach AS
SELECT r.flag_name,
       COUNT(DISTINCT h.fam_id)::BIGINT AS n_v951_fams_ge50,
       COUNT(DISTINCT CASE WHEN h.prob >= 0.70 THEN h.fam_id END)::BIGINT AS n_v951_fams_ge70,
       COUNT(DISTINCT CASE WHEN h.prob >= 0.90 THEN h.fam_id END)::BIGINT AS n_v951_fams_ge90,
       (COUNT(DISTINCT CASE WHEN h.prob >= 0.70 THEN h.fam_id END) > 0) AS ge70_testable,
       (COUNT(DISTINCT CASE WHEN h.prob >= 0.90 THEN h.fam_id END) > 0) AS ge90_testable
FROM (SELECT DISTINCT flag_name FROM all_rule_go) r
LEFT JOIN v951_all_rule_hits h ON r.flag_name = h.flag_name
GROUP BY 1;

COPY (SELECT * FROM rule_reach ORDER BY 1) TO '{rule_reach_tsv}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE fam_flag_max AS
SELECT
    fam_id,
    flag_name,
    arg_max(pred_table, prob) AS pred_table,
    MAX(prob) AS max_p,
    arg_max(go_id, prob) AS top_go_id,
    BOOL_OR(in_ia2_ge50) AS has_ia2_ge50_term,
    COUNT(*) AS n_go_terms_in_flag
FROM v951_all_rule_hits
WHERE flag_name NOT LIKE 'CHECK_ONLY_%'
GROUP BY 1, 2;

CREATE TEMP TABLE gmeta AS
SELECT
    genome_id,
    COALESCE(alt_id, '') AS alt_id,
    source_db,
    COALESCE(eq_cohort, '') AS eq_cohort,
    CASE
        WHEN source_db = 'atb_stratified' THEN 'atb_stratified'
        WHEN source_db = 'gtdb_r232' THEN 'gtdb_r232'
        WHEN source_db = 'mgnify18' THEN 'mgnify18'
        WHEN source_db = 'spire_v1' THEN 'spire_v1'
        WHEN source_db = 'empty_quarter' AND eq_cohort IN ('EQ_RAKPR_ISOLATE', 'EQ_RAKPR_CULTURE', 'EQ_CLEAN_CULTURE') THEN 'empty_quarter_cultures'
        WHEN source_db = 'empty_quarter' AND eq_cohort = 'EQ_RAKPR_ENRICHMENT_BIN' THEN 'empty_quarter_enrichment_bins'
        WHEN source_db = 'empty_quarter' THEN 'empty_quarter_mags'
        ELSE source_db
    END AS source_cohort,
    COALESCE(domain, '') AS domain,
    COALESCE(phylum, '') AS phylum_raw,
    CASE
        WHEN phylum IN ('p__Cyanobacteria', 'p__Cyanobacteriota') THEN 'p__Cyanobacteriota'
        WHEN phylum LIKE 'p__Firmicutes%' OR phylum LIKE 'p__Bacillota%' THEN 'p__Bacillota_ALL'
        WHEN phylum IN ('p__Actinobacteriota', 'p__Actinomycetota') THEN 'p__Actinomycetota'
        WHEN phylum IN ('p__Proteobacteria', 'p__Pseudomonadota') THEN 'p__Pseudomonadota'
        WHEN phylum LIKE 'p__Bacteroidota%' THEN 'p__Bacteroidota'
        ELSE COALESCE(phylum, '')
    END AS phylum_norm,
    COALESCE(class_gtdb, '') AS class_gtdb,
    COALESCE(order_gtdb, '') AS order_gtdb,
    COALESCE(species_gtdb, '') AS species_gtdb,
    CASE WHEN completeness IS NULL OR isnan(completeness) THEN -1.0 ELSE completeness END AS completeness,
    CASE WHEN contamination IS NULL OR isnan(contamination) THEN -1.0 ELSE contamination END AS contamination,
    CASE
        WHEN contamination IS NULL OR isnan(contamination) OR contamination < 0.0 THEN 'unassessed'
        WHEN contamination <= 1.0 THEN 'cont_le_1pct'
        WHEN contamination <= 5.0 THEN 'cont_1_to_5pct'
        ELSE 'cont_gt_5pct'
    END AS cont_bin,
    COALESCE(n_genes, 0)::BIGINT AS meta_n_genes
FROM read_parquet('{V951_GENOMES}');

-- Unambiguous alt_id map (excludes the 5,533 shared species-name alt_ids so zero double-counting is possible)
CREATE TEMP TABLE unique_alts AS
SELECT alt_id, MIN(genome_id) AS canon_gid
FROM gmeta
WHERE alt_id != '' AND alt_id != genome_id
  AND alt_id NOT IN (SELECT genome_id FROM gmeta)
GROUP BY 1
HAVING COUNT(*) = 1;

CREATE TEMP TABLE gkey_map AS
SELECT genome_id AS match_id, genome_id AS canon_gid FROM gmeta
UNION
SELECT alt_id AS match_id, canon_gid FROM unique_alts;

CREATE TEMP TABLE replaced_eqc AS
SELECT DISTINCT replaces_eqc_id AS genome_id
FROM read_parquet('{V951_GENOMES}')
WHERE replaces_eqc_id IS NOT NULL AND replaces_eqc_id != '';

-- CHANGE 1: Resolve empty fam_id on Tier-2 single-sequence genes via COALESCE(NULLIF(fam_id, ''), gene_uid)!
CREATE TEMP TABLE all_genes_canon AS
SELECT k.canon_gid AS genome_id, COALESCE(NULLIF(g.fam_id, ''), g.gene_uid) AS fam_id
FROM read_parquet('{ALL_V8_GENES}/*.parquet') g
INNER JOIN gkey_map k ON g.genome_id = k.match_id
WHERE g.genome_id NOT IN (SELECT genome_id FROM replaced_eqc)
UNION ALL
SELECT r.genome_id, r.entry_id AS fam_id
FROM read_parquet('{V951_RAKPR_GENES}') r
WHERE NOT r.is_antifam;

CREATE TEMP TABLE per_genome_gene_counts AS
SELECT genome_id, COUNT(*) AS matched_genes
FROM all_genes_canon
GROUP BY 1;

-- CHANGE 2: Report unjoinable genomes honestly (never "gene-less"!)
COPY (
    SELECT
        m.source_cohort,
        COUNT(*) AS n_meta_genomes,
        SUM(CASE WHEN pg.matched_genes > 0 THEN 1 ELSE 0 END) AS n_joined_genomes,
        SUM(CASE WHEN COALESCE(pg.matched_genes, 0) = 0 THEN 1 ELSE 0 END) AS n_unjoinable_genomes,
        SUM(CASE WHEN m.phylum_norm != '' THEN 1 ELSE 0 END) AS n_with_phylum,
        SUM(CASE WHEN m.domain = 'd__Archaea' THEN 1 ELSE 0 END) AS n_archaea
    FROM gmeta m
    LEFT JOIN per_genome_gene_counts pg ON m.genome_id = pg.genome_id
    GROUP BY 1 ORDER BY 1
) TO '{join_audit_tsv}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE gmeta_active AS
SELECT m.*
FROM gmeta m
INNER JOIN per_genome_gene_counts pg ON m.genome_id = pg.genome_id;

-- CHANGE 3: Split eligible-genome denominators strictly by (flag_name, source_cohort, in_exception_clade_list)!
CREATE TEMP TABLE rule_cohort_elig AS
WITH per_rule_genome AS (
    SELECT 'TAXON_FLAG_OFFICIAL_CYANOBACT_ONLY' AS flag_name, source_cohort, FALSE AS in_exception_clade_list, genome_id
    FROM gmeta_active
    WHERE domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Cyanobacteriota')
    UNION ALL
    SELECT 'TAXON_FLAG_OFFICIAL_BACT_PLANTS_ONLY' AS flag_name, source_cohort, FALSE AS in_exception_clade_list, genome_id
    FROM gmeta_active
    WHERE domain = 'd__Archaea'
    UNION ALL
    SELECT 'TAXON_FLAG_MONODERM_OM_LPS' AS flag_name, source_cohort,
           (class_gtdb IN ('c__Negativicutes', 'c__Limnochordia', 'c__Halanaerobiia')
            OR order_gtdb IN ('o__Halanaerobiales', 'o__Mycobacteriales')) AS in_exception_clade_list,
           genome_id
    FROM gmeta_active
    WHERE domain = 'd__Archaea' OR phylum_norm IN ('p__Bacillota_ALL', 'p__Actinomycetota', 'p__Mycoplasmatota')
    UNION ALL
    SELECT 'TAXON_FLAG_OXYGENIC_PHOTO' AS flag_name, source_cohort,
           (phylum_norm IN ('p__Chloroflexota', 'p__Bacteroidota', 'p__Pseudomonadota', 'p__Acidobacteriota', 'p__Gemmatimonadota')
            OR order_gtdb = 'o__Heliobacteriales') AS in_exception_clade_list,
           genome_id
    FROM gmeta_active
    WHERE domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Cyanobacteriota')
    UNION ALL
    SELECT 'TAXON_FLAG_SPORULATION' AS flag_name, source_cohort,
           (phylum_norm IN ('p__Actinomycetota', 'p__Myxococcota', 'p__Myxococcota_A', 'p__Cyanobacteriota')) AS in_exception_clade_list,
           genome_id
    FROM gmeta_active
    WHERE domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Bacillota_ALL')
    UNION ALL
    SELECT 'TAXON_FLAG_PEPTIDOGLYCAN_WALLESS' AS flag_name, source_cohort,
           (order_gtdb IN ('o__Methanobacteriales', 'o__Methanopyrales')) AS in_exception_clade_list,
           genome_id
    FROM gmeta_active
    WHERE domain = 'd__Archaea' OR phylum_norm = 'p__Mycoplasmatota' OR order_gtdb IN ('o__Mycoplasmatales', 'o__Acholeplasmatales')
),
cohort_totals AS (
    SELECT source_cohort, COUNT(*)::BIGINT AS n_total_genomes FROM gmeta_active GROUP BY 1
)
SELECT
    p.flag_name,
    p.source_cohort,
    p.in_exception_clade_list,
    ct.n_total_genomes,
    COUNT(*)::BIGINT AS n_eligible_genomes_in_stratum
FROM per_rule_genome p
INNER JOIN cohort_totals ct USING (source_cohort)
GROUP BY 1, 2, 3, 4;

CREATE TEMP TABLE rule_fam_set AS
SELECT DISTINCT fam_id FROM fam_flag_max;

CREATE TEMP TABLE genome_fam_counts AS
SELECT genome_id, fam_id, COUNT(*)::BIGINT AS n_genes
FROM all_genes_canon
WHERE fam_id IN (SELECT fam_id FROM rule_fam_set)
GROUP BY 1, 2;

-- CHANGE 1 AUDIT: Verify every one of the 4 prediction tables links to >0 genes!
COPY (
    SELECT
        t.pred_table,
        COUNT(DISTINCT t.fam_id)::BIGINT AS n_rule_entries_in_pred_table,
        COUNT(DISTINCT gf.fam_id)::BIGINT AS n_rule_entries_linked_to_genes,
        COALESCE(SUM(gf.n_genes), 0)::BIGINT AS n_linked_genes
    FROM (SELECT DISTINCT pred_table, fam_id FROM fam_flag_max) t
    LEFT JOIN genome_fam_counts gf ON t.fam_id = gf.fam_id
    GROUP BY 1 ORDER BY 1
) TO '{table_link_tsv}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE fam_total_sizes AS
SELECT
    gf.fam_id,
    SUM(gf.n_genes)::BIGINT AS n_total_genes_in_fam,
    COUNT(DISTINCT gf.genome_id)::BIGINT AS n_total_genomes_in_fam
FROM genome_fam_counts gf
GROUP BY 1;

CREATE TEMP TABLE flagged_instances AS
SELECT
    gf.genome_id,
    gf.fam_id,
    gf.n_genes,
    ff.flag_name,
    ff.pred_table,
    ff.top_go_id,
    ff.max_p,
    ff.has_ia2_ge50_term,
    gm.source_cohort,
    gm.source_db,
    gm.cont_bin,
    gm.domain,
    gm.phylum_raw AS phylum,
    gm.phylum_norm,
    gm.class_gtdb,
    gm.order_gtdb,
    COALESCE(NULLIF(gm.species_gtdb, ''), gm.genome_id) AS lineage_key,
    CASE
        WHEN ff.flag_name = 'TAXON_FLAG_MONODERM_OM_LPS' AND (
            gm.class_gtdb IN ('c__Negativicutes', 'c__Limnochordia', 'c__Halanaerobiia')
            OR gm.order_gtdb IN ('o__Halanaerobiales', 'o__Mycobacteriales')
        ) THEN TRUE
        WHEN ff.flag_name = 'TAXON_FLAG_OXYGENIC_PHOTO' AND (
            gm.phylum_norm IN ('p__Chloroflexota', 'p__Bacteroidota', 'p__Pseudomonadota', 'p__Acidobacteriota', 'p__Gemmatimonadota')
            OR gm.order_gtdb = 'o__Heliobacteriales'
        ) THEN TRUE
        WHEN ff.flag_name = 'TAXON_FLAG_SPORULATION' AND (
            gm.phylum_norm IN ('p__Actinomycetota', 'p__Myxococcota', 'p__Myxococcota_A', 'p__Cyanobacteriota')
        ) THEN TRUE
        WHEN ff.flag_name = 'TAXON_FLAG_PEPTIDOGLYCAN_WALLESS' AND (
            gm.order_gtdb IN ('o__Methanobacteriales', 'o__Methanopyrales')
        ) THEN TRUE
        ELSE FALSE
    END AS in_exception_clade_list
FROM genome_fam_counts gf
INNER JOIN fam_flag_max ff ON gf.fam_id = ff.fam_id
INNER JOIN gmeta_active gm ON gf.genome_id = gm.genome_id
WHERE
    (ff.flag_name = 'TAXON_FLAG_OFFICIAL_CYANOBACT_ONLY'
        AND (gm.domain = 'd__Archaea' OR (gm.phylum_norm != '' AND gm.phylum_norm != 'p__Cyanobacteriota')))
 OR (ff.flag_name = 'TAXON_FLAG_OFFICIAL_BACT_PLANTS_ONLY'
        AND gm.domain = 'd__Archaea')
 OR (ff.flag_name = 'TAXON_FLAG_MONODERM_OM_LPS'
        AND (gm.domain = 'd__Archaea'
             OR gm.phylum_norm IN ('p__Bacillota_ALL', 'p__Actinomycetota', 'p__Mycoplasmatota')))
 OR (ff.flag_name = 'TAXON_FLAG_OXYGENIC_PHOTO'
        AND (gm.domain = 'd__Archaea' OR (gm.phylum_norm != '' AND gm.phylum_norm != 'p__Cyanobacteriota')))
 OR (ff.flag_name = 'TAXON_FLAG_SPORULATION'
        AND (gm.domain = 'd__Archaea' OR (gm.phylum_norm != '' AND gm.phylum_norm != 'p__Bacillota_ALL')))
 OR (ff.flag_name = 'TAXON_FLAG_PEPTIDOGLYCAN_WALLESS'
        AND (gm.domain = 'd__Archaea'
             OR gm.phylum_norm = 'p__Mycoplasmatota'
             OR gm.order_gtdb IN ('o__Mycoplasmatales', 'o__Acholeplasmatales')));

COPY (
    SELECT
        COALESCE(b.part, 'published') AS p2_status,
        COUNT(DISTINCT f.fam_id) AS n_distinct_fams,
        COUNT(DISTINCT (f.fam_id || '|' || f.flag_name)) AS n_fam_flag_rows,
        SUM(f.n_genes)::BIGINT AS n_flagged_genes
    FROM flagged_instances f
    LEFT JOIN p2_ban b ON f.fam_id = b.fam_id
    GROUP BY 1 ORDER BY 1
) TO '{excl_audit_tsv}' (HEADER true, DELIMITER '\t');

-- 1. Primary stratified summary table with split exception-stratum denominators & ge70_testable / ge90_testable!
COPY (
    SELECT
        f.flag_name,
        f.source_cohort,
        f.in_exception_clade_list,
        e.n_total_genomes,
        e.n_eligible_genomes_in_stratum,
        SUM(f.n_genes)::BIGINT AS n_flagged_genes_ge50,
        COUNT(DISTINCT f.genome_id)::BIGINT AS n_flagged_genomes_ge50,
        ROUND(1000.0 * COUNT(DISTINCT f.genome_id)::DOUBLE / NULLIF(e.n_eligible_genomes_in_stratum, 0), 3) AS flagged_genomes_per_1k_eligible_ge50,
        COUNT(DISTINCT f.fam_id)::BIGINT AS n_flagged_fams_ge50,
        SUM(CASE WHEN f.has_ia2_ge50_term THEN f.n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ia2_ge50,
        rr.ge70_testable,
        SUM(CASE WHEN f.max_p >= 0.70 THEN f.n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ge70,
        COUNT(DISTINCT CASE WHEN f.max_p >= 0.70 THEN f.genome_id END)::BIGINT AS n_flagged_genomes_ge70,
        CASE WHEN rr.ge70_testable THEN ROUND(1000.0 * COUNT(DISTINCT CASE WHEN f.max_p >= 0.70 THEN f.genome_id END)::DOUBLE / NULLIF(e.n_eligible_genomes_in_stratum, 0), 3) ELSE NULL END AS flagged_genomes_per_1k_eligible_ge70,
        rr.ge90_testable,
        SUM(CASE WHEN f.max_p >= 0.90 THEN f.n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ge90,
        COUNT(DISTINCT CASE WHEN f.max_p >= 0.90 THEN f.genome_id END)::BIGINT AS n_flagged_genomes_ge90
    FROM flagged_instances f
    INNER JOIN rule_cohort_elig e
      ON f.flag_name = e.flag_name
     AND f.source_cohort = e.source_cohort
     AND f.in_exception_clade_list = e.in_exception_clade_list
    INNER JOIN rule_reach rr ON f.flag_name = rr.flag_name
    GROUP BY 1, 2, 3, 4, 5, rr.ge70_testable, rr.ge90_testable
    ORDER BY 1, 2, 3
) TO '{sum_tsv}' (HEADER true, DELIMITER '\t');

-- 2. Factual contamination-bin breakdown
COPY (
    SELECT
        flag_name,
        source_cohort,
        in_exception_clade_list,
        cont_bin,
        SUM(n_genes)::BIGINT AS n_flagged_genes_ge50,
        COUNT(DISTINCT genome_id)::BIGINT AS n_flagged_genomes_ge50,
        SUM(CASE WHEN max_p >= 0.70 THEN n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ge70,
        COUNT(DISTINCT CASE WHEN max_p >= 0.70 THEN genome_id END)::BIGINT AS n_flagged_genomes_ge70
    FROM flagged_instances
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{cont_tsv}' (HEADER true, DELIMITER '\t');

-- 3. Top flagged (flag_name, in_exception_clade_list, phylum, top_go_id) combinations (excl. sealed/decoy)
COPY (
    SELECT
        f.flag_name,
        f.in_exception_clade_list,
        f.phylum,
        f.top_go_id,
        SUM(f.n_genes)::BIGINT AS n_flagged_genes_ge50,
        COUNT(DISTINCT f.genome_id)::BIGINT AS n_flagged_genomes_ge50,
        COUNT(DISTINCT f.fam_id)::BIGINT AS n_flagged_fams_ge50
    FROM flagged_instances f
    LEFT JOIN p2_ban b ON f.fam_id = b.fam_id
    WHERE b.fam_id IS NULL
    GROUP BY 1, 2, 3, 4
    QUALIFY ROW_NUMBER() OVER (PARTITION BY f.flag_name ORDER BY SUM(f.n_genes) DESC) <= 15
    ORDER BY f.flag_name, n_flagged_genes_ge50 DESC
) TO '{top_tsv}' (HEADER true, DELIMITER '\t');

-- 4. Per-family/entry diagnostic flags parquet (incl. Tier-2 singletons; excl. Pilot-2 sealed & decoy)
COPY (
    SELECT
        f.fam_id,
        'TAXON_PHYSIOLOGY_FLAG' AS assertion_type,
        f.flag_name AS statement,
        MAX(f.max_p)::DOUBLE AS score,
        'TAXON_2.0_READONLY_AUDIT_V951' AS evidence_source,
        COUNT(DISTINCT f.lineage_key)::BIGINT AS n_lineages,
        f.flag_name,
        arg_max(f.pred_table, f.max_p) AS pred_table,
        arg_max(f.top_go_id, f.max_p) AS top_go_id,
        MAX(f.max_p)::DOUBLE AS max_p,
        SUM(f.n_genes)::BIGINT AS n_flagged_genes,
        ts.n_total_genes_in_fam,
        ROUND(SUM(f.n_genes)::DOUBLE / NULLIF(ts.n_total_genes_in_fam, 0), 4) AS frac_genes_flagged,
        COUNT(DISTINCT f.genome_id)::BIGINT AS n_flagged_genomes,
        ts.n_total_genomes_in_fam,
        ROUND(SUM(CASE WHEN f.in_exception_clade_list THEN f.n_genes ELSE 0 END)::DOUBLE / NULLIF(SUM(f.n_genes), 0), 4) AS frac_in_exception_clade_list
    FROM flagged_instances f
    INNER JOIN fam_total_sizes ts ON f.fam_id = ts.fam_id
    LEFT JOIN p2_ban b ON f.fam_id = b.fam_id
    WHERE b.fam_id IS NULL
    GROUP BY f.fam_id, f.flag_name, ts.n_total_genes_in_fam, ts.n_total_genomes_in_fam
    ORDER BY f.flag_name, n_flagged_genes DESC, f.fam_id
) TO '{fam_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
    sql_path = TMP_DIR / "pilot3_taxon_audit_r2final.sql"
    sql_path.write_text(sql)
    with open(sql_path, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)
    print(f"  [duckdb] Completed Pilot 3 r2-final audit in {time.time()-t0:.1f}s", flush=True)

    # HARD ASSERTIONS:
    # 1. All 4 prediction tables must link to >0 genes!
    link_rows = list(csv.DictReader(open(table_link_tsv), delimiter="\t"))
    found_tables = {r["pred_table"]: int(r["n_linked_genes"]) for r in link_rows}
    for req_t in ("V95_CORE_GO", "V95_T1_GO", "V95_T2_GO", "V951_RK_GO"):
        assert found_tables.get(req_t, 0) > 0, f"FAIL: prediction table {req_t} linked to 0 genes! {found_tables}"

    # 2. Only the 1 known malformed SPIRE genome (spire_v1_095_000684198) is unjoinable
    join_rows = list(csv.DictReader(open(join_audit_tsv), delimiter="\t"))
    tot_unjoin = sum(int(r["n_unjoinable_genomes"]) for r in join_rows)
    assert tot_unjoin <= 1, f"FAIL: expected <=1 unjoinable genome, got {tot_unjoin}: {join_rows}"

    # 3. Verify ZERO Pilot-2 sealed/decoy families leaked into fam_pq
    ver_tsv = TMP_DIR / "verify_fam_pq.tsv"
    sql_ver = f"""
COPY (
    SELECT
        COUNT(*) AS n_rows,
        COUNT(DISTINCT fam_id) AS n_distinct_fams,
        SUM(CASE WHEN fam_id IN (SELECT fam_id FROM read_csv('{P2_TARGETS}', delim='\t', header=true) WHERE part IN ('sealed','decoy')) THEN 1 ELSE 0 END) AS n_leaked_p2_ban,
        SUM(CASE WHEN n_flagged_genes < n_total_genes_in_fam THEN 1 ELSE 0 END) AS n_rows_with_unflagged_members,
        ROUND(MEDIAN(frac_genes_flagged), 4) AS median_frac_genes_flagged
    FROM read_parquet('{fam_pq}')
) TO '{ver_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql_ver.encode(), check=True)
    ver_row = list(csv.DictReader(open(ver_tsv), delimiter="\t"))[0]
    assert int(ver_row["n_leaked_p2_ban"]) == 0, f"FAIL: leaked Pilot-2 sealed/decoy rows: {ver_row}"

    return {
        "genome_join_audit": join_rows,
        "unjoinable_genome_note": "1 SPIRE metadata row (spire_v1_095_000684198, alt_id='spire_mag_03023137specI_v4_00000') cannot be joined because its 5,875 genes appear in all_v8_genes under two broken halves ('spire_mag_03023137' and 'specI_v4_00000'); it is NOT gene-less.",
        "pred_table_linkage_audit": link_rows,
        "rule_v951_reachability": list(csv.DictReader(open(rule_reach_tsv), delimiter="\t")),
        "p2_sealed_decoy_exclusion": list(csv.DictReader(open(excl_audit_tsv), delimiter="\t")),
        "family_table_verification": ver_row,
    }


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)

    rule_terms, reach_terms = build_flag_go_sets()
    extra = run_duckdb_audit()

    print("=== [3/3] Finalizing audit JSON & cleaning intermediates ===", flush=True)
    out_files = [
        OUT_DIR / "v96_taxon_flag_rules_go_terms.tsv",
        OUT_DIR / "v96_pilot3_taxon_flag_summary.tsv",
        OUT_DIR / "v96_pilot3_taxon_flag_by_contamination.tsv",
        OUT_DIR / "v96_pilot3_taxon_flag_top_go_terms.tsv",
        OUT_DIR / "v96_pilot3_taxon_flag_families.parquet",
    ]
    audit = {
        "stage": "A3_pilot3_taxon_flags_r2_final",
        "mode": "READ_ONLY_NON_DESTRUCTIVE_DIAGNOSTIC_FLAGS",
        "never_used_as_input_to_pilot1_or_pilot2": True,
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "active_rule_go_term_counts": {k: len(v) for k, v in rule_terms.items()},
        "reach_only_rule_go_term_counts": {k: len(v) for k, v in reach_terms.items()},
        **extra,
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in out_files
        },
    }
    (OUT_DIR / "v96_pilot3_taxon_flags_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
