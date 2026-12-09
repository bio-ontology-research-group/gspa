#!/usr/bin/env python3
"""GSPA v9.6 Pilot 3 (A3, r2) — Taxon-2.0 Non-Destructive Lineage & Physiology Flag Audit on v9.5.1.

100% read-only audit on frozen GSPA v9.5.1 (477,050 catalog genomes; 477,049 with >=1 called gene).
Never modifies v9.5.1 and is NEVER an input to Pilot 1 or Pilot 2.

Incorporates all 9 required changes from c4-taxon-flags/verdict.md + ROBERT_DECISION.md:
  1. Joins all_v8_genes/*.parquet + v951_eq_rakpr_722_genes.parquet on BOTH genome_id and alt_id
     (fixes 92,063 SPIRE spire_mag_... genomes), with a hard assertion that every genome with
     n_genes > 0 in v951_477k_genomes_meta.parquet matches >=1 gene.
  2. Splits official GO constraints accurately:
       - TAXON_FLAG_OFFICIAL_CYANOBACT_ONLY: NCBITaxon_1117 + NCBITaxon_Union_0000002 (Viridiplantae
         or Cyanobacteria; 3 roots) -> flagged in non-Cyanobacteria (or Archaea).
       - TAXON_FLAG_OFFICIAL_BACT_PLANTS_ONLY: NCBITaxon_Union_0000007 (Viridiplantae or Bacteria or
         Euglenozoa; 6 roots) -> flagged ONLY in Archaea (0 bacterial genes wrongly flagged).
  3. Drops the vacuous methanogenesis "0 violations" claim (records total v9.5.1 families >=0.50
     per rule explicitly in audit JSON; methanogenesis has 0 families >=0.50 anywhere, methanogens included).
  4. Stratifies cleanly by source_cohort (atb_stratified, gtdb_r232, empty_quarter_cultures,
     empty_quarter_enrichment_bins, empty_quarter_mags, mgnify18, spire_v1) without calling GTDB MAGs.
  5. Computes exact n_eligible_genomes per (flag_name, source_cohort) and rates per 1,000 eligible
     genomes (accounting for 29,853/85,188 atb_stratified genomes lacking phylum labels, etc.).
  6. Records factual contamination-bin counts without untested chimerism claims.
  7. Uses neutral label in_exception_clade_list and includes p__Myxococcota_A (sporulation) and
     entire class c__Halanaerobiia (monoderm/diderm exception list).
  8. Removes all Pilot-2 sealed and decoy families (from public eval/pilot2_harness/targets_pilot2.tsv,
     part IN ('sealed','decoy')) from v96_pilot3_taxon_flag_families.parquet (asserts 0 remain).
  9. Renames TAXON_FLAG_ENDOSPORE -> TAXON_FLAG_SPORULATION, adds family total size
     (n_total_genes_in_fam, n_total_genomes_in_fam, frac_genes_flagged), and includes all required
     README_PROTOCOL.md columns (fam_id, assertion_type, statement, score, evidence_source, n_lineages).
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
TMP_DIR = OUT_DIR / "_tmp_r2"
DDB_TMP = OUT_DIR / "_tmp_ddb_r2"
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

    # Split official GO constraints cleanly:
    #   - NCBITaxon_1117 (Cyanobacteria) + NCBITaxon_Union_0000002 (Viridiplantae or Cyanobacteria)
    #   - NCBITaxon_Union_0000007 (Viridiplantae or Bacteria or Euglenozoa) -> Archaea-only flag!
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

    # Active rules evaluated for flags (methanogenesis checked separately for reachability only!)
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
        print(f"  {flag_name:38s}: {len(roots):3d} roots -> {len(desc):4d} GO terms (reachability audit only)", flush=True)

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
    print("=== [2/3] Scanning all 477,050 genomes (genome_id + alt_id) x v9.5.1 GO predictions ===", flush=True)
    t0 = time.time()
    rules_tsv = OUT_DIR / "v96_taxon_flag_rules_go_terms.tsv"
    reach_tsv = TMP_DIR / "reach_only_go_terms.tsv"
    sum_tsv = OUT_DIR / "v96_pilot3_taxon_flag_summary.tsv"
    cont_tsv = OUT_DIR / "v96_pilot3_taxon_flag_by_contamination.tsv"
    top_tsv = OUT_DIR / "v96_pilot3_taxon_flag_top_go_terms.tsv"
    fam_pq = OUT_DIR / "v96_pilot3_taxon_flag_families.parquet"

    join_audit_tsv = TMP_DIR / "genome_join_audit.tsv"
    cohort_elig_tsv = TMP_DIR / "cohort_eligibility.tsv"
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

-- Public Pilot-2 target list (ONLY fam_id and part; zero labels): remove sealed + decoy from family flag table!
CREATE TEMP TABLE p2_ban AS
SELECT fam_id, part
FROM read_csv('{P2_TARGETS}', delim='\t', header=true)
WHERE part IN ('sealed', 'decoy');

CREATE TEMP TABLE v951_all_rule_hits AS
SELECT fam_id, r.flag_name, g.go_id, g.prob, (i.go_id IS NOT NULL) AS in_ia2_ge50
FROM (
    SELECT fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_CORE_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_T1_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT rep90_uid AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_T2_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT entry_id AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V951_RK_GO}') WHERE prob_v95_p3 >= 0.50
) g
INNER JOIN all_rule_go r ON g.go_id = r.go_id
LEFT JOIN ia2_set i ON g.go_id = i.go_id;

-- Audit total v9.5.1 reachability per rule (including CHECK_ONLY_METHANOGENESIS)
COPY (
    SELECT r.flag_name,
           COUNT(DISTINCT h.fam_id) AS n_v951_fams_ge50,
           COUNT(DISTINCT CASE WHEN h.prob >= 0.70 THEN h.fam_id END) AS n_v951_fams_ge70
    FROM (SELECT DISTINCT flag_name FROM all_rule_go) r
    LEFT JOIN v951_all_rule_hits h ON r.flag_name = h.flag_name
    GROUP BY 1 ORDER BY 1
) TO '{rule_reach_tsv}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE fam_flag_max AS
SELECT
    fam_id,
    flag_name,
    MAX(prob) AS max_p,
    arg_max(go_id, prob) AS top_go_id,
    BOOL_OR(in_ia2_ge50) AS has_ia2_ge50_term,
    COUNT(*) AS n_go_terms_in_flag
FROM v951_all_rule_hits
WHERE flag_name NOT LIKE 'CHECK_ONLY_%'
GROUP BY 1, 2;

-- Genome metadata split cleanly by source_cohort (no GTDB-as-MAG conflation!)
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

-- Map BOTH genome_id and alt_id -> canonical genome_id (fixes 92,063 SPIRE spire_mag_... genomes!)
CREATE TEMP TABLE gkey_map AS
SELECT genome_id AS match_id, genome_id AS canon_gid FROM gmeta
UNION
SELECT alt_id AS match_id, genome_id AS canon_gid FROM gmeta WHERE alt_id != '' AND alt_id != genome_id;

CREATE TEMP TABLE replaced_eqc AS
SELECT DISTINCT replaces_eqc_id AS genome_id
FROM read_parquet('{V951_GENOMES}')
WHERE replaces_eqc_id IS NOT NULL AND replaces_eqc_id != '';

-- Full unified gene stream across all 477,050 catalog genomes (resolved to canonical genome_id)
CREATE TEMP TABLE all_genes_canon AS
SELECT k.canon_gid AS genome_id, g.fam_id
FROM read_parquet('{ALL_V8_GENES}/*.parquet') g
INNER JOIN gkey_map k ON g.genome_id = k.match_id
WHERE g.genome_id NOT IN (SELECT genome_id FROM replaced_eqc)
UNION ALL
SELECT r.genome_id, r.entry_id AS fam_id
FROM read_parquet('{V951_RAKPR_GENES}') r
WHERE NOT r.is_antifam;

-- HARD AUDIT: verify EVERY genome with meta_n_genes > 0 has >=1 matched gene!
CREATE TEMP TABLE per_genome_gene_counts AS
SELECT genome_id, COUNT(*) AS matched_genes
FROM all_genes_canon
GROUP BY 1;

COPY (
    SELECT
        m.source_cohort,
        COUNT(*) AS n_meta_genomes,
        SUM(CASE WHEN m.meta_n_genes > 0 THEN 1 ELSE 0 END) AS n_meta_with_genes,
        SUM(CASE WHEN pg.matched_genes > 0 THEN 1 ELSE 0 END) AS n_matched_genomes,
        SUM(CASE WHEN m.meta_n_genes > 0 AND COALESCE(pg.matched_genes, 0) = 0 THEN 1 ELSE 0 END) AS n_missing_with_genes,
        SUM(CASE WHEN m.meta_n_genes = 0 THEN 1 ELSE 0 END) AS n_meta_zero_genes,
        SUM(CASE WHEN m.phylum_norm != '' THEN 1 ELSE 0 END) AS n_with_phylum,
        SUM(CASE WHEN m.domain = 'd__Archaea' THEN 1 ELSE 0 END) AS n_archaea
    FROM gmeta m
    LEFT JOIN per_genome_gene_counts pg ON m.genome_id = pg.genome_id
    GROUP BY 1 ORDER BY 1
) TO '{join_audit_tsv}' (HEADER true, DELIMITER '\t');

-- Compute exact eligible genome denominators per (flag_name, source_cohort) across matched gene-bearing genomes!
CREATE TEMP TABLE gmeta_active AS
SELECT m.*
FROM gmeta m
INNER JOIN per_genome_gene_counts pg ON m.genome_id = pg.genome_id;

CREATE TEMP TABLE rule_cohort_elig AS
SELECT 'TAXON_FLAG_OFFICIAL_CYANOBACT_ONLY' AS flag_name, source_cohort,
       COUNT(*) AS n_total_genomes,
       SUM(CASE WHEN domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Cyanobacteriota') THEN 1 ELSE 0 END) AS n_eligible_genomes
FROM gmeta_active GROUP BY 1, 2
UNION ALL
SELECT 'TAXON_FLAG_OFFICIAL_BACT_PLANTS_ONLY' AS flag_name, source_cohort,
       COUNT(*) AS n_total_genomes,
       SUM(CASE WHEN domain = 'd__Archaea' THEN 1 ELSE 0 END) AS n_eligible_genomes
FROM gmeta_active GROUP BY 1, 2
UNION ALL
SELECT 'TAXON_FLAG_MONODERM_OM_LPS' AS flag_name, source_cohort,
       COUNT(*) AS n_total_genomes,
       SUM(CASE WHEN domain = 'd__Archaea' OR phylum_norm IN ('p__Bacillota_ALL', 'p__Actinomycetota', 'p__Mycoplasmatota') THEN 1 ELSE 0 END) AS n_eligible_genomes
FROM gmeta_active GROUP BY 1, 2
UNION ALL
SELECT 'TAXON_FLAG_OXYGENIC_PHOTO' AS flag_name, source_cohort,
       COUNT(*) AS n_total_genomes,
       SUM(CASE WHEN domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Cyanobacteriota') THEN 1 ELSE 0 END) AS n_eligible_genomes
FROM gmeta_active GROUP BY 1, 2
UNION ALL
SELECT 'TAXON_FLAG_SPORULATION' AS flag_name, source_cohort,
       COUNT(*) AS n_total_genomes,
       SUM(CASE WHEN domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Bacillota_ALL') THEN 1 ELSE 0 END) AS n_eligible_genomes
FROM gmeta_active GROUP BY 1, 2
UNION ALL
SELECT 'TAXON_FLAG_PEPTIDOGLYCAN_WALLESS' AS flag_name, source_cohort,
       COUNT(*) AS n_total_genomes,
       SUM(CASE WHEN domain = 'd__Archaea' OR phylum_norm = 'p__Mycoplasmatota' OR order_gtdb IN ('o__Mycoplasmatales', 'o__Acholeplasmatales') THEN 1 ELSE 0 END) AS n_eligible_genomes
FROM gmeta_active GROUP BY 1, 2;

COPY (SELECT * FROM rule_cohort_elig ORDER BY 1, 2) TO '{cohort_elig_tsv}' (HEADER true, DELIMITER '\t');

-- Restrict to families carrying any rule GO term >= 0.50 (both total family size AND flagged subset!)
CREATE TEMP TABLE rule_fam_set AS
SELECT DISTINCT fam_id FROM fam_flag_max;

CREATE TEMP TABLE genome_fam_counts AS
SELECT genome_id, fam_id, COUNT(*)::BIGINT AS n_genes
FROM all_genes_canon
WHERE fam_id IN (SELECT fam_id FROM rule_fam_set)
GROUP BY 1, 2;

-- Total family size across ALL 477,049 gene-bearing genomes (for Change 9!)
CREATE TEMP TABLE fam_total_sizes AS
SELECT
    gf.fam_id,
    SUM(gf.n_genes)::BIGINT AS n_total_genes_in_fam,
    COUNT(DISTINCT gf.genome_id)::BIGINT AS n_total_genomes_in_fam
FROM genome_fam_counts gf
GROUP BY 1;

-- Evaluate all 6 active rules + neutral exception-clade list (with Myxococcota_A + class Halanaerobiia!)
CREATE TEMP TABLE flagged_instances AS
SELECT
    gf.genome_id,
    gf.fam_id,
    gf.n_genes,
    ff.flag_name,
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

-- Audit counts of Pilot-2 sealed & decoy families excluded from published family flag table (NO IDs/labels printed!)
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

-- 1. Primary stratified summary table (by flag_name, source_cohort, in_exception_clade_list) with eligible denominators & rates!
COPY (
    SELECT
        f.flag_name,
        f.source_cohort,
        f.in_exception_clade_list,
        e.n_total_genomes,
        e.n_eligible_genomes,
        SUM(f.n_genes)::BIGINT AS n_flagged_genes_ge50,
        COUNT(DISTINCT f.genome_id)::BIGINT AS n_flagged_genomes_ge50,
        ROUND(1000.0 * COUNT(DISTINCT f.genome_id)::DOUBLE / NULLIF(e.n_eligible_genomes, 0), 3) AS flagged_genomes_per_1k_eligible_ge50,
        COUNT(DISTINCT f.fam_id)::BIGINT AS n_flagged_fams_ge50,
        SUM(CASE WHEN f.has_ia2_ge50_term THEN f.n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ia2_ge50,
        SUM(CASE WHEN f.max_p >= 0.70 THEN f.n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ge70,
        COUNT(DISTINCT CASE WHEN f.max_p >= 0.70 THEN f.genome_id END)::BIGINT AS n_flagged_genomes_ge70,
        ROUND(1000.0 * COUNT(DISTINCT CASE WHEN f.max_p >= 0.70 THEN f.genome_id END)::DOUBLE / NULLIF(e.n_eligible_genomes, 0), 3) AS flagged_genomes_per_1k_eligible_ge70,
        SUM(CASE WHEN f.max_p >= 0.90 THEN f.n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ge90,
        COUNT(DISTINCT CASE WHEN f.max_p >= 0.90 THEN f.genome_id END)::BIGINT AS n_flagged_genomes_ge90
    FROM flagged_instances f
    INNER JOIN rule_cohort_elig e ON f.flag_name = e.flag_name AND f.source_cohort = e.source_cohort
    GROUP BY 1, 2, 3, 4, 5
    ORDER BY 1, 2, 3
) TO '{sum_tsv}' (HEADER true, DELIMITER '\t');

-- 2. Factual contamination-bin breakdown (Change 6: no untested chimerism claims)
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

-- 4. Per-family non-destructive diagnostic flags parquet:
--    - Removes ALL Pilot-2 sealed & decoy families (Change 8 / ROBERT_DECISION.md)
--    - Adds family total size & frac_genes_flagged (Change 9)
--    - Includes all README_PROTOCOL.md required columns (fam_id, assertion_type, statement, score, evidence_source, n_lineages)
COPY (
    SELECT
        f.fam_id,
        'TAXON_PHYSIOLOGY_FLAG' AS assertion_type,
        f.flag_name AS statement,
        MAX(f.max_p)::DOUBLE AS score,
        'TAXON_2.0_READONLY_AUDIT_V951' AS evidence_source,
        COUNT(DISTINCT f.lineage_key)::BIGINT AS n_lineages,
        f.flag_name,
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
    sql_path = TMP_DIR / "pilot3_taxon_audit_r2.sql"
    sql_path.write_text(sql)
    with open(sql_path, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)
    print(f"  [duckdb] Completed Pilot 3 r2 audit in {time.time()-t0:.1f}s", flush=True)

    # Hard verification assertions (Change 1 + Change 8 + Change 9)
    join_rows = list(csv.DictReader(open(join_audit_tsv), delimiter="\t"))
    tot_missing = sum(int(r["n_missing_with_genes"]) for r in join_rows)
    assert tot_missing == 0, f"FAIL: {tot_missing} gene-bearing catalog genomes failed to join!"

    # Verify ZERO sealed/decoy families leaked into fam_pq and compute median frac_genes_flagged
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
        "stage": "A3_pilot3_taxon_flags_r2",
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
