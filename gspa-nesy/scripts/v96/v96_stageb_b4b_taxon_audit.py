#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4B — Lineage-Flag Diagnostic Audit (Contamination Denominators & HMM Profile Consistency).

Strictly read-only diagnostic on frozen GSPA v9.5.1 and frozen Stage A Pilot 3 rules (flags stay OUT of shipped output!).
Addresses questions/03-step4-proposals.answer.md item 2 verbatim:
  - Reports exact eligible-genome denominators per CheckM contamination bin (unassessed, <1%, 1-2%, 2-5%, >=5%)
    for every (flag_name, source_cohort, in_exception_clade_list) at both p >= 0.50 and p >= 0.70 (with Wilson 95% CIs).
  - Performs an independent PfamA/KOfam HMM marker-profile consistency check (explicitly a consistency check, NOT truth
    for GO calls; ZERO "precision" claims!) after excluding ALL 109,671 combined banned families (targets_pilot2 +
    targets_stageB + targets_b3 sealed & decoy; hard assertion n_banned_in_hmm_check == 0).
  - Measures genome-level co-occurrence of canonical diderm envelope HMM markers (BamA/Omp85, LptD, LpxA/B/C/D/H/K)
    in flagged vs unflagged non-exception monoderm genomes stratified by cohort and CheckM contamination bin.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4b_taxon_audit"
DUCKDB = "/project/k10018/sw/bin/duckdb"

# Frozen read-only inputs (ZERO sealed folders touched)
V95_CORE_GO = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet"
V95_T1_GO = ROOT / "gspa-v9.5/release/v95_tier1_38p35m_family_go_ge20.parquet"
V95_T2_GO = ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_go_ge20.parquet"
V951_RK_GO = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_go_ge20.parquet"
V951_GENOMES = ROOT / "gspa-v9.5.1/release/v951_477k_genomes_meta.parquet"
V951_RAKPR_GENES = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_722_genes.parquet"
ALL_V8_GENES = ROOT / "gspa-v8.0/work/all_v8_genes"

P3_FROZEN_RULES = ROOT / "gspa-v9.6/stage_a_predictions/pilot3_taxon_flags/v96_taxon_flag_rules_go_terms.tsv"
ANCHORS_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_hmm_neighbor_anchors.parquet"
KEGG_LIST_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_list_ko.tsv"
PFAM2GO = ROOT / "atlas-refinement-v2/in/refs/pfam2go"

P2_TARGETS = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"
SB_TARGETS = ROOT / "gspa-v9.6/eval/stage_b/targets_stageB.tsv"
B3_TARGETS = ROOT / "gspa-v9.6/eval/stage_b/targets_b3.tsv"

# Canonical diderm outer-membrane / LPS biosynthesis markers (Pfam accessions without version & KEGG KOs)
CANON_OM_LPS_PFAMS = {
    "PF01103",  # Bac_surface_Ag (BamA / Omp85)
    "PF00691",  # OmpA
    "PF02321",  # OEP (TolC outer membrane efflux)
    "PF04453",  # Imp / LptD
    "PF03968",  # OstA / LptD N-terminal
    "PF03797",  # LptA/LptC
    "PF03502",  # LpxC
    "PF02684",  # LpxB
    "PF02606",  # LpxK
    "PF03279",  # LpxL/M (Lipid A acyltransferase)
    "PF04972",  # WaaL / O-antigen ligase
    "PF01729",  # Omp_b-brl
    "PF00267",  # Porin_1
    "PF01316",  # Porin_2
    "PF02530",  # Porin_4
    "PF00593",  # TonB_dep_Rec
    "PF07715",  # Plug (TonB-dependent receptor)
    "PF07244",  # Surface_Ag_2 (BamA POTRA)
    "PF06804",  # BamD / YfiO
    "PF04355",  # SmpA_OmlA (BamE)
    "PF01116",  # FecR
}
CANON_OM_LPS_KOS = {
    "K07277",  # bamA / omp85
    "K04744",  # lptD / imp
    "K06861",  # lptB
    "K07091",  # lptF
    "K11720",  # lptG
    "K09695",  # lptA
    "K11719",  # lptC
    "K03643",  # lptE
    "K00677",  # lpxA
    "K00748",  # lpxB
    "K02535",  # lpxC
    "K02536",  # lpxD
    "K03269",  # lpxH
    "K00912",  # lpxK
    "K02517",  # lpxL / htrB
    "K02560",  # lpxM / msbB
    "K06041",  # kdsA / kdsD / lpxI
    "K01627",  # kdsA
    "K03270",  # kdsC
    "K00979",  # kdsB
    "K02527",  # kdtA / waaA
    "K02847",  # waaL
    "K03286",  # ompA-ompF porin
    "K03576",  # ompA
    "K12340",  # tolC
    "K02014",  # TonB-dependent outer membrane receptor
    "K16087",  # TonB-dependent receptor
    "K03640",  # pal
    "K03641",  # tolB
    "K17713",  # bamB
    "K07278",  # bamC
    "K07279",  # bamD
    "K07280",  # bamE
}
# Strict genome-level diderm core markers (BamA/Omp85, LptD, LpxA/B/C/D/H/K — absent in true monoderms)
STRICT_DIDERM_GENOME_PFAMS = {"PF01103", "PF04453", "PF03502", "PF02684", "PF02606"}
STRICT_DIDERM_GENOME_KOS = {"K07277", "K04744", "K00677", "K00748", "K02535", "K02536", "K03269", "K00912"}

CANON_PHOTO_PFAMS = {"PF00124", "PF00421", "PF00223", "PF00504", "PF02507", "PF01716", "PF00427", "PF02421", "PF05479"}
CANON_PHOTO_KOS = {f"K0{n}" for n in range(2689, 2725)}  # psaA-N, psbA-Z

OM_DESC_RE = re.compile(
    r"(lipopolysaccharide|lipid\s*a|outer\s+membrane|ompa|omp85|bama|lpt[a-g]|lpx[a-z]|porin|tonb[- ]dependent|tolc|o-antigen|kdo2|waa[a-z])",
    re.IGNORECASE,
)
PHOTO_DESC_RE = re.compile(r"(photosystem|chlorophyll|phycobil|reaction\s+center|psb[a-z]|psa[a-z])", re.IGNORECASE)
PFAM_RE = re.compile(r"PF\d{5}")
KO_RE = re.compile(r"K\d{5}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def load_ko_and_pfam_names() -> tuple[dict[str, str], dict[str, str]]:
    ko_names: dict[str, str] = {}
    with open(KEGG_LIST_KO) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                ko_names[ko] = ps[1].strip()[:120]
    pfam_names: dict[str, str] = {}
    with open(PFAM2GO) as f:
        for ln in f:
            if ln.startswith("!") or " > " not in ln:
                continue
            lhs, rhs = ln.strip().split(" > ", 1)
            # Pfam:PF00001 7tm_1 > GO:...
            parts = lhs.replace("Pfam:", "").strip().split(" ", 1)
            pf = parts[0].strip()
            pname = parts[1].strip() if len(parts) > 1 else ""
            go_desc = rhs.split(";", 1)[0].replace("GO:", "").strip()
            if pf not in pfam_names:
                pfam_names[pf] = f"{pname} ({go_desc})"[:120]
    return ko_names, pfam_names


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = OUT_DIR / f"_tmp_b4b_{int(time.time())}"
    ddb_tmp = tmp_dir / "ddb"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    ko_names, pfam_names = load_ko_and_pfam_names()

    # Build strict diderm-core family ID list from non-banned anchors for genome-level co-occurrence check
    p_cont_raw = tmp_dir / "cont_raw.tsv"
    p_fam_hmm = tmp_dir / "flagged_fams_hmm.tsv"
    p_g_diderm = tmp_dir / "genome_diderm_cooccur.tsv"
    p_audit = tmp_dir / "safety_audit.tsv"

    strict_pf_sql = " OR ".join(f"pfam LIKE '%{pf}%'" for pf in sorted(STRICT_DIDERM_GENOME_PFAMS))
    strict_ko_sql = " OR ".join(f"ko_raw LIKE '%{ko}%'" for ko in sorted(STRICT_DIDERM_GENOME_KOS))

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

-- Combined banlist across ALL sealed & decoy lists (pilot2 + stageB + b3)
CREATE TEMP TABLE ban_all AS
SELECT DISTINCT fam_id FROM (
    SELECT fam_id FROM read_csv('{P2_TARGETS}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
    UNION ALL
    SELECT fam_id FROM read_csv('{SB_TARGETS}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
    UNION ALL
    SELECT fam_id FROM read_csv('{B3_TARGETS}', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
);

CREATE TEMP TABLE rule_go AS
SELECT flag_name, go_id FROM read_csv('{P3_FROZEN_RULES}', delim='\t', header=true);

CREATE TEMP TABLE fam_flag_max AS
SELECT
    g.fam_id,
    r.flag_name,
    arg_max(g.pred_table, g.prob) AS pred_table,
    MAX(g.prob) AS max_p,
    arg_max(g.go_id, g.prob) AS top_go_id
FROM (
    SELECT 'V95_CORE_GO' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_CORE_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V95_T1_GO' AS pred_table, fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_T1_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V95_T2_GO' AS pred_table, rep90_uid AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V95_T2_GO}') WHERE prob_v95_p3 >= 0.50
    UNION ALL
    SELECT 'V951_RK_GO' AS pred_table, entry_id AS fam_id, go_id, prob_v95_p3 AS prob FROM read_parquet('{V951_RK_GO}') WHERE prob_v95_p3 >= 0.50
) g
INNER JOIN rule_go r ON g.go_id = r.go_id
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
    CASE
        WHEN contamination IS NULL OR isnan(contamination) OR contamination < 0.0 THEN 'unassessed'
        WHEN contamination < 1.0 THEN 'cont_lt_1pct'
        WHEN contamination < 2.0 THEN 'cont_1_to_2pct'
        WHEN contamination < 5.0 THEN 'cont_2_to_5pct'
        ELSE 'cont_ge_5pct'
    END AS cont_bin
FROM read_parquet('{V951_GENOMES}');

CREATE TEMP TABLE unique_alts AS
SELECT alt_id, MIN(genome_id) AS canon_gid
FROM gmeta
WHERE alt_id != '' AND alt_id != genome_id AND alt_id NOT IN (SELECT genome_id FROM gmeta)
GROUP BY 1 HAVING COUNT(*) = 1;

CREATE TEMP TABLE gkey_map AS
SELECT genome_id AS match_id, genome_id AS canon_gid FROM gmeta
UNION
SELECT alt_id AS match_id, canon_gid FROM unique_alts;

CREATE TEMP TABLE replaced_eqc AS
SELECT DISTINCT replaces_eqc_id AS genome_id
FROM read_parquet('{V951_GENOMES}')
WHERE replaces_eqc_id IS NOT NULL AND replaces_eqc_id != '';

CREATE TEMP TABLE all_genes_canon AS
SELECT k.canon_gid AS genome_id, COALESCE(NULLIF(g.fam_id, ''), g.gene_uid) AS fam_id
FROM read_parquet('{ALL_V8_GENES}/*.parquet') g
INNER JOIN gkey_map k ON g.genome_id = k.match_id
WHERE g.genome_id NOT IN (SELECT genome_id FROM replaced_eqc)
UNION ALL
SELECT r.genome_id, r.entry_id AS fam_id
FROM read_parquet('{V951_RAKPR_GENES}') r
WHERE NOT r.is_antifam;

CREATE TEMP TABLE active_genomes AS
SELECT DISTINCT genome_id FROM all_genes_canon;

CREATE TEMP TABLE gmeta_active AS
SELECT m.* FROM gmeta m INNER JOIN active_genomes a USING (genome_id);

-- Exact eligible genome table per (flag_name, source_cohort, in_exception_clade_list, cont_bin)
CREATE TEMP TABLE elig_per_genome AS
SELECT 'TAXON_FLAG_MONODERM_OM_LPS' AS flag_name, genome_id, source_cohort, cont_bin,
       (class_gtdb IN ('c__Negativicutes', 'c__Limnochordia', 'c__Halanaerobiia')
        OR order_gtdb IN ('o__Halanaerobiales', 'o__Mycobacteriales')) AS in_exception_clade_list
FROM gmeta_active
WHERE domain = 'd__Archaea' OR phylum_norm IN ('p__Bacillota_ALL', 'p__Actinomycetota', 'p__Mycoplasmatota')
UNION ALL
SELECT 'TAXON_FLAG_OXYGENIC_PHOTO' AS flag_name, genome_id, source_cohort, cont_bin,
       (phylum_norm IN ('p__Chloroflexota', 'p__Bacteroidota', 'p__Pseudomonadota', 'p__Acidobacteriota', 'p__Gemmatimonadota')
        OR order_gtdb = 'o__Heliobacteriales') AS in_exception_clade_list
FROM gmeta_active
WHERE domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Cyanobacteriota')
UNION ALL
SELECT 'TAXON_FLAG_OFFICIAL_CYANOBACT_ONLY' AS flag_name, genome_id, source_cohort, cont_bin, FALSE AS in_exception_clade_list
FROM gmeta_active
WHERE domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Cyanobacteriota')
UNION ALL
SELECT 'TAXON_FLAG_OFFICIAL_BACT_PLANTS_ONLY' AS flag_name, genome_id, source_cohort, cont_bin, FALSE AS in_exception_clade_list
FROM gmeta_active
WHERE domain = 'd__Archaea'
UNION ALL
SELECT 'TAXON_FLAG_SPORULATION' AS flag_name, genome_id, source_cohort, cont_bin,
       (phylum_norm IN ('p__Actinomycetota', 'p__Myxococcota', 'p__Myxococcota_A', 'p__Cyanobacteriota')) AS in_exception_clade_list
FROM gmeta_active
WHERE domain = 'd__Archaea' OR (phylum_norm != '' AND phylum_norm != 'p__Bacillota_ALL')
UNION ALL
SELECT 'TAXON_FLAG_PEPTIDOGLYCAN_WALLESS' AS flag_name, genome_id, source_cohort, cont_bin,
       (order_gtdb IN ('o__Methanobacteriales', 'o__Methanopyrales')) AS in_exception_clade_list
FROM gmeta_active
WHERE domain = 'd__Archaea' OR phylum_norm = 'p__Mycoplasmatota' OR order_gtdb IN ('o__Mycoplasmatales', 'o__Acholeplasmatales');

CREATE TEMP TABLE elig_denoms AS
SELECT flag_name, source_cohort, in_exception_clade_list, cont_bin, COUNT(*)::BIGINT AS n_eligible_genomes
FROM elig_per_genome
GROUP BY 1, 2, 3, 4;

CREATE TEMP TABLE rule_fam_set AS
SELECT DISTINCT fam_id FROM fam_flag_max;

CREATE TEMP TABLE genome_fam_counts AS
SELECT genome_id, fam_id, COUNT(*)::BIGINT AS n_genes
FROM all_genes_canon
WHERE fam_id IN (SELECT fam_id FROM rule_fam_set)
GROUP BY 1, 2;

CREATE TEMP TABLE flagged_inst AS
SELECT
    e.flag_name,
    e.genome_id,
    e.source_cohort,
    e.in_exception_clade_list,
    e.cont_bin,
    gf.fam_id,
    gf.n_genes,
    ff.pred_table,
    ff.max_p,
    ff.top_go_id
FROM elig_per_genome e
INNER JOIN genome_fam_counts gf ON e.genome_id = gf.genome_id
INNER JOIN fam_flag_max ff ON gf.fam_id = ff.fam_id AND e.flag_name = ff.flag_name;

-- Deliverable 1: Full contamination-bin table WITH exact eligible-genome denominators!
COPY (
    SELECT
        d.flag_name,
        d.source_cohort,
        d.in_exception_clade_list,
        d.cont_bin,
        d.n_eligible_genomes,
        COALESCE(f.n_flagged_genomes_ge50, 0)::BIGINT AS n_flagged_genomes_ge50,
        COALESCE(f.n_flagged_genes_ge50, 0)::BIGINT AS n_flagged_genes_ge50,
        COALESCE(f.n_flagged_genomes_ge70, 0)::BIGINT AS n_flagged_genomes_ge70,
        COALESCE(f.n_flagged_genes_ge70, 0)::BIGINT AS n_flagged_genes_ge70
    FROM elig_denoms d
    LEFT JOIN (
        SELECT
            flag_name, source_cohort, in_exception_clade_list, cont_bin,
            COUNT(DISTINCT genome_id)::BIGINT AS n_flagged_genomes_ge50,
            SUM(n_genes)::BIGINT AS n_flagged_genes_ge50,
            COUNT(DISTINCT CASE WHEN max_p >= 0.70 THEN genome_id END)::BIGINT AS n_flagged_genomes_ge70,
            SUM(CASE WHEN max_p >= 0.70 THEN n_genes ELSE 0 END)::BIGINT AS n_flagged_genes_ge70
        FROM flagged_inst
        GROUP BY 1, 2, 3, 4
    ) f USING (flag_name, source_cohort, in_exception_clade_list, cont_bin)
    ORDER BY 1, 2, 3, 4
) TO '{p_cont_raw}' (HEADER true, DELIMITER '\t');

-- Deliverable 2: Non-banned flagged families joined to independent PfamA/KOfam HMM anchors (consistency check only!)
CREATE TEMP TABLE safe_anchors AS
SELECT a.fam_id, COALESCE(a.pfam, '') AS pfam, COALESCE(a.ko_raw, '') AS ko_raw,
       COALESCE(a.tigrfam, '') AS tigrfam, COALESCE(a.hamap, '') AS hamap
FROM read_parquet('{ANCHORS_PQ}') a
LEFT JOIN ban_all b ON a.fam_id = b.fam_id
WHERE b.fam_id IS NULL;

CREATE TEMP TABLE flagged_fams_safe AS
SELECT
    f.flag_name,
    f.fam_id,
    arg_max(f.pred_table, f.max_p) AS pred_table,
    MAX(f.max_p) AS max_p,
    arg_max(f.top_go_id, f.max_p) AS top_go_id,
    SUM(f.n_genes)::BIGINT AS n_flagged_genes,
    COUNT(DISTINCT f.genome_id)::BIGINT AS n_flagged_genomes,
    SUM(CASE WHEN f.in_exception_clade_list THEN f.n_genes ELSE 0 END)::BIGINT AS n_exc_genes,
    SUM(CASE WHEN f.source_cohort IN ('atb_stratified', 'empty_quarter_cultures') THEN f.n_genes ELSE 0 END)::BIGINT AS n_isolate_genes,
    (sa.fam_id IS NOT NULL) AS in_anchor_table,
    COALESCE(sa.pfam, '') AS pfam,
    COALESCE(sa.ko_raw, '') AS ko_raw,
    COALESCE(sa.tigrfam, '') AS tigrfam,
    COALESCE(sa.hamap, '') AS hamap
FROM flagged_inst f
LEFT JOIN ban_all b ON f.fam_id = b.fam_id
LEFT JOIN safe_anchors sa ON f.fam_id = sa.fam_id
WHERE b.fam_id IS NULL
GROUP BY f.flag_name, f.fam_id, sa.fam_id, sa.pfam, sa.ko_raw, sa.tigrfam, sa.hamap;

COPY (SELECT * FROM flagged_fams_safe ORDER BY flag_name, n_flagged_genes DESC) TO '{p_fam_hmm}' (HEADER true, DELIMITER '\t');

-- Deliverable 3: Genome-level diderm core HMM marker co-occurrence in non-exception monoderm genomes
CREATE TEMP TABLE strict_diderm_fams AS
SELECT DISTINCT fam_id
FROM safe_anchors
WHERE ({strict_pf_sql}) OR ({strict_ko_sql});

CREATE TEMP TABLE genomes_with_diderm_core AS
SELECT genome_id, COUNT(DISTINCT fam_id)::BIGINT AS n_diderm_core_fams
FROM all_genes_canon
WHERE fam_id IN (SELECT fam_id FROM strict_diderm_fams)
GROUP BY 1;

CREATE TEMP TABLE monoderm_nonexc_genomes AS
SELECT e.genome_id, e.source_cohort, e.cont_bin,
       COALESCE(fl.max_p_om, 0.0) AS max_p_om,
       COALESCE(dc.n_diderm_core_fams, 0)::BIGINT AS n_diderm_core_fams
FROM elig_per_genome e
LEFT JOIN (
    SELECT genome_id, MAX(max_p) AS max_p_om
    FROM flagged_inst
    WHERE flag_name = 'TAXON_FLAG_MONODERM_OM_LPS' AND NOT in_exception_clade_list
    GROUP BY 1
) fl USING (genome_id)
LEFT JOIN genomes_with_diderm_core dc USING (genome_id)
WHERE e.flag_name = 'TAXON_FLAG_MONODERM_OM_LPS' AND NOT e.in_exception_clade_list;

COPY (
    SELECT
        source_cohort,
        cont_bin,
        CASE
            WHEN max_p_om >= 0.70 THEN 'flagged_ge70'
            WHEN max_p_om >= 0.50 THEN 'flagged_50_to_70'
            ELSE 'unflagged'
        END AS flag_group,
        COUNT(*)::BIGINT AS n_genomes,
        SUM(CASE WHEN n_diderm_core_fams >= 1 THEN 1 ELSE 0 END)::BIGINT AS n_with_ge1_diderm_core_hmm,
        SUM(CASE WHEN n_diderm_core_fams >= 2 THEN 1 ELSE 0 END)::BIGINT AS n_with_ge2_diderm_core_hmm
    FROM monoderm_nonexc_genomes
    GROUP BY 1, 2, 3
    ORDER BY 1, 2, 3
) TO '{p_g_diderm}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT 'n_ban_all' AS k, COUNT(*)::BIGINT AS v FROM ban_all
    UNION ALL
    SELECT 'n_banned_in_safe_anchors', COUNT(*)::BIGINT FROM safe_anchors a INNER JOIN ban_all b USING (fam_id)
    UNION ALL
    SELECT 'n_banned_in_flagged_fams_safe', COUNT(*)::BIGINT FROM flagged_fams_safe f INNER JOIN ban_all b USING (fam_id)
    UNION ALL
    SELECT 'n_strict_diderm_fams', COUNT(*)::BIGINT FROM strict_diderm_fams
) TO '{p_audit}' (HEADER true, DELIMITER '\t');
"""
    sql_p = tmp_dir / "b4b_audit.sql"
    sql_p.write_text(sql)
    with open(sql_p, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

    safety = {}
    with open(p_audit) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            safety[r["k"]] = int(r["v"])
    assert safety["n_banned_in_safe_anchors"] == 0, f"BANLIST VIOLATION: {safety}"
    assert safety["n_banned_in_flagged_fams_safe"] == 0, f"BANLIST VIOLATION: {safety}"

    # 1. Enrich contamination-bin table with exact rates per 1k + Wilson 95% CIs
    cont_out = OUT_DIR / "b4b_contamination_denominators.tsv"
    cont_rows = list(csv.DictReader(open(p_cont_raw), delimiter="\t"))
    out_cont = []
    pooled_mags: dict[tuple, list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])  # elig, g50, gn50, g70, gn70
    pooled_iso: dict[tuple, list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
    mag_cohorts = {"gtdb_r232", "mgnify18", "empty_quarter_mags", "empty_quarter_enrichment_bins"}
    iso_cohorts = {"atb_stratified", "empty_quarter_cultures"}

    for r in cont_rows:
        n_el = int(r["n_eligible_genomes"])
        g50 = int(r["n_flagged_genomes_ge50"])
        gn50 = int(r["n_flagged_genes_ge50"])
        g70 = int(r["n_flagged_genomes_ge70"])
        gn70 = int(r["n_flagged_genes_ge70"])
        lo50, hi50 = wilson_ci(g50, n_el)
        lo70, hi70 = wilson_ci(g70, n_el)
        out_cont.append({
            "flag_name": r["flag_name"],
            "source_cohort": r["source_cohort"],
            "in_exception_clade_list": r["in_exception_clade_list"],
            "cont_bin": r["cont_bin"],
            "n_eligible_genomes": n_el,
            "n_flagged_genomes_ge50": g50,
            "rate_per_1k_ge50": round(1000.0 * g50 / n_el, 3) if n_el else 0.0,
            "ci95_lo_per_1k_ge50": round(1000.0 * lo50, 3),
            "ci95_hi_per_1k_ge50": round(1000.0 * hi50, 3),
            "n_flagged_genes_ge50": gn50,
            "n_flagged_genomes_ge70": g70,
            "rate_per_1k_ge70": round(1000.0 * g70 / n_el, 3) if n_el else 0.0,
            "ci95_lo_per_1k_ge70": round(1000.0 * lo70, 3),
            "ci95_hi_per_1k_ge70": round(1000.0 * hi70, 3),
            "n_flagged_genes_ge70": gn70,
        })
        k = (r["flag_name"], r["in_exception_clade_list"], r["cont_bin"])
        if r["source_cohort"] in mag_cohorts:
            for i, v in enumerate((n_el, g50, gn50, g70, gn70)):
                pooled_mags[k][i] += v
        elif r["source_cohort"] in iso_cohorts:
            for i, v in enumerate((n_el, g50, gn50, g70, gn70)):
                pooled_iso[k][i] += v

    for label, pdict in (("POOLED_ASSESSED_MAGS_4COHORTS", pooled_mags), ("POOLED_CULTURES_ATB_EQ", pooled_iso)):
        for (fn, exc, cb), vals in sorted(pdict.items()):
            n_el, g50, gn50, g70, gn70 = vals
            lo50, hi50 = wilson_ci(g50, n_el)
            lo70, hi70 = wilson_ci(g70, n_el)
            out_cont.append({
                "flag_name": fn,
                "source_cohort": label,
                "in_exception_clade_list": exc,
                "cont_bin": cb,
                "n_eligible_genomes": n_el,
                "n_flagged_genomes_ge50": g50,
                "rate_per_1k_ge50": round(1000.0 * g50 / n_el, 3) if n_el else 0.0,
                "ci95_lo_per_1k_ge50": round(1000.0 * lo50, 3),
                "ci95_hi_per_1k_ge50": round(1000.0 * hi50, 3),
                "n_flagged_genes_ge50": gn50,
                "n_flagged_genomes_ge70": g70,
                "rate_per_1k_ge70": round(1000.0 * g70 / n_el, 3) if n_el else 0.0,
                "ci95_lo_per_1k_ge70": round(1000.0 * lo70, 3),
                "ci95_hi_per_1k_ge70": round(1000.0 * hi70, 3),
                "n_flagged_genes_ge70": gn70,
            })

    with open(cont_out, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_cont[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_cont)

    # 2. Classify independent HMM marker profiles (consistency check ONLY, never "precision"!)
    def classify_profile(flag_name: str, pfam_s: str, ko_s: str, tigr_s: str, hamap_s: str) -> tuple[str, str]:
        pfs = set(PFAM_RE.findall(pfam_s))
        kos = set(KO_RE.findall(ko_s))
        has_any = bool(pfs or kos or tigr_s.strip() or hamap_s.strip())
        if not has_any:
            return ("NO_HMM_PROFILE", "NONE")
        if flag_name == "TAXON_FLAG_MONODERM_OM_LPS":
            if (pfs & CANON_OM_LPS_PFAMS) or (kos & CANON_OM_LPS_KOS):
                tok = sorted(pfs & CANON_OM_LPS_PFAMS)[0] if (pfs & CANON_OM_LPS_PFAMS) else sorted(kos & CANON_OM_LPS_KOS)[0]
                return ("CONSISTENT_CANON_MARKER", tok)
            for pf in sorted(pfs):
                if OM_DESC_RE.search(pfam_names.get(pf, "")):
                    return ("CONSISTENT_DESC_MATCH", pf)
            for ko in sorted(kos):
                if OM_DESC_RE.search(ko_names.get(ko, "")):
                    return ("CONSISTENT_DESC_MATCH", ko)
        elif flag_name == "TAXON_FLAG_OXYGENIC_PHOTO":
            if (pfs & CANON_PHOTO_PFAMS) or (kos & CANON_PHOTO_KOS):
                tok = sorted(pfs & CANON_PHOTO_PFAMS)[0] if (pfs & CANON_PHOTO_PFAMS) else sorted(kos & CANON_PHOTO_KOS)[0]
                return ("CONSISTENT_CANON_MARKER", tok)
            for pf in sorted(pfs):
                if PHOTO_DESC_RE.search(pfam_names.get(pf, "")):
                    return ("CONSISTENT_DESC_MATCH", pf)
            for ko in sorted(kos):
                if PHOTO_DESC_RE.search(ko_names.get(ko, "")):
                    return ("CONSISTENT_DESC_MATCH", ko)
        rep = sorted(kos)[0] if kos else (sorted(pfs)[0] if pfs else (tigr_s.split(",")[0].strip() or hamap_s.split(",")[0].strip()))
        return ("OTHER_KNOWN_HMM_PROFILE", rep)

    hmm_agg: dict[tuple, Counter] = defaultdict(Counter)
    hmm_gene_agg: dict[tuple, Counter] = defaultdict(Counter)
    top_profiles: dict[tuple, Counter] = defaultdict(Counter)
    top_profiles_genes: dict[tuple, Counter] = defaultdict(Counter)

    with open(p_fam_hmm) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fn = r["flag_name"]
            mp = float(r["max_p"])
            pb = "p_ge_70" if mp >= 0.70 else "p_50_to_70"
            ng = int(r["n_flagged_genes"])
            nexc = int(r["n_exc_genes"])
            clade = "majority_exception" if (nexc * 2 >= ng) else "majority_non_exception"
            cls, rep = classify_profile(fn, r["pfam"], r["ko_raw"], r["tigrfam"], r["hamap"])
            key = (fn, pb, clade)
            hmm_agg[key][cls] += 1
            hmm_agg[key]["TOTAL_FAMS"] += 1
            hmm_gene_agg[key][cls] += ng
            hmm_gene_agg[key]["TOTAL_GENES"] += ng
            if rep != "NONE":
                top_profiles[(fn, pb, clade, cls)][rep] += 1
                top_profiles_genes[(fn, pb, clade, cls)][rep] += ng

    hmm_out = OUT_DIR / "b4b_hmm_marker_consistency.tsv"
    hmm_rows = []
    for (fn, pb, clade), cnt in sorted(hmm_agg.items()):
        gcnt = hmm_gene_agg[(fn, pb, clade)]
        tf = cnt["TOTAL_FAMS"]
        tg = gcnt["TOTAL_GENES"]
        cons_f = cnt["CONSISTENT_CANON_MARKER"] + cnt["CONSISTENT_DESC_MATCH"]
        cons_g = gcnt["CONSISTENT_CANON_MARKER"] + gcnt["CONSISTENT_DESC_MATCH"]
        with_hmm_f = tf - cnt["NO_HMM_PROFILE"]
        with_hmm_g = tg - gcnt["NO_HMM_PROFILE"]
        hmm_rows.append({
            "flag_name": fn,
            "prob_band": pb,
            "clade_stratum": clade,
            "n_fams_total": tf,
            "n_fams_with_hmm": with_hmm_f,
            "n_fams_consistent_marker": cons_f,
            "n_fams_other_hmm": cnt["OTHER_KNOWN_HMM_PROFILE"],
            "n_fams_no_hmm": cnt["NO_HMM_PROFILE"],
            "frac_with_hmm_consistent_fams": round(cons_f / with_hmm_f, 4) if with_hmm_f else None,
            "n_genes_total": tg,
            "n_genes_with_hmm": with_hmm_g,
            "n_genes_consistent_marker": cons_g,
            "n_genes_other_hmm": gcnt["OTHER_KNOWN_HMM_PROFILE"],
            "n_genes_no_hmm": gcnt["NO_HMM_PROFILE"],
            "frac_with_hmm_consistent_genes": round(cons_g / with_hmm_g, 4) if with_hmm_g else None,
        })
    with open(hmm_out, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(hmm_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(hmm_rows)

    top_out = OUT_DIR / "b4b_hmm_top_profiles.tsv"
    top_rows = []
    for (fn, pb, clade, cls), gcnt in sorted(top_profiles_genes.items()):
        if fn not in ("TAXON_FLAG_MONODERM_OM_LPS", "TAXON_FLAG_OXYGENIC_PHOTO"):
            continue
        fcnt = top_profiles[(fn, pb, clade, cls)]
        for tok, ng in gcnt.most_common(15):
            desc = ko_names.get(tok) or pfam_names.get(tok) or ""
            top_rows.append({
                "flag_name": fn,
                "prob_band": pb,
                "clade_stratum": clade,
                "profile_class": cls,
                "profile_id": tok,
                "n_fams": fcnt[tok],
                "n_genes": ng,
                "description": desc,
            })
    with open(top_out, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(top_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(top_rows)

    # 3. Enrich genome-level diderm-core HMM co-occurrence table with rates + pooled MAG/isolate rows
    gd_out = OUT_DIR / "b4b_genome_diderm_marker_check.tsv"
    gd_raw = list(csv.DictReader(open(p_g_diderm), delimiter="\t"))
    gd_rows = []
    gd_pool_mag: dict[tuple, list[int]] = defaultdict(lambda: [0, 0, 0])
    gd_pool_iso: dict[tuple, list[int]] = defaultdict(lambda: [0, 0, 0])
    for r in gd_raw:
        ng = int(r["n_genomes"])
        c1 = int(r["n_with_ge1_diderm_core_hmm"])
        c2 = int(r["n_with_ge2_diderm_core_hmm"])
        lo1, hi1 = wilson_ci(c1, ng)
        gd_rows.append({
            "source_cohort": r["source_cohort"],
            "cont_bin": r["cont_bin"],
            "flag_group": r["flag_group"],
            "n_genomes": ng,
            "n_with_ge1_diderm_core_hmm": c1,
            "frac_ge1_diderm_core": round(c1 / ng, 4) if ng else 0.0,
            "ci95_lo_ge1": round(lo1, 4),
            "ci95_hi_ge1": round(hi1, 4),
            "n_with_ge2_diderm_core_hmm": c2,
            "frac_ge2_diderm_core": round(c2 / ng, 4) if ng else 0.0,
        })
        if r["source_cohort"] in mag_cohorts:
            for i, v in enumerate((ng, c1, c2)):
                gd_pool_mag[(r["cont_bin"], r["flag_group"])][i] += v
        elif r["source_cohort"] in iso_cohorts:
            for i, v in enumerate((ng, c1, c2)):
                gd_pool_iso[(r["cont_bin"], r["flag_group"])][i] += v

    for label, pdict in (("POOLED_ASSESSED_MAGS_4COHORTS", gd_pool_mag), ("POOLED_CULTURES_ATB_EQ", gd_pool_iso)):
        for (cb, fg), (ng, c1, c2) in sorted(pdict.items()):
            lo1, hi1 = wilson_ci(c1, ng)
            gd_rows.append({
                "source_cohort": label,
                "cont_bin": cb,
                "flag_group": fg,
                "n_genomes": ng,
                "n_with_ge1_diderm_core_hmm": c1,
                "frac_ge1_diderm_core": round(c1 / ng, 4) if ng else 0.0,
                "ci95_lo_ge1": round(lo1, 4),
                "ci95_hi_ge1": round(hi1, 4),
                "n_with_ge2_diderm_core_hmm": c2,
                "frac_ge2_diderm_core": round(c2 / ng, 4) if ng else 0.0,
            })

    with open(gd_out, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(gd_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(gd_rows)

    shutil.rmtree(tmp_dir, ignore_errors=True)

    # Extract concise headline summary for audit JSON (strictly non-precision diagnostic wording!)
    pooled_om_summary = [
        r for r in out_cont
        if r["flag_name"] == "TAXON_FLAG_MONODERM_OM_LPS"
        and r["in_exception_clade_list"] == "false"
        and r["source_cohort"] in ("POOLED_ASSESSED_MAGS_4COHORTS", "POOLED_CULTURES_ATB_EQ", "empty_quarter_cultures", "atb_stratified", "gtdb_r232", "mgnify18", "empty_quarter_mags", "spire_v1")
    ]
    pooled_photo_summary = [
        r for r in out_cont
        if r["flag_name"] == "TAXON_FLAG_OXYGENIC_PHOTO"
        and r["in_exception_clade_list"] == "false"
        and r["source_cohort"] in ("POOLED_ASSESSED_MAGS_4COHORTS", "POOLED_CULTURES_ATB_EQ")
    ]

    out_files = [cont_out, hmm_out, top_out, gd_out]
    audit = {
        "step": "stage_b_step4b_lineage_flag_diagnostic_audit",
        "mode": "READ_ONLY_DIAGNOSTIC_NOT_SHIPPED_OUTPUT",
        "wording_limit": "Marker-profile presence is an independent profile consistency check, NOT truth for GO calls; no precision is claimed.",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "safety_audit": safety,
        "monoderm_om_lps_non_exception_by_cont_bin": pooled_om_summary,
        "oxygenic_photo_non_exception_by_cont_bin": pooled_photo_summary,
        "hmm_profile_consistency_summary": [
            r for r in hmm_rows if r["flag_name"] in ("TAXON_FLAG_MONODERM_OM_LPS", "TAXON_FLAG_OXYGENIC_PHOTO")
        ],
        "genome_diderm_core_cooccurrence_pooled": [
            r for r in gd_rows if r["source_cohort"] in ("POOLED_ASSESSED_MAGS_4COHORTS", "POOLED_CULTURES_ATB_EQ")
        ],
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in out_files
        },
    }
    (OUT_DIR / "b4b_taxon_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
