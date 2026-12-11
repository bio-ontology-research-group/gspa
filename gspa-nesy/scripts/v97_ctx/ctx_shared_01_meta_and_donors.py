#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 01:
  1. Extract lightweight ontology/KEGG/complex/genome reference files from scratch archives into shared/refs_ctx/.
  2. Build unified 477,050-genome lineage + habitat table (shared/lineage_and_habitat_477k.parquet)
     and unambiguous genome_id/alt_id join table (shared/genome_join_keys_477k.parquet).
  3. Build unified multi-gene family integer vocab (shared/fam_vocab_all_multi.parquet, ~55.1M fams -> INT32).
  4. Build unified 165,902-family banlist (shared/banlist_all_165902.parquet) across all 5 public target lists
     and clean dev split (shared/dev_clean_all.parquet, zero overlap with banlist).
  5. Rebuild clean donor label table (shared/donor_labels_clean.parquet) from raw upstream profiles
     (02_wave2_hmm_and_special_profiles.tar.zst + v81_p_novel_profile_hmm_master + v81_canon_amr_def_master
      + v951_eq_rakpr_72k_hmm_master), PHYSICALLY EXCLUDING all 165,902 banned families and all AntiFam hits.
  6. Build non-banned read-only v9.5.1/v9.6.1 sequence-only baseline comparator
     (shared/v95_seq_baseline_nonbanned.parquet; strictly anti-joined against banlist_all_165902).
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import time
from collections import Counter
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
CTX_DIR = ROOT / "gspa-v9.7-context"
SHARED = CTX_DIR / "shared"
REFS_OUT = SHARED / "refs_ctx"
PUB_DIR = CTX_DIR / "public"
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
REL_V961 = Path("/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1")
ATLAS_QC = Path("/project/k10018/gspa-atlas-v1/atlas_parquet/family_qc_and_metadata.parquet")
ATLAS_W2_TAR = Path("/project/k10018/gspa-atlas-v1/02_wave2_hmm_and_special_profiles.tar.zst")
DUCKDB = "/project/k10018/sw/bin/duckdb"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_tar_index(tar_name: str) -> dict[str, tuple[int, int]]:
    res: dict[str, tuple[int, int]] = {}
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[1] == "f":
                res[ps[0]] = (int(ps[4]), int(ps[2]))
    return res


def extract_member(tar_name: str, member: str, idx: dict[str, tuple[int, int]], dst: Path) -> bool:
    if member not in idx:
        return False
    off, sz = idx[member]
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(ARCHIVE_DIR / tar_name, "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(8 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)
    return True


def extract_refs() -> dict[str, str]:
    print("=== [1/6] Extracting lightweight reference files from tar archives ===", flush=True)
    REFS_OUT.mkdir(parents=True, exist_ok=True)
    idx_v80 = load_tar_index("gspa-v8.0.tar")
    idx_v90 = load_tar_index("gspa-v9.0.tar")
    idx_v951 = load_tar_index("gspa-v9.5.1.tar")

    targets = [
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/release/v80_genome_catalog.parquet", REFS_OUT / "v80_genome_catalog.parquet"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/refs_v81/go_mapping/go-basic.obo.gz", REFS_OUT / "go-basic.obo.gz"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/dgpp_ref/go-dag.tsv", REFS_OUT / "go-dag.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/dgpp_ref/IA.tsv", REFS_OUT / "IA.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/constraints/go_taxon_constraints_updated.tsv", REFS_OUT / "go_taxon_constraints_updated.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/constraints/taxon_hierarchy.tsv", REFS_OUT / "taxon_hierarchy.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/constraints/go-taxon-groupings.obo", REFS_OUT / "go-taxon-groupings.obo"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/constraints/constraints/heteromeric_complexes_2025_10.tsv", REFS_OUT / "heteromeric_complexes_2025_10.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/constraints/constraints/protein_complexes.tsv", REFS_OUT / "protein_complexes.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/dgpp_ref/go_mapping/ko_ec.tsv", REFS_OUT / "ko_ec.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/dgpp_ref/go_mapping/ko_rn.tsv", REFS_OUT / "ko_rn.tsv"),
        ("gspa-v9.0.tar", idx_v90, "gspa-v9.0/data/dgpp_ref/go_mapping/rhea2kegg.tsv", REFS_OUT / "rhea2kegg.tsv"),
        ("gspa-v9.5.1.tar", idx_v951, "gspa-v9.5.1/release/v951_eq_rakpr_722_genes.parquet", REFS_OUT / "v951_eq_rakpr_722_genes.parquet"),
        ("gspa-v9.5.1.tar", idx_v951, "gspa-v9.5.1/release/v951_planetary_140p26m_go_ia2_ge50.parquet", REFS_OUT / "v951_planetary_140p26m_go_ia2_ge50.parquet"),
    ]
    extracted = {}
    for tname, idx, mem, dst in targets:
        ok = extract_member(tname, mem, idx, dst)
        extracted[dst.name] = "OK" if ok else f"MISSING:{mem}"
        print(f"  {dst.name}: {extracted[dst.name]}", flush=True)
    return extracted


def extract_wave2_profiles(tmp_dir: Path) -> dict[str, int]:
    print("=== [2/6] Streaming raw wave2 HMM/reference profiles from 02_wave2_hmm_and_special_profiles.tar.zst ===", flush=True)
    counts = {}
    keep_cols = [
        "fam_id", "pfam", "antifam", "eggnog_ko", "eggnog_ec", "eggnog_mod",
        "eggnog_path", "eggnog_rxn", "tigrfam", "hamap", "amr_hmm", "dbcan", "sprot_exp", "amrprot",
    ]
    for label, member in [
        ("atb", "out/wave2_profile_tables/atb_wave2_profiles.tsv.gz"),
        ("eq", "out/wave2_profile_tables/eq_wave2_profiles.tsv.gz"),
        ("add5875", "out/wave2_profile_tables/add5875_wave2_profiles.tsv.gz"),
    ]:
        t0 = time.time()
        p_tar = subprocess.Popen(["tar", "--zstd", "-xOf", str(ATLAS_W2_TAR), member], stdout=subprocess.PIPE)
        p_gz = subprocess.Popen(["pigz", "-dc", "-p", "16"], stdin=p_tar.stdout, stdout=subprocess.PIPE, text=True, bufsize=8 << 20)
        assert p_tar.stdout is not None and p_gz.stdout is not None
        p_tar.stdout.close()
        hdr = p_gz.stdout.readline().rstrip("\n").split("\t")
        idxs = [hdr.index(c) for c in keep_cols]
        out_p = tmp_dir / f"w2_{label}.tsv"
        n = 0
        with open(out_p, "wt", buffering=8 << 20) as fout:
            fout.write("\t".join(keep_cols) + "\n")
            for line in p_gz.stdout:
                ps = line.rstrip("\n").split("\t")
                vals = [ps[i] if i < len(ps) else "" for i in idxs]
                if any(vals[1:]):
                    fout.write("\t".join(vals) + "\n")
                    n += 1
        p_gz.wait()
        p_tar.wait()
        counts[f"w2_{label}_nonempty_rows"] = n
        print(f"  [w2_{label}] {n:,} non-empty rows ({time.time()-t0:.1f}s)", flush=True)
    return counts


def run_duckdb_builds(tmp_dir: Path) -> dict:
    print("=== [3/6] Running unified DuckDB builds (lineage/habitat, banlist, vocab, clean donors, non-banned baseline) ===", flush=True)
    ddb_tmp = tmp_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    audit_tsv = tmp_dir / "duckdb_audit.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

-- A. UNIFIED 477,050-GENOME LINEAGE & HABITAT TABLE
CREATE TEMP TABLE gmeta_raw AS
SELECT
    m.g_idx::INTEGER AS g_idx,
    m.genome_id,
    COALESCE(NULLIF(m.alt_id, ''), '') AS alt_id,
    COALESCE(NULLIF(m.replaces_eqc_id, ''), '') AS replaces_eqc_id,
    m.source_db,
    COALESCE(NULLIF(m.eq_cohort, ''), '') AS eq_cohort,
    CASE
        WHEN m.source_db = 'atb_stratified' THEN 'atb_stratified'
        WHEN m.source_db = 'gtdb_r232' THEN 'gtdb_r232'
        WHEN m.source_db = 'mgnify18' THEN 'mgnify18'
        WHEN m.source_db = 'spire_v1' THEN 'spire_v1'
        WHEN m.source_db = 'empty_quarter' AND m.eq_cohort IN ('EQ_RAKPR_ISOLATE', 'EQ_RAKPR_CULTURE', 'EQ_CLEAN_CULTURE') THEN 'empty_quarter_cultures'
        WHEN m.source_db = 'empty_quarter' AND m.eq_cohort = 'EQ_RAKPR_ENRICHMENT_BIN' THEN 'empty_quarter_enrichment_bins'
        WHEN m.source_db = 'empty_quarter' THEN 'empty_quarter_mags'
        ELSE m.source_db
    END AS source_cohort,
    COALESCE(NULLIF(m.domain, ''), 'd__Bacteria') AS domain,
    COALESCE(NULLIF(m.phylum, ''), '') AS phylum_raw,
    CASE
        WHEN m.phylum IN ('p__Cyanobacteria', 'p__Cyanobacteriota') THEN 'p__Cyanobacteriota'
        WHEN m.phylum LIKE 'p__Firmicutes%' OR m.phylum LIKE 'p__Bacillota%' THEN 'p__Bacillota'
        WHEN m.phylum IN ('p__Actinobacteriota', 'p__Actinomycetota') THEN 'p__Actinomycetota'
        WHEN m.phylum IN ('p__Proteobacteria', 'p__Pseudomonadota') THEN 'p__Pseudomonadota'
        WHEN m.phylum LIKE 'p__Bacteroidota%' THEN 'p__Bacteroidota'
        WHEN m.phylum IS NULL OR m.phylum = '' OR m.phylum = 'p__' THEN 'p__Unclassified'
        ELSE m.phylum
    END AS phylum_norm,
    COALESCE(NULLIF(m.class_gtdb, ''), '') AS class_gtdb,
    COALESCE(NULLIF(m.order_gtdb, ''), '') AS order_gtdb,
    COALESCE(NULLIF(m.family_gtdb, ''), '') AS family_gtdb,
    COALESCE(NULLIF(m.genus_gtdb, ''), '') AS genus_gtdb,
    COALESCE(NULLIF(m.species_gtdb, ''), '') AS species_gtdb,
    -- Canonical lineage_id: GTDB species when populated and not literal 's__', else genome_id
    CASE
        WHEN m.species_gtdb IS NOT NULL AND trim(m.species_gtdb) NOT IN ('', 's__', 'unknown', 'unclassified', 'NA')
        THEN trim(m.species_gtdb)
        ELSE m.genome_id
    END AS lineage_id,
    CASE
        WHEN m.genus_gtdb IS NOT NULL AND trim(m.genus_gtdb) NOT IN ('', 'g__', 'unknown', 'unclassified', 'NA')
        THEN trim(m.genus_gtdb)
        WHEN m.species_gtdb IS NOT NULL AND trim(m.species_gtdb) NOT IN ('', 's__', 'unknown', 'unclassified', 'NA')
        THEN trim(m.species_gtdb)
        ELSE m.genome_id
    END AS genus_id,
    CASE
        WHEN m.family_gtdb IS NOT NULL AND trim(m.family_gtdb) NOT IN ('', 'f__', 'unknown', 'unclassified', 'NA')
        THEN trim(m.family_gtdb)
        WHEN m.genus_gtdb IS NOT NULL AND trim(m.genus_gtdb) NOT IN ('', 'g__', 'unknown', 'unclassified', 'NA')
        THEN trim(m.genus_gtdb)
        ELSE m.genome_id
    END AS family_id,
    COALESCE(NULLIF(m.biome_harmonized, ''), 'unclassified') AS biome_harmonized,
    COALESCE(NULLIF(v.biome_raw, ''), '') AS biome_raw,
    COALESCE(NULLIF(v.sub_biome, ''), '') AS sub_biome,
    COALESCE(NULLIF(v.biome_confidence, ''), '') AS biome_confidence,
    COALESCE(NULLIF(v.micront_extremes, ''), '') AS micront_extremes,
    COALESCE(NULLIF(v.sample_acc, ''), '') AS sample_acc,
    CASE WHEN m.completeness IS NULL OR isnan(m.completeness) THEN -1.0 ELSE m.completeness END AS completeness,
    CASE WHEN m.contamination IS NULL OR isnan(m.contamination) THEN -1.0 ELSE m.contamination END AS contamination,
    COALESCE(m.n50, 0.0) AS n50,
    COALESCE(m.n_genes, 0)::BIGINT AS n_genes,
    COALESCE(m.mimag_tier, 'MISSING_CHECKM') AS mimag_tier
FROM read_parquet('{REFS_V96}/v951_477k_genomes_meta.parquet') m
LEFT JOIN read_parquet('{REFS_OUT}/v80_genome_catalog.parquet') v
  ON m.genome_id = v.genome_id;

CREATE TEMP TABLE gmeta_indexed AS
SELECT
    *,
    (DENSE_RANK() OVER (ORDER BY lineage_id) - 1)::INTEGER AS lineage_idx,
    (DENSE_RANK() OVER (ORDER BY genus_id) - 1)::INTEGER AS genus_idx,
    (DENSE_RANK() OVER (ORDER BY family_id) - 1)::INTEGER AS family_idx,
    (DENSE_RANK() OVER (ORDER BY phylum_norm) - 1)::SMALLINT AS phylum_idx
FROM gmeta_raw;

COPY (SELECT * FROM gmeta_indexed ORDER BY g_idx)
  TO '{SHARED}/lineage_and_habitat_477k.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Unambiguous genome join keys (genome_id + unique alt_id; excludes 5,533 shared species-name alt_ids & 9 superseded EQC dupes)
CREATE TEMP TABLE unique_alts AS
SELECT alt_id, MIN(g_idx) AS g_idx
FROM gmeta_indexed
WHERE alt_id != '' AND alt_id != genome_id
  AND alt_id NOT IN (SELECT genome_id FROM gmeta_indexed)
GROUP BY alt_id
HAVING COUNT(*) = 1;

CREATE TEMP TABLE join_keys AS
SELECT genome_id AS join_key, g_idx, lineage_idx, genus_idx, family_idx, phylum_idx
FROM gmeta_indexed
UNION ALL
SELECT u.alt_id AS join_key, g.g_idx, g.lineage_idx, g.genus_idx, g.family_idx, g.phylum_idx
FROM unique_alts u
JOIN gmeta_indexed g ON u.g_idx = g.g_idx;

COPY (SELECT * FROM join_keys ORDER BY join_key)
  TO '{SHARED}/genome_join_keys_477k.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- B. UNIFIED BANLIST (165,902 unique sealed + decoy families across ALL 5 public target lists)
CREATE TEMP TABLE ban_sources AS
SELECT fam_id, 'targets_pilot2' AS src, part FROM read_csv('{PUB_DIR}/targets_pilot2.tsv', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
UNION ALL
SELECT fam_id, 'targets_stageB' AS src, part FROM read_csv('{PUB_DIR}/targets_stageB.tsv', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
UNION ALL
SELECT fam_id, 'targets_b3' AS src, part FROM read_csv('{PUB_DIR}/targets_b3.tsv', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
UNION ALL
SELECT fam_id, 'targets_systems' AS src, part FROM read_csv('{PUB_DIR}/targets_systems.tsv', delim='\t', header=true) WHERE part IN ('sealed', 'decoy')
UNION ALL
SELECT fam_id, 'targets_ctx' AS src, part FROM read_csv('{PUB_DIR}/targets_ctx.tsv', delim='\t', header=true) WHERE part IN ('sealed', 'decoy');

CREATE TEMP TABLE ban_all AS
SELECT fam_id, string_agg(DISTINCT src || ':' || part, ',' ORDER BY src) AS sources
FROM ban_sources
GROUP BY fam_id;

COPY (SELECT * FROM ban_all ORDER BY fam_id)
  TO '{SHARED}/banlist_all_165902.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Clean dev pool (all dev rows across public lists, strictly excluding any family in ban_all)
CREATE TEMP TABLE dev_raw AS
SELECT fam_id, 'targets_ctx' AS src, stratum FROM read_csv('{PUB_DIR}/targets_ctx.tsv', delim='\t', header=true) WHERE part = 'dev'
UNION ALL
SELECT fam_id, 'targets_pilot2' AS src, stratum FROM read_csv('{PUB_DIR}/targets_pilot2.tsv', delim='\t', header=true) WHERE part = 'dev'
UNION ALL
SELECT fam_id, 'targets_stageB' AS src, stratum FROM read_csv('{PUB_DIR}/targets_stageB.tsv', delim='\t', header=true) WHERE part = 'dev'
UNION ALL
SELECT fam_id, 'targets_systems' AS src, substr(fam_id, 1, 1) AS stratum FROM read_csv('{PUB_DIR}/targets_systems.tsv', delim='\t', header=true) WHERE part = 'dev';

CREATE TEMP TABLE dev_clean AS
SELECT
    fam_id,
    MIN(stratum) AS stratum,
    string_agg(DISTINCT src, ',' ORDER BY src) AS dev_sources,
    BOOL_OR(src = 'targets_ctx') AS in_ctx_dev,
    CASE WHEN (abs(hash(fam_id || '_v97_ctx_dev_split')) % 100) < 80 THEN 'dev_train' ELSE 'dev_val' END AS dev_fold
FROM dev_raw
WHERE fam_id NOT IN (SELECT fam_id FROM ban_all)
GROUP BY fam_id;

COPY (SELECT * FROM dev_clean ORDER BY fam_id)
  TO '{SHARED}/dev_clean_all.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- C. UNIFIED MULTI-GENE FAMILY INTEGER VOCAB (~55.1M families -> INT32 1..N; 0 reserved for singleton placeholders)
CREATE TEMP TABLE fam_vocab AS
SELECT
    ROW_NUMBER() OVER (ORDER BY fam_id)::INTEGER AS fam_int,
    fam_id,
    id_prefix,
    v95_tier,
    COALESCE(n_genomes_v95, 0)::BIGINT AS n_genomes_v95,
    is_arc,
    has_3di_seq,
    has_v81_esmfold,
    has_v81_boltz_pair
FROM read_parquet('{REFS_V96}/a01_crosswalk/v96_family_crosswalk.parquet')
WHERE v95_tier != 'TIER2_85p14M';

COPY (SELECT * FROM fam_vocab ORDER BY fam_int)
  TO '{SHARED}/fam_vocab_all_multi.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- D. REBUILT CLEAN DONOR LABELS (FROM RAW UPSTREAM PROFILES, PHYSICALLY EXCLUDING ALL 165,902 BANNED + ANTIFAM)
CREATE TEMP TABLE atb_rep_map AS
SELECT rep_id, fam_id
FROM read_parquet('{ATLAS_QC}')
WHERE universe = 'ATB'
QUALIFY ROW_NUMBER() OVER (PARTITION BY rep_id ORDER BY fam_id) = 1;

CREATE TEMP TABLE w2_atb_mapped AS
SELECT
    COALESCE(m.fam_id, w.fam_id) AS fam_id,
    'W2_ATB' AS anchor_source,
    NULLIF(w.pfam, '') AS pfam,
    NULLIF(w.antifam, '') AS antifam,
    NULLIF(replace(w.eggnog_ko, 'ko:', ''), '') AS ko_raw,
    NULLIF(w.eggnog_ec, '') AS ec_raw,
    NULLIF(w.eggnog_mod, '') AS kegg_mod_raw,
    NULLIF(w.eggnog_path, '') AS kegg_path_raw,
    NULLIF(w.eggnog_rxn, '') AS kegg_rxn_raw,
    NULLIF(w.tigrfam, '') AS tigrfam,
    NULLIF(w.hamap, '') AS hamap,
    NULLIF(w.amr_hmm, '') AS amr_hmm,
    NULLIF(w.dbcan, '') AS dbcan,
    NULLIF(w.sprot_exp, '') AS sprot_exp
FROM read_csv('{tmp_dir}/w2_atb.tsv', delim='\t', header=true, all_varchar=true) w
LEFT JOIN atb_rep_map m ON w.fam_id = m.rep_id;

CREATE TEMP TABLE w2_g_mapped AS
SELECT
    w.fam_id,
    'W2_ADD5875' AS anchor_source,
    NULLIF(w.pfam, '') AS pfam,
    NULLIF(w.antifam, '') AS antifam,
    NULLIF(replace(w.eggnog_ko, 'ko:', ''), '') AS ko_raw,
    NULLIF(w.eggnog_ec, '') AS ec_raw,
    NULLIF(w.eggnog_mod, '') AS kegg_mod_raw,
    NULLIF(w.eggnog_path, '') AS kegg_path_raw,
    NULLIF(w.eggnog_rxn, '') AS kegg_rxn_raw,
    NULLIF(w.tigrfam, '') AS tigrfam,
    NULLIF(w.hamap, '') AS hamap,
    NULLIF(w.amr_hmm, '') AS amr_hmm,
    NULLIF(w.dbcan, '') AS dbcan,
    NULLIF(w.sprot_exp, '') AS sprot_exp
FROM read_csv('{tmp_dir}/w2_add5875.tsv', delim='\t', header=true, all_varchar=true) w;

CREATE TEMP TABLE w2_eq_mapped AS
SELECT
    b.v951_fam_id AS fam_id,
    'W2_EQ_BRIDGED' AS anchor_source,
    NULLIF(w.pfam, '') AS pfam,
    NULLIF(w.antifam, '') AS antifam,
    NULLIF(replace(w.eggnog_ko, 'ko:', ''), '') AS ko_raw,
    NULLIF(w.eggnog_ec, '') AS ec_raw,
    NULLIF(w.eggnog_mod, '') AS kegg_mod_raw,
    NULLIF(w.eggnog_path, '') AS kegg_path_raw,
    NULLIF(w.eggnog_rxn, '') AS kegg_rxn_raw,
    NULLIF(w.tigrfam, '') AS tigrfam,
    NULLIF(w.hamap, '') AS hamap,
    NULLIF(w.amr_hmm, '') AS amr_hmm,
    NULLIF(w.dbcan, '') AS dbcan,
    NULLIF(w.sprot_exp, '') AS sprot_exp
FROM read_csv('{tmp_dir}/w2_eq.tsv', delim='\t', header=true, all_varchar=true) w
INNER JOIN read_parquet('{REFS_V96}/a01_crosswalk/v96_atlas_to_v951_bridge.parquet') b
  ON w.fam_id = b.atlas_fam_id
WHERE b.v951_fam_id IS NOT NULL;

CREATE TEMP TABLE p_hmm_mapped AS
SELECT
    fam_id,
    'V81_P_HMM' AS anchor_source,
    NULLIF(pfam_acc, '') AS pfam,
    NULLIF(antifam_name, '') AS antifam,
    NULLIF(replace(kofam_ko, 'ko:', ''), '') AS ko_raw,
    CAST(NULL AS VARCHAR) AS ec_raw,
    CAST(NULL AS VARCHAR) AS kegg_mod_raw,
    CAST(NULL AS VARCHAR) AS kegg_path_raw,
    CAST(NULL AS VARCHAR) AS kegg_rxn_raw,
    CAST(NULL AS VARCHAR) AS tigrfam,
    CAST(NULL AS VARCHAR) AS hamap,
    COALESCE(NULLIF(amr_gene_symbol, ''), NULLIF(padloc_name, ''), NULLIF(df_name, '')) AS amr_hmm,
    CAST(NULL AS VARCHAR) AS dbcan,
    NULLIF(expert_target, '') AS sprot_exp
FROM read_parquet('{REFS_V96}/v81_p_novel_profile_hmm_master.parquet')
WHERE has_kofam = 1 OR has_pfam = 1 OR has_padloc = 1 OR has_df = 1 OR has_amrfinder_hmm = 1 OR has_antifam = 1;

CREATE TEMP TABLE rk_hmm_mapped AS
SELECT
    entry_id AS fam_id,
    'V951_RAKPR_HMM' AS anchor_source,
    string_agg(DISTINCT CASE WHEN lower(db) LIKE '%pfam%' THEN hmm_acc END, ',') AS pfam,
    string_agg(DISTINCT CASE WHEN lower(db) LIKE '%antifam%' THEN hmm_name END, ',') AS antifam,
    string_agg(DISTINCT CASE WHEN lower(db) LIKE '%kofam%' THEN hmm_name END, ',') AS ko_raw,
    CAST(NULL AS VARCHAR) AS ec_raw,
    CAST(NULL AS VARCHAR) AS kegg_mod_raw,
    CAST(NULL AS VARCHAR) AS kegg_path_raw,
    CAST(NULL AS VARCHAR) AS kegg_rxn_raw,
    CAST(NULL AS VARCHAR) AS tigrfam,
    CAST(NULL AS VARCHAR) AS hamap,
    string_agg(DISTINCT CASE WHEN lower(db) LIKE '%amr%' OR lower(db) LIKE '%defense%' OR lower(db) LIKE '%padloc%' THEN hmm_name END, ',') AS amr_hmm,
    CAST(NULL AS VARCHAR) AS dbcan,
    CAST(NULL AS VARCHAR) AS sprot_exp
FROM read_parquet('{REFS_V96}/v951_eq_rakpr_72k_hmm_master.parquet')
GROUP BY entry_id;

-- Track all AntiFam families across every source so we drop them everywhere
CREATE TEMP TABLE antifam_all AS
SELECT DISTINCT fam_id FROM (
    SELECT fam_id FROM w2_atb_mapped WHERE antifam IS NOT NULL
    UNION ALL SELECT fam_id FROM w2_g_mapped WHERE antifam IS NOT NULL
    UNION ALL SELECT fam_id FROM w2_eq_mapped WHERE antifam IS NOT NULL
    UNION ALL SELECT fam_id FROM p_hmm_mapped WHERE antifam IS NOT NULL
    UNION ALL SELECT fam_id FROM rk_hmm_mapped WHERE antifam IS NOT NULL
    UNION ALL SELECT fam_id FROM read_parquet('{REFS_V96}/v81_canon_amr_def_master.parquet') WHERE has_antifam = 1
);

COPY (SELECT * FROM antifam_all ORDER BY fam_id)
  TO '{SHARED}/antifam_all.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

CREATE TEMP TABLE all_donors_dedup AS
SELECT v.fam_int, r.*
FROM (
    SELECT * FROM w2_atb_mapped
    UNION ALL SELECT * FROM w2_g_mapped
    UNION ALL SELECT * FROM w2_eq_mapped
    UNION ALL SELECT * FROM p_hmm_mapped
    UNION ALL SELECT * FROM rk_hmm_mapped
) r
INNER JOIN fam_vocab v ON r.fam_id = v.fam_id
WHERE r.fam_id NOT IN (SELECT fam_id FROM ban_all)
  AND r.fam_id NOT IN (SELECT fam_id FROM antifam_all)
QUALIFY ROW_NUMBER() OVER (
    PARTITION BY r.fam_id
    ORDER BY CASE r.anchor_source
        WHEN 'W2_ATB' THEN 1
        WHEN 'W2_ADD5875' THEN 2
        WHEN 'W2_EQ_BRIDGED' THEN 3
        WHEN 'V81_P_HMM' THEN 4
        ELSE 5 END
) = 1;

COPY (SELECT * FROM all_donors_dedup ORDER BY fam_int)
  TO '{SHARED}/donor_labels_clean.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- E. READ-ONLY NON-BANNED v9.5.1 / v9.6.1 SEQUENCE-ONLY BASELINE COMPARATOR (ZERO BANNED ROWS!)
CREATE TEMP TABLE v95_nonbanned AS
SELECT
    seq_id AS fam_id,
    COUNT(*) FILTER (WHERE aspect = 'MF') AS n_v95_mf_ia2_ge50,
    COUNT(*) FILTER (WHERE aspect = 'BP') AS n_v95_bp_ia2_ge50,
    COUNT(*) FILTER (WHERE aspect = 'CC') AS n_v95_cc_ia2_ge50,
    arg_max(go_id, CASE WHEN aspect = 'MF' THEN prob_v95_p3 ELSE -1.0 END) FILTER (WHERE aspect = 'MF') AS top_v95_mf_go,
    MAX(prob_v95_p3) FILTER (WHERE aspect = 'MF') AS top_v95_mf_prob,
    arg_max(go_id, CASE WHEN aspect = 'BP' THEN prob_v95_p3 ELSE -1.0 END) FILTER (WHERE aspect = 'BP') AS top_v95_bp_go,
    MAX(prob_v95_p3) FILTER (WHERE aspect = 'BP') AS top_v95_bp_prob,
    arg_max(go_id, CASE WHEN aspect = 'CC' THEN prob_v95_p3 ELSE -1.0 END) FILTER (WHERE aspect = 'CC') AS top_v95_cc_go,
    MAX(prob_v95_p3) FILTER (WHERE aspect = 'CC') AS top_v95_cc_prob
FROM read_parquet('{REFS_OUT}/v951_planetary_140p26m_go_ia2_ge50.parquet')
WHERE seq_id NOT IN (SELECT fam_id FROM ban_all)
GROUP BY seq_id;

CREATE TEMP TABLE v961_nonbanned AS
SELECT
    fam_id,
    has_layerB_chemistry_ec3_default_display,
    has_layerB_exact_ec4_default_display,
    has_layerB_systems_default_display,
    has_layerB_riboswitch_default_display
FROM read_parquet('{REL_V961}/v96_layerB_summary_by_family.parquet')
WHERE fam_id NOT IN (SELECT fam_id FROM ban_all);

COPY (
    SELECT
        COALESCE(a.fam_id, b.fam_id) AS fam_id,
        COALESCE(a.n_v95_mf_ia2_ge50, 0)::INTEGER AS n_v95_mf_ia2_ge50,
        COALESCE(a.n_v95_bp_ia2_ge50, 0)::INTEGER AS n_v95_bp_ia2_ge50,
        COALESCE(a.n_v95_cc_ia2_ge50, 0)::INTEGER AS n_v95_cc_ia2_ge50,
        a.top_v95_mf_go,
        a.top_v95_mf_prob,
        a.top_v95_bp_go,
        a.top_v95_bp_prob,
        a.top_v95_cc_go,
        a.top_v95_cc_prob,
        COALESCE(b.has_layerB_chemistry_ec3_default_display, false) AS v961_has_ec3,
        COALESCE(b.has_layerB_exact_ec4_default_display, false) AS v961_has_ec4,
        COALESCE(b.has_layerB_systems_default_display, false) AS v961_has_systems,
        COALESCE(b.has_layerB_riboswitch_default_display, false) AS v961_has_riboswitch
    FROM v95_nonbanned a
    FULL OUTER JOIN v961_nonbanned b ON a.fam_id = b.fam_id
    ORDER BY 1
) TO '{SHARED}/v95_seq_baseline_nonbanned.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- F. AUDIT COUNTS & ZERO-LEAK ASSERTIONS
COPY (
    SELECT 'n_genomes_meta' AS metric, COUNT(*)::BIGINT AS val FROM gmeta_indexed
    UNION ALL SELECT 'n_distinct_lineages', COUNT(DISTINCT lineage_idx)::BIGINT FROM gmeta_indexed
    UNION ALL SELECT 'n_distinct_genera', COUNT(DISTINCT genus_idx)::BIGINT FROM gmeta_indexed
    UNION ALL SELECT 'n_distinct_families_tax', COUNT(DISTINCT family_idx)::BIGINT FROM gmeta_indexed
    UNION ALL SELECT 'n_distinct_phyla_norm', COUNT(DISTINCT phylum_idx)::BIGINT FROM gmeta_indexed
    UNION ALL SELECT 'n_join_keys', COUNT(*)::BIGINT FROM join_keys
    UNION ALL SELECT 'n_unique_alt_ids', COUNT(*)::BIGINT FROM unique_alts
    UNION ALL SELECT 'n_ban_all', COUNT(*)::BIGINT FROM ban_all
    UNION ALL SELECT 'n_dev_clean', COUNT(*)::BIGINT FROM dev_clean
    UNION ALL SELECT 'n_dev_clean_in_ban_ASSERT0', COUNT(*)::BIGINT FROM dev_clean WHERE fam_id IN (SELECT fam_id FROM ban_all)
    UNION ALL SELECT 'n_fam_vocab_multi', COUNT(*)::BIGINT FROM fam_vocab
    UNION ALL SELECT 'n_antifam_all', COUNT(*)::BIGINT FROM antifam_all
    UNION ALL SELECT 'n_donors_clean', COUNT(*)::BIGINT FROM all_donors_dedup
    UNION ALL SELECT 'n_donors_with_ko', COUNT(*)::BIGINT FROM all_donors_dedup WHERE ko_raw IS NOT NULL
    UNION ALL SELECT 'n_donors_with_ec', COUNT(*)::BIGINT FROM all_donors_dedup WHERE ec_raw IS NOT NULL
    UNION ALL SELECT 'n_donors_with_pfam', COUNT(*)::BIGINT FROM all_donors_dedup WHERE pfam IS NOT NULL
    UNION ALL SELECT 'n_donors_with_mod', COUNT(*)::BIGINT FROM all_donors_dedup WHERE kegg_mod_raw IS NOT NULL
    UNION ALL SELECT 'n_donors_in_ban_ASSERT0', COUNT(*)::BIGINT FROM all_donors_dedup WHERE fam_id IN (SELECT fam_id FROM ban_all)
    UNION ALL SELECT 'n_donors_in_antifam_ASSERT0', COUNT(*)::BIGINT FROM all_donors_dedup WHERE fam_id IN (SELECT fam_id FROM antifam_all)
    UNION ALL SELECT 'n_seq_baseline_nonbanned', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet')
    UNION ALL SELECT 'n_seq_baseline_in_ban_ASSERT0', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet') WHERE fam_id IN (SELECT fam_id FROM ban_all)
) TO '{audit_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    metrics = {}
    with open(audit_tsv) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            metrics[row["metric"]] = int(row["val"])

    # Hard zero-leak assertions
    for k in ["n_dev_clean_in_ban_ASSERT0", "n_donors_in_ban_ASSERT0", "n_donors_in_antifam_ASSERT0", "n_seq_baseline_in_ban_ASSERT0"]:
        assert metrics[k] == 0, f"CRITICAL LEAK ASSERTION FAILED: {k} = {metrics[k]}"
    assert metrics["n_ban_all"] == 165902, f"Expected 165,902 banned families, got {metrics['n_ban_all']}"
    assert metrics["n_genomes_meta"] == 477050, f"Expected 477,050 genomes, got {metrics['n_genomes_meta']}"
    return metrics


def main() -> None:
    t0 = time.time()
    SHARED.mkdir(parents=True, exist_ok=True)
    tmp_dir = SHARED / f"_tmp_shared01_{int(time.time())}"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    try:
        extracted = extract_refs()
        w2_counts = extract_wave2_profiles(tmp_dir)
        metrics = run_duckdb_builds(tmp_dir)

        out_files = {}
        for fn in [
            "lineage_and_habitat_477k.parquet",
            "genome_join_keys_477k.parquet",
            "banlist_all_165902.parquet",
            "dev_clean_all.parquet",
            "fam_vocab_all_multi.parquet",
            "antifam_all.parquet",
            "donor_labels_clean.parquet",
            "v95_seq_baseline_nonbanned.parquet",
        ]:
            p = SHARED / fn
            out_files[fn] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "extracted_refs": extracted,
            "wave2_profile_rows": w2_counts,
            "metrics": metrics,
            "outputs": out_files,
        }
        with open(SHARED / "ctx_shared_01_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(f"=== DONE ctx_shared_01 in {audit['wall_seconds']}s ===", flush=True)
        print(json.dumps(metrics, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
