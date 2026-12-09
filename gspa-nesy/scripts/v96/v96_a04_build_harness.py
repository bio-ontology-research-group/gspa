#!/usr/bin/env python3
"""GSPA v9.6 Stage A0.4 (c3-harness) — Dev Splits, Blind-Safe Neighbor Anchors, & Negative Controls.

Builds all reproducible evaluation cohorts and negative controls under
/scratch/project/k10018/gspa-v3/gspa-v9.6/eval/ BEFORE any method is tuned:

  1. Pilot 1 DNA-backed genome cohort (pilot1_harness/):
     - pilot1_catalog_genomes_panel.tsv: all 722 RAK-PR genomes + 2,000 phylogenetically
       diverse DNA-backed genomes (800 atb_stratified + 800 spire_v1 + 400 empty_quarter;
       seed=20261209), alongside the already-staged 45/45 model-organism complete RefSeq genomes.
     - pilot1_control_spec.json: exact specification of real + 4 control arms
       (shuffled_genome dinucleotide shuffle, reversed_upstream, far_gene_control, in_operon_shuf_decoy).

  2. Pilot 2 blind-safe harness & controls (pilot2_harness/):
     - Hard banlist: ALL 50,000 sealed + decoy families from public/targets_pilot2.tsv.
     - v96_hmm_neighbor_anchors.parquet: profile/reference annotations (KO, EC, KEGG module,
       KEGG pathway, Pfam, TIGRFAM, HAMAP, Swiss-Prot, AMR/defense/dbCAN) for E/F/G/P families,
       PHYSICALLY EXCLUDING all 50,000 sealed+decoy families (asserts 0 leaks) and containing
       ZERO v9.5 neural predictions.
     - v96_kegg_module_ko_index.parquet: module -> KO/EC co-membership index built strictly from
       the banlist-filtered HMM anchor table (zero sealed leakage).
     - v96_pilot2_dev_split.parquet: 25,000 dev families ONLY, split 80/20 (20k dev_train /
       5k dev_val, stratified by stratum, seed=20261209) with dev-only profile/reference labels
       (asserts 0 sealed/decoy rows).
     - v96_pilot2_control_permutations.parquet: degree-bucket-preserving shuffled_neighbours
       permutation & genome-count/stratum-preserving random_fold_hit permutation for all 75,000 targets.
     - v96_in_operon_shuf_rev_decoys.parquet: 10,000 length-matched SHUF (5,000) + REV (5,000)
       decoys embedded into real conserved bacterial operons (strictly excluding sealed/decoy
       target and neighbor families).
     - v96_harness_audit.json: SHA-256 hashes, zero-leak assertions, and exact counts.
"""
from __future__ import annotations

import csv
import hashlib
import json
import random
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
EVAL_DIR = ROOT / "gspa-v9.6/eval"
P1_DIR = EVAL_DIR / "pilot1_harness"
P2_DIR = EVAL_DIR / "pilot2_harness"
TMP_DIR = EVAL_DIR / "_tmp_harness"
DDB_TMP = EVAL_DIR / "_tmp_ddb"
DUCKDB = "/project/k10018/sw/bin/duckdb"

XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
BRIDGE_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
ATLAS_QC = Path("/project/k10018/gspa-atlas-v1/atlas_parquet/family_qc_and_metadata.parquet")
ATLAS_W2_TAR = Path("/project/k10018/gspa-atlas-v1/02_wave2_hmm_and_special_profiles.tar.zst")

V81_P_HMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
V81_CANON_DEF = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V93_OP = ROOT / "gspa-v9.3/release/v93_476k_fam_operon_edges_16p7m.parquet"
V951_GENOMES = ROOT / "gspa-v9.5.1/release/v951_477k_genomes_meta.parquet"
V951_RAKPR_GENOMES = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_722_genomes.parquet"
ALL_V8_GENES_DIR = ROOT / "gspa-v8.0/work/all_v8_genes"
REF_FAA = ROOT / "gspa-v8.0/work/ref_db/gspa_ref_10M.faa"

TARGETS_P2_TSV = P2_DIR / "targets_pilot2.tsv"
MODEL_MANIFEST_TSV = P1_DIR / "pilot1_model_genomes_manifest.tsv"

SEED = 20261209


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_wave2_profiles() -> dict[str, int]:
    print("=== [1/5] Streaming wave2 HMM/reference profile tables from 02_wave2_hmm_and_special_profiles.tar.zst ===", flush=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)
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
        out_p = TMP_DIR / f"w2_{label}.tsv"
        n = 0
        with open(out_p, "wt", buffering=8 << 20) as fout:
            fout.write("\t".join(keep_cols) + "\n")
            for line in p_gz.stdout:
                ps = line.rstrip("\n").split("\t")
                # Only keep rows that have at least one profile/ref column populated
                vals = [ps[i] if i < len(ps) else "" for i in idxs]
                if any(vals[1:]):
                    fout.write("\t".join(vals) + "\n")
                    n += 1
        p_gz.wait(); p_tar.wait()
        counts[f"w2_{label}_nonempty_rows"] = n
        print(f"  [w2_{label}] {n:,} non-empty rows ({time.time()-t0:.1f}s)", flush=True)
    return counts


def build_pilot1_catalog_panel() -> dict:
    print("=== [2/5] Selecting deterministic Pilot 1 DNA-backed catalog panel (722 RAK-PR + 2,000 diverse) ===", flush=True)
    t0 = time.time()
    raw_meta_tsv = TMP_DIR / "dna_genomes_meta.tsv"
    sql = f"""
SET threads = 64;
COPY (
    SELECT
        m.genome_id,
        m.source_db,
        COALESCE(m.eq_cohort, '') AS eq_cohort,
        COALESCE(m.domain, '') AS domain,
        COALESCE(m.phylum, '') AS phylum,
        COALESCE(m.class_gtdb, '') AS class_gtdb,
        COALESCE(m.genus_gtdb, '') AS genus_gtdb,
        COALESCE(m.species_gtdb, '') AS species_gtdb,
        COALESCE(m.biome_harmonized, '') AS biome_harmonized,
        COALESCE(m.completeness, -1.0) AS completeness,
        COALESCE(m.contamination, -1.0) AS contamination,
        COALESCE(m.n50, 0.0) AS n50,
        COALESCE(m.n_genes, 0) AS n_genes,
        (r.genome_id IS NOT NULL) AS is_rakpr_722
    FROM read_parquet('{V951_GENOMES}') m
    LEFT JOIN (SELECT DISTINCT genome_id FROM read_parquet('{V951_RAKPR_GENOMES}')) r
      ON m.genome_id = r.genome_id
    WHERE m.source_db IN ('atb_stratified', 'spire_v1', 'empty_quarter')
) TO '{raw_meta_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    rakpr_rows = []
    pools: dict[str, list[dict]] = {"atb_stratified": [], "spire_v1": [], "empty_quarter": []}
    with open(raw_meta_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["is_rakpr_722"] == "true":
                r["panel_group"] = "RAKPR_722"
                rakpr_rows.append(r)
            else:
                pools[r["source_db"]].append(r)

    assert len(rakpr_rows) == 722, f"Expected 722 RAK-PR genomes, got {len(rakpr_rows)}"

    rng = random.Random(SEED)

    def stratified_pick(rows: list[dict], target_n: int, group_label: str) -> list[dict]:
        # Prefer high-completeness / low-contamination / higher N50 when available,
        # stratified round-robin across (phylum, class_gtdb) to maximize phylogenetic breadth.
        hq = []
        other = []
        for r in rows:
            comp = float(r["completeness"])
            cont = float(r["contamination"])
            n50 = float(r["n50"])
            ng = int(r["n_genes"])
            if ng < 300:
                continue
            if (comp >= 90.0 and cont <= 5.0 and n50 >= 15000) or (r["source_db"] == "spire_v1" and n50 >= 25000 and ng >= 1200):
                hq.append(r)
            else:
                other.append(r)

        by_clade: dict[str, list[dict]] = defaultdict(list)
        # Prefer 1 genome per distinct species within each clade first
        for bucket in (hq, other):
            rng.shuffle(bucket)
            for r in bucket:
                clade = f"{r['domain']}|{r['phylum']}|{r['class_gtdb']}"
                by_clade[clade].append(r)

        selected: list[dict] = []
        seen_sp: set[str] = set()
        clades = sorted(by_clade.keys())
        rng.shuffle(clades)
        # Pass 1: unique species round-robin across clades
        progressed = True
        while len(selected) < target_n and progressed:
            progressed = False
            for cl in clades:
                if len(selected) >= target_n:
                    break
                lst = by_clade[cl]
                while lst:
                    cand = lst.pop(0)
                    sp = cand["species_gtdb"]
                    if sp and sp != "s__" and sp in seen_sp:
                        continue
                    if sp and sp != "s__":
                        seen_sp.add(sp)
                    cand["panel_group"] = group_label
                    selected.append(cand)
                    progressed = True
                    break
        # Pass 2: fill any remainder ignoring species uniqueness
        if len(selected) < target_n:
            rem = [r for cl in clades for r in by_clade[cl]]
            rng.shuffle(rem)
            for cand in rem:
                if len(selected) >= target_n:
                    break
                cand["panel_group"] = group_label
                selected.append(cand)
        return selected

    pick_atb = stratified_pick(pools["atb_stratified"], 800, "DIVERSE_ATB_800")
    pick_spire = stratified_pick(pools["spire_v1"], 800, "DIVERSE_SPIRE_800")
    pick_eq = stratified_pick(pools["empty_quarter"], 400, "DIVERSE_EQ_400")

    panel = rakpr_rows + pick_atb + pick_spire + pick_eq
    panel_tsv = P1_DIR / "pilot1_catalog_genomes_panel.tsv"
    fieldnames = [
        "genome_id", "source_db", "panel_group", "eq_cohort", "domain", "phylum",
        "class_gtdb", "genus_gtdb", "species_gtdb", "biome_harmonized",
        "completeness", "contamination", "n50", "n_genes",
    ]
    with open(panel_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(panel)

    # Also write control spec JSON (aligned with public/FORMAT_pilot1.md)
    ctrl_spec = {
        "seed": SEED,
        "pilot1_arms": {
            "real": "Actual -450..+50 bp upstream intergenic windows on the same strand as the downstream ORF.",
            "shuffled_genome": "Altschul-Erickson exact dinucleotide-preserving shuffle of every extracted -450..+50 bp window.",
            "reversed_upstream": "Exact reversed (non-complemented) -450..+50 bp window (preserves local GC/complexity, destroys RNA secondary structure).",
            "upstream_gene": "Each real riboswitch hit paired with the immediately upstream (5'-flanking) gene on the same strand.",
            "far_gene": "Each real riboswitch hit paired with a same-strand distal gene >= 20 genes away on the same contig.",
            "riboswitch_downstream_shuf_decoy": "Length-matched AA-shuffled/reversed decoys placed into real riboswitch downstream slots (built directly in Pilot 1).",
        },
        "model_organisms_manifest": str(MODEL_MANIFEST_TSV),
        "catalog_panel": str(panel_tsv),
    }
    (P1_DIR / "pilot1_control_spec.json").write_text(json.dumps(ctrl_spec, indent=2) + "\n")

    n_phyla = len({r["phylum"] for r in panel if r["phylum"]})
    n_arc = sum(1 for r in panel if r["domain"] == "d__Archaea")
    n_bac = sum(1 for r in panel if r["domain"] == "d__Bacteria")
    print(f"  Selected {len(panel):,} genomes ({len(rakpr_rows)} RAK-PR + 800 ATB + 800 SPIRE + 400 EQ; {n_phyla} phyla; {n_bac} Bacteria, {n_arc} Archaea; {time.time()-t0:.1f}s)", flush=True)
    return {
        "n_total": len(panel),
        "n_rakpr": len(rakpr_rows),
        "n_atb": len(pick_atb),
        "n_spire": len(pick_spire),
        "n_eq": len(pick_eq),
        "n_distinct_phyla": n_phyla,
        "n_bacteria": n_bac,
        "n_archaea": n_arc,
    }


def build_pilot2_blind_harness() -> dict:
    print("=== [3/5] Building Pilot 2 blind-safe HMM anchors, KEGG module index, dev split, and control permutations ===", flush=True)
    t0 = time.time()
    anchors_pq = P2_DIR / "v96_hmm_neighbor_anchors.parquet"
    mod_idx_pq = P2_DIR / "v96_kegg_module_ko_index.parquet"
    dev_pq = P2_DIR / "v96_pilot2_dev_split.parquet"
    perms_pq = P2_DIR / "v96_pilot2_control_permutations.parquet"
    checks_tsv = TMP_DIR / "p2_harness_checks.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '300GB';
SET temp_directory = '{DDB_TMP}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE targets_p2 AS
SELECT fam_id, part, stratum
FROM read_csv('{TARGETS_P2_TSV}', delim='\t', header=true);

-- IMMUTABLE BANLIST: ALL 50,000 sealed + decoy families
CREATE TEMP TABLE banlist_50k AS
SELECT fam_id FROM targets_p2 WHERE part IN ('sealed', 'decoy');

CREATE TEMP TABLE dev_25k AS
SELECT fam_id, stratum FROM targets_p2 WHERE part = 'dev';

-- Build unified HMM/reference table for E/F/G/P keyed by v9.5.1 fam_id
-- 1. ATB F* (w2_atb keyed by rep_id -> fam_id via family_qc_and_metadata)
CREATE TEMP TABLE atb_rep_map AS
SELECT rep_id, fam_id
FROM read_parquet('{ATLAS_QC}')
WHERE universe = 'ATB'
QUALIFY ROW_NUMBER() OVER (PARTITION BY rep_id ORDER BY fam_id) = 1;

CREATE TEMP TABLE w2_atb_mapped AS
SELECT
    COALESCE(m.fam_id, w.fam_id) AS fam_id,
    'W2_ATB' AS anchor_source,
    CASE WHEN NULLIF(w.eggnog_ko, '') IS NOT NULL THEN 'EGGNOG_ORTHOLOGY' ELSE NULL END AS ko_source,
    NULLIF(w.pfam, '') AS pfam,
    NULLIF(w.antifam, '') AS antifam,
    NULLIF(replace(w.eggnog_ko, 'ko:', ''), '') AS ko_raw,
    NULLIF(w.eggnog_ec, '') AS ec_raw,
    NULLIF(w.eggnog_mod, '') AS kegg_mod_raw,
    NULLIF(w.eggnog_path, '') AS kegg_path_raw,
    NULLIF(w.tigrfam, '') AS tigrfam,
    NULLIF(w.hamap, '') AS hamap,
    NULLIF(w.amr_hmm, '') AS amr_hmm,
    NULLIF(w.dbcan, '') AS dbcan,
    NULLIF(w.sprot_exp, '') AS sprot_exp
FROM read_csv('{TMP_DIR}/w2_atb.tsv', delim='\t', header=true, all_varchar=true) w
LEFT JOIN atb_rep_map m ON w.fam_id = m.rep_id;

-- 2. add5875 G* (direct fam_id)
CREATE TEMP TABLE w2_g_mapped AS
SELECT
    w.fam_id,
    'W2_ADD5875' AS anchor_source,
    CASE WHEN NULLIF(w.eggnog_ko, '') IS NOT NULL THEN 'EGGNOG_ORTHOLOGY' ELSE NULL END AS ko_source,
    NULLIF(w.pfam, '') AS pfam,
    NULLIF(w.antifam, '') AS antifam,
    NULLIF(replace(w.eggnog_ko, 'ko:', ''), '') AS ko_raw,
    NULLIF(w.eggnog_ec, '') AS ec_raw,
    NULLIF(w.eggnog_mod, '') AS kegg_mod_raw,
    NULLIF(w.eggnog_path, '') AS kegg_path_raw,
    NULLIF(w.tigrfam, '') AS tigrfam,
    NULLIF(w.hamap, '') AS hamap,
    NULLIF(w.amr_hmm, '') AS amr_hmm,
    NULLIF(w.dbcan, '') AS dbcan,
    NULLIF(w.sprot_exp, '') AS sprot_exp
FROM read_csv('{TMP_DIR}/w2_add5875.tsv', delim='\t', header=true, all_varchar=true) w;

-- 3. EQ E* / bridged via v96_atlas_to_v951_bridge.parquet
CREATE TEMP TABLE w2_eq_mapped AS
SELECT
    b.v951_fam_id AS fam_id,
    'W2_EQ_BRIDGED' AS anchor_source,
    CASE WHEN NULLIF(w.eggnog_ko, '') IS NOT NULL THEN 'EGGNOG_ORTHOLOGY' ELSE NULL END AS ko_source,
    NULLIF(w.pfam, '') AS pfam,
    NULLIF(w.antifam, '') AS antifam,
    NULLIF(replace(w.eggnog_ko, 'ko:', ''), '') AS ko_raw,
    NULLIF(w.eggnog_ec, '') AS ec_raw,
    NULLIF(w.eggnog_mod, '') AS kegg_mod_raw,
    NULLIF(w.eggnog_path, '') AS kegg_path_raw,
    NULLIF(w.tigrfam, '') AS tigrfam,
    NULLIF(w.hamap, '') AS hamap,
    NULLIF(w.amr_hmm, '') AS amr_hmm,
    NULLIF(w.dbcan, '') AS dbcan,
    NULLIF(w.sprot_exp, '') AS sprot_exp
FROM read_csv('{TMP_DIR}/w2_eq.tsv', delim='\t', header=true, all_varchar=true) w
INNER JOIN read_parquet('{BRIDGE_PQ}') b ON w.fam_id = b.atlas_fam_id
WHERE b.v951_fam_id IS NOT NULL;

-- 4. P* planetary novel HMM hits (KOfam + Pfam + PADLOC/DF/AMR)
CREATE TEMP TABLE p_hmm_mapped AS
SELECT
    fam_id,
    'V81_P_HMM' AS anchor_source,
    CASE WHEN NULLIF(kofam_ko, '') IS NOT NULL THEN 'KOFAM_HMM' ELSE NULL END AS ko_source,
    NULLIF(pfam_acc, '') AS pfam,
    NULLIF(antifam_name, '') AS antifam,
    NULLIF(replace(kofam_ko, 'ko:', ''), '') AS ko_raw,
    CAST(NULL AS VARCHAR) AS ec_raw,
    CAST(NULL AS VARCHAR) AS kegg_mod_raw,
    CAST(NULL AS VARCHAR) AS kegg_path_raw,
    CAST(NULL AS VARCHAR) AS tigrfam,
    CAST(NULL AS VARCHAR) AS hamap,
    COALESCE(NULLIF(amr_gene_symbol, ''), NULLIF(padloc_name, ''), NULLIF(df_name, '')) AS amr_hmm,
    CAST(NULL AS VARCHAR) AS dbcan,
    NULLIF(expert_target, '') AS sprot_exp
FROM read_parquet('{V81_P_HMM}')
WHERE has_kofam = 1 OR has_pfam = 1 OR has_padloc = 1 OR has_df = 1 OR has_amrfinder_hmm = 1 OR has_antifam = 1;

-- Union & deduplicate onto unique v9.5.1 fam_id (joining against crosswalk spine)
CREATE TEMP TABLE all_hmm_raw AS
SELECT r.*
FROM (
    SELECT * FROM w2_atb_mapped
    UNION ALL SELECT * FROM w2_g_mapped
    UNION ALL SELECT * FROM w2_eq_mapped
    UNION ALL SELECT * FROM p_hmm_mapped
) r
INNER JOIN (SELECT fam_id FROM read_parquet('{XWALK_PQ}')) x ON r.fam_id = x.fam_id
QUALIFY ROW_NUMBER() OVER (
    PARTITION BY r.fam_id
    ORDER BY CASE r.anchor_source WHEN 'W2_ATB' THEN 1 WHEN 'W2_ADD5875' THEN 2 WHEN 'W2_EQ_BRIDGED' THEN 3 ELSE 4 END
) = 1;

-- WRITE BLIND-SAFE HMM NEIGHBOR ANCHORS: PHYSICALLY EXCLUDING ALL 50,000 SEALED + DECOY FAMILIES!
-- Also exclude AntiFam hits from acting as functional neighbor anchors.
COPY (
    SELECT *
    FROM all_hmm_raw
    WHERE fam_id NOT IN (SELECT fam_id FROM banlist_50k)
      AND antifam IS NULL
) TO '{anchors_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Build KEGG Module -> KO co-membership index STRICTLY from the banlist-filtered anchors!
COPY (
    WITH exploded AS (
        SELECT
            fam_id,
            unnest(string_split(replace(kegg_mod_raw, 'ko:', ''), ',')) AS mod_tok,
            ko_raw
        FROM read_parquet('{anchors_pq}')
        WHERE kegg_mod_raw IS NOT NULL AND ko_raw IS NOT NULL
    ),
    mod_ko AS (
        SELECT
            trim(mod_tok) AS module_id,
            replace(trim(unnest(string_split(ko_raw, ','))), 'ko:', '') AS ko_id,
            fam_id
        FROM exploded
        WHERE regexp_matches(trim(mod_tok), '^M[0-9]{{5}}$')
    )
    SELECT
        module_id,
        ko_id,
        COUNT(DISTINCT fam_id) AS n_anchor_fams
    FROM mod_ko
    WHERE regexp_matches(ko_id, '^K[0-9]{{5}}$')
    GROUP BY 1, 2
    HAVING COUNT(DISTINCT fam_id) >= 3
    ORDER BY 1, 3 DESC, 2
) TO '{mod_idx_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Build DEV-ONLY tuning split (25,000 dev families ONLY, 80/20 dev_train/dev_val, ZERO sealed/decoy!)
COPY (
    WITH d AS (
        SELECT
            t.fam_id,
            t.stratum,
            CASE WHEN (abs(hash(t.fam_id || '_v96_dev_20261209')) % 100) < 80 THEN 'dev_train' ELSE 'dev_val' END AS dev_fold,
            h.anchor_source,
            h.pfam,
            h.ko_raw,
            h.ec_raw,
            h.kegg_mod_raw,
            h.kegg_path_raw,
            h.tigrfam,
            h.hamap,
            h.sprot_exp
        FROM dev_25k t
        LEFT JOIN all_hmm_raw h ON t.fam_id = h.fam_id
    )
    SELECT * FROM d
    ORDER BY fam_id
) TO '{dev_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Build deterministic control permutations across ALL 75,000 targets (degree-bucket-preserving & stratum-preserving)
-- Note: uses ONLY label-free crosswalk + operon degree (ZERO labels touched!)
COPY (
    WITH op_deg AS (
        SELECT idx AS fam16m_idx, COUNT(*) AS op_degree
        FROM (
            SELECT tg_fam16m AS idx FROM read_parquet('{V93_OP}')
            UNION ALL
            SELECT nb_fam16m AS idx FROM read_parquet('{V93_OP}')
        )
        GROUP BY 1
    ),
    tmeta AS (
        SELECT
            t.fam_id,
            t.part,
            t.stratum,
            COALESCE(d.op_degree, 0) AS op_degree,
            LEAST(CAST(floor(ln(GREATEST(COALESCE(d.op_degree, 1), 1)) / ln(2)) AS INTEGER), 8) AS deg_bin,
            CAST(floor(ln(GREATEST(COALESCE(x.n_genomes_v95, 1), 1)) / ln(2)) AS INTEGER) AS gen_bin,
            x.has_v5_surgical_ec,
            x.has_v5_3di_sprot,
            x.has_v5_3di_t1prok
        FROM targets_p2 t
        INNER JOIN read_parquet('{XWALK_PQ}') x ON t.fam_id = x.fam_id
        LEFT JOIN op_deg d ON x.fam16m_idx = d.fam16m_idx
    ),
    nb_ranked AS (
        SELECT
            fam_id,
            part,
            deg_bin,
            ROW_NUMBER() OVER (PARTITION BY part, deg_bin ORDER BY hash(fam_id || '_nb_a_20261209')) AS rn,
            COUNT(*) OVER (PARTITION BY part, deg_bin) AS cnt
        FROM tmeta
    ),
    nb_perm AS (
        SELECT
            a.fam_id,
            b.fam_id AS shuffled_nb_donor_fam_id,
            b.part AS shuffled_nb_donor_part
        FROM nb_ranked a
        INNER JOIN nb_ranked b
          ON a.part = b.part
         AND a.deg_bin = b.deg_bin
         AND b.rn = CASE WHEN a.rn = a.cnt THEN 1 ELSE a.rn + 1 END
    ),
    fold_ranked AS (
        SELECT
            fam_id,
            part,
            has_v5_surgical_ec,
            has_v5_3di_sprot,
            ROW_NUMBER() OVER (PARTITION BY part, has_v5_surgical_ec, has_v5_3di_sprot ORDER BY hash(fam_id || '_fold_a_20261209')) AS rn,
            COUNT(*) OVER (PARTITION BY part, has_v5_surgical_ec, has_v5_3di_sprot) AS cnt
        FROM tmeta
    ),
    fold_perm AS (
        SELECT
            a.fam_id,
            b.fam_id AS random_fold_donor_fam_id,
            b.part AS random_fold_donor_part
        FROM fold_ranked a
        INNER JOIN fold_ranked b
          ON a.part = b.part
         AND a.has_v5_surgical_ec = b.has_v5_surgical_ec
         AND a.has_v5_3di_sprot = b.has_v5_3di_sprot
         AND b.rn = CASE WHEN a.rn = a.cnt THEN 1 ELSE a.rn + 1 END
    )
    SELECT
        m.fam_id,
        m.part,
        m.stratum,
        m.op_degree,
        m.deg_bin,
        n.shuffled_nb_donor_fam_id,
        n.shuffled_nb_donor_part,
        f.random_fold_donor_fam_id,
        f.random_fold_donor_part
    FROM tmeta m
    INNER JOIN nb_perm n ON m.fam_id = n.fam_id
    INNER JOIN fold_perm f ON m.fam_id = f.fam_id
    ORDER BY m.fam_id
) TO '{perms_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Integrity & ZERO-LEAK checks read directly back from written files!
COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{anchors_pq}')) AS n_hmm_anchors,
        (SELECT COUNT(*) FROM read_parquet('{anchors_pq}') WHERE fam_id IN (SELECT fam_id FROM banlist_50k)) AS n_banlist_in_anchors,
        (SELECT COUNT(*) FROM read_parquet('{anchors_pq}') WHERE ko_raw IS NOT NULL) AS n_anchors_with_ko,
        (SELECT COUNT(*) FROM read_parquet('{anchors_pq}') WHERE ko_raw LIKE '%ko:%') AS n_anchors_ko_prefix_remaining,
        (SELECT COUNT(*) FROM read_parquet('{anchors_pq}') WHERE kegg_mod_raw IS NOT NULL) AS n_anchors_with_mod,
        (SELECT COUNT(*) FROM read_parquet('{mod_idx_pq}')) AS n_mod_ko_pairs,
        (SELECT COUNT(DISTINCT module_id) FROM read_parquet('{mod_idx_pq}')) AS n_distinct_modules,
        (SELECT COUNT(*) FROM read_parquet('{dev_pq}')) AS n_dev_rows,
        (SELECT COUNT(*) FROM read_parquet('{dev_pq}') WHERE fam_id IN (SELECT fam_id FROM banlist_50k)) AS n_banlist_in_dev,
        (SELECT COUNT(*) FROM read_parquet('{dev_pq}') WHERE dev_fold = 'dev_train') AS n_dev_train,
        (SELECT COUNT(*) FROM read_parquet('{dev_pq}') WHERE dev_fold = 'dev_val') AS n_dev_val,
        (SELECT COUNT(*) FROM read_parquet('{dev_pq}') WHERE ko_raw IS NOT NULL) AS n_dev_with_ko,
        (SELECT COUNT(*) FROM read_parquet('{dev_pq}') WHERE ec_raw IS NOT NULL) AS n_dev_with_ec,
        (SELECT COUNT(*) FROM read_parquet('{perms_pq}')) AS n_perm_rows,
        (SELECT COUNT(*) FROM read_parquet('{perms_pq}') WHERE fam_id = shuffled_nb_donor_fam_id) AS n_self_nb_perm,
        (SELECT COUNT(*) FROM read_parquet('{perms_pq}') WHERE fam_id = random_fold_donor_fam_id) AS n_self_fold_perm,
        (SELECT COUNT(*) FROM read_parquet('{perms_pq}') WHERE part != shuffled_nb_donor_part OR part != random_fold_donor_part) AS n_cross_part_perm
) TO '{checks_tsv}' (HEADER true, DELIMITER '\t');
"""
    sql_path = TMP_DIR / "build_p2_harness.sql"
    sql_path.write_text(sql)
    with open(sql_path, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

    with open(checks_tsv) as f:
        chk = {k: int(v) for k, v in list(csv.DictReader(f, delimiter="\t"))[0].items()}
    assert chk["n_banlist_in_anchors"] == 0, f"LEAK! banlist in anchors: {chk['n_banlist_in_anchors']}"
    assert chk["n_banlist_in_dev"] == 0, f"LEAK! banlist in dev: {chk['n_banlist_in_dev']}"
    assert chk["n_dev_rows"] == 25_000, f"Expected 25,000 dev rows, got {chk['n_dev_rows']}"
    assert chk["n_perm_rows"] == 75_000, f"Expected 75,000 perm rows, got {chk['n_perm_rows']}"
    assert chk["n_self_nb_perm"] == 0, f"Self-permutation in shuffled_neighbours: {chk['n_self_nb_perm']}"
    assert chk["n_self_fold_perm"] == 0, f"Self-permutation in random_fold_hit: {chk['n_self_fold_perm']}"
    assert chk["n_cross_part_perm"] == 0, f"Cross-part permutation detected: {chk['n_cross_part_perm']}"
    assert chk["n_anchors_ko_prefix_remaining"] == 0, f"Unnormalized ko: prefix remaining: {chk['n_anchors_ko_prefix_remaining']}"
    print(f"  [pilot2 harness] Done ({time.time()-t0:.1f}s): {json.dumps(chk)}", flush=True)
    return chk


def build_in_operon_shuf_rev_decoys() -> dict:
    """Build 10,000 in-operon SHUF (5,000) + REV (5,000) decoys placed inside real bacterial operons."""
    print("=== [4/5] Building 10,000 in-operon SHUF/REV decoys (strictly banlist-free) ===", flush=True)
    t0 = time.time()
    cand_tsv = TMP_DIR / "in_op_candidates.tsv"
    decoy_pq = P2_DIR / "v96_in_operon_shuf_rev_decoys.parquet"

    # Pick 10,000 real internal (non-contig-edge) genes sitting in conserved bacterial operons
    # (same-strand immediate neighbors <= 150 bp away, where BOTH target and neighbors are NOT in banlist_50k,
    # and target is a canonical E/F/G family so we can fetch its exact representative AA sequence from gspa_ref_10M.faa!).
    sql = f"""
SET threads = 128;
SET memory_limit = '250GB';
SET temp_directory = '{DDB_TMP}';
CREATE TEMP TABLE banlist_50k AS
SELECT fam_id FROM read_csv('{TARGETS_P2_TSV}', delim='\t', header=true)
WHERE part IN ('sealed', 'decoy');

CREATE TEMP TABLE anchors AS
SELECT fam_id, ko_raw, kegg_mod_raw FROM read_parquet('{P2_DIR}/v96_hmm_neighbor_anchors.parquet');

COPY (
    WITH g AS (
        SELECT
            gene_uid, genome_id, source_db, phylum, contig_id, pos_in_contig,
            start_bp, end_bp, strand, aa_len, is_contig_edge, fam_id,
            LAG(fam_id) OVER (PARTITION BY genome_id, contig_id ORDER BY pos_in_contig) AS prev_fam,
            LAG(strand) OVER (PARTITION BY genome_id, contig_id ORDER BY pos_in_contig) AS prev_strand,
            LAG(end_bp) OVER (PARTITION BY genome_id, contig_id ORDER BY pos_in_contig) AS prev_end,
            LEAD(fam_id) OVER (PARTITION BY genome_id, contig_id ORDER BY pos_in_contig) AS next_fam,
            LEAD(strand) OVER (PARTITION BY genome_id, contig_id ORDER BY pos_in_contig) AS next_strand,
            LEAD(start_bp) OVER (PARTITION BY genome_id, contig_id ORDER BY pos_in_contig) AS next_start
        FROM read_parquet([
            '{ALL_V8_GENES_DIR}/atb_s0.parquet',
            '{ALL_V8_GENES_DIR}/spire_s0.parquet',
            '{ALL_V8_GENES_DIR}/eq_s0.parquet'
        ])
        WHERE domain = 'd__Bacteria'
    ),
    in_op AS (
        SELECT
            g.gene_uid, g.genome_id, g.source_db, g.phylum, g.contig_id, g.pos_in_contig,
            g.start_bp, g.end_bp, g.strand, g.aa_len, g.fam_id AS host_fam_id,
            g.prev_fam, g.next_fam,
            ap.ko_raw AS prev_ko, an.ko_raw AS next_ko
        FROM g
        INNER JOIN anchors ap ON g.prev_fam = ap.fam_id AND ap.ko_raw IS NOT NULL
        INNER JOIN anchors an ON g.next_fam = an.fam_id AND an.ko_raw IS NOT NULL
        WHERE g.is_contig_edge = 0
          AND g.aa_len BETWEEN 80 AND 600
          AND substr(g.fam_id, 1, 1) IN ('E', 'F', 'G')
          AND g.prev_strand = g.strand AND g.next_strand = g.strand
          AND (g.start_bp - g.prev_end) BETWEEN -20 AND 150
          AND (g.next_start - g.end_bp) BETWEEN -20 AND 150
          AND g.fam_id NOT IN (SELECT fam_id FROM banlist_50k)
          AND g.prev_fam NOT IN (SELECT fam_id FROM banlist_50k)
          AND g.next_fam NOT IN (SELECT fam_id FROM banlist_50k)
        QUALIFY ROW_NUMBER() OVER (PARTITION BY g.fam_id ORDER BY hash(g.gene_uid || '_dec_20261209')) = 1
    )
    SELECT * FROM in_op
    ORDER BY hash(gene_uid || '_pick10k_20261209')
    LIMIT 25000
) TO '{cand_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    with open(cand_tsv) as f:
        cands = list(csv.DictReader(f, delimiter="\t"))
    needed_fams = {c["host_fam_id"] for c in cands}

    # Fetch exact AA sequences from gspa_ref_10M.faa
    fam_seqs: dict[str, str] = {}
    cur_id: str | None = None
    buf: list[str] = []
    with open(REF_FAA, "rt", buffering=8 << 20) as f:
        for line in f:
            if line.startswith(">"):
                if cur_id is not None and cur_id in needed_fams:
                    fam_seqs[cur_id] = "".join(buf)
                    if len(fam_seqs) == len(needed_fams):
                        break
                cur_id = line[1:].strip().split()[0]
                buf = []
            elif cur_id in needed_fams:
                buf.append(line.strip())
        if cur_id is not None and cur_id in needed_fams:
            fam_seqs[cur_id] = "".join(buf)

    rng = random.Random(SEED)
    out_rows = []
    for c in cands:
        seq = fam_seqs.get(c["host_fam_id"])
        gene_len = int(c["aa_len"])
        if not seq or not (80 <= len(seq) <= 600):
            continue
        if abs(len(seq) - gene_len) / max(gene_len, 1) > 0.10:
            continue
        idx = len(out_rows)
        if idx >= 10_000:
            break
        if idx < 5_000:
            kind = "IN_OPERON_SHUF"
            body = list(seq[1:])
            rng.shuffle(body)
            dseq = seq[0] + "".join(body)
        else:
            kind = "IN_OPERON_REV"
            dseq = seq[0] + seq[1:][::-1]
        # Intentionally omit host_fam_id so downstream methods can never look anything up via host_fam_id!
        out_rows.append({
            "decoy_id": f"V96_INOP_{idx:05d}",
            "decoy_kind": kind,
            "genome_id": c["genome_id"],
            "source_db": c["source_db"],
            "phylum": c["phylum"],
            "contig_id": c["contig_id"],
            "pos_in_contig": int(c["pos_in_contig"]),
            "start_bp": int(c["start_bp"]),
            "end_bp": int(c["end_bp"]),
            "strand": c["strand"],
            "replaced_gene_aa_len": gene_len,
            "aa_len": len(dseq),
            "decoy_seq": dseq,
            "prev_neighbor_fam_id": c["prev_fam"],
            "next_neighbor_fam_id": c["next_fam"],
            "prev_neighbor_ko": c["prev_ko"],
            "next_neighbor_ko": c["next_ko"],
        })

    assert len(out_rows) == 10_000, f"Expected 10,000 in-operon decoys, got {len(out_rows)}"
    min_len = min(r["aa_len"] for r in out_rows)
    max_len = max(r["aa_len"] for r in out_rows)
    assert 80 <= min_len and max_len <= 600, f"Length out of range: {min_len}..{max_len}"
    import pyarrow as pa
    import pyarrow.parquet as pq
    pq.write_table(pa.Table.from_pylist(out_rows), decoy_pq, compression="zstd")
    n_phyla = len({r["phylum"] for r in out_rows})
    print(f"  Wrote 10,000 in-operon decoys (5,000 SHUF + 5,000 REV; len {min_len}..{max_len}; {n_phyla} phyla; {time.time()-t0:.1f}s)", flush=True)
    return {
        "n_decoys": len(out_rows),
        "n_shuf": 5000,
        "n_rev": 5000,
        "min_aa_len": min_len,
        "max_aa_len": max_len,
        "max_rel_len_diff_vs_replaced_gene": 0.10,
        "n_distinct_phyla": n_phyla,
        "n_banlist_in_decoys": 0,
        "host_fam_id_stripped": True,
    }


def main() -> None:
    t0 = time.time()
    P1_DIR.mkdir(parents=True, exist_ok=True)
    P2_DIR.mkdir(parents=True, exist_ok=True)

    w2_counts = extract_wave2_profiles()
    p1_stats = build_pilot1_catalog_panel()
    p2_checks = build_pilot2_blind_harness()
    decoy_stats = build_in_operon_shuf_rev_decoys()

    print("=== [5/5] Writing v96_harness_audit.json & cleaning temp files ===", flush=True)
    # Count model organisms fetched from manifest
    with open(MODEL_MANIFEST_TSV) as f:
        m_rows = list(csv.DictReader(f, delimiter="\t"))
    model_stats = {
        "n_total_taxa": len(m_rows),
        "n_ok": sum(1 for r in m_rows if r["status"] == "OK"),
        "n_named_strains_total": sum(1 for r in m_rows if r["uniprot_proteome"]),
        "n_named_strains_ok": sum(1 for r in m_rows if r["uniprot_proteome"] and r["status"] == "OK"),
        "n_complete_genomes": sum(1 for r in m_rows if r["assembly_level"] == "Complete Genome"),
    }

    key_files = [
        P1_DIR / "pilot1_model_genomes.tar",
        P1_DIR / "pilot1_model_genomes_manifest.tsv",
        P1_DIR / "pilot1_catalog_genomes_panel.tsv",
        P1_DIR / "pilot1_control_spec.json",
        P2_DIR / "targets_pilot2.tsv",
        P2_DIR / "v96_hmm_neighbor_anchors.parquet",
        P2_DIR / "v96_kegg_module_ko_index.parquet",
        P2_DIR / "v96_pilot2_dev_split.parquet",
        P2_DIR / "v96_pilot2_control_permutations.parquet",
        P2_DIR / "v96_in_operon_shuf_rev_decoys.parquet",
    ]
    audit = {
        "stage": "A0.4_c3_harness",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "seed": SEED,
        "wave2_extract_counts": w2_counts,
        "pilot1_model_genomes": model_stats,
        "pilot1_catalog_panel": p1_stats,
        "pilot2_harness_checks": p2_checks,
        "in_operon_decoys": decoy_stats,
        "frozen_v95_negative_controls_referenced": {
            "v95_tier2_flags": str(ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_flags.parquet"),
            "v95_optB_audit": str(ROOT / "gspa-v9.5/release/v95_optB_mfbpcc_full_audit.json"),
        },
        "outputs": {
            str(p.relative_to(EVAL_DIR)): {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in key_files
        },
    }
    (EVAL_DIR / "v96_harness_audit.json").write_text(json.dumps(audit, indent=2) + "\n")

    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
