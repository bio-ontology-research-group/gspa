#!/usr/bin/env python3
"""GSPA v9.6 Stage A0.1 — Planetary Family-ID Crosswalk Builder (100% Label-Free).

Reconciles ALL 140,259,530 v9.5.1 catalog IDs (E/F/G/P/g0/p0/m0/q0/a0/R/rk) against:
  - Representative sequence MD5s (E/F/G from gspa_ref_10M.faa, P from planetary_novel_P_reps.faa.gz)
  - gspa-atlas-v1 (family_qc_and_metadata.parquet + eq_native_identity_crosswalk.tsv.gz)
  - Spacedust68 / setDB (setdb_fam_seqids.parquet, reps_genes_meta.tsv.gz, shaheen_matched_3di.tsv.gz)
  - ATB 5.28M 3Di (orix_atb_5.28M_3di.tsv.gz)
  - Spacedust conserved units (step5_units, step6_struct, step15_all_species, atlas all8672_sd2)
  - Foldseek / 3Di structure hits (v5_a1_planetary_3di_vs_sprot, v5_a1_planetary_3di_vs_t1prok,
    v5_c1_surgical_foldseek_ec, v72_new_t1prok3di_calls)
  - ESMFold / Boltz / AFDB tables (v81_esmfold_dark_monomers_3d_fel, v81_boltz10k_deep_msa_complexes,
    v81_afdb214M_top20k_benchmark)
  - Operon graphs (v93_476k_fam_operon_edges_16p7m, v951_eq_rakpr_operon_edges)

Strictly label-free: includes ZERO functional or v9.5.1 prediction columns so it is 100%
safe to use across dev and sealed evaluations.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/a01_crosswalk"
TMP_DIR = OUT_DIR / "_tmp"
DDB_TMP = OUT_DIR / "_tmp_ddb"
DUCKDB = "/project/k10018/sw/bin/duckdb"

V95_CORE = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_flags.parquet"
V95_T1 = ROOT / "gspa-v9.5/release/v95_tier1_38p35m_family_flags.parquet"
V95_T2 = ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_flags.parquet"
V951_RK = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_flags.parquet"

REF_FAA = ROOT / "gspa-v8.0/work/ref_db/gspa_ref_10M.faa"
P_FAA_GZ = ROOT / "gspa-v8.0/work/planetary_novel_P_reps.faa.gz"

ATLAS_DIR = Path("/project/k10018/gspa-atlas-v1")
ATLAS_QC = ATLAS_DIR / "atlas_parquet/family_qc_and_metadata.parquet"
ATLAS_T01 = ATLAS_DIR / "01_targets_8672_reps.tar.zst"
ATLAS_T04 = ATLAS_DIR / "04_spacedust_struct_all8672.tar.zst"

SETDB_MAP = ROOT / "gspa-ml-v4/work/d8_pmsa/setdb_fam_seqids.parquet"
ATB_3DI_GZ = ROOT / "gspa-ml-v4/work/fold3d/raw/in/orix_atb_5.28M_3di.tsv.gz"

SD68 = ROOT / "family-evidence-spacedust68/work"
REPS_META_GZ = SD68 / "reps_genes_meta.tsv.gz"
SHAHEEN_3DI_GZ = SD68 / "shaheen_matched_3di.tsv.gz"
SD_STEP5 = SD68 / "step5_units/units_strict.tsv.gz"
SD_STEP6 = SD68 / "step6_struct/units_out/comb_units_strict.tsv.gz"
SD_STEP15 = SD68 / "step15_all_species/units_out/rebuilt_all_species_units_strict.tsv.gz"

V5_SPROT = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet"
V5_T1PROK = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet"
V5_EC = ROOT / "gspa-ml-v5/out/v5_c1_surgical_foldseek_ec.parquet"
V72_3DI = ROOT / "gspa-v7.2/release/v72_new_t1prok3di_calls.parquet"
V81_ESM = ROOT / "gspa-v8.1/release/v81_esmfold_dark_monomers_3d_fel.parquet"
V81_BOLTZ = ROOT / "gspa-v8.1/release/v81_boltz10k_deep_msa_complexes.parquet"
V81_AFDB = ROOT / "gspa-v8.1/release/v81_afdb214M_top20k_benchmark.parquet"
V93_OP = ROOT / "gspa-v9.3/release/v93_476k_fam_operon_edges_16p7m.parquet"
V951_OP = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_operon_edges.parquet"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def hash_fasta_to_tsv(src: Path, out_tsv: Path, gzipped: bool) -> int:
    t0 = time.time()
    n = 0
    if gzipped:
        p = subprocess.Popen(["pigz", "-dc", "-p", "16", str(src)], stdout=subprocess.PIPE, text=True, bufsize=8 << 20)
        stream = p.stdout
    else:
        p = None
        stream = open(src, "rt", buffering=8 << 20)

    assert stream is not None
    cur_id: str | None = None
    buf: list[str] = []
    with open(out_tsv, "wt", buffering=8 << 20) as fout:
        for line in stream:
            if line.startswith(">"):
                if cur_id is not None:
                    seq = "".join(buf).upper().encode("ascii")
                    fout.write(f"{cur_id}\t{hashlib.md5(seq).hexdigest()}\n")
                    n += 1
                cur_id = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur_id is not None:
            seq = "".join(buf).upper().encode("ascii")
            fout.write(f"{cur_id}\t{hashlib.md5(seq).hexdigest()}\n")
            n += 1

    if p is not None:
        stream.close()
        rc = p.wait()
        if rc != 0:
            raise RuntimeError(f"pigz failed on {src}: rc={rc}")
    else:
        stream.close()
    print(f"  [md5] {src.name}: {n:,} seqs ({time.time()-t0:.1f}s)", flush=True)
    return n


def extract_spacedust_fams(stream, out_tsv: Path, label: str) -> int:
    t0 = time.time()
    fams: set[str] = set()
    header = next(stream, None)
    assert header is not None
    cols = header.rstrip("\n").split("\t")
    idx = cols.index("our family ids")
    for line in stream:
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= idx:
            continue
        raw = parts[idx].strip()
        if not raw:
            continue
        for tok in raw.split(","):
            tok = tok.strip()
            if tok:
                fams.add(tok)
    with open(out_tsv, "wt", buffering=4 << 20) as fout:
        for fid in sorted(fams):
            fout.write(fid + "\n")
    print(f"  [spacedust] {label}: {len(fams):,} distinct fam_ids ({time.time()-t0:.1f}s)", flush=True)
    return len(fams)


def extract_intermediates() -> dict[str, int]:
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)
    stats: dict[str, int] = {}

    if (TMP_DIR / "sd_all8672_fams.tsv").exists() and (TMP_DIR / "p_md5.tsv").exists():
        print("=== [1-2/4] Reusing already-extracted intermediates in _tmp/ ===", flush=True)
        for k, fn in [
            ("efg_md5_rows", "efg_md5.tsv"),
            ("p_md5_rows", "p_md5.tsv"),
            ("eq_native_xwalk_lines", "eq_native_xwalk.tsv"),
            ("reps_genes_meta_rows", "reps_seqid_meta.tsv"),
            ("shaheen_matched_3di_rows", "shaheen_3di_md5.tsv"),
            ("orix_atb_3di_rows", "atb_3di_keys.tsv"),
            ("sd_step5_fams", "sd_step5_fams.tsv"),
            ("sd_step6_fams", "sd_step6_fams.tsv"),
            ("sd_step15_fams", "sd_step15_fams.tsv"),
            ("sd_atlas_all8672_fams", "sd_all8672_fams.tsv"),
        ]:
            n_lines = sum(1 for _ in open(TMP_DIR / fn, "rb"))
            if fn in {"eq_native_xwalk.tsv", "reps_seqid_meta.tsv", "atb_3di_keys.tsv"}:
                n_lines -= 1
            stats[k] = n_lines
        return stats

    print("=== [1/4] Computing representative AA MD5s (E/F/G + P) ===", flush=True)
    stats["efg_md5_rows"] = hash_fasta_to_tsv(REF_FAA, TMP_DIR / "efg_md5.tsv", gzipped=False)
    stats["p_md5_rows"] = hash_fasta_to_tsv(P_FAA_GZ, TMP_DIR / "p_md5.tsv", gzipped=True)

    print("=== [2/4] Extracting EQ native crosswalk, reps_genes_meta, 3Di keys, and Spacedust unit sets ===", flush=True)
    # 2a. eq_native_identity_crosswalk.tsv.gz
    t0 = time.time()
    p_tar = subprocess.Popen(
        ["tar", "--zstd", "-xOf", str(ATLAS_T01), "in/ref_and_benchmarks/eq_native_identity_crosswalk.tsv.gz"],
        stdout=subprocess.PIPE,
    )
    p_gz = subprocess.Popen(["pigz", "-dc", "-p", "8"], stdin=p_tar.stdout, stdout=subprocess.PIPE)
    assert p_tar.stdout is not None and p_gz.stdout is not None
    p_tar.stdout.close()
    eq_xw_path = TMP_DIR / "eq_native_xwalk.tsv"
    n_eq = 0
    with open(eq_xw_path, "wb", buffering=8 << 20) as fout:
        for line in p_gz.stdout:
            fout.write(line)
            n_eq += 1
    p_gz.wait(); p_tar.wait()
    stats["eq_native_xwalk_lines"] = n_eq - 1
    print(f"  [eq_xwalk] {n_eq-1:,} rows ({time.time()-t0:.1f}s)", flush=True)

    # 2b. reps_genes_meta.tsv.gz -> seqid, family_int, md5_hex
    t0 = time.time()
    p_gz = subprocess.Popen(["pigz", "-dc", "-p", "16", str(REPS_META_GZ)], stdout=subprocess.PIPE, text=True, bufsize=8 << 20)
    assert p_gz.stdout is not None
    hdr = p_gz.stdout.readline().rstrip("\n").split("\t")
    i_sid = hdr.index("seqid")
    i_fint = hdr.index("family_int")
    i_md5 = hdr.index("md5_hex")
    n_rm = 0
    with open(TMP_DIR / "reps_seqid_meta.tsv", "wt", buffering=8 << 20) as fout:
        fout.write("seqid\tfamily_int\tmd5_hex\n")
        for line in p_gz.stdout:
            ps = line.rstrip("\n").split("\t")
            fout.write(f"{ps[i_sid]}\t{ps[i_fint]}\t{ps[i_md5]}\n")
            n_rm += 1
    p_gz.wait()
    stats["reps_genes_meta_rows"] = n_rm
    print(f"  [reps_meta] {n_rm:,} rows ({time.time()-t0:.1f}s)", flush=True)

    # 2c. shaheen_matched_3di.tsv.gz -> md5_hex
    t0 = time.time()
    p_gz = subprocess.Popen(["pigz", "-dc", "-p", "8", str(SHAHEEN_3DI_GZ)], stdout=subprocess.PIPE, text=True, bufsize=8 << 20)
    assert p_gz.stdout is not None
    n_s3 = 0
    with open(TMP_DIR / "shaheen_3di_md5.tsv", "wt", buffering=8 << 20) as fout:
        for line in p_gz.stdout:
            k = line.split("\t", 1)[0].strip()
            if k:
                fout.write(k + "\n")
                n_s3 += 1
    p_gz.wait()
    stats["shaheen_matched_3di_rows"] = n_s3
    print(f"  [shaheen_3di] {n_s3:,} rows ({time.time()-t0:.1f}s)", flush=True)

    # 2d. orix_atb_5.28M_3di.tsv.gz -> id, aa_md5
    t0 = time.time()
    p_gz = subprocess.Popen(["pigz", "-dc", "-p", "16", str(ATB_3DI_GZ)], stdout=subprocess.PIPE, text=True, bufsize=8 << 20)
    assert p_gz.stdout is not None
    _ = p_gz.stdout.readline()  # header: id aa_seq ss_seq
    n_a3 = 0
    with open(TMP_DIR / "atb_3di_keys.tsv", "wt", buffering=8 << 20) as fout:
        fout.write("raw_id\taa_md5\n")
        for line in p_gz.stdout:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2 and ps[1]:
                md5 = hashlib.md5(ps[1].upper().encode("ascii")).hexdigest()
                fout.write(f"{ps[0]}\t{md5}\n")
                n_a3 += 1
    p_gz.wait()
    stats["orix_atb_3di_rows"] = n_a3
    print(f"  [atb_3di] {n_a3:,} rows ({time.time()-t0:.1f}s)", flush=True)

    # 2e. 4 Spacedust unit files
    for label, path, out_name in [
        ("step5", SD_STEP5, "sd_step5_fams.tsv"),
        ("step6_struct", SD_STEP6, "sd_step6_fams.tsv"),
        ("step15_allsp", SD_STEP15, "sd_step15_fams.tsv"),
    ]:
        with gzip.open(path, "rt") as f:
            stats[f"sd_{label}_fams"] = extract_spacedust_fams(f, TMP_DIR / out_name, label)

    p_tar = subprocess.Popen(
        ["tar", "--zstd", "-xOf", str(ATLAS_T04), "out/all8672_sd2_units/all8672_sd2units_strict.tsv.gz"],
        stdout=subprocess.PIPE,
    )
    p_gz = subprocess.Popen(["pigz", "-dc", "-p", "8"], stdin=p_tar.stdout, stdout=subprocess.PIPE, text=True, bufsize=8 << 20)
    assert p_tar.stdout is not None and p_gz.stdout is not None
    p_tar.stdout.close()
    stats["sd_atlas_all8672_fams"] = extract_spacedust_fams(p_gz.stdout, TMP_DIR / "sd_all8672_fams.tsv", "atlas_all8672_sd2")
    p_gz.wait(); p_tar.wait()

    return stats


def run_duckdb_build() -> None:
    print("=== [3/4] Running DuckDB planetary crosswalk & bridge build (140.26M IDs) ===", flush=True)
    t0 = time.time()
    sql_path = TMP_DIR / "build_crosswalk.sql"
    xwalk_pq = OUT_DIR / "v96_family_crosswalk.parquet"
    bridge_pq = OUT_DIR / "v96_atlas_to_v951_bridge.parquet"
    cov_tsv = OUT_DIR / "v96_crosswalk_coverage_by_prefix.tsv"
    bridge_sum_tsv = TMP_DIR / "bridge_summary.tsv"
    checks_tsv = TMP_DIR / "integrity_checks.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{DDB_TMP}';
SET preserve_insertion_order = false;

-- 1. Unified v9.5.1 catalog ID spine (100% label-free!)
CREATE TEMP TABLE v951_spine AS
SELECT
    fam_id,
    CASE WHEN substr(fam_id, 2, 1) BETWEEN '0' AND '9' THEN substr(fam_id, 1, 1) ELSE substr(fam_id, 1, 2) END AS id_prefix,
    'CORE_16p7M' AS v95_tier,
    (scored_wave > 0) AS scored_in_v951,
    fam16m_idx,
    n_genomes_total AS n_genomes_v95,
    is_arc,
    CAST(NULL AS BOOLEAN) AS is_contig_edge_all
FROM read_parquet('{V95_CORE}')
UNION ALL
SELECT
    fam_id,
    CASE WHEN substr(fam_id, 2, 1) BETWEEN '0' AND '9' THEN substr(fam_id, 1, 1) ELSE substr(fam_id, 1, 2) END AS id_prefix,
    'TIER1_38p35M' AS v95_tier,
    TRUE AS scored_in_v951,
    CAST(NULL AS INTEGER) AS fam16m_idx,
    n_genomes AS n_genomes_v95,
    is_arc,
    CAST(NULL AS BOOLEAN) AS is_contig_edge_all
FROM read_parquet('{V95_T1}')
UNION ALL
SELECT
    rep90_uid AS fam_id,
    't2_' || substr(rep90_uid, 1, 1) AS id_prefix,
    'TIER2_85p14M' AS v95_tier,
    TRUE AS scored_in_v951,
    CAST(NULL AS INTEGER) AS fam16m_idx,
    n_genomes AS n_genomes_v95,
    is_arc,
    is_contig_edge_all
FROM read_parquet('{V95_T2}')
UNION ALL
SELECT
    entry_id AS fam_id,
    CASE WHEN substr(entry_id, 1, 1) = 'R' THEN 'R' ELSE 'rk' END AS id_prefix,
    'RAKPR_72K' AS v95_tier,
    TRUE AS scored_in_v951,
    CAST(NULL AS INTEGER) AS fam16m_idx,
    n_genomes AS n_genomes_v95,
    is_arc,
    is_contig_edge_all
FROM read_parquet('{V951_RK}');

-- 2. Representative sequence MD5s (E/F/G + P) — deduplicated defensively
CREATE TEMP TABLE fam_md5 AS
SELECT fam_id, MIN(aa_md5) AS aa_md5
FROM (
    SELECT fam_id, aa_md5 FROM read_csv('{TMP_DIR}/efg_md5.tsv', delim='\t', header=false, columns={{'fam_id':'VARCHAR','aa_md5':'VARCHAR'}})
    UNION ALL
    SELECT fam_id, aa_md5 FROM read_csv('{TMP_DIR}/p_md5.tsv', delim='\t', header=false, columns={{'fam_id':'VARCHAR','aa_md5':'VARCHAR'}})
)
GROUP BY fam_id;

CREATE TEMP TABLE md5_to_unique_v951 AS
SELECT m.aa_md5, MIN(m.fam_id) AS v951_fam_id, COUNT(*) AS n_v951_fams_with_md5
FROM fam_md5 m
INNER JOIN v951_spine s ON m.fam_id = s.fam_id
GROUP BY m.aa_md5;

-- 3. Upstream atlas_v1 + v5_3di ID universe & deterministic bridge to v9.5.1
CREATE TEMP TABLE atlas_qc_meta AS
SELECT fam_id AS atlas_fam_id, universe AS atlas_universe, rep_id AS atlas_rep_id
FROM read_parquet('{ATLAS_QC}');

CREATE TEMP TABLE eq_native_xw AS
SELECT
    original_protein_id,
    aa_md5,
    NULLIF(family_id, '') AS xw_fam_id,
    CAST(n_matching_families AS INTEGER) AS n_matching_families,
    status
FROM read_csv('{TMP_DIR}/eq_native_xwalk.tsv', delim='\t', header=true, all_varchar=true)
QUALIFY ROW_NUMBER() OVER (PARTITION BY original_protein_id ORDER BY CASE status WHEN 'exact_sequence' THEN 1 ELSE 2 END, family_id) = 1;

CREATE TEMP TABLE upstream_ids AS
SELECT atlas_fam_id AS src_fam_id, atlas_universe AS src_universe, atlas_rep_id AS src_rep_id FROM atlas_qc_meta
UNION
SELECT DISTINCT fam_id, 'V5_3DI_ONLY', NULL FROM read_parquet('{V5_SPROT}')
  WHERE fam_id NOT IN (SELECT atlas_fam_id FROM atlas_qc_meta)
UNION
SELECT DISTINCT fam_id, 'V5_3DI_ONLY', NULL FROM read_parquet('{V5_T1PROK}')
  WHERE fam_id NOT IN (SELECT atlas_fam_id FROM atlas_qc_meta)
UNION
SELECT DISTINCT fam_id, 'V5_3DI_ONLY', NULL FROM read_parquet('{V5_EC}')
  WHERE fam_id NOT IN (SELECT atlas_fam_id FROM atlas_qc_meta);

CREATE TEMP TABLE atlas_bridge_raw AS
SELECT
    u.src_fam_id AS atlas_fam_id,
    u.src_universe AS atlas_universe,
    u.src_rep_id AS atlas_rep_id,
    CASE
        WHEN s_direct.fam_id IS NOT NULL THEN s_direct.fam_id
        WHEN xw.status = 'exact_sequence' AND xw.n_matching_families = 1 AND s_xw.fam_id IS NOT NULL THEN s_xw.fam_id
        WHEN m_uniq.n_v951_fams_with_md5 = 1 THEN m_uniq.v951_fam_id
        ELSE NULL
    END AS v951_fam_id,
    CASE
        WHEN s_direct.fam_id IS NOT NULL THEN 'EXACT_ID'
        WHEN xw.status = 'exact_sequence' AND xw.n_matching_families = 1 AND s_xw.fam_id IS NOT NULL THEN 'EQ_CROSSWALK_EXACT_SEQ'
        WHEN m_uniq.n_v951_fams_with_md5 = 1 THEN 'EQ_MD5_UNIQUE_MATCH'
        WHEN m_uniq.n_v951_fams_with_md5 > 1 THEN 'AMBIGUOUS_MD5_COLLISION'
        ELSE 'UNMAPPED'
    END AS bridge_method,
    COALESCE(m_uniq.n_v951_fams_with_md5, 0) AS n_v951_md5_matches
FROM upstream_ids u
LEFT JOIN v951_spine s_direct ON u.src_fam_id = s_direct.fam_id
LEFT JOIN eq_native_xw xw ON COALESCE(u.src_rep_id, u.src_fam_id) = xw.original_protein_id
LEFT JOIN v951_spine s_xw ON xw.xw_fam_id = s_xw.fam_id
LEFT JOIN md5_to_unique_v951 m_uniq ON xw.aa_md5 = m_uniq.aa_md5;

COPY atlas_bridge_raw TO '{bridge_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT
        b.atlas_universe,
        b.bridge_method,
        COUNT(*) AS n_upstream_ids,
        COUNT(DISTINCT b.v951_fam_id) AS n_distinct_v951_targets,
        SUM(CASE WHEN q.aa_len < 30 THEN 1 ELSE 0 END) AS n_aa_lt30,
        SUM(CASE WHEN q.aa_len >= 30 THEN 1 ELSE 0 END) AS n_aa_ge30
    FROM atlas_bridge_raw b
    LEFT JOIN read_parquet('{ATLAS_QC}') q ON b.atlas_fam_id = q.fam_id
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{bridge_sum_tsv}' (HEADER true, DELIMITER '\t');

-- Collapse bridge onto unique v951_fam_id (prefer EXACT_ID, then EQ_CROSSWALK_EXACT_SEQ, then EQ_MD5_UNIQUE_MATCH)
CREATE TEMP TABLE v951_atlas_agg AS
SELECT
    v951_fam_id AS fam_id,
    arg_min(atlas_fam_id, CASE bridge_method WHEN 'EXACT_ID' THEN 1 WHEN 'EQ_CROSSWALK_EXACT_SEQ' THEN 2 ELSE 3 END) AS atlas_v1_fam_id,
    arg_min(bridge_method, CASE bridge_method WHEN 'EXACT_ID' THEN 1 WHEN 'EQ_CROSSWALK_EXACT_SEQ' THEN 2 ELSE 3 END) AS atlas_v1_join_method,
    arg_min(atlas_universe, CASE bridge_method WHEN 'EXACT_ID' THEN 1 WHEN 'EQ_CROSSWALK_EXACT_SEQ' THEN 2 ELSE 3 END) AS atlas_v1_universe,
    COUNT(DISTINCT atlas_fam_id) AS n_atlas_v1_ids_mapped
FROM atlas_bridge_raw
WHERE v951_fam_id IS NOT NULL
GROUP BY v951_fam_id;

-- 4. setDB / reps_genes_meta family_int mapping
CREATE TEMP TABLE reps_meta AS
SELECT CAST(seqid AS BIGINT) AS seqid, CAST(family_int AS BIGINT) AS family_int, md5_hex
FROM read_csv('{TMP_DIR}/reps_seqid_meta.tsv', delim='\t', header=true);

CREATE TEMP TABLE setdb_fint_agg AS
SELECT
    sf.fam_id,
    MIN(rm.family_int) AS setdb_family_int,
    COUNT(DISTINCT rm.family_int) AS n_setdb_family_ints,
    BOOL_OR(rm.md5_hex IN (SELECT md5_hex FROM read_csv('{TMP_DIR}/shaheen_3di_md5.tsv', header=false, columns={{'md5_hex':'VARCHAR'}}))) AS has_setdb_shaheen_3di
FROM read_parquet('{SETDB_MAP}') sf
INNER JOIN reps_meta rm ON sf.seqid = rm.seqid
GROUP BY sf.fam_id;

-- 5. 3Di coverage sets (shaheen_matched_3di + orix_atb_5.28M_3di)
CREATE TEMP TABLE shaheen_3di_set AS
SELECT DISTINCT md5_hex AS aa_md5 FROM read_csv('{TMP_DIR}/shaheen_3di_md5.tsv', header=false, columns={{'md5_hex':'VARCHAR'}});

CREATE TEMP TABLE atb_3di_raw AS
SELECT raw_id, aa_md5 FROM read_csv('{TMP_DIR}/atb_3di_keys.tsv', delim='\t', header=true);

CREATE TEMP TABLE atb_3di_fams AS
SELECT DISTINCT fam_id FROM (
    SELECT a.raw_id AS fam_id FROM atb_3di_raw a INNER JOIN v951_spine s ON a.raw_id = s.fam_id
    UNION
    SELECT b.v951_fam_id AS fam_id FROM atb_3di_raw a INNER JOIN atlas_bridge_raw b ON a.raw_id = b.atlas_rep_id WHERE b.v951_fam_id IS NOT NULL
    UNION
    SELECT m.fam_id FROM atb_3di_raw a INNER JOIN fam_md5 m ON a.aa_md5 = m.aa_md5
);

-- 6. Spacedust unit sets
CREATE TEMP TABLE sd5_set AS SELECT DISTINCT fam_id FROM read_csv('{TMP_DIR}/sd_step5_fams.tsv', header=false, columns={{'fam_id':'VARCHAR'}});
CREATE TEMP TABLE sd6_set AS SELECT DISTINCT fam_id FROM read_csv('{TMP_DIR}/sd_step6_fams.tsv', header=false, columns={{'fam_id':'VARCHAR'}});
CREATE TEMP TABLE sd15_set AS SELECT DISTINCT fam_id FROM read_csv('{TMP_DIR}/sd_step15_fams.tsv', header=false, columns={{'fam_id':'VARCHAR'}});
CREATE TEMP TABLE sd8672_set AS SELECT DISTINCT fam_id FROM read_csv('{TMP_DIR}/sd_all8672_fams.tsv', header=false, columns={{'fam_id':'VARCHAR'}});

-- 7. Foldseek / 3Di hit sets (bridged to v9.5.1 fam_id!)
CREATE TEMP TABLE v5_sprot_fams AS
SELECT DISTINCT COALESCE(b.v951_fam_id, h.fam_id) AS fam_id
FROM (SELECT DISTINCT fam_id FROM read_parquet('{V5_SPROT}')) h
LEFT JOIN atlas_bridge_raw b ON h.fam_id = b.atlas_fam_id
WHERE COALESCE(b.v951_fam_id, h.fam_id) IN (SELECT fam_id FROM v951_spine);

CREATE TEMP TABLE v5_t1prok_fams AS
SELECT DISTINCT COALESCE(b.v951_fam_id, h.fam_id) AS fam_id
FROM (SELECT DISTINCT fam_id FROM read_parquet('{V5_T1PROK}')) h
LEFT JOIN atlas_bridge_raw b ON h.fam_id = b.atlas_fam_id
WHERE COALESCE(b.v951_fam_id, h.fam_id) IN (SELECT fam_id FROM v951_spine);

CREATE TEMP TABLE v5_ec_fams AS
SELECT DISTINCT COALESCE(b.v951_fam_id, h.fam_id) AS fam_id
FROM (SELECT DISTINCT fam_id FROM read_parquet('{V5_EC}')) h
LEFT JOIN atlas_bridge_raw b ON h.fam_id = b.atlas_fam_id
WHERE COALESCE(b.v951_fam_id, h.fam_id) IN (SELECT fam_id FROM v951_spine);

CREATE TEMP TABLE v72_3di_fams AS
SELECT DISTINCT COALESCE(b.v951_fam_id, h.fam_id) AS fam_id
FROM (SELECT DISTINCT fam_id FROM read_parquet('{V72_3DI}')) h
LEFT JOIN atlas_bridge_raw b ON h.fam_id = b.atlas_fam_id
WHERE COALESCE(b.v951_fam_id, h.fam_id) IN (SELECT fam_id FROM v951_spine);

-- 8. ESMFold / Boltz / AFDB / Operon graph sets
CREATE TEMP TABLE v81_esm_fams AS SELECT DISTINCT fam_id FROM read_parquet('{V81_ESM}');
CREATE TEMP TABLE v81_boltz_fams AS
SELECT DISTINCT fam_id FROM (
    SELECT fam_a AS fam_id FROM read_parquet('{V81_BOLTZ}')
    UNION
    SELECT fam_b AS fam_id FROM read_parquet('{V81_BOLTZ}')
);
CREATE TEMP TABLE v81_afdb_fams AS SELECT DISTINCT fam_id FROM read_parquet('{V81_AFDB}');

CREATE TEMP TABLE v93_op_idx AS
SELECT DISTINCT idx AS fam16m_idx FROM (
    SELECT tg_fam16m AS idx FROM read_parquet('{V93_OP}')
    UNION
    SELECT nb_fam16m AS idx FROM read_parquet('{V93_OP}')
);

CREATE TEMP TABLE v951_rk_op_fams AS
SELECT DISTINCT fam_id FROM (
    SELECT entry_a AS fam_id FROM read_parquet('{V951_OP}')
    UNION
    SELECT entry_b AS fam_id FROM read_parquet('{V951_OP}')
);

-- 9. Assemble and write the master 140.26M crosswalk parquet
COPY (
    SELECT
        s.fam_id,
        s.id_prefix,
        s.v95_tier,
        s.scored_in_v951,
        s.fam16m_idx,
        s.n_genomes_v95,
        s.is_arc,
        s.is_contig_edge_all,
        m.aa_md5,
        a.atlas_v1_fam_id,
        COALESCE(a.atlas_v1_join_method, 'NONE') AS atlas_v1_join_method,
        a.atlas_v1_universe,
        COALESCE(a.n_atlas_v1_ids_mapped, 0)::INTEGER AS n_atlas_v1_ids_mapped,
        sf.setdb_family_int,
        COALESCE(sf.n_setdb_family_ints, 0)::INTEGER AS n_setdb_family_ints,
        (s3.aa_md5 IS NOT NULL OR COALESCE(sf.has_setdb_shaheen_3di, FALSE) OR a3.fam_id IS NOT NULL) AS has_3di_seq,
        (sd5.fam_id IS NOT NULL) AS in_spacedust_step5,
        (sd6.fam_id IS NOT NULL) AS in_spacedust_step6_struct,
        (sd15.fam_id IS NOT NULL) AS in_spacedust_step15_allsp,
        (sd86.fam_id IS NOT NULL) AS in_atlas_all8672_sd2,
        (v5s.fam_id IS NOT NULL) AS has_v5_3di_sprot,
        (v5t.fam_id IS NOT NULL) AS has_v5_3di_t1prok,
        (v5e.fam_id IS NOT NULL) AS has_v5_surgical_ec,
        (v72.fam_id IS NOT NULL) AS has_v72_t1prok3di,
        (esm.fam_id IS NOT NULL) AS has_v81_esmfold,
        (blz.fam_id IS NOT NULL) AS has_v81_boltz_pair,
        (afd.fam_id IS NOT NULL) AS has_v81_afdb_hit,
        (op93.fam16m_idx IS NOT NULL) AS in_v93_operon_graph,
        (oprk.fam_id IS NOT NULL) AS in_v951_rakpr_operon
    FROM v951_spine s
    LEFT JOIN fam_md5 m ON s.fam_id = m.fam_id
    LEFT JOIN v951_atlas_agg a ON s.fam_id = a.fam_id
    LEFT JOIN setdb_fint_agg sf ON s.fam_id = sf.fam_id
    LEFT JOIN shaheen_3di_set s3 ON m.aa_md5 = s3.aa_md5
    LEFT JOIN atb_3di_fams a3 ON s.fam_id = a3.fam_id
    LEFT JOIN sd5_set sd5 ON s.fam_id = sd5.fam_id
    LEFT JOIN sd6_set sd6 ON s.fam_id = sd6.fam_id
    LEFT JOIN sd15_set sd15 ON s.fam_id = sd15.fam_id
    LEFT JOIN sd8672_set sd86 ON s.fam_id = sd86.fam_id
    LEFT JOIN v5_sprot_fams v5s ON s.fam_id = v5s.fam_id
    LEFT JOIN v5_t1prok_fams v5t ON s.fam_id = v5t.fam_id
    LEFT JOIN v5_ec_fams v5e ON s.fam_id = v5e.fam_id
    LEFT JOIN v72_3di_fams v72 ON s.fam_id = v72.fam_id
    LEFT JOIN v81_esm_fams esm ON s.fam_id = esm.fam_id
    LEFT JOIN v81_boltz_fams blz ON s.fam_id = blz.fam_id
    LEFT JOIN v81_afdb_fams afd ON s.fam_id = afd.fam_id
    LEFT JOIN v93_op_idx op93 ON s.fam16m_idx = op93.fam16m_idx
    LEFT JOIN v951_rk_op_fams oprk ON s.fam_id = oprk.fam_id
) TO '{xwalk_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- 10. Independent read-back verification directly from written parquet
COPY (
    SELECT
        COUNT(*) AS n_total_rows,
        COUNT(DISTINCT fam_id) AS n_distinct_fam_ids,
        SUM(CASE WHEN scored_in_v951 THEN 1 ELSE 0 END) AS n_scored_v951,
        SUM(CASE WHEN n_atlas_v1_ids_mapped > 1 THEN 1 ELSE 0 END) AS n_atlas_many_to_one,
        SUM(CASE WHEN n_setdb_family_ints > 1 THEN 1 ELSE 0 END) AS n_setdb_many_to_one
    FROM read_parquet('{xwalk_pq}')
) TO '{checks_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    WITH base AS (SELECT * FROM read_parquet('{xwalk_pq}')),
    agg AS (
        SELECT
            id_prefix,
            COUNT(*) AS n_total,
            SUM(CASE WHEN scored_in_v951 THEN 1 ELSE 0 END) AS n_scored,
            SUM(CASE WHEN aa_md5 IS NOT NULL THEN 1 ELSE 0 END) AS n_aa_md5,
            SUM(CASE WHEN atlas_v1_fam_id IS NOT NULL THEN 1 ELSE 0 END) AS n_atlas_v1,
            SUM(CASE WHEN setdb_family_int IS NOT NULL THEN 1 ELSE 0 END) AS n_setdb_fint,
            SUM(CASE WHEN has_3di_seq THEN 1 ELSE 0 END) AS n_3di_seq,
            SUM(CASE WHEN in_spacedust_step5 THEN 1 ELSE 0 END) AS n_sd_step5,
            SUM(CASE WHEN in_spacedust_step6_struct THEN 1 ELSE 0 END) AS n_sd_step6,
            SUM(CASE WHEN in_spacedust_step15_allsp THEN 1 ELSE 0 END) AS n_sd_step15,
            SUM(CASE WHEN in_atlas_all8672_sd2 THEN 1 ELSE 0 END) AS n_sd_all8672,
            SUM(CASE WHEN has_v5_3di_sprot THEN 1 ELSE 0 END) AS n_v5_3di_sprot,
            SUM(CASE WHEN has_v5_3di_t1prok THEN 1 ELSE 0 END) AS n_v5_3di_t1prok,
            SUM(CASE WHEN has_v5_surgical_ec THEN 1 ELSE 0 END) AS n_v5_surgical_ec,
            SUM(CASE WHEN has_v72_t1prok3di THEN 1 ELSE 0 END) AS n_v72_3di,
            SUM(CASE WHEN has_v81_esmfold THEN 1 ELSE 0 END) AS n_v81_esmfold,
            SUM(CASE WHEN has_v81_boltz_pair THEN 1 ELSE 0 END) AS n_v81_boltz,
            SUM(CASE WHEN has_v81_afdb_hit THEN 1 ELSE 0 END) AS n_v81_afdb,
            SUM(CASE WHEN in_v93_operon_graph THEN 1 ELSE 0 END) AS n_v93_operon,
            SUM(CASE WHEN in_v951_rakpr_operon THEN 1 ELSE 0 END) AS n_v951_rakpr_op
        FROM base
        GROUP BY id_prefix
        UNION ALL
        SELECT
            'TOTAL' AS id_prefix,
            COUNT(*),
            SUM(CASE WHEN scored_in_v951 THEN 1 ELSE 0 END),
            SUM(CASE WHEN aa_md5 IS NOT NULL THEN 1 ELSE 0 END),
            SUM(CASE WHEN atlas_v1_fam_id IS NOT NULL THEN 1 ELSE 0 END),
            SUM(CASE WHEN setdb_family_int IS NOT NULL THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_3di_seq THEN 1 ELSE 0 END),
            SUM(CASE WHEN in_spacedust_step5 THEN 1 ELSE 0 END),
            SUM(CASE WHEN in_spacedust_step6_struct THEN 1 ELSE 0 END),
            SUM(CASE WHEN in_spacedust_step15_allsp THEN 1 ELSE 0 END),
            SUM(CASE WHEN in_atlas_all8672_sd2 THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_v5_3di_sprot THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_v5_3di_t1prok THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_v5_surgical_ec THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_v72_t1prok3di THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_v81_esmfold THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_v81_boltz_pair THEN 1 ELSE 0 END),
            SUM(CASE WHEN has_v81_afdb_hit THEN 1 ELSE 0 END),
            SUM(CASE WHEN in_v93_operon_graph THEN 1 ELSE 0 END),
            SUM(CASE WHEN in_v951_rakpr_operon THEN 1 ELSE 0 END)
        FROM base
    )
    SELECT * FROM agg
    ORDER BY CASE id_prefix
        WHEN 'E' THEN 1 WHEN 'F' THEN 2 WHEN 'G' THEN 3 WHEN 'P' THEN 4
        WHEN 't2_g' THEN 5 WHEN 't2_p' THEN 6 WHEN 't2_m' THEN 7 WHEN 't2_q' THEN 8 WHEN 't2_a' THEN 9
        WHEN 'R' THEN 10 WHEN 'rk' THEN 11 WHEN 'TOTAL' THEN 99 ELSE 50 END
) TO '{cov_tsv}' (HEADER true, DELIMITER '\t');
"""
    sql_path.write_text(sql)
    with open(sql_path, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)
    print(f"  [duckdb] Completed in {time.time()-t0:.1f}s", flush=True)


def finalize_audit(extract_stats: dict[str, int], t_start: float) -> None:
    print("=== [4/4] Finalizing SHA-256 audit & cleaning temporary intermediates ===", flush=True)
    with open(TMP_DIR / "integrity_checks.tsv") as f:
        checks = list(csv.DictReader(f, delimiter="\t"))[0]
    with open(TMP_DIR / "bridge_summary.tsv") as f:
        bridge_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(OUT_DIR / "v96_crosswalk_coverage_by_prefix.tsv") as f:
        cov_rows = list(csv.DictReader(f, delimiter="\t"))

    n_tot = int(checks["n_total_rows"])
    n_dist = int(checks["n_distinct_fam_ids"])
    assert n_tot == n_dist, f"DUPLICATE fam_id detected! total={n_tot}, distinct={n_dist}"
    assert n_tot == 140_259_530, f"Unexpected total rows: {n_tot}"

    xwalk_pq = OUT_DIR / "v96_family_crosswalk.parquet"
    bridge_pq = OUT_DIR / "v96_atlas_to_v951_bridge.parquet"
    cov_tsv = OUT_DIR / "v96_crosswalk_coverage_by_prefix.tsv"

    audit = {
        "stage": "A0.1",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t_start, 2),
        "integrity": {k: int(v) for k, v in checks.items()},
        "extract_stats": extract_stats,
        "bridge_summary": bridge_rows,
        "coverage_by_prefix": cov_rows,
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in [xwalk_pq, bridge_pq, cov_tsv]
        },
    }
    (OUT_DIR / "v96_crosswalk_audit.json").write_text(json.dumps(audit, indent=2) + "\n")

    # Clean up ALL temporary files so zero loose files remain
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print(f"DONE! Clean outputs in {OUT_DIR}:", flush=True)
    for p in sorted(OUT_DIR.iterdir()):
        print(f"  {p.name} ({p.stat().st_size:,} bytes)", flush=True)


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    extract_stats = extract_intermediates()
    run_duckdb_build()
    finalize_audit(extract_stats, t0)


if __name__ == "__main__":
    main()
