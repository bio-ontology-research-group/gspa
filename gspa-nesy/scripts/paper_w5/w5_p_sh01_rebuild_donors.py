#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Shared Rebuild Step 01 (Exact Frozen Donor & Profile Tables):
Rebuilds the deleted context-round scratch donor tables under /scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared/
using the exact frozen SQL and mapping logic of ctx_shared_01_meta_and_donors.py + ctx_shared_03_expanded_donor_maps.py,
reading read-only archived references under /project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/.

Outputs (ALL strictly anti-joined against banlist_all_165902.parquet; 0 banned leaks asserted!):
  1. donor_labels_clean.parquet        (exact parity with context-round donor_labels_clean, excl. banlist + antifam)
  2. donor_labels_kegg_mod.parquet     (KEGG_MODULE donor rows for W3, exact parity with S2 donors)
  3. donor_labels_ko_ec.parquet        (KO, EC4, EC3 donor rows for W4 structure t1prok suppliers, Arm C, & dev truth)
  4. fam_own_ko_modules_nonbanned.parquet (for W1 release v9.7 own_profile_module flag on non-banned families)
  5. p_sh01_audit.json
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/shared")  # W5 copy: only this line changed
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
REFS_CTX = CTX_REFS / "refs_ctx"
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
ATLAS_REFS = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs")
ATLAS_QC = Path("/project/k10018/gspa-atlas-v1/atlas_parquet/family_qc_and_metadata.parquet")
ATLAS_W2_TAR = Path("/project/k10018/gspa-atlas-v1/02_wave2_hmm_and_special_profiles.tar.zst")
DUCKDB = "/project/k10018/sw/bin/duckdb"

EC4_RE = re.compile(r"\b(\d+\.\d+\.\d+\.\d+)\b")
EC3_RE = re.compile(r"\b(\d+\.\d+\.\d+)\.(?:-|n\d+|\d+)\b")
KO_RE = re.compile(r"\b(K\d{5})\b")
MOD_RE = re.compile(r"\b(M\d{5})\b")
UNIPROT_RE = re.compile(r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_wave2_profiles(tmp_dir: Path) -> dict[str, int]:
    print("=== [1/3] Streaming raw wave2 profiles from 02_wave2_hmm_and_special_profiles.tar.zst ===", flush=True)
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


def build_donors_duckdb(tmp_dir: Path) -> dict[str, int]:
    print("=== [2/3] Building donor_labels_clean.parquet & non-banned raw KO table via DuckDB ===", flush=True)
    ddb_tmp = tmp_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    audit_tsv = tmp_dir / "duckdb_audit.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '300GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE antifam_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/antifam_all.parquet');
CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet');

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

CREATE TEMP TABLE all_raw_nonbanned AS
SELECT * FROM (
    SELECT * FROM w2_atb_mapped
    UNION ALL SELECT * FROM w2_g_mapped
    UNION ALL SELECT * FROM w2_eq_mapped
    UNION ALL SELECT * FROM p_hmm_mapped
    UNION ALL SELECT * FROM rk_hmm_mapped
) r
WHERE r.fam_id NOT IN (SELECT fam_id FROM ban_all);

-- Exact context-round donor_labels_clean (priority dedup, excl. ban_all & antifam_all)
CREATE TEMP TABLE all_donors_dedup AS
SELECT v.fam_int, r.*
FROM all_raw_nonbanned r
INNER JOIN fam_vocab v ON r.fam_id = v.fam_id
WHERE r.fam_id NOT IN (SELECT fam_id FROM antifam_all)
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
  TO '{PAPER_SHARED}/donor_labels_clean.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Complete non-banned union of KO hits across ALL sources for W1 own_profile_module (never touches banned!)
CREATE TEMP TABLE own_ko_union AS
SELECT
    r.fam_id,
    string_agg(DISTINCT r.ko_raw, ',') FILTER (WHERE r.ko_raw IS NOT NULL) AS ko_raw_all,
    string_agg(DISTINCT r.kegg_mod_raw, ',') FILTER (WHERE r.kegg_mod_raw IS NOT NULL) AS kegg_mod_raw_all,
    BOOL_OR(af.fam_id IS NOT NULL) AS is_antifam
FROM all_raw_nonbanned r
LEFT JOIN antifam_all af ON r.fam_id = af.fam_id
WHERE r.ko_raw IS NOT NULL OR r.kegg_mod_raw IS NOT NULL
GROUP BY r.fam_id;

COPY (SELECT * FROM own_ko_union ORDER BY fam_id)
  TO '{tmp_dir}/own_ko_union.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT 'n_donors_clean' AS metric, COUNT(*)::BIGINT AS val FROM all_donors_dedup
    UNION ALL SELECT 'n_donors_with_ko', COUNT(*)::BIGINT FROM all_donors_dedup WHERE ko_raw IS NOT NULL
    UNION ALL SELECT 'n_donors_with_ec', COUNT(*)::BIGINT FROM all_donors_dedup WHERE ec_raw IS NOT NULL
    UNION ALL SELECT 'n_donors_with_pfam', COUNT(*)::BIGINT FROM all_donors_dedup WHERE pfam IS NOT NULL
    UNION ALL SELECT 'n_donors_with_mod', COUNT(*)::BIGINT FROM all_donors_dedup WHERE kegg_mod_raw IS NOT NULL
    UNION ALL SELECT 'n_donors_in_ban_ASSERT0', COUNT(*)::BIGINT FROM all_donors_dedup WHERE fam_id IN (SELECT fam_id FROM ban_all)
    UNION ALL SELECT 'n_donors_in_antifam_ASSERT0', COUNT(*)::BIGINT FROM all_donors_dedup WHERE fam_id IN (SELECT fam_id FROM antifam_all)
    UNION ALL SELECT 'n_own_ko_union', COUNT(*)::BIGINT FROM own_ko_union
    UNION ALL SELECT 'n_own_ko_in_ban_ASSERT0', COUNT(*)::BIGINT FROM own_ko_union WHERE fam_id IN (SELECT fam_id FROM ban_all)
) TO '{audit_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
    metrics = {r["metric"]: int(r["val"]) for r in csv.DictReader(open(audit_tsv), delimiter="\t")}
    for k in ("n_donors_in_ban_ASSERT0", "n_donors_in_antifam_ASSERT0", "n_own_ko_in_ban_ASSERT0"):
        assert metrics[k] == 0, f"FATAL LEAK: {k} = {metrics[k]}"
    return metrics


def expand_donors_and_own_ko(tmp_dir: Path) -> dict[str, int]:
    print("=== [3/3] Expanding donor_labels_kegg_mod, donor_labels_ko_ec, & fam_own_ko_modules_nonbanned ===", flush=True)
    ban_set = set(pq.read_table(CTX_REFS / "banlist_all_165902.parquet")["fam_id"].to_pylist())

    # Exact same official KEGG maps as ctx_shared_03_expanded_donor_maps.py
    ko_to_mods: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "kegg_link_ko_module.tsv") as f:
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                md = ps[1].replace("md:", "").strip()
                if KO_RE.fullmatch(ko) and MOD_RE.fullmatch(md):
                    ko_to_mods[ko].add(md)

    ko_to_ecs: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "kegg_list_ko.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                if KO_RE.fullmatch(ko):
                    for ec in EC4_RE.findall(ps[1]):
                        ko_to_ecs[ko].add(ec)
    if (REFS_CTX / "ko_ec.tsv").exists():
        with open(REFS_CTX / "ko_ec.tsv") as f:
            for line in f:
                ps = line.strip().split("\t")
                if len(ps) >= 2:
                    ko = ps[0].replace("ko:", "").strip()
                    ec = ps[1].replace("ec:", "").strip()
                    if KO_RE.fullmatch(ko) and EC4_RE.fullmatch(ec):
                        ko_to_ecs[ko].add(ec)

    sprot_to_ec: dict[str, set[str]] = defaultdict(set)
    sp_gz = REFS_V96 / "sprot_all_tax_ec_go.tsv.gz"
    if sp_gz.exists():
        with gzip.open(sp_gz, "rt", encoding="utf-8", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            i_ec = next((i for i, c in enumerate(hdr) if "ec" in c.lower()), -1)
            for line in f:
                ps = line.rstrip("\n").split("\t")
                if i_ec >= 0 and i_ec < len(ps) and ps[i_ec]:
                    for ec in EC4_RE.findall(ps[i_ec]):
                        sprot_to_ec[ps[0].strip()].add(ec)

    counts = Counter()

    # A. Expand donor_labels_clean -> donor_labels_kegg_mod.parquet (exact S2 parity) & donor_labels_ko_ec.parquet
    pf = pq.ParquetFile(PAPER_SHARED / "donor_labels_clean.parquet")
    s2_schema = pa.schema([
        ("fam_int", pa.int32()),
        ("fam_id", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
        ("go_ia", pa.float32()),
    ])
    w4_schema = pa.schema([
        ("fam_int", pa.int32()),
        ("fam_id", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
    ])
    w_s2 = pq.ParquetWriter(PAPER_SHARED / "donor_labels_kegg_mod.parquet", s2_schema, compression="zstd")
    w_w4 = pq.ParquetWriter(PAPER_SHARED / "donor_labels_ko_ec.parquet", w4_schema, compression="zstd")

    for batch in pf.iter_batches(batch_size=250_000, columns=["fam_int", "fam_id", "ko_raw", "ec_raw", "kegg_mod_raw", "sprot_exp"]):
        s2_fi, s2_id, s2_sk, s2_st, s2_ia = [], [], [], [], []
        w4_fi, w4_id, w4_sk, w4_st = [], [], [], []
        for fi, fid, ko_s, ec_s, md_s, sp_s in zip(
            batch["fam_int"].to_pylist(), batch["fam_id"].to_pylist(),
            batch["ko_raw"].to_pylist(), batch["ec_raw"].to_pylist(),
            batch["kegg_mod_raw"].to_pylist(), batch["sprot_exp"].to_pylist(),
        ):
            assert fid not in ban_set, f"FATAL LEAK: {fid}"
            ko_set = set(KO_RE.findall(ko_s)) if ko_s else set()
            ec_set = set(EC4_RE.findall(ec_s)) if ec_s else set()
            ec3_set = set(EC3_RE.findall(ec_s)) if ec_s else set()
            mod_set = set(MOD_RE.findall(md_s)) if md_s else set()
            sp_accs = set(UNIPROT_RE.findall(sp_s)) if sp_s else set()

            for k in ko_set:
                mod_set.update(ko_to_mods.get(k, ()))
                kecs = ko_to_ecs.get(k)
                if kecs:
                    for ec in kecs:
                        ec3_set.add(".".join(ec.split(".")[:3]))
                    if len(kecs) <= 2:
                        ec_set.update(kecs)
            for acc in sp_accs:
                for ec in sprot_to_ec.get(acc, ()):
                    ec_set.add(ec)
            for ec in ec_set:
                ec3_set.add(".".join(ec.split(".")[:3]))

            for md in sorted(mod_set):
                s2_fi.append(fi); s2_id.append(fid); s2_sk.append("KEGG_MODULE"); s2_st.append(md); s2_ia.append(0.0)
                counts["kegg_mod_rows"] += 1
            if mod_set:
                counts["kegg_mod_fams"] += 1
            for k in sorted(ko_set):
                w4_fi.append(fi); w4_id.append(fid); w4_sk.append("KO"); w4_st.append(k)
                counts["ko_rows"] += 1
            for ec in sorted(ec_set):
                w4_fi.append(fi); w4_id.append(fid); w4_sk.append("EC4"); w4_st.append(f"EC:{ec}")
                counts["ec4_rows"] += 1
            for e3 in sorted(ec3_set):
                w4_fi.append(fi); w4_id.append(fid); w4_sk.append("EC3"); w4_st.append(f"EC:{e3}.-")
                counts["ec3_rows"] += 1

        if s2_fi:
            w_s2.write_table(pa.Table.from_arrays([
                pa.array(s2_fi, type=pa.int32()), pa.array(s2_id, type=pa.string()),
                pa.array(s2_sk, type=pa.string()), pa.array(s2_st, type=pa.string()),
                pa.array(s2_ia, type=pa.float32()),
            ], schema=s2_schema))
        if w4_fi:
            w_w4.write_table(pa.Table.from_arrays([
                pa.array(w4_fi, type=pa.int32()), pa.array(w4_id, type=pa.string()),
                pa.array(w4_sk, type=pa.string()), pa.array(w4_st, type=pa.string()),
            ], schema=w4_schema))
    w_s2.close()
    w_w4.close()

    # B. Build W1 fam_own_ko_modules_nonbanned.parquet (strictly non-banned, exact KO->module mapping)
    own_schema = pa.schema([
        ("fam_id", pa.string()),
        ("has_own_ko", pa.bool_()),
        ("own_kos", pa.list_(pa.string())),
        ("own_ko_modules", pa.list_(pa.string())),
        ("own_all_modules_incl_eggnog", pa.list_(pa.string())),
        ("is_antifam", pa.bool_()),
    ])
    w_own = pq.ParquetWriter(PAPER_SHARED / "fam_own_ko_modules_nonbanned.parquet", own_schema, compression="zstd")
    pf_own = pq.ParquetFile(tmp_dir / "own_ko_union.parquet")
    for batch in pf_own.iter_batches(batch_size=250_000):
        c_fid, c_hko, c_kos, c_kmods, c_amods, c_af = [], [], [], [], [], []
        for fid, ko_s, md_s, is_af in zip(
            batch["fam_id"].to_pylist(), batch["ko_raw_all"].to_pylist(),
            batch["kegg_mod_raw_all"].to_pylist(), batch["is_antifam"].to_pylist(),
        ):
            assert fid not in ban_set, f"FATAL LEAK: {fid}"
            ko_set = sorted(set(KO_RE.findall(ko_s))) if ko_s else []
            ko_mods = sorted({m for k in ko_set for m in ko_to_mods.get(k, ())})
            all_mods = sorted(set(ko_mods) | (set(MOD_RE.findall(md_s)) if md_s else set()))
            c_fid.append(fid)
            c_hko.append(len(ko_set) > 0)
            c_kos.append(ko_set)
            c_kmods.append(ko_mods)
            c_amods.append(all_mods)
            c_af.append(bool(is_af))
            counts["own_ko_fams_written"] += 1
            if ko_mods:
                counts["own_ko_fams_with_mod"] += 1
        w_own.write_table(pa.Table.from_arrays([
            pa.array(c_fid, type=pa.string()),
            pa.array(c_hko, type=pa.bool_()),
            pa.array(c_kos, type=pa.list_(pa.string())),
            pa.array(c_kmods, type=pa.list_(pa.string())),
            pa.array(c_amods, type=pa.list_(pa.string())),
            pa.array(c_af, type=pa.bool_()),
        ], schema=own_schema))
    w_own.close()
    return dict(counts)


def main() -> None:
    t0 = time.time()
    PAPER_SHARED.mkdir(parents=True, exist_ok=True)
    tmp_dir = PAPER_SHARED / f"_tmp_sh01_{os.getpid()}"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    try:
        w2_counts = extract_wave2_profiles(tmp_dir)
        ddb_metrics = build_donors_duckdb(tmp_dir)
        exp_counts = expand_donors_and_own_ko(tmp_dir)

        outs = {}
        for fn in (
            "donor_labels_clean.parquet",
            "donor_labels_kegg_mod.parquet",
            "donor_labels_ko_ec.parquet",
            "fam_own_ko_modules_nonbanned.parquet",
        ):
            p = PAPER_SHARED / fn
            outs[fn] = {"bytes": p.stat().st_size, "rows": pq.ParquetFile(p).metadata.num_rows, "sha256": sha256_file(p)}

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "wave2_profile_rows": w2_counts,
            "duckdb_metrics": ddb_metrics,
            "expansion_counts": exp_counts,
            "outputs": outs,
        }
        with open(PAPER_SHARED / "p_sh01_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(f"=== DONE p_sh01 in {audit['wall_seconds']}s ===", flush=True)
        print(json.dumps(outs, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
