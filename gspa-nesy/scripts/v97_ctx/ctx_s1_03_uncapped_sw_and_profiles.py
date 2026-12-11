#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S1 Step 03 (ctx-s1 Verdict Changes 1–6):
1. Change 2 (Uncapped pairwise sequence homology check on ALL non-homologous pairs in s1_partner_pairs.parquet):
   - Extracts ALL 5,604,064 S1 candidate representative sequences (matching s1_cand_reps.dmnd DB size!)
     into a local `/dev/shm` MMseqs2 sequence DB (`qdb`).
   - Builds an exact bidirectional custom prefilter DB containing EVERY SINGLE `is_non_homologous` pair
     across ALL arms and ALL tiers (T1, T2, T3, SINGLE_GENUS — zero hit cap, `--max-accept 2147483647`).
   - Runs a built-in 3-sequence self-test WITH A +25 RESIDUE DIAGONAL SHIFT proving exact unbanded BLOSUM62
     Smith-Waterman alignment + E-value behavior regardless of diagonal=0 in pref_db.
   - Runs `mmseqs align qdb qdb pref_db aln_db -e 1e-3 --alignment-mode 3 --comp-bias-corr 1 --threads 192`
     (exact full unbanded BLOSUM62 Smith-Waterman, gap open 11, gap extend 1, ZERO hit cap, ZERO seed prefilter loss!).
   - Records exact flip counts by arm & old_tier (T1, T2, T3, SINGLE_GENUS), adds `has_seq_sim_sw_uncapped_1e3`
     and `sw_evalue` to `s1_partner_pairs.parquet`, and moves ALL flipped pairs out of the headline
     (`is_non_homologous = False`, `tier = 'HOMOLOGOUS_EXCLUDED_FROM_HEADLINE'`).
2. Change 1 (Profile side door — KOfam/Pfam shared profile flag):
   - Builds non-banned family -> {Pfam base acc, KOfam KO} map from `shared/donor_labels_clean.parquet`,
     `v81_p_novel_profile_hmm_master.parquet`, and `v951_eq_rakpr_72k_hmm_master.parquet` (physically deleting
     ALL 165,902 banned families first!).
   - Adds `shares_kofam_or_pfam_profile` (`BOOL`, NULL on banned targets so scorer fills it blindly!) to BOTH
     `s1_partner_pairs.parquet` and `s1_function_calls.parquet`.
   - Rebuilds `s1_function_calls.parquet` keeping ALL tier definitions, scores, and thresholds 100% UNCHANGED
     (only moving Change 2 uncapped-SW flips into `HOMOLOGOUS_PARTNER_EXCLUDED_FROM_HEADLINE` and adding
     `shares_kofam_or_pfam_profile`).
   - Audits the FULL `shares_kofam_or_pfam_profile` split (`True` vs `False`) for EVERY `(arm, kind, tier)`
     AND per stratum across BOTH catalog reach AND dev accuracy (`dev_train`, `dev_val`, pooled `dev`, `targets_ctx_dev`)!
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
S1_WORK = CTX_DIR / "s1_same_position/work"
DUCKDB = "/project/k10018/sw/bin/duckdb"
MMSEQS = "/project/k10018/sw/envs/gspa-tools/bin/mmseqs"

PFAM_RE = re.compile(r"(PF\d{5})")
KO_RE = re.compile(r"(K\d{5})")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_custom_pref_db(pref_prefix: Path, adj: dict[int, list[int]]) -> None:
    """Writes a valid MMseqs2 prefilter resultDB (DBTYPE_PREFILTER_RES = 7) with exact query->target pairs."""
    data_path = pref_prefix
    idx_path = Path(f"{pref_prefix}.index")
    dbt_path = Path(f"{pref_prefix}.dbtype")
    off = 0
    with open(data_path, "wb") as fd, open(idx_path, "wt") as fi:
        for qk in sorted(adj.keys()):
            lines = "".join(f"{tk}\t255\t0\n" for tk in sorted(set(adj[qk]))) + "\x00"
            b = lines.encode("ascii")
            fd.write(b)
            fi.write(f"{qk}\t{off}\t{len(b)}\n")
            off += len(b)
    dbt_path.write_bytes(struct.pack("<I", 7))


def self_test_mmseqs_align(shm: Path) -> None:
    """5-second self-test verifying exact unbanded BLOSUM62 SW custom prefilter DB (with +25aa diagonal shift!)."""
    td = shm / "mm_selftest"
    td.mkdir(parents=True, exist_ok=True)
    faa = td / "test.faa"
    core = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALEHHHHHH"
    seq1 = core
    seq2 = "ACDEFGHIKLMNPQRSTVWYACDEF" + core  # +25aa diagonal shift; pref_db intentionally supplies diagonal=0!
    seq3 = "GGGGGGGGGGGGWWWWWWWWWWWWCCCCCCCCCCCCPPPPPPPPPPPPVVVVVVVVVVVVNNNNNNNNNNNNDDDDDDDDDDDDQQQQQQQQQQ"
    faa.write_text(f">famA\n{seq1}\n>famB\n{seq2}\n>famC\n{seq3}\n")
    qdb = td / "qdb"
    subprocess.run([MMSEQS, "createdb", str(faa), str(qdb), "-v", "1"], check=True)
    lkp = {}
    with open(f"{qdb}.lookup") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            lkp[ps[1]] = int(ps[0])
    pref = td / "pref"
    write_custom_pref_db(pref, {lkp["famA"]: [lkp["famB"], lkp["famC"]]})
    aln = td / "aln"
    subprocess.run([
        MMSEQS, "align", str(qdb), str(qdb), str(pref), str(aln),
        "-e", "1e-3", "--alignment-mode", "3", "--comp-bias-corr", "1",
        "--max-accept", "2147483647", "--max-rejected", "2147483647",
        "--threads", "4", "-v", "1",
    ], check=True)
    tsv = td / "hits.tsv"
    subprocess.run([
        MMSEQS, "convertalis", str(qdb), str(qdb), str(aln), str(tsv),
        "--format-output", "query,target,pident,evalue", "--threads", "4", "-v", "1",
    ], check=True)
    rows = [ln.strip().split("\t") for ln in tsv.read_text().splitlines() if ln.strip()]
    hit_pairs = {(r[0], r[1]) for r in rows}
    assert ("famA", "famB") in hit_pairs and ("famA", "famC") not in hit_pairs, f"MMseqs self-test failed: {rows}"
    shutil.rmtree(td, ignore_errors=True)
    print(f"  MMseqs2 exact SW custom-prefilter self-test PASSED: {rows}", flush=True)


def main() -> None:
    t0 = time.time()
    pairs_pq = S1_WORK / "s1_partner_pairs.parquet"
    func_pq = S1_WORK / "s1_function_calls.parquet"
    aud_path = S1_WORK / "s1_02_audit.json"
    all_cand_pq = S1_WORK / "s1_all_cand_pairs.parquet"
    for p in (pairs_pq, func_pq, aud_path, all_cand_pq):
        assert p.exists(), f"Missing S1 file: {p}"

    ddb_tmp = S1_WORK / f"_tmp_s1_03_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    shm = Path(f"/dev/shm/ctx_s1_03_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Self-test MMseqs2 exact SW custom prefilter DB
        print("=== [S1 03 1/5] Running MMseqs2 exact SW self-test & extracting 5.60M S1 rep DB + ALL non-hom pairs ===", flush=True)
        self_test_mmseqs_align(shm)

        nonhom_pairs_tsv = shm / "all_nonhom_undir.tsv"
        all_fams_tsv = shm / "all_5p6m_fams.tsv"
        sql_ext = f"""
SET threads = 64;
SET memory_limit = '200GB';
COPY (
    SELECT DISTINCT LEAST(fam_id, partner_fam_id) AS fa, GREATEST(fam_id, partner_fam_id) AS fb
    FROM read_parquet('{pairs_pq}')
    WHERE is_non_homologous
) TO '{nonhom_pairs_tsv}' (HEADER false, DELIMITER '\t');
COPY (
    SELECT DISTINCT fam_id FROM (
        SELECT fam_a_id AS fam_id FROM read_parquet('{all_cand_pq}')
        UNION ALL
        SELECT fam_b_id AS fam_id FROM read_parquet('{all_cand_pq}')
    )
) TO '{all_fams_tsv}' (HEADER false, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_ext.encode(), check=True)

        want_fams = set(all_fams_tsv.read_text().splitlines())
        nonhom_pairs: list[tuple[str, str]] = []
        with open(nonhom_pairs_tsv) as f:
            for line in f:
                a, b = line.rstrip("\n").split("\t")
                nonhom_pairs.append((a, b))
        print(f"  Loaded {len(want_fams):,} candidate DB fams and {len(nonhom_pairs):,} unique undirected ALL-tier non-hom pairs ({time.time()-t0:.1f}s)", flush=True)

        # Extract all 5,604,064 rep sequences in O(1) from catalog_reps_multi.faa (exact same 5.60M DB size as DIAMOND!)
        cand_faa = shm / "s1_all_5p6m.faa"
        n_ext = 0
        with open(SHARED / "catalog_reps_multi.faa", "rb") as fin, open(cand_faa, "wb") as fout:
            keep = False
            for line in fin:
                if line.startswith(b">"):
                    fid = line[1:].split(None, 1)[0].decode("ascii", errors="ignore")
                    keep = fid in want_fams
                    if keep:
                        n_ext += 1
                        fout.write(b">" + fid.encode("ascii") + b"\n")
                elif keep:
                    fout.write(line)
        print(f"  Extracted {n_ext:,} / {len(want_fams):,} rep seqs to /dev/shm ({time.time()-t0:.1f}s)", flush=True)

        # 2. Run EXACT UNCAPPED BLOSUM62 Smith-Waterman (`mmseqs align -e 1e-3`, ZERO hit cap!) on ALL non-hom pairs (bidirectional!)
        print("=== [S1 03 2/5] Running UNCAPPED exact BLOSUM62 Smith-Waterman (mmseqs align -e 1e-3, ZERO cap) on ALL non-hom pairs ===", flush=True)
        qdb = shm / "qdb"
        subprocess.run([MMSEQS, "createdb", str(cand_faa), str(qdb), "-v", "1"], check=True)
        cand_faa.unlink(missing_ok=True)

        fid_to_key: dict[str, int] = {}
        with open(f"{qdb}.lookup") as f:
            for line in f:
                ps = line.rstrip("\n").split("\t")
                fid_to_key[ps[1]] = int(ps[0])

        adj: dict[int, list[int]] = defaultdict(list)
        n_skipped_missing = 0
        for a, b in nonhom_pairs:
            ka = fid_to_key.get(a)
            kb = fid_to_key.get(b)
            if ka is None or kb is None:
                n_skipped_missing += 1
                continue
            adj[ka].append(kb)
            adj[kb].append(ka)
        n_checked_undir = len(nonhom_pairs) - n_skipped_missing
        del fid_to_key, nonhom_pairs

        pref_db = shm / "pref_db"
        write_custom_pref_db(pref_db, adj)
        del adj
        print(f"  Built bidirectional custom prefilter DB (missing={n_skipped_missing}) ({time.time()-t0:.1f}s)", flush=True)

        aln_db = shm / "aln_db"
        subprocess.run([
            MMSEQS, "align", str(qdb), str(qdb), str(pref_db), str(aln_db),
            "-e", "1e-3", "--alignment-mode", "3", "--comp-bias-corr", "1",
            "--max-accept", "2147483647", "--max-rejected", "2147483647",
            "--threads", "192", "-v", "2",
        ], check=True)

        sw_hits_tsv = shm / "sw_uncapped_hits.tsv"
        subprocess.run([
            MMSEQS, "convertalis", str(qdb), str(qdb), str(aln_db), str(sw_hits_tsv),
            "--format-output", "query,target,pident,evalue", "--threads", "192", "-v", "1",
        ], check=True)

        # Clean MMseqs DB files in /dev/shm immediately to free RAM!
        for pat in ("qdb*", "pref_db*", "aln_db*"):
            for fp in shm.glob(pat):
                fp.unlink(missing_ok=True)

        # Deduplicate bidirectional SW hits to canonical undirected (min_id, max_id)
        sw_best: dict[tuple[str, str], tuple[float, float]] = {}
        with open(sw_hits_tsv) as f:
            for line in f:
                ps = line.rstrip("\n").split("\t")
                if len(ps) < 4:
                    continue
                a, b = (ps[0], ps[1]) if ps[0] < ps[1] else (ps[1], ps[0])
                pid, ev = float(ps[2]), float(ps[3])
                if ev > 1e-3:
                    continue
                cur = sw_best.get((a, b))
                if cur is None or ev < cur[0] or (ev == cur[0] and pid > cur[1]):
                    sw_best[(a, b)] = (ev, pid)
        sw_hits_tsv.unlink(missing_ok=True)
        sw_pq = S1_WORK / "s1_uncapped_sw_flips.parquet"
        pq.write_table(
            pa.table({
                "fam_a_id": pa.array([k[0] for k in sw_best.keys()], type=pa.string()),
                "fam_b_id": pa.array([k[1] for k in sw_best.keys()], type=pa.string()),
                "sw_evalue": pa.array([v[0] for v in sw_best.values()], type=pa.float64()),
                "sw_pident": pa.array([v[1] for v in sw_best.values()], type=pa.float32()),
            }),
            sw_pq,
            compression="zstd",
        )
        n_sw_flips_undir = len(sw_best)
        print(f"  UNCAPPED exact BLOSUM62 SW (-e 1e-3) caught {n_sw_flips_undir:,} / {n_checked_undir:,} newly homologous ALL-tier undirected pairs! ({time.time()-t0:.1f}s)", flush=True)
        del sw_best

        # 3. Build clean non-banned KOfam + Pfam profile table (ZERO banned families!)
        print("=== [S1 03 3/5] Building clean non-banned KOfam + Pfam profile table (Change 1) ===", flush=True)
        prof_raw_tsv = shm / "raw_profiles_nonbanned.tsv"
        sql_pr = f"""
SET threads = 64;
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
COPY (
    SELECT fam_id, COALESCE(pfam, '') AS pfam_s, COALESCE(ko_raw, '') AS ko_s
    FROM read_parquet('{SHARED}/donor_labels_clean.parquet')
    WHERE fam_id NOT IN (SELECT fam_id FROM ban_all)
      AND (pfam IS NOT NULL OR ko_raw IS NOT NULL)
    UNION ALL
    SELECT fam_id, COALESCE(pfam_acc, '') AS pfam_s, COALESCE(kofam_ko, '') AS ko_s
    FROM read_parquet('{REFS_V96}/v81_p_novel_profile_hmm_master.parquet')
    WHERE fam_id NOT IN (SELECT fam_id FROM ban_all)
      AND has_antifam = 0 AND (has_pfam = 1 OR has_kofam = 1)
    UNION ALL
    SELECT entry_id AS fam_id,
           CASE WHEN lower(db) LIKE '%pfam%' THEN COALESCE(hmm_acc, hmm_name, '') ELSE '' END AS pfam_s,
           CASE WHEN lower(db) LIKE '%kofam%' THEN COALESCE(hmm_acc, hmm_name, '') ELSE '' END AS ko_s
    FROM read_parquet('{REFS_V96}/v951_eq_rakpr_72k_hmm_master.parquet')
    WHERE entry_id NOT IN (SELECT fam_id FROM ban_all)
      AND (lower(db) LIKE '%pfam%' OR lower(db) LIKE '%kofam%')
) TO '{prof_raw_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_pr.encode(), check=True)
        ban_all = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())
        fam_profs: dict[str, set[str]] = defaultdict(set)
        with open(prof_raw_tsv) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                fid = r["fam_id"]
                assert fid not in ban_all, f"FATAL LEAK: banned {fid} in profiles!"
                ps = r["pfam_s"]
                if ps:
                    for m in PFAM_RE.findall(ps):
                        fam_profs[fid].add(m)
                ks = r["ko_s"]
                if ks:
                    for m in KO_RE.findall(ks):
                        fam_profs[fid].add(m)
        prof_raw_tsv.unlink(missing_ok=True)
        prof_pq = shm / "nonbanned_kofam_pfam.parquet"
        p_f, p_id = [], []
        for fid, pset in fam_profs.items():
            for pid in pset:
                p_f.append(fid); p_id.append(pid)
        pq.write_table(
            pa.table({"fam_id": pa.array(p_f, type=pa.string()), "prof_id": pa.array(p_id, type=pa.string())}),
            prof_pq, compression="zstd",
        )
        print(f"  Built clean non-banned KOfam+Pfam map: {len(fam_profs):,} families, {len(p_f):,} rows ({time.time()-t0:.1f}s)", flush=True)
        del fam_profs, p_f, p_id

        # 4. Update `s1_partner_pairs.parquet` (add `has_seq_sim_sw_uncapped_1e3`, flip T1+T2 hits out of headline,
        #    add `shares_kofam_or_pfam_profile` [NULL if either fam banned!]) & audit exact flip counts!
        print("=== [S1 03 4/5] Updating s1_partner_pairs.parquet & rebuilding s1_function_calls.parquet (UNCHANGED tiers/scores/thresholds!) ===", flush=True)
        new_pairs_pq = S1_WORK / "s1_partner_pairs.new.parquet"
        flips_sum_tsv = shm / "sw_flips_summary.tsv"
        pair_sum_tsv = shm / "pair_sum_v2.tsv"
        raw_func_pq = ddb_tmp / "s1_raw_func_v2.parquet"
        dev_eval_pq = shm / "s1_dev_eval_v2.parquet"
        dev_ceil_tsv = shm / "s1_dev_ceiling_v2.tsv"

        sql_upd = f"""
SET threads = 64;
SET memory_limit = '240GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE sw_flips AS SELECT fam_a_id, fam_b_id, sw_evalue, sw_pident FROM read_parquet('{sw_pq}');
CREATE TEMP TABLE fam_prof AS SELECT fam_id, prof_id FROM read_parquet('{prof_pq}');

-- Exact flip summary on ALL previously non-homologous directed rows by (arm, old_tier) BEFORE updating
COPY (
    SELECT p.arm, p.tier AS old_tier,
           COUNT(*)::BIGINT AS n_directed_rows_before,
           COUNT(*) FILTER (WHERE s.sw_evalue IS NOT NULL)::BIGINT AS n_directed_rows_flipped,
           COUNT(DISTINCT p.fam_id) FILTER (WHERE s.sw_evalue IS NOT NULL)::BIGINT AS n_uniq_fams_flipped,
           COUNT(DISTINCT (LEAST(p.fam_id, p.partner_fam_id), GREATEST(p.fam_id, p.partner_fam_id)))::BIGINT AS n_undir_pairs_before,
           COUNT(DISTINCT (LEAST(p.fam_id, p.partner_fam_id), GREATEST(p.fam_id, p.partner_fam_id))) FILTER (WHERE s.sw_evalue IS NOT NULL)::BIGINT AS n_undir_pairs_flipped
    FROM read_parquet('{pairs_pq}') p
    LEFT JOIN sw_flips s ON LEAST(p.fam_id, p.partner_fam_id) = s.fam_a_id AND GREATEST(p.fam_id, p.partner_fam_id) = s.fam_b_id
    WHERE p.is_non_homologous
    GROUP BY 1, 2 ORDER BY 1, 2
) TO '{flips_sum_tsv}' (HEADER true, DELIMITER '\t');

-- Compute exact shared KOfam/Pfam profile flag strictly on non-banned pairs
CREATE TEMP TABLE uniq_nonbanned_pairs AS
SELECT DISTINCT LEAST(p.fam_id, p.partner_fam_id) AS fa, GREATEST(p.fam_id, p.partner_fam_id) AS fb
FROM read_parquet('{pairs_pq}') p
LEFT JOIN ban_all b1 ON p.fam_id = b1.fam_id
LEFT JOIN ban_all b2 ON p.partner_fam_id = b2.fam_id
WHERE b1.fam_id IS NULL AND b2.fam_id IS NULL;

CREATE TEMP TABLE shared_prof_pairs AS
SELECT DISTINCT u.fa, u.fb
FROM uniq_nonbanned_pairs u
INNER JOIN fam_prof p1 ON u.fa = p1.fam_id
INNER JOIN fam_prof p2 ON u.fb = p2.fam_id AND p1.prof_id = p2.prof_id;

COPY (
    SELECT
        p.fam_id, p.partner_fam_id, p.stratum, p.arm, p.assertion_type, p.statement,
        p.n_shared_neighbors, p.n_flank_brackets, p.neighbor_cosine, p.neighbor_jaccard,
        p.cooccur_frac, p.cooccur_frac_gen,
        p.n_lineages_target, p.n_lineages_partner, p.n_genera_target, p.n_genera_partner,
        p.n_genera_min, p.n_genera_pair, p.n_families_tax_pair, p.n_phyla_pair, p.is_single_genus,
        p.has_seq_sim_dmnd_1e3, p.dmnd_evalue, p.dmnd_pident, p.has_struct_sim_foldseek,
        (s.sw_evalue IS NOT NULL) AS has_seq_sim_sw_uncapped_1e3,
        s.sw_evalue,
        (p.is_non_homologous AND s.sw_evalue IS NULL) AS is_non_homologous,
        CASE WHEN b1.fam_id IS NOT NULL OR b2.fam_id IS NOT NULL THEN NULL
             ELSE (sp.fa IS NOT NULL) END AS shares_kofam_or_pfam_profile,
        p.score,
        CASE WHEN (NOT p.is_non_homologous) OR (s.sw_evalue IS NOT NULL) THEN 'HOMOLOGOUS_EXCLUDED_FROM_HEADLINE'
             ELSE p.tier END AS tier
    FROM read_parquet('{pairs_pq}') p
    LEFT JOIN sw_flips s ON LEAST(p.fam_id, p.partner_fam_id) = s.fam_a_id AND GREATEST(p.fam_id, p.partner_fam_id) = s.fam_b_id
    LEFT JOIN ban_all b1 ON p.fam_id = b1.fam_id
    LEFT JOIN ban_all b2 ON p.partner_fam_id = b2.fam_id
    LEFT JOIN shared_prof_pairs sp ON LEAST(p.fam_id, p.partner_fam_id) = sp.fa AND GREATEST(p.fam_id, p.partner_fam_id) = sp.fb
) TO '{new_pairs_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, tier, is_non_homologous, is_single_genus,
           COUNT(*)::BIGINT AS n_directed_rows_in_parquet,
           COUNT(DISTINCT fam_id)::BIGINT AS n_uniq_target_fams
    FROM read_parquet('{new_pairs_pq}')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{pair_sum_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_upd.encode(), check=True)
        new_pairs_pq.replace(pairs_pq)
        print(f"  Updated s1_partner_pairs.parquet ({time.time()-t0:.1f}s)", flush=True)

        # Rebuild 4-arm 1-hop function transfer with EXACT SAME tiers/scores/thresholds + `shares_kofam_or_pfam_profile`!
        sql_fn = f"""
SET threads = 64;
SET memory_limit = '240GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE donors_real AS
SELECT fam_id, statement_kind, statement
FROM read_parquet('{SHARED}/donor_labels_ec4_ko_sub_gomf.parquet')
WHERE fam_id NOT IN (SELECT fam_id FROM ban_all);

CREATE TEMP TABLE donor_dec AS
SELECT u.fam_id, NTILE(10) OVER (ORDER BY COALESCE(fs.n_genera, 1), u.fam_id) AS gd
FROM (SELECT DISTINCT fam_id FROM donors_real) u
LEFT JOIN read_parquet('{SHARED}/fam_vocab_all_multi.parquet') fv ON u.fam_id = fv.fam_id
LEFT JOIN read_parquet('{SHARED}/fam_lineage_stats.parquet') fs ON fv.fam_int = fs.fam_int;

CREATE TEMP TABLE donor_pmap AS
WITH o AS (SELECT fam_id, gd, ROW_NUMBER() OVER (PARTITION BY gd ORDER BY fam_id) AS rn FROM donor_dec),
     s AS (SELECT fam_id AS new_fid, gd, ROW_NUMBER() OVER (PARTITION BY gd ORDER BY hash(fam_id, 2026121101::BIGINT), fam_id) AS rn FROM donor_dec)
SELECT o.fam_id AS old_fid, s.new_fid FROM o JOIN s ON o.gd = s.gd AND o.rn = s.rn;

CREATE TEMP TABLE donors_perm AS
SELECT m.new_fid AS fam_id, d.statement_kind, d.statement
FROM donors_real d INNER JOIN donor_pmap m ON d.fam_id = m.old_fid;

CREATE TEMP TABLE dpairs AS
SELECT fam_id, partner_fam_id, stratum, arm, n_shared_neighbors, n_flank_brackets, neighbor_cosine,
       cooccur_frac, n_genera_min, n_genera_pair, n_families_tax_pair, n_phyla_pair,
       n_lineages_target, is_single_genus, is_non_homologous, shares_kofam_or_pfam_profile,
       score AS pair_score, tier AS pair_tier
FROM read_parquet('{pairs_pq}');

CREATE TEMP TABLE votes_all AS
WITH raw_v AS (
    SELECT v.fam_id, v.stratum, v.arm, v.is_non_homologous, d.statement_kind, d.statement,
           v.partner_fam_id, v.pair_score, v.pair_tier, v.shares_kofam_or_pfam_profile,
           v.n_genera_min, v.n_families_tax_pair, v.n_phyla_pair, v.n_lineages_target,
           v.n_flank_brackets, v.n_shared_neighbors, v.neighbor_cosine, v.cooccur_frac, v.is_single_genus
    FROM dpairs v INNER JOIN donors_real d ON v.partner_fam_id = d.fam_id
    WHERE v.fam_id != v.partner_fam_id
    UNION ALL
    SELECT v.fam_id, v.stratum, 'label_permuted' AS arm, v.is_non_homologous, dp.statement_kind, dp.statement,
           v.partner_fam_id, v.pair_score, v.pair_tier, v.shares_kofam_or_pfam_profile,
           v.n_genera_min, v.n_families_tax_pair, v.n_phyla_pair, v.n_lineages_target,
           v.n_flank_brackets, v.n_shared_neighbors, v.neighbor_cosine, v.cooccur_frac, v.is_single_genus
    FROM dpairs v INNER JOIN donors_perm dp ON v.partner_fam_id = dp.fam_id
    WHERE v.arm = 'real' AND v.fam_id != v.partner_fam_id
),
tot_part AS (
    SELECT fam_id, arm, is_non_homologous, statement_kind,
           COUNT(DISTINCT partner_fam_id)::INTEGER AS n_labeled_partners,
           SUM(pair_score)::DOUBLE AS tot_part_w
    FROM (SELECT DISTINCT fam_id, arm, is_non_homologous, statement_kind, partner_fam_id, pair_score FROM raw_v)
    GROUP BY 1, 2, 3, 4
)
SELECT
    v.fam_id, v.stratum, v.arm, v.is_non_homologous AS all_partners_non_homologous,
    (NOT v.is_non_homologous) AS any_partner_homologous,
    v.statement_kind, v.statement,
    COUNT(DISTINCT v.partner_fam_id)::INTEGER AS n_supporting_partners,
    tp.n_labeled_partners,
    arg_max(v.partner_fam_id, v.pair_score) AS top_partner_fam_id,
    BOOL_OR(v.pair_tier = 'T1_STRONG_NONHOM_GE3GEN') AS has_t1_pair_partner,
    BOOL_OR(v.pair_tier IN ('T1_STRONG_NONHOM_GE3GEN', 'T2_MODERATE_NONHOM_GE2GEN')) AS has_t12_pair_partner,
    BOOL_OR(v.shares_kofam_or_pfam_profile) AS shares_kofam_or_pfam_profile,
    list(v.partner_fam_id ORDER BY v.pair_score DESC)[:5] AS supporting_partner_fams,
    MAX(v.n_genera_min)::INTEGER AS n_genera,
    MAX(v.n_families_tax_pair)::INTEGER AS n_families_tax,
    MAX(v.n_phyla_pair)::SMALLINT AS n_phyla,
    MAX(v.n_lineages_target)::INTEGER AS n_lineages,
    BOOL_AND(v.is_single_genus) AS is_single_genus,
    MAX(v.pair_score)::FLOAT AS max_pair_score,
    MAX(v.n_flank_brackets)::INTEGER AS max_flank_brackets,
    MIN(v.cooccur_frac)::FLOAT AS min_cooccur_frac,
    (SUM(v.pair_score) / GREATEST(tp.tot_part_w, 1e-9))::FLOAT AS vote_frac,
    (MAX(v.pair_score) * (0.5 + 0.5 * (SUM(v.pair_score) / GREATEST(tp.tot_part_w, 1e-9))) * LEAST(1.3, 1.0 + 0.1 * ln(1.0 + COUNT(DISTINCT v.partner_fam_id)::DOUBLE)))::FLOAT AS raw_score
FROM raw_v v
INNER JOIN tot_part tp
  ON v.fam_id = tp.fam_id AND v.arm = tp.arm AND v.is_non_homologous = tp.is_non_homologous AND v.statement_kind = tp.statement_kind
GROUP BY v.fam_id, v.stratum, v.arm, v.is_non_homologous, v.statement_kind, v.statement, tp.n_labeled_partners, tp.tot_part_w;

COPY (
    SELECT
        *,
        CASE
            WHEN NOT all_partners_non_homologous THEN 'HOMOLOGOUS_PARTNER_EXCLUDED_FROM_HEADLINE'
            WHEN is_single_genus THEN 'SINGLE_GENUS_EXCLUDED_FROM_HEADLINE'
            WHEN has_t1_pair_partner AND n_genera >= 3 AND min_cooccur_frac <= 0.05 AND vote_frac >= 0.50
            THEN 'T1_STRONG_NONHOM_GE3GEN'
            WHEN n_genera >= 2 AND min_cooccur_frac <= 0.10 AND vote_frac >= 0.50 AND (has_t12_pair_partner OR n_supporting_partners >= 2)
            THEN 'T2_MODERATE_NONHOM_GE2GEN'
            ELSE 'T3_WEAK_NONHOM_GE2GEN'
        END AS tier,
        ROW_NUMBER() OVER (PARTITION BY fam_id, arm, all_partners_non_homologous, statement_kind ORDER BY raw_score DESC, n_supporting_partners DESC, statement ASC)::SMALLINT AS rank_for_fam
    FROM votes_all
    QUALIFY ROW_NUMBER() OVER (PARTITION BY fam_id, arm, all_partners_non_homologous, statement_kind ORDER BY raw_score DESC, n_supporting_partners DESC, statement ASC) <= 5
) TO '{raw_func_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

CREATE TEMP TABLE tctx_dev AS
SELECT fam_id FROM read_csv('{CTX_DIR}/public/targets_ctx.tsv', delim='\t', header=true) WHERE part = 'dev';

CREATE TEMP TABLE dev_meta AS
SELECT dc.fam_id, dc.stratum, dc.dev_fold,
       COALESCE(da.annotator_stratum, 'UNKNOWN') AS annot_stratum,
       (tc.fam_id IS NOT NULL) AS in_targets_ctx_dev
FROM read_parquet('{SHARED}/dev_clean_all.parquet') dc
LEFT JOIN read_parquet('{SHARED}/dev_annot_strata_clean.parquet') da ON dc.fam_id = da.fam_id
LEFT JOIN tctx_dev tc ON dc.fam_id = tc.fam_id
WHERE dc.fam_id NOT IN (SELECT fam_id FROM ban_all);

CREATE TEMP TABLE dev_truth AS
SELECT m.fam_id, m.stratum, m.dev_fold, m.annot_stratum, m.in_targets_ctx_dev, d.statement_kind, d.statement
FROM dev_meta m INNER JOIN donors_real d ON m.fam_id = d.fam_id
WHERE d.statement_kind IN ('EC4', 'KO', 'GO_MF', 'TRANSPORTER_SUBSTRATE');

CREATE TEMP TABLE dev_has_truth AS
SELECT DISTINCT fam_id, stratum, dev_fold, annot_stratum, in_targets_ctx_dev, statement_kind FROM dev_truth;

COPY (
    SELECT
        f.fam_id, f.arm, f.all_partners_non_homologous, f.shares_kofam_or_pfam_profile,
        f.statement_kind, f.statement, f.tier, f.raw_score,
        f.n_genera, f.is_single_genus, ht.stratum, ht.dev_fold, ht.annot_stratum, ht.in_targets_ctx_dev,
        (dt.statement IS NOT NULL) AS is_exact_match
    FROM read_parquet('{raw_func_pq}') f
    INNER JOIN dev_has_truth ht ON f.fam_id = ht.fam_id AND f.statement_kind = ht.statement_kind
    LEFT JOIN dev_truth dt ON f.fam_id = dt.fam_id AND f.statement_kind = dt.statement_kind AND f.statement = dt.statement
    WHERE f.rank_for_fam = 1
) TO '{dev_eval_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Recompute partner-ceiling audit with updated uncapped non-homologous partners!
CREATE TEMP TABLE dev_any_nonhom_partner AS
SELECT DISTINCT fam_id FROM dpairs WHERE arm = 'real' AND is_non_homologous AND NOT is_single_genus;
CREATE TEMP TABLE dev_any_nonhom_noprof_partner AS
SELECT DISTINCT fam_id FROM dpairs WHERE arm = 'real' AND is_non_homologous AND NOT is_single_genus AND COALESCE(shares_kofam_or_pfam_profile, false) = false;

CREATE TEMP TABLE dev_partner_carries_truth AS
SELECT DISTINCT dt.fam_id, dt.statement_kind
FROM dev_truth dt
INNER JOIN dpairs p ON dt.fam_id = p.fam_id AND p.arm = 'real' AND p.is_non_homologous AND NOT p.is_single_genus
INNER JOIN donors_real d ON p.partner_fam_id = d.fam_id AND d.statement_kind = dt.statement_kind AND d.statement = dt.statement;

CREATE TEMP TABLE dev_noprof_partner_carries_truth AS
SELECT DISTINCT dt.fam_id, dt.statement_kind
FROM dev_truth dt
INNER JOIN dpairs p ON dt.fam_id = p.fam_id AND p.arm = 'real' AND p.is_non_homologous AND NOT p.is_single_genus AND COALESCE(p.shares_kofam_or_pfam_profile, false) = false
INNER JOIN donors_real d ON p.partner_fam_id = d.fam_id AND d.statement_kind = dt.statement_kind AND d.statement = dt.statement;

COPY (
    SELECT
        ht.statement_kind, ht.annot_stratum, ht.stratum,
        COUNT(*)::BIGINT AS n_dev_targets_with_truth,
        COUNT(*) FILTER (WHERE ap.fam_id IS NOT NULL)::BIGINT AS n_with_any_nonhom_ge2gen_partner,
        COUNT(*) FILTER (WHERE ct.fam_id IS NOT NULL)::BIGINT AS n_where_some_nonhom_partner_carries_truth,
        COUNT(*) FILTER (WHERE np.fam_id IS NOT NULL)::BIGINT AS n_with_any_nonhom_noprof_partner,
        COUNT(*) FILTER (WHERE nct.fam_id IS NOT NULL)::BIGINT AS n_where_some_nonhom_noprof_partner_carries_truth
    FROM dev_has_truth ht
    LEFT JOIN dev_any_nonhom_partner ap ON ht.fam_id = ap.fam_id
    LEFT JOIN dev_partner_carries_truth ct ON ht.fam_id = ct.fam_id AND ht.statement_kind = ct.statement_kind
    LEFT JOIN dev_any_nonhom_noprof_partner np ON ht.fam_id = np.fam_id
    LEFT JOIN dev_noprof_partner_carries_truth nct ON ht.fam_id = nct.fam_id AND ht.statement_kind = nct.statement_kind
    GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
) TO '{dev_ceil_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_fn.encode(), check=True)
        print(f"  Rebuilt 4-arm 1-hop function transfer & profile-split dev eval ({time.time()-t0:.1f}s)", flush=True)

        # 5. Calibrate per-stratum `stated_error_dev` (same rule, unchanged tiers!) + FULL profile-split audit (Change 1 & Change 4!)
        print("=== [S1 03 5/5] Writing final s1_function_calls.parquet + complete Change 1/2/3/4 audit ===", flush=True)
        dt = pq.read_table(dev_eval_pq)
        tr_stats = defaultdict(lambda: [0, 0])
        va_stats = defaultdict(lambda: [0, 0])
        tr_by_stratum = defaultdict(lambda: [0, 0])
        va_by_stratum = defaultdict(lambda: [0, 0])
        tctx_by_stratum = defaultdict(lambda: [0, 0])
        va_by_regime = defaultdict(lambda: [0, 0])
        arm_dev_acc = defaultdict(lambda: [0, 0])
        # Change 1 + Change 4: FULL split by (arm, kind, tier, shares_profile) AND per stratum for train, val, pooled, and targets_ctx!
        prof_split_dev = defaultdict(lambda: [0, 0, 0, 0, 0, 0, 0, 0])  # [tr_ok, tr_n, va_ok, va_n, all_ok, all_n, tc_ok, tc_n]
        prof_split_stratum_dev = defaultdict(lambda: [0, 0, 0, 0, 0, 0, 0, 0])

        for arm, nh, sp, sk, tr, fold, reg, strat, in_tctx, ok in zip(
            dt["arm"].to_pylist(), dt["all_partners_non_homologous"].to_pylist(),
            dt["shares_kofam_or_pfam_profile"].to_pylist(),
            dt["statement_kind"].to_pylist(), dt["tier"].to_pylist(),
            dt["dev_fold"].to_pylist(), dt["annot_stratum"].to_pylist(),
            dt["stratum"].to_pylist(), dt["in_targets_ctx_dev"].to_pylist(),
            dt["is_exact_match"].to_pylist(),
        ):
            ok_i = int(bool(ok))
            sp_lbl = "shares_profile" if bool(sp) else "shares_none"
            rec = prof_split_dev[(arm, sk, tr, sp_lbl)]
            rec[4] += ok_i; rec[5] += 1
            recs = prof_split_stratum_dev[(arm, sk, strat, tr, sp_lbl)]
            recs[4] += ok_i; recs[5] += 1
            if fold == "dev_train":
                rec[0] += ok_i; rec[1] += 1
                recs[0] += ok_i; recs[1] += 1
            else:
                rec[2] += ok_i; rec[3] += 1
                recs[2] += ok_i; recs[3] += 1
            if in_tctx:
                rec[6] += ok_i; rec[7] += 1
                recs[6] += ok_i; recs[7] += 1

            if nh and tr in ("T1_STRONG_NONHOM_GE3GEN", "T2_MODERATE_NONHOM_GE2GEN", "T3_WEAK_NONHOM_GE2GEN"):
                arm_dev_acc[(arm, sk, tr)][0] += ok_i; arm_dev_acc[(arm, sk, tr)][1] += 1
            if arm == "real":
                if in_tctx:
                    tctx_by_stratum[(sk, strat, tr)][0] += ok_i; tctx_by_stratum[(sk, strat, tr)][1] += 1
                if fold == "dev_train":
                    tr_stats[(sk, tr)][0] += ok_i; tr_stats[(sk, tr)][1] += 1
                    tr_by_stratum[(sk, strat, tr)][0] += ok_i; tr_by_stratum[(sk, strat, tr)][1] += 1
                else:
                    va_stats[(sk, tr)][0] += ok_i; va_stats[(sk, tr)][1] += 1
                    va_by_regime[(sk, tr, reg)][0] += ok_i; va_by_regime[(sk, tr, reg)][1] += 1
                    va_by_stratum[(sk, strat, tr)][0] += ok_i; va_by_stratum[(sk, strat, tr)][1] += 1

        all_tiers = (
            "T1_STRONG_NONHOM_GE3GEN", "T2_MODERATE_NONHOM_GE2GEN", "T3_WEAK_NONHOM_GE2GEN",
            "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE", "HOMOLOGOUS_PARTNER_EXCLUDED_FROM_HEADLINE",
        )
        all_kinds = ("EC4", "KO", "GO_MF", "TRANSPORTER_SUBSTRATE")
        all_strata = ("E", "F", "G", "P", "R")

        tier_err_pooled = {}
        tier_err_report = {}
        for sk in all_kinds:
            for tr in all_tiers:
                ok_t, tot_t = tr_stats[(sk, tr)]
                ok_v, tot_v = va_stats[(sk, tr)]
                if tot_t > 0:
                    serr = round((tot_t - ok_t + 1.0) / (tot_t + 2.0), 4); fb_ko = False
                elif sk == "TRANSPORTER_SUBSTRATE":
                    ko_ok, ko_n = tr_stats[("KO", tr)]
                    serr = round((ko_n - ko_ok + 1.0) / (ko_n + 2.0), 4); fb_ko = True
                else:
                    serr = 0.50; fb_ko = False
                tier_err_pooled[(sk, tr)] = serr
                tier_err_report[f"{sk}|{tr}"] = {
                    "dev_train_ok": ok_t, "dev_train_n": tot_t, "stated_error_dev_pooled": serr,
                    "used_ko_fallback": fb_ko,
                    "dev_val_ok": ok_v, "dev_val_n": tot_v, "dev_val_acc": round(ok_v / tot_v, 4) if tot_v else None,
                }

        err_rows_tsv = shm / "s1_tier_err_v2.tsv"
        per_stratum_err_report = {}
        with open(err_rows_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["statement_kind", "stratum", "tier", "stated_error_dev"])
            for sk in all_kinds:
                for strat in all_strata:
                    for tr in all_tiers:
                        ok_t, tot_t = tr_by_stratum[(sk, strat, tr)]
                        ok_v, tot_v = va_by_stratum[(sk, strat, tr)]
                        ok_tc, tot_tc = tctx_by_stratum[(sk, strat, tr)]
                        if strat in ("E", "R"):
                            w.writerow([sk, strat, tr, ""]); continue
                        if tot_t >= 20:
                            serr = round((tot_t - ok_t + 1.0) / (tot_t + 2.0), 4); used_fb = False
                        else:
                            serr = tier_err_pooled[(sk, tr)]; used_fb = True
                        w.writerow([sk, strat, tr, serr])
                        if tot_t > 0 or tot_v > 0 or tot_tc > 0:
                            per_stratum_err_report[f"{sk}|{strat}|{tr}"] = {
                                "dev_train_ok": ok_t, "dev_train_n": tot_t,
                                "dev_val_ok": ok_v, "dev_val_n": tot_v, "dev_val_acc": round(ok_v / tot_v, 4) if tot_v else None,
                                "targets_ctx_dev_ok": ok_tc, "targets_ctx_dev_n": tot_tc, "targets_ctx_dev_acc": round(ok_tc / tot_tc, 4) if tot_tc else None,
                                "stated_error_dev_used": serr, "used_pooled_fallback": used_fb,
                            }

        new_func_pq = S1_WORK / "s1_function_calls.new.parquet"
        stmt_per_fam_tsv = shm / "s1_stmts_per_fam_v2.tsv"
        func_sum_tsv = shm / "s1_func_summary_v2.tsv"
        func_prof_sum_tsv = shm / "s1_func_prof_summary_v2.tsv"
        func_seq_tsv = shm / "s1_func_seq_summary_v2.tsv"
        func_chk_tsv = shm / "s1_func_checks_v2.tsv"
        hom_brk_tsv = shm / "s1_hom_breakdown_v2.tsv"

        sql_out = f"""
SET threads = 48;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE tier_err AS
SELECT statement_kind, stratum, tier, TRY_CAST(NULLIF(stated_error_dev, '') AS FLOAT) AS stated_error_dev
FROM read_csv('{err_rows_tsv}', delim='\t', header=true, all_varchar=true);
CREATE TEMP TABLE seq_base AS SELECT fam_id, top_v95_mf_go, n_v95_mf_ia2_ge50, v961_has_ec4 FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet');
CREATE TEMP TABLE go_dag AS
SELECT column0 AS child_go, column1 AS anc_go
FROM read_csv('{SHARED}/refs_ctx/go-dag.tsv', delim='\t', header=false, skip=1, quote='', escape='', columns={{'column0':'VARCHAR','column1':'VARCHAR'}});

COPY (
    SELECT
        f.fam_id, f.stratum, f.arm,
        'SAME_POSITION_FUNCTION' AS assertion_type,
        f.statement_kind, f.statement, f.rank_for_fam,
        f.n_supporting_partners, f.top_partner_fam_id, f.supporting_partner_fams,
        f.n_genera, f.n_families_tax, f.n_phyla, f.n_lineages, f.is_single_genus,
        f.all_partners_non_homologous, f.any_partner_homologous,
        CASE WHEN b.fam_id IS NOT NULL THEN NULL ELSE COALESCE(f.shares_kofam_or_pfam_profile, false) END AS shares_kofam_or_pfam_profile,
        f.vote_frac, f.min_cooccur_frac,
        LEAST(1.0, f.raw_score)::FLOAT AS score,
        f.tier,
        te.stated_error_dev::FLOAT AS stated_error_dev,
        CASE WHEN b.fam_id IS NOT NULL THEN NULL
             WHEN sb.top_v95_mf_go IS NOT NULL THEN sb.top_v95_mf_go ELSE 'none' END AS seq_only_call,
        CASE WHEN b.fam_id IS NOT NULL THEN 'REDACTED_EVAL_SET'
             WHEN f.statement_kind = 'EC4' AND COALESCE(sb.v961_has_ec4, false) THEN 'confirms_or_overlaps_ec4'
             WHEN sb.n_v95_mf_ia2_ge50 IS NULL OR sb.n_v95_mf_ia2_ge50 = 0 THEN 'new'
             WHEN f.statement_kind = 'GO_MF' AND (sb.top_v95_mf_go = f.statement OR d_conf.child_go IS NOT NULL) THEN 'confirms'
             WHEN f.statement_kind = 'GO_MF' AND d_spec.child_go IS NOT NULL THEN 'more_specific'
             WHEN f.statement_kind = 'GO_MF' THEN 'contradicts'
             ELSE 'not_comparable_vs_v95_gomf' END AS seq_comparison
    FROM read_parquet('{raw_func_pq}') f
    LEFT JOIN ban_all b ON f.fam_id = b.fam_id
    LEFT JOIN tier_err te ON f.statement_kind = te.statement_kind AND f.stratum = te.stratum AND f.tier = te.tier
    LEFT JOIN seq_base sb ON f.fam_id = sb.fam_id
    LEFT JOIN go_dag d_conf ON sb.top_v95_mf_go = d_conf.child_go AND f.statement = d_conf.anc_go
    LEFT JOIN go_dag d_spec ON f.statement = d_spec.child_go AND sb.top_v95_mf_go = d_spec.anc_go
) TO '{new_func_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, has_seq_sim_dmnd_1e3, has_struct_sim_foldseek, has_seq_sim_sw_uncapped_1e3, COUNT(*)::BIGINT AS n_directed_rows
    FROM read_parquet('{pairs_pq}')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{hom_brk_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    WITH per_fam AS (
        SELECT arm, all_partners_non_homologous, statement_kind, fam_id, COUNT(*)::INTEGER AS n_stmts
        FROM read_parquet('{new_func_pq}')
        WHERE tier IN ('T1_STRONG_NONHOM_GE3GEN', 'T2_MODERATE_NONHOM_GE2GEN', 'T3_WEAK_NONHOM_GE2GEN')
        GROUP BY 1, 2, 3, 4
    )
    SELECT arm, all_partners_non_homologous, statement_kind,
           COUNT(*)::BIGINT AS n_target_fams,
           ROUND(AVG(n_stmts), 3) AS mean_stmts_per_fam,
           MEDIAN(n_stmts) AS median_stmts_per_fam
    FROM per_fam GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
) TO '{stmt_per_fam_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, tier, stratum,
           COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{new_func_pq}')
    WHERE rank_for_fam = 1
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{func_sum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, tier, stratum,
           CASE WHEN shares_kofam_or_pfam_profile IS NULL THEN 'REDACTED_EVAL_SET'
                WHEN shares_kofam_or_pfam_profile THEN 'shares_profile'
                ELSE 'shares_none' END AS profile_split,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{new_func_pq}')
    WHERE rank_for_fam = 1
    GROUP BY 1, 2, 3, 4, 5 ORDER BY 1, 2, 3, 4, 5
) TO '{func_prof_sum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, tier,
           CASE WHEN shares_kofam_or_pfam_profile IS NULL THEN 'REDACTED_EVAL_SET'
                WHEN shares_kofam_or_pfam_profile THEN 'shares_profile'
                ELSE 'shares_none' END AS profile_split,
           seq_comparison,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{new_func_pq}')
    WHERE rank_for_fam = 1 AND all_partners_non_homologous AND NOT is_single_genus
    GROUP BY 1, 2, 3, 4, 5 ORDER BY 1, 2, 3, 4, 5
) TO '{func_seq_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{pairs_pq}'))::BIGINT AS total_pair_rows,
        (SELECT COUNT(*) FROM read_parquet('{new_func_pq}'))::BIGINT AS total_func_rows,
        (SELECT COUNT(*) FROM read_parquet('{new_func_pq}') f INNER JOIN ban_all b ON f.top_partner_fam_id = b.fam_id)::BIGINT AS banned_top_donor_leaks,
        (SELECT COUNT(*) FROM read_parquet('{new_func_pq}') f INNER JOIN ban_all b ON f.fam_id = b.fam_id
         WHERE f.seq_only_call IS NOT NULL OR f.seq_comparison != 'REDACTED_EVAL_SET' OR f.shares_kofam_or_pfam_profile IS NOT NULL)::BIGINT AS banned_seq_or_prof_leaks,
        (SELECT COUNT(*) FROM read_parquet('{pairs_pq}') p
         LEFT JOIN ban_all b1 ON p.fam_id = b1.fam_id
         LEFT JOIN ban_all b2 ON p.partner_fam_id = b2.fam_id
         WHERE (b1.fam_id IS NOT NULL OR b2.fam_id IS NOT NULL) AND p.shares_kofam_or_pfam_profile IS NOT NULL)::BIGINT AS banned_pair_prof_leaks
) TO '{func_chk_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_out.encode(), check=True)
        new_func_pq.replace(func_pq)

        chk_row = list(csv.DictReader(open(func_chk_tsv), delimiter="\t"))[0]
        assert int(chk_row["banned_top_donor_leaks"]) == 0, f"Banned donor leak: {chk_row}"
        assert int(chk_row["banned_seq_or_prof_leaks"]) == 0, f"Banned seq/prof leak: {chk_row}"
        assert int(chk_row["banned_pair_prof_leaks"]) == 0, f"Banned pair prof leak: {chk_row}"

        prof_split_dev_out = {}
        for (arm, sk, tr, spl), r in sorted(prof_split_dev.items()):
            prof_split_dev_out[f"{arm}|{sk}|{tr}|{spl}"] = {
                "dev_train_ok": r[0], "dev_train_n": r[1], "dev_train_acc": round(r[0] / r[1], 4) if r[1] else None,
                "dev_val_ok": r[2], "dev_val_n": r[3], "dev_val_acc": round(r[2] / r[3], 4) if r[3] else None,
                "dev_all_ok": r[4], "dev_all_n": r[5], "dev_all_acc": round(r[4] / r[5], 4) if r[5] else None,
                "targets_ctx_dev_ok": r[6], "targets_ctx_dev_n": r[7], "targets_ctx_dev_acc": round(r[6] / r[7], 4) if r[7] else None,
            }
        prof_split_stratum_out = {}
        for (arm, sk, strat, tr, spl), r in sorted(prof_split_stratum_dev.items()):
            if arm == "real" and tr in ("T1_STRONG_NONHOM_GE3GEN", "T2_MODERATE_NONHOM_GE2GEN", "T3_WEAK_NONHOM_GE2GEN"):
                prof_split_stratum_out[f"{sk}|{strat}|{tr}|{spl}"] = {
                    "dev_train_ok": r[0], "dev_train_n": r[1], "dev_train_acc": round(r[0] / r[1], 4) if r[1] else None,
                    "dev_val_ok": r[2], "dev_val_n": r[3], "dev_val_acc": round(r[2] / r[3], 4) if r[3] else None,
                    "dev_all_ok": r[4], "dev_all_n": r[5], "dev_all_acc": round(r[4] / r[5], 4) if r[5] else None,
                    "targets_ctx_dev_ok": r[6], "targets_ctx_dev_n": r[7], "targets_ctx_dev_acc": round(r[6] / r[7], 4) if r[7] else None,
                }

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "change2_uncapped_sw_scope": {
                "checked_undir_pairs_all_nonhom_tiers": n_checked_undir,
                "missing_seq_pairs": n_skipped_missing,
                "total_undir_pairs_flipped": n_sw_flips_undir,
            },
            "change2_uncapped_sw_flips_by_arm_and_old_tier": list(csv.DictReader(open(flips_sum_tsv), delimiter="\t")),
            "parquet_integrity_checks": chk_row,
            "homology_flag_breakdown": list(csv.DictReader(open(hom_brk_tsv), delimiter="\t")),
            "pair_summary": list(csv.DictReader(open(pair_sum_tsv), delimiter="\t")),
            "dev_tier_calibration_and_val_pooled": tier_err_report,
            "dev_tier_calibration_per_stratum_used_in_parquet": per_stratum_err_report,
            "dev_val_by_annot_regime": {
                f"{k[0]}|{k[1]}|{k[2]}": {"ok": v[0], "n": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None}
                for k, v in sorted(va_by_regime.items())
            },
            "dev_acc_by_arm_nonhom_ge2gen": {
                f"{k[0]}|{k[1]}|{k[2]}": {"ok": v[0], "n": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None}
                for k, v in sorted(arm_dev_acc.items())
            },
            "change1_dev_acc_by_arm_kind_tier_profile_split": prof_split_dev_out,
            "change1_dev_acc_real_by_kind_stratum_tier_profile_split": prof_split_stratum_out,
            "dev_partner_ceiling_audit": list(csv.DictReader(open(dev_ceil_tsv), delimiter="\t")),
            "statements_per_target_family": list(csv.DictReader(open(stmt_per_fam_tsv), delimiter="\t")),
            "func_top1_counts_by_arm_kind_tier_stratum": list(csv.DictReader(open(func_sum_tsv), delimiter="\t")),
            "change1_func_top1_counts_by_profile_split": list(csv.DictReader(open(func_prof_sum_tsv), delimiter="\t")),
            "func_top1_seq_comparison_by_profile_split": list(csv.DictReader(open(func_seq_tsv), delimiter="\t")),
            "outputs": {
                "s1_partner_pairs.parquet": {"bytes": pairs_pq.stat().st_size, "sha256": sha256_file(pairs_pq)},
                "s1_function_calls.parquet": {"bytes": func_pq.stat().st_size, "sha256": sha256_file(func_pq)},
                "s1_uncapped_sw_flips.parquet": {"bytes": sw_pq.stat().st_size, "sha256": sha256_file(sw_pq)},
            },
        }
        aud_path.write_text(json.dumps(audit, indent=2) + "\n")
        print("=== CHANGE 2 UNCAPPED SW FLIPS ===", flush=True)
        print(json.dumps(audit["change2_uncapped_sw_flips_by_arm_and_old_tier"], indent=2), flush=True)
        print("=== CHANGE 1 PROFILE SPLIT (REAL T1 & T2) ===", flush=True)
        for k, v in sorted(prof_split_dev_out.items()):
            if k.startswith("real|") and ("T1_STRONG" in k or "T2_MODERATE" in k):
                print(f"  {k:68s}: all={v['dev_all_ok']}/{v['dev_all_n']} ({v['dev_all_acc']}) val={v['dev_val_ok']}/{v['dev_val_n']}", flush=True)
        print(f"=== DONE S1 Step 03 in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)
        shutil.rmtree(shm, ignore_errors=True)


if __name__ == "__main__":
    main()
