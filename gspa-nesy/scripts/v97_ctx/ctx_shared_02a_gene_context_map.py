#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 02a (Map, 17 parallel shards covering ALL 477,049 joinable genomes):
Streams shard S (0..15 from gspa-v8.0.tar all_v8_genes/*.parquet, 16 from v951_eq_rakpr_722_genes.parquet)
into node-local /dev/shm, preserves singletons & AntiFam genes as coordinate placeholders (fam_int = 0) so
intergenic distances and adjacency are 100% exact, and runs the EXACT SAME pair & flank-bracket SQL on:
  1. arm = 'real' (true chromosomal gene order)
  2. arm = 'contig_scrambled' (gene fam_int uniformly permuted within each contig, preserving exact
     start_bp, end_bp, strand, pos_in_contig, and singleton-slot skeleton!)

Outputs per shard S into shared/_work_ctx02/ (cleaned up automatically by Step 02c):
  - pairs_{real,scrambled}/bucket={0..31}/s{S:02d}.parquet:
      deduplicated (fam_a, fam_b, lineage_idx, genus_idx, phylum_idx, flags, n_genomes, sum_gap_adj_ss, n_adj_ss, n_ov10_g)
  - flanks_{real,scrambled}/bucket={0..31}/s{S:02d}.parquet:
      orientation-canonical 1-for-1 single-copy flanking slots (f_L, f_R, dir_code, focal_fam, lineage_idx, genus_idx, phylum_idx)
  - presence_lineage/bucket={0..31}/s{S:02d}.parquet:
      deduplicated (fam_int, lineage_idx, genus_idx, phylum_idx, n_genomes)
  - presence_genome/s{S:02d}.parquet:
      deduplicated (fam_int, g_idx) for exact S5 477k genome-level habitat/trait associations
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/shared")
WORK = SHARED / "_work_ctx02"
DUCKDB = "/project/k10018/sw/bin/duckdb"

V8_SHARDS = [
    "atb_s0", "atb_s1", "atb_s2", "atb_s3",
    "eq_cultures", "eq_s0",
    "gtdb_s0", "gtdb_s1", "gtdb_s2", "gtdb_s3",
    "mgnify18_s0", "mgnify18_s1",
    "spire_s0", "spire_s1", "spire_s2", "spire_s3",
]


def extract_v8_shard_to_shm(tag: str, dst: Path) -> None:
    member = f"gspa-v8.0/work/all_v8_genes/{tag}.parquet"
    off = sz = 0
    with open(ARCHIVE_DIR / "gspa-v8.0.tar.index.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[0] == member:
                off, sz = int(ps[4]), int(ps[2])
                break
    assert sz > 0, f"Member {member} not found in gspa-v8.0.tar.index.tsv"
    with open(ARCHIVE_DIR / "gspa-v8.0.tar", "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(16 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)


def build_arm_sql(arm: str, shard_id: int, out_pairs_dir: Path, out_flanks_dir: Path) -> str:
    if arm == "real":
        src_cte = """
        SELECT g_idx, lineage_idx, genus_idx, phylum_idx, contig_id, contig_len_genes,
               pos_in_contig, start_bp, end_bp, strand, fam_int
        FROM base_genes
        """
    else:
        # Exact within-contig gene-order shuffle: preserves exact (start_bp, end_bp, strand, contig_len_genes) skeleton
        src_cte = """
        WITH skel AS (
            SELECT g_idx, lineage_idx, genus_idx, phylum_idx, contig_id, contig_len_genes,
                   pos_in_contig, start_bp, end_bp, strand,
                   ROW_NUMBER() OVER (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig) AS rn
            FROM base_genes
        ),
        perm AS (
            SELECT g_idx, contig_id, fam_int,
                   ROW_NUMBER() OVER (
                       PARTITION BY g_idx, contig_id
                       ORDER BY hash(g_idx, contig_id, pos_in_contig, 2026121101::BIGINT), pos_in_contig
                   ) AS rn
            FROM base_genes
        )
        SELECT s.g_idx, s.lineage_idx, s.genus_idx, s.phylum_idx, s.contig_id, s.contig_len_genes,
               s.pos_in_contig, s.start_bp, s.end_bp, s.strand, p.fam_int
        FROM skel s
        JOIN perm p ON s.g_idx = p.g_idx AND s.contig_id = p.contig_id AND s.rn = p.rn
        """

    return f"""
CREATE OR REPLACE TEMP TABLE arm_genes AS
WITH raw_ord AS (
    {src_cte}
),
with_prev AS (
    SELECT
        *,
        LAG(end_bp) OVER (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig) AS prev_end,
        LAG(strand) OVER (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig) AS prev_strand
    FROM raw_ord
),
with_break AS (
    SELECT
        g_idx, lineage_idx, genus_idx, phylum_idx, contig_id, contig_len_genes,
        pos_in_contig, start_bp, end_bp, strand, fam_int,
        CASE WHEN prev_strand IS NOT NULL AND strand = prev_strand AND (start_bp - prev_end) <= 60 THEN 0 ELSE 1 END AS is_new_op
    FROM with_prev
)
SELECT
    g_idx, lineage_idx, genus_idx, phylum_idx, contig_id, contig_len_genes,
    pos_in_contig, start_bp, end_bp, strand, fam_int,
    SUM(is_new_op) OVER (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig ROWS UNBOUNDED PRECEDING)::INTEGER AS op60_id
FROM with_break;

-- Emit conserved neighbour pairs (k = 1..4; all singletons preserved as fam_int=0 placeholders so lags & gaps are exact)
CREATE OR REPLACE TEMP TABLE lagged AS
SELECT
    g_idx, lineage_idx, genus_idx, phylum_idx, contig_len_genes,
    start_bp, end_bp, strand, fam_int AS f0, op60_id AS op0,
    LAG(fam_int, 1) OVER w AS f1, LAG(end_bp, 1) OVER w AS e1, LAG(strand, 1) OVER w AS s1, LAG(op60_id, 1) OVER w AS op1,
    LAG(fam_int, 2) OVER w AS f2, LAG(end_bp, 2) OVER w AS e2, LAG(strand, 2) OVER w AS s2, LAG(op60_id, 2) OVER w AS op2,
    LAG(fam_int, 3) OVER w AS f3, LAG(end_bp, 3) OVER w AS e3, LAG(strand, 3) OVER w AS s3, LAG(op60_id, 3) OVER w AS op3,
    LAG(fam_int, 4) OVER w AS f4, LAG(end_bp, 4) OVER w AS e4, LAG(strand, 4) OVER w AS s4, LAG(op60_id, 4) OVER w AS op4
FROM arm_genes
WINDOW w AS (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig);

CREATE OR REPLACE TEMP TABLE raw_pairs AS
-- k = 1 (adjacent)
SELECT
    LEAST(f0, f1) AS fam_a, GREATEST(f0, f1) AS fam_b,
    lineage_idx, genus_idx, phylum_idx, g_idx,
    1::SMALLINT AS k,
    (strand = s1) AS same_strand,
    (op0 = op1) AS is_op60,
    (start_bp - e1) AS gap_bp,
    (contig_len_genes >= 10) AS ge10contig,
    ((strand = '+' AND f1 < f0) OR (strand = '-' AND f0 < f1)) AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f1 > 0 AND f0 != f1
UNION ALL
-- k = 2
SELECT
    LEAST(f0, f2) AS fam_a, GREATEST(f0, f2) AS fam_b,
    lineage_idx, genus_idx, phylum_idx, g_idx,
    2::SMALLINT AS k,
    (strand = s2) AS same_strand,
    (op0 = op2) AS is_op60,
    (start_bp - e2) AS gap_bp,
    (contig_len_genes >= 10) AS ge10contig,
    false AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f2 > 0 AND f0 != f2
UNION ALL
-- k = 3
SELECT
    LEAST(f0, f3) AS fam_a, GREATEST(f0, f3) AS fam_b,
    lineage_idx, genus_idx, phylum_idx, g_idx,
    3::SMALLINT AS k,
    (strand = s3) AS same_strand,
    (op0 = op3) AS is_op60,
    (start_bp - e3) AS gap_bp,
    (contig_len_genes >= 10) AS ge10contig,
    false AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f3 > 0 AND f0 != f3
UNION ALL
-- k = 4 (same-strand or operon only to prune noisy distant opposite-strand pairs)
SELECT
    LEAST(f0, f4) AS fam_a, GREATEST(f0, f4) AS fam_b,
    lineage_idx, genus_idx, phylum_idx, g_idx,
    4::SMALLINT AS k,
    (strand = s4) AS same_strand,
    (op0 = op4) AS is_op60,
    (start_bp - e4) AS gap_bp,
    (contig_len_genes >= 10) AS ge10contig,
    false AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f4 > 0 AND f0 != f4 AND (strand = s4 OR op0 = op4);

-- Deduplicate per (fam_a, fam_b, lineage_idx) and write into 32 hash buckets
COPY (
    SELECT
        ((CAST(fam_a AS UBIGINT) * 2654435761::UBIGINT + CAST(fam_b AS UBIGINT)) & 31)::TINYINT AS bucket,
        fam_a,
        fam_b,
        lineage_idx,
        MIN(genus_idx)::INTEGER AS genus_idx,
        MIN(phylum_idx)::SMALLINT AS phylum_idx,
        (
            1
            | (CASE WHEN BOOL_OR(k <= 3 AND same_strand AND gap_bp <= 5000) THEN 2 ELSE 0 END)
            | (CASE WHEN BOOL_OR(is_op60) THEN 4 ELSE 0 END)
            | (CASE WHEN BOOL_OR(k = 1) THEN 8 ELSE 0 END)
            | (CASE WHEN BOOL_OR(k = 1 AND same_strand AND gap_bp <= 300) THEN 16 ELSE 0 END)
            | (CASE WHEN BOOL_OR(k = 1 AND same_strand AND gap_bp >= -50 AND gap_bp <= 10) THEN 32 ELSE 0 END)
            | (CASE WHEN BOOL_OR(k = 1 AND same_strand AND gap_bp >= -50 AND gap_bp <= 0) THEN 64 ELSE 0 END)
            | (CASE WHEN BOOL_OR(ge10contig) THEN 128 ELSE 0 END)
            | (CASE WHEN BOOL_OR(k = 1 AND same_strand AND a_5p_of_b) THEN 256 ELSE 0 END)
            | (CASE WHEN BOOL_OR(k = 1 AND same_strand AND NOT a_5p_of_b) THEN 512 ELSE 0 END)
        )::USMALLINT AS flags,
        COUNT(DISTINCT g_idx)::INTEGER AS n_genomes,
        COALESCE(SUM(CASE WHEN k = 1 AND same_strand AND gap_bp BETWEEN -100 AND 1000 THEN gap_bp ELSE 0 END), 0)::BIGINT AS sum_gap_adj_ss,
        COUNT(*) FILTER (WHERE k = 1 AND same_strand AND gap_bp BETWEEN -100 AND 1000)::INTEGER AS n_adj_ss,
        COUNT(DISTINCT CASE WHEN k = 1 AND same_strand AND gap_bp BETWEEN -50 AND 10 THEN g_idx END)::INTEGER AS n_ov10_g
    FROM raw_pairs
    GROUP BY fam_a, fam_b, lineage_idx
) TO '{out_pairs_dir}' (FORMAT PARQUET, COMPRESSION ZSTD, PARTITION_BY (bucket), FILENAME_PATTERN 's{shard_id:02d}_{{i}}', OVERWRITE_OR_IGNORE true);

DROP TABLE raw_pairs;

-- Emit 1-for-1 conserved single-copy flank brackets (f_L - focal - f_R) for S1 exact slot replacement
-- Note: single-copy flanks inside genome g_idx; orientation-canonicalized (fwd <= rev)
CREATE OR REPLACE TEMP TABLE sc_fams AS
SELECT g_idx, fam_int
FROM arm_genes
WHERE fam_int > 0
GROUP BY g_idx, fam_int
HAVING COUNT(*) = 1;

COPY (
    WITH brackets AS (
        SELECT
            l.g_idx, l.lineage_idx, l.genus_idx, l.phylum_idx,
            l.f2 AS fL, l.f1 AS focal, l.f0 AS fR,
            CASE WHEN l.s2 = '+' THEN 1 ELSE -1 END AS dL,
            CASE WHEN l.strand = '+' THEN 1 ELSE -1 END AS dR
        FROM lagged l
        INNER JOIN sc_fams sL ON l.g_idx = sL.g_idx AND l.f2 = sL.fam_int
        INNER JOIN sc_fams sR ON l.g_idx = sR.g_idx AND l.f0 = sR.fam_int
        WHERE l.f2 > 0 AND l.f1 > 0 AND l.f0 > 0
          AND l.f2 != l.f0 AND l.f1 != l.f2 AND l.f1 != l.f0
          AND (l.start_bp - l.e2) <= 10000
    ),
    canon AS (
        SELECT
            lineage_idx, genus_idx, phylum_idx, g_idx, focal,
            CASE WHEN (fL < fR) OR (fL = fR AND dL <= -dR) THEN fL ELSE fR END AS slot_L,
            CASE WHEN (fL < fR) OR (fL = fR AND dL <= -dR) THEN fR ELSE fL END AS slot_R,
            CASE WHEN (fL < fR) OR (fL = fR AND dL <= -dR)
                 THEN ((CASE WHEN dL > 0 THEN 1 ELSE 0 END) * 2 + (CASE WHEN dR > 0 THEN 1 ELSE 0 END))::TINYINT
                 ELSE ((CASE WHEN -dR > 0 THEN 1 ELSE 0 END) * 2 + (CASE WHEN -dL > 0 THEN 1 ELSE 0 END))::TINYINT
            END AS dir_code
        FROM brackets
    )
    SELECT
        ((CAST(slot_L AS UBIGINT) * 2654435761::UBIGINT + CAST(slot_R AS UBIGINT)) & 31)::TINYINT AS bucket,
        slot_L, slot_R, dir_code, focal, lineage_idx,
        MIN(genus_idx)::INTEGER AS genus_idx,
        MIN(phylum_idx)::SMALLINT AS phylum_idx,
        COUNT(DISTINCT g_idx)::INTEGER AS n_genomes
    FROM canon
    GROUP BY slot_L, slot_R, dir_code, focal, lineage_idx
) TO '{out_flanks_dir}' (FORMAT PARQUET, COMPRESSION ZSTD, PARTITION_BY (bucket), FILENAME_PATTERN 's{shard_id:02d}_{{i}}', OVERWRITE_OR_IGNORE true);

DROP TABLE sc_fams;
DROP TABLE lagged;
DROP TABLE arm_genes;
"""


def main() -> None:
    shard_id = int(sys.argv[1])
    t0 = time.time()
    shm_dir = Path(f"/dev/shm/ctx02a_s{shard_id:02d}_{os.getpid()}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp = shm_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    pairs_real = WORK / "pairs_real" / f"s{shard_id:02d}"
    pairs_scr = WORK / "pairs_scrambled" / f"s{shard_id:02d}"
    flanks_real = WORK / "flanks_real" / f"s{shard_id:02d}"
    flanks_scr = WORK / "flanks_scrambled" / f"s{shard_id:02d}"
    pres_lin = WORK / "presence_lineage" / f"s{shard_id:02d}"
    pres_gen = WORK / "presence_genome"
    for d in (pairs_real, pairs_scr, flanks_real, flanks_scr, pres_lin):
        if d.exists():
            shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True, exist_ok=True)
    for d in (pres_gen, WORK / "receipts"):
        d.mkdir(parents=True, exist_ok=True)

    try:
        if shard_id < 16:
            tag = V8_SHARDS[shard_id]
            local_pq = shm_dir / f"{tag}.parquet"
            t_ex = time.time()
            extract_v8_shard_to_shm(tag, local_pq)
            print(f"[shard {shard_id:02d} {tag}] extracted {local_pq.stat().st_size/1e6:.1f} MB to /dev/shm in {time.time()-t_ex:.1f}s", flush=True)
            load_sql = f"""
            CREATE TEMP TABLE base_genes AS
            SELECT
                gk.g_idx,
                gk.lineage_idx,
                gk.genus_idx,
                gk.phylum_idx,
                g.contig_id,
                g.contig_len_genes::INTEGER AS contig_len_genes,
                g.pos_in_contig::INTEGER AS pos_in_contig,
                g.start_bp::BIGINT AS start_bp,
                g.end_bp::BIGINT AS end_bp,
                g.strand,
                CASE
                    WHEN g.fam_id IS NULL OR g.fam_id = '' THEN 0::INTEGER
                    WHEN af.fam_id IS NOT NULL THEN 0::INTEGER
                    ELSE COALESCE(fv.fam_int, 0::INTEGER)
                END AS fam_int
            FROM read_parquet('{local_pq}') g
            INNER JOIN read_parquet('{SHARED}/genome_join_keys_477k.parquet') gk ON g.genome_id = gk.join_key
            LEFT JOIN read_parquet('{SHARED}/fam_vocab_all_multi.parquet') fv ON g.fam_id = fv.fam_id
            LEFT JOIN read_parquet('{SHARED}/antifam_all.parquet') af ON g.fam_id = af.fam_id;
            """
        else:
            tag = "rakpr_722"
            rakpr_pq = SHARED / "refs_ctx/v951_eq_rakpr_722_genes.parquet"
            load_sql = f"""
            CREATE TEMP TABLE base_genes AS
            SELECT
                gk.g_idx,
                gk.lineage_idx,
                gk.genus_idx,
                gk.phylum_idx,
                g.contig AS contig_id,
                g.contig_n_genes::INTEGER AS contig_len_genes,
                g.pos_in_contig::INTEGER AS pos_in_contig,
                g.start_bp::BIGINT AS start_bp,
                g.end_bp::BIGINT AS end_bp,
                g.strand,
                CASE
                    WHEN g.is_antifam THEN 0::INTEGER
                    WHEN g.entry_id IS NULL OR g.entry_id = '' THEN 0::INTEGER
                    WHEN af.fam_id IS NOT NULL THEN 0::INTEGER
                    ELSE COALESCE(fv.fam_int, 0::INTEGER)
                END AS fam_int
            FROM read_parquet('{rakpr_pq}') g
            INNER JOIN read_parquet('{SHARED}/genome_join_keys_477k.parquet') gk ON g.genome_id = gk.join_key
            LEFT JOIN read_parquet('{SHARED}/fam_vocab_all_multi.parquet') fv ON g.entry_id = fv.fam_id
            LEFT JOIN read_parquet('{SHARED}/antifam_all.parquet') af ON g.entry_id = af.fam_id;
            """

        stats_tsv = shm_dir / "stats.tsv"
        sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

{load_sql}

COPY (
    SELECT COUNT(*)::BIGINT AS n_genes,
           COUNT(DISTINCT g_idx)::BIGINT AS n_genomes,
           COUNT(DISTINCT lineage_idx)::BIGINT AS n_lineages,
           COUNT(*) FILTER (WHERE fam_int > 0)::BIGINT AS n_genes_clustered
    FROM base_genes
) TO '{stats_tsv}' (HEADER true, DELIMITER '\t');

-- Presence by lineage (32 hash buckets by fam_int for exact lineage counts & S1 anti-co-occurrence)
COPY (
    SELECT
        (fam_int & 31)::TINYINT AS bucket,
        fam_int,
        lineage_idx,
        MIN(genus_idx)::INTEGER AS genus_idx,
        MIN(phylum_idx)::SMALLINT AS phylum_idx,
        COUNT(DISTINCT g_idx)::INTEGER AS n_genomes
    FROM base_genes
    WHERE fam_int > 0
    GROUP BY fam_int, lineage_idx
) TO '{pres_lin}' (FORMAT PARQUET, COMPRESSION ZSTD, PARTITION_BY (bucket), FILENAME_PATTERN 's{shard_id:02d}_{{i}}', OVERWRITE_OR_IGNORE true);

-- Exact genome presence per shard for S5 (keep families occurring in >= 5 genomes catalog-wide or in dev/targets)
COPY (
    SELECT DISTINCT b.fam_int, b.g_idx
    FROM base_genes b
    INNER JOIN read_parquet('{SHARED}/fam_vocab_all_multi.parquet') fv ON b.fam_int = fv.fam_int
    WHERE b.fam_int > 0 AND fv.n_genomes_v95 >= 5
    ORDER BY b.fam_int, b.g_idx
) TO '{pres_gen}/s{shard_id:02d}.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

{build_arm_sql("real", shard_id, pairs_real, flanks_real)}
{build_arm_sql("contig_scrambled", shard_id, pairs_scr, flanks_scr)}
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        with open(stats_tsv) as f:
            hdr = f.readline().strip().split("\t")
            vals = f.readline().strip().split("\t")
            stats = {k: int(v) for k, v in zip(hdr, vals)}
        receipt = {
            "shard_id": shard_id,
            "tag": tag,
            "wall_seconds": round(time.time() - t0, 2),
            "stats": stats,
        }
        with open(WORK / "receipts" / f"map_s{shard_id:02d}.json", "w") as f:
            json.dump(receipt, f, indent=2)
        print(f"DONE shard {shard_id:02d} ({tag}) in {receipt['wall_seconds']}s: {stats}", flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
