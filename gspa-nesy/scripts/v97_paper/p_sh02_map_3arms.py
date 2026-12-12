#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Shared Rebuild Step 02 Map (17 parallel shards):
Exact frozen ctx_shared_02d_map_3arms.py SQL for the 3-arm neighbour graph
(real, contig_scrambled, genome_scrambled; identical random hashes 2026121101 & 2026121109,
identical pair flag bitmasks & bucketing), omitting unneeded flank brackets and ALSO emitting
distinct (fam_int, lineage_idx) pairs per shard for W4 Arm C!
Reads read-only archived references from /project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/.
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
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
WORK = PAPER_SHARED / "_work_p02"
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
    assert sz > 0, f"Member {member} not found"
    with open(ARCHIVE_DIR / "gspa-v8.0.tar", "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(16 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)


def build_arm_sql(arm: str, shard_id: int, out_pairs_dir: Path) -> str:
    if arm == "real":
        src_cte = """
        SELECT g_idx, lineage_idx, genus_idx, family_idx, phylum_idx, contig_id, contig_len_genes,
               pos_in_contig, start_bp, end_bp, strand, fam_int
        FROM base_genes
        """
    elif arm == "contig_scrambled":
        src_cte = """
        WITH skel AS (
            SELECT g_idx, lineage_idx, genus_idx, family_idx, phylum_idx, contig_id, contig_len_genes,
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
        SELECT s.g_idx, s.lineage_idx, s.genus_idx, s.family_idx, s.phylum_idx, s.contig_id, s.contig_len_genes,
               s.pos_in_contig, s.start_bp, s.end_bp, s.strand, p.fam_int
        FROM skel s
        JOIN perm p ON s.g_idx = p.g_idx AND s.contig_id = p.contig_id AND s.rn = p.rn
        """
    else:
        src_cte = """
        WITH skel AS (
            SELECT g_idx, lineage_idx, genus_idx, family_idx, phylum_idx, contig_id, contig_len_genes,
                   pos_in_contig, start_bp, end_bp, strand,
                   ROW_NUMBER() OVER (PARTITION BY g_idx ORDER BY contig_id, pos_in_contig) AS rn
            FROM base_genes
        ),
        perm AS (
            SELECT g_idx, fam_int,
                   ROW_NUMBER() OVER (
                       PARTITION BY g_idx
                       ORDER BY hash(g_idx, contig_id, pos_in_contig, 2026121109::BIGINT), contig_id, pos_in_contig
                   ) AS rn
            FROM base_genes
        )
        SELECT s.g_idx, s.lineage_idx, s.genus_idx, s.family_idx, s.phylum_idx, s.contig_id, s.contig_len_genes,
               s.pos_in_contig, s.start_bp, s.end_bp, s.strand, p.fam_int
        FROM skel s
        JOIN perm p ON s.g_idx = p.g_idx AND s.rn = p.rn
        """

    return f"""
CREATE OR REPLACE TEMP TABLE arm_genes AS
WITH raw_ord AS ({src_cte}),
with_prev AS (
    SELECT *,
           LAG(end_bp) OVER (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig) AS prev_end,
           LAG(strand) OVER (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig) AS prev_strand
    FROM raw_ord
),
with_break AS (
    SELECT g_idx, lineage_idx, genus_idx, family_idx, phylum_idx, contig_id, contig_len_genes,
           pos_in_contig, start_bp, end_bp, strand, fam_int,
           CASE WHEN prev_strand IS NOT NULL AND strand = prev_strand AND (start_bp - prev_end) <= 60 THEN 0 ELSE 1 END AS is_new_op
    FROM with_prev
)
SELECT g_idx, lineage_idx, genus_idx, family_idx, phylum_idx, contig_id, contig_len_genes,
       pos_in_contig, start_bp, end_bp, strand, fam_int,
       SUM(is_new_op) OVER (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig ROWS UNBOUNDED PRECEDING)::INTEGER AS op60_id
FROM with_break;

CREATE OR REPLACE TEMP TABLE lagged AS
SELECT
    g_idx, lineage_idx, genus_idx, family_idx, phylum_idx, contig_len_genes,
    start_bp, end_bp, strand, fam_int AS f0, op60_id AS op0,
    LAG(fam_int, 1) OVER w AS f1, LAG(end_bp, 1) OVER w AS e1, LAG(strand, 1) OVER w AS s1, LAG(op60_id, 1) OVER w AS op1,
    LAG(fam_int, 2) OVER w AS f2, LAG(end_bp, 2) OVER w AS e2, LAG(strand, 2) OVER w AS s2, LAG(op60_id, 2) OVER w AS op2,
    LAG(fam_int, 3) OVER w AS f3, LAG(end_bp, 3) OVER w AS e3, LAG(strand, 3) OVER w AS s3, LAG(op60_id, 3) OVER w AS op3,
    LAG(fam_int, 4) OVER w AS f4, LAG(end_bp, 4) OVER w AS e4, LAG(strand, 4) OVER w AS s4, LAG(op60_id, 4) OVER w AS op4
FROM arm_genes
WINDOW w AS (PARTITION BY g_idx, contig_id ORDER BY pos_in_contig);

CREATE OR REPLACE TEMP TABLE raw_pairs AS
SELECT LEAST(f0, f1) AS fam_a, GREATEST(f0, f1) AS fam_b,
       lineage_idx, genus_idx, family_idx, phylum_idx, g_idx, 1::SMALLINT AS k,
       (strand = s1) AS same_strand, (op0 = op1) AS is_op60, (start_bp - e1) AS gap_bp,
       (contig_len_genes >= 10) AS ge10contig,
       ((strand = '+' AND f1 < f0) OR (strand = '-' AND f0 < f1)) AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f1 > 0 AND f0 != f1
UNION ALL
SELECT LEAST(f0, f2) AS fam_a, GREATEST(f0, f2) AS fam_b,
       lineage_idx, genus_idx, family_idx, phylum_idx, g_idx, 2::SMALLINT AS k,
       (strand = s2) AS same_strand, (op0 = op2) AS is_op60, (start_bp - e2) AS gap_bp,
       (contig_len_genes >= 10) AS ge10contig, false AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f2 > 0 AND f0 != f2
UNION ALL
SELECT LEAST(f0, f3) AS fam_a, GREATEST(f0, f3) AS fam_b,
       lineage_idx, genus_idx, family_idx, phylum_idx, g_idx, 3::SMALLINT AS k,
       (strand = s3) AS same_strand, (op0 = op3) AS is_op60, (start_bp - e3) AS gap_bp,
       (contig_len_genes >= 10) AS ge10contig, false AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f3 > 0 AND f0 != f3
UNION ALL
SELECT LEAST(f0, f4) AS fam_a, GREATEST(f0, f4) AS fam_b,
       lineage_idx, genus_idx, family_idx, phylum_idx, g_idx, 4::SMALLINT AS k,
       (strand = s4) AS same_strand, (op0 = op4) AS is_op60, (start_bp - e4) AS gap_bp,
       (contig_len_genes >= 10) AS ge10contig, false AS a_5p_of_b
FROM lagged WHERE f0 > 0 AND f4 > 0 AND f0 != f4 AND (strand = s4 OR op0 = op4);

COPY (
    SELECT
        ((CAST(fam_a AS UBIGINT) * 2654435761::UBIGINT + CAST(fam_b AS UBIGINT)) & 31)::TINYINT AS bucket,
        fam_a, fam_b, lineage_idx,
        MIN(genus_idx)::INTEGER AS genus_idx,
        MIN(family_idx)::INTEGER AS family_idx,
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
            | (CASE WHEN BOOL_OR(k = 1 AND same_strand AND gap_bp > 50 AND gap_bp <= 2000) THEN 1024 ELSE 0 END)
        )::USMALLINT AS flags,
        COUNT(DISTINCT g_idx)::INTEGER AS n_genomes,
        COALESCE(SUM(CASE WHEN k = 1 AND same_strand AND gap_bp BETWEEN -100 AND 1000 THEN gap_bp ELSE 0 END), 0)::BIGINT AS sum_gap_adj_ss,
        COUNT(*) FILTER (WHERE k = 1 AND same_strand AND gap_bp BETWEEN -100 AND 1000)::INTEGER AS n_adj_ss,
        COUNT(DISTINCT CASE WHEN k = 1 AND same_strand AND gap_bp BETWEEN -50 AND 10 THEN g_idx END)::INTEGER AS n_ov10_g
    FROM raw_pairs
    GROUP BY fam_a, fam_b, lineage_idx
) TO '{out_pairs_dir}' (FORMAT PARQUET, COMPRESSION ZSTD, PARTITION_BY (bucket), FILENAME_PATTERN 's{shard_id:02d}_{{i}}', OVERWRITE_OR_IGNORE true);

DROP TABLE raw_pairs;
DROP TABLE lagged;
DROP TABLE arm_genes;
"""


def main() -> None:
    shard_id = int(sys.argv[1])
    t0 = time.time()
    shm_dir = Path(f"/dev/shm/p02_s{shard_id:02d}_{os.getpid()}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp = shm_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    dirs = {
        "pairs_real": WORK / "pairs_real" / f"s{shard_id:02d}",
        "pairs_contig_scr": WORK / "pairs_contig_scrambled" / f"s{shard_id:02d}",
        "pairs_genome_scr": WORK / "pairs_genome_scrambled" / f"s{shard_id:02d}",
    }
    for d in dirs.values():
        if d.exists():
            shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True, exist_ok=True)
    lin_dir = WORK / "lin_pres"
    lin_dir.mkdir(parents=True, exist_ok=True)
    (WORK / "receipts").mkdir(parents=True, exist_ok=True)
    lin_pq = lin_dir / f"s{shard_id:02d}.parquet"

    try:
        if shard_id < 16:
            tag = V8_SHARDS[shard_id]
            local_pq = shm_dir / f"{tag}.parquet"
            extract_v8_shard_to_shm(tag, local_pq)
            load_sql = f"""
            CREATE TEMP TABLE base_genes AS
            SELECT
                gk.g_idx, gk.lineage_idx, gk.genus_idx, gk.family_idx, gk.phylum_idx,
                g.contig_id, g.contig_len_genes::INTEGER AS contig_len_genes,
                g.pos_in_contig::INTEGER AS pos_in_contig,
                g.start_bp::BIGINT AS start_bp, g.end_bp::BIGINT AS end_bp, g.strand,
                CASE
                    WHEN g.fam_id IS NULL OR g.fam_id = '' THEN 0::INTEGER
                    WHEN af.fam_id IS NOT NULL THEN 0::INTEGER
                    ELSE COALESCE(fv.fam_int, 0::INTEGER)
                END AS fam_int
            FROM read_parquet('{local_pq}') g
            INNER JOIN read_parquet('{CTX_REFS}/genome_join_keys_477k.parquet') gk ON g.genome_id = gk.join_key
            LEFT JOIN read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet') fv ON g.fam_id = fv.fam_id
            LEFT JOIN read_parquet('{CTX_REFS}/antifam_all.parquet') af ON g.fam_id = af.fam_id;
            """
        else:
            tag = "rakpr_722"
            rakpr_pq = CTX_REFS / "refs_ctx/v951_eq_rakpr_722_genes.parquet"
            load_sql = f"""
            CREATE TEMP TABLE base_genes AS
            SELECT
                gk.g_idx, gk.lineage_idx, gk.genus_idx, gk.family_idx, gk.phylum_idx,
                g.contig AS contig_id, g.contig_n_genes::INTEGER AS contig_len_genes,
                g.pos_in_contig::INTEGER AS pos_in_contig,
                g.start_bp::BIGINT AS start_bp, g.end_bp::BIGINT AS end_bp, g.strand,
                CASE
                    WHEN g.is_antifam THEN 0::INTEGER
                    WHEN g.entry_id IS NULL OR g.entry_id = '' THEN 0::INTEGER
                    WHEN af.fam_id IS NOT NULL THEN 0::INTEGER
                    ELSE COALESCE(fv.fam_int, 0::INTEGER)
                END AS fam_int
            FROM read_parquet('{rakpr_pq}') g
            INNER JOIN read_parquet('{CTX_REFS}/genome_join_keys_477k.parquet') gk ON g.genome_id = gk.join_key
            LEFT JOIN read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet') fv ON g.entry_id = fv.fam_id
            LEFT JOIN read_parquet('{CTX_REFS}/antifam_all.parquet') af ON g.entry_id = af.fam_id;
            """

        sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

{load_sql}

-- Emit distinct (fam_int, lineage_idx) for W4 Arm C missing-step lineage check!
COPY (
    SELECT DISTINCT fam_int, lineage_idx
    FROM base_genes
    WHERE fam_int > 0
) TO '{lin_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

{build_arm_sql("real", shard_id, dirs["pairs_real"])}
{build_arm_sql("contig_scrambled", shard_id, dirs["pairs_contig_scr"])}
{build_arm_sql("genome_scrambled", shard_id, dirs["pairs_genome_scr"])}
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        rec = {"shard_id": shard_id, "tag": tag, "wall_seconds": round(time.time() - t0, 2)}
        with open(WORK / "receipts" / f"map_s{shard_id:02d}.json", "w") as f:
            json.dump(rec, f)
        print(f"DONE p_sh02 map shard {shard_id:02d} ({tag}) in {rec['wall_seconds']}s", flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
