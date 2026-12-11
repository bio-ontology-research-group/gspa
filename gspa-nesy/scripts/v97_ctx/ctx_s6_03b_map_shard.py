#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Step 03b (16-Shard MMseqs2 Search vs Catalog Representatives):
Maps rep90 shard S (0..15) against `shared/mmseqs_catalog_db/cat_db` at >= 50% seq id and >= 80% bidirectional
coverage (`--cov-mode 0`).
STRICT MEMBERSHIP ONLY (REVIEW_scorer.md): assigns canonical catalog `fam_id` ONLY; zero functional labels ride along!
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
MAP_DIR = CTX_DIR / "s6_within_species/work/map"
CAT_DB = SHARED / "mmseqs_catalog_db/cat_db"
MMSEQS = "/project/k10018/sw/envs/gspa-tools/bin/mmseqs"
DUCKDB = "/project/k10018/sw/bin/duckdb"


def main() -> None:
    s = int(sys.argv[1])
    t0 = time.time()
    q_faa = MAP_DIR / "rep90_shards" / f"rep90_s{s:02d}.faa"
    assert q_faa.exists(), f"Missing {q_faa}"
    out_dir = MAP_DIR / "cat_hits"
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = MAP_DIR / f"_tmp_03b_s{s:02d}_{os.getpid()}"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    try:
        q_db = tmp_dir / "q_db"
        res_db = tmp_dir / "res_db"
        mm_tmp = tmp_dir / "mm_tmp"
        mm_tmp.mkdir(parents=True, exist_ok=True)
        hits_tsv = tmp_dir / "hits.tsv"

        subprocess.run([MMSEQS, "createdb", str(q_faa), str(q_db), "-v", "1"], check=True)
        subprocess.run([
            MMSEQS, "search",
            str(q_db),
            str(CAT_DB),
            str(res_db),
            str(mm_tmp),
            "--min-seq-id", "0.50",
            "-c", "0.80",
            "--cov-mode", "0",
            "-s", "4.0",
            "--max-seqs", "5",
            "--threads", "128",
            "--split-memory-limit", "240G",
            "-v", "1",
        ], check=True)
        subprocess.run([
            MMSEQS, "convertalis",
            str(q_db),
            str(CAT_DB),
            str(res_db),
            str(hits_tsv),
            "--format-output", "query,target,fident,qcov,tcov,bits",
            "--threads", "64",
            "-v", "1",
        ], check=True)

        # Keep single best catalog fam_id per rep90_md5 (highest bits, tiebreak fident desc, target asc)
        out_pq = out_dir / f"cat_hits_s{s:02d}.parquet"
        sql = f"""
SET threads = 32;
COPY (
    SELECT query AS rep90_md5, target AS fam_id, fident::FLOAT AS fident, qcov::FLOAT AS qcov, tcov::FLOAT AS tcov, bits::INTEGER AS bits
    FROM read_csv('{hits_tsv}', delim='\t', header=false,
                  columns={{'query':'VARCHAR','target':'VARCHAR','fident':'FLOAT','qcov':'FLOAT','tcov':'FLOAT','bits':'INTEGER'}})
    WHERE fident >= 0.50 AND qcov >= 0.80 AND tcov >= 0.80
    QUALIFY ROW_NUMBER() OVER (PARTITION BY query ORDER BY bits DESC, fident DESC, target ASC) = 1
) TO '{out_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        rec = {"shard": s, "wall_seconds": round(time.time() - t0, 2), "bytes": out_pq.stat().st_size}
        with open(out_dir / f"receipt_s{s:02d}.json", "w") as f:
            json.dump(rec, f)
        print(f"DONE S6 03b shard {s:02d} in {rec['wall_seconds']}s ({rec['bytes']:,} bytes)", flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
