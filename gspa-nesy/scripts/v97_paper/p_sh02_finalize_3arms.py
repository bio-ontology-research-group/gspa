#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Shared Rebuild Step 02 Finalize:
Consolidates the 3-arm neighbour graphs AND deduplicated (fam_int, lineage_idx) presence table
(for W4 Arm C), verifies exact row counts against context-round ctx_shared_02d_3arm_audit.json,
and removes _work_p02/.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
WORK = PAPER_SHARED / "_work_p02"
RED = WORK / "reduced"
DUCKDB = "/project/k10018/sw/bin/duckdb"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.time()
    assert len(list((WORK / "receipts").glob("map_s*.json"))) == 17
    assert len(list((RED / "receipts").glob("red_b*.json"))) == 32

    ddb_tmp = PAPER_SHARED / f"_tmp_fin02_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    audit_tsv = ddb_tmp / "audit.tsv"

    try:
        sql = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

COPY (SELECT * FROM read_parquet('{RED}/pairs_real/b*.parquet'))
  TO '{PAPER_SHARED}/neighbour_graph_3arm_real.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
COPY (SELECT * FROM read_parquet('{RED}/pairs_contig_scrambled/b*.parquet'))
  TO '{PAPER_SHARED}/neighbour_graph_3arm_contig_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
COPY (SELECT * FROM read_parquet('{RED}/pairs_genome_scrambled/b*.parquet'))
  TO '{PAPER_SHARED}/neighbour_graph_3arm_genome_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Deduplicated (fam_int, lineage_idx) across all 477,049 genomes for W4 Arm C!
COPY (
    SELECT DISTINCT fam_int, lineage_idx
    FROM read_parquet('{WORK}/lin_pres/s*.parquet')
    ORDER BY fam_int, lineage_idx
) TO '{PAPER_SHARED}/fam_lineage_presence_all.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT 'real_pairs_total' AS k, COUNT(*)::BIGINT AS v FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_real.parquet')
    UNION ALL SELECT 'real_op60_ge2gen', COUNT(*)::BIGINT FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_real.parquet') WHERE n_genera_op60 >= 2
    UNION ALL SELECT 'contig_scr_pairs_total', COUNT(*)::BIGINT FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_contig_scrambled.parquet')
    UNION ALL SELECT 'contig_scr_op60_ge2gen', COUNT(*)::BIGINT FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_contig_scrambled.parquet') WHERE n_genera_op60 >= 2
    UNION ALL SELECT 'genome_scr_pairs_total', COUNT(*)::BIGINT FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_genome_scrambled.parquet')
    UNION ALL SELECT 'genome_scr_op60_ge2gen', COUNT(*)::BIGINT FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_genome_scrambled.parquet') WHERE n_genera_op60 >= 2
    UNION ALL SELECT 'fam_lin_pres_rows', COUNT(*)::BIGINT FROM read_parquet('{PAPER_SHARED}/fam_lineage_presence_all.parquet')
) TO '{audit_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        metrics = {r["k"]: int(r["v"]) for r in csv.DictReader(open(audit_tsv), delimiter="\t")}

        # Cross-check exact row parity against archived ctx_shared_02d_3arm_audit.json!
        ctx_audit = json.load(open(CTX_REFS / "ctx_shared_02d_3arm_audit.json"))["metrics"]
        for k in ("real_pairs_total", "real_op60_ge2gen", "contig_scr_pairs_total", "contig_scr_op60_ge2gen", "genome_scr_pairs_total", "genome_scr_op60_ge2gen"):
            assert metrics[k] == ctx_audit[k], f"PARITY MISMATCH on {k}: rebuilt={metrics[k]} vs ctx={ctx_audit[k]}"

        shutil.rmtree(WORK, ignore_errors=True)
        outputs = {}
        for fn in (
            "neighbour_graph_3arm_real.parquet",
            "neighbour_graph_3arm_contig_scrambled.parquet",
            "neighbour_graph_3arm_genome_scrambled.parquet",
            "fam_lineage_presence_all.parquet",
        ):
            p = PAPER_SHARED / fn
            outputs[fn] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "exact_parity_with_ctx_shared_02d": True,
            "metrics": metrics,
            "outputs": outputs,
            "intermediates_cleaned": not WORK.exists(),
        }
        with open(PAPER_SHARED / "p_sh02_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(json.dumps(metrics, indent=2), flush=True)
        print(f"=== DONE p_sh02 finalize (100% EXACT PARITY WITH CONTEXT ROUND!) in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
