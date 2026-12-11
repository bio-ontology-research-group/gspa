#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S1 Step 02a (Consolidate 3-Arm Candidates, Foldseek Structural Homology Check,
& Prepare 16-Shard DIAMOND --ultra-sensitive -e 1e-3 Homology Check):
1. Consolidates all 16 `cand_shards/s1_cand_s*.parquet` across `real`, `contig_scrambled`, `genome_scrambled`.
2. Runs 100% label-free Foldseek structural homology check (`has_struct_sim_foldseek`) via:
   - Direct Foldseek 3Di hits (A->B or B->A, evalue <= 1e-3) in `v5_a1_planetary_3di_vs_t1prok.parquet`
   - Shared structural template hits (A->T and B->T, evalue <= 1e-3) in `v5_a1_planetary_3di_vs_sprot.parquet`
     and `v5_a1_planetary_3di_vs_t1prok.parquet` (reads ONLY query/target/evalue — ZERO functional annotations!).
3. Extracts representative AA sequences for ALL unique candidate families in O(1) from `shared/catalog_reps_multi.faa`,
   builds `s1_cand_reps.dmnd`, and partitions queries + exact candidate-partner lookup tables into 16 shards for
   parallel `diamond blastp --ultra-sensitive -e 1e-3` (Step 02b).
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
S1_WORK = CTX_DIR / "s1_same_position/work"
CAND_DIR = S1_WORK / "cand_shards"
Q_DIR = S1_WORK / "dmnd_q_shards"
DUCKDB = "/project/k10018/sw/bin/duckdb"
DIAMOND = "/project/k10018/sw/envs/diamond-2.1.11/bin/diamond"
N_SHARDS = 16


def extract_tar_member(tar_name: str, member: str, dst: Path) -> None:
    off = sz = 0
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[0] == member:
                off, sz = int(ps[4]), int(ps[2])
                break
    assert sz > 0, f"Not found: {tar_name}:{member}"
    with open(ARCHIVE_DIR / tar_name, "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(16 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)


def main() -> None:
    t0 = time.time()
    assert len(list(CAND_DIR.glob("receipt_s*.json"))) == 16, "Not all 16 S1 candidate shards completed!"
    Q_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = S1_WORK / f"_tmp_02a_{os.getpid()}"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    shm_dir = Path(f"/dev/shm/ctx_s1_02a_{os.getpid()}")
    shm_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Consolidate all 16 shards and attach string fam_id
        print("=== [S1 02a 1/4] Consolidating 16 candidate shards across all 3 arms ===", flush=True)
        all_cand_pq = S1_WORK / "s1_all_cand_pairs.parquet"
        uniq_fams_tsv = tmp_dir / "uniq_fams.tsv"
        ddb_tmp = tmp_dir / "ddb"
        ddb_tmp.mkdir(parents=True, exist_ok=True)

        sql_c = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fv AS SELECT fam_int, fam_id FROM read_parquet('{SHARED}/fam_vocab_all_multi.parquet');

COPY (
    SELECT
        c.fam_a, c.fam_b,
        va.fam_id AS fam_a_id, vb.fam_id AS fam_b_id,
        c.arm, c.n_shared_neighbors, c.neighbor_cosine, c.neighbor_jaccard,
        c.n_flank_brackets, c.max_flank_min_genera,
        c.n_lineages_a, c.n_lineages_b, c.n_genera_a, c.n_genera_b,
        c.n_shared_lineages, c.cooccur_frac_lin, c.n_shared_genera, c.cooccur_frac_gen,
        c.n_genera_pair_union, c.n_families_tax_pair_union, c.n_phyla_pair_union
    FROM read_parquet('{CAND_DIR}/s1_cand_s*.parquet') c
    INNER JOIN fv va ON c.fam_a = va.fam_int
    INNER JOIN fv vb ON c.fam_b = vb.fam_int
) TO '{all_cand_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT DISTINCT fam_id FROM (
        SELECT fam_a_id AS fam_id FROM read_parquet('{all_cand_pq}')
        UNION ALL
        SELECT fam_b_id AS fam_id FROM read_parquet('{all_cand_pq}')
    ) ORDER BY fam_id
) TO '{uniq_fams_tsv}' (HEADER false);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_c.encode(), check=True)
        # Clean cand_shards immediately after consolidation!
        shutil.rmtree(CAND_DIR, ignore_errors=True)
        uniq_fams = [line.strip() for line in open(uniq_fams_tsv) if line.strip()]
        uniq_fam_set = set(uniq_fams)
        print(f"  Consolidated candidate pairs; unique families: {len(uniq_fams):,} ({time.time()-t0:.1f}s)", flush=True)

        # 2. Label-free Foldseek structural homology check (direct hit OR shared structural template at evalue <= 1e-3!)
        print("=== [S1 02a 2/4] Running 100% label-free Foldseek structural homology check (sprot + t1prok, e<=1e-3) ===", flush=True)
        p_fs_sp = shm_dir / "v5_3di_sprot.parquet"
        p_fs_t1 = shm_dir / "v5_3di_t1prok.parquet"
        extract_tar_member("gspa-ml-v5.tar", "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet", p_fs_sp)
        extract_tar_member("gspa-ml-v5.tar", "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet", p_fs_t1)

        fs_hits_pq = S1_WORK / "s1_foldseek_pair_hits.parquet"
        sql_fs = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE cand_u AS
SELECT DISTINCT fam_a_id, fam_b_id FROM read_parquet('{all_cand_pq}');

CREATE TEMP TABLE cand_f AS
SELECT fam_id FROM read_csv('{uniq_fams_tsv}', header=false, columns={{'fam_id':'VARCHAR'}});

-- Bridge atlas_v1_fam_id (and direct exact fam_id) -> v951 fam_id strictly via label-free crosswalk!
CREATE TEMP TABLE id_br AS
SELECT DISTINCT raw_id, v951_id FROM (
    SELECT fam_id AS raw_id, fam_id AS v951_id FROM cand_f
    UNION ALL
    SELECT atlas_v1_fam_id AS raw_id, fam_id AS v951_id
    FROM read_parquet('{REFS_V96}/a01_crosswalk/v96_family_crosswalk.parquet')
    WHERE atlas_v1_fam_id IS NOT NULL AND fam_id IN (SELECT fam_id FROM cand_f)
);

-- Label-free Foldseek edges: ONLY (fam_id, template_id, evalue <= 1e-3); ZERO annotation columns read!
CREATE TEMP TABLE fam_tpl AS
SELECT b.v951_id AS fam_id, 'SP:' || s.target AS tpl_id, MIN(s.evalue)::DOUBLE AS eval
FROM read_parquet('{p_fs_sp}') s
INNER JOIN id_br b ON s.fam_id = b.raw_id
WHERE s.evalue <= 1e-3
GROUP BY 1, 2
UNION ALL
SELECT b.v951_id AS fam_id, 'T1:' || t.target AS tpl_id, MIN(t.evalue)::DOUBLE AS eval
FROM read_parquet('{p_fs_t1}') t
INNER JOIN id_br b ON t.fam_id = b.raw_id
WHERE t.evalue <= 1e-3
GROUP BY 1, 2;

-- Direct Foldseek hit between candidate pair A and B in t1prok
CREATE TEMP TABLE fs_direct AS
SELECT LEAST(bq.v951_id, bt.v951_id) AS fam_a_id,
       GREATEST(bq.v951_id, bt.v951_id) AS fam_b_id,
       MIN(t.evalue)::DOUBLE AS min_eval
FROM read_parquet('{p_fs_t1}') t
INNER JOIN id_br bq ON t.fam_id = bq.raw_id
INNER JOIN id_br bt ON t.target = bt.raw_id
WHERE t.evalue <= 1e-3 AND bq.v951_id != bt.v951_id
GROUP BY 1, 2;

-- Shared structural template between candidate pair A and B (keep only candidate pairs!)
CREATE TEMP TABLE fs_shared AS
SELECT c.fam_a_id, c.fam_b_id,
       COUNT(*)::INTEGER AS n_shared_tpl,
       MIN(GREATEST(a.eval, b.eval))::DOUBLE AS min_shared_eval
FROM cand_u c
INNER JOIN fam_tpl a ON c.fam_a_id = a.fam_id
INNER JOIN fam_tpl b ON c.fam_b_id = b.fam_id AND a.tpl_id = b.tpl_id
GROUP BY 1, 2;

COPY (
    SELECT
        c.fam_a_id,
        c.fam_b_id,
        (d.min_eval IS NOT NULL) AS fs_direct_hit,
        COALESCE(s.n_shared_tpl, 0)::INTEGER AS fs_n_shared_tpl,
        LEAST(COALESCE(d.min_eval, 1.0), COALESCE(s.min_shared_eval, 1.0))::DOUBLE AS min_fs_evalue
    FROM cand_u c
    LEFT JOIN fs_direct d ON c.fam_a_id = d.fam_a_id AND c.fam_b_id = d.fam_b_id
    LEFT JOIN fs_shared s ON c.fam_a_id = s.fam_a_id AND c.fam_b_id = s.fam_b_id
    WHERE d.min_eval IS NOT NULL OR s.n_shared_tpl IS NOT NULL
) TO '{fs_hits_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_fs.encode(), check=True)
        p_fs_sp.unlink(missing_ok=True)
        p_fs_t1.unlink(missing_ok=True)
        n_fs_pairs = pq.read_metadata(fs_hits_pq).num_rows
        print(f"  Foldseek structural homology pairs flagged (e<=1e-3): {n_fs_pairs:,} ({time.time()-t0:.1f}s)", flush=True)

        # 3. Extract AA reps in O(1) for ALL unique candidate families -> build DIAMOND DB + 16 query shards!
        print("=== [S1 02a 3/4] Extracting candidate AA reps in O(1) & building DIAMOND DB + 16 query shards ===", flush=True)
        idx_tbl = pq.read_table(SHARED / "catalog_reps_md5_index.parquet", columns=["fam_id", "faa_offset"])
        offsets_to_read = []
        for fid, off in zip(idx_tbl["fam_id"].to_pylist(), idx_tbl["faa_offset"].to_pylist()):
            if fid in uniq_fam_set:
                offsets_to_read.append((off, fid))
        del idx_tbl
        offsets_to_read.sort()

        all_faa = shm_dir / "s1_all_cand_reps.faa"
        q_fouts = [open(Q_DIR / f"q_{s:02d}.faa", "wb", buffering=4 << 20) for s in range(N_SHARDS)]
        fam_to_qshard: dict[str, int] = {}
        n_extracted = 0
        try:
            with open(SHARED / "catalog_reps_multi.faa", "rb") as fin, open(all_faa, "wb", buffering=16 << 20) as fall:
                for off, fid in offsets_to_read:
                    fin.seek(off)
                    h = fin.readline()
                    seq = fin.readline()
                    fall.write(h)
                    fall.write(seq)
                    qs = n_extracted % N_SHARDS
                    fam_to_qshard[fid] = qs
                    q_fouts[qs].write(h)
                    q_fouts[qs].write(seq)
                    n_extracted += 1
        finally:
            for fo in q_fouts:
                fo.close()

        print(f"  Extracted {n_extracted:,} / {len(uniq_fams):,} AA reps ({time.time()-t0:.1f}s)", flush=True)
        dmnd_db = S1_WORK / "s1_cand_reps.dmnd"
        subprocess.run([
            DIAMOND, "makedb", "--in", str(all_faa), "-d", str(dmnd_db), "--threads", "128", "--quiet"
        ], check=True)
        all_faa.unlink(missing_ok=True)
        print(f"  Built DIAMOND DB {dmnd_db} ({time.time()-t0:.1f}s)", flush=True)

        # 4. Write per-shard directed candidate-partner lookup files (BOTH directions so asymmetric hits are never missed!)
        print("=== [S1 02a 4/4] Writing 16 shard directed candidate-pair lookup tables ===", flush=True)
        qmap_pq = tmp_dir / "fam_qshard.parquet"
        pq.write_table(
            pa.table({
                "fam_id": pa.array(list(fam_to_qshard.keys()), type=pa.string()),
                "q_shard": pa.array(list(fam_to_qshard.values()), type=pa.int8()),
            }),
            qmap_pq,
            compression="zstd",
        )
        del fam_to_qshard

        copy_q = "\n".join(
            f"""COPY (
    SELECT q_id, t_id FROM dir_pairs WHERE q_shard = {s}
) TO '{Q_DIR}/pairs_q_{s:02d}.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);"""
            for s in range(N_SHARDS)
        )
        sql_q = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE qm AS SELECT fam_id, q_shard FROM read_parquet('{qmap_pq}');
CREATE TEMP TABLE cand_u AS SELECT DISTINCT fam_a_id, fam_b_id FROM read_parquet('{all_cand_pq}');
CREATE TEMP TABLE dir_pairs AS
SELECT c.fam_a_id AS q_id, c.fam_b_id AS t_id, q.q_shard FROM cand_u c INNER JOIN qm q ON c.fam_a_id = q.fam_id
UNION ALL
SELECT c.fam_b_id AS q_id, c.fam_a_id AS t_id, q.q_shard FROM cand_u c INNER JOIN qm q ON c.fam_b_id = q.fam_id;

{copy_q}
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_q.encode(), check=True)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "n_cand_pairs_total": pq.read_metadata(all_cand_pq).num_rows,
            "n_uniq_cand_fams": len(uniq_fams),
            "n_extracted_aa_reps": n_extracted,
            "n_foldseek_homolog_pairs": n_fs_pairs,
        }
        with open(S1_WORK / "s1_02a_prep_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
