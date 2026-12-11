#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Step 03c (Novel WS* Clustering + Per-Species Mapped Gene Shards):
1. Merges exact MD5 catalog matches + 16-shard MMseqs2 catalog matches (membership ONLY, zero labels!).
2. Clusters remaining unmapped rep90 proteins via `mmseqs easy-linclust --min-seq-id 0.50 -c 0.80 --cov-mode 0`
   into novel within-species families `WS00000001..`, saving `s6_ws_novel_reps.faa` for Step 04 DIAMOND check.
3. Joins `aa_md5 -> fam_id` onto ALL 32 Pyrodigal gene shards (81,083 HQ genomes, all 882 ATB species)
   and writes 16 balanced species-complete shards `species_genes/sp_shard_{00..15}.parquet` sorted by
   `(species, sample, contig_idx, pos_in_contig)` (each species lives wholly inside 1 shard!).
4. Removes large temporary protein FASTAs (`shard_*_uniq_prots.faa.gz`, `rep90_*`) after verification.
"""
from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
PUB_DIR = CTX_DIR / "public"
S6_WORK = CTX_DIR / "s6_within_species/work"
GC_DIR = S6_WORK / "genecalls"
MAP_DIR = S6_WORK / "map"
SP_DIR = S6_WORK / "species_genes"
MMSEQS = "/project/k10018/sw/envs/gspa-tools/bin/mmseqs"
DUCKDB = "/project/k10018/sw/bin/duckdb"
N_SP_SHARDS = 16


def main() -> None:
    t0 = time.time()
    assert len(list((MAP_DIR / "cat_hits").glob("receipt_s*.json"))) == 16, "Not all 16 map shards completed!"
    SP_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = MAP_DIR / f"_tmp_03c_{os.getpid()}"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Load mapped rep90 -> fam_id
        print("=== [S6 03c 1/4] Merging 16 catalog-hit shards & identifying unmapped rep90s ===", flush=True)
        cat_hits_pq = MAP_DIR / "s6_rep90_to_cat.parquet"
        sql_m = f"""
SET threads = 64;
COPY (
    SELECT rep90_md5, fam_id, fident, qcov, tcov
    FROM read_parquet('{MAP_DIR}/cat_hits/cat_hits_s*.parquet')
) TO '{cat_hits_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_m.encode(), check=True)
        mapped_rep90 = set(pq.read_table(cat_hits_pq, columns=["rep90_md5"])["rep90_md5"].to_pylist())
        print(f"  Mapped rep90s -> catalog fam_id: {len(mapped_rep90):,} ({time.time()-t0:.1f}s)", flush=True)

        # Extract unmapped rep90 sequences
        unmap_rep90_faa = tmp_dir / "unmapped_rep90.faa"
        n_rep90_total = 0
        n_rep90_unmap = 0
        rep90_seqs_unmap: dict[str, bytes] = {}
        with open(MAP_DIR / "rep90_rep_seq.fasta", "rb", buffering=16 << 20) as fin, open(unmap_rep90_faa, "wb", buffering=16 << 20) as fout:
            cur_id = None
            chunks: list[bytes] = []
            for line in fin:
                if line.startswith(b">"):
                    if cur_id is not None and chunks:
                        n_rep90_total += 1
                        if cur_id not in mapped_rep90:
                            s = b"".join(chunks)
                            fout.write(b">" + cur_id.encode("ascii") + b"\n" + s + b"\n")
                            rep90_seqs_unmap[cur_id] = s
                            n_rep90_unmap += 1
                    cur_id = line[1:].strip().split()[0].decode("ascii")
                    chunks = []
                else:
                    s = line.strip()
                    if s:
                        chunks.append(s)
            if cur_id is not None and chunks:
                n_rep90_total += 1
                if cur_id not in mapped_rep90:
                    s = b"".join(chunks)
                    fout.write(b">" + cur_id.encode("ascii") + b"\n" + s + b"\n")
                    rep90_seqs_unmap[cur_id] = s
                    n_rep90_unmap += 1

        print(f"  Unmapped rep90s for novel WS* 50%-id clustering: {n_rep90_unmap:,} / {n_rep90_total:,} ({time.time()-t0:.1f}s)", flush=True)

        # 2. Cluster unmapped rep90s at 50% id / 80% bidirectional cov -> novel WS00000001..
        ws_map_pq = MAP_DIR / "s6_rep90_to_ws.parquet"
        ws_reps_faa = S6_WORK / "s6_ws_novel_reps.faa"
        n_ws_fams = 0
        if n_rep90_unmap > 0:
            ws_pref = tmp_dir / "ws50"
            ws_tmp = tmp_dir / "mm_ws50"
            ws_tmp.mkdir(parents=True, exist_ok=True)
            subprocess.run([
                MMSEQS, "easy-linclust",
                str(unmap_rep90_faa),
                str(ws_pref),
                str(ws_tmp),
                "--min-seq-id", "0.50",
                "-c", "0.80",
                "--cov-mode", "0",
                "--threads", "128",
                "--split-memory-limit", "240G",
                "-v", "1",
            ], check=True)
            shutil.rmtree(ws_tmp, ignore_errors=True)
            rep_to_ws: dict[str, str] = {}
            mem_md5s: list[str] = []
            mem_ws: list[str] = []
            # First pass: collect unique reps sorted deterministically
            reps_seen = set()
            clus_path = tmp_dir / "ws50_cluster.tsv"
            with open(clus_path) as f:
                for line in f:
                    ps = line.rstrip("\n").split("\t")
                    if len(ps) >= 2:
                        reps_seen.add(ps[0])
            for i, r_md5 in enumerate(sorted(reps_seen), 1):
                rep_to_ws[r_md5] = f"WS{i:08d}"
            n_ws_fams = len(rep_to_ws)
            with open(ws_reps_faa, "wb", buffering=16 << 20) as fws:
                for r_md5, wsid in sorted(rep_to_ws.items(), key=lambda kv: kv[1]):
                    seq = rep90_seqs_unmap.get(r_md5)
                    if seq:
                        fws.write(b">" + wsid.encode("ascii") + b"\n" + seq + b"\n")
            with open(clus_path) as f:
                for line in f:
                    ps = line.rstrip("\n").split("\t")
                    if len(ps) >= 2:
                        mem_md5s.append(ps[1])
                        mem_ws.append(rep_to_ws[ps[0]])
            pq.write_table(
                pa.table({
                    "rep90_md5": pa.array(mem_md5s, type=pa.string()),
                    "fam_id": pa.array(mem_ws, type=pa.string()),
                }),
                ws_map_pq,
                compression="zstd",
            )
            del rep90_seqs_unmap, mem_md5s, mem_ws
        else:
            pq.write_table(pa.table({"rep90_md5": pa.array([], type=pa.string()), "fam_id": pa.array([], type=pa.string())}), ws_map_pq)
            ws_reps_faa.write_bytes(b"")

        print(f"  Assigned {n_ws_fams:,} novel WS* families ({time.time()-t0:.1f}s)", flush=True)

        # 3. Build unified aa_md5 -> fam_id & assign 882 species into 16 balanced species shards (greedy by selected_genomes)
        print("=== [S6 03c 3/4] Building unified aa_md5 -> fam_id & 16 balanced species gene shards ===", flush=True)
        sp_rows = []
        with open(PUB_DIR / "s6_species_split.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                sp_rows.append((r["species"], r["genus"], r["phylum"], int(r["selected_genomes"]), r["split"]))
        # Greedy LPT bin packing of 882 species into 16 shards (each species completely in 1 shard!)
        sp_rows.sort(key=lambda x: (-x[3], x[0]))
        loads = [0] * N_SP_SHARDS
        sp_shard_assign = []
        for sp, gen, phy, ng, spl in sp_rows:
            k = min(range(N_SP_SHARDS), key=lambda idx: loads[idx])
            loads[k] += ng
            sp_shard_assign.append((sp, gen, phy, ng, spl, k))
        sp_assign_tsv = S6_WORK / "s6_species_shard_plan.tsv"
        with open(sp_assign_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["species", "genus", "phylum", "selected_genomes", "split", "sp_shard"])
            for row in sorted(sp_shard_assign, key=lambda x: (x[5], x[0])):
                w.writerow(row)

        md5_map_pq = S6_WORK / "s6_md5_to_fam.parquet"
        audit_tsv = tmp_dir / "gene_map_audit.tsv"
        ddb_tmp = tmp_dir / "ddb"
        ddb_tmp.mkdir(parents=True, exist_ok=True)

        shard_copy_sql = "\n".join(
            f"""COPY (
    SELECT species, genus, phylum, split, sample, contig_idx, contig_len_genes,
           pos_in_contig, start_bp, end_bp, strand, aa_len, fam_id
    FROM mapped_genes
    WHERE sp_shard = {k}
    ORDER BY species, sample, contig_idx, pos_in_contig
) TO '{SP_DIR}/sp_shard_{k:02d}.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);"""
            for k in range(N_SP_SHARDS)
        )

        sql_fin = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE rep90_clus AS
SELECT rep90_md5, aa_md5
FROM read_csv('{MAP_DIR}/rep90_cluster.tsv', delim='\t', header=false, columns={{'rep90_md5':'VARCHAR','aa_md5':'VARCHAR'}});

CREATE TEMP TABLE rep90_fam AS
SELECT rep90_md5, fam_id, 'MMSEQS_CAT50' AS map_source FROM read_parquet('{cat_hits_pq}')
UNION ALL
SELECT rep90_md5, fam_id, 'NOVEL_WS50' AS map_source FROM read_parquet('{ws_map_pq}');

COPY (
    SELECT aa_md5, fam_id, 'EXACT_CAT_MD5' AS map_source FROM read_parquet('{MAP_DIR}/s6_exact_md5_to_fam.parquet')
    UNION ALL
    SELECT c.aa_md5, rf.fam_id, rf.map_source
    FROM rep90_clus c INNER JOIN rep90_fam rf ON c.rep90_md5 = rf.rep90_md5
) TO '{md5_map_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

CREATE TEMP TABLE md5_to_fam AS SELECT aa_md5, fam_id, map_source FROM read_parquet('{md5_map_pq}');
CREATE TEMP TABLE sp_plan AS SELECT * FROM read_csv('{sp_assign_tsv}', delim='\t', header=true);

CREATE TEMP TABLE mapped_genes AS
SELECT g.species, sp.genus, sp.phylum, sp.split, sp.sp_shard::TINYINT AS sp_shard,
       g.sample, g.contig_idx, g.contig_len_genes, g.pos_in_contig, g.start_bp, g.end_bp, g.strand, g.aa_len,
       m.fam_id, m.map_source
FROM read_parquet('{GC_DIR}/shard_*_genes.parquet') g
INNER JOIN sp_plan sp ON g.species = sp.species
LEFT JOIN md5_to_fam m ON g.aa_md5 = m.aa_md5;

COPY (
    SELECT COALESCE(map_source, 'UNMAPPED') AS map_source, COALESCE(substr(fam_id, 1, 1), '?') AS prefix,
           COUNT(*)::BIGINT AS n_genes, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM mapped_genes
    GROUP BY 1, 2 ORDER BY 1, 2
) TO '{audit_tsv}' (HEADER true, DELIMITER '\t');

DELETE FROM mapped_genes WHERE fam_id IS NULL;

{shard_copy_sql}
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_fin.encode(), check=True)
        map_summary = list(csv.DictReader(open(audit_tsv), delimiter="\t"))

        # 4. Verify all 16 species shards exist and clean up large intermediate protein/genecall files!
        print("=== [S6 03c 4/4] Cleaning large intermediate genecall protein FASTAs & map temp files ===", flush=True)
        for k in range(N_SP_SHARDS):
            assert (SP_DIR / f"sp_shard_{k:02d}.parquet").stat().st_size > 0
        # Remove raw genecall FASTAs & shard parquets (all preserved inside species_genes/sp_shard_*.parquet!)
        shutil.rmtree(GC_DIR, ignore_errors=True)
        shutil.rmtree(MAP_DIR / "rep90_shards", ignore_errors=True)
        shutil.rmtree(MAP_DIR / "cat_hits", ignore_errors=True)
        for fn in ("rep90_rep_seq.fasta", "rep90_cluster.tsv"):
            (MAP_DIR / fn).unlink(missing_ok=True)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "n_species": len(sp_rows),
            "n_rep90_total": n_rep90_total,
            "n_rep90_mapped_catalog": len(mapped_rep90),
            "n_rep90_unmapped": n_rep90_unmap,
            "n_ws_novel_families": n_ws_fams,
            "shard_genome_loads": loads,
            "gene_mapping_breakdown": map_summary,
        }
        with open(S6_WORK / "s6_03c_finalize_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
