#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Step 03a (Global Deduplication, Exact MD5 Catalog Match, & rep90 Linclust):
Reads all 32 Pyrodigal `shard_{00..31}_uniq_prots.faa.gz` files across 81,083 HQ genomes (882 ATB species):
  1. Deduplicates globally by 128-bit aa_md5 (exact protein sequence).
  2. Immediately maps exact aa_md5 matches against `shared/catalog_reps_md5_index.parquet` (membership ONLY, zero labels!).
  3. Runs `mmseqs easy-linclust --min-seq-id 0.90 -c 0.90 --cov-mode 0` on remaining unique proteins to collapse
     within-species SNP alleles into ~5-8M `rep90` representatives.
  4. Splits `rep90` into 16 equal FASTA shards for parallel MMseqs2 search vs `shared/mmseqs_catalog_db/cat_db`.
"""
from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
S6_WORK = CTX_DIR / "s6_within_species/work"
GC_DIR = S6_WORK / "genecalls"
MAP_DIR = S6_WORK / "map"
MMSEQS = "/project/k10018/sw/envs/gspa-tools/bin/mmseqs"
N_SHARDS_OUT = 16


def main() -> None:
    t0 = time.time()
    MAP_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = MAP_DIR / f"_tmp_03a_{os.getpid()}"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Load catalog exact aa_md5 -> fam_id (strictly membership only, zero labels!)
        print("=== [S6 03a 1/4] Loading exact catalog aa_md5 index ===", flush=True)
        idx_tbl = pq.read_table(SHARED / "catalog_reps_md5_index.parquet", columns=["aa_md5", "fam_id"])
        cat_md5_to_fam: dict[bytes, str] = {}
        for m, fid in zip(idx_tbl["aa_md5"].to_pylist(), idx_tbl["fam_id"].to_pylist()):
            if m and len(m) == 32:
                b = bytes.fromhex(m)
                if b not in cat_md5_to_fam:
                    cat_md5_to_fam[b] = fid
        del idx_tbl
        print(f"  Loaded {len(cat_md5_to_fam):,} catalog exact aa_md5 keys ({time.time()-t0:.1f}s)", flush=True)

        # 2. Stream all 32 shard FASTAs, deduplicating globally and separating exact matches from unmapped
        print("=== [S6 03a 2/4] Streaming & deduplicating all 32 Pyrodigal protein shards ===", flush=True)
        seen: set[bytes] = set()
        exact_md5s: list[str] = []
        exact_fams: list[str] = []
        unmapped_faa = tmp_dir / "unmapped_uniq.faa"
        n_raw = 0
        n_exact = 0
        n_unmapped = 0

        with open(unmapped_faa, "wb", buffering=16 << 20) as fout:
            for s in range(32):
                fp = GC_DIR / f"shard_{s:02d}_uniq_prots.faa.gz"
                assert fp.exists(), f"Missing {fp}"
                proc = subprocess.Popen(["gzip", "-dc", str(fp)], stdout=subprocess.PIPE, bufsize=8 << 20)
                assert proc.stdout is not None
                f_in = proc.stdout
                while True:
                    h = f_in.readline()
                    if not h:
                        break
                    seq = f_in.readline()
                    if not h.startswith(b">") or not seq:
                        continue
                    n_raw += 1
                    md5_str = h[1:].strip().decode("ascii")
                    if len(md5_str) != 32:
                        continue
                    mb = bytes.fromhex(md5_str)
                    if mb in seen:
                        continue
                    seen.add(mb)
                    hit_fam = cat_md5_to_fam.get(mb)
                    if hit_fam is not None:
                        exact_md5s.append(md5_str)
                        exact_fams.append(hit_fam)
                        n_exact += 1
                    else:
                        fout.write(h)
                        fout.write(seq)
                        n_unmapped += 1
                f_in.close()
                rc = proc.wait()
                assert rc == 0, f"gzip -dc failed on {fp}"
                if (s + 1) % 8 == 0:
                    print(f"  Streamed {s+1}/32 shards: raw={n_raw:,}, uniq={len(seen):,}, exact_cat={n_exact:,}, unmapped={n_unmapped:,} ({time.time()-t0:.1f}s)", flush=True)

        del seen, cat_md5_to_fam
        exact_pq = MAP_DIR / "s6_exact_md5_to_fam.parquet"
        pq.write_table(
            pa.table({
                "aa_md5": pa.array(exact_md5s, type=pa.string()),
                "fam_id": pa.array(exact_fams, type=pa.string()),
            }),
            exact_pq,
            compression="zstd",
        )
        del exact_md5s, exact_fams
        print(f"  Wrote exact catalog matches: {n_exact:,}; remaining unmapped unique proteins: {n_unmapped:,} ({time.time()-t0:.1f}s)", flush=True)

        # 3. Collapse unmapped proteins at 90% id / 90% bidirectional coverage via mmseqs easy-linclust
        print("=== [S6 03a 3/4] Running mmseqs easy-linclust (90% id, 90% cov) on unmapped unique proteins ===", flush=True)
        lc_pref = MAP_DIR / "rep90"
        lc_tmp = tmp_dir / "mm_lc90"
        lc_tmp.mkdir(parents=True, exist_ok=True)
        subprocess.run([
            MMSEQS, "easy-linclust",
            str(unmapped_faa),
            str(lc_pref),
            str(lc_tmp),
            "--min-seq-id", "0.90",
            "-c", "0.90",
            "--cov-mode", "0",
            "--threads", "128",
            "--split-memory-limit", "240G",
            "-v", "1",
        ], check=True)
        # Immediately remove huge unmapped_uniq.faa and mmseqs temp
        unmapped_faa.unlink(missing_ok=True)
        shutil.rmtree(lc_tmp, ignore_errors=True)
        # Remove all_seqs.fasta if created (we only need _cluster.tsv and _rep_seq.fasta!)
        (MAP_DIR / "rep90_all_seqs.fasta").unlink(missing_ok=True)

        rep_faa = MAP_DIR / "rep90_rep_seq.fasta"
        clus_tsv = MAP_DIR / "rep90_cluster.tsv"
        assert rep_faa.exists() and clus_tsv.exists(), "Missing linclust outputs!"

        # 4. Split rep90_rep_seq.fasta into 16 balanced shards for parallel catalog mapping
        print("=== [S6 03a 4/4] Splitting rep90 sequences into 16 balanced shards ===", flush=True)
        shard_dir = MAP_DIR / "rep90_shards"
        shard_dir.mkdir(parents=True, exist_ok=True)
        fouts = [open(shard_dir / f"rep90_s{i:02d}.faa", "wb", buffering=4 << 20) for i in range(N_SHARDS_OUT)]
        n_rep90 = 0
        try:
            with open(rep_faa, "rb", buffering=16 << 20) as fin:
                cur_h = None
                chunks: list[bytes] = []
                for line in fin:
                    if line.startswith(b">"):
                        if cur_h is not None and chunks:
                            dst = fouts[n_rep90 % N_SHARDS_OUT]
                            dst.write(cur_h)
                            dst.write(b"".join(chunks))
                            dst.write(b"\n")
                            n_rep90 += 1
                        cur_h = line
                        chunks = []
                    else:
                        s = line.strip()
                        if s:
                            chunks.append(s)
                if cur_h is not None and chunks:
                    dst = fouts[n_rep90 % N_SHARDS_OUT]
                    dst.write(cur_h)
                    dst.write(b"".join(chunks))
                    dst.write(b"\n")
                    n_rep90 += 1
        finally:
            for fo in fouts:
                fo.close()

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "n_raw_shard_uniq": n_raw,
            "n_global_uniq_md5": n_exact + n_unmapped,
            "n_exact_catalog_md5": n_exact,
            "n_unmapped_for_linclust90": n_unmapped,
            "n_rep90_clusters": n_rep90,
            "n_shards_out": N_SHARDS_OUT,
        }
        with open(MAP_DIR / "s6_03a_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
