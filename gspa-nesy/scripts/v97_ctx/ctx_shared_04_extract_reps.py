#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 04 (Label-Free Catalog Rep Sequences & MMseqs2/MD5 Index):
Extracts catalog family representative sequences (gspa_ref_10M.faa + planetary_novel_P_reps.faa.gz
+ rakpr new_entries.faa) via fast byte-offset seeks from gspa-v8.0.tar and gspa-v9.5.tar, builds:
  1. shared/catalog_reps_md5_index.parquet (aa_md5 -> fam_id, aa_len) for O(1) exact-AA mapping in S6!
  2. shared/catalog_reps_multi.faa.gz (single clean FASTA keyed by canonical fam_id for S1 DIAMOND
     homology checking AND S6 MMseqs2 mapping of non-exact ATB proteins!)
  3. shared/mmseqs_catalog_db/ (MMseqs2 database of catalog representatives, ready for S6!)
Strictly label-free: sequences & fam_ids ONLY.
"""
from __future__ import annotations

import gzip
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
SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/shared")
MMSEQS = "/project/k10018/sw/envs/gspa-tools/bin/mmseqs"


def load_tar_index(tar_name: str) -> dict[str, tuple[int, int]]:
    res = {}
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[1] == "f":
                res[ps[0]] = (int(ps[4]), int(ps[2]))
    return res


def extract_member(tar_name: str, member: str, idx: dict[str, tuple[int, int]], dst: Path) -> bool:
    if member not in idx:
        return False
    off, sz = idx[member]
    with open(ARCHIVE_DIR / tar_name, "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(16 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)
    return True


def iter_fasta(path: Path, is_gz: bool):
    op = gzip.open if is_gz else open
    with op(path, "rt", encoding="utf-8", errors="replace") as f:
        hdr = None
        chunks = []
        for line in f:
            if line.startswith(">"):
                if hdr is not None and chunks:
                    yield hdr, "".join(chunks)
                hdr = line[1:].strip().split()[0]
                chunks = []
            else:
                s = line.strip()
                if s:
                    chunks.append(s)
        if hdr is not None and chunks:
            yield hdr, "".join(chunks)


def main() -> None:
    t0 = time.time()
    shm = Path(f"/dev/shm/ctx_sh04_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)
    try:
        # Load valid multi-gene fam_ids + aa_md5 crosswalk (non-AntiFam)
        fv = pq.read_table(
            "/project/k10018/gspa-v3/gspa-v9.6/refs/a01_crosswalk/v96_family_crosswalk.parquet",
            columns=["fam_id", "v95_tier", "n_genomes_v95", "aa_md5"],
        )
        antifam = set(pq.read_table(SHARED / "antifam_all.parquet")["fam_id"].to_pylist())
        valid_fams: set[str] = set()
        n_gen_map: dict[str, int] = {}
        md5_to_fams: dict[str, list[str]] = {}
        for fid, tier, ng, md5 in zip(
            fv["fam_id"].to_pylist(),
            fv["v95_tier"].to_pylist(),
            fv["n_genomes_v95"].to_pylist(),
            fv["aa_md5"].to_pylist(),
        ):
            if tier == "TIER2_85p14M" or fid in antifam:
                continue
            valid_fams.add(fid)
            n_gen_map[fid] = int(ng or 0)
            if md5:
                md5_to_fams.setdefault(md5, []).append(fid)
        del fv
        print(f"Loaded {len(valid_fams):,} non-AntiFam multi-gene fams ({len(md5_to_fams):,} unique md5s) ({time.time()-t0:.1f}s)", flush=True)

        idx80 = load_tar_index("gspa-v8.0.tar")
        idx95 = load_tar_index("gspa-v9.5.tar")

        p_ref10m = shm / "gspa_ref_10M.faa"
        p_pnov = shm / "planetary_novel_P_reps.faa.gz"
        p_rk = shm / "rakpr_new_entries.faa"

        ok1 = extract_member("gspa-v8.0.tar", "gspa-v8.0/work/ref_db/gspa_ref_10M.faa", idx80, p_ref10m)
        ok2 = extract_member("gspa-v8.0.tar", "gspa-v8.0/work/planetary_novel_P_reps.faa.gz", idx80, p_pnov)
        ok3 = extract_member("gspa-v9.5.tar", "gspa-v9.5/addon-eq-rakpr/map/new_entries.faa", idx95, p_rk)
        print(f"Extracted reps: ref10m={ok1}, pnov={ok2}, rakpr={ok3} ({time.time()-t0:.1f}s)", flush=True)

        # Write unified rep FASTA keyed by canonical fam_id + O(1) byte-offset index + aa_md5 lookup
        out_faa = SHARED / "catalog_reps_multi.faa"
        out_faa_s6 = shm / "catalog_reps_core16m.faa"  # E/F/G/R + P with n_genomes >= 3 for fast MMseqs2 target DB!
        seen_fams: set[str] = set()
        md5_list: list[str] = []
        fid_list: list[str] = []
        len_list: list[int] = []
        off_list: list[int] = []
        n_written_all = 0
        n_written_s6 = 0
        cur_off = 0

        sources = []
        if ok1:
            sources.append((p_ref10m, False))
        if ok2:
            sources.append((p_pnov, True))
        if ok3:
            sources.append((p_rk, False))

        with open(out_faa, "wb", buffering=16 << 20) as f_all, open(out_faa_s6, "wb", buffering=16 << 20) as f_s6:
            for spath, is_gz in sources:
                for raw_id, seq in iter_fasta(spath, is_gz):
                    md5 = hashlib.md5(seq.encode("ascii")).hexdigest()
                    cand = raw_id.split("|")[0]
                    if cand in valid_fams:
                        fids = [cand]
                    else:
                        fids = md5_to_fams.get(md5, [])
                    for fid in fids:
                        if fid in seen_fams:
                            continue
                        seen_fams.add(fid)
                        rec_bytes = f">{fid}\n{seq}\n".encode("ascii")
                        f_all.write(rec_bytes)
                        md5_list.append(md5)
                        fid_list.append(fid)
                        len_list.append(len(seq))
                        off_list.append(cur_off)
                        cur_off += len(rec_bytes)
                        n_written_all += 1
                        if fid[0] in ("E", "F", "G", "R") or n_gen_map.get(fid, 0) >= 3:
                            f_s6.write(rec_bytes)
                            n_written_s6 += 1

        print(f"Wrote {n_written_all:,} all-multi reps and {n_written_s6:,} MMseqs2 catalog reps ({time.time()-t0:.1f}s)", flush=True)

        # Save aa_md5 + O(1) byte-offset index
        md5_tbl = pa.table({
            "aa_md5": pa.array(md5_list, type=pa.string()),
            "fam_id": pa.array(fid_list, type=pa.string()),
            "aa_len": pa.array(len_list, type=pa.int32()),
            "faa_offset": pa.array(off_list, type=pa.int64()),
        })
        pq.write_table(md5_tbl, SHARED / "catalog_reps_md5_index.parquet", compression="zstd")

        # Build MMseqs2 target DB for S6 fast sequence search
        mm_dir = SHARED / "mmseqs_catalog_db"
        if mm_dir.exists():
            shutil.rmtree(mm_dir)
        mm_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run([MMSEQS, "createdb", str(out_faa_s6), str(mm_dir / "cat_db")], check=True)
        # Keep index creation fast (linsearch/kmer prefilter created on the fly or createdb only; index takes ~60GB RAM)
        print(f"Built MMseqs2 cat_db ({n_written_s6:,} seqs) in {time.time()-t0:.1f}s", flush=True)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "n_reps_all_multi": n_written_all,
            "n_reps_mmseqs_db": n_written_s6,
            "catalog_reps_multi_faa_bytes": out_faa.stat().st_size,
            "catalog_reps_md5_parquet_bytes": (SHARED / "catalog_reps_md5_index.parquet").stat().st_size,
        }
        with open(SHARED / "ctx_shared_04_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(shm, ignore_errors=True)


if __name__ == "__main__":
    main()
