#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C1 — Extract Up to 5 Member Protein Sequences for EVERY Family in Frozen 4E-2 Table.

Streams directly from byte-indexed /project/k10018/gspa-v3/scratch-archive-20261210/{gspa-v8.0.tar,gspa-v9.5.tar}
with ZERO unpacking of whole archives onto scratch!

Deterministic selection rule (for every distinct fam_id across all 5 arms of b4e2_layerB_riboswitch_207k.parquet):
  1. Representative sequence FIRST (is_rep = True):
       - Canonical E/F/G: gspa-v8.0/work/ref_db/gspa_ref_10M.faa (member_id = fam_id, genome_id = "")
       - Novel P:         gspa-v8.0/work/planetary_novel_P_reps.faa.gz (member_id = fam_id, genome_id = "")
       - RAK-PR R/rk:     gspa-v9.5/addon-eq-rakpr/map/new_entries.faa (member_id = fam_id, genome_id = min genome_id from genes.tsv.gz)
       - Tier-2 singletons (g0..3/p0..3/m0..1/q0/a0..3): stage3b/{tag}_rep90.faa.gz (member_id = fam_id, genome_id from stage3b/{tag}_genes.parquet)
  2. Up to 4 additional rep90 member sequences for multi-member E/F/G/P families (is_rep = False),
     selected deterministically by lowest (genome_id, rep90_uid) across ALL 15 planetary shards (distinct genome_ids preferred,
     falling back to additional rep90_uids in the same genome only if fewer than 4 distinct genomes exist), streamed directly
     from gspa-v8.0/work/stage3b/{tag}_rep90.faa.gz.

Output columns: fam_id, member_id, genome_id, protein_seq, is_rep (sorted by fam_id, is_rep DESC, genome_id, member_id).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import threading
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ARCHIVE = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
TAR80 = ARCHIVE / "gspa-v8.0.tar"
IDX80 = ARCHIVE / "gspa-v8.0.tar.index.tsv"
TAR95 = ARCHIVE / "gspa-v9.5.tar"
IDX95 = ARCHIVE / "gspa-v9.5.tar.index.tsv"

SRC_4E2 = Path("/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e2_riboswitch_207k/b4e2_layerB_riboswitch_207k.parquet")
SRC_4E2_SHA = "fe16af392c3c70f20e0f83d2a7977493f7f842603a438e6e97b92ed374170bbb"

SCRATCH_OUT = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_c_c1_seqs")
PROJ_C1_DIR = Path("/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c1_riboswitch_tiers")

PREFIX_TO_TAG = {
    "g0": "gtdb_s0", "g1": "gtdb_s1", "g2": "gtdb_s2", "g3": "gtdb_s3",
    "p0": "spire_s0", "p1": "spire_s1", "p2": "spire_s2", "p3": "spire_s3",
    "m0": "mgnify18_s0", "m1": "mgnify18_s1",
    "q0": "eq_s0",
    "a0": "atb_s0", "a1": "atb_s1", "a2": "atb_s2", "a3": "atb_s3",
}
TAG_TO_PREFIX = {v: k for k, v in PREFIX_TO_TAG.items()}
TAGS = sorted(TAG_TO_PREFIX.keys())


class SliceIO(io.RawIOBase):
    """Zero-copy seekable view over a byte slice [offset, offset+size) inside a tar archive."""
    def __init__(self, fh, offset: int, size: int):
        self.fh = fh
        self.offset = offset
        self.size = size
        self.pos = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        self.pos = max(0, min(self.size, self.pos))
        return self.pos

    def readinto(self, b) -> int:
        rem = self.size - self.pos
        if rem <= 0:
            return 0
        n = min(len(b), rem)
        self.fh.seek(self.offset + self.pos)
        data = self.fh.read(n)
        b[: len(data)] = data
        self.pos += len(data)
        return len(data)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_index(idx_path: Path) -> dict[str, tuple[int, int]]:
    out: dict[str, tuple[int, int]] = {}
    with open(idx_path) as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p, typ, sz, _sha, off = ln.rstrip("\n").split("\t")
            if typ == "f":
                out[p] = (int(off), int(sz))
    return out


def stream_gzip_from_tar(tar_path: Path, offset: int, size: int):
    """Spawn gzip -dc fed from a bounded byte slice inside tar_path; yields text lines at C-gzip speed (~250 MB/s)."""
    proc = subprocess.Popen(
        ["gzip", "-dc"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        bufsize=4 << 20,
    )
    assert proc.stdin is not None and proc.stdout is not None

    def _feeder() -> None:
        try:
            with open(tar_path, "rb") as fh:
                fh.seek(offset)
                rem = size
                buf_sz = 4 << 20
                while rem > 0:
                    chunk = fh.read(min(buf_sz, rem))
                    if not chunk:
                        break
                    proc.stdin.write(chunk)
                    rem -= len(chunk)
        except BrokenPipeError:
            pass
        finally:
            try:
                proc.stdin.close()
            except Exception:
                pass

    th = threading.Thread(target=_feeder, daemon=True)
    th.start()
    return proc, th


def add_top_k(cur: list[tuple[str, str]], gid: str, ruid: str, k: int = 8) -> None:
    """Keep up to k smallest (genome_id, rep90_uid), preferring distinct genome_ids."""
    # Fast reject if already have k distinct-genome items all smaller than gid
    if len(cur) >= k and gid > cur[-1][0]:
        return
    cur.append((gid, ruid))
    if len(cur) > k * 2:
        cur.sort()
        # Keep up to k distinct genome_ids first, then fill to k if needed
        seen_g: set[str] = set()
        kept_dist: list[tuple[str, str]] = []
        kept_extra: list[tuple[str, str]] = []
        for g, r in cur:
            if g not in seen_g:
                seen_g.add(g)
                kept_dist.append((g, r))
                if len(kept_dist) >= k:
                    break
            elif len(kept_extra) < k:
                kept_extra.append((g, r))
        if len(kept_dist) < k:
            kept_dist.extend(kept_extra[: k - len(kept_dist)])
            kept_dist.sort()
        cur[:] = kept_dist


def finalize_top_k(items: list[tuple[str, str]], k: int = 4) -> list[tuple[str, str]]:
    """Return up to k (genome_id, rep90_uid) sorted ascending, preferring distinct genome_ids."""
    if not items:
        return []
    uniq = sorted(set(items))
    seen_g: set[str] = set()
    dist: list[tuple[str, str]] = []
    extra: list[tuple[str, str]] = []
    for g, r in uniq:
        if g not in seen_g:
            seen_g.add(g)
            dist.append((g, r))
            if len(dist) >= k:
                break
        elif len(extra) < k:
            extra.append((g, r))
    if len(dist) < k:
        dist.extend(extra[: k - len(dist)])
        dist.sort()
    return dist[:k]


def _worker_select_members_for_tag(args: tuple) -> dict:
    """Stage 1 per-tag worker: map tag's rep90_uid -> fam_id, look up exact genome_id from stage3b/{tag}_genes.parquet,
    and keep top-4 lowest-genome_id candidates per fam_id (plus exact genome_id for every Tier-2 singleton in tag)."""
    tag, off_r2f, sz_r2f, off_genes, sz_genes, target_efg, tag_p_pairs, tag_t2_set = args
    t0 = time.time()

    # 1. Build rep90_uid -> fam_id for this tag (canonical E/F/G + novel P + Tier-2 singletons)
    rep2fam: dict[str, str] = {}
    for ruid in tag_t2_set:
        rep2fam[ruid] = ruid
    for ruid, fid in tag_p_pairs:
        rep2fam[ruid] = fid

    proc, th = stream_gzip_from_tar(TAR80, off_r2f, sz_r2f)
    n_r2f_matched = 0
    for raw_ln in proc.stdout:
        parts = raw_ln.decode("ascii", "ignore").split("\t", 2)
        if len(parts) >= 2:
            fid = parts[1]
            if fid in target_efg:
                rep2fam[parts[0]] = fid
                n_r2f_matched += 1
    proc.stdout.close()
    proc.wait()
    th.join()

    # 2. Stream stage3b/{tag}_genes.parquet via SliceIO:
    #    (a) For E/F/G/P: get exact genome_id where gene_uid == rep90_uid
    #    (b) For Tier-2: match gene_uid IN tag_t2_set so BOTH rep90_uid singletons AND non-rep gene_uids
    #        resolve to their exact (rep90_uid, genome_id)!
    cands_by_fam: dict[str, list[tuple[str, str]]] = defaultdict(list)
    t2_info: dict[str, tuple[str, str]] = {}  # fam_id (gene_uid) -> (rep90_uid, genome_id)
    t2_arr = pa.array(list(tag_t2_set), type=pa.string()) if tag_t2_set else None
    n_rep_rows = 0
    with open(TAR80, "rb") as fh:
        pf = pq.ParquetFile(io.BufferedReader(SliceIO(fh, off_genes, sz_genes), buffer_size=4 << 20))
        for rg_idx in range(pf.num_row_groups):
            tbl = pf.read_row_group(rg_idx, columns=["gene_uid", "rep90_uid", "genome_id"])
            g_col = tbl["gene_uid"]
            r_col = tbl["rep90_uid"]
            # (a) Exact rep90 rows for E/F/G/P member selection
            sub = tbl.filter(pc.equal(g_col, r_col))
            for ruid, gid in zip(sub["rep90_uid"].to_pylist(), sub["genome_id"].to_pylist()):
                fid = rep2fam.get(ruid)
                if fid is not None:
                    n_rep_rows += 1
                    if fid in tag_t2_set:
                        t2_info[fid] = (ruid, gid)
                    else:
                        add_top_k(cands_by_fam[fid], gid, ruid, k=6)
            # (b) Direct gene_uid match for any Tier-2 fam_id (catches non-rep gene_uids where gene_uid != rep90_uid!)
            if t2_arr is not None:
                sub_t2 = tbl.filter(pc.is_in(g_col, value_set=t2_arr))
                if sub_t2.num_rows:
                    for guid, ruid, gid in zip(
                        sub_t2["gene_uid"].to_pylist(),
                        sub_t2["rep90_uid"].to_pylist(),
                        sub_t2["genome_id"].to_pylist(),
                    ):
                        if guid not in t2_info:
                            t2_info[guid] = (ruid, gid)

    n_t2_nonrep = sum(1 for fid, (ruid, _g) in t2_info.items() if fid != ruid)
    # Finalize per-tag top-4 per family to keep IPC tiny
    top4_by_fam = {fid: finalize_top_k(lst, k=4) for fid, lst in cands_by_fam.items()}
    print(
        f"  [stage1 {tag}] rep2fam={len(rep2fam):,} (efg={n_r2f_matched:,}, p={len(tag_p_pairs):,}, t2={len(tag_t2_set):,}), "
        f"matched_rep_rows={n_rep_rows:,}, fams_with_cands={len(top4_by_fam):,}, "
        f"t2_resolved={len(t2_info):,}/{len(tag_t2_set):,} (nonrep={n_t2_nonrep}) ({time.time()-t0:.1f}s)",
        flush=True,
    )
    return {"tag": tag, "top4_by_fam": top4_by_fam, "t2_info": t2_info}


def _worker_extract_rep90_faa(args: tuple) -> tuple[str, dict[str, str]]:
    """Stage 2 per-tag worker: stream stage3b/{tag}_rep90.faa.gz directly from gspa-v8.0.tar and collect ONLY needed_ruids."""
    tag, off_faa, sz_faa, needed_ruids = args
    if not needed_ruids:
        return tag, {}
    t0 = time.time()
    need = set(needed_ruids)
    found: dict[str, str] = {}
    proc, th = stream_gzip_from_tar(TAR80, off_faa, sz_faa)
    cur_id: str | None = None
    buf: list[str] = []
    for raw_ln in proc.stdout:
        if raw_ln.startswith(b">"):
            if cur_id is not None:
                found[cur_id] = "".join(buf)
                if len(found) == len(need):
                    cur_id = None
                    break
            hdr = raw_ln[1:].split(None, 1)[0].decode("ascii", "ignore")
            if hdr in need:
                cur_id = hdr
                buf = []
            else:
                cur_id = None
        elif cur_id is not None:
            buf.append(raw_ln.strip().decode("ascii", "ignore"))
    if cur_id is not None:
        found[cur_id] = "".join(buf)
    proc.stdout.close()
    try:
        proc.terminate()
    except Exception:
        pass
    proc.wait()
    th.join(timeout=5)
    print(f"  [stage2 {tag}] extracted {len(found):,}/{len(need):,} rep90 seqs ({time.time()-t0:.1f}s)", flush=True)
    return tag, found


def _worker_extract_ref_reps(args: tuple) -> tuple[str, dict[str, str]]:
    """Stream canonical gspa_ref_10M.faa, planetary_novel_P_reps.faa.gz, or rakpr new_entries.faa from tar offsets."""
    label, tar_path_s, offset, size, is_gz, needed_ids = args
    if not needed_ids:
        return label, {}
    t0 = time.time()
    need = set(needed_ids)
    found: dict[str, str] = {}
    tar_path = Path(tar_path_s)
    if is_gz:
        proc, th = stream_gzip_from_tar(tar_path, offset, size)
        stream = proc.stdout
    else:
        proc, th = None, None
        fh = open(tar_path, "rb")
        stream = io.BufferedReader(SliceIO(fh, offset, size), buffer_size=4 << 20)

    cur_id: str | None = None
    buf: list[str] = []
    for raw_ln in stream:
        if raw_ln.startswith(b">"):
            if cur_id is not None:
                found[cur_id] = "".join(buf)
                if len(found) == len(need):
                    cur_id = None
                    break
            hdr = raw_ln[1:].split(None, 1)[0].decode("ascii", "ignore")
            if hdr in need:
                cur_id = hdr
                buf = []
            else:
                cur_id = None
        elif cur_id is not None:
            buf.append(raw_ln.strip().decode("ascii", "ignore"))
    if cur_id is not None:
        found[cur_id] = "".join(buf)

    if is_gz:
        stream.close()
        try:
            proc.terminate()
        except Exception:
            pass
        proc.wait()
        th.join(timeout=5)
    else:
        fh.close()
    print(f"  [stage2 {label}] extracted {len(found):,}/{len(need):,} rep seqs ({time.time()-t0:.1f}s)", flush=True)
    return label, found


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("extract", "move_to_project"), default="extract")
    args = ap.parse_args()
    t0 = time.time()

    if args.mode == "move_to_project":
        PROJ_C1_DIR.mkdir(parents=True, exist_ok=True)
        for fname in ("c1_riboswitch_4e2_member_seqs.parquet", "c1_riboswitch_4e2_member_seqs_audit.json"):
            src = SCRATCH_OUT / fname
            dst = PROJ_C1_DIR / fname
            assert src.exists(), f"Missing {src}"
            sh1 = sha256_file(src)
            shutil.copy2(src, dst)
            sh2 = sha256_file(dst)
            assert sh1 == sh2, f"SHA mismatch moving {src} -> {dst}"
            print(f"VERIFIED MOVED {fname}: {dst.stat().st_size:,} B, sha256={sh2}", flush=True)
        shutil.rmtree(SCRATCH_OUT)
        print("Cleaned up scratch work/stage_c_c1_seqs/ cleanly.", flush=True)
        return

    SCRATCH_OUT.mkdir(parents=True, exist_ok=True)

    # 0. Verify frozen 4E-2 table & partition all 573,991 unique fam_ids by family class
    assert sha256_file(SRC_4E2) == SRC_4E2_SHA, "Source 4E-2 SHA mismatch!"
    all_fams = set(pq.read_table(SRC_4E2, columns=["fam_id"])["fam_id"].to_pylist())
    target_efg = {f for f in all_fams if f[:1] in ("E", "F", "G") and "_" not in f}
    target_p = {f for f in all_fams if f[:1] == "P" and "_" not in f}
    target_rk = {f for f in all_fams if f.startswith("rk_") or (f[:1] == "R" and "_" not in f)}
    target_t2_by_tag: dict[str, set[str]] = defaultdict(set)
    unclassified = []
    for f in all_fams - target_efg - target_p - target_rk:
        px = f.split("_", 1)[0]
        tag = PREFIX_TO_TAG.get(px)
        if tag is not None:
            target_t2_by_tag[tag].add(f)
        else:
            unclassified.append(f)
    assert not unclassified, f"Unclassified fam_id prefixes: {unclassified[:10]}"
    n_t2 = sum(len(s) for s in target_t2_by_tag.values())
    print(
        f"=== [0/3] Loaded {len(all_fams):,} unique 4E-2 fams: E/F/G={len(target_efg):,}, P={len(target_p):,}, "
        f"T2={n_t2:,}, RAKPR={len(target_rk):,} ===",
        flush=True,
    )

    idx80 = load_index(IDX80)
    idx95 = load_index(IDX95)

    # 1A. Partition rep90_to_P_fam.parquet for target_p across the 15 tags (streams directly via SliceIO!)
    print("=== [1A/3] Filtering rep90_to_P_fam.parquet for target P families ===", flush=True)
    tp0 = time.time()
    p_by_tag: dict[str, list[tuple[str, str]]] = defaultdict(list)
    off_r2p, sz_r2p = idx80["gspa-v8.0/work/stage3c/rep90_to_P_fam.parquet"]
    target_p_arr = pa.array(list(target_p), type=pa.string())
    with open(TAR80, "rb") as fh:
        pf = pq.ParquetFile(io.BufferedReader(SliceIO(fh, off_r2p, sz_r2p), buffer_size=8 << 20))
        for rg_idx in range(pf.num_row_groups):
            tbl = pf.read_row_group(rg_idx, columns=["rep90_uid", "fam_id"])
            sub = tbl.filter(pc.is_in(tbl["fam_id"], value_set=target_p_arr))
            for ruid, fid in zip(sub["rep90_uid"].to_pylist(), sub["fam_id"].to_pylist()):
                px = ruid.split("_", 1)[0]
                tg = PREFIX_TO_TAG.get(px)
                if tg is not None:
                    p_by_tag[tg].append((ruid, fid))
    print(f"  Matched {sum(len(v) for v in p_by_tag.values()):,} rep90->P pairs across 15 tags ({time.time()-tp0:.1f}s)", flush=True)

    # 1B. Resolve min genome_id for RAK-PR entries (70 MB genes.tsv.gz from gspa-v9.5.tar)
    rk_gid: dict[str, str] = {}
    off_rkg, sz_rkg = idx95["gspa-v9.5/addon-eq-rakpr/map/genes.tsv.gz"]
    proc, th = stream_gzip_from_tar(TAR95, off_rkg, sz_rkg)
    for idx_l, raw_ln in enumerate(proc.stdout):
        if idx_l == 0:
            continue
        ps = raw_ln.decode("ascii", "ignore").rstrip("\n").split("\t")
        if len(ps) >= 12 and ps[11] in target_rk:
            eid, gid = ps[11], ps[0]
            prev = rk_gid.get(eid)
            if prev is None or gid < prev:
                rk_gid[eid] = gid
    proc.stdout.close()
    proc.wait()
    th.join()
    print(f"  Resolved RAK-PR genome_ids: {len(rk_gid):,}/{len(target_rk):,}", flush=True)

    # 1C. Parallel across all 15 tags: select per-tag top-4 lowest-genome_id rep90 members per family
    print("=== [1C/3] Selecting global top-4 lowest-genome_id rep90 members across all 15 tags (15 workers) ===", flush=True)
    tasks1 = []
    for tag in TAGS:
        off_r2f, sz_r2f = idx80[f"gspa-v8.0/work/stage3c/{tag}_rep90_to_fam.tsv.gz"]
        off_gen, sz_gen = idx80[f"gspa-v8.0/work/stage3b/{tag}_genes.parquet"]
        tasks1.append((tag, off_r2f, sz_r2f, off_gen, sz_gen, target_efg, p_by_tag.get(tag, []), target_t2_by_tag.get(tag, set())))
    del p_by_tag

    global_cands: dict[str, list[tuple[str, str]]] = defaultdict(list)
    global_t2_info: dict[str, tuple[str, str]] = {}
    with ProcessPoolExecutor(max_workers=15) as ex:
        for res in ex.map(_worker_select_members_for_tag, tasks1):
            for fid, lst in res["top4_by_fam"].items():
                global_cands[fid].extend(lst)
            global_t2_info.update(res["t2_info"])

    # Merge globally to up to 4 lowest-genome_id extra members per E/F/G/P family!
    selected_extra: dict[str, list[tuple[str, str]]] = {}
    needed_ruids_by_tag: dict[str, set[str]] = defaultdict(set)
    n_t2_nonrep_total = 0
    for tag, s in target_t2_by_tag.items():
        for fid in s:
            ruid, _gid = global_t2_info.get(fid, (fid, ""))
            if ruid != fid:
                n_t2_nonrep_total += 1
            px = ruid.split("_", 1)[0]
            needed_ruids_by_tag[PREFIX_TO_TAG.get(px, tag)].add(ruid)
    for fid, lst in global_cands.items():
        top4 = finalize_top_k(lst, k=4)
        selected_extra[fid] = top4
        for _gid, ruid in top4:
            px = ruid.split("_", 1)[0]
            needed_ruids_by_tag[PREFIX_TO_TAG[px]].add(ruid)
    del global_cands
    tot_needed_r90 = sum(len(s) for s in needed_ruids_by_tag.values())
    print(f"  Global selection done: {len(selected_extra):,} E/F/G/P fams with extra members, {tot_needed_r90:,} unique rep90 seqs to fetch (t2_nonrep_resolved={n_t2_nonrep_total})!", flush=True)

    # 2. Extract ALL sequences in parallel (15 stage3b rep90.faa.gz + 3 rep FASTAs = 18 parallel streams directly from tar!)
    print("=== [2/3] Streaming all rep + member sequences directly from tar archives (18 parallel workers) ===", flush=True)
    rep_tasks = [
        ("gspa_ref_10M", str(TAR80), *idx80["gspa-v8.0/work/ref_db/gspa_ref_10M.faa"], False, target_efg),
        ("planetary_novel_P_reps", str(TAR80), *idx80["gspa-v8.0/work/planetary_novel_P_reps.faa.gz"], True, target_p),
        ("rakpr_new_entries", str(TAR95), *idx95["gspa-v9.5/addon-eq-rakpr/map/new_entries.faa"], False, target_rk),
    ]
    r90_tasks = [
        (tag, *idx80[f"gspa-v8.0/work/stage3b/{tag}_rep90.faa.gz"], needed_ruids_by_tag.get(tag, set()))
        for tag in TAGS
    ]

    rep_seqs: dict[str, str] = {}
    r90_seqs: dict[str, str] = {}
    with ProcessPoolExecutor(max_workers=18) as ex:
        futs_rep = [ex.submit(_worker_extract_ref_reps, t) for t in rep_tasks]
        futs_r90 = [ex.submit(_worker_extract_rep90_faa, t) for t in r90_tasks]
        for f in futs_rep:
            _lbl, d = f.result()
            rep_seqs.update(d)
        for f in futs_r90:
            _tg, d = f.result()
            r90_seqs.update(d)

    # 3. Assemble final table (sorted deterministically: fam_id ASC, is_rep DESC, genome_id ASC, member_id ASC)
    print("=== [3/3] Assembling & verifying c1_riboswitch_4e2_member_seqs.parquet ===", flush=True)
    col_fam: list[str] = []
    col_mem: list[str] = []
    col_gid: list[str] = []
    col_seq: list[str] = []
    col_rep: list[bool] = []

    missing_fams: list[str] = []
    mem_count_dist: dict[int, int] = defaultdict(int)

    for fid in sorted(all_fams):
        rows_for_fam: list[tuple[str, str, str, bool]] = []
        if fid in target_efg or fid in target_p:
            seq = rep_seqs.get(fid, "")
            if seq:
                rows_for_fam.append((fid, "", seq, True))
            for gid, ruid in selected_extra.get(fid, ()):
                mseq = r90_seqs.get(ruid, "")
                if mseq:
                    rows_for_fam.append((ruid, gid, mseq, False))
        elif fid in target_rk:
            seq = rep_seqs.get(fid, "")
            if seq:
                rows_for_fam.append((fid, rk_gid.get(fid, ""), seq, True))
        else:
            # Tier-2 singleton (resolve gene_uid -> rep90_uid & exact genome_id from stage3b)
            ruid, gid = global_t2_info.get(fid, (fid, ""))
            seq = r90_seqs.get(ruid, "")
            if seq:
                rows_for_fam.append((ruid, gid, seq, True))

        if not rows_for_fam:
            missing_fams.append(fid)
            continue
        assert len(rows_for_fam) <= 5, f"More than 5 members for {fid}: {len(rows_for_fam)}"
        mem_count_dist[len(rows_for_fam)] += 1
        for mid, gid, sq, isr in rows_for_fam:
            assert len(sq) > 0
            col_fam.append(fid)
            col_mem.append(mid)
            col_gid.append(gid)
            col_seq.append(sq)
            col_rep.append(isr)

    assert not missing_fams, f"Missing sequences for {len(missing_fams)} families! Sample: {missing_fams[:10]}"

    schema = pa.schema([
        ("fam_id", pa.string()),
        ("member_id", pa.string()),
        ("genome_id", pa.string()),
        ("protein_seq", pa.string()),
        ("is_rep", pa.bool_()),
    ])
    out_pq = SCRATCH_OUT / "c1_riboswitch_4e2_member_seqs.parquet"
    pq.write_table(
        pa.table({
            "fam_id": col_fam,
            "member_id": col_mem,
            "genome_id": col_gid,
            "protein_seq": col_seq,
            "is_rep": col_rep,
        }, schema=schema),
        out_pq,
        compression="zstd",
    )
    out_sha = sha256_file(out_pq)
    audit = {
        "step": "stage_c_step_c1_member_protein_seqs",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "n_target_fams": len(all_fams),
        "n_covered_fams": len(all_fams) - len(missing_fams),
        "n_missing_fams": len(missing_fams),
        "n_t2_nonrep_resolved_via_rep90": n_t2_nonrep_total,
        "n_rakpr_R_rep_only": sum(1 for f in target_rk if f.startswith("R")),
        "n_total_sequence_rows": len(col_fam),
        "members_per_family_distribution": dict(sorted(mem_count_dist.items())),
        "selection_rule": "Representative first (is_rep=True: gspa_ref_10M.faa for E/F/G, planetary_novel_P_reps.faa.gz for P, new_entries.faa for RAKPR, stage3b rep90.faa.gz for Tier-2 singletons), followed by up to 4 additional rep90 members (is_rep=False) chosen deterministically by lowest (genome_id, rep90_uid) across all 15 planetary shards (distinct genome_ids preferred).",
        "output": {
            "filename": out_pq.name,
            "bytes": out_pq.stat().st_size,
            "row_count": len(col_fam),
            "sha256": out_sha,
        },
    }
    (SCRATCH_OUT / "c1_riboswitch_4e2_member_seqs_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
