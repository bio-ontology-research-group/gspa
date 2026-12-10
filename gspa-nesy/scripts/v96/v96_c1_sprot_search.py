#!/usr/bin/env python3
"""GSPA v9.6 Post-Release Follow-Up — Label-Free Hit Table c1_members_vs_sprot.parquet.

Searches ALL rep90 members (all 15 planetary stage3b shards: ~405.6M sequences) PLUS all 498,317 family
representatives (gspa_ref_10M, planetary_novel_P_reps, rakpr new_entries) of EVERY family (573,991 unique
fam_ids across all 5 arms) in frozen c1_riboswitch_tiers.parquet against label-free UniProtKB/Swiss-Prot
Release 2026_04 (04-Nov-2026) Bacteria + Archaea.

Strict filter: >= 90% sequence identity AND >= 90% query coverage AND >= 90% subject coverage (single HSP),
deterministic best hit per (fam_id, member_id) by (bitscore DESC, pident DESC, min(qcov, scov) DESC,
sprot_accession ASC).

Output schema (strictly label-free; ZERO annotation columns):
  fam_id (string), member_id (string), sprot_accession (string), pident (float32), qcov (float32), scov (float32)

Modes:
  - prep_and_reps:  build sprot .dmnd, partition rep90_to_P_fam.parquet once, run DIAMOND on all 498,317 reps
                    (both default and --sensitive for empirical recall check).
  - shard:          run one stage3b shard (--shard-idx 0..14) streaming directly from gspa-v8.0.tar into
                    node-local /dev/shm chunks (ZERO scratch FASTA writes!).
  - merge:          merge all 16 shard hit tables, enforce strict invariants, write c1_members_vs_sprot.parquet.
  - freeze_and_clean: (runs on dtn after checkpoint passes) move verified outputs to /project/, write FROZEN.json,
                    pack logs, clean scratch intermediates, and write MOVED_TO.txt.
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
import tarfile
import threading
import time
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ARCHIVE = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
TAR80 = ARCHIVE / "gspa-v8.0.tar"
IDX80 = ARCHIVE / "gspa-v8.0.tar.index.tsv"
TAR95 = ARCHIVE / "gspa-v9.5.tar"
IDX95 = ARCHIVE / "gspa-v9.5.tar.index.tsv"

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")

SRC_C1_TIERS = PROJ_V96 / "stage_c_predictions/c1_riboswitch_tiers/c1_riboswitch_tiers.parquet"
SRC_C1_TIERS_SHA = "52b9e92c0540a0576b826385ebb5f329336b264856b041da95c7e02e1fa68905"

SRC_C1_SEQS = PROJ_V96 / "stage_c_predictions/c1_riboswitch_tiers/c1_riboswitch_4e2_member_seqs.parquet"
SRC_C1_SEQS_SHA = "46b880d136e9799d928217ef3d4d413c6c006410c2a44c47571f36443b52ab97"

WORK_DIR = SCRATCH_V96 / "work/stage_c_c1_sprot"
PROJ_DST = PROJ_V96 / "stage_c_predictions/c1_members_vs_sprot"
REFS_DIR = PROJ_V96 / "refs"
LOGS_SRC = SCRATCH_V96 / "logs"
LOGS_DST = PROJ_V96 / "logs"

PREFIX_TO_TAG = {
    "g0": "gtdb_s0", "g1": "gtdb_s1", "g2": "gtdb_s2", "g3": "gtdb_s3",
    "p0": "spire_s0", "p1": "spire_s1", "p2": "spire_s2", "p3": "spire_s3",
    "m0": "mgnify18_s0", "m1": "mgnify18_s1",
    "q0": "eq_s0",
    "a0": "atb_s0", "a1": "atb_s1", "a2": "atb_s2", "a3": "atb_s3",
}
TAGS = sorted(set(PREFIX_TO_TAG.values()))  # 15 deterministic tags


class SliceIO(io.RawIOBase):
    """Zero-copy seekable view over [offset, offset+size) inside a tar archive."""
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
    """Spawn gzip -dc fed from a bounded byte slice inside tar_path."""
    proc = subprocess.Popen(
        ["gzip", "-dc"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        bufsize=8 << 20,
    )
    assert proc.stdin is not None and proc.stdout is not None

    def _feeder() -> None:
        try:
            with open(tar_path, "rb") as fh:
                fh.seek(offset)
                rem = size
                buf_sz = 8 << 20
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


def classify_target_fams() -> tuple[set[str], set[str], set[str], set[str], dict[str, set[str]]]:
    assert sha256_file(SRC_C1_TIERS) == SRC_C1_TIERS_SHA, "c1_riboswitch_tiers.parquet SHA mismatch!"
    all_fams = set(pq.read_table(SRC_C1_TIERS, columns=["fam_id"])["fam_id"].to_pylist())
    target_efg = {f for f in all_fams if f[:1] in ("E", "F", "G") and "_" not in f}
    target_p = {f for f in all_fams if f[:1] == "P" and "_" not in f}
    target_rk = {f for f in all_fams if f.startswith("rk_") or (f[:1] == "R" and "_" not in f)}
    target_t2_by_tag: dict[str, set[str]] = defaultdict(set)
    for f in all_fams - target_efg - target_p - target_rk:
        px = f.split("_", 1)[0]
        tag = PREFIX_TO_TAG.get(px)
        assert tag is not None, f"Unclassified fam_id: {f}"
        target_t2_by_tag[tag].add(f)
    return all_fams, target_efg, target_p, target_rk, target_t2_by_tag


def run_diamond_chunk(
    diamond_bin: str,
    dmnd_db: Path,
    query_faa: Path,
    out_tsv: Path,
    threads: int,
    diamond_mode: str,
    max_target_seqs: int = 5,
) -> dict[str, tuple[str, float, float, float, float]]:
    """Run DIAMOND blastp on query_faa with strict >=90% id & >=90% both-way cov; return deterministic best hit per qseqid.

    Returns dict: qseqid -> (sprot_accession, pident, qcov, scov, bitscore)
    """
    cmd = [
        diamond_bin, "blastp",
        "--db", str(dmnd_db),
        "--query", str(query_faa),
        "--out", str(out_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "bitscore",
        "--id", "90",
        "--query-cover", "90",
        "--subject-cover", "90",
        "--max-target-seqs", str(max_target_seqs),
        "--max-hsps", "1",
        "--masking", "0",
        "--comp-based-stats", "0",
        "--evalue", "10",
        "--threads", str(threads),
        "--quiet",
    ]
    if diamond_mode == "mid-sensitive":
        cmd.append("--mid-sensitive")
    elif diamond_mode == "sensitive":
        cmd.append("--sensitive")
    elif diamond_mode == "fast":
        cmd.append("--fast")
    elif diamond_mode != "default":
        raise ValueError(f"Unknown diamond_mode: {diamond_mode}")

    subprocess.run(cmd, check=True)

    best: dict[str, tuple[str, float, float, float, float]] = {}
    if not out_tsv.exists():
        return best
    with open(out_tsv, "r", encoding="ascii") as fh:
        for ln in fh:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 6:
                continue
            qid, sacc = ps[0], ps[1]
            pident = float(ps[2])
            qcov = float(ps[3])
            scov = float(ps[4])
            bits = float(ps[5])
            if pident < 90.0 or qcov < 90.0 or scov < 90.0:
                continue
            prev = best.get(qid)
            if prev is None:
                best[qid] = (sacc, pident, qcov, scov, bits)
            else:
                # Deterministic tie-breaking: bitscore DESC, pident DESC, min(qcov, scov) DESC, sprot_accession ASC
                p_sacc, p_pid, p_qc, p_sc, p_bits = prev
                cur_key = (bits, pident, min(qcov, scov))
                prv_key = (p_bits, p_pid, min(p_qc, p_sc))
                if cur_key > prv_key or (cur_key == prv_key and sacc < p_sacc):
                    best[qid] = (sacc, pident, qcov, scov, bits)
    return best


def write_shard_parquet(out_pq: Path, rows: list[tuple[str, str, str, float, float, float, float]]) -> None:
    schema = pa.schema([
        ("fam_id", pa.string()),
        ("member_id", pa.string()),
        ("sprot_accession", pa.string()),
        ("pident", pa.float32()),
        ("qcov", pa.float32()),
        ("scov", pa.float32()),
        ("bitscore", pa.float32()),
    ])
    if rows:
        f_col, m_col, s_col, pi_col, qc_col, sc_col, bs_col = zip(*rows)
    else:
        f_col = m_col = s_col = pi_col = qc_col = sc_col = bs_col = ()
    tbl = pa.table({
        "fam_id": pa.array(f_col, type=pa.string()),
        "member_id": pa.array(m_col, type=pa.string()),
        "sprot_accession": pa.array(s_col, type=pa.string()),
        "pident": pa.array(pi_col, type=pa.float32()),
        "qcov": pa.array(qc_col, type=pa.float32()),
        "scov": pa.array(sc_col, type=pa.float32()),
        "bitscore": pa.array(bs_col, type=pa.float32()),
    }, schema=schema)
    pq.write_table(tbl, out_pq, compression="zstd")


def stream_ref_reps_to_faa(
    tar_path: Path, offset: int, size: int, is_gz: bool, needed_ids: set[str], out_fh
) -> int:
    need_b = {s.encode("ascii") for s in needed_ids}
    if is_gz:
        proc, th = stream_gzip_from_tar(tar_path, offset, size)
        stream = proc.stdout
    else:
        proc, th = None, None
        fh = open(tar_path, "rb")
        stream = io.BufferedReader(SliceIO(fh, offset, size), buffer_size=8 << 20)

    n_written = 0
    keep = False
    for raw_ln in stream:
        if raw_ln.startswith(b">"):
            hdr = raw_ln[1:].split(None, 1)[0]
            if hdr in need_b:
                keep = True
                n_written += 1
                out_fh.write(b">" + hdr + b"\n")
            else:
                keep = False
        elif keep:
            out_fh.write(raw_ln)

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
    return n_written


def mode_prep_and_reps(args: argparse.Namespace) -> None:
    t0 = time.time()
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    shm_dir = Path(f"/dev/shm/c1_sprot_prep_{os.environ.get('SLURM_JOB_ID', os.getpid())}")
    shm_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Verify frozen C1 tables & partition target families
        all_fams, target_efg, target_p, target_rk, target_t2_by_tag = classify_target_fams()
        assert sha256_file(SRC_C1_SEQS) == SRC_C1_SEQS_SHA, "c1_riboswitch_4e2_member_seqs.parquet SHA mismatch!"
        n_t2 = sum(len(s) for s in target_t2_by_tag.values())
        print(
            f"=== [1/4] Targets verified: {len(all_fams):,} fams (E/F/G={len(target_efg):,}, "
            f"P={len(target_p):,}, T2={n_t2:,}, RAKPR={len(target_rk):,}) ===",
            flush=True,
        )

        # Save exact Tier-2 fam_id -> rep90_uid resolution from frozen c1_riboswitch_4e2_member_seqs.parquet
        t2_all = {f for s in target_t2_by_tag.values() for f in s}
        t_c1s = pq.read_table(SRC_C1_SEQS, columns=["fam_id", "member_id", "is_rep"])
        t2_res: dict[str, str] = {}
        for fid, mid, isr in zip(
            t_c1s["fam_id"].to_pylist(), t_c1s["member_id"].to_pylist(), t_c1s["is_rep"].to_pylist()
        ):
            if isr and fid in t2_all:
                t2_res[fid] = mid
        assert len(t2_res) == len(t2_all), f"Tier-2 resolution incomplete: {len(t2_res)} != {len(t2_all)}"
        t2_by_tag_map: dict[str, list[list[str]]] = defaultdict(list)
        for fid, ruid in sorted(t2_res.items()):
            px = ruid.split("_", 1)[0]
            tg = PREFIX_TO_TAG[px]
            t2_by_tag_map[tg].append([ruid, fid])
        (WORK_DIR / "t2_resolutions_by_tag.json").write_text(json.dumps(t2_by_tag_map) + "\n")
        print(f"  Saved {len(t2_res):,} Tier-2 fam_id -> rep90_uid resolutions (nonrep={sum(1 for k,v in t2_res.items() if k!=v)})", flush=True)

        # 2. Build DIAMOND DB from verified label-free UniProtKB/Swiss-Prot 2026_04 Bacteria+Archaea FASTA
        sprot_faa_gz = Path(args.sprot_faa_gz)
        assert sprot_faa_gz.exists(), f"Missing {sprot_faa_gz}"
        dmnd_path = WORK_DIR / "sprot_2026_04_prok.dmnd"
        t_db = time.time()
        subprocess.run(
            [args.diamond_bin, "makedb", "--in", str(sprot_faa_gz), "--db", str(dmnd_path), "--threads", str(args.threads), "--quiet"],
            check=True,
        )
        ver_proc = subprocess.run([args.diamond_bin, "version"], capture_output=True, text=True, check=True)
        diamond_ver = ver_proc.stdout.strip()
        print(f"=== [2/4] Built {dmnd_path.name} ({dmnd_path.stat().st_size:,} B) with {diamond_ver} in {time.time()-t_db:.1f}s ===", flush=True)

        # Copy DB to /dev/shm for ultra-fast rep search
        shm_dmnd = shm_dir / "sprot.dmnd"
        shutil.copy2(dmnd_path, shm_dmnd)

        # 3. Partition rep90_to_P_fam.parquet ONCE for all 15 shards!
        tp0 = time.time()
        idx80 = load_index(IDX80)
        idx95 = load_index(IDX95)
        off_r2p, sz_r2p = idx80["gspa-v8.0/work/stage3c/rep90_to_P_fam.parquet"]
        target_p_arr = pa.array(list(target_p), type=pa.string())
        p_tags: list[str] = []
        p_ruids: list[str] = []
        p_fids: list[str] = []
        with open(TAR80, "rb") as fh:
            pf = pq.ParquetFile(io.BufferedReader(SliceIO(fh, off_r2p, sz_r2p), buffer_size=8 << 20))
            for rg_idx in range(pf.num_row_groups):
                tbl = pf.read_row_group(rg_idx, columns=["rep90_uid", "fam_id"])
                sub = tbl.filter(pc.is_in(tbl["fam_id"], value_set=target_p_arr))
                if sub.num_rows == 0:
                    continue
                for ruid, fid in zip(sub["rep90_uid"].to_pylist(), sub["fam_id"].to_pylist()):
                    px = ruid.split("_", 1)[0]
                    tg = PREFIX_TO_TAG.get(px)
                    if tg is not None:
                        p_tags.append(tg)
                        p_ruids.append(ruid)
                        p_fids.append(fid)
        p_tbl = pa.table({
            "tag": pa.array(p_tags, type=pa.string()),
            "rep90_uid": pa.array(p_ruids, type=pa.string()),
            "fam_id": pa.array(p_fids, type=pa.string()),
        })
        p_out = WORK_DIR / "p_pairs_target.parquet"
        pq.write_table(p_tbl, p_out, compression="zstd")
        print(f"=== [3/4] Wrote {p_out.name}: {len(p_ruids):,} rep90->P pairs in {time.time()-tp0:.1f}s ===", flush=True)
        del p_tags, p_ruids, p_fids, p_tbl

        # 4. Extract ALL 498,317 family representatives (E/F/G + P + RAK-PR) to /dev/shm & run DIAMOND
        tr0 = time.time()
        reps_faa = shm_dir / "reps_498k.faa"
        with open(reps_faa, "wb", buffering=8 << 20) as out_fh:
            n_efg_w = stream_ref_reps_to_faa(TAR80, *idx80["gspa-v8.0/work/ref_db/gspa_ref_10M.faa"], False, target_efg, out_fh)
            n_p_w = stream_ref_reps_to_faa(TAR80, *idx80["gspa-v8.0/work/planetary_novel_P_reps.faa.gz"], True, target_p, out_fh)
            n_rk_w = stream_ref_reps_to_faa(TAR95, *idx95["gspa-v9.5/addon-eq-rakpr/map/new_entries.faa"], False, target_rk, out_fh)
        assert n_efg_w == len(target_efg) and n_p_w == len(target_p) and n_rk_w == len(target_rk), (
            f"Rep extraction mismatch: efg {n_efg_w}/{len(target_efg)}, p {n_p_w}/{len(target_p)}, rk {n_rk_w}/{len(target_rk)}"
        )
        n_reps_total = n_efg_w + n_p_w + n_rk_w
        print(f"=== [4/4] Extracted {n_reps_total:,} reps ({reps_faa.stat().st_size/(1<<20):.1f} MiB) in {time.time()-tr0:.1f}s ===", flush=True)

        # Benchmark BOTH default and --sensitive on the exact 498,317 reps!
        td0 = time.time()
        best_def = run_diamond_chunk(args.diamond_bin, shm_dmnd, reps_faa, shm_dir / "reps_def.tsv", args.threads, "default")
        t_def = round(time.time() - td0, 2)

        ts0 = time.time()
        best_sen = run_diamond_chunk(args.diamond_bin, shm_dmnd, reps_faa, shm_dir / "reps_sen.tsv", args.threads, "sensitive")
        t_sen = round(time.time() - ts0, 2)

        def_only = set(best_def.keys()) - set(best_sen.keys())
        sen_only = set(best_sen.keys()) - set(best_def.keys())
        both_keys = set(best_def.keys()) & set(best_sen.keys())
        same_top_acc = sum(1 for k in both_keys if best_def[k][0] == best_sen[k][0])

        # Use the chosen mode (default unless --diamond-mode sensitive requested; store sensitive hits if chosen!)
        chosen_best = best_sen if args.diamond_mode == "sensitive" else best_def
        rows = [
            (fid, fid, sacc, pident, qcov, scov, bits)
            for fid, (sacc, pident, qcov, scov, bits) in sorted(chosen_best.items())
        ]
        write_shard_parquet(WORK_DIR / "shard_hits_reps.parquet", rows)

        audit = {
            "mode": "prep_and_reps",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "diamond_version": diamond_ver,
            "chosen_diamond_mode": args.diamond_mode,
            "sprot_faa_gz_sha256": sha256_file(sprot_faa_gz),
            "sprot_dmnd_bytes": dmnd_path.stat().st_size,
            "n_reps_searched": n_reps_total,
            "sensitivity_comparison_on_498k_reps": {
                "default_seconds": t_def,
                "default_hits": len(best_def),
                "sensitive_seconds": t_sen,
                "sensitive_hits": len(best_sen),
                "both_hits": len(both_keys),
                "default_only": len(def_only),
                "sensitive_only": len(sen_only),
                "same_top_accession_on_both": same_top_acc,
                "default_recall_vs_sensitive": round(len(both_keys) / max(1, len(best_sen)), 6),
            },
        }
        (WORK_DIR / "prep_and_reps_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


def mode_shard(args: argparse.Namespace) -> None:
    t0 = time.time()
    tag = TAGS[args.shard_idx]
    shm_dir = Path(f"/dev/shm/c1_sprot_{tag}_{os.environ.get('SLURM_JOB_ID', os.getpid())}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== [shard {args.shard_idx}/14: {tag}] Starting (mode={args.diamond_mode}, threads={args.threads}) ===", flush=True)

    try:
        # 1. Load target E/F/G + tag's P pairs + tag's Tier-2 resolutions
        _, target_efg, _, _, _ = classify_target_fams()
        target_efg_b = {s.encode("ascii") for s in target_efg}

        rep2fam: dict[bytes, bytes] = {}
        rep_extra_fams: dict[bytes, list[bytes]] = defaultdict(list)

        def _add_pair(ruid_b: bytes, fid_b: bytes) -> None:
            prev = rep2fam.get(ruid_b)
            if prev is None:
                rep2fam[ruid_b] = fid_b
            elif prev != fid_b:
                if fid_b not in rep_extra_fams[ruid_b]:
                    rep_extra_fams[ruid_b].append(fid_b)

        # Tier-2 resolutions for this tag
        t2_map = json.loads((WORK_DIR / "t2_resolutions_by_tag.json").read_text())
        n_t2 = 0
        for ruid_s, fid_s in t2_map.get(tag, []):
            _add_pair(ruid_s.encode("ascii"), fid_s.encode("ascii"))
            n_t2 += 1

        # P pairs for this tag
        t_p = pq.read_table(WORK_DIR / "p_pairs_target.parquet", filters=[("tag", "=", tag)], columns=["rep90_uid", "fam_id"])
        n_p = t_p.num_rows
        for ruid_s, fid_s in zip(t_p["rep90_uid"].to_pylist(), t_p["fam_id"].to_pylist()):
            _add_pair(ruid_s.encode("ascii"), fid_s.encode("ascii"))
        del t_p

        # E/F/G pairs streamed directly from gspa-v8.0.tar
        idx80 = load_index(IDX80)
        off_r2f, sz_r2f = idx80[f"gspa-v8.0/work/stage3c/{tag}_rep90_to_fam.tsv.gz"]
        proc, th = stream_gzip_from_tar(TAR80, off_r2f, sz_r2f)
        n_efg = 0
        for raw_ln in proc.stdout:
            parts = raw_ln.split(b"\t", 2)
            if len(parts) >= 2:
                fid_b = parts[1].rstrip(b"\r\n")
                if fid_b in target_efg_b:
                    _add_pair(parts[0], fid_b)
                    n_efg += 1
        proc.stdout.close()
        proc.wait()
        th.join()

        n_unique_ruids = len(rep2fam)
        print(
            f"  [{tag}] Loaded rep2fam: {n_unique_ruids:,} unique rep90_uids "
            f"(efg={n_efg:,}, p={n_p:,}, t2={n_t2:,}, multi_fam_ruids={len(rep_extra_fams):,}) in {time.time()-t0:.1f}s",
            flush=True,
        )

        # 2. Copy DIAMOND DB to node-local /dev/shm
        shm_dmnd = shm_dir / "sprot.dmnd"
        shutil.copy2(WORK_DIR / "sprot_2026_04_prok.dmnd", shm_dmnd)

        # 3. Stream stage3b/{tag}_rep90.faa.gz directly from gspa-v8.0.tar into 5M-seq /dev/shm chunks & search!
        off_faa, sz_faa = idx80[f"gspa-v8.0/work/stage3b/{tag}_rep90.faa.gz"]
        proc2, th2 = stream_gzip_from_tar(TAR80, off_faa, sz_faa)

        chunk_size = args.chunk_seqs
        chunk_idx = 0
        in_chunk = 0
        n_seqs_matched = 0
        n_seqs_scanned = 0
        diamond_sec_total = 0.0
        chunk_faa = shm_dir / "chunk.faa"
        chunk_tsv = shm_dir / "chunk.tsv"
        best_hits: dict[str, tuple[str, float, float, float, float]] = {}

        def _flush_chunk() -> None:
            nonlocal chunk_idx, in_chunk, diamond_sec_total
            if in_chunk == 0:
                return
            td0 = time.time()
            ch_hits = run_diamond_chunk(args.diamond_bin, shm_dmnd, chunk_faa, chunk_tsv, args.threads, args.diamond_mode)
            dt = time.time() - td0
            diamond_sec_total += dt
            for qid, val in ch_hits.items():
                prev = best_hits.get(qid)
                if prev is None:
                    best_hits[qid] = val
                else:
                    sacc, pident, qcov, scov, bits = val
                    p_sacc, p_pid, p_qc, p_sc, p_bits = prev
                    if (bits, pident, min(qcov, scov)) > (p_bits, p_pid, min(p_qc, p_sc)) or (
                        (bits, pident, min(qcov, scov)) == (p_bits, p_pid, min(p_qc, p_sc)) and sacc < p_sacc
                    ):
                        best_hits[qid] = val
            chunk_idx += 1
            print(
                f"  [{tag} chunk {chunk_idx}] searched {in_chunk:,} seqs -> {len(ch_hits):,} hits "
                f"({dt:.1f}s; cum_matched={n_seqs_matched:,}/{n_unique_ruids:,}, cum_hits={len(best_hits):,})",
                flush=True,
            )
            in_chunk = 0
            for p in (chunk_faa, chunk_tsv):
                if p.exists():
                    p.unlink()

        out_fh = open(chunk_faa, "wb", buffering=8 << 20)
        keep = False
        for raw_ln in proc2.stdout:
            if raw_ln.startswith(b">"):
                n_seqs_scanned += 1
                if in_chunk >= chunk_size:
                    out_fh.close()
                    _flush_chunk()
                    out_fh = open(chunk_faa, "wb", buffering=8 << 20)
                hdr = raw_ln[1:].split(None, 1)[0]
                if hdr in rep2fam:
                    keep = True
                    n_seqs_matched += 1
                    in_chunk += 1
                    out_fh.write(b">" + hdr + b"\n")
                else:
                    keep = False
            elif keep:
                out_fh.write(raw_ln)

        out_fh.close()
        proc2.stdout.close()
        proc2.wait()
        th2.join()
        _flush_chunk()

        # Verify every single expected rep90_uid was found in stage3b/{tag}_rep90.faa.gz!
        assert n_seqs_matched == n_unique_ruids, (
            f"[{tag}] Missing rep90 sequences in FASTA: matched {n_seqs_matched:,} != expected {n_unique_ruids:,}"
        )

        # 4. Expand member_id -> fam_id (including any multi-fam rep90_uid) & write shard parquet
        rows: list[tuple[str, str, str, float, float, float, float]] = []
        for mid_s, (sacc, pident, qcov, scov, bits) in best_hits.items():
            mid_b = mid_s.encode("ascii")
            primary_fid = rep2fam[mid_b].decode("ascii")
            rows.append((primary_fid, mid_s, sacc, pident, qcov, scov, bits))
            if mid_b in rep_extra_fams:
                for ef_b in rep_extra_fams[mid_b]:
                    rows.append((ef_b.decode("ascii"), mid_s, sacc, pident, qcov, scov, bits))
        rows.sort(key=lambda r: (r[0], r[1]))
        out_pq = WORK_DIR / f"shard_hits_{tag}.parquet"
        write_shard_parquet(out_pq, rows)

        stats = {
            "tag": tag,
            "shard_idx": args.shard_idx,
            "diamond_mode": args.diamond_mode,
            "wall_seconds": round(time.time() - t0, 2),
            "diamond_seconds": round(diamond_sec_total, 2),
            "n_fasta_seqs_scanned": n_seqs_scanned,
            "n_unique_rep90_searched": n_unique_ruids,
            "n_multi_fam_rep90": len(rep_extra_fams),
            "n_unique_members_with_hit": len(best_hits),
            "n_fam_member_hit_rows": len(rows),
            "n_chunks": chunk_idx,
            "out_parquet_bytes": out_pq.stat().st_size,
            "out_parquet_sha256": sha256_file(out_pq),
        }
        (WORK_DIR / f"shard_stats_{tag}.json").write_text(json.dumps(stats, indent=2) + "\n")
        print(json.dumps(stats, indent=2), flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


def mode_merge(args: argparse.Namespace) -> None:
    t0 = time.time()
    all_fams, _efg, _p, _rk, _t2 = classify_target_fams()

    # Load exact valid Swiss-Prot accession set from label-free FASTA (headers only!)
    sprot_faa_gz = Path(args.sprot_faa_gz)
    valid_sprot_accs: set[str] = set()
    with gzip.open(sprot_faa_gz, "rt", encoding="ascii") as fh:
        for ln in fh:
            if ln.startswith(">"):
                valid_sprot_accs.add(ln[1:].strip())
    print(f"=== [1/3] Loaded {len(valid_sprot_accs):,} valid UniProtKB/Swiss-Prot 2026_04 prok accessions ===", flush=True)

    # Verify all 16 shards exist & collect stats
    shard_files = [("reps", WORK_DIR / "shard_hits_reps.parquet")] + [
        (tag, WORK_DIR / f"shard_hits_{tag}.parquet") for tag in TAGS
    ]
    for _name, p in shard_files:
        assert p.exists(), f"Missing shard hit file: {p}"

    prep_aud = json.loads((WORK_DIR / "prep_and_reps_audit.json").read_text())
    shard_stats = {}
    tot_rep90_searched = 0
    for tag in TAGS:
        st = json.loads((WORK_DIR / f"shard_stats_{tag}.json").read_text())
        shard_stats[tag] = st
        tot_rep90_searched += st["n_unique_rep90_searched"]

    print("=== [2/3] Merging all 16 shard parquets via PyArrow & verifying strict invariants ===", flush=True)
    best: dict[tuple[str, str], tuple[str, float, float, float, float]] = {}
    n_raw_rows = 0
    for name, p in shard_files:
        tbl = pq.read_table(p)
        n_raw_rows += tbl.num_rows
        for c in tbl.column_names:
            assert tbl[c].null_count == 0, f"Nulls found in {c} of shard {name}"
        for fid, mid, sacc, pident, qcov, scov, bits in zip(
            tbl["fam_id"].to_pylist(),
            tbl["member_id"].to_pylist(),
            tbl["sprot_accession"].to_pylist(),
            tbl["pident"].to_pylist(),
            tbl["qcov"].to_pylist(),
            tbl["scov"].to_pylist(),
            tbl["bitscore"].to_pylist(),
        ):
            assert fid in all_fams, f"Unknown fam_id {fid} in shard {name}"
            assert sacc in valid_sprot_accs, f"Unknown sprot_accession {sacc} in shard {name}"
            assert 90.0 <= pident <= 100.0, f"Invalid pident {pident}"
            assert 90.0 <= qcov <= 100.0, f"Invalid qcov {qcov}"
            assert 90.0 <= scov <= 100.0, f"Invalid scov {scov}"
            key = (fid, mid)
            prev = best.get(key)
            if prev is None:
                best[key] = (sacc, pident, qcov, scov, bits)
            else:
                p_sacc, p_pid, p_qc, p_sc, p_bits = prev
                cur_k = (bits, pident, min(qcov, scov))
                prv_k = (p_bits, p_pid, min(p_qc, p_sc))
                if cur_k > prv_k or (cur_k == prv_k and sacc < p_sacc):
                    best[key] = (sacc, pident, qcov, scov, bits)

    sorted_keys = sorted(best.keys())
    col_fam = [k[0] for k in sorted_keys]
    col_mem = [k[1] for k in sorted_keys]
    col_acc = [best[k][0] for k in sorted_keys]
    col_pid = [best[k][1] for k in sorted_keys]
    col_qc = [best[k][2] for k in sorted_keys]
    col_sc = [best[k][3] for k in sorted_keys]

    out_schema = pa.schema([
        ("fam_id", pa.string()),
        ("member_id", pa.string()),
        ("sprot_accession", pa.string()),
        ("pident", pa.float32()),
        ("qcov", pa.float32()),
        ("scov", pa.float32()),
    ])
    out_tbl = pa.table({
        "fam_id": pa.array(col_fam, type=pa.string()),
        "member_id": pa.array(col_mem, type=pa.string()),
        "sprot_accession": pa.array(col_acc, type=pa.string()),
        "pident": pa.array(col_pid, type=pa.float32()),
        "qcov": pa.array(col_qc, type=pa.float32()),
        "scov": pa.array(col_sc, type=pa.float32()),
    }, schema=out_schema)

    assert out_tbl.column_names == ["fam_id", "member_id", "sprot_accession", "pident", "qcov", "scov"]
    for c in out_tbl.column_names:
        assert out_tbl[c].null_count == 0, f"Nulls found in {c}"

    out_pq = WORK_DIR / "c1_members_vs_sprot.parquet"
    pq.write_table(out_tbl, out_pq, compression="zstd")
    out_sha = sha256_file(out_pq)

    # Read-back verification
    rb = pq.read_metadata(out_pq)
    assert rb.num_rows == len(sorted_keys)

    uniq_fams_hit = set(col_fam)
    uniq_accs_hit = set(col_acc)
    rep_hit_fams = {f for f, m in sorted_keys if f == m}
    rep90_hit_fams = {f for f, m in sorted_keys if f != m}
    n_gained_beyond_reps = len(uniq_fams_hit - rep_hit_fams)

    # Label-free reach comparison vs C1's 5-member table!
    t_c1s = pq.read_table(SRC_C1_SEQS, columns=["fam_id", "member_id"])
    c1_5mem_pairs = set(zip(t_c1s["fam_id"].to_pylist(), t_c1s["member_id"].to_pylist()))
    fams_hit_in_5mem = {f for f, m in sorted_keys if (f, m) in c1_5mem_pairs}

    print("=== [3/3] Wrote c1_members_vs_sprot.parquet & audit ===", flush=True)
    audit = {
        "step": "stage_c_post_release_c1_members_vs_sprot",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "source_tier_table": str(SRC_C1_TIERS),
        "source_tier_table_sha256": SRC_C1_TIERS_SHA,
        "n_target_fams_all_arms": len(all_fams),
        "sprot_release": "UniProtKB/Swiss-Prot Release 2026_04 of 04-Nov-2026 (Bacteria + Archaea divisions, label-free FASTA)",
        "sprot_prok_entries": len(valid_sprot_accs),
        "sprot_faa_gz_sha256": sha256_file(sprot_faa_gz),
        "diamond_version": prep_aud["diamond_version"],
        "diamond_mode": args.diamond_mode,
        "diamond_flags": "--id 90 --query-cover 90 --subject-cover 90 --max-target-seqs 5 --max-hsps 1 --masking 0 --comp-based-stats 0 --evalue 10",
        "best_hit_tiebreak": "bitscore DESC, pident DESC, min(qcov, scov) DESC, sprot_accession ASC (single best hit per (fam_id, member_id))",
        "search_coverage": {
            "n_reps_searched": prep_aud["n_reps_searched"],
            "n_stage3b_rep90_searched": tot_rep90_searched,
            "n_total_sequences_searched": prep_aud["n_reps_searched"] + tot_rep90_searched,
            "n_shards_completed": len(shard_files),
            "prep_sensitivity_comparison": prep_aud["sensitivity_comparison_on_498k_reps"],
        },
        "output": {
            "filename": out_pq.name,
            "columns": out_tbl.column_names,
            "contains_any_labels_or_annotations": False,
            "bytes": out_pq.stat().st_size,
            "row_count": int(out_tbl.num_rows),
            "n_raw_rows_before_dedup": int(n_raw_rows),
            "sha256": out_sha,
            "min_pident": float(min(col_pid)) if col_pid else None,
            "max_pident": float(max(col_pid)) if col_pid else None,
            "min_qcov": float(min(col_qc)) if col_qc else None,
            "max_qcov": float(max(col_qc)) if col_qc else None,
            "min_scov": float(min(col_sc)) if col_sc else None,
            "max_scov": float(max(col_sc)) if col_sc else None,
            "n_unique_fams_with_hit": int(len(uniq_fams_hit)),
            "n_unique_fams_with_rep_hit": int(len(rep_hit_fams)),
            "n_unique_fams_with_stage3b_rep90_hit": int(len(rep90_hit_fams)),
            "n_unique_fams_gained_by_stage3b_beyond_reps": int(n_gained_beyond_reps),
            "n_unique_fams_hit_within_5member_subset": int(len(fams_hit_in_5mem)),
            "n_unique_fams_gained_beyond_5member_subset": int(len(uniq_fams_hit - fams_hit_in_5mem)),
            "n_unique_sprot_accessions_hit": int(len(uniq_accs_hit)),
        },
        "per_shard_stats": shard_stats,
    }
    (WORK_DIR / "c1_members_vs_sprot_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


def mode_verify_cap_eq(args: argparse.Namespace) -> None:
    """Re-run eq_s0 (shard 4, ~8.64M rep90 seqs) with --max-target-seqs 50 vs frozen shard_hits_eq_s0.parquet (-k 5)."""
    t0 = time.time()
    tag = "eq_s0"
    shm_dir = Path(f"/dev/shm/c1_sprot_cap50_{os.environ.get('SLURM_JOB_ID', os.getpid())}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    try:
        _, target_efg, _, _, _ = classify_target_fams()
        target_efg_b = {s.encode("ascii") for s in target_efg}
        rep2fam: dict[bytes, bytes] = {}
        rep_extra_fams: dict[bytes, list[bytes]] = defaultdict(list)

        def _add_pair(ruid_b: bytes, fid_b: bytes) -> None:
            prev = rep2fam.get(ruid_b)
            if prev is None:
                rep2fam[ruid_b] = fid_b
            elif prev != fid_b and fid_b not in rep_extra_fams[ruid_b]:
                rep_extra_fams[ruid_b].append(fid_b)

        t2_map = json.loads((WORK_DIR / "t2_resolutions_by_tag.json").read_text())
        for ruid_s, fid_s in t2_map.get(tag, []):
            _add_pair(ruid_s.encode("ascii"), fid_s.encode("ascii"))
        t_p = pq.read_table(WORK_DIR / "p_pairs_target.parquet", filters=[("tag", "=", tag)], columns=["rep90_uid", "fam_id"])
        for ruid_s, fid_s in zip(t_p["rep90_uid"].to_pylist(), t_p["fam_id"].to_pylist()):
            _add_pair(ruid_s.encode("ascii"), fid_s.encode("ascii"))
        del t_p
        idx80 = load_index(IDX80)
        off_r2f, sz_r2f = idx80[f"gspa-v8.0/work/stage3c/{tag}_rep90_to_fam.tsv.gz"]
        proc, th = stream_gzip_from_tar(TAR80, off_r2f, sz_r2f)
        for raw_ln in proc.stdout:
            parts = raw_ln.split(b"\t", 2)
            if len(parts) >= 2:
                fid_b = parts[1].rstrip(b"\r\n")
                if fid_b in target_efg_b:
                    _add_pair(parts[0], fid_b)
        proc.stdout.close()
        proc.wait()
        th.join()

        shm_dmnd = shm_dir / "sprot.dmnd"
        shutil.copy2(WORK_DIR / "sprot_2026_04_prok.dmnd", shm_dmnd)

        off_faa, sz_faa = idx80[f"gspa-v8.0/work/stage3b/{tag}_rep90.faa.gz"]
        proc2, th2 = stream_gzip_from_tar(TAR80, off_faa, sz_faa)
        eq_faa = shm_dir / "eq_s0.faa"
        n_matched = 0
        with open(eq_faa, "wb", buffering=8 << 20) as out_fh:
            keep = False
            for raw_ln in proc2.stdout:
                if raw_ln.startswith(b">"):
                    hdr = raw_ln[1:].split(None, 1)[0]
                    if hdr in rep2fam:
                        keep = True
                        n_matched += 1
                        out_fh.write(b">" + hdr + b"\n")
                    else:
                        keep = False
                elif keep:
                    out_fh.write(raw_ln)
        proc2.stdout.close()
        proc2.wait()
        th2.join()
        assert n_matched == len(rep2fam)

        td0 = time.time()
        hits_k50 = run_diamond_chunk(
            args.diamond_bin, shm_dmnd, eq_faa, shm_dir / "eq_k50.tsv",
            args.threads, args.diamond_mode, max_target_seqs=50,
        )
        dt_d = round(time.time() - td0, 2)

        # Load existing -k 5 shard_hits_eq_s0.parquet
        t_k5 = pq.read_table(WORK_DIR / f"shard_hits_{tag}.parquet")
        k5_by_mem: dict[str, str] = {}
        k5_fams: set[str] = set()
        for fid, mid, sacc in zip(
            t_k5["fam_id"].to_pylist(), t_k5["member_id"].to_pylist(), t_k5["sprot_accession"].to_pylist()
        ):
            k5_by_mem[mid] = sacc
            k5_fams.add(fid)

        k50_mems = set(hits_k50.keys())
        k5_mems = set(k5_by_mem.keys())
        only_k50 = k50_mems - k5_mems
        only_k5 = k5_mems - k50_mems
        both = k50_mems & k5_mems
        diff_top_acc = sum(1 for m in both if hits_k50[m][0] != k5_by_mem[m])

        # Expand k50 to fam_ids to count any newly reached family!
        k50_fams: set[str] = set()
        n_rows_k50 = 0
        for mid_s in hits_k50:
            mid_b = mid_s.encode("ascii")
            k50_fams.add(rep2fam[mid_b].decode("ascii"))
            n_rows_k50 += 1
            for ef_b in rep_extra_fams.get(mid_b, ()):
                k50_fams.add(ef_b.decode("ascii"))
                n_rows_k50 += 1

        res = {
            "check": "max_target_seqs_50_vs_5_on_eq_s0",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "diamond_seconds_k50": dt_d,
            "tag": tag,
            "n_unique_rep90_searched": len(rep2fam),
            "k5_rows": t_k5.num_rows,
            "k50_rows": n_rows_k50,
            "k5_unique_members_hit": len(k5_mems),
            "k50_unique_members_hit": len(k50_mems),
            "members_only_in_k50_missed_by_k5": len(only_k50),
            "members_only_in_k5": len(only_k5),
            "both_members_different_top_accession": diff_top_acc,
            "k5_unique_fams_hit": len(k5_fams),
            "k50_unique_fams_hit": len(k50_fams),
            "fams_gained_by_k50_over_k5": len(k50_fams - k5_fams),
        }
        (WORK_DIR / "c1_cap_k50_check_eq_s0.json").write_text(json.dumps(res, indent=2) + "\n")
        print(json.dumps(res, indent=2), flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


def mode_freeze_and_clean(args: argparse.Namespace) -> None:
    """Runs on dtn AFTER checkpoint passes: copies verified files to /project/, writes FROZEN.json, packs logs, cleans scratch."""
    t0 = time.time()
    PROJ_DST.mkdir(parents=True, exist_ok=True)
    REFS_DIR.mkdir(parents=True, exist_ok=True)
    LOGS_DST.mkdir(parents=True, exist_ok=True)

    # 1. Copy label-free Swiss-Prot 2026_04 prok FASTA + meta to refs/
    sprot_faa_src = Path(args.sprot_faa_gz)
    sprot_meta_src = Path(args.sprot_meta_json)
    assert sprot_faa_src.exists() and sprot_meta_src.exists()
    for src in (sprot_faa_src, sprot_meta_src):
        dst = REFS_DIR / src.name
        sh1 = sha256_file(src)
        if not dst.exists() or sha256_file(dst) != sh1:
            shutil.copy2(src, dst)
        assert sha256_file(dst) == sh1

    # 2. Copy hit table, audit JSON, & cap-check JSON (if present) to /project/.../stage_c_predictions/c1_members_vs_sprot/
    copied = {}
    for fname in ("c1_members_vs_sprot.parquet", "c1_members_vs_sprot_audit.json", "c1_cap_k50_check_eq_s0.json"):
        src = WORK_DIR / fname
        if fname == "c1_cap_k50_check_eq_s0.json" and not src.exists():
            continue
        dst = PROJ_DST / fname
        assert src.exists(), f"Missing {src}"
        sh1 = sha256_file(src)
        shutil.copy2(src, dst)
        sh2 = sha256_file(dst)
        assert sh1 == sh2, f"SHA mismatch copying {fname}"
        copied[fname] = {
            "bytes": dst.stat().st_size,
            "sha256": sh2,
            "row_count": pq.read_metadata(dst).num_rows if fname.endswith(".parquet") else None,
        }
    # Also copy Swiss-Prot release metadata JSON beside the frozen hit table for full provenance
    meta_dst = PROJ_DST / sprot_meta_src.name
    shutil.copy2(sprot_meta_src, meta_dst)
    copied[meta_dst.name] = {
        "bytes": meta_dst.stat().st_size,
        "sha256": sha256_file(meta_dst),
        "row_count": None,
    }

    # 3. Write FROZEN.json
    aud = json.loads((PROJ_DST / "c1_members_vs_sprot_audit.json").read_text())
    sprot_meta = json.loads(meta_dst.read_text())
    cap_chk_p = PROJ_DST / "c1_cap_k50_check_eq_s0.json"
    cap_chk = json.loads(cap_chk_p.read_text()) if cap_chk_p.exists() else None
    n_multi_fam_total = sum(v.get("n_multi_fam_rep90", 0) for v in aud.get("per_shard_stats", {}).values())
    frozen_doc = {
        "step": "c1_members_vs_sprot",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git_commit": args.git_commit,
        "checkpoint": args.checkpoint_name,
        "checkpoint_verdict": args.checkpoint_verdict,
        "checkpoint_changes_applied": [
            f"1. Corrected multi-family shared rep90_uid sum across all 15 shards to {n_multi_fam_total} (earlier request omitted eq_s0's 7).",
            "2. Ran empirical --max-target-seqs 50 vs 5 check on the full eq_s0 shard (8,635,298 rep90 seqs) and embedded results below (c1_members_vs_sprot.parquet preserved bit-for-bit identical to reviewed SHA d6a74940...).",
            "3. Stated explicitly that the default-vs-sensitive DIAMOND check covered ONLY the 498,317 family representatives (1,097 hits), not the 405,612,034 stage3b rep90 members supplying 99.95% of rows (2,261,255 / 2,262,352).",
        ],
        "purpose": "Label-free hit table of ALL rep90 members + representatives of all 573,991 families in c1_riboswitch_tiers.parquet (all 5 arms) searched against reviewed UniProtKB/Swiss-Prot Release 2026_04 (04-Nov-2026) Bacteria + Archaea at >=90% identity and >=90% coverage both ways, best hit per member, ZERO labels or annotation columns.",
        "sprot_release": sprot_meta["reldate_txt"],
        "sprot_prok_entries": sprot_meta["counts"]["total_prok_entries"],
        "sprot_label_free_fasta_ref": str(REFS_DIR / sprot_faa_src.name),
        "sprot_label_free_fasta_sha256": sprot_meta["label_free_fasta"]["sha256"],
        "diamond_version": aud["diamond_version"],
        "diamond_mode": aud["diamond_mode"],
        "diamond_flags": aud["diamond_flags"],
        "sensitivity_check_scope_note": "The default-vs-sensitive DIAMOND comparison (1,097/1,097 identical hits) covered ONLY the 498,317 family representatives, NOT the 405,612,034 stage3b rep90 members supplying 99.95% of output rows.",
        "multi_fam_shared_rep90_total": n_multi_fam_total,
        "max_target_seqs_50_vs_5_check_eq_s0": cap_chk,
        "search_coverage": aud["search_coverage"],
        "output_summary": aud["output"],
        "files": copied,
    }
    frz_p = PROJ_DST / "FROZEN.json"
    frz_p.write_text(json.dumps(frozen_doc, indent=2) + "\n")
    frz_sha = sha256_file(frz_p)

    # 4. Pack all finished v96_c1_sp_* logs into /project/.../logs/logs_c1_members_vs_sprot.tar.gz
    running_jid = os.environ.get("SLURM_JOB_ID", "")
    log_files = sorted(
        p for p in LOGS_SRC.glob("v96_c1_sp_*")
        if p.is_file() and (not running_jid or f"_{running_jid}." not in p.name)
    )
    log_tar = LOGS_DST / "logs_c1_members_vs_sprot.tar.gz"
    if log_files:
        with tarfile.open(log_tar, "w:gz") as tf:
            for lf in log_files:
                tf.add(lf, arcname=lf.name)
        with tarfile.open(log_tar, "r:gz") as tf:
            assert sorted(m.name for m in tf.getmembers() if m.isfile()) == sorted(lf.name for lf in log_files)
        for lf in log_files:
            lf.unlink()

    # 5. Clean scratch work/stage_c_c1_sprot/ completely & leave MOVED_TO.txt pointer!
    shutil.rmtree(WORK_DIR)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    (WORK_DIR / "MOVED_TO.txt").write_text(f"{PROJ_DST}\n")

    print(json.dumps({
        "status": "FROZEN_AND_CLEANED",
        "wall_seconds": round(time.time() - t0, 2),
        "proj_dir": str(PROJ_DST),
        "frozen_json_sha256": frz_sha,
        "files": copied,
        "packed_logs": {"path": str(log_tar), "n_files": len(log_files), "sha256": sha256_file(log_tar) if log_tar.exists() else ""},
    }, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=("prep_and_reps", "shard", "merge", "verify_cap_eq", "freeze_and_clean"))
    ap.add_argument("--shard-idx", type=int, default=-1)
    ap.add_argument("--diamond-bin", default="/project/k10018/sw/envs/diamond-2.1.11/bin/diamond")
    ap.add_argument("--diamond-mode", default="default", choices=("fast", "default", "mid-sensitive", "sensitive"))
    ap.add_argument("--threads", type=int, default=192)
    ap.add_argument("--chunk-seqs", type=int, default=5_000_000)
    ap.add_argument("--sprot-faa-gz", default="")
    ap.add_argument("--sprot-meta-json", default="")
    ap.add_argument("--git-commit", default="")
    ap.add_argument("--checkpoint-name", default="c_c1_sprot_hits")
    ap.add_argument("--checkpoint-verdict", default="GO")
    args = ap.parse_args()

    if args.mode == "prep_and_reps":
        mode_prep_and_reps(args)
    elif args.mode == "shard":
        assert 0 <= args.shard_idx < len(TAGS), f"Invalid --shard-idx {args.shard_idx}"
        mode_shard(args)
    elif args.mode == "merge":
        mode_merge(args)
    elif args.mode == "verify_cap_eq":
        mode_verify_cap_eq(args)
    elif args.mode == "freeze_and_clean":
        mode_freeze_and_clean(args)


if __name__ == "__main__":
    main()
