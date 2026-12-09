#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4E-2 (Stage 2/3 — Array Worker): Scan Shard S Across ALL 5 Arms Using /dev/shm + 192 Cores.

For shard S (0..63, ~3,240 DNA genomes):
  - Uses node-local /dev/shm RAMdisk for all transient FASTA/tblout files (~3.5 GB peak per node; ZERO /scratch temp files!).
  - Exact frozen Pilot 1 rules:
      * -450..+50 bp non-overlapping upstream intergenic windows (min 40 bp, strand-aware)
      * INFERNAL 1.1.5 cmscan --rfam --cut_ga --nohmmonly --toponly --cpu 1 against frozen v96_riboswitches.cm
      * Exact locus dedup (gid, cid, strand, acc, (r_start + r_end) // 60)
      * ALL 5 ARMS on 100% of genomes in shard:
          1. real (downstream ranks 1..6, same-strand gap <= 100 bp)
          2. upstream_gene (immediately upstream same-strand gene, rank = -1)
          3. far_gene (same-strand gene +-20 positions away on contig, rank = 20)
          4. shuffled_genome (exact Altschul-Erickson dinucleotide shuffle of every window -> cmscan -> downstream ranks 1..6)
          5. reversed_upstream (exact reversed non-complemented window -> cmscan -> downstream ranks 1..6)
  - Writes ONLY 2 persistent files per shard:
      * shards_hits/hits_s{S:02d}.parquet (linked gene-level hits across all 5 arms)
      * shards_hits/stats_s{S:02d}.json (exact counts & timings)
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import shutil
import subprocess
import tarfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4e2_riboswitch_207k"
MANIFEST_PQ = OUT_DIR / "b4e2_genome_manifest.parquet"
RFAM_CM = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_riboswitches.cm"
CMSCAN = "/project/k10018/sw/envs/rakpr-current/annotation/bin/cmscan"

SEED = 20261209
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
N_WORKERS = 192

# Worker globals (initialized once via fork/preload for ATB/RAKPR, or read directly for file/tar_offset)
_SHM_DIR = ""
_CM_PATH = str(RFAM_CM)


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def parse_fasta_bytes(raw: bytes) -> dict[str, str]:
    contigs: dict[str, str] = {}
    cid: str | None = None
    buf: list[bytes] = []
    for line in raw.splitlines():
        if line.startswith(b">"):
            if cid is not None:
                contigs[cid] = b"".join(buf).decode("ascii", errors="ignore").upper()
            cid = line[1:].strip().split()[0].decode("ascii", errors="ignore")
            buf = []
        else:
            buf.append(line.strip())
    if cid is not None:
        contigs[cid] = b"".join(buf).decode("ascii", errors="ignore").upper()
    return contigs


def altschul_erickson_dinuc_shuffle(seq: str, rng: random.Random) -> str:
    s = seq.upper()
    n = len(s)
    if n <= 3:
        return s
    adj: dict[str, list[str]] = defaultdict(list)
    for i in range(n - 1):
        adj[s[i]].append(s[i + 1])
    last_ch = s[-1]
    nodes = list(adj.keys())
    for _ in range(150):
        last_edge: dict[str, str] = {}
        for u in nodes:
            if u != last_ch:
                last_edge[u] = rng.choice(adj[u])
        ok = True
        for u in nodes:
            if u == last_ch:
                continue
            cur = u
            seen = {cur}
            while cur != last_ch:
                nxt = last_edge.get(cur)
                if nxt is None or nxt in seen:
                    ok = False
                    break
                seen.add(nxt)
                cur = nxt
            if not ok:
                break
        if ok:
            rem: dict[str, list[str]] = {}
            for u, outs in adj.items():
                lst = list(outs)
                if u != last_ch:
                    le = last_edge[u]
                    lst.remove(le)
                    rng.shuffle(lst)
                    lst.append(le)
                else:
                    rng.shuffle(lst)
                rem[u] = lst
            ptr = {u: 0 for u in rem}
            out = [s[0]]
            cur = s[0]
            for _ in range(n - 1):
                nxt = rem[cur][ptr[cur]]
                ptr[cur] += 1
                out.append(nxt)
                cur = nxt
            res = "".join(out)
            if len(res) == n:
                return res
    chars = list(s)
    rng.shuffle(chars)
    return "".join(chars)


def extract_windows_for_genome(gid: str, raw_bytes: bytes, is_gz: int, g_by_c: dict[str, list[tuple]]) -> list[tuple[str, str]]:
    if not g_by_c:
        return []
    raw = gzip.decompress(raw_bytes) if is_gz else raw_bytes
    contigs = parse_fasta_bytes(raw)
    wins = []
    for cid, glist in g_by_c.items():
        dna = contigs.get(cid)
        if not dna:
            continue
        clen = len(dna)
        for i, (st, en, strand, _edge, _fid) in enumerate(glist):
            if strand == "+":
                ws = max(1, st - 450)
                if i > 0 and glist[i - 1][2] == "+":
                    ws = max(ws, max(1, glist[i - 1][1] - 50))
                we = min(clen, st + 50)
                if we - ws + 1 < 40:
                    continue
                wseq = dna[ws - 1 : we]
            else:
                we = min(clen, en + 450)
                if i + 1 < len(glist) and glist[i + 1][2] == "-":
                    we = min(we, min(clen, glist[i + 1][0] + 50))
                ws = max(1, en - 50)
                if we - ws + 1 < 40:
                    continue
                wseq = revcomp(dna[ws - 1 : we])
            wid = f"{gid}|{cid}|{i}|{ws}|{we}|{strand}"
            wins.append((wid, wseq))
    return wins


def run_cmscan_file(fa_path: str, tbl_path: str, timeout_sec: float | None = None) -> list[tuple]:
    if not os.path.exists(fa_path) or os.path.getsize(fa_path) == 0:
        return []
    subprocess.run(
        [CMSCAN, "--rfam", "--cut_ga", "--nohmmonly", "--toponly", "--cpu", "1", "--tblout", tbl_path, _CM_PATH, fa_path],
        stdout=subprocess.DEVNULL,
        check=True,
        timeout=timeout_sec,
    )
    hits = []
    with open(tbl_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            ps = line.split()
            if len(ps) < 17 or ps[16] != "!":
                continue
            hits.append((ps[2], ps[1], int(ps[7]), int(ps[8]), float(ps[14]), float(ps[15])))
    return hits


def run_cmscan_safe(
    win_pairs: list[tuple[str, str]],
    fa_p: str,
    tbl_p: str,
    arm_name: str,
    timeout_sec: float,
    skipped_log: list[dict],
) -> list[tuple]:
    """Run cmscan with timeout; if a pathological repeat sequence hangs cmscan, recursively binary-bisect
    so 100% of normal windows are scanned and ONLY the exact hanging window(s) (>25s single-window) are skipped and logged."""
    if not win_pairs:
        return []
    with open(fa_p, "wt", buffering=1 << 20) as f:
        for wid, seq in win_pairs:
            f.write(f">{wid}\n{seq}\n")
    try:
        return run_cmscan_file(fa_p, tbl_p, timeout_sec=timeout_sec)
    except subprocess.TimeoutExpired:
        if len(win_pairs) == 1:
            wid, seq = win_pairs[0]
            skipped_log.append({"arm": arm_name, "wid": wid, "len": len(seq), "timeout_sec": timeout_sec})
            print(f"  [TIMEOUT SKIP] arm={arm_name} wid={wid} len={len(seq)} (>{timeout_sec}s single window)", flush=True)
            return []
        mid = len(win_pairs) // 2
        sub_t = max(25.0, min(timeout_sec * 0.65, max(25.0, len(win_pairs) * 0.02)))
        left = run_cmscan_safe(win_pairs[:mid], fa_p, tbl_p, arm_name, sub_t, skipped_log)
        right = run_cmscan_safe(win_pairs[mid:], fa_p, tbl_p, arm_name, sub_t, skipped_log)
        return left + right


def _scan_one_genome_worker(args: tuple[tuple, dict[str, list[tuple]], str, int]) -> dict:
    """Per-genome worker (no timeout skipping; giant >15,000-gene megabins are fanned across 192 cores separately)."""
    rec, g_by_c, shm_dir, seed_val = args
    gid, loc_type, loc_path, offset, size, is_gz, preloaded = rec
    pid = os.getpid()
    fa_p = os.path.join(shm_dir, f"p{pid}.fa")
    tbl_p = os.path.join(shm_dir, f"p{pid}.tbl")
    rng = random.Random(seed_val)

    if preloaded is not None:
        raw_b = preloaded
    elif loc_type == "file":
        with open(loc_path, "rb") as f:
            raw_b = f.read()
    elif loc_type == "tar_offset":
        with open(loc_path, "rb") as fh:
            fh.seek(offset)
            raw_b = fh.read(size)
    else:
        return {"gid": gid, "n_gen": 0, "n_wins": 0, "bp": 0, "real": [], "shuf": [], "rev": [], "skipped": []}

    all_wins = extract_windows_for_genome(gid, raw_b, is_gz, g_by_c)
    if not all_wins:
        return {"gid": gid, "n_gen": 1, "n_wins": 0, "bp": 0, "real": [], "shuf": [], "rev": [], "skipped": []}

    bp = sum(len(s) for _, s in all_wins)
    skipped_log: list[dict] = []

    def _safe_scan(pairs: list[tuple[str, str]], arm: str) -> list[tuple]:
        if not pairs:
            return []
        with open(fa_p, "wt", buffering=1 << 20) as f:
            for wid, seq in pairs:
                f.write(f">{wid}\n{seq}\n")
        return run_cmscan_file(fa_p, tbl_p, timeout_sec=None)

    h_real = _safe_scan(all_wins, "real")
    shuf_pairs = [(wid, altschul_erickson_dinuc_shuffle(seq, rng)) for wid, seq in all_wins]
    h_shuf = _safe_scan(shuf_pairs, "shuffled_genome")
    del shuf_pairs
    rev_pairs = [(wid, seq[::-1]) for wid, seq in all_wins]
    h_rev = _safe_scan(rev_pairs, "reversed_upstream")
    del rev_pairs

    return {
        "gid": gid, "n_gen": 1, "n_wins": len(all_wins), "bp": bp,
        "real": h_real, "shuf": h_shuf, "rev": h_rev, "skipped": skipped_log,
    }


def _scan_direct_worker(args: tuple[int, list[tuple], dict[str, dict[str, list[tuple]]], str, int]) -> dict:
    """Worker for random-access genomes (tar_offset + file + preloaded bytes):
    Extracts windows -> scans real, shuffled_genome, reversed_upstream sequentially in /dev/shm (peak ~18 MB/worker!)."""
    w_idx, items, genes_sub, shm_dir, seed_base = args
    rng = random.Random(seed_base + w_idx)
    fa_p = os.path.join(shm_dir, f"w{w_idx:03d}.fa")
    tbl_p = os.path.join(shm_dir, f"w{w_idx:03d}.tbl")

    # Open any tar_offset files once per worker
    open_tars: dict[str, object] = {}
    all_wins: list[tuple[str, str]] = []
    n_gen = 0
    total_bp = 0
    try:
        for rec in items:
            gid, loc_type, loc_path, offset, size, is_gz, preloaded = rec
            if preloaded is not None:
                raw_b = preloaded
            elif loc_type == "file":
                with open(loc_path, "rb") as f:
                    raw_b = f.read()
            elif loc_type == "tar_offset":
                fh = open_tars.get(loc_path)
                if fh is None:
                    fh = open(loc_path, "rb")
                    open_tars[loc_path] = fh
                fh.seek(offset)
                raw_b = fh.read(size)
            else:
                continue
            ws = extract_windows_for_genome(gid, raw_b, is_gz, genes_sub.get(gid, {}))
            if ws:
                all_wins.extend(ws)
                total_bp += sum(len(s) for _, s in ws)
            n_gen += 1
    finally:
        for fh in open_tars.values():
            fh.close()

    if not all_wins:
        return {"n_gen": n_gen, "n_wins": 0, "bp": 0, "real": [], "shuf": [], "rev": [], "skipped": [], "t_real": 0.0, "t_shuf": 0.0, "t_rev": 0.0}

    skipped_log: list[dict] = []
    # 1. real (450s bucket timeout -> binary bisect only if pathological sequence hangs cmscan!)
    t0 = time.time()
    h_real = run_cmscan_safe(all_wins, fa_p, tbl_p, "real", 450.0, skipped_log)
    t_real = time.time() - t0

    # 2. shuffled_genome (overwrite same /dev/shm file!)
    t0 = time.time()
    shuf_pairs = [(wid, altschul_erickson_dinuc_shuffle(seq, rng)) for wid, seq in all_wins]
    h_shuf = run_cmscan_safe(shuf_pairs, fa_p, tbl_p, "shuffled_genome", 450.0, skipped_log)
    del shuf_pairs
    t_shuf = time.time() - t0

    # 3. reversed_upstream (overwrite same /dev/shm file!)
    t0 = time.time()
    rev_pairs = [(wid, seq[::-1]) for wid, seq in all_wins]
    h_rev = run_cmscan_safe(rev_pairs, fa_p, tbl_p, "reversed_upstream", 450.0, skipped_log)
    del rev_pairs
    t_rev = time.time() - t0

    for p in (fa_p, tbl_p):
        if os.path.exists(p):
            os.remove(p)

    return {
        "n_gen": n_gen, "n_wins": len(all_wins), "bp": total_bp,
        "real": h_real, "shuf": h_shuf, "rev": h_rev, "skipped": skipped_log,
        "t_real": t_real, "t_shuf": t_shuf, "t_rev": t_rev,
    }


def _extract_atb_one_txz(args: tuple[str, dict[str, str], dict[str, dict[str, list[tuple]]]]) -> tuple[int, list[tuple[str, str]]]:
    """Stream-decompress one ATB .tar.xz and return extracted real windows (compact ~100 MB per archive)."""
    txz_path, fn_to_gid, genes_sub = args
    wins: list[tuple[str, str]] = []
    n_gen = 0
    p = subprocess.Popen(["xz", "-dc", txz_path], stdout=subprocess.PIPE)
    assert p.stdout is not None
    try:
        with tarfile.open(fileobj=p.stdout, mode="r|") as tf:
            for m in tf:
                if not m.isfile():
                    continue
                gid = fn_to_gid.get(m.name) or fn_to_gid.get(os.path.basename(m.name))
                if gid is None:
                    continue
                ef = tf.extractfile(m)
                if ef is None:
                    continue
                ws = extract_windows_for_genome(gid, ef.read(), 0, genes_sub.get(gid, {}))
                wins.extend(ws)
                n_gen += 1
    finally:
        p.stdout.close()
        p.wait()
    return n_gen, wins


def _scan_win_chunk_worker(args: tuple[int, list[tuple[str, str]], str, int]) -> dict:
    """Worker for ATB window chunks: scans real, shuffled_genome, reversed_upstream sequentially in /dev/shm."""
    w_idx, chunk, shm_dir, seed_base = args
    if not chunk:
        return {"n_wins": 0, "bp": 0, "real": [], "shuf": [], "rev": [], "t_real": 0.0, "t_shuf": 0.0, "t_rev": 0.0}
    rng = random.Random(seed_base + w_idx)
    fa_p = os.path.join(shm_dir, f"w{w_idx:03d}.fa")
    tbl_p = os.path.join(shm_dir, f"w{w_idx:03d}.tbl")
    bp = sum(len(s) for _, s in chunk)

    t0 = time.time()
    with open(fa_p, "wt", buffering=1 << 20) as f:
        for wid, seq in chunk:
            f.write(f">{wid}\n{seq}\n")
    h_real = run_cmscan_file(fa_p, tbl_p)
    t_real = time.time() - t0

    t0 = time.time()
    with open(fa_p, "wt", buffering=1 << 20) as f:
        for wid, seq in chunk:
            f.write(f">{wid}\n{altschul_erickson_dinuc_shuffle(seq, rng)}\n")
    h_shuf = run_cmscan_file(fa_p, tbl_p)
    t_shuf = time.time() - t0

    t0 = time.time()
    with open(fa_p, "wt", buffering=1 << 20) as f:
        for wid, seq in chunk:
            f.write(f">{wid}\n{seq[::-1]}\n")
    h_rev = run_cmscan_file(fa_p, tbl_p)
    t_rev = time.time() - t0

    for p in (fa_p, tbl_p):
        if os.path.exists(p):
            os.remove(p)

    return {
        "n_wins": len(chunk), "bp": bp,
        "real": h_real, "shuf": h_shuf, "rev": h_rev,
        "t_real": t_real, "t_shuf": t_shuf, "t_rev": t_rev,
    }


def link_hits(raw_hits: list[tuple], mode: str, genes_by_gid: dict[str, dict[str, list[tuple]]]) -> list[tuple]:
    """Exact frozen Pilot 1 locus dedup + downstream/upstream_gene/far_gene gene linking."""
    best_locus: dict[tuple, tuple] = {}
    for wid, acc, q_from, q_to, bits, ev in raw_hits:
        gid, cid, gi_s, ws_s, we_s, strand = wid.rsplit("|", 5)
        gi, ws, we = int(gi_s), int(ws_s), int(we_s)
        r_start = (ws + q_from - 1) if strand == "+" else (we - q_to + 1)
        r_end = (ws + q_to - 1) if strand == "+" else (we - q_from + 1)
        lkey = (gid, cid, strand, acc, (r_start + r_end) // 60)
        prev = best_locus.get(lkey)
        if prev is None or bits > prev[5]:
            best_locus[lkey] = (gid, cid, gi, strand, acc, bits, ev)

    linked = []
    for gid, cid, gi, strand, acc, bits, _ev in best_locus.values():
        glist = genes_by_gid.get(gid, {}).get(cid)
        if not glist or gi >= len(glist):
            continue
        targets = []
        if mode == "downstream":
            targets.append((glist[gi], 1))
            step = 1 if strand == "+" else -1
            cur_i = gi
            for rank in range(2, 7):
                ni = cur_i + step
                if not (0 <= ni < len(glist)):
                    break
                gn = glist[ni]
                if gn[2] != strand:
                    break
                gap = (gn[0] - glist[cur_i][1]) if strand == "+" else (glist[cur_i][0] - gn[1])
                if gap > 100:
                    break
                targets.append((gn, rank))
                cur_i = ni
        elif mode == "upstream_gene":
            ui = gi + (-1 if strand == "+" else 1)
            if 0 <= ui < len(glist) and glist[ui][2] == strand:
                targets.append((glist[ui], -1))
        elif mode == "far_gene":
            ss = [j for j, gg in enumerate(glist) if gg[2] == strand]
            pos = ss.index(gi)
            if pos + 20 < len(ss):
                targets.append((glist[ss[pos + 20]], 20))
            elif pos - 20 >= 0:
                targets.append((glist[ss[pos - 20]], 20))

        for (_st, _en, _s, edge, fid), rank in targets:
            linked.append((fid, acc, bits, rank, edge, gid))
    return linked


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, required=True)
    args = ap.parse_args()
    shard = args.shard
    t0 = time.time()

    # Use node-local /dev/shm RAMdisk if >= 20 GB free, else job-local scratch folder
    shm_root = Path("/dev/shm")
    if shm_root.exists() and shutil.disk_usage(shm_root).free >= (20 << 30):
        shm_dir = shm_root / f"v96_b4e2_s{shard:02d}_{os.getpid()}"
    else:
        shm_dir = OUT_DIR / f"_tmp_w_s{shard:02d}_{os.getpid()}"
    shm_dir.mkdir(parents=True, exist_ok=True)

    hits_dir = OUT_DIR / "shards_hits"
    hits_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Load shard manifest & shard genes
        man_tbl = pq.read_table(MANIFEST_PQ, filters=[("shard_id", "=", shard)])
        man_rows = man_tbl.to_pylist()
        print(f"[4E-2 shard={shard:02d}] Loaded {len(man_rows):,} genomes from manifest (shm={shm_dir})", flush=True)

        g_dir = OUT_DIR / "shards_genes" / f"shard_id={shard}"
        g_tbl = pq.read_table(g_dir)
        genes_by_gid: dict[str, dict[str, list[tuple]]] = defaultdict(lambda: defaultdict(list))
        for gid, cid, st, en, strand, edge, fid in zip(
            g_tbl["genome_id"].to_pylist(),
            g_tbl["contig"].to_pylist(),
            g_tbl["start_bp"].to_pylist(),
            g_tbl["end_bp"].to_pylist(),
            g_tbl["strand"].to_pylist(),
            g_tbl["is_edge"].to_pylist(),
            g_tbl["fam_id"].to_pylist(),
        ):
            genes_by_gid[gid][cid].append((int(st), int(en), strand, int(edge), fid))
        for gmap in genes_by_gid.values():
            for glist in gmap.values():
                glist.sort(key=lambda x: x[0])
        del g_tbl
        print(f"[4E-2 shard={shard:02d}] Loaded genes for {len(genes_by_gid):,} genomes ({time.time()-t0:.1f}s)", flush=True)

        hits_real: list[tuple] = []
        hits_shuf: list[tuple] = []
        hits_rev: list[tuple] = []
        skipped_windows: list[dict] = []
        giant_fanned_log: list[dict] = []
        n_gen_scanned = 0
        n_wins_total = 0
        total_bp = 0
        seed_base = SEED + shard * 10000

        # Split manifest by loc_type: direct (file/tar_offset/rakpr_zst) vs atb_txz
        direct_rows = [r for r in man_rows if r["loc_type"] in ("file", "tar_offset", "rakpr_zst")]
        atb_rows = [r for r in man_rows if r["loc_type"] == "atb_txz"]

        if direct_rows:
            # Preload RAK-PR bytes once (only Shard 0, 722 small genomes ~250 MB)
            rakpr_bytes: dict[str, bytes] = {}
            rakpr_need = {r["genome_id"] for r in direct_rows if r["loc_type"] == "rakpr_zst"}
            if rakpr_need:
                zst_path = next(r["loc_path"] for r in direct_rows if r["loc_type"] == "rakpr_zst")
                p = subprocess.Popen(["zstd", "-dc", zst_path], stdout=subprocess.PIPE)
                assert p.stdout is not None
                with tarfile.open(fileobj=p.stdout, mode="r|") as tf:
                    for m in tf:
                        if m.isfile() and m.name.endswith(".fna"):
                            gid = os.path.basename(m.name)[:-4]
                            if gid in rakpr_need:
                                ef = tf.extractfile(m)
                                if ef is not None:
                                    rakpr_bytes[gid] = ef.read()
                p.stdout.close()
                p.wait()
                print(f"[4E-2 shard={shard:02d}] Preloaded {len(rakpr_bytes):,}/{len(rakpr_need):,} RAK-PR fna", flush=True)

            # Fan out giant megabins (>15,000 genes, e.g. 525 Mbp / 752,950-gene spire_v1_095_000325879) across ALL 192 cores
            # so ZERO genomes or windows ever hang a single core or get skipped!
            giant_rows = []
            normal_rows = []
            for r in direct_rows:
                gid = r["genome_id"]
                ng = sum(len(gl) for gl in genes_by_gid.get(gid, {}).values())
                if ng > 15000:
                    giant_rows.append((r, ng))
                else:
                    normal_rows.append(r)

            if giant_rows:
                for gidx, (r, ng) in enumerate(giant_rows):
                    gid = r["genome_id"]
                    tg0 = time.time()
                    if r["loc_type"] == "rakpr_zst":
                        raw_b = rakpr_bytes.get(gid, b"")
                    elif r["loc_type"] == "file":
                        raw_b = Path(r["loc_path"]).read_bytes()
                    else:
                        with open(r["loc_path"], "rb") as fh:
                            fh.seek(int(r["offset"]))
                            raw_b = fh.read(int(r["size"]))
                    g_wins = extract_windows_for_genome(gid, raw_b, int(r["is_gz"]), genes_by_gid.get(gid, {}))
                    n_gen_scanned += 1
                    n_w = len(g_wins)
                    if n_w:
                        step = (n_w + N_WORKERS - 1) // N_WORKERS
                        gtasks = [
                            (wi, g_wins[wi * step : (wi + 1) * step], str(shm_dir), seed_base + 500000 + gidx * 200 + wi)
                            for wi in range(N_WORKERS)
                            if wi * step < n_w
                        ]
                        del g_wins
                        with ProcessPoolExecutor(max_workers=len(gtasks)) as ex:
                            for res in ex.map(_scan_win_chunk_worker, gtasks):
                                n_wins_total += res["n_wins"]
                                total_bp += res["bp"]
                                hits_real.extend(res["real"])
                                hits_shuf.extend(res["shuf"])
                                hits_rev.extend(res["rev"])
                    g_sec = round(time.time() - tg0, 2)
                    giant_fanned_log.append({
                        "genome_id": gid,
                        "source_db": r["source_db"],
                        "n_genes": ng,
                        "n_windows": n_w,
                        "compressed_bytes": int(r["size"]),
                        "wall_seconds_192c": g_sec,
                    })
                    print(
                        f"[4E-2 shard={shard:02d}] Giant genome {gid} ({ng:,} genes, {n_w:,} wins) fanned across 192c in {g_sec:.1f}s "
                        f"(real_hits_cum={len(hits_real):,})",
                        flush=True,
                    )

            # Per-genome dynamic scheduling across 192 workers for normal-sized genomes (0 skipped!)
            per_gen_tasks = []
            for idx, r in enumerate(normal_rows):
                gid = r["genome_id"]
                pre = rakpr_bytes.get(gid) if r["loc_type"] == "rakpr_zst" else None
                rec = (gid, r["loc_type"], r["loc_path"], int(r["offset"]), int(r["size"]), int(r["is_gz"]), pre)
                per_gen_tasks.append((rec, genes_by_gid.get(gid, {}), str(shm_dir), seed_base + idx))
            del rakpr_bytes

            n_tot_direct = len(per_gen_tasks)
            done_direct = 0
            with ProcessPoolExecutor(max_workers=min(N_WORKERS, max(1, n_tot_direct))) as ex:
                futs = {ex.submit(_scan_one_genome_worker, t): t[0][0] for t in per_gen_tasks}
                for fut in as_completed(futs):
                    res = fut.result()
                    done_direct += 1
                    n_gen_scanned += res["n_gen"]
                    n_wins_total += res["n_wins"]
                    total_bp += res["bp"]
                    hits_real.extend(res["real"])
                    hits_shuf.extend(res["shuf"])
                    hits_rev.extend(res["rev"])
                    skipped_windows.extend(res.get("skipped", ()))
                    if done_direct % 500 == 0 or done_direct >= n_tot_direct - 3:
                        print(
                            f"[4E-2 shard={shard:02d}] Progress {done_direct:,}/{n_tot_direct:,} genomes "
                            f"({time.time()-t0:.1f}s, real_hits={len(hits_real):,}, skipped={len(skipped_windows)})",
                            flush=True,
                        )

        if atb_rows:
            by_tar: dict[str, dict[str, str]] = defaultdict(dict)
            for r in atb_rows:
                fn = r["member_name"]
                by_tar[r["loc_path"]][fn] = r["genome_id"]
                by_tar[r["loc_path"]][os.path.basename(fn)] = r["genome_id"]

            # Process .tar.xz archives in waves of up to 48 to cap peak RAM (~30 GB) while saturating 192 cores for cmscan
            tar_list = sorted(by_tar.items())
            wave_size = 48
            for w0 in range(0, len(tar_list), wave_size):
                wave = tar_list[w0 : w0 + wave_size]
                ext_tasks = []
                for txz_p, fmap in wave:
                    sub_g = {gid: genes_by_gid[gid] for gid in set(fmap.values()) if gid in genes_by_gid}
                    ext_tasks.append((txz_p, fmap, sub_g))
                wave_wins: list[tuple[str, str]] = []
                with ProcessPoolExecutor(max_workers=min(48, len(ext_tasks))) as ex:
                    for ng, ws in ex.map(_extract_atb_one_txz, ext_tasks):
                        n_gen_scanned += ng
                        wave_wins.extend(ws)
                if not wave_wins:
                    continue
                # Split wave_wins evenly across 192 workers for 192-core cmscan (real + shuf + rev)
                n_w = len(wave_wins)
                step = (n_w + N_WORKERS - 1) // N_WORKERS
                scan_tasks = [
                    (wi, wave_wins[wi * step : (wi + 1) * step], str(shm_dir), seed_base + w0 * 200 + wi)
                    for wi in range(N_WORKERS)
                    if wi * step < n_w
                ]
                del wave_wins
                with ProcessPoolExecutor(max_workers=len(scan_tasks)) as ex:
                    for res in ex.map(_scan_win_chunk_worker, scan_tasks):
                        n_wins_total += res["n_wins"]
                        total_bp += res["bp"]
                        hits_real.extend(res["real"])
                        hits_shuf.extend(res["shuf"])
                        hits_rev.extend(res["rev"])

        # Link all 5 arms using exact frozen Pilot 1 rules
        arm_rows: list[dict] = []
        arm_link_counts = Counter()
        for arm_name, raw_h, mode in (
            ("real", hits_real, "downstream"),
            ("upstream_gene", hits_real, "upstream_gene"),
            ("far_gene", hits_real, "far_gene"),
            ("shuffled_genome", hits_shuf, "downstream"),
            ("reversed_upstream", hits_rev, "downstream"),
        ):
            linked = link_hits(raw_h, mode, genes_by_gid)
            arm_link_counts[arm_name] = len(linked)
            for fid, acc, bits, rank, edge, gid in linked:
                arm_rows.append({
                    "fam_id": fid,
                    "rna_model": acc,
                    "arm": arm_name,
                    "bits": float(bits),
                    "rank": int(rank),
                    "is_edge": int(edge),
                    "genome_id": gid,
                })

        schema = pa.schema([
            ("fam_id", pa.string()),
            ("rna_model", pa.string()),
            ("arm", pa.string()),
            ("bits", pa.float64()),
            ("rank", pa.int16()),
            ("is_edge", pa.int8()),
            ("genome_id", pa.string()),
        ])
        out_pq = hits_dir / f"hits_s{shard:02d}.parquet"
        pq.write_table(pa.Table.from_pylist(arm_rows, schema=schema), out_pq, compression="zstd")

        st = {
            "shard": shard,
            "wall_seconds": round(time.time() - t0, 2),
            "n_manifest_genomes": len(man_rows),
            "n_genomes_scanned": n_gen_scanned,
            "n_windows": n_wins_total,
            "total_mbp": round(total_bp / 1e6, 2),
            "raw_ga_hits": {"real": len(hits_real), "shuffled_genome": len(hits_shuf), "reversed_upstream": len(hits_rev)},
            "linked_rows_by_arm": dict(arm_link_counts),
            "giant_genomes_fanned_192c": giant_fanned_log,
            "skipped_timeout_windows": skipped_windows,
            "out_parquet_bytes": out_pq.stat().st_size,
        }
        (hits_dir / f"stats_s{shard:02d}.json").write_text(json.dumps(st, indent=2) + "\n")
        print(f"[4E-2 shard={shard:02d}] DONE: {json.dumps(st)}", flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
