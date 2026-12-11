#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S1 Step 02b (16-Shard DIAMOND blastp --ultra-sensitive -e 1e-3 Homology Check):
Runs `diamond blastp --ultra-sensitive -e 1e-3 --max-target-seqs 2000` for shard S (0..15) against ALL candidate
families (`s1_cand_reps.dmnd`), streaming hits directly in Python and keeping ONLY exact candidate pairs
present in `pairs_q_{S:02d}.parquet` (zero huge raw TSV written to disk!).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
S1_WORK = CTX_DIR / "s1_same_position/work"
Q_DIR = S1_WORK / "dmnd_q_shards"
OUT_DIR = S1_WORK / "dmnd_hits"
DIAMOND = "/project/k10018/sw/envs/diamond-2.1.11/bin/diamond"


def main() -> None:
    s = int(sys.argv[1])
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    q_faa = Q_DIR / f"q_{s:02d}.faa"
    p_pq = Q_DIR / f"pairs_q_{s:02d}.parquet"
    dmnd_db = S1_WORK / "s1_cand_reps.dmnd"
    assert q_faa.exists() and p_pq.exists() and dmnd_db.exists()

    # Load exact directed candidate partner sets per query in this shard (~3M edges -> ~300 MB RAM!)
    pt = pq.read_table(p_pq)
    want: dict[str, set[str]] = defaultdict(set)
    for q, t in zip(pt["q_id"].to_pylist(), pt["t_id"].to_pylist()):
        want[q].add(t)
    del pt
    print(f"[S1 02b s{s:02d}] Loaded {len(want):,} query partner sets ({time.time()-t0:.1f}s)", flush=True)

    # Process q_{s:02d}.faa in 15,000-query sub-batches so DIAMOND temp files in /dev/shm stay < 8 GB (never OOS!)
    import shutil
    dmnd_tmp = Path(f"/dev/shm/dmnd_s{s:02d}_{os.getpid()}")
    dmnd_tmp.mkdir(parents=True, exist_ok=True)
    batch_faa = dmnd_tmp / "batch.faa"
    BATCH_SEQS = 15000

    best_hit: dict[tuple[str, str], tuple[float, float]] = {}  # (fam_a_id, fam_b_id) -> (min_evalue, max_pident)
    n_streamed = 0
    n_batches = 0

    def run_batch(b_path: Path) -> None:
        nonlocal n_streamed
        b_tmp = dmnd_tmp / "tmp"
        shutil.rmtree(b_tmp, ignore_errors=True)
        b_tmp.mkdir(parents=True, exist_ok=True)
        cmd = [
            DIAMOND, "blastp",
            "-q", str(b_path),
            "-d", str(dmnd_db),
            "--ultra-sensitive",
            "-e", "1e-3",
            "--max-target-seqs", "1000",
            "--block-size", "0.5",
            "--index-chunks", "2",
            "--tmpdir", str(b_tmp),
            "--threads", "128",
            "--outfmt", "6", "qseqid", "sseqid", "evalue", "pident",
            "--quiet",
        ]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=4 << 20)
        assert proc.stdout is not None
        for line in proc.stdout:
            n_streamed += 1
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 4:
                continue
            q, t = ps[0], ps[1]
            ts = want.get(q)
            if ts is None or t not in ts:
                continue
            ev = float(ps[2])
            pi = float(ps[3])
            key = (q, t) if q < t else (t, q)
            prev = best_hit.get(key)
            if prev is None or ev < prev[0] or (ev == prev[0] and pi > prev[1]):
                best_hit[key] = (ev, pi)
        proc.stdout.close()
        rc = proc.wait()
        assert rc == 0, f"DIAMOND exited with code {rc}"
        shutil.rmtree(b_tmp, ignore_errors=True)

    try:
        buf_lines: list[bytes] = []
        n_in_buf = 0
        with open(q_faa, "rb", buffering=16 << 20) as fin:
            while True:
                h = fin.readline()
                if not h:
                    break
                seq = fin.readline()
                if not h.startswith(b">") or not seq:
                    continue
                buf_lines.append(h)
                buf_lines.append(seq)
                n_in_buf += 1
                if n_in_buf >= BATCH_SEQS:
                    batch_faa.write_bytes(b"".join(buf_lines))
                    n_batches += 1
                    run_batch(batch_faa)
                    if n_batches % 5 == 0:
                        print(f"[S1 02b s{s:02d}] batch {n_batches} done: streamed={n_streamed:,}, matched={len(best_hit):,} ({time.time()-t0:.1f}s)", flush=True)
                    buf_lines.clear()
                    n_in_buf = 0
        if n_in_buf > 0:
            batch_faa.write_bytes(b"".join(buf_lines))
            n_batches += 1
            run_batch(batch_faa)
            buf_lines.clear()
    finally:
        shutil.rmtree(dmnd_tmp, ignore_errors=True)

    out_pq = OUT_DIR / f"dmnd_s{s:02d}.parquet"
    fa, fb, evs, pis = [], [], [], []
    for (a, b), (ev, pi) in best_hit.items():
        fa.append(a)
        fb.append(b)
        evs.append(ev)
        pis.append(pi)
    pq.write_table(
        pa.table({
            "fam_a_id": pa.array(fa, type=pa.string()),
            "fam_b_id": pa.array(fb, type=pa.string()),
            "dmnd_evalue": pa.array(evs, type=pa.float64()),
            "dmnd_pident": pa.array(pis, type=pa.float32()),
        }),
        out_pq,
        compression="zstd",
    )
    rec = {
        "shard": s,
        "wall_seconds": round(time.time() - t0, 2),
        "n_streamed_hits": n_streamed,
        "n_matched_cand_pairs": len(best_hit),
    }
    with open(OUT_DIR / f"receipt_s{s:02d}.json", "w") as f:
        json.dump(rec, f)
    print(f"DONE S1 02b shard {s:02d}: {rec}", flush=True)


if __name__ == "__main__":
    main()
