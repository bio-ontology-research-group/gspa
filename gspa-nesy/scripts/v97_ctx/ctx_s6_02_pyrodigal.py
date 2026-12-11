#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Step 02 (Label-Free Streaming Pyrodigal across 32 Shards):
For shard S in 0..31 (~2,533 HQ genomes across ~31 .tar.xz archives per shard; 81,083 HQ genomes across
ALL 882 named ATB species with >= 20 HQ genomes):
  - Streams each .tar.xz archive directly via `tar -xOf` / Python tarfile in memory (zero unpacked .fna left on scratch).
  - Calls ORFs in parallel across workers using Pyrodigal (single-genome mode, closed=False).
  - Deduplicates amino-acid sequences within shard by exact 128-bit MD5 (`aa_md5`), slashing protein volume ~15x!
  - Writes compact per-shard:
      * s6_within_species/work/genecalls/shard_{S:02d}_genes.parquet
          (sample, species, contig_idx, contig_len_genes, pos_in_contig, start_bp, end_bp, strand, aa_len, aa_md5)
      * s6_within_species/work/genecalls/shard_{S:02d}_uniq_prots.faa.gz  (>{aa_md5}\n{aa_seq})
      * s6_within_species/work/genecalls/shard_{S:02d}_receipt.json
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pyrodigal

ATB_ARCH = Path("/project/k10018/allthebacteria/archives")
S6_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s6_within_species/work")
OUT_DIR = S6_WORK / "genecalls"


def parse_fasta_bytes(raw: bytes) -> list[tuple[str, bytes]]:
    seqs: list[tuple[str, bytes]] = []
    name = ""
    chunks: list[bytes] = []
    for line in raw.splitlines():
        if line.startswith(b">"):
            if name and chunks:
                seqs.append((name, b"".join(chunks)))
            name = line[1:].split()[0].decode("ascii", errors="replace")
            chunks = []
        else:
            s = line.strip()
            if s:
                chunks.append(s)
    if name and chunks:
        seqs.append((name, b"".join(chunks)))
    return seqs


def process_archive_worker(args: tuple[str, list[tuple[str, str, str]]]) -> tuple[str, list[tuple], dict[str, str], dict[str, int]]:
    """Stream one .tar.xz archive, extract only target genomes, call genes with Pyrodigal."""
    tar_xz, targets = args  # targets: [(sample, species, filename_in_tar_xz)]
    want = {}
    for samp, sp, fn in targets:
        want[fn] = (samp, sp)
        want[fn.lstrip("./")] = (samp, sp)
        want[os.path.basename(fn)] = (samp, sp)

    arch_path = ATB_ARCH / tar_xz
    genes_rows: list[tuple] = []
    uniq_prots: dict[str, str] = {}
    n_found = 0
    n_genes = 0
    n_contigs = 0

    # Stream tar.xz via xz -dc (fast native C decompressor) into tarfile stream mode
    proc = subprocess.Popen(["xz", "-dc", str(arch_path)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=4 << 20)
    assert proc.stdout is not None
    try:
        with tarfile.open(fileobj=proc.stdout, mode="r|") as tf:
            for member in tf:
                if not member.isfile():
                    continue
                mname = member.name.lstrip("./")
                hit = want.get(member.name) or want.get(mname) or want.get(os.path.basename(mname))
                if hit is None:
                    continue
                samp, sp = hit
                fobj = tf.extractfile(member)
                if fobj is None:
                    continue
                raw = fobj.read()
                if member.name.endswith(".gz"):
                    raw = gzip.decompress(raw)
                contigs = parse_fasta_bytes(raw)
                if not contigs:
                    continue
                n_found += 1
                total_bp = sum(len(s) for _, s in contigs)
                if total_bp < 20000:
                    gf = pyrodigal.GeneFinder(meta=True)
                else:
                    gf = pyrodigal.GeneFinder(meta=False)
                    gf.train(*(s for _, s in contigs))

                for c_idx, (_cname, cseq) in enumerate(contigs):
                    if len(cseq) < 100:
                        continue
                    pred_genes = gf.find_genes(cseq)
                    clen = len(pred_genes)
                    if clen == 0:
                        continue
                    n_contigs += 1
                    for pos, g in enumerate(pred_genes):
                        aa = g.translate(include_stop=False)
                        if not aa:
                            continue
                        md5 = hashlib.md5(aa.encode("ascii")).hexdigest()
                        if md5 not in uniq_prots:
                            uniq_prots[md5] = aa
                        strand = "+" if g.strand > 0 else "-"
                        genes_rows.append((samp, sp, c_idx, clen, pos, int(g.begin), int(g.end), strand, len(aa), md5))
                        n_genes += 1
    finally:
        try:
            proc.stdout.close()
        except Exception:
            pass
        proc.wait()

    return tar_xz, genes_rows, uniq_prots, {
        "n_targets": len(targets),
        "n_found": n_found,
        "n_contigs": n_contigs,
        "n_genes": n_genes,
        "n_uniq_prots": len(uniq_prots),
    }


def main() -> None:
    shard_id = int(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 32
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    sel = pq.read_table(S6_WORK / "s6_selected_genomes.parquet")
    sids = sel["shard_id"].to_pylist()
    samps = sel["sample"].to_pylist()
    sps = sel["species"].to_pylist()
    tars = sel["tar_xz"].to_pylist()
    fns = sel["filename_in_tar_xz"].to_pylist()

    by_tar: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for sid, samp, sp, tar_xz, fn in zip(sids, samps, sps, tars, fns):
        if sid == shard_id:
            by_tar[tar_xz].append((samp, sp, fn))

    tasks = sorted(by_tar.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    n_target_genomes = sum(len(v) for _, v in tasks)
    print(f"[s6_02 shard {shard_id:02d}] {n_target_genomes:,} genomes across {len(tasks)} archives (workers={workers})", flush=True)

    all_genes: list[tuple] = []
    all_uniq: dict[str, str] = {}
    tot_found = 0
    tot_contigs = 0
    tot_genes = 0

    with ProcessPoolExecutor(max_workers=min(workers, max(1, len(tasks)))) as ex:
        futs = [ex.submit(process_archive_worker, task) for task in tasks]
        for idx, fut in enumerate(as_completed(futs), 1):
            tar_xz, g_rows, u_prots, st = fut.result()
            all_genes.extend(g_rows)
            all_uniq.update(u_prots)
            tot_found += st["n_found"]
            tot_contigs += st["n_contigs"]
            tot_genes += st["n_genes"]
            if idx % 5 == 0 or idx == len(tasks):
                print(
                    f"  [{idx}/{len(tasks)}] {tar_xz}: found {st['n_found']}/{st['n_targets']}, "
                    f"cum_genes={tot_genes:,}, cum_uniq_md5={len(all_uniq):,} ({time.time()-t0:.1f}s)",
                    flush=True,
                )

    # Write genes parquet
    g_pq = OUT_DIR / f"shard_{shard_id:02d}_genes.parquet"
    tbl = pa.table({
        "sample": pa.array([r[0] for r in all_genes], type=pa.string()),
        "species": pa.array([r[1] for r in all_genes], type=pa.string()),
        "contig_idx": pa.array([r[2] for r in all_genes], type=pa.int32()),
        "contig_len_genes": pa.array([r[3] for r in all_genes], type=pa.int32()),
        "pos_in_contig": pa.array([r[4] for r in all_genes], type=pa.int32()),
        "start_bp": pa.array([r[5] for r in all_genes], type=pa.int32()),
        "end_bp": pa.array([r[6] for r in all_genes], type=pa.int32()),
        "strand": pa.array([r[7] for r in all_genes], type=pa.string()),
        "aa_len": pa.array([r[8] for r in all_genes], type=pa.int32()),
        "aa_md5": pa.array([r[9] for r in all_genes], type=pa.string()),
    })
    pq.write_table(tbl, g_pq, compression="zstd")

    # Write deduplicated unique protein FASTA
    faa_gz = OUT_DIR / f"shard_{shard_id:02d}_uniq_prots.faa.gz"
    with gzip.open(faa_gz, "wt", compresslevel=3) as f:
        for md5, aa in all_uniq.items():
            f.write(f">{md5}\n{aa}\n")

    rec = {
        "shard_id": shard_id,
        "wall_seconds": round(time.time() - t0, 2),
        "n_archives": len(tasks),
        "n_target_genomes": n_target_genomes,
        "n_found_genomes": tot_found,
        "n_missing_genomes": n_target_genomes - tot_found,
        "n_contigs": tot_contigs,
        "n_genes": tot_genes,
        "n_uniq_aa_md5": len(all_uniq),
        "dedup_ratio": round(tot_genes / max(1, len(all_uniq)), 2),
    }
    with open(OUT_DIR / f"shard_{shard_id:02d}_receipt.json", "w") as f:
        json.dump(rec, f, indent=2)
    print(f"DONE s6_02 shard {shard_id:02d} in {rec['wall_seconds']}s: {rec}", flush=True)


if __name__ == "__main__":
    main()
