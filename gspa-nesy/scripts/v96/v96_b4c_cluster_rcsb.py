#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4C — Cluster RCSB reviewed prokaryotic enzymes at <30% seq id & precompute fsdb_sprot217k seq-id exclusions."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import subprocess
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4c_multidom"
CAND_TSV = OUT_DIR / "b4c_rcsb_sprot_prok_candidates.tsv"
FSDB_SPROT = ROOT / "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k"
FOLDSEEK_SIF = Path("/project/k10018/sw/images/eq-annot/foldseek.sif")
MMSEQS_SIF = Path("/project/k10018/sw/images/eq-annot/mmseqs2.sif")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur = None
    buf: list[str] = []
    with open(path) as f:
        for ln in f:
            if ln.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = ln[1:].strip().split()[0]
                buf = []
            else:
                buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def main() -> None:
    t0 = time.time()
    work_tmp = Path(os.environ["WORK_TMP"])
    work_tmp.mkdir(parents=True, exist_ok=True)

    # 1. Dump exact AA sequences of all 217k entries in fsdb_sprot217k
    sprot_faa = work_tmp / "fsdb_sprot217k.faa"
    subprocess.run([
        "singularity", "exec",
        "--bind", "/scratch/project/k10018:/scratch/project/k10018",
        str(FOLDSEEK_SIF),
        "foldseek", "convert2fasta", str(FSDB_SPROT), str(sprot_faa),
    ], check=True)
    sprot_seqs = parse_fasta(sprot_faa)
    print(f"Loaded {len(sprot_seqs):,} AA sequences from fsdb_sprot217k", flush=True)

    # 2. Load RCSB prokaryotic candidates (aa_len >= 250, present in fsdb_sprot217k AA fasta)
    cands: dict[str, dict] = {}
    with open(CAND_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["uniprot_acc"]
            if int(r["aa_len"]) >= 250 and acc in sprot_seqs:
                cands[acc] = r
    print(f"Candidates with aa_len>=250 & AA in fsdb_sprot217k: {len(cands):,}", flush=True)

    cand_faa = work_tmp / "cand.faa"
    with open(cand_faa, "wt") as f:
        for acc in sorted(cands):
            f.write(f">{acc}\n{sprot_seqs[acc]}\n")

    # 3. Cluster candidates at 30% sequence identity so benchmark queries are mutually independent (<30% id)
    clu_pref = work_tmp / "clu30"
    clu_tmp = work_tmp / "clu_tmp"
    clu_tmp.mkdir(exist_ok=True)
    subprocess.run([
        "singularity", "exec",
        "--bind", "/scratch/project/k10018:/scratch/project/k10018",
        str(MMSEQS_SIF),
        "mmseqs", "easy-cluster", str(cand_faa), str(clu_pref), str(clu_tmp),
        "--min-seq-id", "0.30", "-c", "0.5", "--cov-mode", "0", "--threads", "64", "-v", "1",
    ], check=True)

    clusters: dict[str, list[str]] = defaultdict(list)
    with open(work_tmp / "clu30_cluster.tsv") as f:
        for ln in f:
            rep, mem = ln.rstrip("\n").split("\t")[:2]
            clusters[rep].append(mem)

    # Pick 1 deterministic best representative per cluster (prefer single-EC3, highest pdb_cov, longest aa_len)
    nr_rows = []
    for rep, mems in sorted(clusters.items()):
        mems_sorted = sorted(
            mems,
            key=lambda a: (
                int(cands[a]["n_ec3"]) != 1,
                -float(cands[a]["pdb_cov"]),
                -int(cands[a]["aa_len"]),
                a,
            ),
        )
        best = cands[mems_sorted[0]]
        row = dict(best)
        row["cluster_size"] = len(mems)
        nr_rows.append(row)

    nr_rows.sort(key=lambda r: r["uniprot_acc"])
    nr_tsv = OUT_DIR / "b4c_rcsb_nr30_targets.tsv"
    with open(nr_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(nr_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(nr_rows)

    # 4. Run sensitive mmseqs easy-search (-s 7.5, -e 1e-3, --max-seqs 2000) of nr30 queries vs ALL fsdb_sprot217k
    nr_faa = work_tmp / "nr30.faa"
    with open(nr_faa, "wt") as f:
        for r in nr_rows:
            acc = r["uniprot_acc"]
            f.write(f">{acc}\n{sprot_seqs[acc]}\n")

    mm_out = work_tmp / "nr30_vs_sprot_seqid.tsv"
    mm_tmp = work_tmp / "mm_tmp"
    mm_tmp.mkdir(exist_ok=True)
    subprocess.run([
        "singularity", "exec",
        "--bind", "/scratch/project/k10018:/scratch/project/k10018",
        str(MMSEQS_SIF),
        "mmseqs", "easy-search", str(nr_faa), str(sprot_faa), str(mm_out), str(mm_tmp),
        "-s", "7.5", "-e", "1e-3", "--max-seqs", "2000", "--threads", "64",
        "--format-output", "query,target,fident,evalue,qcov,tcov", "-v", "1",
    ], check=True)

    # Save ALL pairs with sequence fident >= 0.25 (gives exact exclusion sets for >=30% and >=50% + margin!)
    excl_gz = OUT_DIR / "b4c_seq_id_exclusions.tsv.gz"
    n_ge30 = 0
    n_ge50 = 0
    n_rows_saved = 0
    with open(mm_out) as fin, gzip.open(excl_gz, "wt") as fout:
        fout.write("query_acc\ttarget_acc\tseq_fident\tevalue\tqcov\ttcov\n")
        for ln in fin:
            ps = ln.rstrip("\n").split("\t")
            fi = float(ps[2])
            if fi > 1.0:
                fi /= 100.0
            if fi >= 0.25 or ps[0] == ps[1]:
                fout.write(f"{ps[0]}\t{ps[1]}\t{fi:.4f}\t{ps[3]}\t{ps[4]}\t{ps[5]}\n")
                n_rows_saved += 1
                if fi >= 0.30 or ps[0] == ps[1]:
                    n_ge30 += 1
                if fi >= 0.50 or ps[0] == ps[1]:
                    n_ge50 += 1

    summary = {
        "wall_seconds": round(time.time() - t0, 2),
        "n_candidates_ge250": len(cands),
        "n_nr30_clusters": len(nr_rows),
        "n_nr30_single_ec3": sum(1 for r in nr_rows if int(r["n_ec3"]) == 1),
        "n_nr30_len_ge300": sum(1 for r in nr_rows if int(r["aa_len"]) >= 300),
        "n_unique_pdb_ids": len({r["pdb_id"] for r in nr_rows}),
        "seq_excl_pairs_ge25": n_rows_saved,
        "seq_excl_pairs_ge30": n_ge30,
        "seq_excl_pairs_ge50": n_ge50,
        "nr_tsv_sha256": sha256_file(nr_tsv),
        "excl_gz_sha256": sha256_file(excl_gz),
    }
    (OUT_DIR / "b4c_nr30_prep_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
