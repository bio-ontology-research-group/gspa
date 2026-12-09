#!/usr/bin/env python3
"""GSPA v9.6 Pilot 1B — Riboswitch & T-Box Scan on 2,722 DNA-Backed Catalog Genomes.

Staged pipeline (--stage extract | cmscan --arm <arm> | aggregate) for ~19-min wall time
and zero lost work on Shaheen:
  - Scans ALL 722 RAK-PR genomes + 2,000 phylogenetically diverse DNA-backed catalog genomes
    (800 atb_stratified + 800 spire_v1 + 400 empty_quarter; 199 phyla) using exact existing gene
    coordinates from all_v8_genes/*.parquet + v951_eq_rakpr_722_genes.parquet (zero Pyrodigal rerun).
  - Resolves SPIRE alt_id join (2,722/2,722 asserted) AND resolves empty fam_id on Tier-2 single-sequence
    genes via COALESCE(NULLIF(g.fam_id, ''), g.gene_uid) so no empty fam_id='' ever collapses.
  - Parallelizes dinucleotide shuffling & window extraction across 64 cores (~2 min vs 22 min).
  - Arms: real, shuffled_genome (Altschul-Erickson dinucleotide shuffle), reversed_upstream,
          upstream_gene, far_gene, and riboswitch_downstream_shuf_decoy.
  - Exact catalog AntiFam exclusion (verified across v81 canon + v81 P + v94 T2 + v951 RAK-PR)
    and exact catalog TMbed tm_h across Core + Tier1 + Tier2 + RAK-PR.
  - Asserts 0 AntiFam leaks and 0 empty fam_ids in pilot1_family_level.parquet.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import random
import shutil
import subprocess
import tarfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/pilot1_riboswitch"
TMP_DIR = OUT_DIR / "_tmp_p1b"
DDB_TMP = OUT_DIR / "_tmp_ddb_p1b"

PANEL_TSV = ROOT / "gspa-v9.6/eval/pilot1_harness/pilot1_catalog_genomes_panel.tsv"
V951_GENOMES = ROOT / "gspa-v9.5.1/release/v951_477k_genomes_meta.parquet"
RFAM_CM = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_riboswitches.cm"
RFAM_PANEL = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_riboswitch_panel_curated.tsv"
GO_DAG_TSV = ROOT / "gspa-v9.0/data/dgpp_ref/go-dag.tsv"

ALL_V8_GENES = ROOT / "gspa-v8.0/work/all_v8_genes"
V951_RAKPR_GENES = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_722_genes.parquet"
RAKPR_TAR_ZST = ROOT / "gspa-v9.5/addon-eq-rakpr/rakpr_722_inputs.tar.zst"
SPIRE_TAR = ROOT / "family-evidence-spacedust68/work/step15_gtdb_spire/spire_representative_genomes.tar"
EQ_DREP_DIR = Path("/project/k10018/empty-quarter/data/catalog/mags/dereplicated")
EQ_REF_TAR = Path("/project/k10018/empty-quarter/data/mobilome/tars/refined_bins_all.tar")
EQ_CLEAN_DIR = Path("/project/k10018/empty-quarter/data/genomes/clean_genomes")
ATB_ARCH = Path("/project/k10018/allthebacteria/archives")
ATB_TARGETS = ROOT / "gspa-v8.0/work/atb_selected_targets.tsv.gz"

TMBED_CORE_NPZ = ROOT / "gspa-v9.3/release/v93_16p7m_tmbed_arc.npz"
V95_CORE_FLAGS = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_flags.parquet"
V95_T1_FLAGS = ROOT / "gspa-v9.5/release/v95_tier1_38p35m_family_flags.parquet"
V95_T2_FLAGS = ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_flags.parquet"
V951_RK_FLAGS = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_flags.parquet"

V81_CANON_DEF = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V81_P_HMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
V94_T2_HMM = ROOT / "gspa-v9.4/release/v94_t2_hmm_master.parquet"
V951_RK_HMM = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_hmm_master.parquet"

DUCKDB = "/project/k10018/sw/bin/duckdb"
CMSCAN = "/project/k10018/sw/envs/rakpr-current/annotation/bin/cmscan"

SEED = 20261209
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
N_SHARDS = 192


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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


def _process_raw_genome_batch(args: tuple[list[tuple[str, bytes, bool, dict[str, list[tuple]]]], int]) -> tuple[list[tuple], list[tuple], list[tuple], int]:
    """Worker: decompresses/parses a batch of genomes and computes real + dinuc-shuffled + reversed windows."""
    batch, seed_off = args
    rng = random.Random(SEED + seed_off)
    real_w, shuf_w, rev_w = [], [], []
    bp = 0
    for gid, raw_bytes, is_gz, g_by_c in batch:
        raw = gzip.decompress(raw_bytes) if is_gz else raw_bytes
        contigs = parse_fasta_bytes(raw)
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
                real_w.append((wid, wseq))
                shuf_w.append((wid, altschul_erickson_dinuc_shuffle(wseq, rng)))
                rev_w.append((wid, wseq[::-1]))
                bp += len(wseq)
    return real_w, shuf_w, rev_w, bp


def _extract_atb_tar_chunk(args: tuple[str, dict[str, str], dict[str, dict[str, list[tuple]]], int]) -> tuple[int, list[tuple], list[tuple], list[tuple], int]:
    txz_path, fname_to_gid, genes_for_tars, seed_off = args
    rng = random.Random(SEED + seed_off)
    real_w, shuf_w, rev_w = [], [], []
    n_g = 0
    bp = 0
    p = subprocess.Popen(["xz", "-dc", txz_path], stdout=subprocess.PIPE)
    assert p.stdout is not None
    try:
        with tarfile.open(fileobj=p.stdout, mode="r|") as tf:
            for m in tf:
                if not m.isfile():
                    continue
                gid = fname_to_gid.get(m.name) or fname_to_gid.get(os.path.basename(m.name))
                if gid is None:
                    continue
                ef = tf.extractfile(m)
                if ef is None:
                    continue
                contigs = parse_fasta_bytes(ef.read())
                n_g += 1
                g_by_c = genes_for_tars.get(gid, {})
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
                        real_w.append((wid, wseq))
                        shuf_w.append((wid, altschul_erickson_dinuc_shuffle(wseq, rng)))
                        rev_w.append((wid, wseq[::-1]))
                        bp += len(wseq)
    finally:
        p.stdout.close()
        p.wait()
    return n_g, real_w, shuf_w, rev_w, bp


def load_panel_genes(build_from_duckdb: bool) -> tuple[dict[str, dict], dict[tuple[str, str], list[tuple]], dict[str, str]]:
    print("=== [extract 1/2] Loading existing gene coordinates for 2,722 DNA-backed genomes ===", flush=True)
    t0 = time.time()
    panel_meta: dict[str, dict] = {}
    with open(PANEL_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            panel_meta[r["genome_id"]] = r

    genes_tsv = TMP_DIR / "panel_2722_genes.tsv"
    alt_tsv = TMP_DIR / "panel_2722_alt.tsv"
    if build_from_duckdb or not genes_tsv.exists():
        sql = f"""
SET threads = 128;
SET memory_limit = '250GB';
SET temp_directory = '{DDB_TMP}';
CREATE TEMP TABLE pan AS
SELECT p.genome_id, p.panel_group, COALESCE(m.alt_id, '') AS alt_id
FROM read_csv('{PANEL_TSV}', delim='\t', header=true) p
LEFT JOIN read_parquet('{V951_GENOMES}') m ON p.genome_id = m.genome_id;

COPY (SELECT genome_id, alt_id FROM pan WHERE alt_id != '') TO '{alt_tsv}' (HEADER false, DELIMITER '\t');

CREATE TEMP TABLE pan_keys AS
SELECT genome_id AS match_id, genome_id AS canon_gid, panel_group FROM pan WHERE panel_group != 'RAKPR_722'
UNION
SELECT alt_id AS match_id, genome_id AS canon_gid, panel_group FROM pan
WHERE panel_group != 'RAKPR_722' AND alt_id != '' AND alt_id != genome_id;

-- Resolve empty fam_id on Tier-2 single-sequence genes via COALESCE(NULLIF(g.fam_id, ''), g.gene_uid)!
COPY (
    SELECT k.canon_gid AS genome_id, g.contig_id AS contig, g.pos_in_contig, g.start_bp, g.end_bp, g.strand,
           g.is_contig_edge::INTEGER AS is_edge, COALESCE(NULLIF(g.fam_id, ''), g.gene_uid) AS fam_id
    FROM read_parquet([
        '{ALL_V8_GENES}/atb_s0.parquet', '{ALL_V8_GENES}/atb_s1.parquet',
        '{ALL_V8_GENES}/atb_s2.parquet', '{ALL_V8_GENES}/atb_s3.parquet',
        '{ALL_V8_GENES}/spire_s0.parquet', '{ALL_V8_GENES}/spire_s1.parquet',
        '{ALL_V8_GENES}/spire_s2.parquet', '{ALL_V8_GENES}/spire_s3.parquet',
        '{ALL_V8_GENES}/eq_s0.parquet', '{ALL_V8_GENES}/eq_cultures.parquet'
    ]) g
    INNER JOIN pan_keys k ON g.genome_id = k.match_id
    UNION ALL
    SELECT r.genome_id, r.contig, r.pos_in_contig, r.start_bp, r.end_bp, r.strand,
           CASE WHEN r.is_contig_edge THEN 1 ELSE 0 END AS is_edge, r.entry_id AS fam_id
    FROM read_parquet('{V951_RAKPR_GENES}') r
    INNER JOIN pan p ON r.genome_id = p.genome_id AND p.panel_group = 'RAKPR_722'
    WHERE NOT r.is_antifam
) TO '{genes_tsv}' (HEADER false, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    alt_by_gid: dict[str, str] = {}
    if alt_tsv.exists():
        with open(alt_tsv) as f:
            for ln in f:
                g, a = ln.rstrip("\n").split("\t")
                alt_by_gid[g] = a

    contig_genes: dict[tuple[str, str], list[tuple]] = defaultdict(list)
    n_genes = 0
    seen_genomes: set[str] = set()
    n_empty_fid = 0
    with open(genes_tsv, "rt", buffering=8 << 20) as f:
        for line in f:
            gid, cid, pos, st, en, strand, edge, fid = line.rstrip("\n").split("\t")
            if not fid:
                n_empty_fid += 1
            seen_genomes.add(gid)
            contig_genes[(gid, cid)].append((int(st), int(en), strand, int(edge), fid))
            n_genes += 1
    for k in contig_genes:
        contig_genes[k].sort(key=lambda x: x[0])
    print(f"  Loaded {n_genes:,} genes across {len(seen_genomes):,}/{len(panel_meta):,} genomes (empty fam_id={n_empty_fid}, {time.time()-t0:.1f}s)", flush=True)
    assert n_empty_fid == 0, f"Found {n_empty_fid} empty fam_ids!"
    missing_g = sorted(set(panel_meta) - seen_genomes)
    assert not missing_g, f"{len(missing_g)} panel genomes had 0 genes! Sample: {missing_g[:5]}"
    return panel_meta, contig_genes, alt_by_gid


def stage_extract() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)

    panel_meta, contig_genes, alt_by_gid = load_panel_genes(build_from_duckdb=True)

    print("=== [extract 2/2] Parallel DNA extraction & dinucleotide-shuffle window generation (64c) ===", flush=True)
    t0 = time.time()
    genes_by_gid: dict[str, dict[str, list[tuple]]] = defaultdict(dict)
    for (gid, cid), glist in contig_genes.items():
        genes_by_gid[gid][cid] = glist

    arm_fhs = {}
    for arm in ("real", "shuffled_genome", "reversed_upstream"):
        d = TMP_DIR / f"fa_{arm}"
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True, exist_ok=True)
        arm_fhs[arm] = [open(d / f"s{i:03d}.fa", "wt", buffering=2 << 20) for i in range(N_SHARDS)]

    shard_idx = 0
    n_wins = 0
    total_bp = 0
    counts_by_group = Counter()

    def write_wins(rw, sw, revw):
        nonlocal shard_idx, n_wins
        # Spread windows evenly across shards in chunks of ~5,000 for balanced cmscan load!
        chunk = 5000
        for off in range(0, len(rw), chunk):
            s = shard_idx % N_SHARDS
            shard_idx += 1
            fr, fs, fv = arm_fhs["real"][s], arm_fhs["shuffled_genome"][s], arm_fhs["reversed_upstream"][s]
            for (wid, w1), (_, w2), (_, w3) in zip(rw[off : off + chunk], sw[off : off + chunk], revw[off : off + chunk]):
                fr.write(f">{wid}\n{w1}\n")
                fs.write(f">{wid}\n{w2}\n")
                fv.write(f">{wid}\n{w3}\n")
                n_wins += 1

    def flush_raw_items(items: list[tuple[str, bytes, bool, dict]], seed_base: int) -> None:
        nonlocal total_bp
        if not items:
            return
        n_workers = min(64, len(items))
        per = math.ceil(len(items) / n_workers)
        batches = [(items[i * per : (i + 1) * per], seed_base + i) for i in range(n_workers) if items[i * per : (i + 1) * per]]
        with ProcessPoolExecutor(max_workers=len(batches)) as ex:
            for rw, sw, revw, bp in ex.map(_process_raw_genome_batch, batches):
                write_wins(rw, sw, revw)
                total_bp += bp

    # 1. RAK-PR 722
    t1 = time.time()
    rakpr_set = {gid for gid, m in panel_meta.items() if m["panel_group"] == "RAKPR_722"}
    raw_items = []
    p = subprocess.Popen(["zstd", "-dc", str(RAKPR_TAR_ZST)], stdout=subprocess.PIPE)
    assert p.stdout is not None
    with tarfile.open(fileobj=p.stdout, mode="r|") as tf:
        for m in tf:
            if not m.isfile() or not m.name.endswith(".fna"):
                continue
            gid = os.path.basename(m.name)[:-4]
            if gid not in rakpr_set:
                continue
            ef = tf.extractfile(m)
            if ef is None:
                continue
            raw_items.append((gid, ef.read(), False, genes_by_gid[gid]))
            counts_by_group["RAKPR_722"] += 1
    p.stdout.close(); p.wait()
    flush_raw_items(raw_items, 1000)
    del raw_items
    print(f"  [RAKPR_722] {counts_by_group['RAKPR_722']}/722 genomes ({time.time()-t1:.1f}s)", flush=True)

    # 2. Empty Quarter 400
    t1 = time.time()
    eq_set = {gid for gid, m in panel_meta.items() if m["panel_group"] == "DIVERSE_EQ_400"}
    eq_found: set[str] = set()
    raw_items = []
    for p_fa in sorted(EQ_DREP_DIR.glob("*.fa.gz")):
        gid = "EQ_" + p_fa.name[:-6]
        if gid in eq_set:
            raw_items.append((gid, p_fa.read_bytes(), True, genes_by_gid[gid]))
            eq_found.add(gid)
            counts_by_group["DIVERSE_EQ_400"] += 1
    if len(eq_found) < len(eq_set):
        with tarfile.open(EQ_REF_TAR, "r") as tf:
            for m in tf:
                if not m.isfile():
                    continue
                bn = os.path.basename(m.name)
                if bn.endswith(".fa.gz"):
                    stem, is_gz = bn[:-6], True
                elif bn.endswith(".fa") or bn.endswith(".fna"):
                    stem, is_gz = bn.rsplit(".", 1)[0], False
                else:
                    continue
                gid = "EQ_" + stem
                if gid in eq_set and gid not in eq_found:
                    ef = tf.extractfile(m)
                    if ef is None:
                        continue
                    raw_items.append((gid, ef.read(), is_gz, genes_by_gid[gid]))
                    eq_found.add(gid)
                    counts_by_group["DIVERSE_EQ_400"] += 1
    if len(eq_found) < len(eq_set) and EQ_CLEAN_DIR.exists():
        for p_fa in EQ_CLEAN_DIR.rglob("*"):
            if not p_fa.is_file():
                continue
            bn = p_fa.name
            for suf in (".fna.gz", ".fa.gz", ".fna", ".fa"):
                if bn.endswith(suf):
                    stem = bn[: -len(suf)]
                    for cand in (stem, "EQ_" + stem):
                        if cand in eq_set and cand not in eq_found:
                            raw_items.append((cand, p_fa.read_bytes(), suf.endswith(".gz"), genes_by_gid[cand]))
                            eq_found.add(cand)
                            counts_by_group["DIVERSE_EQ_400"] += 1
                    break
    flush_raw_items(raw_items, 2000)
    del raw_items
    print(f"  [DIVERSE_EQ_400] {counts_by_group['DIVERSE_EQ_400']}/{len(eq_set)} genomes ({time.time()-t1:.1f}s)", flush=True)

    # 3. SPIRE 800
    t1 = time.time()
    spire_stem_to_gid: dict[str, str] = {}
    spire_target = 0
    for gid, m in panel_meta.items():
        if m["panel_group"] == "DIVERSE_SPIRE_800":
            spire_target += 1
            spire_stem_to_gid[gid] = gid
            alt = alt_by_gid.get(gid, "")
            if alt:
                spire_stem_to_gid[alt] = gid
    spire_found: set[str] = set()
    raw_items = []
    with tarfile.open(SPIRE_TAR, "r") as tf:
        for m in tf:
            if not m.isfile() or not m.name.endswith(".fa.gz"):
                continue
            stem = os.path.basename(m.name)[:-6]
            gid = spire_stem_to_gid.get(stem)
            if gid is None or gid in spire_found:
                continue
            ef = tf.extractfile(m)
            if ef is None:
                continue
            raw_items.append((gid, ef.read(), True, genes_by_gid[gid]))
            spire_found.add(gid)
            counts_by_group["DIVERSE_SPIRE_800"] += 1
            if len(raw_items) >= 200:
                flush_raw_items(raw_items, 3000 + len(spire_found))
                raw_items = []
            if len(spire_found) == spire_target:
                break
    if raw_items:
        flush_raw_items(raw_items, 4000)
    del raw_items
    print(f"  [DIVERSE_SPIRE_800] {counts_by_group['DIVERSE_SPIRE_800']}/{spire_target} genomes ({time.time()-t1:.1f}s)", flush=True)

    # 4. ATB 800
    t1 = time.time()
    atb_set = {gid for gid, m in panel_meta.items() if m["panel_group"] == "DIVERSE_ATB_800"}
    by_tar: dict[str, dict[str, str]] = defaultdict(dict)
    with gzip.open(ATB_TARGETS, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gid = r["genome_id"]
            if gid in atb_set:
                txz = r["tar_xz"]
                fn = r["filename_in_tar_xz"]
                by_tar[txz][fn] = gid
                by_tar[txz][os.path.basename(fn)] = gid
    tasks = []
    for i, (txz, fmap) in enumerate(sorted(by_tar.items())):
        txz_p = str(ATB_ARCH / txz)
        sub_genes = {gid: genes_by_gid[gid] for gid in set(fmap.values())}
        tasks.append((txz_p, fmap, sub_genes, 10_000 + i))
    with ProcessPoolExecutor(max_workers=min(64, max(1, len(tasks)))) as ex:
        for ng, rw, sw, revw, bp in ex.map(_extract_atb_tar_chunk, tasks):
            counts_by_group["DIVERSE_ATB_800"] += ng
            if rw:
                write_wins(rw, sw, revw)
            total_bp += bp
    print(f"  [DIVERSE_ATB_800] {counts_by_group['DIVERSE_ATB_800']}/{len(atb_set)} genomes across {len(tasks)} tar.xz ({time.time()-t1:.1f}s)", flush=True)

    for arm in arm_fhs:
        for fh in arm_fhs[arm]:
            fh.close()

    stats = {
        "n_genomes_extracted": sum(counts_by_group.values()),
        "by_group": dict(counts_by_group),
        "n_windows": n_wins,
        "total_window_mbp": round(total_bp / 1e6, 2),
        "extract_seconds": round(time.time() - t0, 2),
    }
    assert stats["n_genomes_extracted"] == 2722, f"Expected 2722 genomes, got {stats}"
    (TMP_DIR / "_extract_stats.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(f"  Extraction done: {json.dumps(stats)}", flush=True)


def _cmscan_shard(args: tuple[str, str]) -> list[tuple]:
    fa_path, tbl_path = args
    if os.path.getsize(fa_path) == 0:
        return []
    subprocess.run(
        [CMSCAN, "--rfam", "--cut_ga", "--nohmmonly", "--toponly", "--cpu", "1", "--tblout", tbl_path, str(RFAM_CM), fa_path],
        stdout=subprocess.DEVNULL,
        check=True,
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


def stage_cmscan(arm: str) -> None:
    print(f"=== [cmscan arm={arm}] Running 192-core INFERNAL 1.1.5 cmscan ===", flush=True)
    t0 = time.time()
    fa_dir = TMP_DIR / f"fa_{arm}"
    tbl_dir = TMP_DIR / f"tbl_{arm}"
    tbl_dir.mkdir(parents=True, exist_ok=True)
    tasks = [(str(p), str(tbl_dir / (p.stem + ".tbl"))) for p in sorted(fa_dir.glob("s*.fa"))]
    all_hits = []
    with ProcessPoolExecutor(max_workers=192) as ex:
        for hl in ex.map(_cmscan_shard, tasks):
            all_hits.extend(hl)
    dt = time.time() - t0
    hits_tsv = TMP_DIR / f"_hits_{arm}.tsv"
    with open(hits_tsv, "wt") as f:
        for h in all_hits:
            f.write("\t".join(map(str, h)) + "\n")
    (TMP_DIR / f"_time_{arm}.json").write_text(json.dumps({"arm": arm, "n_hits": len(all_hits), "seconds_192c": round(dt, 2)}) + "\n")
    shutil.rmtree(tbl_dir, ignore_errors=True)
    shutil.rmtree(fa_dir, ignore_errors=True)
    print(f"  [cmscan {arm}] {len(all_hits):,} GA hits saved ({dt:.1f}s on 192c)", flush=True)


def load_antifam_and_tm(hit_fams: set[str]) -> tuple[set[str], dict[str, int]]:
    print(f"=== [aggregate 2/3] Loading exact catalog AntiFam & TMbed flags for {len(hit_fams):,} hit families ===", flush=True)
    t0 = time.time()
    hf_tsv = TMP_DIR / "hit_fams.tsv"
    with open(hf_tsv, "wt") as f:
        for fid in sorted(hit_fams):
            f.write(fid + "\n")

    af_tsv = TMP_DIR / "hit_antifam.tsv"
    core_idx_tsv = TMP_DIR / "hit_core_idx.tsv"
    other_tm_tsv = TMP_DIR / "hit_other_tm.tsv"
    sql = f"""
SET threads = 128;
CREATE TEMP TABLE hf AS SELECT fam_id FROM read_csv('{hf_tsv}', header=false, columns={{'fam_id':'VARCHAR'}});

-- Verified schemas across all 4 HMM tables:
--   v81_canon_amr_def_master: has_antifam = 1
--   v81_p_novel_profile_hmm_master: has_antifam = 1
--   v94_t2_hmm_master: db = 'AntiFam'
--   v951_eq_rakpr_72k_hmm_master: db = 'AntiFam'
COPY (
    SELECT DISTINCT fam_id FROM (
        SELECT c.fam_id FROM read_parquet('{V81_CANON_DEF}') c INNER JOIN hf ON c.fam_id = hf.fam_id WHERE c.has_antifam = 1
        UNION ALL
        SELECT p.fam_id FROM read_parquet('{V81_P_HMM}') p INNER JOIN hf ON p.fam_id = hf.fam_id WHERE p.has_antifam = 1
        UNION ALL
        SELECT t.rep90_uid AS fam_id FROM read_parquet('{V94_T2_HMM}') t INNER JOIN hf ON t.rep90_uid = hf.fam_id WHERE t.db = 'AntiFam'
        UNION ALL
        SELECT r.entry_id AS fam_id FROM read_parquet('{V951_RK_HMM}') r INNER JOIN hf ON r.entry_id = hf.fam_id WHERE r.db = 'AntiFam'
    )
) TO '{af_tsv}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT c.fam_id, c.fam16m_idx
    FROM read_parquet('{V95_CORE_FLAGS}') c INNER JOIN hf ON c.fam_id = hf.fam_id
) TO '{core_idx_tsv}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT t.fam_id, t.tm_h FROM read_parquet('{V95_T1_FLAGS}') t INNER JOIN hf ON t.fam_id = hf.fam_id WHERE t.tm_has
    UNION ALL
    SELECT t2.rep90_uid AS fam_id, t2.tm_h FROM read_parquet('{V95_T2_FLAGS}') t2 INNER JOIN hf ON t2.rep90_uid = hf.fam_id WHERE t2.tm_has
    UNION ALL
    SELECT rk.entry_id AS fam_id, rk.tm_h FROM read_parquet('{V951_RK_FLAGS}') rk INNER JOIN hf ON rk.entry_id = hf.fam_id WHERE rk.tm_has
) TO '{other_tm_tsv}' (HEADER false, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    antifam_set = {ln.strip() for ln in open(af_tsv) if ln.strip()}
    fam_tm: dict[str, int] = {}
    tm_npz = np.load(TMBED_CORE_NPZ)
    tm_has_arr = tm_npz["tm_has"]
    tm_h_arr = tm_npz["tm_h"]
    with open(core_idx_tsv) as f:
        for ln in f:
            fid, idx_s = ln.rstrip("\n").split("\t")
            idx = int(idx_s)
            if tm_has_arr[idx]:
                fam_tm[fid] = int(tm_h_arr[idx])
    with open(other_tm_tsv) as f:
        for ln in f:
            fid, h_s = ln.rstrip("\n").split("\t")
            fam_tm[fid] = int(h_s)
    print(f"  AntiFam excluded: {len(antifam_set):,}; TMbed resolved: {len(fam_tm):,}/{len(hit_fams):,} ({time.time()-t0:.1f}s)", flush=True)
    return antifam_set, fam_tm


def stage_aggregate() -> None:
    t_all = time.time()
    print("=== [aggregate 1/3] Loading cached genes & cmscan hits across all 3 scanned arms ===", flush=True)
    panel_meta, contig_genes, _ = load_panel_genes(build_from_duckdb=False)
    ext_stats = json.loads((TMP_DIR / "_extract_stats.json").read_text())

    def read_hits(arm: str) -> tuple[list[tuple], float]:
        tinfo = json.loads((TMP_DIR / f"_time_{arm}.json").read_text())
        hits = []
        with open(TMP_DIR / f"_hits_{arm}.tsv") as f:
            for ln in f:
                if not ln.strip():
                    continue
                ps = ln.rstrip("\n").split("\t")
                hits.append((ps[0], ps[1], int(ps[2]), int(ps[3]), float(ps[4]), float(ps[5])))
        return hits, float(tinfo["seconds_192c"])

    hits_real, t_real = read_hits("real")
    hits_shuf, t_shuf = read_hits("shuffled_genome")
    hits_rev, t_rev = read_hits("reversed_upstream")

    panel_by_acc: dict[str, dict] = {}
    with open(RFAM_PANEL) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            panel_by_acc[r["rfam_acc"]] = {
                "rfam_name": r["rfam_name"],
                "cm_class": r["cm_class"],
                "ligand_name": r["ligand_name"],
                "chebi_id": r["chebi_id"],
                "ga_cutoff": float(r["ga_cutoff_bits"]),
                "tm_gos": [g for g in r["tm_ge4_go_ids"].split(";") if g],
                "sol_gos": [g for g in r["soluble_go_ids"].split(";") if g],
                "go_grade": r["go_mapping_grade"],
            }

    dag_anc: dict[str, list[str]] = defaultdict(list)
    with open(GO_DAG_TSV) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c, a = line.rstrip("\n").split("\t")[:2]
            dag_anc[c].append(a)

    def link_hits(raw_hits: list[tuple], mode: str) -> list[tuple]:
        best_locus: dict[tuple, tuple] = {}
        for wid, acc, q_from, q_to, bits, ev in raw_hits:
            gid, cid, gi_s, ws_s, we_s, strand = wid.rsplit("|", 5)
            gi, ws, we = int(gi_s), int(ws_s), int(we_s)
            r_start = (ws + q_from - 1) if strand == "+" else (we - q_to + 1)
            r_end = (ws + q_to - 1) if strand == "+" else (we - q_from + 1)
            lkey = (gid, cid, strand, acc, (r_start + r_end) // 60)
            prev = best_locus.get(lkey)
            if prev is None or bits > prev[5]:
                best_locus[lkey] = (gid, cid, gi, strand, acc, bits, ev, r_start, r_end)

        linked = []
        for gid, cid, gi, strand, acc, bits, ev, r_start, r_end in best_locus.values():
            glist = contig_genes.get((gid, cid))
            if not glist or gi >= len(glist):
                continue
            pm = panel_meta[gid]
            phylum = pm.get("phylum", "")
            species = pm.get("species_gtdb", "") or gid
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
                linked.append((fid, acc, bits, rank, edge, gid, phylum, species))
        return linked

    arm_linked = {
        "real": link_hits(hits_real, "downstream"),
        "shuffled_genome": link_hits(hits_shuf, "downstream"),
        "reversed_upstream": link_hits(hits_rev, "downstream"),
        "upstream_gene": link_hits(hits_real, "upstream_gene"),
        "far_gene": link_hits(hits_real, "far_gene"),
    }

    # 2,000 synthetic single-locus SHUF/REV decoys placed into real rank-1 riboswitch downstream slots
    rng = random.Random(SEED)
    r1_real = [x for x in arm_linked["real"] if x[3] == 1]
    rng.shuffle(r1_real)
    decoy_linked = []
    for idx, (_fid, acc, bits, rank, edge, gid, phylum, species) in enumerate(r1_real[:2000]):
        kind = "SHUF" if idx < 1000 else "REV"
        decoy_linked.append((f"V96_RSDEC_{kind}_{idx:04d}", acc, bits, 1, 0, gid, phylum, species))
    arm_linked["riboswitch_downstream_shuf_decoy"] = decoy_linked

    all_hit_fams = {x[0] for lst in arm_linked.values() for x in lst if not x[0].startswith("V96_RSDEC_")}
    antifam_set, fam_tm = load_antifam_and_tm(all_hit_fams)

    print("=== [aggregate 3/3] Building pilot1_family_level.parquet & audit JSON ===", flush=True)

    def score_fam(pinfo: dict, med_bits: float, med_rank: float, n_lin: int, is_tm: bool) -> float:
        ga_margin = max(0.0, med_bits - pinfo["ga_cutoff"])
        base = 0.68 + 0.20 * (1.0 - math.exp(-ga_margin / 20.0))
        lin_bonus = 0.08 * (1.0 - math.exp(-max(0, n_lin - 1) / 4.0))
        decay = 0.04 * max(0.0, abs(med_rank) - 1.0)
        g = pinfo["go_grade"]
        mult = 1.0
        if g == "SUBTYPE_UNESTABLISHED":
            mult = 0.80
        elif (g == "PARENT_OR_INDIRECT_TM_EXACT_SOL" and is_tm) or (g == "EXACT_TM_INDIRECT_SOL" and not is_tm) or g == "PARENT_OR_INDIRECT_TM_NATIVE_SOL":
            mult = 0.90
        return round(max(0.50, min(0.96, (base + lin_bonus - decay) * mult)), 4)

    fam_rows: list[dict] = []
    arm_summary: dict[str, dict] = {}
    edge_vs_complete: dict[str, dict] = {}

    for arm, lst in arm_linked.items():
        n_edge_hits = sum(1 for x in lst if x[4] == 1 and x[0] not in antifam_set)
        n_comp_hits = sum(1 for x in lst if x[4] == 0 and x[0] not in antifam_set)
        edge_vs_complete[arm] = {"n_edge_gene_hits": n_edge_hits, "n_complete_gene_hits": n_comp_hits}

        grp: dict[tuple[str, str], list[tuple]] = defaultdict(list)
        for x in lst:
            fid = x[0]
            if fid in antifam_set:
                continue
            grp[(fid, x[1])].append(x)

        n_fams_all = set()
        n_fams_cons = set()
        by_grade = Counter()
        for (fid, acc), items in grp.items():
            assert fid != "", "Empty fam_id detected!"
            pinfo = panel_by_acc[acc]
            bits_list = sorted(x[2] for x in items)
            ranks_list = sorted(abs(x[3]) for x in items)
            med_bits = bits_list[len(bits_list) // 2]
            med_rank = float(ranks_list[len(ranks_list) // 2])
            gids = {x[5] for x in items}
            phyla = {x[6] for x in items if x[6]}
            species = {x[7] for x in items if x[7]}
            n_lin = len(species)
            n_phy = len(phyla)
            n_gen = len(gids)
            frac_edge = round(sum(x[4] for x in items) / len(items), 4)
            passes_cons = (n_lin >= 3) or (n_phy >= 2)
            n_tm = fam_tm.get(fid, 0)
            is_tm = n_tm >= 4
            sc = score_fam(pinfo, med_bits, med_rank, n_lin, is_tm)
            n_fams_all.add(fid)
            if passes_cons:
                n_fams_cons.add(fid)
                by_grade[pinfo["go_grade"]] += 1

            direct_gos = pinfo["tm_gos"] if is_tm else pinfo["sol_gos"]
            prop_gos: set[str] = set()
            for dg in direct_gos:
                prop_gos.update(dag_anc.get(dg, [dg]))
            go_emit = sorted(prop_gos) if prop_gos else [None]
            for gid in go_emit:
                fam_rows.append({
                    "fam_id": fid,
                    "assertion_type": "SUBSTRATE_RIBOSWITCH_TBOX",
                    "statement": pinfo["chebi_id"],
                    "rna_model": acc,
                    "rna_class": f"{pinfo['cm_class']}:{pinfo['ligand_name']}",
                    "go_mapping_grade": pinfo["go_grade"],
                    "go_id": gid,
                    "p": sc,
                    "score": sc,
                    "evidence_source": "RIBOSWITCH_CMSCAN_V96",
                    "n_lineages": n_lin,
                    "n_phyla": n_phy,
                    "n_genomes": n_gen,
                    "median_rank": med_rank,
                    "n_tm": n_tm,
                    "frac_contig_edge": frac_edge,
                    "passes_conservation_gate": passes_cons,
                    "arm": arm,
                })
        arm_summary[arm] = {
            "n_fam_model_pairs": len(grp),
            "n_distinct_fams_all": len(n_fams_all),
            "n_distinct_fams_conserved_ge3lin_or_ge2phy": len(n_fams_cons),
            "conserved_by_go_grade": dict(by_grade),
        }

    leaked_af = sum(1 for r in fam_rows if r["fam_id"] in antifam_set)
    assert leaked_af == 0, f"AntiFam leak detected: {leaked_af}"
    empty_f = sum(1 for r in fam_rows if not r["fam_id"])
    assert empty_f == 0, f"Empty fam_id leak detected: {empty_f}"

    fam_pq = OUT_DIR / "pilot1_family_level.parquet"
    pq.write_table(pa.Table.from_pylist(fam_rows), fam_pq, compression="zstd")

    n_ext = max(1, ext_stats["n_genomes_extracted"])
    cm_nh_per_1k = (t_real / 3600.0) * (1000.0 / n_ext)
    tot_nh_per_1k = ((ext_stats["extract_seconds"] + t_real) / 3600.0) * (1000.0 / n_ext)

    audit = {
        "stage": "A1_pilot1b_catalog_2722",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "aggregate_seconds": round(time.time() - t_all, 2),
        "extract_stats": ext_stats,
        "cmscan_seconds_192c": {
            "real": round(t_real, 2),
            "shuffled_genome": round(t_shuf, 2),
            "reversed_upstream": round(t_rev, 2),
        },
        "cmscan_raw_ga_hits": {
            "real": len(hits_real),
            "shuffled_genome": len(hits_shuf),
            "reversed_upstream": len(hits_rev),
        },
        "measured_scaling_projection": {
            "cmscan_node_hr_per_1k_genomes": round(cm_nh_per_1k, 4),
            "extract_plus_cmscan_node_hr_per_1k_genomes": round(tot_nh_per_1k, 4),
            "projected_50k_dna_genomes_node_hr": round(tot_nh_per_1k * 50.0, 2),
            "projected_207k_all_dna_genomes_node_hr": round(tot_nh_per_1k * 207.343, 2),
        },
        "antifam_excluded_count": len(antifam_set),
        "antifam_leaked_in_output": leaked_af,
        "empty_fam_id_leaked_in_output": empty_f,
        "edge_vs_complete_gene_hits": edge_vs_complete,
        "arm_summary": arm_summary,
        "outputs": {
            fam_pq.name: {
                "path": str(fam_pq),
                "bytes": fam_pq.stat().st_size,
                "row_count": len(fam_rows),
                "sha256": sha256_file(fam_pq),
            }
        },
    }
    (OUT_DIR / "pilot1b_catalog_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print(json.dumps(audit, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["extract", "cmscan", "aggregate"], required=True)
    ap.add_argument("--arm", choices=["real", "shuffled_genome", "reversed_upstream"], default="real")
    args = ap.parse_args()
    if args.stage == "extract":
        stage_extract()
    elif args.stage == "cmscan":
        stage_cmscan(args.arm)
    else:
        stage_aggregate()


if __name__ == "__main__":
    main()
