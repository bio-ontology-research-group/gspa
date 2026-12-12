#!/usr/bin/env python3
"""W5 step 4: resolve Fitness Browser proteins -> catalog families, and BacDive strains -> catalog genomes -> families.

Inputs: map/hits_*.tsv.gz (w5a_map.sbatch), stage3b/*_genes.parquet and all_v8_genes/*.parquet read by byte offset
from gspa-v8.0.tar, RAK-PR gene table, genome_join_keys / lineage tables, meta/bacdive_strain_genomes.tsv.
No measurement outcome is read here (only protein ids and BacDive assembly accessions).
Outputs (out/): fb_protein_family.tsv, fb_mapping_summary.tsv, bacdive_matched_genomes.tsv, genome_families.parquet
"""
import collections
import csv
import glob
import gzip
import io
import os
import re
import sys
import time

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

W = "/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5"
OUT = f"{W}/out"
os.makedirs(OUT, exist_ok=True)
TAR8 = "/project/k10018/gspa-v3/scratch-archive-20261210/gspa-v8.0.tar"
REFS = "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs"
BAN = f"{REFS}/banlist_all_165902.parquet"


class TarSliceFile(io.RawIOBase):
    def __init__(self, p, off, size):
        self.fd = os.open(p, os.O_RDONLY); self.off = off; self.size = size; self.pos = 0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, o, w=0):
        self.pos = o if w == 0 else (self.pos + o if w == 1 else self.size + o); return self.pos
    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0: return 0
        c = os.pread(self.fd, n, self.off + self.pos); b[:len(c)] = c; self.pos += len(c); return len(c)


idx = {}
for line in open(TAR8 + ".index.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 5 and f[0].endswith(".parquet"):
        idx[f[0]] = (int(f[2]), int(f[4]))


def tar_pq(name):
    size, off = idx[name]
    return pq.ParquetFile(TarSliceFile(TAR8, off, size))


t0 = time.time()
ban = set(pq.read_table(BAN, columns=["fam_id"]).column("fam_id").to_pylist())
print("banned families", len(ban), flush=True)

# ---- 1. best hits per Fitness Browser protein ----
hits = collections.defaultdict(list)  # q -> [(bits, subject)]
for f in sorted(glob.glob(f"{W}/map/hits_*.tsv.gz")):
    for line in gzip.open(f, "rt"):
        q, s, pid, ln, ql, sl, qc, sc, bits = line.rstrip("\n").split("\t")
        hits[q].append((float(bits), s, float(pid)))
print("proteins with >= 1 hit", len(hits), round(time.time() - t0), flush=True)
need = set()
for q, L in hits.items():
    best = max(b for b, s, p in L)
    for b, s, p in L:
        if b >= 0.99 * best:
            need.add(s)
print("subject ids within 1 % of best", len(need), flush=True)

# ---- 2. rep90 -> gene_uid (stage3b) -> fam (all_v8_genes); RAK-PR entries map to themselves ----
rep2genes = collections.defaultdict(list)
need_arr = pa.array(sorted(x for x in need if "_" in x))
for name in sorted(n for n in idx if "/work/stage3b/" in n and n.endswith("_genes.parquet")):
    pf = tar_pq(name)
    for rg in range(pf.num_row_groups):
        t = pf.read_row_group(rg, columns=["gene_uid", "rep90_uid"])
        t = t.filter(pc.is_in(t.column("rep90_uid"), value_set=need_arr))
        for g, r in zip(t.column("gene_uid").to_pylist(), t.column("rep90_uid").to_pylist()):
            rep2genes[r].append(g)
    print(name, len(rep2genes), round(time.time() - t0), flush=True)
gene_need = pa.array(sorted({g for L in rep2genes.values() for g in L}))

# BacDive genome join (needed before the all_v8_genes pass)
def norm_acc(a):
    a = re.sub(r"^(RS_|GB_)", "", a.strip())
    m = re.match(r"^GC[AF]_(\d{9})", a)
    return m.group(1) if m else None

lin = pq.read_table(f"{REFS}/lineage_and_habitat_477k.parquet",
                    columns=["g_idx", "genome_id", "alt_id", "source_db", "genus_gtdb", "species_gtdb", "completeness", "contamination"]).to_pylist()
acc2genomes = collections.defaultdict(list)
for r in lin:
    for k in (r["genome_id"], r["alt_id"]):
        if k:
            n = norm_acc(k)
            if n:
                acc2genomes[n].append(r)
matched = []
for r in csv.DictReader(open(f"{W}/meta/bacdive_strain_genomes.tsv"), delimiter="\t"):
    cands = {}
    for a in r["insdc_accessions"].split(";"):
        n = norm_acc(a) if a else None
        for g in acc2genomes.get(n, []):
            cands[g["g_idx"]] = g
    if cands:
        best = sorted(cands.values(), key=lambda g: (-(g["completeness"] or -1), g["contamination"] if g["contamination"] is not None else 999, g["genome_id"]))[0]
        matched.append({"bacdive_id": r["bacdive_id"], "n_candidate_genomes": len(cands), **best})
with open(f"{OUT}/bacdive_matched_genomes.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=list(matched[0].keys()))
    w.writeheader(); w.writerows(matched)
print("BacDive strains matched to a catalog genome", len(matched), flush=True)
gids = set()
for g in matched:
    gids.add(g["genome_id"]);
    if g["alt_id"]:
        gids.add(g["alt_id"])
gid_arr = pa.array(sorted(gids))

gene2fam = {}
gf_writer = None
for name in sorted(n for n in idx if "/work/all_v8_genes/" in n and n.endswith(".parquet")):
    pf = tar_pq(name)
    for rg in range(pf.num_row_groups):
        t = pf.read_row_group(rg, columns=["gene_uid", "genome_id", "fam_id"])
        a = t.filter(pc.is_in(t.column("gene_uid"), value_set=gene_need))
        for g, fa in zip(a.column("gene_uid").to_pylist(), a.column("fam_id").to_pylist()):
            gene2fam[g] = fa
        b = t.filter(pc.is_in(t.column("genome_id"), value_set=gid_arr))
        if b.num_rows:
            fam = pc.if_else(pc.equal(b.column("fam_id"), ""), b.column("gene_uid"), b.column("fam_id"))
            tb = pa.table({"genome_id": b.column("genome_id"), "gene_uid": b.column("gene_uid"), "fam_id": fam})
            if gf_writer is None:
                gf_writer = pq.ParquetWriter(f"{OUT}/genome_families.parquet", tb.schema, compression="zstd")
            gf_writer.write_table(tb)
    print(name, len(gene2fam), round(time.time() - t0), flush=True)
if gf_writer:
    gf_writer.close()

rep2fam = {}
for r, gl in rep2genes.items():
    c = collections.Counter((gene2fam.get(g) or "") for g in gl)
    fam, n = c.most_common(1)[0]
    rep2fam[r] = fam if fam else f"singleton:{r}"

def subj_fam(s):
    if s in rep2fam:
        return rep2fam[s]
    if re.match(r"^(R|rk)", s):  # RAK-PR new entries are catalog entries themselves
        return s
    return "unresolved:" + s

rows, summ = [], collections.Counter()
for q, L in hits.items():
    org = q.split(":", 1)[0]
    best = max(b for b, s, p in L)
    top = sorted(((b, s, p) for b, s, p in L if b >= 0.99 * best), reverse=True)
    fams = {subj_fam(s) for b, s, p in top}
    if len(fams) > 1:
        status, fam = "ambiguous", ";".join(sorted(fams))
    else:
        fam = fams.pop()
        status = "banned" if fam in ban else ("singleton" if fam.startswith("singleton:") else ("unresolved" if fam.startswith("unresolved:") else "mapped"))
    rows.append((org, q, fam if status != "banned" else "BANNED", status, top[0][2], top[0][0]))
    summ[(org, status)] += 1
with open(f"{OUT}/fb_protein_family.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["orgId", "protein", "fam_id", "status", "best_pident", "best_bits"])
    w.writerows(rows)
with open(f"{OUT}/fb_mapping_summary.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["orgId", "status", "n_proteins"])
    for (o, s), n in sorted(summ.items()):
        w.writerow([o, s, n])
print("done", collections.Counter(s for (o, s) in summ.elements()), round(time.time() - t0), flush=True)
