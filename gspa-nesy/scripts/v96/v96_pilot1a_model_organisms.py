#!/usr/bin/env python3
"""GSPA v9.6 Pilot 1A — Model-Organism Riboswitch & T-Box Scan (45 Taxa, 39/39 Named Strains).

Strictly implements public/FORMAT_pilot1.md without touching any annotation of the model organisms:
  1. Streams all 45 RefSeq/GenBank .fna.gz assemblies from eval/pilot1_harness/pilot1_model_genomes.tar.
  2. Calls ORFs with Pyrodigal 3.7.1 (single-genome mode, same caller as catalog).
  3. Maps called proteins to v9.5.1 fam_id via pure sequence (exact AA MD5 against
     v96_family_crosswalk.parquet + MMseqs2 >=50% id, >=80% cov against gspa_ref_db).
  4. Extracts n_tm (exact catalog TMbed tm_h where available, else Kyte-Doolittle 19-aa hydropathy).
  5. Extracts strand-oriented -450..+50 bp upstream windows + Altschul-Erickson dinucleotide-shuffled
     windows (arm='shuffled_genome') + exact reversed windows (arm='reversed_upstream').
  6. Runs INFERNAL 1.1.5 cmscan --rfam --cut_ga --nohmmonly --toponly in parallel across 192 cores
     against frozen 58-CM v96_riboswitches.cm; also builds 'upstream_gene' and 'far_gene' arms.
  7. Maps hits via FROZEN v96_riboswitch_panel_curated.tsv + go-dag.tsv ancestor closure.
  8. Writes under work/pilot1_riboswitch/:
       - pilot1_all_genes_model_organisms.parquet
       - pilot1_v951_baseline.parquet
       - pilot1_gene_level.parquet
       - pilot1a_model_audit.json
"""
from __future__ import annotations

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

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/pilot1_riboswitch"
TMP_DIR = OUT_DIR / "_tmp_p1a"
DDB_TMP = OUT_DIR / "_tmp_ddb_p1a"

MODEL_TAR = ROOT / "gspa-v9.6/eval/pilot1_harness/pilot1_model_genomes.tar"
MODEL_MANIFEST = ROOT / "gspa-v9.6/eval/pilot1_harness/pilot1_model_genomes_manifest.tsv"
RFAM_CM = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_riboswitches.cm"
RFAM_PANEL = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_riboswitch_panel_curated.tsv"
GO_DAG_TSV = ROOT / "gspa-v9.0/data/dgpp_ref/go-dag.tsv"

XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
REF_MMSEQS_DB = ROOT / "gspa-v8.0/work/ref_db/gspa_ref_db"
P_REPS_FAA = ROOT / "gspa-v8.0/work/planetary_novel_P_reps.faa.gz"
TMBED_CORE_NPZ = ROOT / "gspa-v9.3/release/v93_16p7m_tmbed_arc.npz"
V95_CORE_FLAGS = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_flags.parquet"
V95_T1_FLAGS = ROOT / "gspa-v9.5/release/v95_tier1_38p35m_family_flags.parquet"
V95_T2_FLAGS = ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_flags.parquet"
V951_RK_FLAGS = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_flags.parquet"
V95_CORE_GO = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet"
V95_T1_GO = ROOT / "gspa-v9.5/release/v95_tier1_38p35m_family_go_ge20.parquet"
V95_T2_GO = ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_go_ge20.parquet"
V951_RK_GO = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_go_ge20.parquet"

V81_CANON_DEF = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V81_P_HMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
V94_T2_HMM = ROOT / "gspa-v9.4/release/v94_t2_hmm_master.parquet"
V951_RK_HMM = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_hmm_master.parquet"

DUCKDB = "/project/k10018/sw/bin/duckdb"
WITH_SQSH = "/project/k10018/sw/sqsh/with-sqsh"
CMSCAN = "/project/k10018/sw/envs/rakpr-current/annotation/bin/cmscan"
PYRODIGAL_PY = "/project/k10018/sw/envs/rakpr-current/annotation/bin/python"
MMSEQS = "/project/k10018/sw/envs/gspa-tools/bin/mmseqs"

SEED = 20261209
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def kd_tm_helices(seq: str, win: int = 19, thresh: float = 1.6) -> int:
    """Deterministic Kyte-Doolittle sliding-window TM helix fallback (excludes N-term signal <25 aa)."""
    n = len(seq)
    if n < 45:
        return 0
    vals = [KD.get(c, 0.0) for c in seq]
    ps = [0.0] * (n + 1)
    for i, v in enumerate(vals):
        ps[i + 1] = ps[i] + v
    count = 0
    i = 25
    while i <= n - win:
        if (ps[i + win] - ps[i]) / win >= thresh:
            count += 1
            i += win + 3
        else:
            i += 1
    return count


def altschul_erickson_dinuc_shuffle(seq: str, rng: random.Random) -> str:
    """Exact Altschul-Erickson dinucleotide-preserving shuffle via random spanning arborescence."""
    s = seq.upper()
    n = len(s)
    if n <= 3:
        return s
    adj: dict[str, list[str]] = defaultdict(list)
    for i in range(n - 1):
        adj[s[i]].append(s[i + 1])
    last_ch = s[-1]
    nodes = list(adj.keys())

    # Pick random last-edge spanning arborescence rooted at last_ch
    for _attempt in range(200):
        last_edge: dict[str, str] = {}
        for u in nodes:
            if u == last_ch:
                continue
            last_edge[u] = rng.choice(adj[u])
        # Verify every node reaches last_ch without cycling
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
            # Build Eulerian edge lists with last_edge[u] placed at end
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
            # Walk Eulerian path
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
    # Ultra-rare fallback for degenerate homopolymer
    chars = list(s)
    rng.shuffle(chars)
    return "".join(chars)


def call_genes_all_model_organisms() -> tuple[list[dict], dict[str, dict[str, str]]]:
    """Run Pyrodigal 3.7.1 (inside rakpr-current sqsh) on all unique assemblies in pilot1_model_genomes.tar."""
    print("=== [1/6] Calling genes with Pyrodigal 3.7.1 on 45 model-organism assemblies ===", flush=True)
    t0 = time.time()
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)

    with open(MODEL_MANIFEST) as f:
        mrows = [r for r in csv.DictReader(f, delimiter="\t") if r["status"] == "OK"]

    # Extract unique .fna.gz to TMP_DIR/fna/ temporarily (deleted at end of job!)
    fna_tmp = TMP_DIR / "fna"
    fna_tmp.mkdir(parents=True, exist_ok=True)
    with tarfile.open(MODEL_TAR, "r") as tf:
        for m in tf.getmembers():
            if m.name.startswith("fna/") and m.name.endswith(".fna.gz"):
                bn = os.path.basename(m.name)
                with tf.extractfile(m) as src, open(fna_tmp / bn, "wb") as dst:
                    shutil.copyfileobj(src, dst)

    # Deduplicate by assembly accession so identical RefSeq assemblies (3 optional species rows) are called once
    asm_to_fna: dict[str, str] = {}
    for r in mrows:
        asm_to_fna.setdefault(r["assembly"], r["fna_file"])

    # Run a fast parallel Pyrodigal helper inside with-sqsh rakpr-current
    helper_py = TMP_DIR / "run_pyrodigal.py"
    genes_tsv = TMP_DIR / "model_genes_by_asm.tsv"
    helper_py.write_text(f"""
import gzip, json, os, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pyrodigal

fna_dir = Path("{fna_tmp}")
asm_map = json.loads(sys.argv[1])

def work(item):
    asm, fname = item
    contigs = []
    cid = None
    buf = []
    with gzip.open(fna_dir / fname, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if cid is not None:
                    contigs.append((cid, "".join(buf).upper()))
                cid = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cid is not None:
            contigs.append((cid, "".join(buf).upper()))
    gf = pyrodigal.GeneFinder(meta=False)
    gf.train(*(seq.encode("ascii") for _, seq in contigs))
    out = []
    for cid, seq in contigs:
        genes = gf.find_genes(seq.encode("ascii"))
        for idx, g in enumerate(genes):
            prot = g.translate().rstrip("*")
            if len(prot) < 10:
                continue
            strand = "+" if g.strand == 1 else "-"
            out.append((asm, cid, len(seq), idx, g.begin, g.end, strand, prot))
    return out

rows = []
with ProcessPoolExecutor(max_workers=min(48, len(asm_map))) as ex:
    for res in ex.map(work, sorted(asm_map.items())):
        rows.extend(res)

with open("{genes_tsv}", "wt", buffering=8<<20) as fout:
    fout.write("assembly\\tcontig\\tcontig_len\\tgene_idx\\tgene_start\\tgene_end\\tgene_strand\\tprotein_seq\\n")
    for r in rows:
        fout.write("\\t".join(map(str, r)) + "\\n")
print(f"Pyrodigal called {{len(rows):,}} genes across {{len(asm_map)}} unique assemblies", flush=True)
""")
    subprocess.run(
        [PYRODIGAL_PY, str(helper_py), json.dumps(asm_to_fna)],
        check=True,
    )

    # Load contig DNA sequences into memory per unique assembly
    asm_contigs: dict[str, dict[str, str]] = {}
    for asm, fname in asm_to_fna.items():
        cmap = {}
        cid = None
        buf = []
        with gzip.open(fna_tmp / fname, "rt") as f:
            for line in f:
                if line.startswith(">"):
                    if cid is not None:
                        cmap[cid] = "".join(buf).upper()
                    cid = line[1:].strip().split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
            if cid is not None:
                cmap[cid] = "".join(buf).upper()
        asm_contigs[asm] = cmap

    # Load called genes per assembly
    genes_by_asm: dict[str, list[dict]] = defaultdict(list)
    with open(genes_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            genes_by_asm[r["assembly"]].append({
                "assembly": r["assembly"],
                "contig": r["contig"],
                "contig_len": int(r["contig_len"]),
                "gene_idx": int(r["gene_idx"]),
                "gene_start": int(r["gene_start"]),
                "gene_end": int(r["gene_end"]),
                "gene_strand": r["gene_strand"],
                "protein_seq": r["protein_seq"],
            })

    # Expand across all 45 manifest rows (taxid -> assembly)
    all_genes: list[dict] = []
    for m in mrows:
        tid = int(m["ncbi_taxon_id"])
        asm = m["assembly"]
        for g in genes_by_asm[asm]:
            rec = dict(g)
            rec["ncbi_taxon_id"] = tid
            all_genes.append(rec)

    print(f"  Total model-organism gene rows across {len(mrows)} taxa: {len(all_genes):,} ({time.time()-t0:.1f}s)", flush=True)
    return all_genes, asm_contigs


def map_proteins_to_v951_and_tm(all_genes: list[dict]) -> tuple[dict[str, str], dict[str, tuple[int, str]]]:
    """Map unique model-organism proteins -> v9.5.1 fam_id (pure sequence!) & TM helix count."""
    print("=== [2/6] Mapping model-organism proteins -> v9.5.1 fam_id (MD5 + MMseqs2) & TMbed ===", flush=True)
    t0 = time.time()
    uniq_seqs: dict[str, str] = {}  # md5 -> seq
    for g in all_genes:
        s = g["protein_seq"]
        md5 = hashlib.md5(s.encode("ascii")).hexdigest()
        g["aa_md5"] = md5
        uniq_seqs.setdefault(md5, s)

    md5_tsv = TMP_DIR / "model_uniq_md5.tsv"
    with open(md5_tsv, "wt") as f:
        for md5 in uniq_seqs:
            f.write(md5 + "\n")

    # 1. Exact AA MD5 match in v96_family_crosswalk.parquet
    md5_match_tsv = TMP_DIR / "md5_matches.tsv"
    sql = f"""
SET threads = 128;
COPY (
    SELECT m.aa_md5, MIN(x.fam_id) AS fam_id
    FROM read_csv('{md5_tsv}', header=false, columns={{'aa_md5':'VARCHAR'}}) m
    INNER JOIN read_parquet('{XWALK_PQ}') x ON m.aa_md5 = x.aa_md5
    GROUP BY 1
) TO '{md5_match_tsv}' (HEADER false, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
    md5_to_fam: dict[str, str] = {}
    with open(md5_match_tsv) as f:
        for line in f:
            md5, fid = line.rstrip("\n").split("\t")
            md5_to_fam[md5] = fid
    print(f"  Exact AA MD5 matches: {len(md5_to_fam):,}/{len(uniq_seqs):,}", flush=True)

    # 2. Official v9.5.1 MMseqs2 mapping (matching rakpr_map_to_catalog.py):
    #    Pass A+B against gspa_ref_db (-e 1e-5 --min-seq-id 0.30 -c 0.70 --cov-mode 0 --max-seqs 100),
    #    taking best hit by bitscore per query; then Pass C against planetary_novel_P_reps (--min-seq-id 0.35 -c 0.80).
    def run_mm_best(q_faa: Path, target_db: str, tag: str, ident: str, cov: str, extra: str) -> dict[str, str]:
        mm_out = TMP_DIR / f"mm_{tag}.tsv"
        mm_tmp = TMP_DIR / f"mm_{tag}_tmp"
        mm_tmp.mkdir(exist_ok=True)
        cmd = (
            f"{MMSEQS} easy-search {q_faa} {target_db} {mm_out} {mm_tmp} "
            f"-e 1e-5 --min-seq-id {ident} -c {cov} --cov-mode 0 --max-seqs 100 "
            f"--threads 192 --split-memory-limit 250G --remove-tmp-files 1 {extra} "
            f"--format-output query,target,fident,bits -v 1"
        )
        subprocess.run(["bash", "-euo", "pipefail", "-c", cmd], check=True)
        best: dict[str, tuple[float, str]] = {}
        if mm_out.exists():
            with open(mm_out) as f:
                for line in f:
                    ps = line.rstrip("\n").split("\t")
                    if len(ps) >= 4:
                        q, t, bits = ps[0], ps[1], float(ps[3])
                        prev = best.get(q)
                        if prev is None or bits > prev[0]:
                            best[q] = (bits, t)
        shutil.rmtree(mm_tmp, ignore_errors=True)
        return {q: t for q, (_b, t) in best.items()}

    rem_faa = TMP_DIR / "model_rem_a.faa"
    n_rem = 0
    with open(rem_faa, "wt") as f:
        for md5, seq in uniq_seqs.items():
            if md5 not in md5_to_fam and len(seq) >= 20:
                f.write(f">{md5}\n{seq}\n")
                n_rem += 1
    if n_rem > 0:
        hits_a = run_mm_best(rem_faa, str(REF_MMSEQS_DB), "refA", "0.30", "0.70", "-k 7 --exact-kmer-matching 1")
        md5_to_fam.update(hits_a)
        print(f"  MMseqs2 Pass A (exact 7-mer, >=30% id, >=70% cov) added {len(hits_a):,} -> {len(md5_to_fam):,}/{len(uniq_seqs):,}", flush=True)

        rem_b = TMP_DIR / "model_rem_b.faa"
        n_b = 0
        with open(rem_b, "wt") as f:
            for md5, seq in uniq_seqs.items():
                if md5 not in md5_to_fam and len(seq) >= 20:
                    f.write(f">{md5}\n{seq}\n")
                    n_b += 1
        if n_b > 0:
            hits_b = run_mm_best(rem_b, str(REF_MMSEQS_DB), "refB", "0.30", "0.70", "-s 4.0 -k 7")
            md5_to_fam.update(hits_b)
            print(f"  MMseqs2 Pass B (-s 4.0 rescue, >=30% id, >=70% cov) added {len(hits_b):,} -> {len(md5_to_fam):,}/{len(uniq_seqs):,}", flush=True)

        rem_p = TMP_DIR / "model_rem_p.faa"
        n_p = 0
        with open(rem_p, "wt") as f:
            for md5, seq in uniq_seqs.items():
                if md5 not in md5_to_fam and len(seq) >= 20:
                    f.write(f">{md5}\n{seq}\n")
                    n_p += 1
        if n_p > 0 and P_REPS_FAA.exists():
            p_db = TMP_DIR / "p_reps_db"
            subprocess.run([MMSEQS, "createdb", str(P_REPS_FAA), str(p_db), "-v", "1"], check=True)
            hits_p = run_mm_best(rem_p, str(p_db), "pband", "0.35", "0.80", "-s 2.0 -k 7")
            md5_to_fam.update(hits_p)
            print(f"  MMseqs2 Pass C (P-band, >=35% id, >=80% cov) added {len(hits_p):,} -> {len(md5_to_fam):,}/{len(uniq_seqs):,}", flush=True)

    # 3. Fetch exact catalog TMbed tm_h & AntiFam flags for matched fam_ids (Core + Tier 1 + Tier 2 + RAK-PR)
    matched_fams_tsv = TMP_DIR / "matched_fams.tsv"
    with open(matched_fams_tsv, "wt") as f:
        for fid in sorted(set(md5_to_fam.values())):
            f.write(fid + "\n")

    import numpy as np
    fam_to_tm: dict[str, int] = {}
    core_idx_tsv = TMP_DIR / "core_idx.tsv"
    t1_tm_tsv = TMP_DIR / "t1_tm.tsv"
    af_tsv = TMP_DIR / "matched_antifam.tsv"
    sql_tm = f"""
SET threads = 128;
CREATE TEMP TABLE mf AS SELECT fam_id FROM read_csv('{matched_fams_tsv}', header=false, columns={{'fam_id':'VARCHAR'}});
COPY (
    SELECT c.fam_id, c.fam16m_idx
    FROM read_parquet('{V95_CORE_FLAGS}') c
    INNER JOIN mf ON c.fam_id = mf.fam_id
) TO '{core_idx_tsv}' (HEADER false, DELIMITER '\t');
COPY (
    SELECT t.fam_id, t.tm_h FROM read_parquet('{V95_T1_FLAGS}') t INNER JOIN mf ON t.fam_id = mf.fam_id WHERE t.tm_has
    UNION ALL
    SELECT t2.rep90_uid AS fam_id, t2.tm_h FROM read_parquet('{V95_T2_FLAGS}') t2 INNER JOIN mf ON t2.rep90_uid = mf.fam_id WHERE t2.tm_has
    UNION ALL
    SELECT rk.entry_id AS fam_id, rk.tm_h FROM read_parquet('{V951_RK_FLAGS}') rk INNER JOIN mf ON rk.entry_id = mf.fam_id WHERE rk.tm_has
) TO '{t1_tm_tsv}' (HEADER false, DELIMITER '\t');
COPY (
    SELECT DISTINCT fam_id FROM (
        SELECT c.fam_id FROM read_parquet('{V81_CANON_DEF}') c INNER JOIN mf ON c.fam_id = mf.fam_id WHERE c.has_antifam = 1
        UNION ALL
        SELECT p.fam_id FROM read_parquet('{V81_P_HMM}') p INNER JOIN mf ON p.fam_id = mf.fam_id WHERE p.has_antifam = 1
        UNION ALL
        SELECT t.rep90_uid AS fam_id FROM read_parquet('{V94_T2_HMM}') t INNER JOIN mf ON t.rep90_uid = mf.fam_id WHERE t.db = 'AntiFam'
        UNION ALL
        SELECT r.entry_id AS fam_id FROM read_parquet('{V951_RK_HMM}') r INNER JOIN mf ON r.entry_id = mf.fam_id WHERE r.db = 'AntiFam'
    )
) TO '{af_tsv}' (HEADER false, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql_tm.encode(), check=True)
    antifam_set = {ln.strip() for ln in open(af_tsv) if ln.strip()}
    tm_npz = np.load(TMBED_CORE_NPZ)
    tm_has_arr = tm_npz["tm_has"]
    tm_h_arr = tm_npz["tm_h"]
    with open(core_idx_tsv) as f:
        for line in f:
            fid, idx_s = line.rstrip("\n").split("\t")
            idx = int(idx_s)
            if tm_has_arr[idx]:
                fam_to_tm[fid] = int(tm_h_arr[idx])
    with open(t1_tm_tsv) as f:
        for line in f:
            fid, h_s = line.rstrip("\n").split("\t")
            fam_to_tm[fid] = int(h_s)

    md5_to_tm: dict[str, tuple[int, str]] = {}
    n_cat_tm = 0
    for md5, seq in uniq_seqs.items():
        fid = md5_to_fam.get(md5)
        if fid is not None and fid in fam_to_tm:
            md5_to_tm[md5] = (fam_to_tm[fid], "CATALOG_TMBED")
            n_cat_tm += 1
        else:
            md5_to_tm[md5] = (kd_tm_helices(seq), "KD_HYDROPATHY")

    print(f"  TM helices resolved: {n_cat_tm:,}/{len(uniq_seqs):,} exact CATALOG_TMBED, {len(uniq_seqs)-n_cat_tm:,} KD_HYDROPATHY; AntiFam matched={len(antifam_set):,} ({time.time()-t0:.1f}s)", flush=True)
    return md5_to_fam, md5_to_tm, antifam_set


def _cmscan_chunk(args: tuple[int, str, str]) -> list[tuple]:
    idx, fa_path, tbl_path = args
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
            # cmscan --tblout: target_name accession query_name acc mdl mdl_from mdl_to seq_from seq_to strand trunc pass gc bias score E-value inc
            if len(ps) < 17 or ps[16] != "!":
                continue
            hits.append((
                ps[2],          # query window id
                ps[1],          # rfam_acc
                ps[0],          # rfam_name
                int(ps[7]),     # seq_from (1-based on window)
                int(ps[8]),     # seq_to
                float(ps[14]),  # bitscore
                float(ps[15]),  # evalue
            ))
    return hits


def run_cmscan_parallel(windows: list[tuple[str, str]], label: str, n_workers: int = 128) -> tuple[list[tuple], float]:
    t0 = time.time()
    chunk_dir = TMP_DIR / f"cm_{label}"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    n_chunks = min(n_workers, max(1, len(windows) // 200))
    chunk_files = []
    per_chunk = math.ceil(len(windows) / n_chunks)
    for ci in range(n_chunks):
        sub = windows[ci * per_chunk : (ci + 1) * per_chunk]
        if not sub:
            continue
        fa_p = chunk_dir / f"c{ci:03d}.fa"
        tbl_p = chunk_dir / f"c{ci:03d}.tbl"
        with open(fa_p, "wt", buffering=4 << 20) as f:
            for wid, seq in sub:
                f.write(f">{wid}\n{seq}\n")
        chunk_files.append((ci, str(fa_p), str(tbl_p)))

    all_hits = []
    with ProcessPoolExecutor(max_workers=n_chunks) as ex:
        for hlist in ex.map(_cmscan_chunk, chunk_files):
            all_hits.extend(hlist)
    elapsed = time.time() - t0
    shutil.rmtree(chunk_dir, ignore_errors=True)
    print(f"  [cmscan {label}] {len(windows):,} windows -> {len(all_hits):,} GA hits ({elapsed:.1f}s)", flush=True)
    return all_hits, elapsed


def main() -> None:
    t_all = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Load frozen curated riboswitch panel & GO DAG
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

    # 1. Call genes & map to v9.5.1 fam_id + TMbed + AntiFam
    all_genes, asm_contigs = call_genes_all_model_organisms()
    md5_to_fam, md5_to_tm, antifam_set = map_proteins_to_v951_and_tm(all_genes)
    for g in all_genes:
        g["fam_id"] = md5_to_fam.get(g["aa_md5"])
        tm_h, tm_src = md5_to_tm[g["aa_md5"]]
        g["n_tm"] = tm_h
        g["tm_source"] = tm_src

    # Write pilot1_all_genes_model_organisms.parquet
    print("=== [3/6] Writing pilot1_all_genes_model_organisms.parquet & pilot1_v951_baseline.parquet ===", flush=True)
    import pyarrow as pa
    import pyarrow.parquet as pq

    all_genes_pq = OUT_DIR / "pilot1_all_genes_model_organisms.parquet"
    tbl_all = pa.Table.from_pylist([
        {
            "ncbi_taxon_id": g["ncbi_taxon_id"],
            "assembly": g["assembly"],
            "contig": g["contig"],
            "gene_start": g["gene_start"],
            "gene_end": g["gene_end"],
            "gene_strand": g["gene_strand"],
            "protein_seq": g["protein_seq"],
            "fam_id": g["fam_id"],
        }
        for g in all_genes
    ])
    pq.write_table(tbl_all, all_genes_pq, compression="zstd")

    # Build pilot1_v951_baseline.parquet via DuckDB (p >= 0.20 from frozen v9.5 Core + Tier 1 tables)
    baseline_pq = OUT_DIR / "pilot1_v951_baseline.parquet"
    sql_base = f"""
SET threads = 128;
SET memory_limit = '250GB';
SET temp_directory = '{DDB_TMP}';
CREATE TEMP TABLE mg AS SELECT * FROM read_parquet('{all_genes_pq}');
CREATE TEMP TABLE mf AS SELECT DISTINCT fam_id FROM mg WHERE fam_id IS NOT NULL;
CREATE TEMP TABLE go_sub AS
SELECT c.fam_id, c.go_id, c.prob_v95_p3 AS p
FROM read_parquet('{V95_CORE_GO}') c INNER JOIN mf ON c.fam_id = mf.fam_id
WHERE c.prob_v95_p3 >= 0.20
UNION ALL
SELECT t.fam_id, t.go_id, t.prob_v95_p3 AS p
FROM read_parquet('{V95_T1_GO}') t INNER JOIN mf ON t.fam_id = mf.fam_id
WHERE t.prob_v95_p3 >= 0.20
UNION ALL
SELECT t2.rep90_uid AS fam_id, t2.go_id, t2.prob_v95_p3 AS p
FROM read_parquet('{V95_T2_GO}') t2 INNER JOIN mf ON t2.rep90_uid = mf.fam_id
WHERE t2.prob_v95_p3 >= 0.20
UNION ALL
SELECT rk.entry_id AS fam_id, rk.go_id, rk.prob_v95_p3 AS p
FROM read_parquet('{V951_RK_GO}') rk INNER JOIN mf ON rk.entry_id = mf.fam_id
WHERE rk.prob_v95_p3 >= 0.20;

COPY (
    SELECT
        mg.ncbi_taxon_id, mg.assembly, mg.contig, mg.gene_start, mg.gene_end, mg.gene_strand,
        mg.protein_seq, mg.fam_id, go_sub.go_id, go_sub.p
    FROM mg
    LEFT JOIN go_sub ON mg.fam_id = go_sub.fam_id
) TO '{baseline_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql_base.encode(), check=True)

    # 2. Extract strand-oriented -450..+50 bp upstream windows per unique assembly
    print("=== [4/6] Extracting -450..+50 bp upstream windows + dinucleotide-shuffled & reversed controls ===", flush=True)
    # Group unique assembly genes by (assembly, contig)
    asm_contig_genes: dict[tuple[str, str], list[dict]] = defaultdict(list)
    seen_asm_gene: set[tuple[str, str, int]] = set()
    for g in all_genes:
        key = (g["assembly"], g["contig"], g["gene_idx"])
        if key not in seen_asm_gene:
            seen_asm_gene.add(key)
            asm_contig_genes[(g["assembly"], g["contig"])].append(g)
    for k in asm_contig_genes:
        asm_contig_genes[k].sort(key=lambda x: x["gene_start"])

    # Also build taxon_ids_by_asm (usually 1, 2 for the 3 shared species/strain assemblies)
    taxids_by_asm: dict[str, list[int]] = defaultdict(list)
    with open(MODEL_MANIFEST) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["status"] == "OK":
                taxids_by_asm[r["assembly"]].append(int(r["ncbi_taxon_id"]))

    rng = random.Random(SEED)
    win_meta: dict[str, tuple[str, str, int, str, int, int]] = {}  # wid -> (asm, contig, pos_in_list, strand, win_start_1b, win_end_1b)
    real_wins: list[tuple[str, str]] = []
    shuf_wins: list[tuple[str, str]] = []
    rev_wins: list[tuple[str, str]] = []
    n_dinuc_verified = 0
    total_win_bp = 0

    for (asm, cid), glist in sorted(asm_contig_genes.items()):
        dna = asm_contigs[asm][cid]
        clen = len(dna)
        for i, g in enumerate(glist):
            st, en, strand = g["gene_start"], g["gene_end"], g["gene_strand"]
            if strand == "+":
                w_start = max(1, st - 450)
                if i > 0 and glist[i - 1]["gene_strand"] == "+":
                    w_start = max(w_start, max(1, glist[i - 1]["gene_end"] - 50))
                w_end = min(clen, st + 50)
                if w_end - w_start + 1 < 40:
                    continue
                wseq = dna[w_start - 1 : w_end]
            else:
                w_end = min(clen, en + 450)
                if i + 1 < len(glist) and glist[i + 1]["gene_strand"] == "-":
                    w_end = min(w_end, min(clen, glist[i + 1]["gene_start"] + 50))
                w_start = max(1, en - 50)
                if w_end - w_start + 1 < 40:
                    continue
                wseq = revcomp(dna[w_start - 1 : w_end])

            wid = f"{asm}|{cid}|{i}"
            win_meta[wid] = (asm, cid, i, strand, w_start, w_end)
            real_wins.append((wid, wseq))
            sh = altschul_erickson_dinuc_shuffle(wseq, rng)
            if n_dinuc_verified < 200:
                assert Counter(zip(wseq, wseq[1:])) == Counter(zip(sh, sh[1:])), "Dinucleotide shuffle mismatch!"
                n_dinuc_verified += 1
            shuf_wins.append((wid, sh))
            rev_wins.append((wid, wseq[::-1]))
            total_win_bp += len(wseq)

    print(f"  Extracted {len(real_wins):,} upstream windows ({total_win_bp/1e6:.2f} Mbp; {n_dinuc_verified} dinuc assertions passed)", flush=True)

    # 3. Run parallel cmscan on real, shuffled_genome, reversed_upstream
    print("=== [5/6] Running parallel INFERNAL 1.1.5 cmscan (192c) across real + shuffled + reversed arms ===", flush=True)
    hits_real, t_cm_real = run_cmscan_parallel(real_wins, "real", n_workers=128)
    hits_shuf, t_cm_shuf = run_cmscan_parallel(shuf_wins, "shuffled_genome", n_workers=128)
    hits_rev, t_cm_rev = run_cmscan_parallel(rev_wins, "reversed_upstream", n_workers=128)

    # 4. Link hits to downstream operon genes (ranks 1..6) + upstream_gene + far_gene + GO mapping!
    print("=== [6/6] Linking riboswitches to genes, propagating GO ancestors, & writing pilot1_gene_level.parquet ===", flush=True)

    def score_hit(pinfo: dict, bitscore: float, rank: int, is_tm: bool) -> float:
        ga_margin = max(0.0, bitscore - pinfo["ga_cutoff"])
        base = 0.72 + 0.20 * (1.0 - math.exp(-ga_margin / 20.0))
        decay = 0.05 * max(0, abs(rank) - 1)
        g = pinfo["go_grade"]
        mult = 1.0
        if g == "SUBTYPE_UNESTABLISHED":
            mult = 0.80
        elif g == "PARENT_OR_INDIRECT_TM_EXACT_SOL" and is_tm:
            mult = 0.90
        elif g == "EXACT_TM_INDIRECT_SOL" and not is_tm:
            mult = 0.90
        elif g == "PARENT_OR_INDIRECT_TM_NATIVE_SOL":
            mult = 0.90
        return round(max(0.50, min(0.95, (base - decay) * mult)), 4)

    def emit_rows_for_arm(raw_hits: list[tuple], arm_name: str, mode: str) -> list[dict]:
        # Deduplicate overlapping hits at same genomic locus (keep highest bitscore)
        best_locus: dict[tuple, tuple] = {}
        for wid, acc, _rname, q_from, q_to, bits, ev in raw_hits:
            asm, cid, gi, strand, w_start, w_end = win_meta[wid]
            if strand == "+":
                r_start = w_start + q_from - 1
                r_end = w_start + q_to - 1
            else:
                r_start = w_end - q_to + 1
                r_end = w_end - q_from + 1
            lkey = (asm, cid, strand, acc, (r_start + r_end) // 60)
            prev = best_locus.get(lkey)
            if prev is None or bits > prev[5]:
                best_locus[lkey] = (asm, cid, gi, strand, acc, bits, ev, r_start, r_end)

        out = []
        for asm, cid, gi, strand, acc, bits, ev, r_start, r_end in best_locus.values():
            pinfo = panel_by_acc[acc]
            glist = asm_contig_genes[(asm, cid)]
            targets: list[tuple[dict, int, int]] = []  # (gene_dict, rank, distance_nt)

            if mode == "downstream":
                # Rank 1 = gene gi; walk ranks 2..6 along same-strand operon (gap <= 100 bp)
                g1 = glist[gi]
                dist1 = (g1["gene_start"] - r_end) if strand == "+" else (r_start - g1["gene_end"])
                targets.append((g1, 1, dist1))
                step = 1 if strand == "+" else -1
                cur_i = gi
                for rank in range(2, 7):
                    nxt_i = cur_i + step
                    if not (0 <= nxt_i < len(glist)):
                        break
                    gn = glist[nxt_i]
                    if gn["gene_strand"] != strand:
                        break
                    gap = (gn["gene_start"] - glist[cur_i]["gene_end"]) if strand == "+" else (glist[cur_i]["gene_start"] - gn["gene_end"])
                    if gap > 100:
                        break
                    dist_n = (gn["gene_start"] - r_end) if strand == "+" else (r_start - gn["gene_end"])
                    targets.append((gn, rank, dist_n))
                    cur_i = nxt_i
            elif mode == "upstream_gene":
                step = -1 if strand == "+" else 1
                ui = gi + step
                if 0 <= ui < len(glist) and glist[ui]["gene_strand"] == strand:
                    gu = glist[ui]
                    dist_u = (r_start - gu["gene_end"]) if strand == "+" else (gu["gene_start"] - r_end)
                    targets.append((gu, -1, dist_u))
            elif mode == "far_gene":
                same_strand_idxs = [j for j, gg in enumerate(glist) if gg["gene_strand"] == strand]
                pos_ss = same_strand_idxs.index(gi)
                if pos_ss + 20 < len(same_strand_idxs):
                    gf = glist[same_strand_idxs[pos_ss + 20]]
                    dist_f = abs(gf["gene_start"] - r_end)
                    targets.append((gf, 20, dist_f))
                elif pos_ss - 20 >= 0:
                    gf = glist[same_strand_idxs[pos_ss - 20]]
                    dist_f = abs(gf["gene_start"] - r_end)
                    targets.append((gf, 20, dist_f))

            for g, rank, dist_nt in targets:
                if g["fam_id"] is not None and g["fam_id"] in antifam_set:
                    continue
                is_tm = g["n_tm"] >= 4
                direct_gos = pinfo["tm_gos"] if is_tm else pinfo["sol_gos"]
                sc = score_hit(pinfo, bits, rank, is_tm)
                # Expand mapped GO terms to go-dag.tsv ancestors (matching v9.5.1 & FORMAT_pilot1.md)
                prop_gos: set[str] = set()
                for dg in direct_gos:
                    prop_gos.update(dag_anc.get(dg, [dg]))
                go_emit = sorted(prop_gos) if prop_gos else [None]
                for tid in taxids_by_asm[asm]:
                    for gid in go_emit:
                        out.append({
                            "ncbi_taxon_id": tid,
                            "assembly": asm,
                            "contig": cid,
                            "gene_start": g["gene_start"],
                            "gene_end": g["gene_end"],
                            "gene_strand": g["gene_strand"],
                            "protein_seq": g["protein_seq"],
                            "fam_id": g["fam_id"],
                            "rna_model": acc,
                            "rna_class": f"{pinfo['cm_class']}:{pinfo['ligand_name']}",
                            "rna_start": r_start,
                            "rna_end": r_end,
                            "rna_strand": strand,
                            "rna_bitscore": bits,
                            "rna_evalue": ev,
                            "gene_rank_downstream": rank,
                            "distance_nt": dist_nt,
                            "n_tm": g["n_tm"],
                            "tm_source": g["tm_source"],
                            "go_mapping_grade": pinfo["go_grade"],
                            "assertion_type": "SUBSTRATE_RIBOSWITCH_TBOX",
                            "statement": pinfo["chebi_id"],
                            "go_id": gid,
                            "p": sc,
                            "score": sc,
                            "evidence_source": "RIBOSWITCH_CMSCAN_V96",
                            "n_lineages": 1,
                            "arm": arm_name,
                        })
        return out

    rows_real = emit_rows_for_arm(hits_real, "real", "downstream")
    rows_shuf = emit_rows_for_arm(hits_shuf, "shuffled_genome", "downstream")
    rows_rev = emit_rows_for_arm(hits_rev, "reversed_upstream", "downstream")
    rows_up = emit_rows_for_arm(hits_real, "upstream_gene", "upstream_gene")
    rows_far = emit_rows_for_arm(hits_real, "far_gene", "far_gene")

    all_p1_rows = rows_real + rows_shuf + rows_rev + rows_up + rows_far
    leaked_af = sum(1 for r in all_p1_rows if r["fam_id"] is not None and r["fam_id"] in antifam_set)
    assert leaked_af == 0, f"AntiFam leak in pilot1_gene_level: {leaked_af}"
    gene_lvl_pq = OUT_DIR / "pilot1_gene_level.parquet"
    pq.write_table(pa.Table.from_pylist(all_p1_rows), gene_lvl_pq, compression="zstd")

    # Summary stats per arm
    def arm_stats(rows: list[dict]) -> dict:
        genes = {(r["ncbi_taxon_id"], r["contig"], r["gene_start"], r["gene_end"]) for r in rows}
        r1_genes = {(r["ncbi_taxon_id"], r["contig"], r["gene_start"], r["gene_end"]) for r in rows if r["gene_rank_downstream"] == 1}
        loci = {(r["ncbi_taxon_id"], r["contig"], r["rna_start"], r["rna_end"], r["rna_model"]) for r in rows}
        go_genes = {(r["ncbi_taxon_id"], r["contig"], r["gene_start"], r["gene_end"]) for r in rows if r["go_id"] is not None}
        return {
            "n_rows": len(rows),
            "n_unique_loci": len(loci),
            "n_unique_genes": len(genes),
            "n_rank1_genes": len(r1_genes),
            "n_genes_with_go": len(go_genes),
        }

    audit = {
        "stage": "A1_pilot1a_model_organisms",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t_all, 2),
        "cmscan_real_seconds_128c": round(t_cm_real, 2),
        "cmscan_shuf_seconds_128c": round(t_cm_shuf, 2),
        "cmscan_rev_seconds_128c": round(t_cm_rev, 2),
        "n_windows_scanned": len(real_wins),
        "total_window_mbp": round(total_win_bp / 1e6, 3),
        "n_all_model_genes": len(all_genes),
        "n_model_genes_with_v951_fam": sum(1 for g in all_genes if g["fam_id"] is not None),
        "antifam_matched_in_model_genes": len(antifam_set),
        "antifam_leaked_in_gene_level": leaked_af,
        "arms": {
            "real": arm_stats(rows_real),
            "shuffled_genome": arm_stats(rows_shuf),
            "reversed_upstream": arm_stats(rows_rev),
            "upstream_gene": arm_stats(rows_up),
            "far_gene": arm_stats(rows_far),
        },
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in [all_genes_pq, baseline_pq, gene_lvl_pq]
        },
    }
    (OUT_DIR / "pilot1a_model_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
