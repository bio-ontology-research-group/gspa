#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 3 — 10,000-Structure Domain-Splitting Trial (Merizo + Foldseek).

Implements LOOP_PROTOCOL.md Step 3, cx-domain-chop-defer/verdict.md, and
questions/01-stageb-donor-and-step3.answer.md strictly under two-party blindness:
  1. Reads public/targets_b3.tsv (10,000 target families) and joins ONLY to our
     label-free b3_pdb_manifest.parquet to locate each structure PDB inside
     eq-gpu-annot-20261030.tar or folding-esmfold.tar.
  2. Extracts all intact full-chain PDBs into a job-local temp directory.
  3. Runs genuine Merizo (Lau et al., 2023; length-conditional iterative mode,
     --length_conditional_iterate equivalent) in parallel across 96 CPU workers
     (torch threads=2 each = 192 cores), writing one PDB per predicted domain
     and recording (domain_id, domain_start, domain_end, n_domains, domain_plddt,
     domain_conf, domain_chopping_str).
  4. Runs Foldseek easy-search (inside foldseek.sif via singularity) identically on
     BOTH full_chain PDBs AND Merizo-chopped domain PDBs against:
       - Primary DB: fsdb_sprot217k (exact Swiss-Prot structure DB used in Pilot 2;
         carries UniProt EC labels via sprot_all_tax_ec_go.tsv.gz & hub QC filter).
       - Secondary DB (descriptive fold-hit recovery): pdb100.sqsh (/pdb100/pdb).
  5. Applies FROZEN Stage A Pilot 2 fold gates UNCHANGED (zero re-tuning!):
       - CHEMISTRY_CLASS_FOLD (3-digit EC): top_bits >= 140, ec3_purity >= 0.60, ec3_margin >= 20
       - EXACT_ACTIVITY_FOLD_ONLY (4-digit EC): top_bits >= 300, ec3_purity >= 0.55, best_ec4 != None
     across 4 arms (same families in each):
       - full_chain
       - chopped (one row per domain passing gate, with domain_start/end, n_domains, domain_plddt)
       - full_chain_random_fold_hit (same-part one-to-one shuffle control)
       - chopped_random_fold_hit (same-part one-to-one shuffle control)
  6. Writes under work/stage_b_b3_domain_chop/:
       - b3_domain_chop_ec_calls.parquet
       - b3_merizo_domains.parquet
       - b3_pdb100_hits.parquet
       - b3_domain_chop_audit.json (exact separate timings for extract, Merizo, Foldseek sprot,
         Foldseek pdb100, and domain-count distribution)
  7. Cleans up ALL temporary PDB/Foldseek directories inside the job (zero loose PDB files).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import tarfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b3_domain_chop"
MANIFEST_PQ = OUT_DIR / "b3_pdb_manifest.parquet"
TARGETS_B3_TSV = ROOT / "gspa-v9.6/eval/stage_b/targets_b3.tsv"
P2_TARGETS_TSV = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"
SB_TARGETS_TSV = ROOT / "gspa-v9.6/eval/stage_b/targets_stageB.tsv"

P2_FROZEN_PARAMS = ROOT / "gspa-v9.6/stage_a_predictions/pilot2_struct_neighbor/pilot2_frozen_params.json"
B2_FROZEN_CAL = ROOT / "gspa-v9.6/stage_b_predictions/b2_chem_recal/b2_chem_calibrator.json"
SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"
HUB_AUDIT_PQ = ROOT / "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet"

FSDB_SPROT = ROOT / "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k"
PDB100_SQSH = Path("/project/k10018/sw/db/proteome-structures-20261205/foldseek/pdb100.sqsh")
FOLDSEEK_SIF = Path("/project/k10018/sw/images/eq-annot/foldseek.sif")
MERIZO_DIR = ROOT / "gspa-v9.6/tools/Merizo"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
SEED = 20261209

# Globals initialized per Merizo worker process
_W_NET = None
_W_SEGMENT = None
_W_REMAP = None
_W_FORMAT = None
_W_DOM_OUT = None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_ec_tokens(raw: str) -> tuple[set[str], set[str], set[str]]:
    ec1s, ec3s, ec4s = set(), set(), set()
    if not raw:
        return ec1s, ec3s, ec4s
    for tok in re.split(r"[;,\s]+", raw.strip()):
        tok = tok.replace("EC:", "").replace("ec:", "").strip()
        if not tok:
            continue
        m4 = EC4_RE.match(tok)
        if m4:
            ec4s.add(tok)
            ec3s.add(f"{m4.group(1)}.{m4.group(2)}.{m4.group(3)}.-")
            ec1s.add(m4.group(1))
        else:
            m3 = EC3_RE.match(tok)
            if m3:
                ec3s.add(f"{m3.group(1)}.{m3.group(2)}.{m3.group(3)}.-")
                ec1s.add(m3.group(1))
    return ec1s, ec3s, ec4s


def _init_merizo_worker(dom_out_str: str, n_threads: int) -> None:
    global _W_NET, _W_SEGMENT, _W_REMAP, _W_FORMAT, _W_DOM_OUT
    import torch
    torch.set_num_threads(n_threads)
    sys.path.insert(0, str(MERIZO_DIR))
    from model.network import Merizo
    from predict import read_split_weight_files, segment
    from model.utils.utils import remap_ids, format_dom_str

    net = Merizo().to("cpu")
    weights = read_split_weight_files(str(MERIZO_DIR / "weights"))
    net.load_state_dict(weights, strict=True)
    net.eval()
    _W_NET = net
    _W_SEGMENT = segment
    _W_REMAP = remap_ids
    _W_FORMAT = format_dom_str
    _W_DOM_OUT = Path(dom_out_str)


def _format_single_domain_segments(rnums: list[int]) -> str:
    """Compact contiguous segments string like '1-45_120-180' for a single domain."""
    if not rnums:
        return ""
    sr = sorted(set(rnums))
    segs = []
    s = p = sr[0]
    for r in sr[1:]:
        if r == p + 1:
            p = r
        else:
            segs.append(f"{s}-{p}")
            s = p = r
    segs.append(f"{s}-{p}")
    return "_".join(segs)


def _normalize_qid(raw: str, known: set[str]) -> str | None:
    """Losslessly map Foldseek query IDs (X, X.pdb, X_A, X.pdb_A) back to known query IDs."""
    if raw in known:
        return raw
    c = raw[:-4] if raw.endswith(".pdb") else raw
    if c in known:
        return c
    # Foldseek often appends _<chain> (e.g. F000123_A or F000123.pdb_A)
    if "_" in raw:
        base = raw.rsplit("_", 1)[0]
        if base in known:
            return base
        if base.endswith(".pdb") and base[:-4] in known:
            return base[:-4]
    return None


def _run_merizo_one(item: tuple[str, str]) -> dict:
    """Run genuine Merizo on one PDB file, write one PDB per domain, return metadata."""
    import torch
    fam_id, pdb_path = item
    try:
        # Parse PDB ATOM lines once: detect chain ID + per-residue B-factors (pLDDT)
        res_lines: dict[int, list[str]] = defaultdict(list)
        ca_bfac: dict[int, float] = {}
        detected_chain = ""
        with open(pdb_path) as f:
            for ln in f:
                if ln.startswith("ATOM  "):
                    if not detected_chain and len(ln) > 21 and ln[21].strip():
                        detected_chain = ln[21]
                    try:
                        rnum = int(ln[22:26].strip())
                    except ValueError:
                        continue
                    res_lines[rnum].append(ln)
                    if ln[12:16].strip() == "CA":
                        try:
                            ca_bfac[rnum] = float(ln[60:66].strip())
                        except ValueError:
                            pass
        pdb_chain = detected_chain or "A"

        with torch.no_grad():
            feats = _W_SEGMENT(
                pdb_path, _W_NET, "cpu",
                length_conditional_iterate=True,
                iterate=False,
                max_iterations=5,
                shuffle_indices=False,
                pdb_chain=pdb_chain,
            )
            dom_ids = feats["domain_ids"]
            dom_ids, ndoms = _W_REMAP(dom_ids)
            conf_res = feats["conf_res"]
            ri = feats["ri"]  # residue indices from PDB (1-based)
            nres = int(feats["nres"])

        # Normalize B-factor scale to [0, 1] if stored in 0..100
        max_b = max(ca_bfac.values()) if ca_bfac else 1.0
        scale = 100.0 if max_b > 1.5 else 1.0
        full_plddt = (sum(ca_bfac.values()) / len(ca_bfac) / scale) if ca_bfac else -1.0

        dom_ids_list = dom_ids.cpu().tolist()
        conf_list = conf_res.cpu().tolist()
        ri_list = ri.cpu().tolist() if hasattr(ri, "cpu") else list(range(1, nres + 1))

        dom_str = _W_FORMAT(dom_ids, ri) if ndoms > 0 else "no_domains"
        domains_out = []
        for d in range(1, int(ndoms) + 1):
            rnums = [int(r) for r, did in zip(ri_list, dom_ids_list) if int(did) == d]
            confs = [float(c) for c, did in zip(conf_list, dom_ids_list) if int(did) == d]
            if not rnums:
                continue
            rset = set(rnums)
            d_start = min(rnums)
            d_end = max(rnums)
            d_len = len(rset)
            d_segs = _format_single_domain_segments(rnums)
            bvals = [ca_bfac[r] / scale for r in rset if r in ca_bfac]
            d_plddt = round(sum(bvals) / len(bvals), 4) if bvals else round(full_plddt, 4)
            d_conf = round(sum(confs) / len(confs), 4) if confs else 0.0
            dom_id = f"{fam_id}__D{d}"
            dom_pdb = _W_DOM_OUT / f"{dom_id}.pdb"
            with open(dom_pdb, "wt") as fout:
                for rnum in sorted(rset):
                    for ln in res_lines.get(rnum, ()):
                        fout.write(ln)
                fout.write("END\n")
            domains_out.append({
                "fam_id": fam_id,
                "domain_id": dom_id,
                "domain_idx": d,
                "n_domains": int(ndoms),
                "domain_start": d_start,
                "domain_end": d_end,
                "domain_len": d_len,
                "domain_segments": d_segs,
                "domain_plddt": d_plddt,
                "domain_conf": d_conf,
                "full_nres": nres,
                "full_plddt": round(full_plddt, 4),
                "dom_chopping_str": dom_str,
            })
        return {
            "fam_id": fam_id,
            "status": "ok",
            "pdb_chain": pdb_chain,
            "nres": nres,
            "full_plddt": round(full_plddt, 4),
            "n_domains": int(ndoms),
            "dom_chopping_str": dom_str,
            "domains": domains_out,
        }
    except Exception as e:
        return {
            "fam_id": fam_id,
            "status": f"err:{type(e).__name__}:{str(e)[:120]}",
            "pdb_chain": "",
            "nres": 0,
            "full_plddt": -1.0,
            "n_domains": 0,
            "dom_chopping_str": "",
            "domains": [],
        }


def run_foldseek_easy_search(query_dir: Path, target_db: str, out_tsv: Path, tmp_dir: Path, threads: int, mount_pdb100: bool) -> float:
    t0 = time.time()
    tmp_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "singularity", "exec",
        "--bind", "/scratch/project/k10018:/scratch/project/k10018",
        "--bind", "/project/k10018:/project/k10018",
    ]
    if mount_pdb100:
        cmd += ["--bind", f"{PDB100_SQSH}:/pdb100:image-src=/"]
    cmd += [
        str(FOLDSEEK_SIF),
        "foldseek", "easy-search",
        str(query_dir), target_db, str(out_tsv), str(tmp_dir),
        "--threads", str(threads),
        "-e", "1e-3",
        "--max-seqs", "300",
        "--format-output", "query,target,fident,bits,evalue,qcov,tcov",
        "-v", "1",
    ]
    subprocess.run(cmd, check=True)
    shutil.rmtree(tmp_dir, ignore_errors=True)
    return round(time.time() - t0, 2)


def extract_manifest_pdbs(man_rows: dict[str, dict], out_dir: Path) -> int:
    """Extract PDBs for a dict of {fam_id: manifest_row} from outer/nested tarballs."""
    by_arch: dict[str, dict[str, dict[str, str]]] = defaultdict(lambda: defaultdict(dict))
    for fid, row in man_rows.items():
        by_arch[row["source_archive"]][row["chunk_tar"]][row["pdb_member"]] = fid

    n_extracted = 0
    for arch_path, chunk_dict in sorted(by_arch.items()):
        with tarfile.open(arch_path, "r") as outer_tf:
            if "" in chunk_dict:
                direct_map = chunk_dict[""]
                for m in outer_tf:
                    if m.isfile() and m.name in direct_map:
                        fid = direct_map[m.name]
                        ef = outer_tf.extractfile(m)
                        if ef is not None:
                            data = ef.read()
                            if m.name.endswith(".gz"):
                                data = gzip.decompress(data)
                            (out_dir / f"{fid}.pdb").write_bytes(data)
                            n_extracted += 1
            needed_chunks = {k: v for k, v in chunk_dict.items() if k != ""}
            if needed_chunks:
                for m in outer_tf:
                    if m.isfile() and m.name in needed_chunks:
                        mmap = needed_chunks[m.name]
                        ef = outer_tf.extractfile(m)
                        if ef is None:
                            continue
                        with tarfile.open(fileobj=io.BytesIO(ef.read()), mode="r") as inner_tf:
                            for im in inner_tf:
                                if not im.isfile():
                                    continue
                                bname = os.path.basename(im.name)
                                fid = mmap.get(im.name) or mmap.get(bname)
                                if fid is not None:
                                    ief = inner_tf.extractfile(im)
                                    if ief is not None:
                                        data = ief.read()
                                        if im.name.endswith(".gz"):
                                            data = gzip.decompress(data)
                                        (out_dir / f"{fid}.pdb").write_bytes(data)
                                        n_extracted += 1
    return n_extracted


def run_smoke_test() -> None:
    """Fast compute-node smoke test verifying archive extraction + Merizo + Foldseek vs fsdb_sprot217k & pdb100.sqsh."""
    t0 = time.time()
    job_tmp = Path(os.environ.get("TMPDIR", str(OUT_DIR / "_tmp_smoke"))) / "b3_smoke"
    full_dir = job_tmp / "full"
    dom_dir = job_tmp / "dom"
    full_dir.mkdir(parents=True, exist_ok=True)
    dom_dir.mkdir(parents=True, exist_ok=True)

    # Include Merizo examples + 6 real ESMFold PDBs from b3_pdb_manifest.parquet (2 per cohort)
    items = []
    for p in sorted((MERIZO_DIR / "examples").glob("*.pdb")):
        fid = p.stem
        dst = full_dir / f"{fid}.pdb"
        shutil.copy2(p, dst)
        items.append((fid, str(dst)))

    real_man = {}
    if MANIFEST_PQ.exists():
        # Pick 2 long structures (>=300 aa) from each cohort_tag (ZERO labels touched)
        tbl = pq.read_table(MANIFEST_PQ).to_pylist()
        seen_c = Counter()
        for row in tbl:
            ct = row["cohort_tag"]
            if seen_c[ct] < 2 and row["aa_len"] >= 300:
                real_man[row["fam_id"]] = row
                seen_c[ct] += 1
            if len(real_man) >= 6:
                break
        n_ext = extract_manifest_pdbs(real_man, full_dir)
        assert n_ext == len(real_man), f"Smoke extract mismatch {n_ext} vs {len(real_man)}"
        for fid in sorted(real_man.keys()):
            items.append((fid, str(full_dir / f"{fid}.pdb")))

    _init_merizo_worker(str(dom_dir), 4)
    res = [_run_merizo_one(it) for it in items]
    known_full = {it[0] for it in items}
    known_dom = {d["domain_id"] for r in res for d in r["domains"]}

    t_sp_full = run_foldseek_easy_search(full_dir, str(FSDB_SPROT), job_tmp / "sp_full.tsv", job_tmp / "ft1", 32, False)
    t_sp_dom = run_foldseek_easy_search(dom_dir, str(FSDB_SPROT), job_tmp / "sp_dom.tsv", job_tmp / "ft2", 32, False)
    t_p100_full = run_foldseek_easy_search(full_dir, "/pdb100/pdb", job_tmp / "p100_full.tsv", job_tmp / "ft3", 32, True)
    t_p100_dom = run_foldseek_easy_search(dom_dir, "/pdb100/pdb", job_tmp / "p100_dom.tsv", job_tmp / "ft4", 32, True)

    def check_tsv(p: Path, known: set[str]) -> dict:
        n_tot = 0
        n_unmatched = 0
        samples = []
        if p.exists():
            with open(p) as f:
                for ln in f:
                    n_tot += 1
                    ps = ln.rstrip("\n").split("\t")
                    if len(samples) < 3:
                        samples.append(ps[:5])
                    if _normalize_qid(ps[0], known) is None:
                        n_unmatched += 1
        return {"rows": n_tot, "unmatched_qids": n_unmatched, "samples": samples}

    summary = {
        "smoke_ok": True,
        "wall_seconds": round(time.time() - t0, 2),
        "n_real_manifest_pdbs_tested": len(real_man),
        "merizo_results": [{k: v for k, v in r.items() if k != "domains"} for r in res],
        "n_domains_written": len(known_dom),
        "foldseek_checks": {
            "sprot_full": {"sec": t_sp_full, **check_tsv(job_tmp / "sp_full.tsv", known_full)},
            "sprot_dom": {"sec": t_sp_dom, **check_tsv(job_tmp / "sp_dom.tsv", known_dom)},
            "pdb100_full": {"sec": t_p100_full, **check_tsv(job_tmp / "p100_full.tsv", known_full)},
            "pdb100_dom": {"sec": t_p100_dom, **check_tsv(job_tmp / "p100_dom.tsv", known_dom)},
        },
    }
    for k, v in summary["foldseek_checks"].items():
        assert v["unmatched_qids"] == 0, f"Unmatched qids in {k}: {v}"
    shutil.rmtree(job_tmp, ignore_errors=True)
    print(json.dumps(summary, indent=2), flush=True)


def load_sprot_and_hub() -> tuple[dict, dict]:
    sprot_ec: dict[str, tuple[set[str], set[str], set[str], str]] = {}
    with gzip.open(SPROT_META, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix_lin = hdr.index("Taxonomic lineage (Ids)")
        ix_ec = hdr.index("EC number")
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) <= ix_ec:
                continue
            ec_raw = ps[ix_ec].strip()
            if not ec_raw:
                continue
            e1, e3, e4 = parse_ec_tokens(ec_raw)
            if not e3:
                continue
            lin = ps[ix_lin]
            if " 2 (" in (" " + lin):
                dom = "Bacteria"
            elif " 2157 (" in (" " + lin):
                dom = "Archaea"
            elif " 2759 (" in (" " + lin):
                dom = "Eukarya"
            else:
                dom = "Other"
            sprot_ec[ps[0]] = (e1, e3, e4, dom)

    hub_tbl = pq.read_table(HUB_AUDIT_PQ, columns=["target", "template_qc_class"])
    tpl_qc = dict(zip(hub_tbl["target"].to_pylist(), hub_tbl["template_qc_class"].to_pylist()))
    return sprot_ec, tpl_qc


def score_b2_frozen(
    fi: float, bits: float, pur: float, mar: float, qcov: float, tcov: float, ev: float, n_hits: int, w: list[float]
) -> float:
    """Apply FROZEN Step 2 b2_chem_calibrator.json logreg_continuous weights with ZERO refit (is_t1=0, is_fs=1)."""
    ev_c = max(1e-300, float(ev))
    neg_log10_ev = min(50.0, -math.log10(ev_c)) / 20.0
    l_bits = math.log1p(max(0.0, bits) / 100.0)
    x = [
        1.0,
        fi,
        min(fi, 0.15),
        max(0.0, min(fi, 0.30) - 0.15),
        max(0.0, fi - 0.30),
        l_bits,
        neg_log10_ev,
        pur,
        math.log1p(max(0.0, mar) / 50.0),
        min(qcov, tcov),
        math.log1p(float(n_hits)),
        0.0,   # is_t1prok = 0 (Swiss-Prot 3D structure search)
        1.0,   # is_foldseek_sprot = 1 (3D PDB Foldseek vs Swiss-Prot)
        0.0,   # is_t1prok * fident
        0.0,   # is_t1prok * log1p(bits/100)
        fi,    # is_foldseek_sprot * fident
    ]
    z = sum(wi * xi for wi, xi in zip(w, x))
    z = max(-30.0, min(30.0, z))
    p = 1.0 / (1.0 + math.exp(-z))
    return round(max(0.01, min(0.995, p)), 4)


def score_sprot_hits_frozen_pilot2(
    tsv_path: Path,
    known_qids: set[str],
    sprot_ec: dict,
    tpl_qc: dict,
    p2_params: dict,
    b2_weights: list[float],
) -> tuple[dict[str, dict], dict[str, dict], dict]:
    """Apply EXACT frozen Pilot 2 non-hub fold accumulation & EC3/EC4 gates + frozen Step 2 b2 score (zero refit).
    Also returns best raw Swiss-Prot hit (any protein, EC or non-EC) per query_id for descriptive dark-half recovery."""
    ec3_acc: dict[str, dict[str, list]] = defaultdict(dict)
    ec4_acc: dict[str, dict[str, list]] = defaultdict(dict)
    raw_best: dict[str, dict] = {}
    stats = {"raw_rows": 0, "unmatched_qids": 0, "matched_qids": 0}

    if not tsv_path.exists():
        return {}, {}, stats

    matched_set = set()
    with open(tsv_path, "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 7:
                continue
            stats["raw_rows"] += 1
            qid = _normalize_qid(ps[0], known_qids)
            if qid is None:
                stats["unmatched_qids"] += 1
                continue
            matched_set.add(qid)
            target = ps[1]
            # Strip AF-/version wrappers if any (fsdb_sprot217k uses bare UniProt accessions)
            if target.startswith("AF-") and "-F" in target:
                target = target.split("-")[1]
            fident, bits, ev, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            if fident > 1.0:
                fident /= 100.0
            is_hub = tpl_qc.get(target, "UNKNOWN").startswith("HUB_")

            # Track best raw Swiss-Prot hit (excluding HUB_ templates) for descriptive dark-half hit recovery
            if not is_hub:
                prev_raw = raw_best.get(qid)
                if prev_raw is None or bits > prev_raw["bits"]:
                    raw_best[qid] = {
                        "sprot_target": target,
                        "fident": round(fident, 4),
                        "bits": round(bits, 2),
                        "evalue": ev,
                        "qcov": round(qcov, 4),
                        "tcov": round(tcov, 4),
                        "has_sprot_ec": target in sprot_ec,
                    }

            if is_hub:
                continue
            sp = sprot_ec.get(target)
            if sp is None:
                continue
            _, e3s, e4s, dom = sp
            if bits < 80.0 or ev > 1e-3:
                continue
            if dom == "Eukarya" and fident < 0.20 and bits < 250.0:
                continue

            d3 = ec3_acc[qid]
            for e3 in e3s:
                cur = d3.get(e3)
                if cur is None:
                    d3[e3] = [bits, bits, ev, target, qcov, tcov, fident, 1]
                else:
                    cur[1] += bits
                    cur[7] += 1
                    if bits > cur[0]:
                        cur[0] = bits; cur[2] = ev; cur[3] = target
                        cur[4] = qcov; cur[5] = tcov; cur[6] = fident
            d4 = ec4_acc[qid]
            for e4 in e4s:
                cur = d4.get(e4)
                if cur is None or bits > cur[0]:
                    d4[e4] = [bits, ev, target, qcov, tcov, fident]

    stats["matched_qids"] = len(matched_set)
    assert stats["unmatched_qids"] == 0, f"Foldseek unmatched query IDs in {tsv_path}: {stats}"

    out: dict[str, dict] = {}
    for qid, d3 in ec3_acc.items():
        ranked = sorted(d3.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        top_ec3, top_v = ranked[0]
        sec_bits = ranked[1][1][0] if len(ranked) > 1 else 0.0
        tot_sum = sum(v[1] for _, v in ranked)
        purity = top_v[1] / max(1e-9, tot_sum)
        margin = top_v[0] - sec_bits

        b_tier = "hi" if top_v[0] >= 350.0 else ("mid" if top_v[0] >= 200.0 else "lo")
        p_tier = "pure" if purity >= 0.85 else "mix"
        sc_old = float(p2_params["chem_cal"].get(f"sprot|{b_tier}|{p_tier}", p2_params["chem_cal"]["default"]))
        sc_b2 = score_b2_frozen(top_v[6], top_v[0], purity, margin, top_v[4], top_v[5], top_v[2], top_v[7], b2_weights)

        ec4s_in_top = [(e4, v) for e4, v in ec4_acc.get(qid, {}).items() if e4.startswith(top_ec3[:-1])]
        ec4s_in_top.sort(key=lambda kv: (-kv[1][0], kv[0]))
        best_ec4 = ec4s_in_top[0][0] if ec4s_in_top else None
        best_ec4_v = ec4s_in_top[0][1] if ec4s_in_top else None

        calls = []
        if (
            top_v[0] >= p2_params["chem_min_bits"]
            and purity >= p2_params["chem_min_purity"]
            and margin >= p2_params["chem_min_margin"]
        ):
            calls.append({
                "assertion_type": "CHEMISTRY_CLASS_FOLD",
                "statement_kind": "EC",
                "statement": top_ec3,
                "score": sc_b2,
                "score_old_pilot2": sc_old,
                "fold_hit_id": top_v[3],
                "fold_evalue": top_v[2],
                "best_fident": round(top_v[6], 4),
                "top_qcov": round(top_v[4], 4),
                "top_tcov": round(top_v[5], 4),
                "top_bits": round(top_v[0], 2),
                "ec3_purity": round(purity, 4),
                "ec3_margin": round(margin, 2),
            })
        if (
            top_v[0] >= 300.0
            and purity >= p2_params["cx_min_fold_purity"]
            and best_ec4 is not None
        ):
            calls.append({
                "assertion_type": "EXACT_ACTIVITY_FOLD_ONLY",
                "statement_kind": "EC",
                "statement": best_ec4,
                "score": sc_b2,
                "score_old_pilot2": sc_old,
                "fold_hit_id": best_ec4_v[2],
                "fold_evalue": best_ec4_v[1],
                "best_fident": round(best_ec4_v[5], 4),
                "top_qcov": round(best_ec4_v[3], 4),
                "top_tcov": round(best_ec4_v[4], 4),
                "top_bits": round(top_v[0], 2),
                "ec3_purity": round(purity, 4),
                "ec3_margin": round(margin, 2),
            })
        if calls:
            out[qid] = {"calls": calls}
    return out, raw_best, stats


def parse_pdb100_best(tsv_path: Path, known_qids: set[str]) -> tuple[dict[str, dict], dict]:
    """Keep best pdb100 hit (by bitscore) per query_id (fam_id or domain_id)."""
    best: dict[str, dict] = {}
    stats = {"raw_rows": 0, "unmatched_qids": 0, "matched_qids": 0}
    if not tsv_path.exists():
        return best, stats
    with open(tsv_path, "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 7:
                continue
            stats["raw_rows"] += 1
            qid = _normalize_qid(ps[0], known_qids)
            if qid is None:
                stats["unmatched_qids"] += 1
                continue
            fident, bits, ev, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            if fident > 1.0:
                fident /= 100.0
            prev = best.get(qid)
            if prev is None or bits > prev["bits"]:
                best[qid] = {
                    "pdb_target": ps[1],
                    "fident": round(fident, 4),
                    "bits": round(bits, 2),
                    "evalue": ev,
                    "qcov": round(qcov, 4),
                    "tcov": round(tcov, 4),
                }
    stats["matched_qids"] = len(best)
    assert stats["unmatched_qids"] == 0, f"Foldseek pdb100 unmatched query IDs in {tsv_path}: {stats}"
    return best, stats


def run_full_trial(targets_path: Path) -> None:
    t_all = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    job_tmp = Path(os.environ.get("TMPDIR", str(OUT_DIR / "_tmp_b3_run"))) / "b3_run"
    full_dir = job_tmp / "pdbs_full"
    dom_dir = job_tmp / "pdbs_dom"
    full_dir.mkdir(parents=True, exist_ok=True)
    dom_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load targets_b3.tsv, combined banlist, & manifest (ZERO sealed labels read!)
    print("=== [1/6] Loading targets_b3.tsv, combined banlist, & manifest ===", flush=True)
    t_meta: dict[str, dict] = {}
    with open(targets_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t_meta[r["fam_id"]] = {
                "part": r.get("part", ""),
                "stratum": r.get("stratum") or r.get("cohort") or "",
            }

    ban_fams: set[str] = set()
    for bp in (P2_TARGETS_TSV, SB_TARGETS_TSV, targets_path):
        if bp.exists():
            with open(bp) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r.get("part") in ("sealed", "decoy"):
                        ban_fams.add(r["fam_id"])
    print(f"  Combined donor banlist: {len(ban_fams):,} unique families (Stage B searches Swiss-Prot/pdb100 only)", flush=True)

    man_tbl = pq.read_table(MANIFEST_PQ)
    man_by_fam: dict[str, dict] = {}
    for row in man_tbl.to_pylist():
        if row["fam_id"] in t_meta:
            man_by_fam[row["fam_id"]] = row
    assert len(man_by_fam) == len(t_meta), f"Manifest missing {len(t_meta) - len(man_by_fam)} target families!"
    print(f"  Matched {len(man_by_fam):,}/{len(t_meta):,} targets in b3_pdb_manifest.parquet", flush=True)

    # 2. Extract all target PDBs grouped by (source_archive, chunk_tar)
    print("=== [2/6] Extracting target PDBs from archives ===", flush=True)
    t_ext0 = time.time()
    n_extracted = extract_manifest_pdbs(man_by_fam, full_dir)
    t_extract = round(time.time() - t_ext0, 2)
    assert n_extracted == len(t_meta), f"Expected {len(t_meta)} PDBs extracted, got {n_extracted}"
    print(f"  Extracted {n_extracted:,} full-chain PDBs in {t_extract:.1f}s", flush=True)

    # 3. Run genuine Merizo across 96 workers x 2 threads = 192 cores
    print("=== [3/6] Running genuine Merizo domain segmentation (96w x 2t = 192 cores) ===", flush=True)
    t_mer0 = time.time()
    work_items = [(fid, str(full_dir / f"{fid}.pdb")) for fid in sorted(t_meta.keys())]
    merizo_summary = []
    dom_meta_by_id: dict[str, dict] = {}
    dom_ids_by_fam: dict[str, list[str]] = defaultdict(list)
    full_info_by_fam: dict[str, dict] = {}

    with ProcessPoolExecutor(max_workers=96, initializer=_init_merizo_worker, initargs=(str(dom_dir), 2)) as ex:
        for r in ex.map(_run_merizo_one, work_items, chunksize=8):
            fid = r["fam_id"]
            full_info_by_fam[fid] = {
                "nres": r["nres"],
                "full_plddt": r["full_plddt"],
                "n_domains": r["n_domains"],
                "dom_chopping_str": r["dom_chopping_str"],
                "status": r["status"],
            }
            if r["domains"]:
                for d in r["domains"]:
                    dom_meta_by_id[d["domain_id"]] = d
                    dom_ids_by_fam[fid].append(d["domain_id"])
                    merizo_summary.append({
                        "fam_id": fid,
                        "part": t_meta[fid]["part"],
                        "stratum": t_meta[fid]["stratum"],
                        "cohort_tag": man_by_fam[fid]["cohort_tag"],
                        "status": r["status"],
                        "full_nres": r["nres"],
                        "full_plddt": r["full_plddt"],
                        "n_domains": r["n_domains"],
                        "domain_id": d["domain_id"],
                        "domain_idx": d["domain_idx"],
                        "domain_start": d["domain_start"],
                        "domain_end": d["domain_end"],
                        "domain_len": d["domain_len"],
                        "domain_segments": d["domain_segments"],
                        "domain_plddt": d["domain_plddt"],
                        "domain_conf": d["domain_conf"],
                        "dom_chopping_str": r["dom_chopping_str"],
                    })
            else:
                merizo_summary.append({
                    "fam_id": fid,
                    "part": t_meta[fid]["part"],
                    "stratum": t_meta[fid]["stratum"],
                    "cohort_tag": man_by_fam[fid]["cohort_tag"],
                    "status": r["status"],
                    "full_nres": r["nres"],
                    "full_plddt": r["full_plddt"],
                    "n_domains": 0,
                    "domain_id": None,
                    "domain_idx": 0,
                    "domain_start": None,
                    "domain_end": None,
                    "domain_len": 0,
                    "domain_segments": "",
                    "domain_plddt": None,
                    "domain_conf": None,
                    "dom_chopping_str": r["dom_chopping_str"],
                })
    t_merizo = round(time.time() - t_mer0, 2)
    n_dom_pdbs = len(dom_meta_by_id)
    n_0dom = sum(1 for v in full_info_by_fam.values() if v["n_domains"] == 0)
    n_1dom = sum(1 for v in full_info_by_fam.values() if v["n_domains"] == 1)
    n_ge2dom = sum(1 for v in full_info_by_fam.values() if v["n_domains"] >= 2)
    n_err = sum(1 for v in full_info_by_fam.values() if v["status"] != "ok")
    print(
        f"  Merizo done in {t_merizo:.1f}s: 0-dom={n_0dom:,}, 1-dom={n_1dom:,}, >=2-dom={n_ge2dom:,}, "
        f"total_domains={n_dom_pdbs:,}, errors={n_err:,}",
        flush=True,
    )

    # 4. Run Foldseek easy-search on BOTH full_chain AND chopped against fsdb_sprot217k AND pdb100.sqsh
    print("=== [4/6] Running Foldseek easy-search (192c) vs fsdb_sprot217k & pdb100.sqsh ===", flush=True)
    tsv_sp_full = job_tmp / "sprot_full.tsv"
    tsv_sp_dom = job_tmp / "sprot_dom.tsv"
    tsv_p100_full = job_tmp / "pdb100_full.tsv"
    tsv_p100_dom = job_tmp / "pdb100_dom.tsv"

    t_fs_sp_full = run_foldseek_easy_search(full_dir, str(FSDB_SPROT), tsv_sp_full, job_tmp / "fs_t1", 192, False)
    print(f"  Foldseek fsdb_sprot217k full_chain: {t_fs_sp_full:.1f}s", flush=True)
    t_fs_sp_dom = run_foldseek_easy_search(dom_dir, str(FSDB_SPROT), tsv_sp_dom, job_tmp / "fs_t2", 192, False)
    print(f"  Foldseek fsdb_sprot217k chopped:    {t_fs_sp_dom:.1f}s", flush=True)
    t_fs_p100_full = run_foldseek_easy_search(full_dir, "/pdb100/pdb", tsv_p100_full, job_tmp / "fs_t3", 192, True)
    print(f"  Foldseek pdb100 full_chain:         {t_fs_p100_full:.1f}s", flush=True)
    t_fs_p100_dom = run_foldseek_easy_search(dom_dir, "/pdb100/pdb", tsv_p100_dom, job_tmp / "fs_t4", 192, True)
    print(f"  Foldseek pdb100 chopped:            {t_fs_p100_dom:.1f}s", flush=True)

    # 5. Apply FROZEN Pilot 2 fold gates UNCHANGED + frozen b2 score + build same-(part,cohort) random_fold_hit controls
    print("=== [5/6] Applying frozen Pilot 2 fold gates + b2 score & building same-cohort controls ===", flush=True)
    p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
    b2_cal = json.loads(B2_FROZEN_CAL.read_text())
    b2_weights = b2_cal["fitted_on_all_dev"]["logreg_weights"]
    sprot_ec, tpl_qc = load_sprot_and_hub()

    known_full = set(t_meta.keys())
    known_dom = set(dom_meta_by_id.keys())
    calls_full, sp_raw_full, st_sp_full = score_sprot_hits_frozen_pilot2(tsv_sp_full, known_full, sprot_ec, tpl_qc, p2_params, b2_weights)
    calls_dom, sp_raw_dom, st_sp_dom = score_sprot_hits_frozen_pilot2(tsv_sp_dom, known_dom, sprot_ec, tpl_qc, p2_params, b2_weights)

    # Same-(part, cohort/stratum) one-to-one random_fold_hit permutation (zero cross-cohort, zero self!)
    rng = random.Random(SEED)
    by_grp: dict[tuple[str, str], list[str]] = defaultdict(list)
    by_cohort: dict[str, list[str]] = defaultdict(list)
    for fid, m in sorted(t_meta.items()):
        by_grp[(m["part"], m["stratum"])].append(fid)
        by_cohort[m["stratum"] or m["part"]].append(fid)
    perm_map: dict[str, str] = {}
    for grp, fids in by_grp.items():
        shuf = list(fids)
        rng.shuffle(shuf)
        for i, fid in enumerate(fids):
            if shuf[i] == fid and len(fids) > 1:
                j = (i + 1) % len(fids)
                shuf[i], shuf[j] = shuf[j], shuf[i]
        for fid, donor in zip(fids, shuf):
            assert t_meta[fid]["part"] == t_meta[donor]["part"]
            assert t_meta[fid]["stratum"] == t_meta[donor]["stratum"]
            assert fid != donor
            perm_map[fid] = donor

    ec_rows: list[dict] = []
    ec_counts = Counter()

    def emit_ec(target_fid: str, donor_fid: str, arm: str, is_chopped: bool):
        n_lin = int(man_by_fam[target_fid]["n_lineages"])
        fi = full_info_by_fam[target_fid]
        coh = t_meta[target_fid]["stratum"] or man_by_fam[target_fid]["cohort_tag"]
        if not is_chopped:
            cobj = calls_full.get(donor_fid)
            if not cobj:
                return
            for c in cobj["calls"]:
                ec_rows.append({
                    "fam_id": target_fid,
                    "cohort": coh,
                    "domain_idx": 0,
                    "domain_id": None,
                    "domain_start": 1,
                    "domain_end": fi["nres"],
                    "n_domains": fi["n_domains"],
                    "domain_plddt": fi["full_plddt"],
                    "assertion_type": c["assertion_type"],
                    "statement_kind": c["statement_kind"],
                    "statement": c["statement"],
                    "score": c["score"],
                    "score_old_pilot2": c["score_old_pilot2"],
                    "evidence_source": "FOLDSEEK_SPROT217K_FULL",
                    "n_lineages": n_lin,
                    "fold_hit_id": c["fold_hit_id"],
                    "fold_evalue": c["fold_evalue"],
                    "n_neighbour_votes": 0,
                    "best_fident": c["best_fident"],
                    "top_qcov": c["top_qcov"],
                    "top_tcov": c["top_tcov"],
                    "top_bits": c["top_bits"],
                    "ec3_purity": c["ec3_purity"],
                    "ec3_margin": c["ec3_margin"],
                    "arm": arm,
                })
                ec_counts[(arm, c["assertion_type"], coh)] += 1
        else:
            for did in dom_ids_by_fam.get(donor_fid, []):
                cobj = calls_dom.get(did)
                if not cobj:
                    continue
                dm = dom_meta_by_id[did]
                for c in cobj["calls"]:
                    ec_rows.append({
                        "fam_id": target_fid,
                        "cohort": coh,
                        "domain_idx": dm["domain_idx"],
                        "domain_id": did if arm == "chopped" else f"{target_fid}__RAND_D{dm['domain_idx']}",
                        "domain_start": dm["domain_start"],
                        "domain_end": dm["domain_end"],
                        "n_domains": dm["n_domains"],
                        "domain_plddt": dm["domain_plddt"],
                        "assertion_type": c["assertion_type"],
                        "statement_kind": c["statement_kind"],
                        "statement": c["statement"],
                        "score": c["score"],
                        "score_old_pilot2": c["score_old_pilot2"],
                        "evidence_source": "FOLDSEEK_SPROT217K_MERIZO",
                        "n_lineages": n_lin,
                        "fold_hit_id": c["fold_hit_id"],
                        "fold_evalue": c["fold_evalue"],
                        "n_neighbour_votes": 0,
                        "best_fident": c["best_fident"],
                        "top_qcov": c["top_qcov"],
                        "top_tcov": c["top_tcov"],
                        "top_bits": c["top_bits"],
                        "ec3_purity": c["ec3_purity"],
                        "ec3_margin": c["ec3_margin"],
                        "arm": arm,
                    })
                    ec_counts[(arm, c["assertion_type"], coh)] += 1

    for fid in sorted(t_meta.keys()):
        donor = perm_map[fid]
        emit_ec(fid, fid, "full_chain", False)
        emit_ec(fid, fid, "chopped", True)
        emit_ec(fid, donor, "full_chain_random_fold_hit", False)
        emit_ec(fid, donor, "chopped_random_fold_hit", True)

    # Hard check: ZERO banned catalog families used as donors & unique (fam_id, arm, domain_idx, assertion_type)
    n_ban_donors = sum(1 for r in ec_rows if r["fold_hit_id"] in ban_fams)
    assert n_ban_donors == 0, f"BLINDNESS VIOLATION: {n_ban_donors} banned donors!"
    pk_set = {(r["fam_id"], r["arm"], r["domain_idx"], r["assertion_type"]) for r in ec_rows}
    assert len(pk_set) == len(ec_rows), f"Duplicate (fam_id, arm, domain_idx, assertion_type): {len(ec_rows)} vs {len(pk_set)}"

    # Build descriptive Swiss-Prot best-hit table (full_chain vs chopped) for dark-half hit recovery
    sp_best_rows = []
    for fid in sorted(t_meta.keys()):
        fi = full_info_by_fam[fid]
        coh = t_meta[fid]["stratum"] or man_by_fam[fid]["cohort_tag"]
        hf = sp_raw_full.get(fid)
        if hf is not None:
            sp_best_rows.append({
                "fam_id": fid, "part": t_meta[fid]["part"], "cohort": coh,
                "domain_idx": 0, "domain_id": None, "domain_start": 1, "domain_end": fi["nres"],
                "n_domains": fi["n_domains"], "domain_plddt": fi["full_plddt"],
                "sprot_target": hf["sprot_target"], "bits": hf["bits"], "evalue": hf["evalue"],
                "fident": hf["fident"], "qcov": hf["qcov"], "tcov": hf["tcov"],
                "has_sprot_ec": hf["has_sprot_ec"], "arm": "full_chain",
            })
        for did in dom_ids_by_fam.get(fid, []):
            hd = sp_raw_dom.get(did)
            if hd is not None:
                dm = dom_meta_by_id[did]
                sp_best_rows.append({
                    "fam_id": fid, "part": t_meta[fid]["part"], "cohort": coh,
                    "domain_idx": dm["domain_idx"], "domain_id": did,
                    "domain_start": dm["domain_start"], "domain_end": dm["domain_end"],
                    "n_domains": dm["n_domains"], "domain_plddt": dm["domain_plddt"],
                    "sprot_target": hd["sprot_target"], "bits": hd["bits"], "evalue": hd["evalue"],
                    "fident": hd["fident"], "qcov": hd["qcov"], "tcov": hd["tcov"],
                    "has_sprot_ec": hd["has_sprot_ec"], "arm": "chopped",
                })

    # Parse descriptive pdb100 hits (full_chain vs chopped)
    p100_full, st_p100_full = parse_pdb100_best(tsv_p100_full, known_full)
    p100_dom, st_p100_dom = parse_pdb100_best(tsv_p100_dom, known_dom)
    p100_rows = []
    for fid in sorted(t_meta.keys()):
        fi = full_info_by_fam[fid]
        coh = t_meta[fid]["stratum"] or man_by_fam[fid]["cohort_tag"]
        hf = p100_full.get(fid)
        if hf is not None:
            p100_rows.append({
                "fam_id": fid,
                "part": t_meta[fid]["part"],
                "cohort": coh,
                "domain_idx": 0,
                "domain_id": None,
                "domain_start": 1,
                "domain_end": fi["nres"],
                "n_domains": fi["n_domains"],
                "domain_plddt": fi["full_plddt"],
                "pdb_target": hf["pdb_target"],
                "bits": hf["bits"],
                "evalue": hf["evalue"],
                "fident": hf["fident"],
                "qcov": hf["qcov"],
                "tcov": hf["tcov"],
                "arm": "full_chain",
            })
        for did in dom_ids_by_fam.get(fid, []):
            hd = p100_dom.get(did)
            if hd is not None:
                dm = dom_meta_by_id[did]
                p100_rows.append({
                    "fam_id": fid,
                    "part": t_meta[fid]["part"],
                    "cohort": coh,
                    "domain_idx": dm["domain_idx"],
                    "domain_id": did,
                    "domain_start": dm["domain_start"],
                    "domain_end": dm["domain_end"],
                    "n_domains": dm["n_domains"],
                    "domain_plddt": dm["domain_plddt"],
                    "pdb_target": hd["pdb_target"],
                    "bits": hd["bits"],
                    "evalue": hd["evalue"],
                    "fident": hd["fident"],
                    "qcov": hd["qcov"],
                    "tcov": hd["tcov"],
                    "arm": "chopped",
                })

    # Compute descriptive recovery stats by cohort for BOTH Swiss-Prot & pdb100 (NO accuracy claims!)
    def summarize_hit_recovery(rows_list: list[dict]) -> dict:
        out_s = {}
        for thresh_name, fn in [
            ("e1e3_any", lambda r: r["evalue"] <= 1e-3),
            ("e1e5_bits50", lambda r: r["evalue"] <= 1e-5 and r["bits"] >= 50.0),
            ("bits80", lambda r: r["evalue"] <= 1e-3 and r["bits"] >= 80.0),
            ("bits140", lambda r: r["evalue"] <= 1e-3 and r["bits"] >= 140.0),
        ]:
            by_coh_s = {}
            for coh in sorted(by_cohort.keys()):
                f_full = {r["fam_id"] for r in rows_list if r["cohort"] == coh and r["arm"] == "full_chain" and fn(r)}
                f_chop = {r["fam_id"] for r in rows_list if r["cohort"] == coh and r["arm"] == "chopped" and fn(r)}
                by_coh_s[coh] = {
                    "n_fams_full_chain": len(f_full),
                    "n_fams_chopped": len(f_chop),
                    "n_fams_gained_by_chopping": len(f_chop - f_full),
                    "n_fams_lost_by_chopping": len(f_full - f_chop),
                    "n_fams_union": len(f_full | f_chop),
                }
            out_s[thresh_name] = by_coh_s
        return out_s

    sprot_raw_summary = summarize_hit_recovery(sp_best_rows)
    p100_summary = summarize_hit_recovery(p100_rows)

    # Merizo domain-count distribution split by cohort
    merizo_by_cohort = {}
    for coh, fids in sorted(by_cohort.items()):
        c_dist = Counter(full_info_by_fam[fid]["n_domains"] for fid in fids)
        ge2 = sum(v for k, v in c_dist.items() if k >= 2)
        merizo_by_cohort[coh] = {
            "n_targets": len(fids),
            "n_0_domains": c_dist.get(0, 0),
            "n_1_domain": c_dist.get(1, 0),
            "n_2_domains": c_dist.get(2, 0),
            "n_3_domains": c_dist.get(3, 0),
            "n_ge4_domains": sum(v for k, v in c_dist.items() if k >= 4),
            "n_ge2_domains": ge2,
            "frac_ge2_domains": round(ge2 / max(1, len(fids)), 4),
        }

    # Detailed EC call delta by cohort: gained, lost, same, changed, multi-domain extra class
    ec_fams_summary = {}
    for at in ("CHEMISTRY_CLASS_FOLD", "EXACT_ACTIVITY_FOLD_ONLY"):
        ec_fams_summary[at] = {}
        for coh in sorted(by_cohort.keys()):
            full_map: dict[str, str] = {}
            chop_map: dict[str, set[str]] = defaultdict(set)
            for r in ec_rows:
                if r["assertion_type"] != at or r["cohort"] != coh:
                    continue
                if r["arm"] == "full_chain":
                    full_map[r["fam_id"]] = r["statement"]
                elif r["arm"] == "chopped":
                    chop_map[r["fam_id"]].add(r["statement"])
            ff = set(full_map.keys())
            fc = set(chop_map.keys())
            both = ff & fc
            same = {f for f in both if full_map[f] in chop_map[f]}
            changed = both - same
            extra_distinct = {f for f in same if len(chop_map[f]) >= 2}
            ec_fams_summary[at][coh] = {
                "full_chain_fams": len(ff),
                "chopped_fams": len(fc),
                "gained_fams": len(fc - ff),
                "lost_fams": len(ff - fc),
                "both_fams": len(both),
                "same_statement_fams": len(same),
                "changed_statement_fams": len(changed),
                "same_plus_extra_domain_ec_fams": len(extra_distinct),
                "union_fams": len(ff | fc),
            }

    # 6. Write outputs & clean up all temporary PDB files
    print("=== [6/6] Writing parquets, audit JSON, and cleaning intermediates ===", flush=True)
    ec_pq = OUT_DIR / "b3_domain_chop_ec_calls.parquet"
    dom_pq = OUT_DIR / "b3_merizo_domains.parquet"
    sp_pq = OUT_DIR / "b3_sprot_best_hits.parquet"
    p100_pq = OUT_DIR / "b3_pdb100_hits.parquet"

    pq.write_table(pa.Table.from_pylist(ec_rows), ec_pq, compression="zstd")
    pq.write_table(pa.Table.from_pylist(merizo_summary), dom_pq, compression="zstd")
    pq.write_table(pa.Table.from_pylist(sp_best_rows), sp_pq, compression="zstd")
    pq.write_table(pa.Table.from_pylist(p100_rows), p100_pq, compression="zstd")

    shutil.rmtree(job_tmp, ignore_errors=True)

    n_tgt = len(t_meta)
    scale_10k = 10000.0 / max(1, n_tgt)
    audit = {
        "step": "stage_b_step3_domain_chop_10k",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds_total": round(time.time() - t_all, 2),
        "n_targets": n_tgt,
        "combined_banlist_size": len(ban_fams),
        "n_banlist_donors": n_ban_donors,
        "foldseek_parse_stats": {
            "sprot_full": st_sp_full,
            "sprot_chopped": st_sp_dom,
            "pdb100_full": st_p100_full,
            "pdb100_chopped": st_p100_dom,
        },
        "targets_by_cohort": {k: len(v) for k, v in sorted(by_cohort.items())},
        "timings_seconds_192c": {
            "extract_pdbs": t_extract,
            "merizo_segmentation": t_merizo,
            "foldseek_sprot217k_full_chain": t_fs_sp_full,
            "foldseek_sprot217k_chopped": t_fs_sp_dom,
            "foldseek_pdb100_full_chain": t_fs_p100_full,
            "foldseek_pdb100_chopped": t_fs_p100_dom,
        },
        "measured_cost_per_10k_node_hr": {
            "extract_pdbs": round((t_extract * scale_10k) / 3600.0, 4),
            "merizo_only": round((t_merizo * scale_10k) / 3600.0, 4),
            "foldseek_sprot_full": round((t_fs_sp_full * scale_10k) / 3600.0, 4),
            "foldseek_sprot_chopped": round((t_fs_sp_dom * scale_10k) / 3600.0, 4),
            "foldseek_sprot_both_arms": round(((t_fs_sp_full + t_fs_sp_dom) * scale_10k) / 3600.0, 4),
            "foldseek_pdb100_full": round((t_fs_p100_full * scale_10k) / 3600.0, 4),
            "foldseek_pdb100_chopped": round((t_fs_p100_dom * scale_10k) / 3600.0, 4),
            "foldseek_pdb100_both_arms": round(((t_fs_p100_full + t_fs_p100_dom) * scale_10k) / 3600.0, 4),
            "total_all_stages": round(((time.time() - t_all) * scale_10k) / 3600.0, 4),
        },
        "merizo_domain_counts": {
            "n_0_domains": n_0dom,
            "n_1_domain": n_1dom,
            "n_ge2_domains": n_ge2dom,
            "frac_ge2_domains": round(n_ge2dom / max(1, n_tgt), 4),
            "total_domain_pdbs": n_dom_pdbs,
            "n_errors": n_err,
            "by_cohort": merizo_by_cohort,
        },
        "ec_call_row_counts": {f"{k[0]}|{k[1]}|{k[2]}": v for k, v in sorted(ec_counts.items())},
        "ec_unique_fams_full_vs_chopped": ec_fams_summary,
        "sprot_descriptive_recovery": sprot_raw_summary,
        "pdb100_descriptive_recovery": p100_summary,
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "row_count": pq.read_metadata(p).num_rows, "sha256": sha256_file(p)}
            for p in [ec_pq, dom_pq, sp_pq, p100_pq]
        },
    }
    (OUT_DIR / "b3_domain_chop_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["smoke", "run"], required=True)
    ap.add_argument("--targets", type=Path, default=TARGETS_B3_TSV)
    args = ap.parse_args()
    if args.mode == "smoke":
        run_smoke_test()
    else:
        run_full_trial(args.targets)


if __name__ == "__main__":
    main()
