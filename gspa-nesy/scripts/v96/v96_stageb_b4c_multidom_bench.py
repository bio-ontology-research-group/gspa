#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4C — Reviewed-Protein Multi-Domain Enzyme Chopping Benchmark (Merizo + Foldseek).

Explicitly labeled 'reviewed-protein benchmark' (NOT hidden catalog families).
Pre-specified rules (questions/03-step4-proposals.answer.md item 1):
  - Main rule: 'union_ge2dom' = full-chain call if any; otherwise top-scoring split (chopped) domain call,
    ONLY for structures with >= 2 Merizo domains.
  - Main measure: right 3-digit enzyme class calls gained (union_ge2dom vs full_chain) and their precision
    with ALL reference entries at >= 30% sequence identity to the query removed (both sensitive MMseqs2 -s 7.5
    sequence identity >= 0.30 AND Foldseek alignment fident >= 0.30 AND self).
  - Secondary cutoff: >= 50% sequence identity removed (plus no-exclusion / self-only reference context).
  - Exact same Foldseek search settings and frozen Pilot 2 class/exact gates as Step 3 (-e 1e-3, no qcov filter,
    HUB_ exclusion, Eukarya fident<0.20 & bits<250 filter, class gate top_bits>=140, ec3_purity>=0.60, ec3_margin>=20;
    exact gate top_bits>=300, ec3_purity>=0.55; frozen Step 2 b2 score with is_foldseek_sprot=1).
    To prevent close homologs from filling --max-seqs 300 before removal, Foldseek runs with --max-seqs 2000,
    excluded targets are removed, and the top 300 remaining hits per query are retained (exact database-removal
    equivalent of Step 3's --max-seqs 300).

Phases:
  --phase merizo: Unpacks b4c_rcsb_nr30_pdbs.tar.gz into $WORK_TMP/pdbs_full, runs Merizo (41d12fb from
      merizo_41d12fb_bundle.tar.gz) across 96w x 2t = 192 cores -> $WORK_TMP/pdbs_dom + merizo_results.jsonl.
  Foldseek runs in sbatch (singularity/4.3.2 foldseek.sif) on pdbs_full & pdbs_dom vs fsdb_sprot217k.
  --phase score: Evaluates >=30% (main) and >=50% (secondary) exclusions, writes raw parquets for independent
      reviewer recount (b4c_multidom_bench_calls.parquet, b4c_multidom_merizo_domains.parquet) + audit JSON.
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
import re
import sys
import tarfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4c_multidom"
NR_TSV = OUT_DIR / "b4c_rcsb_nr30_targets.tsv"
EXCL_GZ = OUT_DIR / "b4c_seq_id_exclusions.tsv.gz"
PDB_TAR = OUT_DIR / "b4c_rcsb_nr30_pdbs.tar.gz"

P2_FROZEN_PARAMS = ROOT / "gspa-v9.6/stage_a_predictions/pilot2_struct_neighbor/pilot2_frozen_params.json"
B2_FROZEN_CAL = ROOT / "gspa-v9.6/stage_b_predictions/b2_chem_recal/b2_chem_calibrator.json"
SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"
HUB_AUDIT_PQ = ROOT / "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
SEED = 20261209

_W_NET = None
_W_SEGMENT = None
_W_FORMAT = None
_W_DOM_OUT = None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (round(max(0.0, center - half), 4), round(min(1.0, center + half), 4))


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


def _format_single_domain_segments(rnums: list[int]) -> str:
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
    if raw in known:
        return raw
    c = raw[:-4] if raw.endswith(".pdb") else raw
    if c in known:
        return c
    if "_" in raw:
        base = raw.rsplit("_", 1)[0]
        if base in known:
            return base
        if base.endswith(".pdb") and base[:-4] in known:
            return base[:-4]
    return None


def _init_merizo_worker(merizo_dir_str: str, extra_site_str: str, dom_out_str: str, n_threads: int) -> None:
    global _W_NET, _W_SEGMENT, _W_FORMAT, _W_DOM_OUT
    if extra_site_str not in sys.path:
        sys.path.append(extra_site_str)
    for env_name in ("onnx", "eggnog", "jasapage-asm", "mapping"):
        sp = f"/project/k10018/sw/envs/{env_name}/lib/python3.11/site-packages"
        if os.path.isdir(sp) and sp not in sys.path:
            sys.path.append(sp)
    if merizo_dir_str not in sys.path:
        sys.path.insert(0, merizo_dir_str)

    # Provide lightweight exact numpy shims ONLY if scipy/matplotlib are absent in mounted Py3.11 envs
    import types
    import numpy as np
    try:
        import scipy.spatial  # noqa: F401
        import scipy.stats  # noqa: F401
    except ImportError:
        m_scipy = types.ModuleType("scipy")
        m_spatial = types.ModuleType("scipy.spatial")
        m_sdist = types.ModuleType("scipy.spatial.distance")
        m_stats = types.ModuleType("scipy.stats")
        def _distance_matrix(x, y, p=2, threshold=1000000):
            a = np.asarray(x, dtype=np.float64)
            b = np.asarray(y, dtype=np.float64)
            diff = a[:, None, :] - b[None, :, :]
            return np.sqrt(np.sum(diff * diff, axis=-1))
        def _cdist(x, y, metric="euclidean", **kw):
            return _distance_matrix(x, y)
        class _TruncNorm:
            @staticmethod
            def rvs(a, b, size=1, **kw):
                return np.zeros(size, dtype=np.float64)
        m_spatial.distance_matrix = _distance_matrix
        m_sdist.cdist = _cdist
        m_spatial.distance = m_sdist
        m_stats.truncnorm = _TruncNorm()
        m_scipy.spatial = m_spatial
        m_scipy.stats = m_stats
        sys.modules["scipy"] = m_scipy
        sys.modules["scipy.spatial"] = m_spatial
        sys.modules["scipy.spatial.distance"] = m_sdist
        sys.modules["scipy.stats"] = m_stats
    try:
        import matplotlib.pyplot  # noqa: F401
    except ImportError:
        m_mpl = types.ModuleType("matplotlib")
        m_plt = types.ModuleType("matplotlib.pyplot")
        m_col = types.ModuleType("matplotlib.colors")
        m_mpl.pyplot = m_plt
        m_mpl.colors = m_col
        sys.modules["matplotlib"] = m_mpl
        sys.modules["matplotlib.pyplot"] = m_plt
        sys.modules["matplotlib.colors"] = m_col

    import torch
    torch.set_num_threads(n_threads)
    from model.network import Merizo
    from predict import read_split_weight_files, segment
    from model.utils.utils import format_dom_str

    net = Merizo().to("cpu")
    weights = read_split_weight_files(str(Path(merizo_dir_str) / "weights"))
    net.load_state_dict(weights, strict=True)
    net.eval()
    _W_NET = net
    _W_SEGMENT = segment
    _W_FORMAT = format_dom_str
    _W_DOM_OUT = Path(dom_out_str)


def _run_merizo_one(item: tuple[str, str]) -> dict:
    import torch
    acc, pdb_path = item
    try:
        res_lines: dict[int, list[str]] = defaultdict(list)
        with open(pdb_path) as f:
            for ln in f:
                if ln.startswith("ATOM  "):
                    try:
                        rnum = int(ln[22:26].strip())
                    except ValueError:
                        continue
                    res_lines[rnum].append(ln)

        with torch.no_grad():
            feats = _W_SEGMENT(
                pdb_path, _W_NET, "cpu",
                length_conditional_iterate=True,
                iterate=False,
                max_iterations=5,
                shuffle_indices=False,
                pdb_chain="A",
            )
            dom_ids = feats["domain_ids"]
            ndoms = int(feats["ndom"])
            conf_res = feats["conf_res"]
            ri = feats["ri"]
            nres = int(feats["nres"])

        dom_ids_list = [int(x) for x in dom_ids.reshape(-1).cpu().tolist()]
        conf_list = [float(x) for x in conf_res.reshape(-1).cpu().tolist()]
        ri_list = [int(x) for x in ri.reshape(-1).cpu().tolist()] if hasattr(ri, "reshape") else list(range(1, nres + 1))
        dom_str = _W_FORMAT(dom_ids, ri) if ndoms > 0 else "no_domains"

        domains_out = []
        for d in range(1, ndoms + 1):
            rnums = [r for r, did in zip(ri_list, dom_ids_list) if did == d]
            confs = [c for c, did in zip(conf_list, dom_ids_list) if did == d]
            if not rnums:
                continue
            rset = set(rnums)
            dom_id = f"{acc}__D{d}"
            dom_pdb = _W_DOM_OUT / f"{dom_id}.pdb"
            with open(dom_pdb, "wt") as fout:
                for rnum in sorted(rset):
                    for ln in res_lines.get(rnum, ()):
                        fout.write(ln)
                fout.write("END\n")
            domains_out.append({
                "uniprot_acc": acc,
                "domain_id": dom_id,
                "domain_idx": d,
                "n_domains": ndoms,
                "domain_start": min(rnums),
                "domain_end": max(rnums),
                "domain_len": len(rset),
                "domain_segments": _format_single_domain_segments(rnums),
                "domain_conf": round(sum(confs) / len(confs), 4) if confs else 0.0,
                "full_nres": nres,
                "dom_chopping_str": dom_str,
            })
        return {
            "uniprot_acc": acc,
            "status": "ok",
            "nres": nres,
            "n_domains": ndoms,
            "dom_chopping_str": dom_str,
            "domains": domains_out,
        }
    except Exception as e:
        return {
            "uniprot_acc": acc,
            "status": f"err:{type(e).__name__}:{str(e)[:160]}",
            "nres": 0,
            "n_domains": 0,
            "dom_chopping_str": "",
            "domains": [],
        }


def phase_merizo(work_tmp: Path, merizo_dir: Path, extra_site: Path, workers: int, threads_per_worker: int) -> None:
    t0 = time.time()
    full_dir = work_tmp / "pdbs_full"
    dom_dir = work_tmp / "pdbs_dom"
    full_dir.mkdir(parents=True, exist_ok=True)
    dom_dir.mkdir(parents=True, exist_ok=True)

    # Extract all PDBs from single packed tarball
    with tarfile.open(PDB_TAR, "r:gz") as tf:
        tf.extractall(full_dir)
    pdbs = sorted(full_dir.glob("*.pdb"))
    work_items = [(p.stem, str(p)) for p in pdbs]
    t_ext = round(time.time() - t0, 2)
    print(f"[4C phase=merizo] Extracted {len(work_items):,} crystal PDBs in {t_ext:.2f}s", flush=True)

    t1 = time.time()
    res_path = work_tmp / "merizo_results.jsonl"
    n_0 = n_1 = n_ge2 = n_err = n_doms = 0
    err_samples: list[str] = []
    with (
        ProcessPoolExecutor(
            max_workers=workers,
            initializer=_init_merizo_worker,
            initargs=(str(merizo_dir), str(extra_site), str(dom_dir), threads_per_worker),
        ) as ex,
        open(res_path, "wt", buffering=1 << 20) as fout,
    ):
        for r in ex.map(_run_merizo_one, work_items, chunksize=8):
            fout.write(json.dumps(r) + "\n")
            if r["status"] != "ok":
                n_err += 1
                if len(err_samples) < 5:
                    err_samples.append(f"{r['uniprot_acc']}: {r['status']}")
            elif r["n_domains"] == 0:
                n_0 += 1
            elif r["n_domains"] == 1:
                n_1 += 1
            else:
                n_ge2 += 1
            n_doms += len(r["domains"])

    t_mer = round(time.time() - t1, 2)
    m_info = {
        "extract_seconds": t_ext,
        "merizo_seconds": t_mer,
        "n_inputs": len(work_items),
        "n_0_domains": n_0,
        "n_1_domain": n_1,
        "n_ge2_domains": n_ge2,
        "frac_ge2_domains": round(n_ge2 / max(1, len(work_items)), 4),
        "total_domain_pdbs": n_doms,
        "n_errors": n_err,
        "err_samples": err_samples,
    }
    (work_tmp / "merizo_timing.json").write_text(json.dumps(m_info, indent=2) + "\n")
    print(f"[4C phase=merizo] {json.dumps(m_info)}", flush=True)
    assert n_doms > 0, f"No domains written: {m_info}"


def score_b2_frozen(fi: float, bits: float, pur: float, mar: float, qcov: float, tcov: float, ev: float, n_hits: int, w: list[float]) -> float:
    ev_c = max(1e-300, float(ev))
    neg_log10_ev = min(50.0, -math.log10(ev_c)) / 20.0
    l_bits = math.log1p(max(0.0, bits) / 100.0)
    x = [
        1.0, fi, min(fi, 0.15), max(0.0, min(fi, 0.30) - 0.15), max(0.0, fi - 0.30),
        l_bits, neg_log10_ev, pur, math.log1p(max(0.0, mar) / 50.0), min(qcov, tcov),
        math.log1p(float(n_hits)), 0.0, 1.0, 0.0, 0.0, fi,
    ]
    z = max(-30.0, min(30.0, sum(wi * xi for wi, xi in zip(w, x))))
    return round(max(0.01, min(0.995, 1.0 / (1.0 + math.exp(-z)))), 4)


def load_sprot_and_hub() -> tuple[dict, dict]:
    import pyarrow.parquet as pq
    sprot_ec: dict[str, tuple[set[str], set[str], set[str], str]] = {}
    with gzip.open(SPROT_META, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix_lin = hdr.index("Taxonomic lineage (Ids)")
        ix_ec = hdr.index("EC number")
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) <= ix_ec:
                continue
            e1, e3, e4 = parse_ec_tokens(ps[ix_ec].strip())
            if not e3:
                continue
            lin = " " + ps[ix_lin]
            dom = "Bacteria" if " 2 (" in lin else ("Archaea" if " 2157 (" in lin else ("Eukarya" if " 2759 (" in lin else "Other"))
            sprot_ec[ps[0]] = (e1, e3, e4, dom)
    hub_tbl = pq.read_table(HUB_AUDIT_PQ, columns=["target", "template_qc_class"])
    tpl_qc = dict(zip(hub_tbl["target"].to_pylist(), hub_tbl["template_qc_class"].to_pylist()))
    return sprot_ec, tpl_qc


def parse_foldseek_hits(tsv_path: Path, known_qids: set[str]) -> tuple[dict[str, list[tuple]], dict]:
    """Read Foldseek TSV into {qid: [(target, fident, bits, ev, qcov, tcov), ...]} sorted by (-bits, ev)."""
    hits: dict[str, list[tuple]] = defaultdict(list)
    stats = {"raw_rows": 0, "unmatched_qids": 0, "matched_qids": 0}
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
            target = ps[1]
            if target.startswith("AF-") and "-F" in target:
                target = target.split("-")[1]
            fi, bits, ev, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            if fi > 1.0:
                fi /= 100.0
            hits[qid].append((target, fi, bits, ev, qcov, tcov))
    for qid in hits:
        hits[qid].sort(key=lambda x: (-x[2], x[3], x[0]))
    stats["matched_qids"] = len(hits)
    assert stats["unmatched_qids"] == 0, f"Unmatched qids in {tsv_path}: {stats}"
    return hits, stats


def call_ec_under_exclusion(
    hits_by_qid: dict[str, list[tuple]],
    excl_map: dict[str, set[str]],
    max_fident: float,
    sprot_ec: dict,
    tpl_qc: dict,
    p2_params: dict,
    b2_weights: list[float],
    max_kept_hits: int = 300,
) -> dict[str, dict]:
    """Apply exact Step 3 / Pilot 2 frozen gates after removing excluded >=max_fident entries & capping to top 300."""
    out: dict[str, dict] = {}
    for qid, hlist in hits_by_qid.items():
        base_acc = qid.split("__D")[0]
        banned_targets = excl_map.get(base_acc, set())
        ec3_acc: dict[str, list] = {}
        ec4_acc: dict[str, list] = {}
        kept = 0
        for target, fi, bits, ev, qcov, tcov in hlist:
            # Remove self, any MMseqs2 sequence-id >= cutoff hit, AND any Foldseek structural fident >= cutoff hit!
            if target == base_acc or target in banned_targets or fi >= max_fident:
                continue
            kept += 1
            if kept > max_kept_hits:
                break
            if tpl_qc.get(target, "UNKNOWN").startswith("HUB_"):
                continue
            sp = sprot_ec.get(target)
            if sp is None:
                continue
            _, e3s, e4s, dom = sp
            if bits < 80.0 or ev > 1e-3:
                continue
            if dom == "Eukarya" and fi < 0.20 and bits < 250.0:
                continue
            for e3 in e3s:
                cur = ec3_acc.get(e3)
                if cur is None:
                    ec3_acc[e3] = [bits, bits, ev, target, qcov, tcov, fi, 1]
                else:
                    cur[1] += bits
                    cur[7] += 1
                    if bits > cur[0]:
                        cur[0] = bits; cur[2] = ev; cur[3] = target
                        cur[4] = qcov; cur[5] = tcov; cur[6] = fi
            for e4 in e4s:
                cur = ec4_acc.get(e4)
                if cur is None or bits > cur[0]:
                    ec4_acc[e4] = [bits, ev, target, qcov, tcov, fi]

        if not ec3_acc:
            continue
        ranked = sorted(ec3_acc.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        top_ec3, top_v = ranked[0]
        sec_bits = ranked[1][1][0] if len(ranked) > 1 else 0.0
        tot_sum = sum(v[1] for _, v in ranked)
        purity = top_v[1] / max(1e-9, tot_sum)
        margin = top_v[0] - sec_bits
        sc_b2 = score_b2_frozen(top_v[6], top_v[0], purity, margin, top_v[4], top_v[5], top_v[2], top_v[7], b2_weights)

        ec4s_in_top = [(e4, v) for e4, v in ec4_acc.items() if e4.startswith(top_ec3[:-1])]
        ec4s_in_top.sort(key=lambda kv: (-kv[1][0], kv[0]))
        best_ec4 = ec4s_in_top[0][0] if ec4s_in_top else None
        best_ec4_v = ec4s_in_top[0][1] if ec4s_in_top else None

        res = {}
        if (
            top_v[0] >= p2_params["chem_min_bits"]
            and purity >= p2_params["chem_min_purity"]
            and margin >= p2_params["chem_min_margin"]
        ):
            res["ec3"] = {
                "statement": top_ec3,
                "score": sc_b2,
                "fold_hit_id": top_v[3],
                "fold_evalue": top_v[2],
                "best_fident": round(top_v[6], 4),
                "top_qcov": round(top_v[4], 4),
                "top_tcov": round(top_v[5], 4),
                "top_bits": round(top_v[0], 2),
                "ec3_purity": round(purity, 4),
                "ec3_margin": round(margin, 2),
                "n_hits_top_ec3": top_v[7],
            }
        if top_v[0] >= 300.0 and purity >= p2_params["cx_min_fold_purity"] and best_ec4 is not None:
            res["ec4"] = {
                "statement": best_ec4,
                "score": sc_b2,
                "fold_hit_id": best_ec4_v[2],
                "fold_evalue": best_ec4_v[1],
                "best_fident": round(best_ec4_v[5], 4),
                "top_qcov": round(best_ec4_v[3], 4),
                "top_tcov": round(best_ec4_v[4], 4),
                "top_bits": round(top_v[0], 2),
                "ec3_purity": round(purity, 4),
                "ec3_margin": round(margin, 2),
                "n_hits_top_ec3": top_v[7],
            }
        if res:
            out[qid] = res
    return out


def phase_score(work_tmp: Path) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq

    t0 = time.time()
    m_timing = json.loads((work_tmp / "merizo_timing.json").read_text())
    fs_timing = json.loads((work_tmp / "foldseek_timings.json").read_text())

    # Load reviewed truth metadata from nr30 targets
    truth: dict[str, dict] = {}
    with open(NR_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["uniprot_acc"]
            truth[acc] = {
                "domain": r["domain"],
                "aa_len": int(r["aa_len"]),
                "pdb_id": r["pdb_id"],
                "chain_id": r["chain_id"],
                "pdb_cov": float(r["pdb_cov"]),
                "n_ec3": int(r["n_ec3"]),
                "ec3_set": set(x for x in r["ec3_list"].split(";") if x),
                "ec4_set": set(x for x in r["ec4_list"].split(";") if x),
                "ec3_list": r["ec3_list"],
                "ec4_list": r["ec4_list"],
            }

    # Load Merizo segmentation results
    full_info: dict[str, dict] = {}
    dom_meta: dict[str, dict] = {}
    dom_ids_by_acc: dict[str, list[str]] = defaultdict(list)
    merizo_rows = []
    with open(work_tmp / "merizo_results.jsonl") as f:
        for ln in f:
            r = json.loads(ln)
            acc = r["uniprot_acc"]
            if acc not in truth:
                continue
            full_info[acc] = r
            if r["domains"]:
                for d in r["domains"]:
                    dom_meta[d["domain_id"]] = d
                    dom_ids_by_acc[acc].append(d["domain_id"])
                    merizo_rows.append({
                        **d,
                        "pdb_id": truth[acc]["pdb_id"],
                        "chain_id": truth[acc]["chain_id"],
                        "n_ec3": truth[acc]["n_ec3"],
                        "ec3_list": truth[acc]["ec3_list"],
                        "status": r["status"],
                    })
            else:
                merizo_rows.append({
                    "uniprot_acc": acc, "domain_id": None, "domain_idx": 0, "n_domains": 0,
                    "domain_start": None, "domain_end": None, "domain_len": 0, "domain_segments": "",
                    "domain_conf": None, "full_nres": r["nres"], "dom_chopping_str": r["dom_chopping_str"],
                    "pdb_id": truth[acc]["pdb_id"], "chain_id": truth[acc]["chain_id"],
                    "n_ec3": truth[acc]["n_ec3"], "ec3_list": truth[acc]["ec3_list"], "status": r["status"],
                })

    active_accs = sorted(acc for acc, r in full_info.items() if r["status"] == "ok")
    known_full = set(active_accs)
    known_dom = set(dom_meta.keys())

    # Load MMseqs2 sequence-identity exclusions (>=30% and >=50%)
    excl_30: dict[str, set[str]] = defaultdict(set)
    excl_50: dict[str, set[str]] = defaultdict(set)
    with gzip.open(EXCL_GZ, "rt") as f:
        next(f)
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            q, t, fi = ps[0], ps[1], float(ps[2])
            if q not in known_full:
                continue
            if fi >= 0.30 or q == t:
                excl_30[q].add(t)
            if fi >= 0.50 or q == t:
                excl_50[q].add(t)

    p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
    b2_weights = json.loads(B2_FROZEN_CAL.read_text())["fitted_on_all_dev"]["logreg_weights"]
    sprot_ec, tpl_qc = load_sprot_and_hub()

    raw_full, st_full = parse_foldseek_hits(work_tmp / "sprot_full.tsv", known_full)
    raw_dom, st_dom = parse_foldseek_hits(work_tmp / "sprot_dom.tsv", known_dom)

    # Same-set random permutation for chance control
    rng = random.Random(SEED)
    shuf = list(active_accs)
    rng.shuffle(shuf)
    for i, a in enumerate(active_accs):
        if shuf[i] == a and len(active_accs) > 1:
            j = (i + 1) % len(active_accs)
            shuf[i], shuf[j] = shuf[j], shuf[i]
    rand_map = dict(zip(active_accs, shuf))

    call_rows = []
    bench_summary = {}

    for excl_name, excl_map, max_fi in [
        ("excl_ge30_main", excl_30, 0.30),
        ("excl_ge50_secondary", excl_50, 0.50),
    ]:
        c_full = call_ec_under_exclusion(raw_full, excl_map, max_fi, sprot_ec, tpl_qc, p2_params, b2_weights, 300)
        c_dom = call_ec_under_exclusion(raw_dom, excl_map, max_fi, sprot_ec, tpl_qc, p2_params, b2_weights, 300)

        # Emit raw per-(uniprot_acc, excl_regime, arm, domain_idx, level) table for independent reviewer recount
        for acc in active_accs:
            nd = full_info[acc]["n_domains"]
            tr = truth[acc]
            # full_chain
            fc = c_full.get(acc, {})
            for lvl, at in (("ec3", "CHEMISTRY_CLASS_FOLD"), ("ec4", "EXACT_ACTIVITY_FOLD_ONLY")):
                if lvl in fc:
                    c = fc[lvl]
                    tset = tr["ec3_set"] if lvl == "ec3" else tr["ec4_set"]
                    call_rows.append({
                        "uniprot_acc": acc, "excl_regime": excl_name, "arm": "full_chain",
                        "domain_idx": 0, "domain_id": None, "n_domains": nd,
                        "domain_start": 1, "domain_end": full_info[acc]["nres"],
                        "assertion_type": at, "statement": c["statement"], "score": c["score"],
                        "fold_hit_id": c["fold_hit_id"], "best_fident": c["best_fident"],
                        "top_bits": c["top_bits"], "ec3_purity": c["ec3_purity"], "ec3_margin": c["ec3_margin"],
                        "top_qcov": c["top_qcov"], "n_hits_top_ec3": c["n_hits_top_ec3"],
                        "n_ec3_truth": tr["n_ec3"], "truth_ec_list": tr["ec3_list"] if lvl == "ec3" else tr["ec4_list"],
                        "is_right": c["statement"] in tset,
                    })
            # chopped
            for did in dom_ids_by_acc.get(acc, []):
                dc = c_dom.get(did, {})
                dm = dom_meta[did]
                for lvl, at in (("ec3", "CHEMISTRY_CLASS_FOLD"), ("ec4", "EXACT_ACTIVITY_FOLD_ONLY")):
                    if lvl in dc:
                        c = dc[lvl]
                        tset = tr["ec3_set"] if lvl == "ec3" else tr["ec4_set"]
                        call_rows.append({
                            "uniprot_acc": acc, "excl_regime": excl_name, "arm": "chopped",
                            "domain_idx": dm["domain_idx"], "domain_id": did, "n_domains": nd,
                            "domain_start": dm["domain_start"], "domain_end": dm["domain_end"],
                            "assertion_type": at, "statement": c["statement"], "score": c["score"],
                            "fold_hit_id": c["fold_hit_id"], "best_fident": c["best_fident"],
                            "top_bits": c["top_bits"], "ec3_purity": c["ec3_purity"], "ec3_margin": c["ec3_margin"],
                            "top_qcov": c["top_qcov"], "n_hits_top_ec3": c["n_hits_top_ec3"],
                            "n_ec3_truth": tr["n_ec3"], "truth_ec_list": tr["ec3_list"] if lvl == "ec3" else tr["ec4_list"],
                            "is_right": c["statement"] in tset,
                        })

        # Compute exact metrics on BOTH strict single-EC3 (primary) and all enzymes (lenient)
        def eval_subset(accs: list[str], lvl: str) -> dict:
            n_tot = len(accs)
            n_ge2 = sum(1 for a in accs if full_info[a]["n_domains"] >= 2)
            full_called = full_right = 0
            chop_called = chop_right = chop_any_right = 0
            union_ge2_called = union_ge2_right = 0
            union_all_called = union_all_right = 0
            # Pre-specified main gain: union_ge2dom vs full_chain (i.e. split-only calls on >=2-domain structures!)
            gained_ge2_n = gained_ge2_right = 0
            gained_1dom_n = gained_1dom_right = 0
            # Paired full vs chopped
            both_n = both_full_r = both_chop_r = turned_right = turned_wrong = 0
            lost_n = lost_was_right = 0
            rand_full_c = rand_full_r = rand_chop_c = rand_chop_r = 0
            by_nd = defaultdict(lambda: Counter())

            for a in accs:
                nd = full_info[a]["n_domains"]
                ndb = "0_dom" if nd == 0 else ("1_dom" if nd == 1 else ("2_dom" if nd == 2 else ("3_dom" if nd == 3 else "ge4_dom")))
                tset = truth[a]["ec3_set"] if lvl == "ec3" else truth[a]["ec4_set"]
                fc = c_full.get(a, {}).get(lvl)
                d_calls = [c_dom[did][lvl] for did in dom_ids_by_acc.get(a, []) if did in c_dom and lvl in c_dom[did]]
                # Top-scoring domain call (exact same tie-break as Step 3 scorer: highest score, then top_bits)
                top_dc = max(d_calls, key=lambda c: (c["score"], c["top_bits"], c["statement"])) if d_calls else None

                by_nd[ndb]["n"] += 1
                f_ok = (fc is not None) and (fc["statement"] in tset)
                c_ok = (top_dc is not None) and (top_dc["statement"] in tset)
                c_any_ok = any(c["statement"] in tset for c in d_calls)

                if fc is not None:
                    full_called += 1
                    full_right += int(f_ok)
                    by_nd[ndb]["full_called"] += 1
                    by_nd[ndb]["full_right"] += int(f_ok)
                if top_dc is not None:
                    chop_called += 1
                    chop_right += int(c_ok)
                    chop_any_right += int(c_any_ok)
                    by_nd[ndb]["chop_called"] += 1
                    by_nd[ndb]["chop_right"] += int(c_ok)

                # Pre-specified MAIN RULE: full-chain call if any; otherwise top split call, ONLY for >= 2 domains!
                if fc is not None:
                    union_ge2_called += 1
                    union_ge2_right += int(f_ok)
                    union_all_called += 1
                    union_all_right += int(f_ok)
                elif top_dc is not None:
                    union_all_called += 1
                    union_all_right += int(c_ok)
                    by_nd[ndb]["gained_called"] += 1
                    by_nd[ndb]["gained_right"] += int(c_ok)
                    if nd >= 2:
                        union_ge2_called += 1
                        union_ge2_right += int(c_ok)
                        gained_ge2_n += 1
                        gained_ge2_right += int(c_ok)
                    elif nd == 1:
                        gained_1dom_n += 1
                        gained_1dom_right += int(c_ok)

                if fc is not None and top_dc is not None:
                    both_n += 1
                    both_full_r += int(f_ok)
                    both_chop_r += int(c_ok)
                    if not f_ok and c_ok:
                        turned_right += 1
                    elif f_ok and not c_ok:
                        turned_wrong += 1
                elif fc is not None and top_dc is None:
                    lost_n += 1
                    lost_was_right += int(f_ok)
                    by_nd[ndb]["lost_called"] += 1
                    by_nd[ndb]["lost_was_right"] += int(f_ok)

                # Chance control (random_fold_hit)
                ra = rand_map[a]
                rfc = c_full.get(ra, {}).get(lvl)
                if rfc is not None:
                    rand_full_c += 1
                    rand_full_r += int(rfc["statement"] in tset)
                rd_calls = [c_dom[did][lvl] for did in dom_ids_by_acc.get(ra, []) if did in c_dom and lvl in c_dom[did]]
                if rd_calls:
                    rtop = max(rd_calls, key=lambda c: (c["score"], c["top_bits"], c["statement"]))
                    rand_chop_c += 1
                    rand_chop_r += int(rtop["statement"] in tset)

            def fmt_rate(k: int, n: int) -> dict:
                lo, hi = wilson_ci(k, n)
                return {"right": k, "called": n, "prec": round(k / n, 4) if n else None, "ci95": [lo, hi]}

            return {
                "n_queries": n_tot,
                "n_ge2_domains": n_ge2,
                "full_chain": fmt_rate(full_right, full_called),
                "chopped_top_domain": fmt_rate(chop_right, chop_called),
                "chopped_any_domain": fmt_rate(chop_any_right, chop_called),
                "PRESPEC_MAIN_union_ge2dom": fmt_rate(union_ge2_right, union_ge2_called),
                "union_all_domains": fmt_rate(union_all_right, union_all_called),
                "PRESPEC_MAIN_gained_by_union_ge2dom": {
                    **fmt_rate(gained_ge2_right, gained_ge2_n),
                    "wrong_added": gained_ge2_n - gained_ge2_right,
                    "rel_right_call_gain_pct": round(100.0 * gained_ge2_right / max(1, full_right), 2),
                },
                "gained_1dom_trimming_only": fmt_rate(gained_1dom_right, gained_1dom_n),
                "paired_both_called": {
                    "n": both_n, "full_right": both_full_r, "chop_right": both_chop_r,
                    "turned_right": turned_right, "turned_wrong": turned_wrong,
                },
                "lost_by_pure_chopping": {"lost": lost_n, "lost_were_right": lost_was_right},
                "random_fold_hit_full": fmt_rate(rand_full_r, rand_full_c),
                "random_fold_hit_chopped": fmt_rate(rand_chop_r, rand_chop_c),
                "by_n_domains": {k: dict(v) for k, v in sorted(by_nd.items())},
            }

        strict_accs = [a for a in active_accs if truth[a]["n_ec3"] == 1]
        strict_ec4_accs = [a for a in active_accs if len(truth[a]["ec4_set"]) == 1]
        bench_summary[excl_name] = {
            "ec3_strict_single_ec3_PRIMARY": eval_subset(strict_accs, "ec3"),
            "ec3_all_enzymes_lenient": eval_subset(active_accs, "ec3"),
            "ec4_strict_single_ec4_secondary": eval_subset(strict_ec4_accs, "ec4"),
        }

    # Write raw tables for independent checkpoint reviewer recount!
    calls_pq = OUT_DIR / "b4c_multidom_bench_calls.parquet"
    doms_pq = OUT_DIR / "b4c_multidom_merizo_domains.parquet"
    pq.write_table(pa.Table.from_pylist(call_rows), calls_pq, compression="zstd")
    pq.write_table(pa.Table.from_pylist(merizo_rows), doms_pq, compression="zstd")

    t_score = round(time.time() - t0, 2)
    audit = {
        "step": "stage_b_step4c_reviewed_protein_multidom_benchmark",
        "label": "REVIEWED-PROTEIN BENCHMARK (NOT HIDDEN CATALOG FAMILIES)",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "prespecified_main_rule": "full-chain call if any; otherwise top-scoring split (chopped) domain call, ONLY for structures with >= 2 Merizo domains (union_ge2dom)",
        "prespecified_main_measure": "right 3-digit class calls gained and their precision on single-EC3 reviewed prokaryotic enzymes with all reference entries at >= 30% sequence identity removed (secondary: >= 50%)",
        "search_settings": "Identical to Step 3 (-e 1e-3, no qcov filter, frozen Pilot 2 gates, HUB_ & Eukarya filters); Foldseek run with --max-seqs 2000, excluded >=cutoff targets removed first, then capped to top 300 remaining hits per query.",
        "n_active_reviewed_enzymes": len(active_accs),
        "n_single_ec3": sum(1 for a in active_accs if truth[a]["n_ec3"] == 1),
        "merizo_timing": m_timing,
        "foldseek_timings": fs_timing,
        "foldseek_parse_stats": {"full": st_full, "chopped": st_dom},
        "score_seconds": t_score,
        "results": bench_summary,
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "row_count": pq.read_metadata(p).num_rows, "sha256": sha256_file(p)}
            for p in [calls_pq, doms_pq]
        },
    }
    (OUT_DIR / "b4c_multidom_bench_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=["merizo", "score"], required=True)
    ap.add_argument("--work-tmp", type=Path, required=True)
    ap.add_argument("--merizo-dir", type=Path)
    ap.add_argument("--extra-site", type=Path)
    ap.add_argument("--workers", type=int, default=96)
    ap.add_argument("--threads-per-worker", type=int, default=2)
    args = ap.parse_args()
    if args.phase == "merizo":
        phase_merizo(args.work_tmp, args.merizo_dir, args.extra_site, args.workers, args.threads_per_worker)
    else:
        phase_score(args.work_tmp)


if __name__ == "__main__":
    main()
