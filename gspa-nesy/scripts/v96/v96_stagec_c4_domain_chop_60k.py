#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C4 — Full 60,412-Structure ESMFold >=2-Domain 3-Digit EC Class Fallback.

Implements all 3 mandatory conditions from c7-stage-c-plan & questions/04-stagec-scope-confirm.answer.md:
  1. "No full-chain call" is defined EXACTLY as in Stage B Step 3 (same 3D Foldseek search vs fsdb_sprot217k),
     NOT merely absence from b4e1_layerB_chemistry_class_ec3.parquet.
  2. Emits complete evaluation table c4_domain_chop_50k_eval.parquet across all 50,412 newly processed families
     (including all 19,221 unused esmfold_ctrl families NOT in targets_b3.tsv) with matched same-cohort
     random_fold_hit controls for mandatory blind scoring BEFORE shipping in Step C5.
  3. Combines frozen Step 3 (10,000 structures) + Step C4 (50,412 structures) = 60,412 unique v9.5.1 ESMFold
     families into c4_layerB_domain_chop_ec3_fallback.parquet emitting ONLY 3-digit CHEMISTRY_CLASS_FOLD calls
     for >=2-domain structures with NO full-chain call in the same 3D Foldseek search, NEVER 1-domain, NEVER
     4-digit, with explicit structure_cohort (control / dark / novelfold) and ALL dark/novelfold rows hidden
     by default (default_display = (structure_cohort == 'control' AND best_fident >= 0.20)).

Phases:
  --phase extract --shard S --n-shards 6 --work-tmp DIR
  --phase merizo  --shard S --work-tmp DIR --merizo-dir DIR --extra-site DIR --workers 96 --threads-per-worker 2
  --phase score_shard --shard S --work-tmp DIR
  --phase aggregate --n-shards 6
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
import sys
import tarfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
REFS = PROJ_V96 / "refs"
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
WORK_DIR = SCRATCH_V96 / "work/stage_c_c4_60k"
SHARDS_DIR = WORK_DIR / "shards"

MANIFEST_PQ = REFS / "b3_pdb_manifest.parquet"
TARGETS_B3_TSV = SCRATCH_V96 / "eval/stage_b/targets_b3.tsv"
TARGETS_SYS_TSV = SCRATCH_V96 / "eval/stage_b/targets_systems.tsv"
P2_TARGETS_TSV = SCRATCH_V96 / "eval/pilot2_harness/targets_pilot2.tsv"
SB_TARGETS_TSV = SCRATCH_V96 / "eval/stage_b/targets_stageB.tsv"

P2_FROZEN_PARAMS = PROJ_V96 / "stage_a_predictions/pilot2_struct_neighbor/pilot2_frozen_params.json"
B2_FROZEN_CAL = PROJ_V96 / "stage_b_predictions/b2_chem_recal/b2_chem_calibrator.json"
SPROT_META = REFS / "sprot_all_tax_ec_go.tsv.gz"
HUB_AUDIT_PQ = REFS / "v5_c1_foldseek_template_hub_audit.parquet"

B3_FROZEN_DIR = PROJ_V96 / "stage_b_predictions/b3_domain_chop_10k"
B3_FROZEN_JSON = B3_FROZEN_DIR / "FROZEN.json"
B3_FROZEN_EC_PQ = B3_FROZEN_DIR / "b3_domain_chop_ec_calls.parquet"
B3_FROZEN_DOM_PQ = B3_FROZEN_DIR / "b3_merizo_domains.parquet"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
SEED = 20261210

COHORT_NORM = {
    "esmfold_ctrl": "control",
    "esmfold_dark": "dark",
    "folding_novelfold": "novelfold",
}

# Globals initialized per Merizo worker process
_W_NET = None
_W_SEGMENT = None
_W_FORMAT = None
_W_DOM_OUT = None
_W_REAL_SCIPY = False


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


def assign_remaining_shards(n_shards: int) -> list[list[dict]]:
    """Deterministically partition the 50,412 remaining manifest families across n_shards balanced by aa_len & chunk_tar."""
    import pyarrow.parquet as pq

    b3_fams: set[str] = set()
    with open(TARGETS_B3_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            b3_fams.add(r["fam_id"])
    assert len(b3_fams) == 10000, f"Unexpected targets_b3 count: {len(b3_fams)}"

    rows = pq.read_table(MANIFEST_PQ).to_pylist()
    assert len(rows) == 60412, f"Unexpected manifest count: {len(rows)}"
    rem = [r for r in rows if r["fam_id"] not in b3_fams]
    assert len(rem) == 50412, f"Unexpected remaining count: {len(rem)}"

    # Group inner chunk_tars together so each inner tar is read by at most 1 shard; LPT bin-pack by total aa_len.
    by_chunk: dict[tuple[str, str], list[dict]] = defaultdict(list)
    direct_rows: list[dict] = []
    for r in rem:
        if r["chunk_tar"]:
            by_chunk[(r["source_archive"], r["chunk_tar"])].append(r)
        else:
            direct_rows.append(r)

    chunks_sorted = sorted(
        by_chunk.items(),
        key=lambda kv: (-sum(int(x["aa_len"]) for x in kv[1]), kv[0][0], kv[0][1]),
    )
    shard_rows: list[list[dict]] = [[] for _ in range(n_shards)]
    shard_load = [0] * n_shards
    for _, clist in chunks_sorted:
        s_idx = min(range(n_shards), key=lambda i: (shard_load[i], i))
        shard_rows[s_idx].extend(clist)
        shard_load[s_idx] += sum(int(x["aa_len"]) for x in clist)

    # Distribute direct-archive rows (folding-esmfold.tar) LPT-sorted by aa_len DESC
    direct_rows.sort(key=lambda r: (-int(r["aa_len"]), r["fam_id"]))
    for r in direct_rows:
        s_idx = min(range(n_shards), key=lambda i: (shard_load[i], i))
        shard_rows[s_idx].append(r)
        shard_load[s_idx] += int(r["aa_len"])

    for s in range(n_shards):
        shard_rows[s].sort(key=lambda r: r["fam_id"])
    assert sum(len(x) for x in shard_rows) == 50412
    return shard_rows


def extract_manifest_pdbs(man_rows: dict[str, dict], out_dir: Path) -> int:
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


def phase_extract(shard: int, n_shards: int, work_tmp: Path) -> None:
    t0 = time.time()
    full_dir = work_tmp / "pdbs_full"
    dom_dir = work_tmp / "pdbs_dom"
    full_dir.mkdir(parents=True, exist_ok=True)
    dom_dir.mkdir(parents=True, exist_ok=True)

    shards = assign_remaining_shards(n_shards)
    my_rows = shards[shard]
    selected = {r["fam_id"]: r for r in my_rows}
    n_ext = extract_manifest_pdbs(selected, full_dir)
    assert n_ext == len(selected), f"Shard {shard}: extracted {n_ext} != {len(selected)}"

    man_by_fam = {
        r["fam_id"]: {
            "fam_id": r["fam_id"],
            "n_lineages": int(r["n_lineages"]),
            "cohort_tag": r["cohort_tag"],
            "structure_cohort": COHORT_NORM[r["cohort_tag"]],
            "aa_len": int(r["aa_len"]),
        }
        for r in my_rows
    }
    t_ext = round(time.time() - t0, 2)
    meta = {
        "shard": shard,
        "n_shards": n_shards,
        "extract_seconds": t_ext,
        "n_extracted": n_ext,
        "by_cohort_tag": dict(Counter(r["cohort_tag"] for r in my_rows)),
        "man_by_fam": man_by_fam,
    }
    (work_tmp / "extract_meta.json").write_text(json.dumps(meta))
    print(f"[shard={shard}/{n_shards} phase=extract] Extracted {n_ext:,} PDBs in {t_ext:.2f}s ({meta['by_cohort_tag']})", flush=True)


def _init_merizo_worker(merizo_dir_str: str, extra_site_str: str, dom_out_str: str, n_threads: int) -> None:
    global _W_NET, _W_SEGMENT, _W_FORMAT, _W_DOM_OUT, _W_REAL_SCIPY
    if extra_site_str not in sys.path:
        sys.path.append(extra_site_str)
    for env_name in ("onnx", "eggnog", "jasapage-asm", "mapping"):
        sp = f"/project/k10018/sw/envs/{env_name}/lib/python3.11/site-packages"
        if os.path.isdir(sp) and sp not in sys.path:
            sys.path.append(sp)
    if merizo_dir_str not in sys.path:
        sys.path.insert(0, merizo_dir_str)

    import scipy.spatial  # noqa: F401
    import scipy.stats  # noqa: F401
    _W_REAL_SCIPY = True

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
    fam_id, pdb_path = item
    try:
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
            ndoms = int(feats["ndom"])
            conf_res = feats["conf_res"]
            ri = feats["ri"]
            nres = int(feats["nres"])

        max_b = max(ca_bfac.values()) if ca_bfac else 1.0
        scale = 100.0 if max_b > 1.5 else 1.0
        full_plddt = (sum(ca_bfac.values()) / len(ca_bfac) / scale) if ca_bfac else -1.0

        dom_ids_list = [int(x) for x in dom_ids.reshape(-1).cpu().tolist()]
        conf_list = [float(x) for x in conf_res.reshape(-1).cpu().tolist()]
        ri_list = [int(x) for x in ri.reshape(-1).cpu().tolist()] if hasattr(ri, "reshape") else list(range(1, nres + 1))

        dom_str = _W_FORMAT(dom_ids, ri) if ndoms > 0 else "no_domains"
        domains_out = []
        for d in range(1, int(ndoms) + 1):
            rnums = [r for r, did in zip(ri_list, dom_ids_list) if did == d]
            confs = [c for c, did in zip(conf_list, dom_ids_list) if did == d]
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
            "status": f"err:{type(e).__name__}:{str(e)[:160]}",
            "pdb_chain": "",
            "nres": 0,
            "full_plddt": -1.0,
            "n_domains": 0,
            "dom_chopping_str": "",
            "domains": [],
        }


def phase_merizo(shard: int, work_tmp: Path, merizo_dir: Path, extra_site: Path, workers: int, threads_per_worker: int) -> None:
    t0 = time.time()
    meta = json.loads((work_tmp / "extract_meta.json").read_text())
    full_dir = work_tmp / "pdbs_full"
    dom_dir = work_tmp / "pdbs_dom"
    dom_dir.mkdir(parents=True, exist_ok=True)
    fids = sorted(meta["man_by_fam"].keys())
    work_items = [(fid, str(full_dir / f"{fid}.pdb")) for fid in fids]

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
        for idx, r in enumerate(ex.map(_run_merizo_one, work_items, chunksize=8), 1):
            fout.write(json.dumps(r) + "\n")
            if r["status"] != "ok":
                n_err += 1
                if len(err_samples) < 5:
                    err_samples.append(f"{r['fam_id']}: {r['status']}")
            elif r["n_domains"] == 0:
                n_0 += 1
            elif r["n_domains"] == 1:
                n_1 += 1
            else:
                n_ge2 += 1
            n_doms += len(r["domains"])
            if idx % 2000 == 0:
                print(f"  [shard={shard} Merizo] {idx:,}/{len(work_items):,} done ({time.time()-t0:.1f}s), domains={n_doms:,}, err={n_err}", flush=True)

    t_mer = round(time.time() - t0, 2)
    m_info = {
        "shard": shard,
        "merizo_seconds": t_mer,
        "real_scipy_required": True,
        "workers": workers,
        "threads_per_worker": threads_per_worker,
        "n_inputs": len(work_items),
        "n_0_domains": n_0,
        "n_1_domain": n_1,
        "n_ge2_domains": n_ge2,
        "total_domain_pdbs": n_doms,
        "n_errors": n_err,
        "err_samples": err_samples,
    }
    (work_tmp / "merizo_timing.json").write_text(json.dumps(m_info, indent=2) + "\n")
    print(f"[shard={shard} phase=merizo] {json.dumps(m_info)}", flush=True)
    assert n_err == 0, f"Shard {shard} Merizo errors: {err_samples}"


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
        0.0,   # is_t1prok = 0
        1.0,   # is_foldseek_sprot = 1 (3D PDB Foldseek vs Swiss-Prot)
        0.0,   # is_t1prok * fident
        0.0,   # is_t1prok * log1p(bits/100)
        fi,    # is_foldseek_sprot * fident
    ]
    z = sum(wi * xi for wi, xi in zip(w, x))
    z = max(-30.0, min(30.0, z))
    p = 1.0 / (1.0 + math.exp(-z))
    return round(max(0.01, min(0.995, p)), 4)


def score_sprot_ec3_frozen_pilot2(
    tsv_path: Path,
    known_qids: set[str],
    sprot_ec: dict,
    tpl_qc: dict,
    p2_params: dict,
    b2_weights: list[float],
) -> tuple[dict[str, dict], dict]:
    """EXACT frozen Pilot 2 EC3 class gate + frozen Step 2 b2 score (CHEMISTRY_CLASS_FOLD ONLY — NEVER 4-digit!)."""
    ec3_acc: dict[str, dict[str, list]] = defaultdict(dict)
    stats = {"raw_rows": 0, "unmatched_qids": 0, "matched_qids": 0}
    if not tsv_path.exists():
        return {}, stats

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
            if target.startswith("AF-") and "-F" in target:
                target = target.split("-")[1]
            fident, bits, ev, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            if fident > 1.0:
                fident /= 100.0
            if tpl_qc.get(target, "UNKNOWN").startswith("HUB_"):
                continue
            sp = sprot_ec.get(target)
            if sp is None:
                continue
            _, e3s, _, dom = sp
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

    stats["matched_qids"] = len(matched_set)
    assert stats["raw_rows"] > 0, f"Empty Foldseek TSV (possible exec failure): {tsv_path}"
    assert stats["unmatched_qids"] == 0, f"Foldseek unmatched query IDs in {tsv_path}: {stats}"

    out: dict[str, dict] = {}
    for qid, d3 in ec3_acc.items():
        ranked = sorted(d3.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        top_ec3, top_v = ranked[0]
        sec_bits = ranked[1][1][0] if len(ranked) > 1 else 0.0
        tot_sum = sum(v[1] for _, v in ranked)
        purity = top_v[1] / max(1e-9, tot_sum)
        margin = top_v[0] - sec_bits

        if (
            top_v[0] >= p2_params["chem_min_bits"]
            and purity >= p2_params["chem_min_purity"]
            and margin >= p2_params["chem_min_margin"]
        ):
            sc_b2 = score_b2_frozen(top_v[6], top_v[0], purity, margin, top_v[4], top_v[5], top_v[2], top_v[7], b2_weights)
            out[qid] = {
                "assertion_type": "CHEMISTRY_CLASS_FOLD",
                "statement_kind": "EC",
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
            }
    return out, stats


def phase_score_shard(shard: int, work_tmp: Path) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq

    t0 = time.time()
    SHARDS_DIR.mkdir(parents=True, exist_ok=True)
    meta = json.loads((work_tmp / "extract_meta.json").read_text())
    m_timing = json.loads((work_tmp / "merizo_timing.json").read_text())
    fs_timing = json.loads((work_tmp / "foldseek_timings.json").read_text())
    man_by_fam: dict[str, dict] = meta["man_by_fam"]

    dom_rows = []
    dom_meta_by_id: dict[str, dict] = {}
    dom_ids_by_fam: dict[str, list[str]] = defaultdict(list)
    full_info_by_fam: dict[str, dict] = {}

    with open(work_tmp / "merizo_results.jsonl") as f:
        for ln in f:
            r = json.loads(ln)
            fid = r["fam_id"]
            mf = man_by_fam[fid]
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
                    dom_rows.append({
                        "fam_id": fid,
                        "structure_cohort": mf["structure_cohort"],
                        "cohort_tag": mf["cohort_tag"],
                        "in_stageb_targets_b3": False,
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
                dom_rows.append({
                    "fam_id": fid,
                    "structure_cohort": mf["structure_cohort"],
                    "cohort_tag": mf["cohort_tag"],
                    "in_stageb_targets_b3": False,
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

    p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
    b2_weights = json.loads(B2_FROZEN_CAL.read_text())["fitted_on_all_dev"]["logreg_weights"]
    sprot_ec, tpl_qc = load_sprot_and_hub()

    calls_full, st_full = score_sprot_ec3_frozen_pilot2(
        work_tmp / "sprot_full.tsv", set(man_by_fam.keys()), sprot_ec, tpl_qc, p2_params, b2_weights
    )
    calls_dom, st_dom = score_sprot_ec3_frozen_pilot2(
        work_tmp / "sprot_dom.tsv", set(dom_meta_by_id.keys()), sprot_ec, tpl_qc, p2_params, b2_weights
    )

    ec_rows = []
    for fid in sorted(man_by_fam.keys()):
        mf = man_by_fam[fid]
        fi = full_info_by_fam[fid]
        cf = calls_full.get(fid)
        if cf is not None:
            ec_rows.append({
                "fam_id": fid,
                "structure_cohort": mf["structure_cohort"],
                "cohort_tag": mf["cohort_tag"],
                "n_lineages": mf["n_lineages"],
                "arm": "full_chain",
                "domain_idx": 0,
                "domain_id": None,
                "domain_start": 1,
                "domain_end": fi["nres"],
                "n_domains": fi["n_domains"],
                "domain_plddt": fi["full_plddt"],
                "evidence_source": "FOLDSEEK_SPROT217K_FULL",
                **cf,
            })
        for did in dom_ids_by_fam.get(fid, []):
            cd = calls_dom.get(did)
            if cd is None:
                continue
            dm = dom_meta_by_id[did]
            ec_rows.append({
                "fam_id": fid,
                "structure_cohort": mf["structure_cohort"],
                "cohort_tag": mf["cohort_tag"],
                "n_lineages": mf["n_lineages"],
                "arm": "chopped",
                "domain_idx": dm["domain_idx"],
                "domain_id": did,
                "domain_start": dm["domain_start"],
                "domain_end": dm["domain_end"],
                "n_domains": dm["n_domains"],
                "domain_plddt": dm["domain_plddt"],
                "evidence_source": "FOLDSEEK_SPROT217K_MERIZO",
                **cd,
            })

    ec_pq = SHARDS_DIR / f"shard_{shard}_ec_calls_raw.parquet"
    dom_pq = SHARDS_DIR / f"shard_{shard}_merizo_domains.parquet"
    pq.write_table(pa.Table.from_pylist(ec_rows), ec_pq, compression="zstd")
    pq.write_table(pa.Table.from_pylist(dom_rows), dom_pq, compression="zstd")

    t_score = round(time.time() - t0, 2)
    audit = {
        "shard": shard,
        "n_fams": len(man_by_fam),
        "by_cohort_tag": meta["by_cohort_tag"],
        "extract_seconds": meta["extract_seconds"],
        "merizo_timing": m_timing,
        "foldseek_timings": fs_timing,
        "score_seconds": t_score,
        "foldseek_parse_stats": {"sprot_full": st_full, "sprot_chopped": st_dom},
        "n_ec_rows_raw": len(ec_rows),
        "n_full_chain_fams": len(calls_full),
        "n_chopped_dom_calls": len(calls_dom),
        "ec_pq_sha256": sha256_file(ec_pq),
        "dom_pq_sha256": sha256_file(dom_pq),
    }
    (SHARDS_DIR / f"shard_{shard}_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(f"[shard={shard} phase=score_shard] DONE in {t_score:.2f}s: full_fams={len(calls_full):,}, chop_dom_calls={len(calls_dom):,}", flush=True)


def phase_aggregate(n_shards: int) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq

    t0 = time.time()
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Verify frozen Step 3 files bit-for-bit against Step 3 FROZEN.json
    b3_frozen = json.loads(B3_FROZEN_JSON.read_text())
    for fname, fpath in [
        ("b3_domain_chop_ec_calls.parquet", B3_FROZEN_EC_PQ),
        ("b3_merizo_domains.parquet", B3_FROZEN_DOM_PQ),
    ]:
        exp_sha = b3_frozen["files"][fname]["sha256"]
        got_sha = sha256_file(fpath)
        assert got_sha == exp_sha, f"Step 3 frozen SHA mismatch for {fname}: {got_sha} != {exp_sha}"

    # 2. Load banlist (115,902 unique families across all 4 target files) for zero-donor-leak verification
    ban_fams: set[str] = set()
    for bp in (P2_TARGETS_TSV, SB_TARGETS_TSV, TARGETS_B3_TSV, TARGETS_SYS_TSV):
        with open(bp) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("part") in ("sealed", "decoy"):
                    ban_fams.add(r["fam_id"])

    # 3. Load manifest & targets_b3 to verify exact 10,000 + 50,412 = 60,412 coverage
    b3_fams: set[str] = set()
    with open(TARGETS_B3_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            b3_fams.add(r["fam_id"])
    man_rows = pq.read_table(MANIFEST_PQ).to_pylist()
    man_by_fam = {r["fam_id"]: r for r in man_rows}
    assert len(man_by_fam) == 60412
    expected_new = set(man_by_fam.keys()) - b3_fams
    assert len(expected_new) == 50412

    # 4. Read all 6 shards & verify exact completeness
    shard_audits = []
    new_dom_rows = []
    new_ec_raw = []
    seen_new_fams: set[str] = set()
    for s in range(n_shards):
        aud_p = SHARDS_DIR / f"shard_{s}_audit.json"
        ec_p = SHARDS_DIR / f"shard_{s}_ec_calls_raw.parquet"
        dom_p = SHARDS_DIR / f"shard_{s}_merizo_domains.parquet"
        assert aud_p.exists() and ec_p.exists() and dom_p.exists(), f"Missing shard {s} outputs!"
        aud = json.loads(aud_p.read_text())
        assert aud["merizo_timing"]["n_errors"] == 0, f"Shard {s} Merizo error!"
        assert aud["foldseek_parse_stats"]["sprot_full"]["unmatched_qids"] == 0
        assert aud["foldseek_parse_stats"]["sprot_chopped"]["unmatched_qids"] == 0
        shard_audits.append(aud)
        drows = pq.read_table(dom_p).to_pylist()
        sfams = {r["fam_id"] for r in drows}
        assert len(sfams & seen_new_fams) == 0, f"Duplicate fam_id across shards at shard {s}!"
        seen_new_fams |= sfams
        new_dom_rows.extend(drows)
        new_ec_raw.extend(pq.read_table(ec_p).to_pylist())

    assert seen_new_fams == expected_new, f"Shard coverage mismatch: {len(seen_new_fams)} vs {len(expected_new)}"
    assert len(seen_new_fams & b3_fams) == 0

    # Index 50,412 new calls by (arm, fam_id)
    new_full_by_fam: dict[str, dict] = {}
    new_chop_by_fam: dict[str, list[dict]] = defaultdict(list)
    for r in new_ec_raw:
        assert r["assertion_type"] == "CHEMISTRY_CLASS_FOLD" and r["statement"].endswith(".-")
        if r["arm"] == "full_chain":
            new_full_by_fam[r["fam_id"]] = r
        elif r["arm"] == "chopped":
            new_chop_by_fam[r["fam_id"]].append(r)

    # Identify >=2-domain fallback calls on 50,412 new families (EXACT same-search no-full-chain rule!)
    new_fallback_by_fam: dict[str, list[dict]] = {}
    for fid, drows in new_chop_by_fam.items():
        if fid in new_full_by_fam:
            continue
        ge2 = [r for r in drows if int(r["n_domains"]) >= 2]
        if ge2:
            ge2.sort(key=lambda r: (-float(r["top_bits"]), -float(r["best_fident"]), int(r["domain_idx"])))
            new_fallback_by_fam[fid] = ge2

    # Build deterministic same-cohort_tag one-to-one derangement across ALL 50,412 new families for random_fold_hit controls
    rng = random.Random(SEED)
    by_ct: dict[str, list[str]] = defaultdict(list)
    for fid in sorted(expected_new):
        by_ct[man_by_fam[fid]["cohort_tag"]].append(fid)
    perm_map: dict[str, str] = {}
    for ct, fids in sorted(by_ct.items()):
        sh = list(fids)
        rng.shuffle(sh)
        for i, fid in enumerate(fids):
            if sh[i] == fid and len(fids) > 1:
                j = (i + 1) % len(fids)
                sh[i], sh[j] = sh[j], sh[i]
        for fid, donor in zip(fids, sh):
            assert fid != donor and man_by_fam[fid]["cohort_tag"] == man_by_fam[donor]["cohort_tag"]
            perm_map[fid] = donor

    # Emit c4_domain_chop_50k_eval.parquet (all 50,412 new families, 6 arms, CHEMISTRY_CLASS_FOLD ONLY!)
    eval_rows = []
    eval_arm_counts = Counter()

    def _make_eval_row(target_fid: str, src_row: dict, arm: str, is_rand: bool) -> dict:
        mf = man_by_fam[target_fid]
        return {
            "fam_id": target_fid,
            "structure_cohort": COHORT_NORM[mf["cohort_tag"]],
            "cohort_tag": mf["cohort_tag"],
            "n_lineages": int(mf["n_lineages"]),
            "arm": arm,
            "domain_idx": int(src_row["domain_idx"]),
            "domain_id": (f"{target_fid}__RAND_D{src_row['domain_idx']}" if (is_rand and int(src_row["domain_idx"]) > 0) else src_row["domain_id"]),
            "domain_start": int(src_row["domain_start"]),
            "domain_end": int(src_row["domain_end"]),
            "n_domains": int(src_row["n_domains"]),
            "domain_plddt": float(src_row["domain_plddt"]),
            "assertion_type": "CHEMISTRY_CLASS_FOLD",
            "statement_kind": "EC",
            "statement": src_row["statement"],
            "score": float(src_row["score"]),
            "evidence_source": src_row["evidence_source"],
            "fold_hit_id": src_row["fold_hit_id"],
            "fold_evalue": float(src_row["fold_evalue"]),
            "best_fident": float(src_row["best_fident"]),
            "top_qcov": float(src_row["top_qcov"]),
            "top_tcov": float(src_row["top_tcov"]),
            "top_bits": float(src_row["top_bits"]),
            "ec3_purity": float(src_row["ec3_purity"]),
            "ec3_margin": float(src_row["ec3_margin"]),
        }

    for fid in sorted(expected_new):
        donor = perm_map[fid]
        ct = man_by_fam[fid]["cohort_tag"]
        if fid in new_full_by_fam:
            eval_rows.append(_make_eval_row(fid, new_full_by_fam[fid], "full_chain", False))
            eval_arm_counts[("full_chain", ct)] += 1
        for r in new_chop_by_fam.get(fid, ()):
            eval_rows.append(_make_eval_row(fid, r, "chopped", False))
            eval_arm_counts[("chopped", ct)] += 1
        for r in new_fallback_by_fam.get(fid, ()):
            eval_rows.append(_make_eval_row(fid, r, "ge2dom_fallback_only", False))
            eval_arm_counts[("ge2dom_fallback_only", ct)] += 1
        if donor in new_full_by_fam:
            eval_rows.append(_make_eval_row(fid, new_full_by_fam[donor], "full_chain_random_fold_hit", True))
            eval_arm_counts[("full_chain_random_fold_hit", ct)] += 1
        for r in new_chop_by_fam.get(donor, ()):
            eval_rows.append(_make_eval_row(fid, r, "chopped_random_fold_hit", True))
            eval_arm_counts[("chopped_random_fold_hit", ct)] += 1
        for r in new_fallback_by_fam.get(donor, ()):
            eval_rows.append(_make_eval_row(fid, r, "ge2dom_fallback_random_fold_hit", True))
            eval_arm_counts[("ge2dom_fallback_random_fold_hit", ct)] += 1

    # 5. Load frozen Step 3 10,000 families & extract their >=2-domain fallback calls (same-search no-full-chain rule!)
    b3_ec = pq.read_table(B3_FROZEN_EC_PQ).to_pylist()
    b3_full_fams = {
        r["fam_id"] for r in b3_ec
        if r["arm"] == "full_chain" and r["assertion_type"] == "CHEMISTRY_CLASS_FOLD"
    }
    b3_fallback_by_fam: dict[str, list[dict]] = defaultdict(list)
    for r in b3_ec:
        if (
            r["arm"] == "chopped"
            and r["assertion_type"] == "CHEMISTRY_CLASS_FOLD"
            and int(r["n_domains"]) >= 2
            and r["fam_id"] not in b3_full_fams
        ):
            b3_fallback_by_fam[r["fam_id"]].append(r)
    for fid in b3_fallback_by_fam:
        b3_fallback_by_fam[fid].sort(key=lambda r: (-float(r["top_bits"]), -float(r["best_fident"]), int(r["domain_idx"])))

    # Combine all 60,412 fallback calls into c4_layerB_domain_chop_ec3_fallback.parquet
    all_full_fams_60k = b3_full_fams | set(new_full_by_fam.keys())
    fallback_rows = []
    fb_stats = Counter()
    fb_fams_by_cohort: dict[str, set[str]] = defaultdict(set)

    def _emit_fb_group(fb_map: dict[str, list[dict]], in_b3: bool) -> None:
        for fid, drows in sorted(fb_map.items()):
            mf = man_by_fam[fid]
            ct = mf["cohort_tag"]
            scoh = COHORT_NORM[ct]
            for rank_idx, r in enumerate(drows):
                assert int(r["n_domains"]) >= 2
                assert r["assertion_type"] == "CHEMISTRY_CLASS_FOLD"
                assert r["statement"].endswith(".-")
                assert fid not in all_full_fams_60k
                fi = float(r["best_fident"])
                if scoh == "control":
                    if fi >= 0.20:
                        tier = "FALLBACK_CTRL_GE20ID"
                        disp = True
                    else:
                        tier = "FALLBACK_CTRL_LT20ID_HIDDEN"
                        disp = False
                elif scoh == "dark":
                    tier = "FALLBACK_DARK_UNVALIDATED_HIDDEN"
                    disp = False
                else:
                    tier = "FALLBACK_NOVELFOLD_UNVALIDATED_HIDDEN"
                    disp = False
                fallback_rows.append({
                    "fam_id": fid,
                    "structure_cohort": scoh,
                    "cohort_tag": ct,
                    "in_stageb_targets_b3": in_b3,
                    "n_lineages": int(mf["n_lineages"]),
                    "n_domains": int(r["n_domains"]),
                    "domain_idx": int(r["domain_idx"]),
                    "domain_id": r["domain_id"],
                    "domain_start": int(r["domain_start"]),
                    "domain_end": int(r["domain_end"]),
                    "domain_plddt": float(r["domain_plddt"]),
                    "is_top_domain_for_fam": (rank_idx == 0),
                    "assertion_type": "CHEMISTRY_CLASS_FOLD",
                    "statement_kind": "EC",
                    "statement": r["statement"],
                    "score": float(r["score"]),
                    "score_note": "UNRECALIBRATED_B2_3D_ESMFOLD_READS_3_TO_7_PTS_HIGH",
                    "evidence_source": "FOLDSEEK_SPROT217K_MERIZO_GE2DOM_FALLBACK",
                    "fold_hit_id": r["fold_hit_id"],
                    "fold_evalue": float(r["fold_evalue"]),
                    "best_fident": fi,
                    "top_qcov": float(r["top_qcov"]),
                    "top_tcov": float(r["top_tcov"]),
                    "top_bits": float(r["top_bits"]),
                    "ec3_purity": float(r["ec3_purity"]),
                    "ec3_margin": float(r["ec3_margin"]),
                    "display_tier": tier,
                    "default_display": disp,
                })
                fb_stats[(scoh, tier, in_b3)] += 1
                fb_fams_by_cohort[scoh].add(fid)

    _emit_fb_group(b3_fallback_by_fam, True)
    _emit_fb_group(new_fallback_by_fam, False)
    fallback_rows.sort(key=lambda r: (r["fam_id"], int(r["domain_idx"])))

    # Hard invariants on shipped fallback table
    assert all(r["n_domains"] >= 2 for r in fallback_rows), "1-domain leak in fallback!"
    assert all(r["assertion_type"] == "CHEMISTRY_CLASS_FOLD" and r["statement"].endswith(".-") for r in fallback_rows), "4-digit leak!"
    assert all((not r["default_display"]) for r in fallback_rows if r["structure_cohort"] in ("dark", "novelfold")), "Dark/novelfold default_display leak!"
    n_ban_eval = sum(1 for r in eval_rows if r["fold_hit_id"] in ban_fams)
    n_ban_fb = sum(1 for r in fallback_rows if r["fold_hit_id"] in ban_fams)
    assert n_ban_eval == 0 and n_ban_fb == 0, f"BLINDNESS VIOLATION: ban donors eval={n_ban_eval}, fb={n_ban_fb}"

    # Combine Merizo domains across all 60,412 families
    b3_dom_raw = pq.read_table(B3_FROZEN_DOM_PQ).to_pylist()
    b3_dom_norm = [
        {
            "fam_id": r["fam_id"],
            "structure_cohort": COHORT_NORM[r["cohort_tag"]],
            "cohort_tag": r["cohort_tag"],
            "in_stageb_targets_b3": True,
            "status": r["status"],
            "full_nres": int(r["full_nres"]),
            "full_plddt": float(r["full_plddt"]),
            "n_domains": int(r["n_domains"]),
            "domain_id": r["domain_id"],
            "domain_idx": int(r["domain_idx"]),
            "domain_start": r["domain_start"],
            "domain_end": r["domain_end"],
            "domain_len": int(r["domain_len"]),
            "domain_segments": r["domain_segments"],
            "domain_plddt": r["domain_plddt"],
            "domain_conf": r["domain_conf"],
            "dom_chopping_str": r["dom_chopping_str"],
        }
        for r in b3_dom_raw
    ]
    all_dom_rows = b3_dom_norm + new_dom_rows
    all_dom_rows.sort(key=lambda r: (r["fam_id"], int(r["domain_idx"])))
    all_dom_fams = {r["fam_id"] for r in all_dom_rows}
    assert len(all_dom_fams) == 60412, f"Expected 60,412 unique domain fams, got {len(all_dom_fams)}"

    out_eval = WORK_DIR / "c4_domain_chop_50k_eval.parquet"
    out_fb = WORK_DIR / "c4_layerB_domain_chop_ec3_fallback.parquet"
    out_dom = WORK_DIR / "c4_merizo_domains_60k.parquet"
    pq.write_table(pa.Table.from_pylist(eval_rows), out_eval, compression="zstd")
    pq.write_table(pa.Table.from_pylist(fallback_rows), out_fb, compression="zstd")
    pq.write_table(pa.Table.from_pylist(all_dom_rows), out_dom, compression="zstd")

    # Domain distribution summary across all 60,412
    dom_per_fam = {}
    for r in all_dom_rows:
        dom_per_fam[r["fam_id"]] = (r["structure_cohort"], r["in_stageb_targets_b3"], int(r["n_domains"]))
    dom_dist = {}
    for scoh in ("control", "dark", "novelfold"):
        sub = [nd for (c, _, nd) in dom_per_fam.values() if c == scoh]
        c_nd = Counter(sub)
        ge2 = sum(v for k, v in c_nd.items() if k >= 2)
        dom_dist[scoh] = {
            "n_fams": len(sub),
            "n_0_dom": c_nd.get(0, 0),
            "n_1_dom": c_nd.get(1, 0),
            "n_2_dom": c_nd.get(2, 0),
            "n_3_dom": c_nd.get(3, 0),
            "n_ge4_dom": sum(v for k, v in c_nd.items() if k >= 4),
            "n_ge2_dom": ge2,
            "frac_ge2_dom": round(ge2 / max(1, len(sub)), 4),
        }

    # Detailed 50,412 new-cohort summary (specifically exposing the 19,221 unused esmfold_ctrl blind set counts!)
    new_summary = {}
    for ct in ("esmfold_ctrl", "esmfold_dark", "folding_novelfold"):
        ct_fams = set(by_ct[ct])
        ff = ct_fams & set(new_full_by_fam.keys())
        fc = ct_fams & set(new_chop_by_fam.keys())
        fb = ct_fams & set(new_fallback_by_fam.keys())
        fb_ge20 = {f for f in fb if any(float(r["best_fident"]) >= 0.20 for r in new_fallback_by_fam[f])}
        new_summary[ct] = {
            "n_fams_new": len(ct_fams),
            "n_full_chain_ec3_fams": len(ff),
            "n_chopped_ec3_fams": len(fc),
            "n_ge2dom_fallback_fams": len(fb),
            "n_ge2dom_fallback_fams_ge20id": len(fb_ge20),
            "n_ge2dom_fallback_rows": sum(len(new_fallback_by_fam[f]) for f in fb),
        }

    audit = {
        "step": "stage_c_step_c4_domain_chop_60k",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "aggregate_wall_seconds": round(time.time() - t0, 2),
        "n_total_unique_esmfold_fams": 60412,
        "n_step3_frozen_fams": 10000,
        "n_stepc4_new_fams": 50412,
        "combined_banlist_size": len(ban_fams),
        "n_banlist_donors_eval": n_ban_eval,
        "n_banlist_donors_fallback": n_ban_fb,
        "n_merizo_errors_total": sum(a["merizo_timing"]["n_errors"] for a in shard_audits),
        "shard_timings_summary": [
            {
                "shard": a["shard"],
                "n_fams": a["n_fams"],
                "extract_s": a["extract_seconds"],
                "merizo_s": a["merizo_timing"]["merizo_seconds"],
                "fs_full_s": a["foldseek_timings"]["sprot_full_sec"],
                "fs_dom_s": a["foldseek_timings"]["sprot_chopped_sec"],
                "score_s": a["score_seconds"],
            }
            for a in shard_audits
        ],
        "domain_distribution_60k": dom_dist,
        "new_50k_summary_by_cohort_tag": new_summary,
        "eval_50k_row_counts_by_arm_cohort": {f"{k[0]}|{k[1]}": v for k, v in sorted(eval_arm_counts.items())},
        "fallback_60k_counts": {
            "total_rows": len(fallback_rows),
            "total_unique_fams": len({r["fam_id"] for r in fallback_rows}),
            "default_display_true_rows": sum(1 for r in fallback_rows if r["default_display"]),
            "default_display_true_fams": len({r["fam_id"] for r in fallback_rows if r["default_display"]}),
            "unique_fams_by_cohort": {k: len(v) for k, v in sorted(fb_fams_by_cohort.items())},
            "rows_by_cohort_tier_in_b3": {f"{k[0]}|{k[1]}|in_b3={k[2]}": v for k, v in sorted(fb_stats.items())},
        },
        "outputs": {
            p.name: {
                "path": str(p),
                "bytes": p.stat().st_size,
                "row_count": pq.read_metadata(p).num_rows,
                "sha256": sha256_file(p),
            }
            for p in (out_eval, out_fb, out_dom)
        },
    }
    (WORK_DIR / "c4_domain_chop_60k_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    # Clean shard intermediates immediately per Robert's scratch clean-up rule!
    shutil.rmtree(SHARDS_DIR, ignore_errors=True)
    audit["shards_dir_cleaned"] = not SHARDS_DIR.exists()
    (WORK_DIR / "c4_domain_chop_60k_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=["extract", "merizo", "score_shard", "aggregate"], required=True)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--n-shards", type=int, default=6)
    ap.add_argument("--work-tmp", type=Path, default=Path("/tmp"))
    ap.add_argument("--merizo-dir", type=Path, default=Path("."))
    ap.add_argument("--extra-site", type=Path, default=Path("."))
    ap.add_argument("--workers", type=int, default=96)
    ap.add_argument("--threads-per-worker", type=int, default=2)
    args = ap.parse_args()

    if args.phase == "extract":
        phase_extract(args.shard, args.n_shards, args.work_tmp)
    elif args.phase == "merizo":
        phase_merizo(args.shard, args.work_tmp, args.merizo_dir, args.extra_site, args.workers, args.threads_per_worker)
    elif args.phase == "score_shard":
        phase_score_shard(args.shard, args.work_tmp)
    else:
        phase_aggregate(args.n_shards)


if __name__ == "__main__":
    main()
