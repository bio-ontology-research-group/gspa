#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 1 — Fold-Only 4-Digit EC Comparison (Zero Re-Tuning).

Implements LOOP_PROTOCOL.md Step 1 under strict blindness:
  - Uses the EXACT same inputs, banlist (50,000 sealed + decoy in targets_pilot2.tsv),
    non-hub fold-hit filtering, and frozen Pilot 2 thresholds (pilot2_frozen_params.json)
    as Stage A Pilot 2 (v96_pilot2_struct_neighbor.py, commit d2b58728).
  - Removes ONLY the operon neighbourhood filter: emits the top fold-hit 4-digit EC
    (best_ec4 within top_ec3) using fold hits alone, across three exact frozen gates
    from pilot2_frozen_params.json (NOTHING re-tuned):
      1. fold_only_hi300:   top_bits >= 300.0 & ec3_purity >= 0.55 & best_ec4 != None
         (exact frozen fold requirement of every Pilot 2 EXACT_ACTIVITY call, minus neighbourhood)
      2. fold_only_chem140: top_bits >= 140.0 & ec3_purity >= 0.60 & ec3_margin >= 20.0 & best_ec4 != None
         (exact frozen CHEMISTRY_CLASS_FOLD gate, emitting best_ec4 instead of 3-digit EC)
      3. fold_only_cx120:   top_bits >= 120.0 & ec3_purity >= 0.55 & best_ec4 != None
         (exact frozen cx_min_fold_bits / cx_min_fold_purity gate, minus neighbourhood)
  - Marks in_pilot2_exact_set (and matches_pilot2_exact_ec4) by joining ONLY to our own
    frozen Stage A pilot2_struct_neighbor_typed.parquet (real arm) so the scorer can
    evaluate BOTH the matched 503-family subset AND the full fold-only reach.
  - Emits both arm='real' and arm='random_fold_hit' (same-part permutation from c3-harness).
  - ZERO sealed/decoy labels read; ZERO banlist donors allowed (hard assertions).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b1_fold_only_ec4"
TMP_DIR = OUT_DIR / "_tmp_b1"
DDB_TMP = OUT_DIR / "_tmp_ddb_b1"
DUCKDB = "/project/k10018/sw/bin/duckdb"

# Public Stage A inputs & frozen Pilot 2 parameters/outputs (ZERO access to eval_sealed!)
TARGETS_TSV = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"
DEV_SPLIT_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_pilot2_dev_split.parquet"
PERM_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_pilot2_control_permutations.parquet"
ANCHORS_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_hmm_neighbor_anchors.parquet"

XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
BRIDGE_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_atlas_to_v951_bridge.parquet"

P2_FROZEN_DIR = ROOT / "gspa-v9.6/stage_a_predictions/pilot2_struct_neighbor"
P2_FROZEN_PARAMS = P2_FROZEN_DIR / "pilot2_frozen_params.json"
P2_FROZEN_TYPED = P2_FROZEN_DIR / "pilot2_struct_neighbor_typed.parquet"

KO_EC = ROOT / "gspa-v9.0/data/dgpp_ref/go_mapping/ko_ec.tsv"
KEGG_LIST_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_list_ko.tsv"
SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"

FAM_ACTIVESITE_PQ = ROOT / "atlas-refinement-v2/work/p0/fam_activesite.parquet"
HUB_AUDIT_PQ = ROOT / "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet"
V5_SPROT_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet"
V5_T1PROK_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
EC_BRACKET_RE = re.compile(r"\[EC:([^\]]+)\]")
KO_RE = re.compile(r"K\d{5}")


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
            else:
                ps = tok.split(".")
                if len(ps) >= 1 and ps[0].isdigit() and 1 <= int(ps[0]) <= 7:
                    ec1s.add(ps[0])
    return ec1s, ec3s, ec4s


def load_refs() -> dict:
    ko_to_ec4: dict[str, set[str]] = defaultdict(set)
    ko_to_ec3: dict[str, set[str]] = defaultdict(set)
    with open(KO_EC) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                ec = ps[1].replace("ec:", "").strip()
                _, e3, e4 = parse_ec_tokens(ec)
                ko_to_ec3[ko] |= e3
                ko_to_ec4[ko] |= e4
    with open(KEGG_LIST_KO) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                for m in EC_BRACKET_RE.finditer(ps[1]):
                    _, e3, e4 = parse_ec_tokens(m.group(1))
                    ko_to_ec3[ko] |= e3
                    ko_to_ec4[ko] |= e4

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
    return {"ko_to_ec3": ko_to_ec3, "ko_to_ec4": ko_to_ec4, "sprot_ec": sprot_ec, "tpl_qc": tpl_qc}


def extract_fold_hits() -> dict[str, Path]:
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)
    p_meta = TMP_DIR / "tgt_meta.tsv"
    p_act = TMP_DIR / "hits_act.tsv"
    p_sp = TMP_DIR / "hits_sp.tsv"
    p_t1 = TMP_DIR / "hits_t1.tsv"
    p_audit = TMP_DIR / "safety_audit.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{DDB_TMP}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE tgt AS
SELECT fam_id, part, stratum FROM read_csv('{TARGETS_TSV}', delim='\t', header=true);

CREATE TEMP TABLE ban AS
SELECT fam_id FROM tgt WHERE part IN ('sealed', 'decoy');

CREATE TEMP TABLE xw AS
SELECT fam_id, COALESCE(n_genomes_v95, 1)::BIGINT AS n_genomes_v95
FROM read_parquet('{XWALK_PQ}');

COPY (
    SELECT t.fam_id, t.part, t.stratum, x.n_genomes_v95
    FROM tgt t INNER JOIN xw x ON t.fam_id = x.fam_id
) TO '{p_meta}' (HEADER true, DELIMITER '\t');

CREATE TEMP TABLE id_bridge AS
SELECT fam_id AS raw_id, fam_id AS v951_id FROM xw
UNION
SELECT atlas_fam_id AS raw_id, v951_fam_id AS v951_id FROM read_parquet('{BRIDGE_PQ}');

COPY (
    SELECT b.v951_id AS fam_id, f.target, f.ecs, f.bits, f.evalue, f.fident, f.qcov, f.tcov
    FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
    INNER JOIN id_bridge b ON f.fam_id = b.raw_id
    INNER JOIN tgt t ON b.v951_id = t.fam_id
) TO '{p_act}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT b.v951_id AS fam_id, s.target, s.bits, s.evalue, s.fident, s.qcov, s.tcov
    FROM read_parquet('{V5_SPROT_PQ}') s
    INNER JOIN id_bridge b ON s.fam_id = b.raw_id
    INNER JOIN tgt t ON b.v951_id = t.fam_id
) TO '{p_sp}' (HEADER false, DELIMITER '\t');

CREATE TEMP TABLE anchors AS
SELECT fam_id, ko_raw, ec_raw FROM read_parquet('{ANCHORS_PQ}');

COPY (
    SELECT bq.v951_id AS fam_id, bt.v951_id AS target_v951, p.bits, p.evalue, p.fident, p.qcov, p.tcov,
           COALESCE(a.ko_raw, '') AS donor_ko, COALESCE(a.ec_raw, '') AS donor_ec
    FROM read_parquet('{V5_T1PROK_PQ}') p
    INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
    INNER JOIN tgt t ON bq.v951_id = t.fam_id
    INNER JOIN id_bridge bt ON p.target = bt.raw_id
    INNER JOIN anchors a ON bt.v951_id = a.fam_id
    LEFT JOIN ban bn ON bt.v951_id = bn.fam_id
    WHERE bn.fam_id IS NULL
      AND bt.v951_id != bq.v951_id
      AND (COALESCE(a.ko_raw, '') != '' OR COALESCE(a.ec_raw, '') != '')
) TO '{p_t1}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT 'n_banlist_in_anchors' AS k, COUNT(*)::BIGINT AS v FROM anchors a INNER JOIN ban b USING (fam_id)
    UNION ALL
    SELECT 'n_t1prok_banlist_donors', COUNT(*)::BIGINT
    FROM read_csv('{p_t1}', delim='\t', header=false, columns={{'f':'VARCHAR','t':'VARCHAR','b':'DOUBLE','e':'DOUBLE','fi':'DOUBLE','qc':'DOUBLE','tc':'DOUBLE','ko':'VARCHAR','ec':'VARCHAR'}}) x
    INNER JOIN ban b ON x.t = b.fam_id
    UNION ALL
    SELECT 'n_t1prok_self_hits', COUNT(*)::BIGINT
    FROM read_csv('{p_t1}', delim='\t', header=false, columns={{'f':'VARCHAR','t':'VARCHAR','b':'DOUBLE','e':'DOUBLE','fi':'DOUBLE','qc':'DOUBLE','tc':'DOUBLE','ko':'VARCHAR','ec':'VARCHAR'}}) x
    WHERE x.f = x.t
) TO '{p_audit}' (HEADER true, DELIMITER '\t');
"""
    sp = TMP_DIR / "extract_b1.sql"
    sp.write_text(sql)
    with open(sp, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)
    with open(p_audit) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            assert int(r["v"]) == 0, f"BLINDNESS VIOLATION: {r}"
    return {"meta": p_meta, "act": p_act, "sp": p_sp, "t1": p_t1}


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    params = json.loads(P2_FROZEN_PARAMS.read_text())
    refs = load_refs()
    paths = extract_fold_hits()

    # Load frozen Pilot 2 exact-activity calls (real arm only, NO sealed truth!)
    p2_tbl = pq.read_table(
        P2_FROZEN_TYPED,
        columns=["fam_id", "assertion_type", "statement_kind", "statement", "arm"],
    )
    p2_exact_ec4: dict[str, str] = {}
    p2_exact_ko: dict[str, str] = {}
    for fid, at, sk, st, arm in zip(
        p2_tbl["fam_id"].to_pylist(),
        p2_tbl["assertion_type"].to_pylist(),
        p2_tbl["statement_kind"].to_pylist(),
        p2_tbl["statement"].to_pylist(),
        p2_tbl["arm"].to_pylist(),
    ):
        if arm == "real" and at == "EXACT_ACTIVITY_CONTEXT_X_STRUCTURE":
            if sk == "EC":
                p2_exact_ec4[fid] = st
            elif sk == "KO":
                p2_exact_ko[fid] = st

    tgt_meta: dict[str, dict] = {}
    with open(paths["meta"]) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tgt_meta[r["fam_id"]] = {"part": r["part"], "stratum": r["stratum"], "n_lineages": int(r["n_genomes_v95"])}

    tpl_qc = refs["tpl_qc"]
    sprot_ec = refs["sprot_ec"]
    ko_to_ec3 = refs["ko_to_ec3"]
    ko_to_ec4 = refs["ko_to_ec4"]

    # Byte-for-byte identical fold accumulation to v96_pilot2_struct_neighbor.py
    ec3_acc: dict[str, dict[str, list]] = defaultdict(dict)
    ec4_acc: dict[str, dict[str, list]] = defaultdict(dict)

    def add_hit(fid: str, target: str, e3s: set[str], e4s: set[str],
                bits: float, ev: float, fident: float, qcov: float, tcov: float, src: str):
        if bits < 80.0 or ev > 1e-3 or not e3s:
            return
        d3 = ec3_acc[fid]
        for e3 in e3s:
            cur = d3.get(e3)
            if cur is None:
                d3[e3] = [bits, bits, ev, target, qcov, tcov, src, fident]
            else:
                cur[1] += bits
                if bits > cur[0]:
                    cur[0] = bits; cur[2] = ev; cur[3] = target
                    cur[4] = qcov; cur[5] = tcov; cur[6] = src; cur[7] = fident
        d4 = ec4_acc[fid]
        for e4 in e4s:
            cur = d4.get(e4)
            if cur is None:
                d4[e4] = [bits, bits, ev, target, qcov, tcov, src, fident]
            else:
                cur[1] += bits
                if bits > cur[0]:
                    cur[0] = bits; cur[2] = ev; cur[3] = target
                    cur[4] = qcov; cur[5] = tcov; cur[6] = src; cur[7] = fident

    with open(paths["act"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target, ecs = ps[0], ps[1], ps[2]
            if tpl_qc.get(target, "UNKNOWN").startswith("HUB_"):
                continue
            bits, ev, fident, qcov, tcov = float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6]), float(ps[7])
            _, e3s, e4s = parse_ec_tokens(ecs)
            if e3s:
                add_hit(fid, target, e3s, e4s, bits, ev, fident, qcov, tcov, "FOLDSEEK_SPROT")

    with open(paths["sp"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target = ps[0], ps[1]
            if tpl_qc.get(target, "UNKNOWN").startswith("HUB_"):
                continue
            sp = sprot_ec.get(target)
            if sp is None:
                continue
            _, e3s, e4s, dom = sp
            bits, ev, fident, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            if dom == "Eukarya" and fident < 0.20 and bits < 250.0:
                continue
            add_hit(fid, target, e3s, e4s, bits, ev, fident, qcov, tcov, "FOLD3DI_SPROT")

    with open(paths["t1"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target = ps[0], ps[1]
            bits, ev, fident, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            d_ko, d_ec = ps[7], ps[8]
            _, e3s, e4s = parse_ec_tokens(d_ec)
            if d_ko:
                for ko in KO_RE.findall(d_ko):
                    e3s |= ko_to_ec3.get(ko, set())
                    e4s |= ko_to_ec4.get(ko, set())
            if e3s:
                add_hit(fid, target, e3s, e4s, bits, ev, fident, qcov, tcov, "FOLD3DI_T1PROK")

    fold_prof: dict[str, dict] = {}
    for fid, d3 in ec3_acc.items():
        ranked = sorted(d3.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        top_ec3, top_v = ranked[0]
        sec_bits = ranked[1][1][0] if len(ranked) > 1 else 0.0
        tot_sum = sum(v[1] for _, v in ranked)
        ec3_purity = top_v[1] / max(1e-9, tot_sum)
        ec3_margin = top_v[0] - sec_bits

        ec4s_in_top = [(e4, v) for e4, v in ec4_acc.get(fid, {}).items() if e4.startswith(top_ec3[:-1])]
        ec4s_in_top.sort(key=lambda kv: (-kv[1][0], kv[0]))
        if not ec4s_in_top:
            continue
        best_ec4, e4_v = ec4s_in_top[0]
        sec_e4_bits = ec4s_in_top[1][1][0] if len(ec4s_in_top) > 1 else 0.0
        tot_e4_sum = sum(v[1] for _, v in ec4s_in_top)
        ec4_purity_in_ec3 = e4_v[1] / max(1e-9, tot_e4_sum)

        b_tier = "hi" if top_v[0] >= 350.0 else ("mid" if top_v[0] >= 200.0 else "lo")
        p_tier = "pure" if ec3_purity >= 0.85 else "mix"
        src_k = "sprot" if top_v[6] != "FOLD3DI_T1PROK" else "t1prok"
        chem_sc = params["chem_cal"].get(f"{src_k}|{b_tier}|{p_tier}", params["chem_cal"]["default"])

        fold_prof[fid] = {
            "top_ec3": top_ec3,
            "top_bits": top_v[0],
            "ec3_purity": round(ec3_purity, 4),
            "ec3_margin": round(ec3_margin, 2),
            "best_ec4": best_ec4,
            "best_ec4_bits": e4_v[0],
            "ec4_margin": round(e4_v[0] - sec_e4_bits, 2),
            "ec4_purity_in_ec3": round(ec4_purity_in_ec3, 4),
            "fold_hit_id": e4_v[3],
            "fold_evalue": e4_v[2],
            "best_fident": round(e4_v[7], 4),
            "top_qcov": round(e4_v[4], 4),
            "top_tcov": round(e4_v[5], 4),
            "evidence_source": e4_v[6],
            "score": float(chem_sc),
        }

    # Same-part random_fold_hit permutation from c3-harness
    perm_tbl = pq.read_table(PERM_PQ)
    rfold_perm: dict[str, str] = {}
    for fid, rf, p1, p3 in zip(
        perm_tbl["fam_id"].to_pylist(),
        perm_tbl["random_fold_donor_fam_id"].to_pylist(),
        perm_tbl["part"].to_pylist(),
        perm_tbl["random_fold_donor_part"].to_pylist(),
    ):
        assert p1 == p3, f"Cross-part permutation: {fid}"
        rfold_perm[fid] = rf

    # Emit exact frozen-gate fold-only EC4 table
    gates = [
        ("fold_only_hi300", lambda fp: fp["top_bits"] >= 300.0 and fp["ec3_purity"] >= params["cx_min_fold_purity"]),
        ("fold_only_chem140", lambda fp: fp["top_bits"] >= params["chem_min_bits"] and fp["ec3_purity"] >= params["chem_min_purity"] and fp["ec3_margin"] >= params["chem_min_margin"]),
        ("fold_only_cx120", lambda fp: fp["top_bits"] >= params["cx_min_fold_bits"] and fp["ec3_purity"] >= params["cx_min_fold_purity"]),
    ]

    rows: list[dict] = []
    counts = Counter()
    matched_agreement = Counter()
    for arm in ("real", "random_fold_hit"):
        for fid in sorted(tgt_meta.keys()):
            meta = tgt_meta[fid]
            src_fid = rfold_perm[fid] if arm == "random_fold_hit" else fid
            fp = fold_prof.get(src_fid)
            if fp is None:
                continue
            in_p2_ec4 = (arm == "real") and (fid in p2_exact_ec4)
            in_p2_ko = (arm == "real") and (fid in p2_exact_ko)
            matches_p2 = (fp["best_ec4"] == p2_exact_ec4[fid]) if in_p2_ec4 else None

            for gname, pred_fn in gates:
                if not pred_fn(fp):
                    continue
                rows.append({
                    "fam_id": fid,
                    "assertion_type": "EXACT_ACTIVITY_FOLD_ONLY",
                    "statement_kind": "EC",
                    "statement": fp["best_ec4"],
                    "score": fp["score"],
                    "evidence_source": fp["evidence_source"],
                    "n_lineages": meta["n_lineages"],
                    "fold_hit_id": fp["fold_hit_id"],
                    "fold_evalue": fp["fold_evalue"],
                    "best_fident": fp["best_fident"],
                    "top_bits": fp["top_bits"],
                    "ec3_purity": fp["ec3_purity"],
                    "ec3_margin": fp["ec3_margin"],
                    "best_ec4_bits": fp["best_ec4_bits"],
                    "ec4_margin": fp["ec4_margin"],
                    "ec4_purity_in_ec3": fp["ec4_purity_in_ec3"],
                    "in_pilot2_exact_ec4_set": in_p2_ec4,
                    "in_pilot2_exact_ko_set": in_p2_ko,
                    "matches_pilot2_exact_ec4": matches_p2,
                    "rule_gate": gname,
                    "arm": arm,
                })
                counts[(gname, arm, meta["part"])] += 1
                if in_p2_ec4 and gname == "fold_only_hi300":
                    matched_agreement[(meta["part"], "same" if matches_p2 else "diff")] += 1

    out_pq = OUT_DIR / "b1_fold_only_ec4.parquet"
    pq.write_table(pa.Table.from_pylist(rows), out_pq, compression="zstd")

    # Dev-only sanity summary (STRICTLY dev part; ZERO sealed/decoy labels touched!)
    dev_tbl = pq.read_table(DEV_SPLIT_PQ)
    dev_ec4: dict[str, set[str]] = {}
    for fid, ko_raw, ec_raw in zip(dev_tbl["fam_id"].to_pylist(), dev_tbl["ko_raw"].to_pylist(), dev_tbl["ec_raw"].to_pylist()):
        assert tgt_meta[fid]["part"] == "dev"
        _, _, e4s = parse_ec_tokens(ec_raw or "")
        for ko in KO_RE.findall(ko_raw or ""):
            e4s |= ko_to_ec4.get(ko, set())
        if e4s:
            dev_ec4[fid] = e4s

    dev_summary = {}
    for gname, _ in gates:
        for arm in ("real", "random_fold_hit"):
            r_all = n_all = r_m = n_m = 0
            for row in rows:
                if row["rule_gate"] == gname and row["arm"] == arm and row["fam_id"] in dev_ec4:
                    n_all += 1
                    hit = row["statement"] in dev_ec4[row["fam_id"]]
                    if hit:
                        r_all += 1
                    if row["in_pilot2_exact_ec4_set"]:
                        n_m += 1
                        if hit:
                            r_m += 1
            dev_summary[f"{gname}|{arm}"] = {
                "dev_ec4_right": r_all, "dev_ec4_n": n_all,
                "dev_ec4_acc": round(r_all / max(1, n_all), 4),
                "dev_matched_p2_right": r_m, "dev_matched_p2_n": n_m,
                "dev_matched_p2_acc": round(r_m / max(1, n_m), 4),
            }

    audit = {
        "step": "stage_b_step1_fold_only_ec4",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "frozen_params_source": str(P2_FROZEN_PARAMS),
        "n_pilot2_real_exact_ec4": len(p2_exact_ec4),
        "n_pilot2_real_exact_ko": len(p2_exact_ko),
        "matched_agreement_hi300_real": {f"{k[0]}_{k[1]}": v for k, v in sorted(matched_agreement.items())},
        "counts_by_gate_arm_part": {f"{k[0]}|{k[1]}|{k[2]}": v for k, v in sorted(counts.items())},
        "dev_sanity_only_never_claim_for_sealed": dev_summary,
        "outputs": {
            out_pq.name: {
                "path": str(out_pq),
                "bytes": out_pq.stat().st_size,
                "row_count": len(rows),
                "sha256": sha256_file(out_pq),
            }
        },
    }
    (OUT_DIR / "b1_fold_only_ec4_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
