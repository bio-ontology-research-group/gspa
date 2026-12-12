#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Stream W4 Step 01: Zero-Leak (<30% id, 165,902-banlist) Structure EC3/EC4 Rebuild.

Because v96_layerB_chemistry_class_ec3.parquet was built before targets_ctx.tsv existed (old 115,902 banlist),
W4 rebuilds fold-only structure EC3 calls, candidate EC4 hit bit-scores, and the v9.6 fold_only_hi300 EC4 baseline
strictly for all 177,440 frozen S2 T1/T2 KEGG_MODULE families directly from raw structure hit tables:
  1. /scratch/project/k10018/gspa-v3/atlas-refinement-v2/work/p0/fam_activesite.parquet (FOLDSEEK_SPROT)
  2. gspa-ml-v5.tar :: gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet (offset 95919104, FOLD3DI_SPROT)
  3. gspa-ml-v5.tar :: gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet (offset 174475264, FOLD3DI_T1PROK)

Hard guarantees enforced & asserted:
  - ALL 165,902 banned families (banlist_all_165902.parquet) physically excluded from t1prok suppliers (0 leaks asserted!).
  - ALL HUB_* templates excluded via v5_c1_foldseek_template_hub_audit.parquet.
  - Strict fold-only (<30% identity): computes MAX(fident) across ALL non-hub hits (whether EC-annotated or not,
    excluding self-hits in t1prok) across ALL THREE structure hit sources, and filters to max_fident_any_nonhub < 0.30!
  - Exact frozen Pilot 2 EC3 gate (top_bits >= 140, ec3_purity >= 0.60, ec3_margin >= 20) + frozen b2_chem_calibrator.json
    score >= 0.50!
  - Never touches target family's own profile label!

Pre-registered plan: /mnt/data2/leechuck/tmp/gspa-v96-coord/plans/paper_p4.md
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

import pyarrow.parquet as pq

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
P4_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p4_step/work")

S2_FROZEN_PQ = Path("/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet")
P2_FROZEN_PARAMS = Path("/project/k10018/gspa-v3/gspa-v9.6/stage_a_predictions/pilot2_struct_neighbor/pilot2_frozen_params.json")
B2_FROZEN_CAL = Path("/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b2_chem_recal/b2_chem_calibrator.json")

FAM_ACTIVESITE_PQ = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/work/p0/fam_activesite.parquet")
HUB_AUDIT_PQ = REFS_V96 / "v5_c1_foldseek_template_hub_audit.parquet"
SPROT_META = REFS_V96 / "sprot_all_tax_ec_go.tsv.gz"
XWALK_PQ = REFS_V96 / "a01_crosswalk/v96_family_crosswalk.parquet"
BRIDGE_PQ = REFS_V96 / "a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
DUCKDB = "/project/k10018/sw/bin/duckdb"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")


def extract_tar_member(tar_name: str, member: str, dst: Path) -> None:
    off = sz = 0
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[0] == member:
                off, sz = int(ps[4]), int(ps[2])
                break
    assert sz > 0, f"Member {member} not found in {tar_name}"
    with open(ARCHIVE_DIR / tar_name, "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(16 << 20, rem))
            if not chunk:
                raise EOFError("Truncated tar read")
            fout.write(chunk)
            rem -= len(chunk)


def parse_ec_tokens(raw: str) -> tuple[set[str], set[str]]:
    ec3s, ec4s = set(), set()
    if not raw:
        return ec3s, ec4s
    for tok in re.split(r"[;,\s]+", raw.strip()):
        tok = tok.replace("EC:", "").replace("ec:", "").strip()
        if not tok:
            continue
        m4 = EC4_RE.match(tok)
        if m4:
            ec4s.add(tok)
            ec3s.add(f"{m4.group(1)}.{m4.group(2)}.{m4.group(3)}.-")
        else:
            m3 = EC3_RE.match(tok)
            if m3:
                ec3s.add(f"{m3.group(1)}.{m3.group(2)}.{m3.group(3)}.-")
    return ec3s, ec4s


def b2_score_sql(w: list[float], fi: str, bits: str, ev: str, pur: str, mar: str, qc: str, tc: str, nh: str, src: str) -> str:
    is_t1 = f"(CASE WHEN {src} = 'FOLD3DI_T1PROK' THEN 1.0 ELSE 0.0 END)"
    is_fs = f"(CASE WHEN {src} = 'FOLDSEEK_SPROT' THEN 1.0 ELSE 0.0 END)"
    nlog_ev = f"(LEAST(50.0, -log10(GREATEST(1e-300, {ev}))) / 20.0)"
    l_bits = f"ln(1.0 + GREATEST(0.0, {bits}) / 100.0)"
    l_mar = f"ln(1.0 + GREATEST(0.0, {mar}) / 50.0)"
    l_nh = f"ln(1.0 + CAST({nh} AS DOUBLE))"
    terms = [
        f"({w[0]:.12g})",
        f"({w[1]:.12g}) * ({fi})",
        f"({w[2]:.12g}) * LEAST({fi}, 0.15)",
        f"({w[3]:.12g}) * GREATEST(0.0, LEAST({fi}, 0.30) - 0.15)",
        f"({w[4]:.12g}) * GREATEST(0.0, ({fi}) - 0.30)",
        f"({w[5]:.12g}) * {l_bits}",
        f"({w[6]:.12g}) * {nlog_ev}",
        f"({w[7]:.12g}) * ({pur})",
        f"({w[8]:.12g}) * {l_mar}",
        f"({w[9]:.12g}) * LEAST({qc}, {tc})",
        f"({w[10]:.12g}) * {l_nh}",
        f"({w[11]:.12g}) * {is_t1}",
        f"({w[12]:.12g}) * {is_fs}",
        f"({w[13]:.12g}) * {is_t1} * ({fi})",
        f"({w[14]:.12g}) * {is_t1} * {l_bits}",
        f"({w[15]:.12g}) * {is_fs} * ({fi})",
    ]
    z = " + ".join(terms)
    return f"ROUND(GREATEST(0.01, LEAST(0.995, 1.0 / (1.0 + EXP(-GREATEST(-30.0, LEAST(30.0, {z})))))), 4)"


def main() -> None:
    t0 = time.time()
    P4_WORK.mkdir(parents=True, exist_ok=True)
    shm_dir = Path(f"/dev/shm/p4_struct_{os.getpid()}")
    ddb_tmp = shm_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        print("=== [W4 01 1/3] Extracting v5 3Di parquets to /dev/shm & building ref TSVs ===", flush=True)
        p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
        b2_cal = json.loads(B2_FROZEN_CAL.read_text())
        w_b2 = [float(x) for x in b2_cal["fitted_on_all_dev"]["logreg_weights"]]
        assert len(w_b2) == 16 and b2_cal["selected_model"] == "logreg_continuous"

        v5_sprot_pq = shm_dir / "v5_a1_planetary_3di_vs_sprot.parquet"
        v5_t1prok_pq = shm_dir / "v5_a1_planetary_3di_vs_t1prok.parquet"
        extract_tar_member("gspa-ml-v5.tar", "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet", v5_sprot_pq)
        extract_tar_member("gspa-ml-v5.tar", "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet", v5_t1prok_pq)

        # 1. HUB templates
        hub_tbl = pq.read_table(HUB_AUDIT_PQ, columns=["target", "template_qc_class"])
        hub_targets = {t for t, c in zip(hub_tbl["target"].to_pylist(), hub_tbl["template_qc_class"].to_pylist()) if str(c).startswith("HUB_")}
        p_hub = shm_dir / "hub_targets.tsv"
        with open(p_hub, "wt") as f:
            f.write("target\n")
            for t in sorted(hub_targets):
                f.write(f"{t}\n")

        # 2. Swiss-Prot EC3 & EC4
        p_sp3 = shm_dir / "sprot_ec3.tsv"
        p_sp4 = shm_dir / "sprot_ec4.tsv"
        with gzip.open(SPROT_META, "rt") as fin, open(p_sp3, "wt") as f3, open(p_sp4, "wt") as f4:
            f3.write("target\tec3\tdom\n")
            f4.write("target\tec4\tdom\n")
            hdr = fin.readline().rstrip("\n").split("\t")
            ix_lin = hdr.index("Taxonomic lineage (Ids)")
            ix_ec = hdr.index("EC number")
            for ln in fin:
                ps = ln.rstrip("\n").split("\t")
                if len(ps) <= ix_ec:
                    continue
                acc = ps[0]
                if acc in hub_targets:
                    continue
                ec_raw = ps[ix_ec].strip()
                if not ec_raw:
                    continue
                e3s, e4s = parse_ec_tokens(ec_raw)
                if not e3s:
                    continue
                lin = " " + ps[ix_lin]
                dom = "Bacteria" if " 2 (" in lin else ("Archaea" if " 2157 (" in lin else ("Eukarya" if " 2759 (" in lin else "Other"))
                for e3 in sorted(e3s):
                    f3.write(f"{acc}\t{e3}\t{dom}\n")
                for e4 in sorted(e4s):
                    f4.write(f"{acc}\t{e4}\t{dom}\n")

        # 3. Distinct ecs strings in fam_activesite.parquet
        p_act_raw = shm_dir / "act_distinct_ecs.tsv"
        subprocess.run([
            DUCKDB, ":memory:", "-c",
            f"COPY (SELECT DISTINCT ecs FROM read_parquet('{FAM_ACTIVESITE_PQ}') WHERE ecs IS NOT NULL AND ecs != '') TO '{p_act_raw}' (HEADER true, DELIMITER '\t');",
        ], check=True)
        p_act3 = shm_dir / "act_ecs_ec3.tsv"
        p_act4 = shm_dir / "act_ecs_ec4.tsv"
        with open(p_act_raw) as fin, open(p_act3, "wt") as f3, open(p_act4, "wt") as f4:
            f3.write("raw_ecs\tec3\n")
            f4.write("raw_ecs\tec4\n")
            for r in csv.DictReader(fin, delimiter="\t"):
                raw = r["ecs"]
                e3s, e4s = parse_ec_tokens(raw)
                for e3 in sorted(e3s):
                    f3.write(f"{raw}\t{e3}\n")
                for e4 in sorted(e4s):
                    f4.write(f"{raw}\t{e4}\n")

        print(f"=== [W4 01 2/3] Running zero-leak (165,902-banlist, <30% id) structure EC3/EC4 rebuild ({time.time()-t0:.1f}s) ===", flush=True)
        sc_comb = b2_score_sql(w_b2, "c.best_fident", "c.top_bits", "c.fold_evalue", "c.ec3_purity", "c.ec3_margin", "c.top_qcov", "c.top_tcov", "c.n_hits_top_ec3", "c.evidence_source")
        out_targets_pq = P4_WORK / "p4_struct_targets_fold_only.parquet"
        out_ec4_cand_pq = P4_WORK / "p4_struct_ec4_candidate_hits.parquet"
        out_base_ec4_pq = P4_WORK / "p4_baseline_struct_ec4_hi300.parquet"
        audit_tsv = shm_dir / "p4_01_audit.tsv"

        sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE hub_t AS SELECT target FROM read_csv('{p_hub}', delim='\t', header=true);
CREATE TEMP TABLE sp3 AS SELECT target, ec3, dom FROM read_csv('{p_sp3}', delim='\t', header=true);
CREATE TEMP TABLE sp4 AS SELECT target, ec4, dom FROM read_csv('{p_sp4}', delim='\t', header=true);
CREATE TEMP TABLE act3 AS SELECT raw_ecs, ec3 FROM read_csv('{p_act3}', delim='\t', header=true);
CREATE TEMP TABLE act4 AS SELECT raw_ecs, ec4 FROM read_csv('{p_act4}', delim='\t', header=true);

-- Rebuilt non-banned donor EC3 & EC4 (strictly 0 banned families from banlist_all_165902!)
CREATE TEMP TABLE t1_ec3 AS
SELECT DISTINCT d.fam_id AS donor_fam_id, replace(d.statement, 'EC:', '') AS ec3
FROM read_parquet('{PAPER_SHARED}/donor_labels_ko_ec.parquet') d
LEFT JOIN ban_all bn ON d.fam_id = bn.fam_id
WHERE d.statement_kind = 'EC3' AND bn.fam_id IS NULL;

CREATE TEMP TABLE t1_ec4 AS
SELECT DISTINCT d.fam_id AS donor_fam_id, replace(d.statement, 'EC:', '') AS ec4
FROM read_parquet('{PAPER_SHARED}/donor_labels_ko_ec.parquet') d
LEFT JOIN ban_all bn ON d.fam_id = bn.fam_id
WHERE d.statement_kind = 'EC4' AND bn.fam_id IS NULL;

CREATE TEMP TABLE id_bridge AS
SELECT fam_id AS raw_id, fam_id AS v951_id FROM read_parquet('{XWALK_PQ}')
UNION
SELECT atlas_fam_id AS raw_id, v951_fam_id AS v951_id FROM read_parquet('{BRIDGE_PQ}');

-- All 177,440 S2 real KEGG_MODULE rank=1 T1/T2 families (incl. hidden list so every target is scored identically!)
CREATE TEMP TABLE s2_pw_fams AS
SELECT
    s.fam_id, v.fam_int, s.stratum, s.statement AS module_id, s.tier AS pathway_tier,
    CASE
        WHEN s.tier = 'T1_5PLUS_GE50PCT_GE3GEN' THEN 'T1'
        WHEN s.tier = 'T2_4PLUS_GE35PCT_GE2GEN' AND s.stratum != 'F' THEN 'T2_nonF'
        ELSE 'T2_F'
    END AS pathway_tier_group,
    s.n_agreeing_neighbors, s.n_genera AS pw_n_genera, s.weighted_vote_frac AS pw_wvf
FROM read_parquet('{S2_FROZEN_PQ}') s
INNER JOIN read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet') v ON s.fam_id = v.fam_id
WHERE s.arm = 'real' AND s.statement_kind = 'KEGG_MODULE' AND s.rank_for_fam = 1
  AND s.tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN');

-- Compute MAX(fident) across ALL non-hub structure hits (whether EC-annotated or not; non-self for t1prok) for strict <30% gate!
CREATE TEMP TABLE max_fident_all AS
SELECT fam_id, MAX(fi)::DOUBLE AS max_fident_any_nonhub
FROM (
    SELECT pw.fam_id, f.fident::DOUBLE AS fi
    FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
    INNER JOIN id_bridge b ON f.fam_id = b.raw_id
    INNER JOIN s2_pw_fams pw ON b.v951_id = pw.fam_id
    LEFT JOIN hub_t h ON f.target = h.target
    WHERE h.target IS NULL AND f.bits >= 80.0 AND f.evalue <= 1e-3
    UNION ALL
    SELECT pw.fam_id, s.fident::DOUBLE AS fi
    FROM read_parquet('{v5_sprot_pq}') s
    INNER JOIN id_bridge b ON s.fam_id = b.raw_id
    INNER JOIN s2_pw_fams pw ON b.v951_id = pw.fam_id
    LEFT JOIN hub_t h ON s.target = h.target
    WHERE h.target IS NULL AND s.bits >= 80.0 AND s.evalue <= 1e-3
    UNION ALL
    SELECT pw.fam_id, p.fident::DOUBLE AS fi
    FROM read_parquet('{v5_t1prok_pq}') p
    INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
    INNER JOIN s2_pw_fams pw ON bq.v951_id = pw.fam_id
    LEFT JOIN id_bridge bt ON p.target = bt.raw_id
    LEFT JOIN hub_t h ON p.target = h.target
    WHERE h.target IS NULL AND COALESCE(bt.v951_id, p.target) != pw.fam_id AND p.bits >= 80.0 AND p.evalue <= 1e-3
) u
GROUP BY fam_id;

-- Track targets with >=30% hit strictly to excluded HUB_* templates (for transparent disclosure!)
CREATE TEMP TABLE hub_ge30_fams AS
SELECT DISTINCT fam_id FROM (
    SELECT pw.fam_id
    FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
    INNER JOIN id_bridge b ON f.fam_id = b.raw_id
    INNER JOIN s2_pw_fams pw ON b.v951_id = pw.fam_id
    INNER JOIN hub_t h ON f.target = h.target
    WHERE f.bits >= 80.0 AND f.evalue <= 1e-3 AND f.fident >= 0.30
    UNION ALL
    SELECT pw.fam_id
    FROM read_parquet('{v5_sprot_pq}') s
    INNER JOIN id_bridge b ON s.fam_id = b.raw_id
    INNER JOIN s2_pw_fams pw ON b.v951_id = pw.fam_id
    INNER JOIN hub_t h ON s.target = h.target
    WHERE s.bits >= 80.0 AND s.evalue <= 1e-3 AND s.fident >= 0.30
    UNION ALL
    SELECT pw.fam_id
    FROM read_parquet('{v5_t1prok_pq}') p
    INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
    INNER JOIN s2_pw_fams pw ON bq.v951_id = pw.fam_id
    INNER JOIN hub_t h ON p.target = h.target
    WHERE p.bits >= 80.0 AND p.evalue <= 1e-3 AND p.fident >= 0.30
) u;

-- EC3 hits strictly for S2 T1/T2 families, physically excluding ALL 165,902 banned t1prok suppliers!
CREATE TEMP TABLE raw_ec3 AS
SELECT pw.fam_id, a3.ec3, f.bits::DOUBLE AS bits, f.evalue::DOUBLE AS ev,
       f.target AS hit_id, f.qcov::DOUBLE AS qc, f.tcov::DOUBLE AS tc,
       f.fident::DOUBLE AS fi, 'FOLDSEEK_SPROT' AS src
FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
INNER JOIN id_bridge b ON f.fam_id = b.raw_id
INNER JOIN s2_pw_fams pw ON b.v951_id = pw.fam_id
INNER JOIN act3 a3 ON f.ecs = a3.raw_ecs
LEFT JOIN hub_t h ON f.target = h.target
WHERE h.target IS NULL AND f.bits >= 80.0 AND f.evalue <= 1e-3
UNION ALL
SELECT pw.fam_id, s3.ec3, s.bits::DOUBLE AS bits, s.evalue::DOUBLE AS ev,
       s.target AS hit_id, s.qcov::DOUBLE AS qc, s.tcov::DOUBLE AS tc,
       s.fident::DOUBLE AS fi, 'FOLD3DI_SPROT' AS src
FROM read_parquet('{v5_sprot_pq}') s
INNER JOIN id_bridge b ON s.fam_id = b.raw_id
INNER JOIN s2_pw_fams pw ON b.v951_id = pw.fam_id
INNER JOIN sp3 s3 ON s.target = s3.target
WHERE s.bits >= 80.0 AND s.evalue <= 1e-3
  AND NOT (s3.dom = 'Eukarya' AND s.fident < 0.20 AND s.bits < 250.0)
UNION ALL
SELECT pw.fam_id, d3.ec3, p.bits::DOUBLE AS bits, p.evalue::DOUBLE AS ev,
       bt.v951_id AS hit_id, p.qcov::DOUBLE AS qc, p.tcov::DOUBLE AS tc,
       p.fident::DOUBLE AS fi, 'FOLD3DI_T1PROK' AS src
FROM read_parquet('{v5_t1prok_pq}') p
INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
INNER JOIN s2_pw_fams pw ON bq.v951_id = pw.fam_id
INNER JOIN id_bridge bt ON p.target = bt.raw_id
INNER JOIN t1_ec3 d3 ON bt.v951_id = d3.donor_fam_id
LEFT JOIN ban_all bn ON bt.v951_id = bn.fam_id
LEFT JOIN hub_t h ON p.target = h.target
WHERE bn.fam_id IS NULL AND h.target IS NULL
  AND bt.v951_id != pw.fam_id
  AND p.bits >= 80.0 AND p.evalue <= 1e-3;

CREATE TEMP TABLE agg_ec3 AS
SELECT fam_id, ec3,
       MAX(bits) AS max_bits, SUM(bits) AS sum_bits, COUNT(*)::BIGINT AS n_hits,
       ARG_MAX(
           struct_pack(hit_id := hit_id, ev := ev, fi := fi, qc := qc, tc := tc, src := src),
           struct_pack(b := bits, p := CASE WHEN src = 'FOLDSEEK_SPROT' THEN 3 WHEN src = 'FOLD3DI_SPROT' THEN 2 ELSE 1 END, fi := fi)
       ) AS best
FROM raw_ec3 GROUP BY 1, 2;

CREATE TEMP TABLE prof_ec3_all AS
WITH r AS (
    SELECT fam_id, ec3, max_bits, sum_bits, n_hits, best,
           ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS rn,
           SUM(sum_bits) OVER (PARTITION BY fam_id) AS tot_sum,
           LEAD(max_bits, 1, 0.0) OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS sec_bits
    FROM agg_ec3
)
SELECT fam_id, ec3 AS top_ec3, max_bits AS top_bits,
       ROUND(sum_bits / GREATEST(1e-9, tot_sum), 4) AS ec3_purity,
       ROUND(max_bits - sec_bits, 2) AS ec3_margin,
       best.ev AS fold_evalue, best.hit_id AS fold_hit_id,
       ROUND(best.fi, 4) AS best_fident, ROUND(best.qc, 4) AS top_qcov, ROUND(best.tc, 4) AS top_tcov,
       best.src AS evidence_source, n_hits AS n_hits_top_ec3,
       (max_bits >= {p2_params['chem_min_bits']} AND (sum_bits / GREATEST(1e-9, tot_sum)) >= {p2_params['chem_min_purity']} AND (max_bits - sec_bits) >= {p2_params['chem_min_margin']}) AS passes_ec3_gate
FROM r WHERE rn = 1;

CREATE TEMP TABLE prof_ec3_scored AS
SELECT
    c.*,
    {sc_comb} AS score_b2,
    COALESCE(mf.max_fident_any_nonhub, c.best_fident) AS max_fident_any_nonhub,
    CASE WHEN c.evidence_source = 'FOLD3DI_T1PROK' THEN 'catalog_t1prok' ELSE 'reviewed_sprot' END AS supplier_type
FROM prof_ec3_all c
LEFT JOIN max_fident_all mf ON c.fam_id = mf.fam_id;

-- Strict W4 target universe: S2 T1/T2 + passes EC3 gate + b2 score >= 0.50 + max_fident_any_nonhub < 0.30!
CREATE TEMP TABLE w4_targets AS
SELECT
    pw.fam_id, pw.fam_int, pw.stratum, pw.module_id, pw.pathway_tier, pw.pathway_tier_group,
    pw.n_agreeing_neighbors, pw.pw_n_genera, pw.pw_wvf,
    c.top_ec3 AS struct_ec3,
    split_part(c.top_ec3, '.', 1) AS struct_ec1,
    c.supplier_type AS struct_supplier_type,
    c.evidence_source AS struct_evidence_source,
    c.fold_hit_id AS struct_fold_hit_id,
    c.best_fident AS struct_best_fident,
    c.max_fident_any_nonhub,
    c.top_bits AS struct_top_bits,
    c.ec3_purity AS struct_ec3_purity,
    c.ec3_margin AS struct_ec3_margin,
    c.score_b2 AS struct_score_b2
FROM s2_pw_fams pw
INNER JOIN prof_ec3_scored c ON pw.fam_id = c.fam_id
WHERE c.passes_ec3_gate = true
  AND c.score_b2 >= 0.50
  AND c.max_fident_any_nonhub < 0.30;

COPY (SELECT * FROM w4_targets ORDER BY fam_id)
  TO '{out_targets_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- All non-banned <30%-id 4-digit EC structure hits for W4 targets (for BOTH Arm B ranking AND baseline_struct_ec4_alone!)
CREATE TEMP TABLE raw_ec4_w4 AS
SELECT wt.fam_id, a4.ec4, f.bits::DOUBLE AS bits, f.fident::DOUBLE AS fi, f.target AS hit_id, 'FOLDSEEK_SPROT' AS src
FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
INNER JOIN id_bridge b ON f.fam_id = b.raw_id
INNER JOIN w4_targets wt ON b.v951_id = wt.fam_id
INNER JOIN act4 a4 ON f.ecs = a4.raw_ecs
LEFT JOIN hub_t h ON f.target = h.target
WHERE h.target IS NULL AND f.bits >= 80.0 AND f.evalue <= 1e-3
UNION ALL
SELECT wt.fam_id, s4.ec4, s.bits::DOUBLE AS bits, s.fident::DOUBLE AS fi, s.target AS hit_id, 'FOLD3DI_SPROT' AS src
FROM read_parquet('{v5_sprot_pq}') s
INNER JOIN id_bridge b ON s.fam_id = b.raw_id
INNER JOIN w4_targets wt ON b.v951_id = wt.fam_id
INNER JOIN sp4 s4 ON s.target = s4.target
WHERE s.bits >= 80.0 AND s.evalue <= 1e-3
  AND NOT (s4.dom = 'Eukarya' AND s.fident < 0.20 AND s.bits < 250.0)
UNION ALL
SELECT wt.fam_id, d4.ec4, p.bits::DOUBLE AS bits, p.fident::DOUBLE AS fi, bt.v951_id AS hit_id, 'FOLD3DI_T1PROK' AS src
FROM read_parquet('{v5_t1prok_pq}') p
INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
INNER JOIN w4_targets wt ON bq.v951_id = wt.fam_id
INNER JOIN id_bridge bt ON p.target = bt.raw_id
INNER JOIN t1_ec4 d4 ON bt.v951_id = d4.donor_fam_id
LEFT JOIN ban_all bn ON bt.v951_id = bn.fam_id
LEFT JOIN hub_t h ON p.target = h.target
WHERE bn.fam_id IS NULL AND h.target IS NULL
  AND bt.v951_id != wt.fam_id
  AND p.bits >= 80.0 AND p.evalue <= 1e-3;

COPY (
    SELECT
        fam_id, ec4,
        MAX(bits)::DOUBLE AS max_bits_ec4,
        SUM(bits)::DOUBLE AS sum_bits_ec4,
        COUNT(*)::INTEGER AS n_hits_ec4,
        ARG_MAX(
            struct_pack(hit_id := hit_id, fi := fi, src := src),
            struct_pack(b := bits, p := CASE WHEN src = 'FOLDSEEK_SPROT' THEN 3 WHEN src = 'FOLD3DI_SPROT' THEN 2 ELSE 1 END, fi := fi)
        ) AS best
    FROM raw_ec4_w4
    GROUP BY 1, 2
    ORDER BY fam_id, max_bits_ec4 DESC, ec4 ASC
) TO '{out_ec4_cand_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Rebuilt zero-leak v9.6 fold_only_hi300 EC4 baseline on the EXACT W4 target families!
COPY (
    WITH ec4_in_ec3 AS (
        SELECT
            c.fam_id, c.ec4, c.max_bits_ec4, c.best.hit_id AS ec4_hit_id, c.best.fi AS ec4_fident, c.best.src AS ec4_src,
            wt.struct_top_bits, wt.struct_ec3_purity, wt.struct_best_fident, wt.struct_supplier_type,
            ROW_NUMBER() OVER (PARTITION BY c.fam_id ORDER BY c.max_bits_ec4 DESC, c.ec4 ASC) AS rn
        FROM read_parquet('{out_ec4_cand_pq}') c
        INNER JOIN w4_targets wt ON c.fam_id = wt.fam_id
        WHERE wt.struct_top_bits >= 300.0
          AND wt.struct_ec3_purity >= {p2_params['cx_min_fold_purity']}
          AND starts_with(c.ec4, substr(wt.struct_ec3, 1, length(wt.struct_ec3) - 1))
    )
    SELECT
        fam_id,
        'EC:' || ec4 AS baseline_ec4,
        max_bits_ec4 AS baseline_ec4_bits,
        ec4_hit_id AS baseline_ec4_hit_id,
        ROUND(ec4_fident, 4) AS baseline_ec4_fident,
        ec4_src AS baseline_ec4_src,
        CASE
            WHEN ec4_src != 'FOLD3DI_T1PROK' AND ec4_fident >= 0.15 THEN 'sprot_15_30'
            WHEN ec4_src != 'FOLD3DI_T1PROK' THEN 'sprot_lt15'
            WHEN ec4_fident >= 0.15 THEN 't1prok_15_30'
            ELSE 't1prok_lt15'
        END AS baseline_ec4_tier
    FROM ec4_in_ec3
    WHERE rn = 1
    ORDER BY fam_id
) TO '{out_base_ec4_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Hard zero-leak & <30% assertions!
COPY (
    SELECT 's2_pw_t1t2_total' AS k, COUNT(*)::BIGINT AS v FROM s2_pw_fams
    UNION ALL SELECT 's2_pw_with_ec3_any_fident', COUNT(*)::BIGINT FROM s2_pw_fams pw INNER JOIN prof_ec3_scored c ON pw.fam_id = c.fam_id WHERE c.passes_ec3_gate AND c.score_b2 >= 0.50
    UNION ALL SELECT 'w4_targets_strict_lt30', COUNT(*)::BIGINT FROM w4_targets
    UNION ALL SELECT 'w4_targets_t1', COUNT(*)::BIGINT FROM w4_targets WHERE pathway_tier_group = 'T1'
    UNION ALL SELECT 'w4_targets_t2_nonF', COUNT(*)::BIGINT FROM w4_targets WHERE pathway_tier_group = 'T2_nonF'
    UNION ALL SELECT 'w4_targets_t2_F', COUNT(*)::BIGINT FROM w4_targets WHERE pathway_tier_group = 'T2_F'
    UNION ALL SELECT 'w4_targets_stratum_E', COUNT(*)::BIGINT FROM w4_targets WHERE stratum = 'E'
    UNION ALL SELECT 'w4_targets_stratum_F', COUNT(*)::BIGINT FROM w4_targets WHERE stratum = 'F'
    UNION ALL SELECT 'w4_targets_stratum_G', COUNT(*)::BIGINT FROM w4_targets WHERE stratum = 'G'
    UNION ALL SELECT 'w4_targets_stratum_P', COUNT(*)::BIGINT FROM w4_targets WHERE stratum = 'P'
    UNION ALL SELECT 'w4_targets_with_excluded_hub_ge30', COUNT(*)::BIGINT FROM w4_targets wt INNER JOIN hub_ge30_fams hg ON wt.fam_id = hg.fam_id
    UNION ALL SELECT 'w4_targets_sprot_supplier', COUNT(*)::BIGINT FROM w4_targets WHERE struct_supplier_type = 'reviewed_sprot'
    UNION ALL SELECT 'w4_targets_t1prok_supplier', COUNT(*)::BIGINT FROM w4_targets WHERE struct_supplier_type = 'catalog_t1prok'
    UNION ALL SELECT 'w4_baseline_hi300_ec4_fams', COUNT(*)::BIGINT FROM read_parquet('{out_base_ec4_pq}')
    UNION ALL SELECT 'banned_ec3_supplier_ASSERT0', COUNT(*)::BIGINT FROM raw_ec3 r INNER JOIN ban_all bn ON r.hit_id = bn.fam_id WHERE r.src = 'FOLD3DI_T1PROK'
    UNION ALL SELECT 'banned_ec4_supplier_ASSERT0', COUNT(*)::BIGINT FROM raw_ec4_w4 r INNER JOIN ban_all bn ON r.hit_id = bn.fam_id WHERE r.src = 'FOLD3DI_T1PROK'
    UNION ALL SELECT 'fident_ge30_leak_ASSERT0', COUNT(*)::BIGINT FROM w4_targets WHERE max_fident_any_nonhub >= 0.30 OR struct_best_fident >= 0.30
) TO '{audit_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

        metrics = {r["k"]: int(r["v"]) for r in csv.DictReader(open(audit_tsv), delimiter="\t")}
        for ak in ("banned_ec3_supplier_ASSERT0", "banned_ec4_supplier_ASSERT0", "fident_ge30_leak_ASSERT0"):
            assert metrics[ak] == 0, f"FATAL ASSERTION FAILED: {ak} = {metrics[ak]}"

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "metrics": metrics,
        }
        (P4_WORK / "p4_01_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(f"=== [W4 01 3/3] DONE in {audit['wall_seconds']}s ===", flush=True)
        print(json.dumps(metrics, indent=2), flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
