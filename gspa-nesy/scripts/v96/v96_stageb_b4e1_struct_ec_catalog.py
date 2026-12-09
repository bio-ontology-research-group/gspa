#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4E-1 — Catalog-Scale Layer B Structure EC Tables (Non-Destructive).

Strictly obeys every condition in questions/03-step4-proposals.answer.md item 4:
  - v9.5.1 remains 100% read-only; nothing merged or published; writes strictly to separate Layer B parquets.
  - Combined hard banlist = ALL 115,902 sealed + decoy families across ALL FOUR target lists
    (targets_pilot2, targets_stageB, targets_b3, targets_systems). Banned families are NEVER used as
    catalog-family (t1prok) suppliers or operon anchors (hard == 0 assertions), while their own rows
    are produced by the exact same rule as every other catalog family.
  - Table 1 (b4e1_layerB_chemistry_class_ec3.parquet — CHEMISTRY_CLASS_FOLD, 3-digit EC):
      * Exact frozen Pilot 2 class gate (top_bits >= 140, ec3_purity >= 0.60, ec3_margin >= 20).
      * Exact frozen Step 2 b2_chem_calibrator.json (logreg_continuous) score, fident_bin, supplier_type.
      * Reviewed-protein (sprot: FOLDSEEK_SPROT + FOLD3DI_SPROT) and catalog-family (t1prok: FOLD3DI_T1PROK)
        suppliers reported in SEPARATE columns alongside the combined call.
  - Table 2 (b4e1_layerB_exact_ec4_fold_only.parquet — EXACT_ACTIVITY_FOLD_ONLY, 4-digit EC):
      * Exact frozen Step 1 primary rule fold_only_hi300 (top_bits >= 300, ec3_purity >= 0.55, best_ec4 != NULL).
      * Carries NO probability/score column (asserted on final parquet schema!).
      * Uses explicit tier = '<supplier_identity_group>|nb_<yes/no>' where:
          - supplier_identity_group in {sprot_ge30, sprot_15_30, sprot_lt15, t1prok_ge30, t1prok_15_30, t1prok_lt15}
          - neighbourhood_supported (bool) uses frozen Pilot 2 non-banned operon-module/pathway EC4 support
            (MOD_GE2: votes>=2 & w>=0.25; MOD_TIGHT1: votes==1 & w>=0.35; PW_GE2: votes>=2 & w>=0.30).
      * Separate sprot_* and t1prok_* supplier columns on every row.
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
from collections import defaultdict
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4e1_struct_ec_catalog_v2"
DUCKDB = "/project/k10018/sw/bin/duckdb"

# All 4 target lists (for combined 115,902-family supplier/anchor banlist — ZERO sealed labels ever read!)
P2_TARGETS = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"
SB_TARGETS = ROOT / "gspa-v9.6/eval/stage_b/targets_stageB.tsv"
B3_TARGETS = ROOT / "gspa-v9.6/eval/stage_b/targets_b3.tsv"
SYS_TARGETS = ROOT / "gspa-v9.6/eval/stage_b/targets_systems.tsv"

# Frozen Stage A & Stage B parameters (read-only)
P2_FROZEN_PARAMS = ROOT / "gspa-v9.6/stage_a_predictions/pilot2_struct_neighbor/pilot2_frozen_params.json"
B2_FROZEN_CAL = ROOT / "gspa-v9.6/stage_b_predictions/b2_chem_recal/b2_chem_calibrator.json"
B1_FROZEN_PQ = ROOT / "gspa-v9.6/stage_b_predictions/b1_fold_only_ec4/b1_fold_only_ec4.parquet"
B2_FROZEN_PQ = ROOT / "gspa-v9.6/stage_b_predictions/b2_chem_recal/b2_chem_recal_typed.parquet"

# Public crosswalk, non-banned anchors, references, structure hits, & operon graphs (read-only)
XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
BRIDGE_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
ANCHORS_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_hmm_neighbor_anchors.parquet"

FAM_ACTIVESITE_PQ = ROOT / "atlas-refinement-v2/work/p0/fam_activesite.parquet"
HUB_AUDIT_PQ = ROOT / "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet"
V5_SPROT_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet"
V5_T1PROK_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet"

OPERON_PQ = ROOT / "gspa-v9.3/release/v93_476k_fam_operon_edges_16p7m.parquet"
V80_OPERON_PQ = ROOT / "gspa-v8.0/release/v80_planetary_operon_pairs.parquet"

MOD_IDX_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_kegg_module_ko_index.parquet"
KO_EC = ROOT / "gspa-v9.0/data/dgpp_ref/go_mapping/ko_ec.tsv"
KEGG_LIST_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_list_ko.tsv"
KEGG_MOD_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_link_ko_module.tsv"
KEGG_PW_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_link_ko_pathway.tsv"
SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
EC_BRACKET_RE = re.compile(r"\[EC:([^\]]+)\]")
KO_RE = re.compile(r"K\d{5}")
MOD_RE = re.compile(r"M\d{5}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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
    """Exact DuckDB SQL formula matching b2_chem_recal feature_vec() + predict_logreg()."""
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


def fident_bin_sql(fi: str) -> str:
    return (
        f"CASE WHEN {fi} < 0.12 THEN 'lt12' "
        f"WHEN {fi} < 0.15 THEN '12_15' "
        f"WHEN {fi} < 0.20 THEN '15_20' "
        f"WHEN {fi} < 0.25 THEN '20_25' "
        f"WHEN {fi} < 0.30 THEN '25_30' "
        f"WHEN {fi} < 0.40 THEN '30_40' "
        f"ELSE 'ge40' END"
    )


def build_ref_tsvs(tmp_dir: Path) -> dict[str, Path]:
    """Build exact deduplicated (id -> ec3) and (id -> ec4) reference TSVs matching Steps 1 & 2."""
    t0 = time.time()
    # 1. HUB templates
    hub_tbl = pq.read_table(HUB_AUDIT_PQ, columns=["target", "template_qc_class"])
    hub_targets = {t for t, c in zip(hub_tbl["target"].to_pylist(), hub_tbl["template_qc_class"].to_pylist()) if str(c).startswith("HUB_")}
    p_hub = tmp_dir / "hub_targets.tsv"
    with open(p_hub, "wt") as f:
        f.write("target\n")
        for t in sorted(hub_targets):
            f.write(f"{t}\n")

    # 2. Swiss-Prot EC3 & EC4 (separate deduplicated tables -> exact sum_bits & n_hits parity with Steps 1 & 2!)
    p_sp3 = tmp_dir / "sprot_ec3.tsv"
    p_sp4 = tmp_dir / "sprot_ec4.tsv"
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

    # 3. Distinct ecs strings in fam_activesite.parquet -> exact parse_ec_tokens map
    p_act_raw = tmp_dir / "act_distinct_ecs.tsv"
    subprocess.run([
        DUCKDB, ":memory:", "-c",
        f"COPY (SELECT DISTINCT ecs FROM read_parquet('{FAM_ACTIVESITE_PQ}') WHERE ecs IS NOT NULL AND ecs != '') TO '{p_act_raw}' (HEADER true, DELIMITER '\t');",
    ], check=True)
    p_act3 = tmp_dir / "act_ecs_ec3.tsv"
    p_act4 = tmp_dir / "act_ecs_ec4.tsv"
    with open(p_act_raw) as fin, open(p_act3, "wt") as f3, open(p_act4, "wt") as f4:
        f3.write("raw_ecs\tec3\n")
        f4.write("raw_ecs\tec4\n")
        rdr = csv.DictReader(fin, delimiter="\t")
        for r in rdr:
            raw = r["ecs"]
            e3s, e4s = parse_ec_tokens(raw)
            for e3 in sorted(e3s):
                f3.write(f"{raw}\t{e3}\n")
            for e4 in sorted(e4s):
                f4.write(f"{raw}\t{e4}\n")

    # 4. KO -> EC3 / EC4, Module -> KO / EC4, Pathway -> KO / EC4 (exact Pilot 2 refs)
    ko_to_ec3: dict[str, set[str]] = defaultdict(set)
    ko_to_ec4: dict[str, set[str]] = defaultdict(set)
    with open(KO_EC) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                e3, e4 = parse_ec_tokens(ps[1].replace("ec:", "").strip())
                ko_to_ec3[ko] |= e3
                ko_to_ec4[ko] |= e4
    with open(KEGG_LIST_KO) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                for m in EC_BRACKET_RE.finditer(ps[1]):
                    e3, e4 = parse_ec_tokens(m.group(1))
                    ko_to_ec3[ko] |= e3
                    ko_to_ec4[ko] |= e4

    ko_to_mods: dict[str, set[str]] = defaultdict(set)
    mod_to_ec4: dict[str, set[str]] = defaultdict(set)
    with open(KEGG_MOD_KO) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                md = ps[1].replace("md:", "").strip()
                if KO_RE.match(ko) and MOD_RE.match(md):
                    ko_to_mods[ko].add(md)
                    mod_to_ec4[md] |= ko_to_ec4.get(ko, set())
    midx_tbl = pq.read_table(MOD_IDX_PQ)
    for md, ko in zip(midx_tbl["module_id"].to_pylist(), midx_tbl["ko_id"].to_pylist()):
        if KO_RE.match(ko) and MOD_RE.match(md):
            ko_to_mods[ko].add(md)
            mod_to_ec4[md] |= ko_to_ec4.get(ko, set())

    ko_to_pws: dict[str, set[str]] = defaultdict(set)
    pw_to_kos: dict[str, set[str]] = defaultdict(set)
    with open(KEGG_PW_KO) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                pw = ps[1].replace("path:", "").strip()
                if KO_RE.match(ko) and pw.startswith("map") and not pw.startswith(("map011", "map012")):
                    pw_to_kos[pw].add(ko)
    # Match exact Pilot 2 filter: only specific pathways with 2 <= n_kos <= 80!
    pw_to_ec4: dict[str, set[str]] = defaultdict(set)
    for pw, kos in pw_to_kos.items():
        if 2 <= len(kos) <= 80:
            for ko in kos:
                ko_to_pws[ko].add(pw)
                pw_to_ec4[pw] |= ko_to_ec4.get(ko, set())

    # Expand non-banned v96_hmm_neighbor_anchors.parquet into exact deduplicated donor_ec3, donor_ec4, and nb_ctx TSVs
    # Strictly anti-joining ALL 115,902 banned families across ALL 4 target lists!
    ban_set: set[str] = set()
    for bp in (P2_TARGETS, SB_TARGETS, B3_TARGETS, SYS_TARGETS):
        with open(bp) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("part") in ("sealed", "decoy"):
                    ban_set.add(r["fam_id"])
    assert len(ban_set) == 115902, f"Expected 115,902 banned fams across 4 lists, got {len(ban_set)}"

    p_ban = tmp_dir / "ban_all.tsv"
    with open(p_ban, "wt") as f:
        f.write("fam_id\n")
        for fid in sorted(ban_set):
            f.write(f"{fid}\n")

    anc_tbl = pq.read_table(ANCHORS_PQ, columns=["fam_id", "ko_raw", "ec_raw", "kegg_mod_raw"])
    p_t1_ec3 = tmp_dir / "t1_donor_ec3.tsv"
    p_t1_ec4 = tmp_dir / "t1_donor_ec4.tsv"
    p_nb_ctx = tmp_dir / "nb_anchor_ctx.tsv"
    n_anc_skipped_ban = 0
    n_t1_donors = 0
    n_nb_anchors = 0
    with open(p_t1_ec3, "wt") as f3, open(p_t1_ec4, "wt") as f4, open(p_nb_ctx, "wt") as fc:
        f3.write("donor_fam_id\tec3\n")
        f4.write("donor_fam_id\tec4\n")
        fc.write("nb_fam_id\tctx_type\tctx_id\n")
        for fid, ko_raw, ec_raw, mod_raw in zip(
            anc_tbl["fam_id"].to_pylist(),
            anc_tbl["ko_raw"].to_pylist(),
            anc_tbl["ec_raw"].to_pylist(),
            anc_tbl["kegg_mod_raw"].to_pylist(),
        ):
            if fid in ban_set:
                n_anc_skipped_ban += 1
                continue
            kos = set(KO_RE.findall(ko_raw or ""))
            e3s, e4s = parse_ec_tokens(ec_raw or "")
            for ko in kos:
                e3s |= ko_to_ec3.get(ko, set())
                e4s |= ko_to_ec4.get(ko, set())
            if e3s:
                n_t1_donors += 1
                for e3 in sorted(e3s):
                    f3.write(f"{fid}\t{e3}\n")
                for e4 in sorted(e4s):
                    f4.write(f"{fid}\t{e4}\n")
            mods = set(MOD_RE.findall(mod_raw or ""))
            pws: set[str] = set()
            for ko in kos:
                mods |= ko_to_mods.get(ko, set())
                pws |= ko_to_pws.get(ko, set())
            if mods or pws:
                n_nb_anchors += 1
                for md in sorted(mods):
                    fc.write(f"{fid}\tMOD\t{md}\n")
                for pw in sorted(pws):
                    fc.write(f"{fid}\tPW\t{pw}\n")

    p_ctx_ec4 = tmp_dir / "ctx_to_ec4.tsv"
    with open(p_ctx_ec4, "wt") as f:
        f.write("ctx_type\tctx_id\tec4\n")
        for md, e4s in sorted(mod_to_ec4.items()):
            for e4 in sorted(e4s):
                f.write(f"MOD\t{md}\t{e4}\n")
        for pw, e4s in sorted(pw_to_ec4.items()):
            for e4 in sorted(e4s):
                f.write(f"PW\t{pw}\t{e4}\n")

    print(
        f"[4E-1 refs] Built ref TSVs in {time.time()-t0:.1f}s: ban_all={len(ban_set):,}, "
        f"anchors_skipped_ban={n_anc_skipped_ban:,}, safe_t1_donors={n_t1_donors:,}, safe_nb_anchors={n_nb_anchors:,}",
        flush=True,
    )
    return {
        "ban": p_ban,
        "hub": p_hub,
        "sp3": p_sp3,
        "sp4": p_sp4,
        "act3": p_act3,
        "act4": p_act4,
        "t1_ec3": p_t1_ec3,
        "t1_ec4": p_t1_ec4,
        "nb_ctx": p_nb_ctx,
        "ctx_ec4": p_ctx_ec4,
    }


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = OUT_DIR / f"_tmp_b4e1_{int(time.time())}"
    ddb_tmp = tmp_dir / "ddb"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        p2_params = json.loads(P2_FROZEN_PARAMS.read_text())
        b2_cal = json.loads(B2_FROZEN_CAL.read_text())
        w_b2 = [float(x) for x in b2_cal["fitted_on_all_dev"]["logreg_weights"]]
        assert len(w_b2) == 16 and b2_cal["selected_model"] == "logreg_continuous"

        refs = build_ref_tsvs(tmp_dir)

        out_ec3_pq = OUT_DIR / "b4e1_layerB_chemistry_class_ec3.parquet"
        out_ec4_pq = OUT_DIR / "b4e1_layerB_exact_ec4_fold_only.parquet"
        p_audit_tsv = tmp_dir / "audit_counts.tsv"
        p_tier_tsv = tmp_dir / "ec4_tier_counts.tsv"
        p_fbin_tsv = tmp_dir / "ec3_fbin_counts.tsv"

        sc_comb = b2_score_sql(w_b2, "c.best_fident", "c.top_bits", "c.fold_evalue", "c.ec3_purity", "c.ec3_margin", "c.top_qcov", "c.top_tcov", "c.n_hits_top_ec3", "c.evidence_source")
        sc_sp = b2_score_sql(w_b2, "s.best_fident", "s.top_bits", "s.fold_evalue", "s.ec3_purity", "s.ec3_margin", "s.top_qcov", "s.top_tcov", "s.n_hits_top_ec3", "s.evidence_source")
        sc_t1 = b2_score_sql(w_b2, "t.best_fident", "t.top_bits", "t.fold_evalue", "t.ec3_purity", "t.ec3_margin", "t.top_qcov", "t.top_tcov", "t.n_hits_top_ec3", "'FOLD3DI_T1PROK'")

        sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_csv('{refs['ban']}', delim='\t', header=true);
CREATE TEMP TABLE hub_t AS SELECT target FROM read_csv('{refs['hub']}', delim='\t', header=true);
CREATE TEMP TABLE sp3 AS SELECT target, ec3, dom FROM read_csv('{refs['sp3']}', delim='\t', header=true);
CREATE TEMP TABLE sp4 AS SELECT target, ec4, dom FROM read_csv('{refs['sp4']}', delim='\t', header=true);
CREATE TEMP TABLE act3 AS SELECT raw_ecs, ec3 FROM read_csv('{refs['act3']}', delim='\t', header=true);
CREATE TEMP TABLE act4 AS SELECT raw_ecs, ec4 FROM read_csv('{refs['act4']}', delim='\t', header=true);
CREATE TEMP TABLE t1_ec3 AS SELECT donor_fam_id, ec3 FROM read_csv('{refs['t1_ec3']}', delim='\t', header=true);
CREATE TEMP TABLE t1_ec4 AS SELECT donor_fam_id, ec4 FROM read_csv('{refs['t1_ec4']}', delim='\t', header=true);

CREATE TEMP TABLE xw AS
SELECT fam_id, fam16m_idx, COALESCE(n_genomes_v95, 1)::BIGINT AS n_lineages
FROM read_parquet('{XWALK_PQ}');

CREATE TEMP TABLE id_bridge AS
SELECT fam_id AS raw_id, fam_id AS v951_id FROM xw
UNION
SELECT atlas_fam_id AS raw_id, v951_fam_id AS v951_id FROM read_parquet('{BRIDGE_PQ}');

-- ============================================================================
-- PART 1: EXACT PLANETARY EC3 ACCUMULATION (SEPARATE sprot, t1prok, & combined)
-- ============================================================================
-- 1A. Reviewed-protein (sprot) hits: fam_activesite (FOLDSEEK_SPROT) + v5_sprot (FOLD3DI_SPROT)
CREATE TEMP TABLE raw_ec3_sprot AS
SELECT b.v951_id AS fam_id, a3.ec3, f.bits::DOUBLE AS bits, f.evalue::DOUBLE AS ev,
       f.target AS hit_id, f.qcov::DOUBLE AS qc, f.tcov::DOUBLE AS tc,
       f.fident::DOUBLE AS fi, 'FOLDSEEK_SPROT' AS src
FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
INNER JOIN id_bridge b ON f.fam_id = b.raw_id
INNER JOIN act3 a3 ON f.ecs = a3.raw_ecs
LEFT JOIN hub_t h ON f.target = h.target
WHERE h.target IS NULL AND f.bits >= 80.0 AND f.evalue <= 1e-3
UNION ALL
SELECT b.v951_id AS fam_id, s3.ec3, s.bits::DOUBLE AS bits, s.evalue::DOUBLE AS ev,
       s.target AS hit_id, s.qcov::DOUBLE AS qc, s.tcov::DOUBLE AS tc,
       s.fident::DOUBLE AS fi, 'FOLD3DI_SPROT' AS src
FROM read_parquet('{V5_SPROT_PQ}') s
INNER JOIN id_bridge b ON s.fam_id = b.raw_id
INNER JOIN sp3 s3 ON s.target = s3.target
WHERE s.bits >= 80.0 AND s.evalue <= 1e-3
  AND NOT (s3.dom = 'Eukarya' AND s.fident < 0.20 AND s.bits < 250.0);

-- 1B. Catalog-family (t1prok) hits: STRICTLY non-banned donors & non-self
CREATE TEMP TABLE raw_ec3_t1prok AS
SELECT bq.v951_id AS fam_id, d3.ec3, p.bits::DOUBLE AS bits, p.evalue::DOUBLE AS ev,
       bt.v951_id AS hit_id, p.qcov::DOUBLE AS qc, p.tcov::DOUBLE AS tc,
       p.fident::DOUBLE AS fi, 'FOLD3DI_T1PROK' AS src
FROM read_parquet('{V5_T1PROK_PQ}') p
INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
INNER JOIN id_bridge bt ON p.target = bt.raw_id
INNER JOIN t1_ec3 d3 ON bt.v951_id = d3.donor_fam_id
LEFT JOIN ban_all bn ON bt.v951_id = bn.fam_id
WHERE bn.fam_id IS NULL
  AND bt.v951_id != bq.v951_id
  AND p.bits >= 80.0 AND p.evalue <= 1e-3;

-- Aggregate per (fam_id, ec3) in each pool, then pick top EC3 + purity + margin!
-- Tie-break priority on equal bits matches Steps 1 & 2 insertion order: FOLDSEEK_SPROT (3) > FOLD3DI_SPROT (2) > FOLD3DI_T1PROK (1)
CREATE TEMP TABLE agg_ec3_sprot AS
SELECT fam_id, ec3,
       MAX(bits) AS max_bits, SUM(bits) AS sum_bits, COUNT(*)::BIGINT AS n_hits,
       ARG_MAX(
           struct_pack(hit_id := hit_id, ev := ev, fi := fi, qc := qc, tc := tc, src := src),
           struct_pack(b := bits, p := CASE WHEN src = 'FOLDSEEK_SPROT' THEN 3 ELSE 2 END, fi := fi)
       ) AS best
FROM raw_ec3_sprot GROUP BY 1, 2;

CREATE TEMP TABLE agg_ec3_t1prok AS
SELECT fam_id, ec3,
       MAX(bits) AS max_bits, SUM(bits) AS sum_bits, COUNT(*)::BIGINT AS n_hits,
       ARG_MAX(
           struct_pack(hit_id := hit_id, ev := ev, fi := fi, qc := qc, tc := tc, src := src),
           struct_pack(b := bits, p := 1, fi := fi)
       ) AS best
FROM raw_ec3_t1prok GROUP BY 1, 2;

CREATE TEMP TABLE agg_ec3_comb AS
SELECT fam_id, ec3,
       MAX(max_bits) AS max_bits, SUM(sum_bits) AS sum_bits, SUM(n_hits)::BIGINT AS n_hits,
       ARG_MAX(
           best,
           struct_pack(b := max_bits, p := CASE best.src WHEN 'FOLDSEEK_SPROT' THEN 3 WHEN 'FOLD3DI_SPROT' THEN 2 ELSE 1 END, fi := best.fi)
       ) AS best
FROM (
    SELECT fam_id, ec3, max_bits, sum_bits, n_hits, best FROM agg_ec3_sprot
    UNION ALL
    SELECT fam_id, ec3, max_bits, sum_bits, n_hits, best FROM agg_ec3_t1prok
) u
GROUP BY 1, 2;

CREATE TEMP TABLE prof_ec3_sprot AS
WITH r AS (
    SELECT fam_id, ec3, max_bits, sum_bits, n_hits, best,
           ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS rn,
           SUM(sum_bits) OVER (PARTITION BY fam_id) AS tot_sum,
           LEAD(max_bits, 1, 0.0) OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS sec_bits
    FROM agg_ec3_sprot
)
SELECT fam_id, ec3 AS top_ec3, max_bits AS top_bits,
       ROUND(sum_bits / GREATEST(1e-9, tot_sum), 4) AS ec3_purity,
       ROUND(max_bits - sec_bits, 2) AS ec3_margin,
       best.ev AS fold_evalue, best.hit_id AS fold_hit_id,
       ROUND(best.fi, 4) AS best_fident, ROUND(best.qc, 4) AS top_qcov, ROUND(best.tc, 4) AS top_tcov,
       best.src AS evidence_source, n_hits AS n_hits_top_ec3,
       (max_bits >= {p2_params['chem_min_bits']} AND (sum_bits / GREATEST(1e-9, tot_sum)) >= {p2_params['chem_min_purity']} AND (max_bits - sec_bits) >= {p2_params['chem_min_margin']}) AS passes_gate
FROM r WHERE rn = 1;

CREATE TEMP TABLE prof_ec3_t1prok AS
WITH r AS (
    SELECT fam_id, ec3, max_bits, sum_bits, n_hits, best,
           ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS rn,
           SUM(sum_bits) OVER (PARTITION BY fam_id) AS tot_sum,
           LEAD(max_bits, 1, 0.0) OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS sec_bits
    FROM agg_ec3_t1prok
)
SELECT fam_id, ec3 AS top_ec3, max_bits AS top_bits,
       ROUND(sum_bits / GREATEST(1e-9, tot_sum), 4) AS ec3_purity,
       ROUND(max_bits - sec_bits, 2) AS ec3_margin,
       best.ev AS fold_evalue, best.hit_id AS fold_hit_id,
       ROUND(best.fi, 4) AS best_fident, ROUND(best.qc, 4) AS top_qcov, ROUND(best.tc, 4) AS top_tcov,
       best.src AS evidence_source, n_hits AS n_hits_top_ec3,
       (max_bits >= {p2_params['chem_min_bits']} AND (sum_bits / GREATEST(1e-9, tot_sum)) >= {p2_params['chem_min_purity']} AND (max_bits - sec_bits) >= {p2_params['chem_min_margin']}) AS passes_gate
FROM r WHERE rn = 1;

CREATE TEMP TABLE prof_ec3_comb AS
WITH r AS (
    SELECT fam_id, ec3, max_bits, sum_bits, n_hits, best,
           ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS rn,
           SUM(sum_bits) OVER (PARTITION BY fam_id) AS tot_sum,
           LEAD(max_bits, 1, 0.0) OVER (PARTITION BY fam_id ORDER BY max_bits DESC, sum_bits DESC, ec3 ASC) AS sec_bits
    FROM agg_ec3_comb
)
SELECT fam_id, ec3 AS top_ec3, max_bits AS top_bits,
       ROUND(sum_bits / GREATEST(1e-9, tot_sum), 4) AS ec3_purity,
       ROUND(max_bits - sec_bits, 2) AS ec3_margin,
       best.ev AS fold_evalue, best.hit_id AS fold_hit_id,
       ROUND(best.fi, 4) AS best_fident, ROUND(best.qc, 4) AS top_qcov, ROUND(best.tc, 4) AS top_tcov,
       best.src AS evidence_source, n_hits AS n_hits_top_ec3,
       (max_bits >= {p2_params['chem_min_bits']} AND (sum_bits / GREATEST(1e-9, tot_sum)) >= {p2_params['chem_min_purity']} AND (max_bits - sec_bits) >= {p2_params['chem_min_margin']}) AS passes_gate
FROM r WHERE rn = 1;

-- Write TABLE 1: Layer B Chemistry Class (3-digit EC) with SEPARATE sprot_* and t1prok_* supplier columns!
COPY (
    SELECT
        c.fam_id,
        'CHEMISTRY_CLASS_FOLD' AS assertion_type,
        'EC' AS statement_kind,
        c.top_ec3 AS statement,
        {sc_comb} AS score,
        {fident_bin_sql('c.best_fident')} AS fident_bin,
        CASE WHEN c.evidence_source = 'FOLD3DI_T1PROK' THEN 'catalog_t1prok' ELSE 'reviewed_sprot' END AS supplier_type,
        c.evidence_source,
        c.fold_hit_id,
        c.best_fident,
        c.top_bits,
        c.ec3_purity,
        c.ec3_margin,
        c.top_qcov,
        c.top_tcov,
        c.fold_evalue,
        c.n_hits_top_ec3,
        COALESCE(x.n_lineages, 1)::BIGINT AS n_lineages,
        -- Separate reviewed-protein (Swiss-Prot) supplier columns
        s.top_ec3 AS sprot_ec3,
        CASE WHEN s.fam_id IS NOT NULL THEN {sc_sp} ELSE NULL END AS sprot_score_b2,
        s.best_fident AS sprot_fident,
        CASE WHEN s.fam_id IS NOT NULL THEN {fident_bin_sql('s.best_fident')} ELSE NULL END AS sprot_fident_bin,
        s.top_bits AS sprot_top_bits,
        s.ec3_purity AS sprot_ec3_purity,
        s.ec3_margin AS sprot_ec3_margin,
        s.fold_hit_id AS sprot_hit_id,
        s.evidence_source AS sprot_evidence_source,
        COALESCE(s.passes_gate, false) AS sprot_passes_gate,
        -- Separate catalog-family (non-banned t1prok) supplier columns
        t.top_ec3 AS t1prok_ec3,
        CASE WHEN t.fam_id IS NOT NULL THEN {sc_t1} ELSE NULL END AS t1prok_score_b2,
        t.best_fident AS t1prok_fident,
        CASE WHEN t.fam_id IS NOT NULL THEN {fident_bin_sql('t.best_fident')} ELSE NULL END AS t1prok_fident_bin,
        t.top_bits AS t1prok_top_bits,
        t.ec3_purity AS t1prok_ec3_purity,
        t.ec3_margin AS t1prok_ec3_margin,
        t.fold_hit_id AS t1prok_hit_id,
        COALESCE(t.passes_gate, false) AS t1prok_passes_gate
    FROM prof_ec3_comb c
    LEFT JOIN xw x ON c.fam_id = x.fam_id
    LEFT JOIN prof_ec3_sprot s ON c.fam_id = s.fam_id
    LEFT JOIN prof_ec3_t1prok t ON c.fam_id = t.fam_id
    WHERE c.passes_gate = true
    ORDER BY c.fam_id
) TO '{out_ec3_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Free EC3 raw tables before EC4 + operon pass
DROP TABLE raw_ec3_sprot;
DROP TABLE raw_ec3_t1prok;
DROP TABLE agg_ec3_sprot;
DROP TABLE agg_ec3_t1prok;
DROP TABLE agg_ec3_comb;

-- ============================================================================
-- PART 2: EXACT PLANETARY EC4 FOLD-ONLY (fold_only_hi300, NO PROBABILITY!)
-- ============================================================================
-- Eligible families for Step 1 primary rule fold_only_hi300: top_bits >= 300.0 & ec3_purity >= 0.55
CREATE TEMP TABLE hi300_fams AS
SELECT fam_id, top_ec3, top_bits, ec3_purity, ec3_margin
FROM prof_ec3_comb
WHERE top_bits >= 300.0 AND ec3_purity >= {p2_params['cx_min_fold_purity']};

-- EC4 hits ONLY for hi300_fams (fast, tiny!)
CREATE TEMP TABLE raw_ec4_sprot AS
SELECT h3.fam_id, a4.ec4, f.bits::DOUBLE AS bits, f.evalue::DOUBLE AS ev,
       f.target AS hit_id, f.qcov::DOUBLE AS qc, f.tcov::DOUBLE AS tc,
       f.fident::DOUBLE AS fi, 'FOLDSEEK_SPROT' AS src
FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
INNER JOIN id_bridge b ON f.fam_id = b.raw_id
INNER JOIN hi300_fams h3 ON b.v951_id = h3.fam_id
INNER JOIN act4 a4 ON f.ecs = a4.raw_ecs
LEFT JOIN hub_t hb ON f.target = hb.target
WHERE hb.target IS NULL AND f.bits >= 80.0 AND f.evalue <= 1e-3
  AND starts_with(a4.ec4, substr(h3.top_ec3, 1, length(h3.top_ec3) - 1))
UNION ALL
SELECT h3.fam_id, s4.ec4, s.bits::DOUBLE AS bits, s.evalue::DOUBLE AS ev,
       s.target AS hit_id, s.qcov::DOUBLE AS qc, s.tcov::DOUBLE AS tc,
       s.fident::DOUBLE AS fi, 'FOLD3DI_SPROT' AS src
FROM read_parquet('{V5_SPROT_PQ}') s
INNER JOIN id_bridge b ON s.fam_id = b.raw_id
INNER JOIN hi300_fams h3 ON b.v951_id = h3.fam_id
INNER JOIN sp4 s4 ON s.target = s4.target
WHERE s.bits >= 80.0 AND s.evalue <= 1e-3
  AND NOT (s4.dom = 'Eukarya' AND s.fident < 0.20 AND s.bits < 250.0)
  AND starts_with(s4.ec4, substr(h3.top_ec3, 1, length(h3.top_ec3) - 1));

CREATE TEMP TABLE raw_ec4_t1prok AS
SELECT h3.fam_id, d4.ec4, p.bits::DOUBLE AS bits, p.evalue::DOUBLE AS ev,
       bt.v951_id AS hit_id, p.qcov::DOUBLE AS qc, p.tcov::DOUBLE AS tc,
       p.fident::DOUBLE AS fi, 'FOLD3DI_T1PROK' AS src
FROM read_parquet('{V5_T1PROK_PQ}') p
INNER JOIN id_bridge bq ON p.fam_id = bq.raw_id
INNER JOIN hi300_fams h3 ON bq.v951_id = h3.fam_id
INNER JOIN id_bridge bt ON p.target = bt.raw_id
INNER JOIN t1_ec4 d4 ON bt.v951_id = d4.donor_fam_id
LEFT JOIN ban_all bn ON bt.v951_id = bn.fam_id
WHERE bn.fam_id IS NULL
  AND bt.v951_id != bq.v951_id
  AND p.bits >= 80.0 AND p.evalue <= 1e-3
  AND starts_with(d4.ec4, substr(h3.top_ec3, 1, length(h3.top_ec3) - 1));

CREATE TEMP TABLE top_ec4_sprot AS
WITH a AS (
    SELECT fam_id, ec4, MAX(bits) AS max_bits, SUM(bits) AS sum_bits,
           ARG_MAX(
               struct_pack(hit_id := hit_id, ev := ev, fi := fi, qc := qc, tc := tc, src := src),
               struct_pack(b := bits, p := CASE WHEN src = 'FOLDSEEK_SPROT' THEN 3 ELSE 2 END, fi := fi)
           ) AS best
    FROM raw_ec4_sprot GROUP BY 1, 2
),
r AS (
    SELECT *, ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY max_bits DESC, ec4 ASC) AS rn
    FROM a
)
SELECT fam_id, ec4 AS sprot_ec4, max_bits AS sprot_ec4_bits,
       best.hit_id AS sprot_hit_id, ROUND(best.fi, 4) AS sprot_fident, best.src AS sprot_evidence_source
FROM r WHERE rn = 1;

CREATE TEMP TABLE top_ec4_t1prok AS
WITH a AS (
    SELECT fam_id, ec4, MAX(bits) AS max_bits, SUM(bits) AS sum_bits,
           ARG_MAX(
               struct_pack(hit_id := hit_id, ev := ev, fi := fi, qc := qc, tc := tc, src := src),
               struct_pack(b := bits, p := 1, fi := fi)
           ) AS best
    FROM raw_ec4_t1prok GROUP BY 1, 2
),
r AS (
    SELECT *, ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY max_bits DESC, ec4 ASC) AS rn
    FROM a
)
SELECT fam_id, ec4 AS t1prok_ec4, max_bits AS t1prok_ec4_bits,
       best.hit_id AS t1prok_hit_id, ROUND(best.fi, 4) AS t1prok_fident
FROM r WHERE rn = 1;

CREATE TEMP TABLE top_ec4_comb AS
WITH a AS (
    SELECT fam_id, ec4, MAX(bits) AS max_bits, SUM(bits) AS sum_bits,
           ARG_MAX(
               struct_pack(hit_id := hit_id, ev := ev, fi := fi, qc := qc, tc := tc, src := src),
               struct_pack(b := bits, p := CASE src WHEN 'FOLDSEEK_SPROT' THEN 3 WHEN 'FOLD3DI_SPROT' THEN 2 ELSE 1 END, fi := fi)
           ) AS best
    FROM (
        SELECT * FROM raw_ec4_sprot
        UNION ALL
        SELECT * FROM raw_ec4_t1prok
    ) u
    GROUP BY 1, 2
),
r AS (
    SELECT fam_id, ec4, max_bits, sum_bits, best,
           ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY max_bits DESC, ec4 ASC) AS rn,
           SUM(sum_bits) OVER (PARTITION BY fam_id) AS tot_e4_sum,
           LEAD(max_bits, 1, 0.0) OVER (PARTITION BY fam_id ORDER BY max_bits DESC, ec4 ASC) AS sec_bits
    FROM a
)
SELECT r.fam_id, r.ec4 AS best_ec4, r.max_bits AS best_ec4_bits,
       ROUND(r.max_bits - r.sec_bits, 2) AS ec4_margin,
       ROUND(r.sum_bits / GREATEST(1e-9, r.tot_e4_sum), 4) AS ec4_purity_in_ec3,
       r.best.hit_id AS fold_hit_id, r.best.ev AS fold_evalue,
       ROUND(r.best.fi, 4) AS best_fident, ROUND(r.best.qc, 4) AS top_qcov, ROUND(r.best.tc, 4) AS top_tcov,
       r.best.src AS evidence_source,
       h3.top_ec3, h3.top_bits, h3.ec3_purity, h3.ec3_margin
FROM r
INNER JOIN hi300_fams h3 ON r.fam_id = h3.fam_id
WHERE r.rn = 1;

DROP TABLE raw_ec4_sprot;
DROP TABLE raw_ec4_t1prok;

-- ============================================================================
-- PART 3: NEIGHBOURHOOD SUPPORT FOR EC4 TIERS (STRICTLY NON-BANNED ANCHORS!)
-- ============================================================================
CREATE TEMP TABLE nb_anchor_ctx AS SELECT nb_fam_id, ctx_type, ctx_id FROM read_csv('{refs['nb_ctx']}', delim='\t', header=true);
CREATE TEMP TABLE ctx_ec4 AS SELECT ctx_type, ctx_id, ec4 FROM read_csv('{refs['ctx_ec4']}', delim='\t', header=true);

CREATE TEMP TABLE ec4_fams_xw AS
SELECT c.fam_id, c.best_ec4, x.fam16m_idx, COALESCE(x.n_lineages, 1)::BIGINT AS n_lineages
FROM top_ec4_comb c
LEFT JOIN xw x ON c.fam_id = x.fam_id;

CREATE TEMP TABLE idx_to_fam AS
SELECT fam16m_idx, fam_id FROM xw WHERE fam16m_idx IS NOT NULL;

CREATE TEMP TABLE sym_op_ec4 AS
SELECT tg_fam_id, nb_fam_id, MAX(weight) AS weight
FROM (
    SELECT e4.fam_id AS tg_fam_id, nf.fam_id AS nb_fam_id, op.weight::DOUBLE AS weight
    FROM read_parquet('{OPERON_PQ}') op
    INNER JOIN ec4_fams_xw e4 ON op.tg_fam16m = e4.fam16m_idx
    INNER JOIN idx_to_fam nf ON op.nb_fam16m = nf.fam16m_idx
    UNION ALL
    SELECT e4.fam_id AS tg_fam_id, nf.fam_id AS nb_fam_id, op.weight::DOUBLE AS weight
    FROM read_parquet('{OPERON_PQ}') op
    INNER JOIN ec4_fams_xw e4 ON op.nb_fam16m = e4.fam16m_idx
    INNER JOIN idx_to_fam nf ON op.tg_fam16m = nf.fam16m_idx
    UNION ALL
    SELECT e4.fam_id AS tg_fam_id, p.fam_b AS nb_fam_id,
           LEAST(0.75, GREATEST(0.15, p.jaccard * 1.5 + 0.08 * ln(1.0 + p.n_clades)))::DOUBLE AS weight
    FROM read_parquet('{V80_OPERON_PQ}') p
    INNER JOIN ec4_fams_xw e4 ON p.fam_a = e4.fam_id
    WHERE p.n_clades >= 2
    UNION ALL
    SELECT e4.fam_id AS tg_fam_id, p.fam_a AS nb_fam_id,
           LEAST(0.75, GREATEST(0.15, p.jaccard * 1.5 + 0.08 * ln(1.0 + p.n_clades)))::DOUBLE AS weight
    FROM read_parquet('{V80_OPERON_PQ}') p
    INNER JOIN ec4_fams_xw e4 ON p.fam_b = e4.fam_id
    WHERE p.n_clades >= 2
) raw_e
WHERE nb_fam_id != tg_fam_id
GROUP BY 1, 2;

-- Join ONLY to non-banned nb_anchor_ctx (anti-joined against ban_all again for double safety!)
CREATE TEMP TABLE safe_op_ctx_votes AS
SELECT e.tg_fam_id AS fam_id, a.ctx_type, a.ctx_id,
       COUNT(DISTINCT e.nb_fam_id)::BIGINT AS n_votes,
       SUM(e.weight)::DOUBLE AS sum_w
FROM sym_op_ec4 e
INNER JOIN nb_anchor_ctx a ON e.nb_fam_id = a.nb_fam_id
LEFT JOIN ban_all bn ON e.nb_fam_id = bn.fam_id
WHERE bn.fam_id IS NULL
GROUP BY 1, 2, 3;

-- Exact frozen Pilot 2 context gates matching target's best_ec4!
CREATE TEMP TABLE nb_supported_ec4 AS
WITH matched AS (
    SELECT v.fam_id, v.ctx_type, v.ctx_id, v.n_votes, ROUND(v.sum_w, 4) AS sum_w,
           CASE
               WHEN v.ctx_type = 'MOD' AND v.n_votes >= {p2_params['cx_min_nb_votes']} AND v.sum_w >= {p2_params['cx_min_nb_weight']} THEN 3
               WHEN v.ctx_type = 'MOD' AND v.n_votes = 1 AND v.sum_w >= {p2_params['cx_tight1_min_weight']} THEN 2
               WHEN v.ctx_type = 'PW' AND v.n_votes >= {p2_params['cx_pw_min_nb_votes']} AND v.sum_w >= {p2_params['cx_pw_min_weight']} THEN 1
               ELSE 0
           END AS ch_rank
    FROM safe_op_ctx_votes v
    INNER JOIN ec4_fams_xw e4 ON v.fam_id = e4.fam_id
    INNER JOIN ctx_ec4 ce ON v.ctx_type = ce.ctx_type AND v.ctx_id = ce.ctx_id AND e4.best_ec4 = ce.ec4
),
ranked AS (
    SELECT *, ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY ch_rank DESC, n_votes DESC, sum_w DESC, ctx_id ASC) AS rn
    FROM matched WHERE ch_rank > 0
)
SELECT fam_id, ctx_id AS supporting_context_id,
       CASE ch_rank WHEN 3 THEN 'MOD_GE2' WHEN 2 THEN 'MOD_TIGHT1' ELSE 'PW_GE2' END AS support_channel,
       n_votes AS n_neighbour_votes, sum_w AS neighbour_weight
FROM ranked WHERE rn = 1;

-- Write TABLE 2: Layer B Exact 4-Digit EC Fold-Only (NO PROBABILITY/SCORE COLUMN! TIER ONLY!)
COPY (
    WITH base AS (
        SELECT
            c.fam_id,
            'EXACT_ACTIVITY_FOLD_ONLY' AS assertion_type,
            'EC' AS statement_kind,
            c.best_ec4 AS statement,
            CASE WHEN c.evidence_source = 'FOLD3DI_T1PROK' THEN 'catalog_t1prok' ELSE 'reviewed_sprot' END AS supplier_type,
            CASE
                WHEN c.evidence_source = 'FOLD3DI_T1PROK' AND c.best_fident >= 0.30 THEN 't1prok_ge30'
                WHEN c.evidence_source = 'FOLD3DI_T1PROK' AND c.best_fident >= 0.15 THEN 't1prok_15_30'
                WHEN c.evidence_source = 'FOLD3DI_T1PROK' THEN 't1prok_lt15'
                WHEN c.best_fident >= 0.30 THEN 'sprot_ge30'
                WHEN c.best_fident >= 0.15 THEN 'sprot_15_30'
                ELSE 'sprot_lt15'
            END AS supplier_identity_group,
            (ns.fam_id IS NOT NULL) AS neighbourhood_supported,
            ns.supporting_context_id,
            ns.support_channel,
            COALESCE(ns.n_neighbour_votes, 0)::BIGINT AS n_neighbour_votes,
            c.evidence_source,
            c.fold_hit_id,
            c.best_fident,
            {fident_bin_sql('c.best_fident')} AS fident_bin,
            c.top_bits,
            c.ec3_purity,
            c.ec3_margin,
            c.best_ec4_bits,
            c.ec4_margin,
            c.ec4_purity_in_ec3,
            c.top_qcov,
            c.top_tcov,
            c.fold_evalue,
            'fold_only_hi300' AS rule_gate,
            COALESCE(x.n_lineages, 1)::BIGINT AS n_lineages,
            -- Separate reviewed-protein (Swiss-Prot) supplier columns
            sp.sprot_ec4,
            sp.sprot_ec4_bits,
            sp.sprot_hit_id,
            sp.sprot_fident,
            sp.sprot_evidence_source,
            -- Separate catalog-family (non-banned t1prok) supplier columns
            t1.t1prok_ec4,
            t1.t1prok_ec4_bits,
            t1.t1prok_hit_id,
            t1.t1prok_fident
        FROM top_ec4_comb c
        LEFT JOIN xw x ON c.fam_id = x.fam_id
        LEFT JOIN nb_supported_ec4 ns ON c.fam_id = ns.fam_id
        LEFT JOIN top_ec4_sprot sp ON c.fam_id = sp.fam_id
        LEFT JOIN top_ec4_t1prok t1 ON c.fam_id = t1.fam_id
    )
    SELECT
        fam_id, assertion_type, statement_kind, statement,
        supplier_identity_group || '|' || CASE WHEN neighbourhood_supported THEN 'nb_yes' ELSE 'nb_no' END AS tier,
        supplier_identity_group, neighbourhood_supported,
        supporting_context_id, support_channel, n_neighbour_votes,
        supplier_type, evidence_source, fold_hit_id, best_fident, fident_bin,
        top_bits, ec3_purity, ec3_margin, best_ec4_bits, ec4_margin, ec4_purity_in_ec3,
        top_qcov, top_tcov, fold_evalue, rule_gate, n_lineages,
        sprot_ec4, sprot_ec4_bits, sprot_hit_id, sprot_fident, sprot_evidence_source,
        t1prok_ec4, t1prok_ec4_bits, t1prok_hit_id, t1prok_fident
    FROM base
    ORDER BY fam_id
) TO '{out_ec4_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- ============================================================================
-- PART 4: HARD BLINDNESS & PARITY AUDIT (ZERO SEALED LABELS READ!)
-- ============================================================================
CREATE TEMP TABLE p2_t AS SELECT fam_id, part FROM read_csv('{P2_TARGETS}', delim='\t', header=true);
CREATE TEMP TABLE sb_t AS SELECT fam_id, part FROM read_csv('{SB_TARGETS}', delim='\t', header=true);

COPY (
    SELECT 'n_ban_all' AS k, COUNT(*)::BIGINT AS v FROM ban_all
    UNION ALL
    SELECT 'n_ec3_rows', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}')
    UNION ALL
    SELECT 'n_ec3_unique_fams', COUNT(DISTINCT fam_id)::BIGINT FROM read_parquet('{out_ec3_pq}')
    UNION ALL
    SELECT 'n_ec3_sprot_supplier', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') WHERE supplier_type = 'reviewed_sprot'
    UNION ALL
    SELECT 'n_ec3_t1prok_supplier', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') WHERE supplier_type = 'catalog_t1prok'
    UNION ALL
    SELECT 'n_ec3_both_suppliers_present', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') WHERE sprot_ec3 IS NOT NULL AND t1prok_ec3 IS NOT NULL
    UNION ALL
    SELECT 'n_ec3_both_suppliers_agree', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') WHERE sprot_ec3 IS NOT NULL AND t1prok_ec3 IS NOT NULL AND sprot_ec3 = t1prok_ec3
    UNION ALL
    SELECT 'n_ec3_t1_ban_leaks', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') e INNER JOIN ban_all b ON e.t1prok_hit_id = b.fam_id
    UNION ALL
    SELECT 'n_ec3_fold_hit_ban_leaks', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') e INNER JOIN ban_all b ON e.fold_hit_id = b.fam_id WHERE e.supplier_type = 'catalog_t1prok'
    UNION ALL
    SELECT 'n_ec3_self_hits', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') WHERE fam_id = fold_hit_id OR fam_id = t1prok_hit_id
    UNION ALL
    SELECT 'n_ec4_rows', COUNT(*)::BIGINT FROM read_parquet('{out_ec4_pq}')
    UNION ALL
    SELECT 'n_ec4_unique_fams', COUNT(DISTINCT fam_id)::BIGINT FROM read_parquet('{out_ec4_pq}')
    UNION ALL
    SELECT 'n_ec4_nb_supported', COUNT(*)::BIGINT FROM read_parquet('{out_ec4_pq}') WHERE neighbourhood_supported = true
    UNION ALL
    SELECT 'n_ec4_t1_ban_leaks', COUNT(*)::BIGINT FROM read_parquet('{out_ec4_pq}') e INNER JOIN ban_all b ON e.t1prok_hit_id = b.fam_id
    UNION ALL
    SELECT 'n_ec4_fold_hit_ban_leaks', COUNT(*)::BIGINT FROM read_parquet('{out_ec4_pq}') e INNER JOIN ban_all b ON e.fold_hit_id = b.fam_id WHERE e.supplier_type = 'catalog_t1prok'
    UNION ALL
    SELECT 'n_ec4_self_hits', COUNT(*)::BIGINT FROM read_parquet('{out_ec4_pq}') WHERE fam_id = fold_hit_id OR fam_id = t1prok_hit_id
    UNION ALL
    SELECT 'n_nb_anchor_ban_leaks', COUNT(*)::BIGINT FROM nb_anchor_ctx a INNER JOIN ban_all b ON a.nb_fam_id = b.fam_id
    UNION ALL
    -- Parity checks against our own frozen Step 2 (targets_stageB) and Step 1 (targets_pilot2) — NO sealed labels read!
    SELECT 'parity_sb_sealed_ec3_in_4e1', COUNT(*)::BIGINT FROM read_parquet('{out_ec3_pq}') e INNER JOIN sb_t s ON e.fam_id = s.fam_id WHERE s.part = 'sealed'
    UNION ALL
    SELECT 'parity_sb_sealed_ec3_in_b2', COUNT(*)::BIGINT FROM read_parquet('{B2_FROZEN_PQ}') b INNER JOIN sb_t s ON b.fam_id = s.fam_id WHERE b.arm = 'real' AND s.part = 'sealed'
    UNION ALL
    SELECT 'parity_sb_sealed_ec3_exact_stmt_match', COUNT(*)::BIGINT
    FROM read_parquet('{out_ec3_pq}') e
    INNER JOIN read_parquet('{B2_FROZEN_PQ}') b ON e.fam_id = b.fam_id AND b.arm = 'real'
    INNER JOIN sb_t s ON e.fam_id = s.fam_id AND s.part = 'sealed'
    WHERE e.statement = b.statement
    UNION ALL
    SELECT 'parity_sb_sealed_ec3_score_diff_gt_001', COUNT(*)::BIGINT
    FROM read_parquet('{out_ec3_pq}') e
    INNER JOIN read_parquet('{B2_FROZEN_PQ}') b ON e.fam_id = b.fam_id AND b.arm = 'real'
    INNER JOIN sb_t s ON e.fam_id = s.fam_id AND s.part = 'sealed'
    WHERE e.statement = b.statement AND ABS(e.score - b.score) > 0.001
    UNION ALL
    SELECT 'parity_sb_sealed_ec3_score_diff_gt_01', COUNT(*)::BIGINT
    FROM read_parquet('{out_ec3_pq}') e
    INNER JOIN read_parquet('{B2_FROZEN_PQ}') b ON e.fam_id = b.fam_id AND b.arm = 'real'
    INNER JOIN sb_t s ON e.fam_id = s.fam_id AND s.part = 'sealed'
    WHERE e.statement = b.statement AND ABS(e.score - b.score) > 0.01
    UNION ALL
    SELECT 'parity_p2_sealed_ec4_in_4e1', COUNT(*)::BIGINT FROM read_parquet('{out_ec4_pq}') e INNER JOIN p2_t p ON e.fam_id = p.fam_id WHERE p.part = 'sealed'
    UNION ALL
    SELECT 'parity_p2_sealed_ec4_in_b1', COUNT(*)::BIGINT FROM read_parquet('{B1_FROZEN_PQ}') b INNER JOIN p2_t p ON b.fam_id = p.fam_id WHERE b.arm = 'real' AND b.rule_gate = 'fold_only_hi300' AND p.part = 'sealed'
    UNION ALL
    SELECT 'parity_p2_sealed_ec4_exact_stmt_match', COUNT(*)::BIGINT
    FROM read_parquet('{out_ec4_pq}') e
    INNER JOIN read_parquet('{B1_FROZEN_PQ}') b ON e.fam_id = b.fam_id AND b.arm = 'real' AND b.rule_gate = 'fold_only_hi300'
    INNER JOIN p2_t p ON e.fam_id = p.fam_id AND p.part = 'sealed'
    WHERE e.statement = b.statement
) TO '{p_audit_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT supplier_type, fident_bin, COUNT(*)::BIGINT AS n, ROUND(AVG(score), 4) AS mean_score
    FROM read_parquet('{out_ec3_pq}')
    GROUP BY 1, 2 ORDER BY 1, 2
) TO '{p_fbin_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT tier, COUNT(*)::BIGINT AS n
    FROM read_parquet('{out_ec4_pq}')
    GROUP BY 1 ORDER BY 1
) TO '{p_tier_tsv}' (HEADER true, DELIMITER '\t');
"""
        sp = tmp_dir / "b4e1_build.sql"
        sp.write_text(sql)
        print("[4E-1 DuckDB] Running planetary structure EC3 + EC4 + operon-support build...", flush=True)
        t1 = time.time()
        with open(sp, "rb") as fin:
            subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)
        print(f"[4E-1 DuckDB] Finished in {time.time()-t1:.1f}s", flush=True)

        # Verify schemas & hard assertions!
        ec3_schema = pq.read_schema(out_ec3_pq)
        ec4_schema = pq.read_schema(out_ec4_pq)
        ec4_cols = [f.name for f in ec4_schema]
        assert not any("score" in c.lower() or "prob" in c.lower() for c in ec4_cols), f"EC4 table MUST NOT carry probability/score column: {ec4_cols}"

        counts = {}
        with open(p_audit_tsv) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                counts[r["k"]] = int(r["v"])
        for leak_k in ("n_ec3_t1_ban_leaks", "n_ec3_fold_hit_ban_leaks", "n_ec3_self_hits", "n_ec4_t1_ban_leaks", "n_ec4_fold_hit_ban_leaks", "n_ec4_self_hits", "n_nb_anchor_ban_leaks"):
            assert counts[leak_k] == 0, f"BLINDNESS/SELF VIOLATION {leak_k}: {counts}"

        fbin_rows = list(csv.DictReader(open(p_fbin_tsv), delimiter="\t"))
        tier_rows = list(csv.DictReader(open(p_tier_tsv), delimiter="\t"))

        audit = {
            "step": "stage_b_step4e1_layerB_struct_ec_catalog",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "non_destructive": True,
            "v951_untouched": True,
            "ec4_has_probability_column": False,
            "counts_and_safety_and_parity": counts,
            "ec3_by_supplier_and_fident_bin": fbin_rows,
            "ec4_by_tier": tier_rows,
            "schemas": {
                out_ec3_pq.name: [{"name": f.name, "type": str(f.type)} for f in ec3_schema],
                out_ec4_pq.name: [{"name": f.name, "type": str(f.type)} for f in ec4_schema],
            },
            "outputs": {
                p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
                for p in (out_ec3_pq, out_ec4_pq)
            },
        }
        (OUT_DIR / "b4e1_struct_ec_catalog_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
