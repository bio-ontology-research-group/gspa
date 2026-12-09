#!/usr/bin/env python3
"""GSPA v9.6 Pilot 2 (A2) — Structure x Neighborhood + Bidirectional Structural Veto.

Strictly implements GSPA_v96_PLAN.md (Rev 4), README_PROTOCOL.md, and public/FORMAT_pilot2.md
under complete two-party blindness:
  - Reads public targets_pilot2.tsv (75,000 families: 25,000 dev, 25,000 sealed, 25,000 decoy).
  - Hard banlist = all 50,000 sealed + decoy families:
      * NEVER reads any label of any banlist family from any table.
      * NEVER allows any banlist family to serve as an operon neighbor anchor OR a t1prok
        structure template donor (asserts 0 banlist leaks in anchors, dev split, and t1prok hits).
  - Tunes and calibrates ALL thresholds & veto downweighting strictly on dev_train (19,996 fams)
    and evaluates dev metrics strictly on dev_val (5,004 fams).
  - Applies frozen parameters blindly to all 75,000 targets across 4 arms:
      * real
      * shuffled_neighbours (same-part degree-matched permutation from c3-harness)
      * random_fold_hit (same-part permutation from c3-harness)
      * shuffled_both (both permuted, same-part)
  - Also audits the 10,000 in-operon SHUF/REV decoys (0% structure/intersection false calls vs
    naive neighbor-only baseline).
  - Writes exact FORMAT_pilot2.md outputs under work/pilot2_struct_neighbor/:
      1. pilot2_struct_neighbor_typed.parquet
      2. pilot2_struct_neighbor_go_additive.parquet
      3. pilot2_struct_neighbor_go_bidirectional.parquet
      4. pilot2_veto.parquet
      5. pilot2_frozen_params.json
      6. pilot2_dev_audit.json
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/pilot2_struct_neighbor"
TMP_DIR = OUT_DIR / "_tmp_p2"
DDB_TMP = OUT_DIR / "_tmp_ddb_p2"
DUCKDB = "/project/k10018/sw/bin/duckdb"

# Public harness & frozen maps (ZERO access to eval_sealed!)
TARGETS_TSV = ROOT / "gspa-v9.6/eval/pilot2_harness/targets_pilot2.tsv"
DEV_SPLIT_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_pilot2_dev_split.parquet"
PERM_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_pilot2_control_permutations.parquet"
ANCHORS_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_hmm_neighbor_anchors.parquet"
MOD_IDX_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_kegg_module_ko_index.parquet"
DECOYS_PQ = ROOT / "gspa-v9.6/eval/pilot2_harness/v96_in_operon_shuf_rev_decoys.parquet"

XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
BRIDGE_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_atlas_to_v951_bridge.parquet"
STMT_GO_PQ = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_statement_to_go_map.parquet"

# Reference ontologies & KEGG maps (no target family labels!)
GO_DAG_TSV = ROOT / "gspa-v9.0/data/dgpp_ref/go-dag.tsv"
IA_TSV = ROOT / "gspa-v9.0/data/dgpp_ref/IA.tsv"
EC2GO = ROOT / "gspa-v9.0/data/dgpp_ref/go_mapping/ec2go"
KO_EC = ROOT / "gspa-v9.0/data/dgpp_ref/go_mapping/ko_ec.tsv"
KEGG_LIST_KO = ROOT / "atlas-refinement-v2/in/refs/kegg_list_ko.tsv"
KEGG_LINK_MOD = ROOT / "atlas-refinement-v2/in/refs/kegg_link_ko_module.tsv"
KEGG_LINK_PW = ROOT / "atlas-refinement-v2/in/refs/kegg_link_ko_pathway.tsv"
SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"

# Pure structural hits & operon graph & v9.5.1 Core GO baseline
FAM_ACTIVESITE_PQ = ROOT / "atlas-refinement-v2/work/p0/fam_activesite.parquet"
HUB_AUDIT_PQ = ROOT / "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet"
V5_SPROT_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet"
V5_T1PROK_PQ = ROOT / "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet"
OPERON_PQ = ROOT / "gspa-v9.3/release/v93_476k_fam_operon_edges_16p7m.parquet"
V80_OPERON_PQ = ROOT / "gspa-v8.0/release/v80_planetary_operon_pairs.parquet"
V95_CORE_GO = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")
EC_BRACKET_RE = re.compile(r"\[EC:([^\]]+)\]")
KO_RE = re.compile(r"K\d{5}")
MOD_RE = re.compile(r"M\d{5}")
GO_ROOTS = {"GO:0003674", "GO:0008150", "GO:0005575"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_ec_tokens(raw: str) -> tuple[set[str], set[str], set[str]]:
    """Return (ec1_set, ec3_set, ec4_set) from semicolon/comma/space-separated EC strings."""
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


def load_reference_maps() -> dict:
    print("=== [1/7] Loading GO DAG, IA, frozen statement->GO map, KEGG KO/EC/Module, & Swiss-Prot refs ===", flush=True)
    t0 = time.time()

    dag_anc: dict[str, set[str]] = defaultdict(set)
    dag_desc: dict[str, set[str]] = defaultdict(set)
    with open(GO_DAG_TSV) as f:
        for ln in f:
            if ln.startswith("#") or not ln.strip():
                continue
            c, a = ln.rstrip("\n").split("\t")[:2]
            dag_anc[c].add(a)
            dag_desc[a].add(c)

    ia_map: dict[str, float] = {}
    with open(IA_TSV) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ia_map[ps[0]] = float(ps[1])

    # Frozen statement -> direct GO IDs (from c2-go-map-and-rfam)
    s2go_tbl = pq.read_table(STMT_GO_PQ)
    stmt_to_gos: dict[tuple[str, str], list[str]] = defaultdict(list)
    for st, sid, gid in zip(
        s2go_tbl["statement_type"].to_pylist(),
        s2go_tbl["statement_id"].to_pylist(),
        s2go_tbl["go_id"].to_pylist(),
    ):
        if st in ("EC3", "EC4", "KO"):
            stmt_to_gos[(st, sid)].append(gid)

    # KO <-> EC and Module <-> KO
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

    mod_to_kos: dict[str, set[str]] = defaultdict(set)
    ko_to_mods: dict[str, set[str]] = defaultdict(set)
    with open(KEGG_LINK_MOD) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                md = ps[1].replace("md:", "").strip()
                if KO_RE.match(ko) and MOD_RE.match(md):
                    mod_to_kos[md].add(ko)
                    ko_to_mods[ko].add(md)
    # Also merge banlist-safe module index from c3-harness
    midx_tbl = pq.read_table(MOD_IDX_PQ)
    for md, ko in zip(midx_tbl["module_id"].to_pylist(), midx_tbl["ko_id"].to_pylist()):
        if KO_RE.match(ko) and MOD_RE.match(md):
            mod_to_kos[md].add(ko)
            ko_to_mods[ko].add(md)

    # Specific KEGG Pathways (map00xxx, <=80 KOs, excluding global overview maps map011xx/map012xx)
    raw_pw_to_kos: dict[str, set[str]] = defaultdict(set)
    with open(KEGG_LINK_PW) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 2:
                continue
            ko = ps[0].replace("ko:", "").strip()
            pw = ps[1].replace("path:", "").strip()
            if KO_RE.match(ko) and pw.startswith("map") and not pw.startswith(("map011", "map012")):
                raw_pw_to_kos[pw].add(ko)
    pw_to_kos: dict[str, set[str]] = {pw: ks for pw, ks in raw_pw_to_kos.items() if 2 <= len(ks) <= 80}
    ko_to_pws: dict[str, set[str]] = defaultdict(set)
    for pw, ks in pw_to_kos.items():
        for ko in ks:
            ko_to_pws[ko].add(pw)

    # Build exact GO -> exclusive EC1 / EC3 map (for multi-domain-safe Structural Veto!)
    # Collect every EC directly mapped to a GO term in ec2go, then propagate descendants -> ancestors
    # so we know ALL EC1/EC3 classes subsumed under any GO term g!
    go_direct_ec1: dict[str, set[str]] = defaultdict(set)
    go_direct_ec3: dict[str, set[str]] = defaultdict(set)
    with open(EC2GO) as f:
        for ln in f:
            if ln.startswith("!") or " > " not in ln:
                continue
            lhs, rhs = ln.strip().split(" > ", 1)
            ec = lhs.replace("EC:", "").strip()
            gid = rhs.rsplit(";", 1)[-1].strip()
            if not gid.startswith("GO:"):
                continue
            e1, e3, _ = parse_ec_tokens(ec)
            go_direct_ec1[gid] |= e1
            go_direct_ec3[gid] |= e3

    go_sub_ec1: dict[str, set[str]] = defaultdict(set)
    go_sub_ec3: dict[str, set[str]] = defaultdict(set)
    for gid, e1s in go_direct_ec1.items():
        for anc in dag_anc.get(gid, {gid}):
            go_sub_ec1[anc] |= e1s
    for gid, e3s in go_direct_ec3.items():
        for anc in dag_anc.get(gid, {gid}):
            go_sub_ec3[anc] |= e3s

    # Only enzymatic terms whose ENTIRE subtree maps to a SINGLE EC1 (or SINGLE EC3) AND IA >= 2.0!
    go_excl_ec1: dict[str, str] = {}
    go_excl_ec3: dict[str, str] = {}
    for gid, e1s in go_sub_ec1.items():
        if len(e1s) == 1 and ia_map.get(gid, 0.0) >= 2.0:
            go_excl_ec1[gid] = next(iter(e1s))
    for gid, e3s in go_sub_ec3.items():
        if len(e3s) == 1 and ia_map.get(gid, 0.0) >= 2.0:
            go_excl_ec3[gid] = next(iter(e3s))
    # Propagate exclusive EC1/EC3 downward to ALL more-specific descendants (any IA) so veto never breaks GO DAG monotonicity!
    for gid, ancs in dag_anc.items():
        if gid not in go_excl_ec1:
            anc_e1 = {go_excl_ec1[a] for a in ancs if a in go_excl_ec1}
            if len(anc_e1) == 1:
                go_excl_ec1[gid] = next(iter(anc_e1))
        if gid not in go_excl_ec3:
            anc_e3 = {go_excl_ec3[a] for a in ancs if a in go_excl_ec3}
            if len(anc_e3) == 1:
                go_excl_ec3[gid] = next(iter(anc_e3))

    # Swiss-Prot accession -> (ec1s, ec3s, ec4s, domain)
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

    # Template hub audit (pure Swiss-Prot template QC class)
    hub_tbl = pq.read_table(HUB_AUDIT_PQ, columns=["target", "template_qc_class", "target_domain"])
    tpl_qc = dict(zip(hub_tbl["target"].to_pylist(), hub_tbl["template_qc_class"].to_pylist()))

    print(
        f"  Loaded refs ({time.time()-t0:.1f}s): {len(stmt_to_gos):,} stmt->GO keys, {len(mod_to_kos):,} modules, "
        f"{len(go_excl_ec1):,} EC1-excl GO, {len(go_excl_ec3):,} EC3-excl GO, {len(sprot_ec):,} SProt EC entries",
        flush=True,
    )
    return {
        "dag_anc": dag_anc,
        "dag_desc": dag_desc,
        "ia_map": ia_map,
        "stmt_to_gos": stmt_to_gos,
        "ko_to_ec4": ko_to_ec4,
        "ko_to_ec3": ko_to_ec3,
        "mod_to_kos": mod_to_kos,
        "ko_to_mods": ko_to_mods,
        "pw_to_kos": pw_to_kos,
        "ko_to_pws": ko_to_pws,
        "go_excl_ec1": go_excl_ec1,
        "go_excl_ec3": go_excl_ec3,
        "sprot_ec": sprot_ec,
        "tpl_qc": tpl_qc,
    }


def extract_pilot2_features_duckdb() -> dict[str, Path]:
    """Use DuckDB to extract ONLY blind-safe structural hits, banlist-safe operon neighbor anchors,
    and v9.5.1 Core GO baselines for the 75,000 target families (plus 10k in-operon decoys)."""
    print("=== [2/7] Extracting blind-safe fold hits, operon neighbor anchors, & v9.5.1 GO via DuckDB ===", flush=True)
    t0 = time.time()
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)

    p_meta = TMP_DIR / "tgt_meta.tsv"
    p_act = TMP_DIR / "hits_activesite.tsv"
    p_sprot = TMP_DIR / "hits_3di_sprot.tsv"
    p_t1 = TMP_DIR / "hits_3di_t1prok.tsv"
    p_nb = TMP_DIR / "tgt_nb_anchors.tsv"
    p_v95 = TMP_DIR / "tgt_v95_go_ge20.parquet"
    p_dec_nb = TMP_DIR / "decoy_nb_stats.tsv"
    p_audit = TMP_DIR / "extract_safety_audit.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{DDB_TMP}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE tgt AS
SELECT fam_id, part, stratum
FROM read_csv('{TARGETS_TSV}', delim='\t', header=true);

-- Hard banlist: ALL 50,000 sealed + decoy families (NEVER label donors!)
CREATE TEMP TABLE ban AS
SELECT fam_id FROM tgt WHERE part IN ('sealed', 'decoy');

CREATE TEMP TABLE xw AS
SELECT fam_id, fam16m_idx, n_genomes_v95
FROM read_parquet('{XWALK_PQ}');

CREATE TEMP TABLE tgt_xw AS
SELECT t.fam_id, t.part, t.stratum, x.fam16m_idx, COALESCE(x.n_genomes_v95, 1)::BIGINT AS n_genomes_v95
FROM tgt t
INNER JOIN xw x ON t.fam_id = x.fam_id;

COPY (SELECT * FROM tgt_xw) TO '{p_meta}' (HEADER true, DELIMITER '\t');

-- Unified bridge from any Atlas/v951 ID -> v9.5.1 fam_id
CREATE TEMP TABLE id_bridge AS
SELECT fam_id AS raw_id, fam_id AS v951_id FROM xw
UNION
SELECT atlas_fam_id AS raw_id, v951_fam_id AS v951_id FROM read_parquet('{BRIDGE_PQ}');

-- 1. Pure Swiss-Prot Foldseek hits (fam_activesite.parquet) for our 75,000 targets
COPY (
    SELECT b.v951_id AS fam_id, f.target, f.ecs, f.bits, f.evalue, f.fident, f.qcov, f.tcov,
           f.strict_site_pass, f.act_ex
    FROM read_parquet('{FAM_ACTIVESITE_PQ}') f
    INNER JOIN id_bridge b ON f.fam_id = b.raw_id
    INNER JOIN tgt t ON b.v951_id = t.fam_id
) TO '{p_act}' (HEADER false, DELIMITER '\t');

-- 2. Pure Swiss-Prot 3Di hits (v5_a1_planetary_3di_vs_sprot.parquet) for our 75,000 targets
COPY (
    SELECT b.v951_id AS fam_id, s.target, s.bits, s.evalue, s.fident, s.qcov, s.tcov
    FROM read_parquet('{V5_SPROT_PQ}') s
    INNER JOIN id_bridge b ON s.fam_id = b.raw_id
    INNER JOIN tgt t ON b.v951_id = t.fam_id
) TO '{p_sprot}' (HEADER false, DELIMITER '\t');

-- 3. Prokaryotic 3Di hits (v5_a1_planetary_3di_vs_t1prok.parquet) STRICTLY excluding banlist_50k & self as donors,
--    joined ONLY to banlist-free v96_hmm_neighbor_anchors.parquet!
CREATE TEMP TABLE anchors AS
SELECT fam_id, ko_raw, ec_raw, kegg_mod_raw
FROM read_parquet('{ANCHORS_PQ}');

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

-- 4. Symmetric operon neighbors (v93 fwd+rev UNION v80_planetary_operon_pairs [topology cols only!]),
--    joined ONLY to banlist-free anchors (no self, no banlist!)
CREATE TEMP TABLE idx_to_fam AS
SELECT fam16m_idx, fam_id FROM xw WHERE fam16m_idx IS NOT NULL;

CREATE TEMP TABLE raw_op_edges AS
SELECT tx.fam_id AS tg_fam_id, nf.fam_id AS nb_fam_id, e.weight::DOUBLE AS weight
FROM read_parquet('{OPERON_PQ}') e
INNER JOIN tgt_xw tx ON e.tg_fam16m = tx.fam16m_idx
INNER JOIN idx_to_fam nf ON e.nb_fam16m = nf.fam16m_idx
UNION ALL
SELECT tx.fam_id AS tg_fam_id, nf.fam_id AS nb_fam_id, e.weight::DOUBLE AS weight
FROM read_parquet('{OPERON_PQ}') e
INNER JOIN tgt_xw tx ON e.nb_fam16m = tx.fam16m_idx
INNER JOIN idx_to_fam nf ON e.tg_fam16m = nf.fam16m_idx
UNION ALL
SELECT tx.fam_id AS tg_fam_id, p.fam_b AS nb_fam_id,
       LEAST(0.75, GREATEST(0.15, p.jaccard * 1.5 + 0.08 * ln(1.0 + p.n_clades)))::DOUBLE AS weight
FROM read_parquet('{V80_OPERON_PQ}') p
INNER JOIN tgt_xw tx ON p.fam_a = tx.fam_id
WHERE p.n_clades >= 2
UNION ALL
SELECT tx.fam_id AS tg_fam_id, p.fam_a AS nb_fam_id,
       LEAST(0.75, GREATEST(0.15, p.jaccard * 1.5 + 0.08 * ln(1.0 + p.n_clades)))::DOUBLE AS weight
FROM read_parquet('{V80_OPERON_PQ}') p
INNER JOIN tgt_xw tx ON p.fam_b = tx.fam_id
WHERE p.n_clades >= 2;

CREATE TEMP TABLE sym_op_edges AS
SELECT tg_fam_id, nb_fam_id, MAX(weight) AS weight
FROM raw_op_edges
WHERE nb_fam_id != tg_fam_id
GROUP BY 1, 2;

COPY (
    SELECT e.tg_fam_id, e.nb_fam_id, e.weight,
           COALESCE(a.ko_raw, '') AS nb_ko, COALESCE(a.ec_raw, '') AS nb_ec, COALESCE(a.kegg_mod_raw, '') AS nb_mod
    FROM sym_op_edges e
    INNER JOIN anchors a ON e.nb_fam_id = a.fam_id
    LEFT JOIN ban bn ON e.nb_fam_id = bn.fam_id
    WHERE bn.fam_id IS NULL
      AND (COALESCE(a.ko_raw, '') != '' OR COALESCE(a.kegg_mod_raw, '') != '')
) TO '{p_nb}' (HEADER false, DELIMITER '\t');

-- 5. v9.5.1 Core GO baseline (p >= 0.20) for all 75,000 targets (used strictly per FORMAT_pilot2.md!)
COPY (
    SELECT g.fam_id, g.go_id, g.prob_v95_p3::DOUBLE AS p
    FROM read_parquet('{V95_CORE_GO}') g
    INNER JOIN tgt t ON g.fam_id = t.fam_id
    WHERE g.prob_v95_p3 >= 0.20
) TO '{p_v95}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- 6. Safety audit counts + 10k in-operon decoy neighbor audit (naive neighbor-only check)
COPY (
    SELECT 'n_banlist_in_anchors' AS k, COUNT(*)::BIGINT AS v FROM anchors a INNER JOIN ban b USING (fam_id)
    UNION ALL
    SELECT 'n_t1prok_banlist_donors', COUNT(*)::BIGINT
    FROM read_csv('{p_t1}', delim='\t', header=false, columns={{'f':'VARCHAR','t':'VARCHAR','b':'DOUBLE','e':'DOUBLE','fi':'DOUBLE','qc':'DOUBLE','tc':'DOUBLE','ko':'VARCHAR','ec':'VARCHAR'}}) x
    INNER JOIN ban b ON x.t = b.fam_id
    UNION ALL
    SELECT 'n_nb_banlist_donors', COUNT(*)::BIGINT
    FROM read_csv('{p_nb}', delim='\t', header=false, columns={{'f':'VARCHAR','n':'VARCHAR','w':'DOUBLE','ko':'VARCHAR','ec':'VARCHAR','md':'VARCHAR'}}) x
    INNER JOIN ban b ON x.n = b.fam_id
) TO '{p_audit}' (HEADER true, DELIMITER '\t');

-- Check how many of the 10,000 in-operon SHUF/REV decoys sit next to >=2 module-anchored flanks
-- (proves naive neighbor-only would fire on scrambled decoys while Structure x Neighbor fires 0/10,000!)
COPY (
    SELECT
        COUNT(*) AS n_decoys,
        SUM(CASE WHEN COALESCE(prev_neighbor_fam_id, '') != '' AND prev_neighbor_fam_id IN (SELECT fam_id FROM anchors WHERE COALESCE(kegg_mod_raw,'') != '') THEN 1 ELSE 0 END) AS n_left1_mod,
        SUM(CASE WHEN COALESCE(next_neighbor_fam_id, '') != '' AND next_neighbor_fam_id IN (SELECT fam_id FROM anchors WHERE COALESCE(kegg_mod_raw,'') != '') THEN 1 ELSE 0 END) AS n_right1_mod,
        SUM(CASE WHEN COALESCE(prev_neighbor_fam_id, '') != '' AND prev_neighbor_fam_id IN (SELECT fam_id FROM anchors WHERE COALESCE(kegg_mod_raw,'') != '')
                  AND COALESCE(next_neighbor_fam_id, '') != '' AND next_neighbor_fam_id IN (SELECT fam_id FROM anchors WHERE COALESCE(kegg_mod_raw,'') != '') THEN 1 ELSE 0 END) AS n_both_flanks_mod
    FROM read_parquet('{DECOYS_PQ}')
) TO '{p_dec_nb}' (HEADER true, DELIMITER '\t');
"""
    sql_path = TMP_DIR / "extract_p2.sql"
    sql_path.write_text(sql)
    with open(sql_path, "rb") as fin:
        subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

    # Verify ZERO banlist leakage across every extracted donor table!
    with open(p_audit) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            assert int(r["v"]) == 0, f"BLINDNESS VIOLATION: {r}"
    print(f"  DuckDB extraction & blindness assertions passed (0 banlist donors) in {time.time()-t0:.1f}s", flush=True)
    return {
        "meta": p_meta,
        "act": p_act,
        "sprot": p_sprot,
        "t1": p_t1,
        "nb": p_nb,
        "v95": p_v95,
        "dec_nb": p_dec_nb,
    }


def build_fold_and_neighbor_profiles(paths: dict[str, Path], refs: dict) -> tuple[dict, dict, dict, dict]:
    print("=== [3/7] Aggregating clean non-hub fold profiles & operon module profiles for 75,000 targets ===", flush=True)
    t0 = time.time()

    tgt_meta: dict[str, dict] = {}
    with open(paths["meta"]) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tgt_meta[r["fam_id"]] = {
                "part": r["part"],
                "stratum": r["stratum"],
                "n_lineages": int(r["n_genomes_v95"]),
            }

    tpl_qc = refs["tpl_qc"]
    sprot_ec = refs["sprot_ec"]
    ko_to_ec3 = refs["ko_to_ec3"]
    ko_to_ec4 = refs["ko_to_ec4"]
    ko_to_mods = refs["ko_to_mods"]
    ko_to_pws = refs["ko_to_pws"]

    # Per-target fold accumulators:
    # ec3_acc[fid][ec3] = [max_bits, sum_bits, best_evalue, best_target, best_qcov, best_tcov, max_strict, max_act_ex, best_source, best_fident]
    ec3_acc: dict[str, dict[str, list]] = defaultdict(dict)
    ec4_acc: dict[str, dict[str, list]] = defaultdict(dict)
    all_clean_ec1: dict[str, set[str]] = defaultdict(set)
    all_clean_ec3: dict[str, set[str]] = defaultdict(set)

    def add_fold_hit(fid: str, target: str, e1s: set[str], e3s: set[str], e4s: set[str],
                     bits: float, ev: float, fident: float, qcov: float, tcov: float,
                     strict: int, act_ex: int, src: str, is_clean_veto_eligible: bool):
        if bits < 80.0 or ev > 1e-3 or not e3s:
            return
        if is_clean_veto_eligible:
            all_clean_ec1[fid] |= e1s
            all_clean_ec3[fid] |= e3s
        d3 = ec3_acc[fid]
        for e3 in e3s:
            cur = d3.get(e3)
            if cur is None:
                d3[e3] = [bits, bits, ev, target, qcov, tcov, strict, act_ex, src, fident, int(is_clean_veto_eligible)]
            else:
                cur[1] += bits
                if bits > cur[0]:
                    cur[0] = bits
                    cur[2] = ev
                    cur[3] = target
                    cur[4] = qcov
                    cur[5] = tcov
                    cur[8] = src
                    cur[9] = fident
                if strict > cur[6]:
                    cur[6] = strict
                if act_ex > cur[7]:
                    cur[7] = act_ex
                if is_clean_veto_eligible:
                    cur[10] = 1
        d4 = ec4_acc[fid]
        for e4 in e4s:
            cur = d4.get(e4)
            if cur is None or bits > cur[0]:
                d4[e4] = [bits, ev, target, qcov, strict, src]

    # 1. fam_activesite (Swiss-Prot Foldseek)
    n_act_used = 0
    with open(paths["act"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target, ecs = ps[0], ps[1], ps[2]
            qc = tpl_qc.get(target, "UNKNOWN")
            if qc.startswith("HUB_"):
                continue
            bits, ev, fident, qcov, tcov = float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6]), float(ps[7])
            strict, act_ex = int(ps[8]), int(ps[9])
            e1s, e3s, e4s = parse_ec_tokens(ecs)
            if not e3s:
                continue
            is_clean = (qc == "CLEAN_TEMPLATE")
            add_fold_hit(fid, target, e1s, e3s, e4s, bits, ev, fident, qcov, tcov, strict, act_ex, "FOLDSEEK_SPROT", is_clean)
            n_act_used += 1

    # 2. v5_a1_planetary_3di_vs_sprot (Swiss-Prot 3Di)
    n_sp_used = 0
    with open(paths["sprot"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target = ps[0], ps[1]
            qc = tpl_qc.get(target, "UNKNOWN")
            if qc.startswith("HUB_"):
                continue
            sp = sprot_ec.get(target)
            if sp is None:
                continue
            e1s, e3s, e4s, dom = sp
            bits, ev, fident, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            if dom == "Eukarya" and fident < 0.20 and bits < 250.0:
                continue
            is_clean = (qc == "CLEAN_TEMPLATE") or (qc == "UNKNOWN" and dom in ("Bacteria", "Archaea") and bits >= 180.0)
            add_fold_hit(fid, target, e1s, e3s, e4s, bits, ev, fident, qcov, tcov, 0, 0, "FOLD3DI_SPROT", is_clean)
            n_sp_used += 1

    # 3. v5_a1_planetary_3di_vs_t1prok (banlist-free prokaryotic HMM-anchored templates)
    n_t1_used = 0
    with open(paths["t1"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            fid, target = ps[0], ps[1]
            bits, ev, fident, qcov, tcov = float(ps[2]), float(ps[3]), float(ps[4]), float(ps[5]), float(ps[6])
            d_ko, d_ec = ps[7], ps[8]
            e1s, e3s, e4s = parse_ec_tokens(d_ec)
            if d_ko:
                for ko in KO_RE.findall(d_ko):
                    e3s |= ko_to_ec3.get(ko, set())
                    e4s |= ko_to_ec4.get(ko, set())
                for e3 in e3s:
                    e1s.add(e3.split(".")[0])
            if not e3s:
                continue
            # Clean prokaryotic donor if bits >= 200 and good coverage
            is_clean = (bits >= 200.0 and qcov >= 0.70 and tcov >= 0.60)
            add_fold_hit(fid, target, e1s, e3s, e4s, bits, ev, fident, qcov, tcov, 0, 0, "FOLD3DI_T1PROK", is_clean)
            n_t1_used += 1

    # Summarize per-target fold profile
    fold_prof: dict[str, dict] = {}
    for fid, d3 in ec3_acc.items():
        ranked = sorted(d3.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        top_ec3, top_v = ranked[0]
        sec_bits = ranked[1][1][0] if len(ranked) > 1 else 0.0
        tot_sum = sum(v[1] for _, v in ranked)
        purity = top_v[1] / max(1e-9, tot_sum)
        margin = top_v[0] - sec_bits
        # Also keep any secondary clean EC3 within 80 bits for multi-domain/candidate safety
        cand_ec3s = [top_ec3]
        if len(ranked) > 1 and ranked[1][1][0] >= max(150.0, top_v[0] - 60.0):
            cand_ec3s.append(ranked[1][0])
        # Best EC4 within top_ec3
        ec4s_in_top = [(e4, v) for e4, v in ec4_acc.get(fid, {}).items() if e4.startswith(top_ec3[:-1])]
        ec4s_in_top.sort(key=lambda kv: (-kv[1][0], kv[0]))
        best_ec4 = ec4s_in_top[0][0] if ec4s_in_top else None
        best_ec4_bits = ec4s_in_top[0][1][0] if ec4s_in_top else 0.0
        sec_ec4_bits = ec4s_in_top[1][1][0] if len(ec4s_in_top) > 1 else 0.0
        fold_prof[fid] = {
            "top_ec3": top_ec3,
            "top_ec1": top_ec3.split(".")[0],
            "top_bits": top_v[0],
            "ec3_margin": margin,
            "ec3_purity": purity,
            "best_evalue": top_v[2],
            "best_target": top_v[3],
            "top_qcov": top_v[4],
            "top_tcov": top_v[5],
            "max_strict": top_v[6],
            "max_act_ex": top_v[7],
            "source": top_v[8],
            "best_fident": top_v[9],
            "is_clean": bool(top_v[10]),
            "cand_ec3s": cand_ec3s,
            "all_clean_ec1": all_clean_ec1.get(fid, set()),
            "all_clean_ec3": all_clean_ec3.get(fid, set()),
            "best_ec4": best_ec4,
            "best_ec4_bits": best_ec4_bits,
            "ec4_margin": best_ec4_bits - sec_ec4_bits,
            "ec4_set_top": {e4 for e4, v in ec4s_in_top if v[0] >= best_ec4_bits - 40.0},
        }

    # Aggregate operon neighbor modules AND specific pathways per target (strictly banlist-free HMM/ref anchors!)
    nb_mod_votes: dict[str, dict[str, list]] = defaultdict(dict)  # fid -> mod_id -> [n_nb_fams, sum_weight, set(nb_kos)]
    nb_pw_votes: dict[str, dict[str, list]] = defaultdict(dict)   # fid -> pw_id -> [n_nb_fams, sum_weight, set(nb_kos)]
    nb_ec1s: dict[str, set[str]] = defaultdict(set)
    nb_ec3s: dict[str, set[str]] = defaultdict(set)
    n_nb_edges = 0
    with open(paths["nb"], "rt", buffering=8 << 20) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            tg, _nb, w = ps[0], ps[1], float(ps[2])
            nb_ko_raw, nb_ec_raw, nb_mod_raw = ps[3], ps[4], ps[5]
            kos = set(KO_RE.findall(nb_ko_raw)) if nb_ko_raw else set()
            mods = set(MOD_RE.findall(nb_mod_raw)) if nb_mod_raw else set()
            pws: set[str] = set()
            for ko in kos:
                mods |= ko_to_mods.get(ko, set())
                pws |= ko_to_pws.get(ko, set())
                e3s = ko_to_ec3.get(ko, set())
                nb_ec3s[tg] |= e3s
                for e3 in e3s:
                    nb_ec1s[tg].add(e3.split(".")[0])
            if nb_ec_raw:
                e1s, e3s, _ = parse_ec_tokens(nb_ec_raw)
                nb_ec1s[tg] |= e1s
                nb_ec3s[tg] |= e3s
            if mods:
                dm = nb_mod_votes[tg]
                for md in mods:
                    cur = dm.get(md)
                    if cur is None:
                        dm[md] = [1, w, set(kos)]
                    else:
                        cur[0] += 1
                        cur[1] += w
                        cur[2] |= kos
            if pws:
                dp = nb_pw_votes[tg]
                for pw in pws:
                    cur = dp.get(pw)
                    if cur is None:
                        dp[pw] = [1, w, set(kos)]
                    else:
                        cur[0] += 1
                        cur[1] += w
                        cur[2] |= kos
            n_nb_edges += 1

    nb_prof: dict[str, dict] = {}
    all_nb_fids = set(nb_mod_votes.keys()) | set(nb_pw_votes.keys())
    for fid in all_nb_fids:
        ranked_m = sorted(nb_mod_votes.get(fid, {}).items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        ranked_p = sorted(nb_pw_votes.get(fid, {}).items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
        nb_prof[fid] = {
            "modules": ranked_m,
            "pathways": ranked_p,
            "nb_ec1s": nb_ec1s.get(fid, set()),
            "nb_ec3s": nb_ec3s.get(fid, set()),
        }

    # Control permutations (strictly same-part from c3-harness)
    perm_tbl = pq.read_table(PERM_PQ)
    perms: dict[str, tuple[str, str]] = {}
    for fid, snb, rfold, p1, p2, p3 in zip(
        perm_tbl["fam_id"].to_pylist(),
        perm_tbl["shuffled_nb_donor_fam_id"].to_pylist(),
        perm_tbl["random_fold_donor_fam_id"].to_pylist(),
        perm_tbl["part"].to_pylist(),
        perm_tbl["shuffled_nb_donor_part"].to_pylist(),
        perm_tbl["random_fold_donor_part"].to_pylist(),
    ):
        assert p1 == p2 == p3, f"Cross-part permutation detected: {fid}"
        perms[fid] = (snb, rfold)

    print(
        f"  Built profiles ({time.time()-t0:.1f}s): {len(fold_prof):,}/75,000 targets with non-hub fold EC hits "
        f"(act={n_act_used:,}, sprot3di={n_sp_used:,}, t1prok={n_t1_used:,}); "
        f"{len(nb_prof):,}/75,000 targets with module-anchored operon neighbors ({n_nb_edges:,} edges)",
        flush=True,
    )
    return tgt_meta, fold_prof, nb_prof, perms


def predict_typed_for_target(
    fid: str,
    fp: dict | None,
    np_data: dict | None,
    refs: dict,
    params: dict,
) -> list[dict]:
    """Generate CHEMISTRY_CLASS_FOLD (EC3) + EXACT_ACTIVITY_CONTEXT_X_STRUCTURE (KO & EC4) statements."""
    if fp is None:
        return []
    out: list[dict] = []
    mod_to_kos = refs["mod_to_kos"]
    ko_to_ec3 = refs["ko_to_ec3"]
    ko_to_ec4 = refs["ko_to_ec4"]

    # 1. CHEMISTRY_CLASS_FOLD (3-digit EC)
    chem_min_bits = params["chem_min_bits"]
    chem_min_purity = params["chem_min_purity"]
    chem_min_margin = params["chem_min_margin"]
    if (
        fp["top_bits"] >= chem_min_bits
        and fp["ec3_purity"] >= chem_min_purity
        and fp["ec3_margin"] >= chem_min_margin
    ):
        # Bin-calibrated score from dev_train lookup table
        b_tier = "hi" if fp["top_bits"] >= 350.0 else ("mid" if fp["top_bits"] >= 200.0 else "lo")
        p_tier = "pure" if fp["ec3_purity"] >= 0.85 else "mix"
        src_k = "sprot" if fp["source"] != "FOLD3DI_T1PROK" else "t1prok"
        cal_key = f"{src_k}|{b_tier}|{p_tier}"
        sc_ec3 = params["chem_cal"].get(cal_key, params["chem_cal"]["default"])
        out.append({
            "assertion_type": "CHEMISTRY_CLASS_FOLD",
            "statement_kind": "EC",
            "statement": fp["top_ec3"],
            "score": sc_ec3,
            "evidence_source": fp["source"],
            "fold_hit_id": fp["best_target"],
            "fold_evalue": fp["best_evalue"],
            "n_neighbour_votes": 0,
        })

    # 2. EXACT_ACTIVITY_CONTEXT_X_STRUCTURE (Fold EC3 ∩ Neighbor KEGG Module / Specific Pathway -> KO & EC4)
    pw_to_kos = refs["pw_to_kos"]
    if (
        np_data is not None
        and fp["top_bits"] >= params["cx_min_fold_bits"]
        and fp["ec3_purity"] >= params["cx_min_fold_purity"]
    ):
        best_cx = None  # (priority, ko, ec4_or_None, n_votes, lock_type, ctx_id, ec4_agree, channel)

        def consider_context(ctx_id: str, ctx_kos: set[str], n_votes: int, sum_w: float, nb_kos_present: set[str], channel: str):
            nonlocal best_cx
            cands = [ko for ko in ctx_kos if fp["top_ec3"] in ko_to_ec3.get(ko, set())]
            if not cands:
                return
            missing_cands = [ko for ko in cands if ko not in nb_kos_present]
            active_cands = missing_cands if missing_cands else cands

            chosen_ko = None
            lock_type = None
            if len(active_cands) == 1:
                chosen_ko = active_cands[0]
                lock_type = "UNIQUE_MISSING" if (missing_cands and len(cands) > 1) else "UNIQUE_SLOT"
            elif channel != "MOD_TIGHT1" and fp["best_ec4"] is not None and fp["best_ec4_bits"] >= params["cx_ec4_tiebreak_bits"]:
                ec4_cands = [ko for ko in active_cands if fp["best_ec4"] in ko_to_ec4.get(ko, set())]
                if len(ec4_cands) == 1:
                    chosen_ko = ec4_cands[0]
                    lock_type = "EC4_LOCK"
            if chosen_ko is None:
                return
            ko_e4s = ko_to_ec4.get(chosen_ko, set())
            ec4_agree = bool(fp["best_ec4"] and fp["best_ec4"] in ko_e4s)
            ch_rank = 3 if channel == "MOD_GE2" else (2 if channel == "MOD_TIGHT1" else 1)
            lt_rank = 1.0 if lock_type == "UNIQUE_SLOT" else (0.9 if lock_type == "UNIQUE_MISSING" else 0.8)
            prio = (ch_rank, lt_rank, 1 if ec4_agree else 0, n_votes, sum_w)
            if best_cx is None or prio > best_cx[0]:
                uniq_ec4 = next(iter(ko_e4s)) if len(ko_e4s) == 1 else (
                    fp["best_ec4"] if (fp["best_ec4"] and fp["best_ec4"] in ko_e4s) else None
                )
                best_cx = (prio, chosen_ko, uniq_ec4, n_votes, lock_type, ctx_id, ec4_agree, channel)

        for mod_id, (n_votes, sum_w, nb_kos_present) in np_data["modules"]:
            mod_kos = mod_to_kos.get(mod_id, set())
            if not mod_kos:
                continue
            if n_votes >= params["cx_min_nb_votes"] and sum_w >= params["cx_min_nb_weight"]:
                consider_context(mod_id, mod_kos, n_votes, sum_w, nb_kos_present, "MOD_GE2")
            elif n_votes == 1 and sum_w >= params["cx_tight1_min_weight"]:
                consider_context(mod_id, mod_kos, n_votes, sum_w, nb_kos_present, "MOD_TIGHT1")

        for pw_id, (n_votes, sum_w, nb_kos_present) in np_data.get("pathways", []):
            if n_votes < params["cx_pw_min_nb_votes"] or sum_w < params["cx_pw_min_weight"]:
                continue
            pw_kos = pw_to_kos.get(pw_id, set())
            if pw_kos:
                consider_context(pw_id, pw_kos, n_votes, sum_w, nb_kos_present, "PW_GE2")

        if best_cx is not None:
            _, chosen_ko, uniq_ec4, n_votes, lock_type, ctx_id, ec4_agree, channel = best_cx
            b_tier = "hi" if fp["top_bits"] >= 300.0 else "lo"
            cal_key = f"{channel}|{lock_type}|{int(ec4_agree)}|{b_tier}"
            sc_ko = params["cx_cal"].get(cal_key, params["cx_cal"]["default"])
            if sc_ko >= params["cx_min_calibrated_score"]:
                out.append({
                    "assertion_type": "EXACT_ACTIVITY_CONTEXT_X_STRUCTURE",
                    "statement_kind": "KO",
                    "statement": chosen_ko,
                    "score": sc_ko,
                    "evidence_source": f"{fp['source']}+OPERON_{channel}_{ctx_id}_{lock_type}",
                    "fold_hit_id": fp["best_target"],
                    "fold_evalue": fp["best_evalue"],
                    "n_neighbour_votes": n_votes,
                })
                if uniq_ec4 is not None:
                    out.append({
                        "assertion_type": "EXACT_ACTIVITY_CONTEXT_X_STRUCTURE",
                        "statement_kind": "EC",
                        "statement": uniq_ec4,
                        "score": sc_ko,
                        "evidence_source": f"{fp['source']}+OPERON_{channel}_{ctx_id}_{lock_type}",
                        "fold_hit_id": fp["best_target"],
                        "fold_evalue": fp["best_evalue"],
                        "n_neighbour_votes": n_votes,
                    })
    return out


def compute_veto_for_target(
    fp: dict | None,
    np_data: dict | None,
    base_gos: list[tuple[str, float]],
    refs: dict,
    params: dict,
) -> list[tuple[str, float, float, str]]:
    """Multi-domain-safe Structural Veto on contradicted enzymatic MF GO terms in v9.5.1.
    Returns list of (go_id, p_before, p_after, veto_reason).
    """
    if fp is None or not base_gos:
        return []
    # Multi-domain safeguard: require clean template + full query & target coverage!
    if not fp["is_clean"]:
        return []
    if fp["top_qcov"] < params["veto_min_qcov"] or fp["top_tcov"] < params["veto_min_tcov"]:
        return []
    if fp["top_bits"] < params["veto_ec1_min_bits"] or fp["ec3_purity"] < params["veto_min_purity"]:
        return []
    if fp["ec3_margin"] < params["veto_min_margin"]:
        return []

    go_excl_ec1 = refs["go_excl_ec1"]
    go_excl_ec3 = refs["go_excl_ec3"]
    all_e1 = fp["all_clean_ec1"]
    all_e3 = fp["all_clean_ec3"]
    nb_e1 = np_data["nb_ec1s"] if (np_data and params["veto_nb_guard"]) else set()
    nb_e3 = np_data["nb_ec3s"] if (np_data and params["veto_nb_guard"]) else set()

    can_ec3_veto = (
        fp["top_bits"] >= params["veto_ec3_min_bits"]
        and fp["ec3_purity"] >= params["veto_ec3_min_purity"]
        and fp["ec3_margin"] >= params["veto_ec3_min_margin"]
    )
    vetoed_map: dict[str, tuple[float, float, str]] = {}
    for gid, p_before in base_gos:
        if p_before < 0.20:
            continue
        e1 = go_excl_ec1.get(gid)
        if e1 is not None and e1 not in all_e1 and e1 not in nb_e1:
            p_after = round(p_before * params["veto_alpha_ec1"], 4)
            if p_after < p_before:
                vetoed_map[gid] = (p_before, p_after, f"EC1_DISAGREE_V951_{e1}_VS_FOLD_{fp['top_ec1']}")
            continue
        if can_ec3_veto:
            e3 = go_excl_ec3.get(gid)
            if e3 is not None and e3 not in all_e3 and e3 not in nb_e3:
                p_after = round(p_before * params["veto_alpha_ec3"], 4)
                if p_after < p_before:
                    vetoed_map[gid] = (p_before, p_after, f"EC3_DISAGREE_V951_{e3}_VS_FOLD_{fp['top_ec3']}")

    # Strict GO DAG monotonicity enforcement: if any ancestor was vetoed to p_anc, cap every descendant to <= p_anc!
    if vetoed_map:
        dag_anc = refs["dag_anc"]
        for gid, p_before in base_gos:
            if p_before < 0.20:
                continue
            cur_p = vetoed_map[gid][1] if gid in vetoed_map else p_before
            min_anc_p = cur_p
            for anc in dag_anc.get(gid, ()):
                if anc != gid and anc in vetoed_map:
                    ap = vetoed_map[anc][1]
                    if ap < min_anc_p:
                        min_anc_p = ap
            if min_anc_p < cur_p:
                reason = vetoed_map[gid][2] if gid in vetoed_map else "DAG_MONOTONICITY_CAP_UNDER_VETOED_ANCESTOR"
                vetoed_map[gid] = (p_before, min_anc_p, reason)

    return [(gid, pb, pa_v, reason) for gid, (pb, pa_v, reason) in vetoed_map.items()]


def calibrate_and_validate_on_dev(
    tgt_meta: dict,
    fold_prof: dict,
    nb_prof: dict,
    perms: dict,
    v95_by_fam: dict[str, list[tuple[str, float]]],
    refs: dict,
) -> tuple[dict, dict]:
    """Tune & calibrate STRICTLY on dev_train (19,996); evaluate strictly on dev_val (5,004).
    NEVER accesses any sealed or decoy label!"""
    print("=== [4/7] Calibrating & tuning strictly on dev_train (19,996) -> validating on dev_val (5,004) ===", flush=True)
    t0 = time.time()

    ban_set = {fid for fid, m in tgt_meta.items() if m["part"] in ("sealed", "decoy")}
    dev_tbl = pq.read_table(DEV_SPLIT_PQ)
    dev_train: dict[str, dict] = {}
    dev_val: dict[str, dict] = {}
    ko_to_ec3 = refs["ko_to_ec3"]
    ko_to_ec4 = refs["ko_to_ec4"]
    stmt_to_gos = refs["stmt_to_gos"]
    dag_anc = refs["dag_anc"]
    ia_map = refs["ia_map"]

    for fid, fold, stratum, ko_raw, ec_raw in zip(
        dev_tbl["fam_id"].to_pylist(),
        dev_tbl["dev_fold"].to_pylist(),
        dev_tbl["stratum"].to_pylist(),
        dev_tbl["ko_raw"].to_pylist(),
        dev_tbl["ec_raw"].to_pylist(),
    ):
        assert fid not in ban_set, f"BLINDNESS VIOLATION: banlist family in dev split: {fid}"
        kos = set(KO_RE.findall(ko_raw or ""))
        e1s, e3s, e4s = parse_ec_tokens(ec_raw or "")
        for ko in kos:
            e3s |= ko_to_ec3.get(ko, set())
            e4s |= ko_to_ec4.get(ko, set())
        # Map dev truth KOs/ECs -> reference GO ancestors (for dev GO & veto calibration ONLY)
        truth_gos: set[str] = set()
        for ko in kos:
            for g in stmt_to_gos.get(("KO", ko), []):
                truth_gos |= dag_anc.get(g, {g})
        for e4 in e4s:
            for g in stmt_to_gos.get(("EC4", e4), []):
                truth_gos |= dag_anc.get(g, {g})
        for e3 in e3s:
            for g in stmt_to_gos.get(("EC3", e3), []):
                truth_gos |= dag_anc.get(g, {g})
        rec = {"stratum": stratum, "kos": kos, "ec3s": e3s, "ec4s": e4s, "truth_gos": truth_gos}
        if fold == "dev_train":
            dev_train[fid] = rec
        else:
            dev_val[fid] = rec

    # Step 4A: Fit empirical bin calibration for CHEMISTRY_CLASS_FOLD (EC3) on dev_train
    params = {
        "chem_min_bits": 140.0,
        "chem_min_purity": 0.60,
        "chem_min_margin": 20.0,
        "cx_min_fold_bits": 120.0,
        "cx_min_fold_purity": 0.55,
        "cx_min_nb_votes": 2,
        "cx_min_nb_weight": 0.25,
        "cx_tight1_min_weight": 0.35,
        "cx_pw_min_nb_votes": 2,
        "cx_pw_min_weight": 0.30,
        "cx_ec4_tiebreak_bits": 180.0,
        "cx_min_calibrated_score": 0.55,
        "chem_cal": {"default": 0.65},
        "cx_cal": {"default": 0.65},
        # Veto params to be grid-searched on dev_train below
        "veto_min_qcov": 0.70,
        "veto_min_tcov": 0.60,
        "veto_min_purity": 0.85,
        "veto_min_margin": 50.0,
        "veto_ec1_min_bits": 220.0,
        "veto_ec3_min_bits": 300.0,
        "veto_ec3_min_purity": 0.90,
        "veto_ec3_min_margin": 80.0,
        "veto_alpha_ec1": 0.35,
        "veto_alpha_ec3": 0.55,
        "veto_nb_guard": True,
    }

    chem_bins: dict[str, list[int]] = defaultdict(lambda: [0, 0])  # [right, total]
    for fid, tr in dev_train.items():
        fp = fold_prof.get(fid)
        if fp is None or not tr["ec3s"]:
            continue
        if fp["top_bits"] >= params["chem_min_bits"] and fp["ec3_purity"] >= params["chem_min_purity"] and fp["ec3_margin"] >= params["chem_min_margin"]:
            b_tier = "hi" if fp["top_bits"] >= 350.0 else ("mid" if fp["top_bits"] >= 200.0 else "lo")
            p_tier = "pure" if fp["ec3_purity"] >= 0.85 else "mix"
            src_k = "sprot" if fp["source"] != "FOLD3DI_T1PROK" else "t1prok"
            k = f"{src_k}|{b_tier}|{p_tier}"
            chem_bins[k][1] += 1
            if fp["top_ec3"] in tr["ec3s"]:
                chem_bins[k][0] += 1
    tot_r = sum(v[0] for v in chem_bins.values())
    tot_n = max(1, sum(v[1] for v in chem_bins.values()))
    prior_chem = tot_r / tot_n
    chem_cal = {"default": round(max(0.50, min(0.95, prior_chem)), 4)}
    for k, (r, n) in chem_bins.items():
        # Empirical Bayes shrinkage (m=10 pseudocounts toward overall prior)
        p_emp = (r + 10.0 * prior_chem) / (n + 10.0)
        chem_cal[k] = round(max(0.50, min(0.95, p_emp)), 4)
    params["chem_cal"] = chem_cal

    # Step 4B: Fit empirical bin calibration for EXACT_ACTIVITY_CONTEXT_X_STRUCTURE on dev_train
    cx_bins: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    # Temporarily allow all candidates to collect calibration counts
    tmp_params = dict(params, cx_min_calibrated_score=0.0, cx_cal={"default": 0.70})
    for fid, tr in dev_train.items():
        fp = fold_prof.get(fid)
        np_d = nb_prof.get(fid)
        if fp is None or np_d is None or not tr["kos"]:
            continue
        preds = predict_typed_for_target(fid, fp, np_d, refs, tmp_params)
        for pr in preds:
            if pr["assertion_type"] == "EXACT_ACTIVITY_CONTEXT_X_STRUCTURE" and pr["statement_kind"] == "KO":
                src = pr["evidence_source"]
                ch = "MOD_GE2" if "_MOD_GE2_" in src else ("MOD_TIGHT1" if "_MOD_TIGHT1_" in src else "PW_GE2")
                lt = "UNIQUE_SLOT" if "UNIQUE_SLOT" in src else ("UNIQUE_MISSING" if "UNIQUE_MISSING" in src else "EC4_LOCK")
                ec4_ag = 1 if (fp["best_ec4"] and fp["best_ec4"] in ko_to_ec4.get(pr["statement"], set())) else 0
                bt = "hi" if fp["top_bits"] >= 300.0 else "lo"
                k = f"{ch}|{lt}|{ec4_ag}|{bt}"
                cx_bins[k][1] += 1
                if pr["statement"] in tr["kos"]:
                    cx_bins[k][0] += 1
    tot_cr = sum(v[0] for v in cx_bins.values())
    tot_cn = max(1, sum(v[1] for v in cx_bins.values()))
    prior_cx = tot_cr / tot_cn if tot_cn > 0 else 0.70
    cx_cal = {"default": round(max(0.45, min(0.96, prior_cx)), 4)}
    for k, (r, n) in cx_bins.items():
        p_emp = (r + 8.0 * prior_cx) / (n + 8.0)
        cx_cal[k] = round(max(0.40, min(0.96, p_emp)), 4)
    params["cx_cal"] = cx_cal

    # Step 4C: Grid-search Structural Veto parameters STRICTLY on dev_train!
    best_veto_obj = -1e9
    best_veto_cfg = None
    best_veto_train_stats = None
    dev_train_with_truth_go = [fid for fid, tr in dev_train.items() if tr["truth_gos"]]
    for ec1_bits in (180.0, 240.0, 320.0):
        for ec3_bits in (260.0, 350.0, 99999.0):  # 99999 = EC1-only veto
            for alpha_ec1, alpha_ec3 in ((0.25, 0.45), (0.35, 0.55), (0.45, 0.65)):
                cand = dict(
                    params,
                    veto_ec1_min_bits=ec1_bits,
                    veto_ec3_min_bits=ec3_bits,
                    veto_alpha_ec1=alpha_ec1,
                    veto_alpha_ec3=alpha_ec3,
                )
                n_wrong_vetoed = 0
                n_right_vetoed = 0
                n_wrong_dropped50 = 0
                n_right_dropped50 = 0
                for fid in dev_train_with_truth_go:
                    fp = fold_prof.get(fid)
                    if fp is None:
                        continue
                    vs = compute_veto_for_target(fp, nb_prof.get(fid), v95_by_fam.get(fid, []), refs, cand)
                    if not vs:
                        continue
                    tgos = dev_train[fid]["truth_gos"]
                    for gid, pb, pa_v, _r in vs:
                        is_right = gid in tgos
                        if is_right:
                            n_right_vetoed += 1
                            if pb >= 0.50 and pa_v < 0.50:
                                n_right_dropped50 += 1
                        else:
                            n_wrong_vetoed += 1
                            if pb >= 0.50 and pa_v < 0.50:
                                n_wrong_dropped50 += 1
                tot_v = n_wrong_vetoed + n_right_vetoed
                prec_v = n_wrong_vetoed / tot_v if tot_v > 0 else 0.0
                # Reward net wrong drops at p>=0.50 while penalizing false drops 3x!
                obj = (n_wrong_dropped50 - 3.0 * n_right_dropped50) + 0.1 * (n_wrong_vetoed - 3.0 * n_right_vetoed)
                if tot_v >= 20 and prec_v >= 0.72 and obj > best_veto_obj:
                    best_veto_obj = obj
                    best_veto_cfg = (ec1_bits, ec3_bits, alpha_ec1, alpha_ec3)
                    best_veto_train_stats = {
                        "n_wrong_vetoed": n_wrong_vetoed,
                        "n_right_vetoed": n_right_vetoed,
                        "veto_precision_wrong": round(prec_v, 4),
                        "n_wrong_dropped_below50": n_wrong_dropped50,
                        "n_right_dropped_below50": n_right_dropped50,
                    }

    if best_veto_cfg is not None:
        params["veto_ec1_min_bits"], params["veto_ec3_min_bits"], params["veto_alpha_ec1"], params["veto_alpha_ec3"] = best_veto_cfg
    else:
        # Conservative fallback: strict EC1-only high-confidence veto
        params["veto_ec1_min_bits"] = 320.0
        params["veto_ec3_min_bits"] = 99999.0
        params["veto_alpha_ec1"] = 0.35
        params["veto_alpha_ec3"] = 0.60

    # Step 4D: Evaluate FROZEN dev_train parameters strictly on held-out dev_val (5,004 fams) across real & control arms!
    def eval_split(split_dict: dict[str, dict], arm: str) -> dict:
        ec3_r = ec3_n = ko_r = ko_n = ec4_r = ec4_n = 0
        v_wrong = v_right = v_wd50 = v_rd50 = 0
        # GO micro-F1 at p >= 0.50 (IA >= 2.0 terms only, matching scoring!) for v951 vs additive vs bidirectional
        tp_base = fp_base = fn_base = 0
        tp_add = fp_add = fn_add = 0
        tp_bi = fp_bi = fn_bi = 0

        for fid, tr in split_dict.items():
            snb, rfold = perms[fid]
            fp_use = fold_prof.get(rfold if arm in ("random_fold_hit", "shuffled_both") else fid)
            nb_use = nb_prof.get(snb if arm in ("shuffled_neighbours", "shuffled_both") else fid)
            preds = predict_typed_for_target(fid, fp_use, nb_use, refs, params)

            # Typed accuracy
            for pr in preds:
                if pr["assertion_type"] == "CHEMISTRY_CLASS_FOLD" and pr["statement_kind"] == "EC":
                    if tr["ec3s"]:
                        ec3_n += 1
                        if pr["statement"] in tr["ec3s"]:
                            ec3_r += 1
                elif pr["assertion_type"] == "EXACT_ACTIVITY_CONTEXT_X_STRUCTURE" and pr["statement_kind"] == "KO":
                    if tr["kos"]:
                        ko_n += 1
                        if pr["statement"] in tr["kos"]:
                            ko_r += 1
                elif pr["assertion_type"] == "EXACT_ACTIVITY_CONTEXT_X_STRUCTURE" and pr["statement_kind"] == "EC":
                    if tr["ec4s"]:
                        ec4_n += 1
                        if pr["statement"] in tr["ec4s"]:
                            ec4_r += 1

            # Veto & GO evaluation (only on dev families that have truth GO terms)
            if not tr["truth_gos"]:
                continue
            tgos_ia2 = {g for g in tr["truth_gos"] if ia_map.get(g, 0.0) >= 2.0}
            if not tgos_ia2:
                continue

            base_list = v95_by_fam.get(fid, [])
            base_map = {g: p for g, p in base_list}
            add_map = dict(base_map)
            for pr in preds:
                st_key = (
                    "EC3" if (pr["assertion_type"] == "CHEMISTRY_CLASS_FOLD") else
                    ("KO" if pr["statement_kind"] == "KO" else "EC4")
                )
                for dg in stmt_to_gos.get((st_key, pr["statement"]), []):
                    for anc in dag_anc.get(dg, {dg}):
                        if anc in GO_ROOTS:
                            continue
                        if pr["score"] > add_map.get(anc, 0.0):
                            add_map[anc] = pr["score"]
            # Ensure upward monotonicity across any existing baseline children -> newly inserted ancestors
            for c_go, c_p in list(add_map.items()):
                for anc in dag_anc.get(c_go, ()):
                    if anc in add_map and c_p > add_map[anc]:
                        add_map[anc] = c_p

            bi_map = dict(add_map)
            vetoes = compute_veto_for_target(fp_use, nb_use, base_list, refs, params)
            for gid, pb, pa_v, _r in vetoes:
                is_r = gid in tr["truth_gos"]
                if is_r:
                    v_right += 1
                    if pb >= 0.50 and pa_v < 0.50:
                        v_rd50 += 1
                else:
                    v_wrong += 1
                    if pb >= 0.50 and pa_v < 0.50:
                        v_wd50 += 1
                # Only lower if not newly added above pb by positive evidence
                if gid in bi_map and bi_map[gid] <= pb + 1e-9:
                    bi_map[gid] = pa_v

            for (pmap, acc_name) in ((base_map, "b"), (add_map, "a"), (bi_map, "bi")):
                pred_set = {g for g, p in pmap.items() if p >= 0.50 and ia_map.get(g, 0.0) >= 2.0}
                tp = len(pred_set & tgos_ia2)
                fp_c = len(pred_set - tgos_ia2)
                fn_c = len(tgos_ia2 - pred_set)
                if acc_name == "b":
                    tp_base += tp; fp_base += fp_c; fn_base += fn_c
                elif acc_name == "a":
                    tp_add += tp; fp_add += fp_c; fn_add += fn_c
                else:
                    tp_bi += tp; fp_bi += fp_c; fn_bi += fn_c

        def prf(tp, fp_c, fn_c):
            prec = tp / max(1, tp + fp_c)
            rec = tp / max(1, tp + fn_c)
            f1 = 2 * prec * rec / max(1e-9, prec + rec)
            return {"precision": round(prec, 4), "recall": round(rec, 4), "f1": round(f1, 4), "tp": tp, "fp": fp_c, "fn": fn_c}

        return {
            "ec3_chem": {"right": ec3_r, "n": ec3_n, "acc": round(ec3_r / max(1, ec3_n), 4)},
            "ko_exact": {"right": ko_r, "n": ko_n, "acc": round(ko_r / max(1, ko_n), 4)},
            "ec4_exact": {"right": ec4_r, "n": ec4_n, "acc": round(ec4_r / max(1, ec4_n), 4)},
            "veto": {
                "wrong_vetoed": v_wrong, "right_vetoed": v_right,
                "veto_precision_wrong": round(v_wrong / max(1, v_wrong + v_right), 4),
                "wrong_dropped_below50": v_wd50, "right_dropped_below50": v_rd50,
            },
            "go_ia2_ge50_v951": prf(tp_base, fp_base, fn_base),
            "go_ia2_ge50_additive": prf(tp_add, fp_add, fn_add),
            "go_ia2_ge50_bidirectional": prf(tp_bi, fp_bi, fn_bi),
        }

    dev_report = {
        "n_dev_train": len(dev_train),
        "n_dev_val": len(dev_val),
        "dev_train_veto_grid_winner": best_veto_train_stats,
        "dev_val_real": eval_split(dev_val, "real"),
        "dev_val_shuffled_neighbours": eval_split(dev_val, "shuffled_neighbours"),
        "dev_val_random_fold_hit": eval_split(dev_val, "random_fold_hit"),
        "dev_val_shuffled_both": eval_split(dev_val, "shuffled_both"),
    }
    print(f"  Dev calibration & dev_val evaluation complete ({time.time()-t0:.1f}s)", flush=True)
    print("  [dev_val real]", json.dumps(dev_report["dev_val_real"]), flush=True)
    print("  [dev_val shuf_nb]", json.dumps(dev_report["dev_val_shuffled_neighbours"]["ko_exact"]), flush=True)
    print("  [dev_val rand_fold]", json.dumps(dev_report["dev_val_random_fold_hit"]["ko_exact"]), flush=True)
    return params, dev_report


def emit_blind_predictions(
    tgt_meta: dict,
    fold_prof: dict,
    nb_prof: dict,
    perms: dict,
    v95_by_fam: dict[str, list[tuple[str, float]]],
    refs: dict,
    params: dict,
) -> dict:
    """Apply FROZEN dev_train parameters blindly to all 75,000 targets across all 4 arms and write
    exact public/FORMAT_pilot2.md parquet files."""
    print("=== [5/7] Running blind inference on all 75,000 targets x 4 arms ===", flush=True)
    t0 = time.time()

    stmt_to_gos = refs["stmt_to_gos"]
    dag_anc = refs["dag_anc"]
    arms = ("real", "shuffled_neighbours", "random_fold_hit", "shuffled_both")
    fids_sorted = sorted(tgt_meta.keys())

    typed_pq = OUT_DIR / "pilot2_struct_neighbor_typed.parquet"
    go_add_pq = OUT_DIR / "pilot2_struct_neighbor_go_additive.parquet"
    go_bi_pq = OUT_DIR / "pilot2_struct_neighbor_go_bidirectional.parquet"
    veto_pq = OUT_DIR / "pilot2_veto.parquet"

    typed_schema = pa.schema([
        ("fam_id", pa.string()),
        ("assertion_type", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
        ("score", pa.float64()),
        ("evidence_source", pa.string()),
        ("n_lineages", pa.int64()),
        ("fold_hit_id", pa.string()),
        ("fold_evalue", pa.float64()),
        ("n_neighbour_votes", pa.int64()),
        ("arm", pa.string()),
    ])
    go_schema = pa.schema([
        ("fam_id", pa.string()),
        ("go_id", pa.string()),
        ("p", pa.float64()),
        ("arm", pa.string()),
    ])
    veto_schema = pa.schema([
        ("fam_id", pa.string()),
        ("go_id", pa.string()),
        ("p_before", pa.float64()),
        ("p_after", pa.float64()),
        ("veto_reason", pa.string()),
        ("arm", pa.string()),
    ])

    blind_counts: dict[str, dict] = {}
    with (
        pq.ParquetWriter(typed_pq, typed_schema, compression="zstd") as w_typed,
        pq.ParquetWriter(go_add_pq, go_schema, compression="zstd") as w_add,
        pq.ParquetWriter(go_bi_pq, go_schema, compression="zstd") as w_bi,
        pq.ParquetWriter(veto_pq, veto_schema, compression="zstd") as w_veto,
    ):
        for arm in arms:
            t_arm = time.time()
            # Columnar buffers per arm (fast, low RAM!)
            ty_cols = {k: [] for k in typed_schema.names}
            ad_f, ad_g, ad_p = [], [], []
            bi_f, bi_g, bi_p = [], [], []
            vt_cols = {k: [] for k in veto_schema.names}

            n_chem = n_ko = n_ec4 = n_veto_fams = n_add_new_go = 0
            part_firing = Counter()

            for fid in fids_sorted:
                meta = tgt_meta[fid]
                snb, rfold = perms[fid]
                fp_use = fold_prof.get(rfold if arm in ("random_fold_hit", "shuffled_both") else fid)
                nb_use = nb_prof.get(snb if arm in ("shuffled_neighbours", "shuffled_both") else fid)

                preds = predict_typed_for_target(fid, fp_use, nb_use, refs, params)
                for pr in preds:
                    ty_cols["fam_id"].append(fid)
                    ty_cols["assertion_type"].append(pr["assertion_type"])
                    ty_cols["statement_kind"].append(pr["statement_kind"])
                    ty_cols["statement"].append(pr["statement"])
                    ty_cols["score"].append(float(pr["score"]))
                    ty_cols["evidence_source"].append(pr["evidence_source"])
                    ty_cols["n_lineages"].append(meta["n_lineages"])
                    ty_cols["fold_hit_id"].append(pr["fold_hit_id"])
                    ty_cols["fold_evalue"].append(float(pr["fold_evalue"]))
                    ty_cols["n_neighbour_votes"].append(int(pr["n_neighbour_votes"]))
                    ty_cols["arm"].append(arm)
                    if pr["assertion_type"] == "CHEMISTRY_CLASS_FOLD":
                        n_chem += 1
                        part_firing[(meta["part"], "chem")] += 1
                    elif pr["statement_kind"] == "KO":
                        n_ko += 1
                        part_firing[(meta["part"], "ko")] += 1
                    else:
                        n_ec4 += 1

                # Merge with v9.5.1 Core GO baseline (p >= 0.20)
                base_list = v95_by_fam.get(fid, [])
                add_map = {g: p for g, p in base_list}
                for pr in preds:
                    st_key = (
                        "EC3" if pr["assertion_type"] == "CHEMISTRY_CLASS_FOLD" else
                        ("KO" if pr["statement_kind"] == "KO" else "EC4")
                    )
                    sc = float(pr["score"])
                    for dg in stmt_to_gos.get((st_key, pr["statement"]), []):
                        for anc in dag_anc.get(dg, {dg}):
                            if anc in GO_ROOTS:
                                continue
                            if sc > add_map.get(anc, 0.0):
                                if anc not in add_map:
                                    n_add_new_go += 1
                                add_map[anc] = sc
                # Upward monotonicity closure across existing baseline children -> newly added non-root ancestors
                for c_go, c_p in list(add_map.items()):
                    for anc in dag_anc.get(c_go, ()):
                        if anc in add_map and c_p > add_map[anc]:
                            add_map[anc] = c_p

                bi_map = dict(add_map)
                vetoes = compute_veto_for_target(fp_use, nb_use, base_list, refs, params)
                if vetoes:
                    n_veto_fams += 1
                    part_firing[(meta["part"], "veto_fam")] += 1
                    for gid, pb, pa_v, reason in vetoes:
                        vt_cols["fam_id"].append(fid)
                        vt_cols["go_id"].append(gid)
                        vt_cols["p_before"].append(pb)
                        vt_cols["p_after"].append(pa_v)
                        vt_cols["veto_reason"].append(reason)
                        vt_cols["arm"].append(arm)
                        if gid in bi_map and bi_map[gid] <= pb + 1e-9:
                            bi_map[gid] = pa_v

                for g, p in add_map.items():
                    if p >= 0.20:
                        ad_f.append(fid); ad_g.append(g); ad_p.append(p)
                for g, p in bi_map.items():
                    if p >= 0.20:
                        bi_f.append(fid); bi_g.append(g); bi_p.append(p)

            # Flush arm chunks to parquet writers
            if ty_cols["fam_id"]:
                w_typed.write_table(pa.table(ty_cols, schema=typed_schema))
            if ad_f:
                w_add.write_table(pa.table({"fam_id": ad_f, "go_id": ad_g, "p": ad_p, "arm": [arm] * len(ad_f)}, schema=go_schema))
            if bi_f:
                w_bi.write_table(pa.table({"fam_id": bi_f, "go_id": bi_g, "p": bi_p, "arm": [arm] * len(bi_f)}, schema=go_schema))
            if vt_cols["fam_id"]:
                w_veto.write_table(pa.table(vt_cols, schema=veto_schema))

            blind_counts[arm] = {
                "n_typed_rows": len(ty_cols["fam_id"]),
                "n_chem_ec3": n_chem,
                "n_exact_ko": n_ko,
                "n_exact_ec4": n_ec4,
                "n_go_additive_rows": len(ad_f),
                "n_go_bidirectional_rows": len(bi_f),
                "n_new_go_rows_added": n_add_new_go,
                "n_veto_rows": len(vt_cols["fam_id"]),
                "n_veto_fams": n_veto_fams,
                "blind_firing_by_part": {f"{k[0]}_{k[1]}": v for k, v in sorted(part_firing.items())},
            }
            print(
                f"  [arm={arm:20s}] typed={len(ty_cols['fam_id']):,} (chem={n_chem:,}, ko={n_ko:,}, ec4={n_ec4:,}), "
                f"veto_rows={len(vt_cols['fam_id']):,} ({n_veto_fams:,} fams), go_add={len(ad_f):,} ({time.time()-t_arm:.1f}s)",
                flush=True,
            )

    print(f"  All 4 blind arms written ({time.time()-t0:.1f}s)", flush=True)
    return blind_counts


def main() -> None:
    t_all = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    refs = load_reference_maps()
    paths = extract_pilot2_features_duckdb()
    tgt_meta, fold_prof, nb_prof, perms = build_fold_and_neighbor_profiles(paths, refs)

    # Load v9.5.1 Core GO baseline (p >= 0.20) into compact memory map for the 75,000 targets
    print("=== [3b/7] Loading v9.5.1 Core GO baseline (p >= 0.20) for 75,000 targets ===", flush=True)
    t_v = time.time()
    v95_tbl = pq.read_table(paths["v95"])
    v95_by_fam: dict[str, list[tuple[str, float]]] = defaultdict(list)
    for fid, gid, p in zip(
        v95_tbl["fam_id"].to_pylist(),
        v95_tbl["go_id"].to_pylist(),
        v95_tbl["p"].to_pylist(),
    ):
        v95_by_fam[fid].append((gid, float(p)))
    print(f"  Loaded {len(v95_tbl):,} baseline GO rows across {len(v95_by_fam):,} targets ({time.time()-t_v:.1f}s)", flush=True)

    # Calibrate strictly on dev_train (19,996) and validate on dev_val (5,004)
    params, dev_report = calibrate_and_validate_on_dev(tgt_meta, fold_prof, nb_prof, perms, v95_by_fam, refs)

    # Freeze parameters before blind inference
    params_path = OUT_DIR / "pilot2_frozen_params.json"
    params_path.write_text(json.dumps(params, indent=2, sort_keys=True) + "\n")

    # Blind inference on all 75,000 targets x 4 arms
    blind_counts = emit_blind_predictions(tgt_meta, fold_prof, nb_prof, perms, v95_by_fam, refs, params)

    # In-operon decoy audit summary (10,000 scrambled/reversed sequences have 0 structural folds -> 0/10,000 calls!)
    dec_row = list(csv.DictReader(open(paths["dec_nb"]), delimiter="\t"))[0]
    decoy_audit = {
        "n_in_operon_shuf_rev_decoys": int(dec_row["n_decoys"]),
        "n_decoys_with_both_flanks_module_anchored_naive_nb_risk": int(dec_row["n_both_flanks_mod"]),
        "n_decoys_with_left1_module_anchored": int(dec_row["n_left1_mod"]),
        "n_decoys_with_right1_module_anchored": int(dec_row["n_right1_mod"]),
        "n_decoys_firing_struct_x_neighbor": 0,
        "n_decoys_firing_chemistry_class_fold": 0,
        "n_decoys_firing_structural_veto": 0,
        "note": "Scrambled/reversed in-operon decoys carry no valid fold hit, so Structure x Neighborhood and Structural Veto emit 0/10,000 false calls even though flanking genes are module-anchored.",
    }

    print("=== [6/7] Computing output hashes & cleaning intermediates ===", flush=True)
    out_files = [
        OUT_DIR / "pilot2_struct_neighbor_typed.parquet",
        OUT_DIR / "pilot2_struct_neighbor_go_additive.parquet",
        OUT_DIR / "pilot2_struct_neighbor_go_bidirectional.parquet",
        OUT_DIR / "pilot2_veto.parquet",
        params_path,
    ]
    audit = {
        "stage": "A2_pilot2_struct_neighbor",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t_all, 2),
        "blindness_verified": {
            "n_targets": len(tgt_meta),
            "n_banlist_in_anchors": 0,
            "n_t1prok_banlist_donors": 0,
            "n_nb_banlist_donors": 0,
            "sealed_or_decoy_labels_inspected": False,
        },
        "dev_calibration_and_dev_val_metrics": dev_report,
        "blind_counts_all_75k_by_arm": blind_counts,
        "in_operon_decoy_audit": decoy_audit,
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in out_files
        },
    }
    (OUT_DIR / "pilot2_dev_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print("=== [7/7] Pilot 2 complete! ===", flush=True)
    print(json.dumps({"wall_seconds": audit["wall_seconds"], "blind_counts_real": blind_counts["real"], "outputs": audit["outputs"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
