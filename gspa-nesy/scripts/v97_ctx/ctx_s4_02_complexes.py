#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S4 Step 02 (Complex Pairs & Subunits across All 3 Arms + Mandatory S4 Controls):
Implements EVERY requirement of CONTEXT_ROUND.md, public/README_s4_complexes.md, and plans/REVIEW_scorer.md:
  - Arm 1 (`arm1_spacing`): conserved same-strand overlapping / <=10 nt adjacent gene pairs across ALL 477,049 genomes
      * `arm1_spacing_real`
      * `arm1_spacing_contig_scrambled` (within-contig shuffle)
      * `arm1_spacing_genome_scrambled` (within-genome cross-contig shuffle, Change B!)
      * `arm1_adj_gap_gt50_neg` (REQUIRED second negative set: adjacent, conserved, same-strand pairs with gap > 50 nt!)
  - Arm 2 (`arm2_boltz`): ALL 9,957 existing Boltz-2 pair structures (8,457 real + 1,500 HARD_DECOY non-interacting!)
      * `arm2_boltz_real`
      * `arm2_boltz_hard_decoy`
  - Arm 3 (`arm3_combined`): pairs with BOTH conserved <=10 nt spacing AND Boltz-2 contact score (`arm3_combined_real` vs controls)
  - Mandatory label-free `s4_members_vs_sprot.parquet` (fam_id, member_id, sprot_accession, pident, qcov, scov)
    for BOTH families of EVERY pair in EVERY arm (incl. controls!), built via DIAMOND blastp against
    UniProtKB/Swiss-Prot 2026_04 prokaryotic reviewed proteins!
  - Strict S4 banlist (`public/s4_banned_accessions.tsv` 748 UniProt accessions): ANY family with a >= 50% id hit to
    any of those 748 accessions is PHYSICALLY BANNED from dev tuning AND from complex subunit donor labels!
  - Dev tuning STRICTLY on `public/s4_dev_complexes.tsv` (145 E. coli K-12 complexes, 393 proteins; positive = pair
    mapping at >=50% id & >=70% cov to two DIFFERENT proteins of ONE dev complex; negative = different dev complexes).
  - Every threshold & tier on INDEPENDENT GENERA (n_genera, Change A), single-genus marked out of headline!
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
PUB_DIR = CTX_DIR / "public"
S4_WORK = CTX_DIR / "s4_complex_subunits/work"
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
SPROT_FAA_GZ = REFS_V96 / "uniprot_sprot_2026_04_prok_label_free.faa.gz"
DUCKDB = "/project/k10018/sw/bin/duckdb"
DIAMOND = "/project/k10018/sw/envs/diamond-2.1.11/bin/diamond"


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
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / d
    return (round(max(0.0, c - h), 4), round(min(1.0, c + h), 4))


def main() -> None:
    t0 = time.time()
    S4_WORK.mkdir(parents=True, exist_ok=True)
    shm = Path(f"/dev/shm/ctx_s4_02_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)
    ddb_tmp = shm / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Extract ALL Arm 1 (real, contig_scrambled, genome_scrambled, gap_gt50_neg), Arm 2 (Boltz 9,957), & Arm 3 pairs
        print("=== [S4 1/5] Extracting Arm 1 (<=10nt + 3 controls), Arm 2 (9,957 Boltz), and Arm 3 (combined) pairs ===", flush=True)
        raw_pairs_pq = shm / "s4_all_arm_pairs_raw.parquet"
        uniq_fams_tsv = shm / "s4_all_pair_fams.tsv"

        sql_p = f"""
SET threads = 128;
SET memory_limit = '300GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fv AS SELECT fam_int, fam_id FROM read_parquet('{SHARED}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE boltz AS SELECT * FROM read_parquet('{S4_WORK}/s4_v81_boltz10k_canonical.parquet');

-- Arm 1 real: conserved <=10 nt same-strand adjacent pairs (keep >= 2 genera for headline + sample >= 3 lineages single-genus!)
-- Note: keep ALL pairs with n_genera_overlap_le10 >= 2 (or n_lineages_overlap_le10 >= 5 for single-genus audit!)
CREATE TEMP TABLE arm1_real AS
SELECT
    LEAST(va.fam_id, vb.fam_id) AS fam_a,
    GREATEST(va.fam_id, vb.fam_id) AS fam_b,
    'arm1_spacing_real' AS arm,
    g.n_genera_overlap_le10 AS n_genera,
    g.n_families_tax_overlap_le10 AS n_families_tax,
    g.n_phyla_overlap_le10 AS n_phyla,
    g.n_lineages_overlap_le10 AS n_lineages,
    g.n_genera_overlap_neg AS n_genera_overlap_neg,
    g.n_lineages_overlap_neg AS n_lineages_overlap_neg,
    g.mean_gap_bp_adj_ss AS mean_gap_bp,
    GREATEST(COALESCE(g.frac_a_5p_of_b, 0.5), 1.0 - COALESCE(g.frac_a_5p_of_b, 0.5))::FLOAT AS dir_consistency,
    g.n_genera_gap_gt50 AS n_genera_gap_gt50
FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet') g
INNER JOIN fv va ON g.fam_a = va.fam_int
INNER JOIN fv vb ON g.fam_b = vb.fam_int
WHERE g.n_genera_overlap_le10 >= 2 OR g.n_lineages_overlap_le10 >= 5;

-- Arm 1 contig_scrambled (exact same filter!)
CREATE TEMP TABLE arm1_cscr AS
SELECT
    LEAST(va.fam_id, vb.fam_id) AS fam_a,
    GREATEST(va.fam_id, vb.fam_id) AS fam_b,
    'arm1_spacing_contig_scrambled' AS arm,
    g.n_genera_overlap_le10 AS n_genera,
    g.n_families_tax_overlap_le10 AS n_families_tax,
    g.n_phyla_overlap_le10 AS n_phyla,
    g.n_lineages_overlap_le10 AS n_lineages,
    g.n_genera_overlap_neg AS n_genera_overlap_neg,
    g.n_lineages_overlap_neg AS n_lineages_overlap_neg,
    g.mean_gap_bp_adj_ss AS mean_gap_bp,
    GREATEST(COALESCE(g.frac_a_5p_of_b, 0.5), 1.0 - COALESCE(g.frac_a_5p_of_b, 0.5))::FLOAT AS dir_consistency,
    g.n_genera_gap_gt50 AS n_genera_gap_gt50
FROM read_parquet('{SHARED}/neighbour_graph_3arm_contig_scrambled.parquet') g
INNER JOIN fv va ON g.fam_a = va.fam_int
INNER JOIN fv vb ON g.fam_b = vb.fam_int
WHERE g.n_genera_overlap_le10 >= 2 OR g.n_lineages_overlap_le10 >= 5;

-- Arm 1 genome_scrambled (exact same filter!)
CREATE TEMP TABLE arm1_gscr AS
SELECT
    LEAST(va.fam_id, vb.fam_id) AS fam_a,
    GREATEST(va.fam_id, vb.fam_id) AS fam_b,
    'arm1_spacing_genome_scrambled' AS arm,
    g.n_genera_overlap_le10 AS n_genera,
    g.n_families_tax_overlap_le10 AS n_families_tax,
    g.n_phyla_overlap_le10 AS n_phyla,
    g.n_lineages_overlap_le10 AS n_lineages,
    g.n_genera_overlap_neg AS n_genera_overlap_neg,
    g.n_lineages_overlap_neg AS n_lineages_overlap_neg,
    g.mean_gap_bp_adj_ss AS mean_gap_bp,
    GREATEST(COALESCE(g.frac_a_5p_of_b, 0.5), 1.0 - COALESCE(g.frac_a_5p_of_b, 0.5))::FLOAT AS dir_consistency,
    g.n_genera_gap_gt50 AS n_genera_gap_gt50
FROM read_parquet('{SHARED}/neighbour_graph_3arm_genome_scrambled.parquet') g
INNER JOIN fv va ON g.fam_a = va.fam_int
INNER JOIN fv vb ON g.fam_b = vb.fam_int
WHERE g.n_genera_overlap_le10 >= 2 OR g.n_lineages_overlap_le10 >= 5;

-- Arm 1 REQUIRED SECOND NEGATIVE SET (REVIEW_scorer.md): adjacent, conserved, same-strand pairs with gap > 50 nt
-- (and zero <=10 nt overlap/tight-spacing conservation, mean_gap_bp > 50!)
CREATE TEMP TABLE arm1_gapgt50 AS
SELECT
    LEAST(va.fam_id, vb.fam_id) AS fam_a,
    GREATEST(va.fam_id, vb.fam_id) AS fam_b,
    'arm1_adj_gap_gt50_neg' AS arm,
    g.n_genera_gap_gt50 AS n_genera,
    g.n_families_tax_gap_gt50 AS n_families_tax,
    g.n_phyla_gap_gt50 AS n_phyla,
    g.n_lineages_gap_gt50 AS n_lineages,
    0::INTEGER AS n_genera_overlap_neg,
    0::INTEGER AS n_lineages_overlap_neg,
    g.mean_gap_bp_adj_ss AS mean_gap_bp,
    GREATEST(COALESCE(g.frac_a_5p_of_b, 0.5), 1.0 - COALESCE(g.frac_a_5p_of_b, 0.5))::FLOAT AS dir_consistency,
    g.n_genera_gap_gt50 AS n_genera_gap_gt50
FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet') g
INNER JOIN fv va ON g.fam_a = va.fam_int
INNER JOIN fv vb ON g.fam_b = vb.fam_int
WHERE g.n_genera_gap_gt50 >= 2 AND g.n_genera_overlap_le10 = 0 AND COALESCE(g.mean_gap_bp_adj_ss, 0) > 50.0;

-- Join real neighbour graph onto ALL 9,957 Boltz pairs (for Arm 2 + Arm 3!)
CREATE TEMP TABLE real_graph_id AS
SELECT LEAST(va.fam_id, vb.fam_id) AS fam_a, GREATEST(va.fam_id, vb.fam_id) AS fam_b,
       g.n_genera_overlap_le10, g.n_families_tax_overlap_le10, g.n_phyla_overlap_le10,
       g.n_lineages_overlap_le10, g.n_genera_overlap_neg, g.n_lineages_overlap_neg,
       g.mean_gap_bp_adj_ss, g.n_genera_gap_gt50,
       GREATEST(COALESCE(g.frac_a_5p_of_b, 0.5), 1.0 - COALESCE(g.frac_a_5p_of_b, 0.5))::FLOAT AS dir_consistency
FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet') g
INNER JOIN fv va ON g.fam_a = va.fam_int
INNER JOIN fv vb ON g.fam_b = vb.fam_int
WHERE LEAST(va.fam_id, vb.fam_id) IN (SELECT fam_a FROM boltz)
  AND GREATEST(va.fam_id, vb.fam_id) IN (SELECT fam_b FROM boltz);

CREATE TEMP TABLE arm2_and_3 AS
SELECT
    b.fam_a, b.fam_b,
    CASE WHEN b.is_hard_decoy THEN 'arm2_boltz_hard_decoy' ELSE 'arm2_boltz_real' END AS arm,
    COALESCE(rg.n_genera_overlap_le10, 0)::INTEGER AS n_genera,
    COALESCE(rg.n_families_tax_overlap_le10, 0)::INTEGER AS n_families_tax,
    COALESCE(rg.n_phyla_overlap_le10, b.n_phyla_boltz)::SMALLINT AS n_phyla,
    COALESCE(rg.n_lineages_overlap_le10, 0)::INTEGER AS n_lineages,
    COALESCE(rg.n_genera_overlap_neg, 0)::INTEGER AS n_genera_overlap_neg,
    COALESCE(rg.n_lineages_overlap_neg, 0)::INTEGER AS n_lineages_overlap_neg,
    rg.mean_gap_bp_adj_ss AS mean_gap_bp,
    rg.dir_consistency,
    COALESCE(rg.n_genera_gap_gt50, 0)::INTEGER AS n_genera_gap_gt50,
    b.cohort AS boltz_cohort,
    b.iptm::FLOAT AS boltz_iptm,
    b.complex_iplddt::FLOAT AS boltz_complex_iplddt,
    b.ptm::FLOAT AS boltz_ptm,
    b.confidence::FLOAT AS boltz_confidence,
    b.n_paired_msa::INTEGER AS boltz_n_paired_msa
FROM boltz b
LEFT JOIN real_graph_id rg ON b.fam_a = rg.fam_a AND b.fam_b = rg.fam_b
UNION ALL
-- Arm 3 combined: Boltz pairs that ALSO pass <=10 nt conserved spacing (n_genera_overlap_le10 >= 2)
SELECT
    b.fam_a, b.fam_b,
    CASE WHEN b.is_hard_decoy THEN 'arm3_combined_hard_decoy' ELSE 'arm3_combined_real' END AS arm,
    rg.n_genera_overlap_le10::INTEGER AS n_genera,
    rg.n_families_tax_overlap_le10::INTEGER AS n_families_tax,
    rg.n_phyla_overlap_le10::SMALLINT AS n_phyla,
    rg.n_lineages_overlap_le10::INTEGER AS n_lineages,
    rg.n_genera_overlap_neg::INTEGER AS n_genera_overlap_neg,
    rg.n_lineages_overlap_neg::INTEGER AS n_lineages_overlap_neg,
    rg.mean_gap_bp_adj_ss AS mean_gap_bp,
    rg.dir_consistency,
    rg.n_genera_gap_gt50::INTEGER AS n_genera_gap_gt50,
    b.cohort AS boltz_cohort,
    b.iptm::FLOAT AS boltz_iptm,
    b.complex_iplddt::FLOAT AS boltz_complex_iplddt,
    b.ptm::FLOAT AS boltz_ptm,
    b.confidence::FLOAT AS boltz_confidence,
    b.n_paired_msa::INTEGER AS boltz_n_paired_msa
FROM boltz b
INNER JOIN real_graph_id rg ON b.fam_a = rg.fam_a AND b.fam_b = rg.fam_b
WHERE rg.n_genera_overlap_le10 >= 2;

COPY (
    SELECT fam_a, fam_b, arm, n_genera, n_families_tax, n_phyla, n_lineages,
           n_genera_overlap_neg, n_lineages_overlap_neg, mean_gap_bp, dir_consistency, n_genera_gap_gt50,
           CAST(NULL AS VARCHAR) AS boltz_cohort, CAST(NULL AS FLOAT) AS boltz_iptm,
           CAST(NULL AS FLOAT) AS boltz_complex_iplddt, CAST(NULL AS FLOAT) AS boltz_ptm,
           CAST(NULL AS FLOAT) AS boltz_confidence, CAST(NULL AS INTEGER) AS boltz_n_paired_msa
    FROM (
        SELECT * FROM arm1_real
        UNION ALL SELECT * FROM arm1_cscr
        UNION ALL SELECT * FROM arm1_gscr
        UNION ALL SELECT * FROM arm1_gapgt50
    )
    UNION ALL
    SELECT * FROM arm2_and_3
) TO '{raw_pairs_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Collect EVERY unique fam_id appearing in ANY S4 pair (across all arms) PLUS all complex donors
COPY (
    SELECT DISTINCT fam_id FROM (
        SELECT fam_a AS fam_id FROM read_parquet('{raw_pairs_pq}')
        UNION ALL SELECT fam_b AS fam_id FROM read_parquet('{raw_pairs_pq}')
        UNION ALL SELECT DISTINCT fam_id FROM read_parquet('{SHARED}/donor_labels_complex_subunits.parquet')
    ) ORDER BY fam_id
) TO '{uniq_fams_tsv}' (HEADER false);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_p.encode(), check=True)
        pair_fams = {line.strip() for line in open(uniq_fams_tsv) if line.strip()}
        print(f"  Extracted all-arm pairs; unique families for Swiss-Prot DIAMOND: {len(pair_fams):,} ({time.time()-t0:.1f}s)", flush=True)

        # 2. Extract rep sequences in O(1) from catalog_reps_multi.faa & run DIAMOND blastp (>=50% id) vs Swiss-Prot 2026_04 prok!
        print("=== [S4 2/5] Running label-free DIAMOND (>=50% id) vs UniProtKB/Swiss-Prot 2026_04 prokaryotic reviewed ===", flush=True)
        idx_tbl = pq.read_table(SHARED / "catalog_reps_md5_index.parquet", columns=["fam_id", "faa_offset"])
        q_faa = shm / "s4_queries.faa"
        offsets_to_read = []
        for fid, off in zip(idx_tbl["fam_id"].to_pylist(), idx_tbl["faa_offset"].to_pylist()):
            if fid in pair_fams:
                offsets_to_read.append((off, fid))
        offsets_to_read.sort()
        n_q = 0
        with open(SHARED / "catalog_reps_multi.faa", "rb") as fin, open(q_faa, "wb", buffering=16 << 20) as fout:
            for off, fid in offsets_to_read:
                fin.seek(off)
                h = fin.readline()
                s = fin.readline()
                fout.write(h)
                fout.write(s)
                n_q += 1
        print(f"  Pulled {n_q:,} / {len(pair_fams):,} rep sequences in O(1) ({time.time()-t0:.1f}s)", flush=True)

        sprot_dmnd = shm / "sprot_2026_04_prok.dmnd"
        subprocess.run([DIAMOND, "makedb", "--in", str(SPROT_FAA_GZ), "-d", str(sprot_dmnd), "--threads", "64", "--quiet"], check=True)
        dmnd_out = shm / "s4_vs_sprot.tsv"
        subprocess.run([
            DIAMOND, "blastp",
            "-q", str(q_faa),
            "-d", str(sprot_dmnd),
            "-o", str(dmnd_out),
            "--threads", "128",
            "--sensitive",
            "--id", "50",
            "--max-target-seqs", "25",
            "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp",
            "--quiet",
        ], check=True)
        print(f"  DIAMOND vs Swiss-Prot finished ({time.time()-t0:.1f}s)", flush=True)

        # Write label-free s4_members_vs_sprot.parquet (keeping ALL >=50% id hits for scorer!)
        s4_sprot_pq = S4_WORK / "s4_members_vs_sprot.parquet"
        sql_sp = f"""
SET threads = 64;
COPY (
    SELECT
        qseqid::VARCHAR AS fam_id,
        qseqid::VARCHAR AS member_id,
        sseqid::VARCHAR AS sprot_accession,
        pident::FLOAT AS pident,
        qcovhsp::FLOAT AS qcov,
        scovhsp::FLOAT AS scov
    FROM read_csv('{dmnd_out}', delim='\t', header=false,
                  columns={{'qseqid':'VARCHAR','sseqid':'VARCHAR','pident':'FLOAT','qcovhsp':'FLOAT','scovhsp':'FLOAT'}})
    WHERE pident >= 50.0
    ORDER BY fam_id, pident DESC, sprot_accession
) TO '{s4_sprot_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_sp.encode(), check=True)

        # 3. Enforce S4 BANNED ACCESSIONS (748 accessions in public/s4_banned_accessions.tsv) + banlist_all_165902!
        print("=== [S4 3/5] Enforcing S4 banned accessions & evaluating strictly on public/s4_dev_complexes.tsv ===", flush=True)
        banned_accs = set()
        with open(PUB_DIR / "s4_banned_accessions.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                banned_accs.add(r["uniprot_accession"].strip())

        dev_cpx_prots: dict[str, set[str]] = defaultdict(set)  # uniprot_acc -> set of complex_ac
        dev_cpx_members: dict[str, set[str]] = {}
        with open(PUB_DIR / "s4_dev_complexes.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cac = r["complex_ac"].strip()
                mems = {m.strip() for m in r["members"].split("|") if m.strip()}
                dev_cpx_members[cac] = mems
                for m in mems:
                    dev_cpx_prots[m].add(cac)

        ban_all = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())
        sp_tbl = pq.read_table(s4_sprot_pq)
        s4_banned_fams: set[str] = set(ban_all)
        fam_to_dev_accs: dict[str, set[str]] = defaultdict(set)

        for fid, acc, pid, qc, sc in zip(
            sp_tbl["fam_id"].to_pylist(), sp_tbl["sprot_accession"].to_pylist(),
            sp_tbl["pident"].to_pylist(), sp_tbl["qcov"].to_pylist(), sp_tbl["scov"].to_pylist(),
        ):
            if pid >= 50.0 and acc in banned_accs:
                s4_banned_fams.add(fid)
            if pid >= 50.0 and qc >= 70.0 and sc >= 70.0 and acc in dev_cpx_prots:
                fam_to_dev_accs[fid].add(acc)

        # Remove any family that ALSO hit a banned accession from dev_accs!
        for fid in list(fam_to_dev_accs.keys()):
            if fid in s4_banned_fams:
                del fam_to_dev_accs[fid]

        print(f"  S4 banned families (>=50% id to 748 banned accs + 165,902 banlist): {len(s4_banned_fams):,}; clean dev-complex mapped fams: {len(fam_to_dev_accs):,}", flush=True)

        # Evaluate EVERY arm strictly on s4_dev_complexes.tsv!
        ptbl = pq.read_table(raw_pairs_pq)
        pa_l = ptbl["fam_a"].to_pylist()
        pb_l = ptbl["fam_b"].to_pylist()
        arm_l = ptbl["arm"].to_pylist()
        ng_l = ptbl["n_genera"].to_pylist()
        nf_l = ptbl["n_families_tax"].to_pylist()
        np_l = ptbl["n_phyla"].to_pylist()
        nl_l = ptbl["n_lineages"].to_pylist()
        ng_neg_l = ptbl["n_genera_overlap_neg"].to_pylist()
        nl_neg_l = ptbl["n_lineages_overlap_neg"].to_pylist()
        gap_l = ptbl["mean_gap_bp"].to_pylist()
        dir_l = ptbl["dir_consistency"].to_pylist()
        bc_l = ptbl["boltz_cohort"].to_pylist()
        bi_l = ptbl["boltz_iptm"].to_pylist()
        bl_l = ptbl["boltz_complex_iplddt"].to_pylist()
        bp_l = ptbl["boltz_ptm"].to_pylist()
        bm_l = ptbl["boltz_n_paired_msa"].to_pylist()

        def assign_pair_tier(arm: str, ng: int, ng_neg: int, gap: float | None, dirc: float | None, iptm: float | None, iplddt: float | None) -> tuple[str, float]:
            if arm.startswith("arm1_"):
                if ng <= 1:
                    return "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE", 0.20
                if ng_neg >= 5 and (dirc or 0.0) >= 0.90:
                    return "T1_OVERLAP_NEG_GE5GEN", 0.85
                if ng >= 10 and (dirc or 0.0) >= 0.90:
                    return "T2_TIGHT_LE10NT_GE10GEN", 0.75
                if ng >= 3:
                    return "T3_TIGHT_LE10NT_3TO9GEN", 0.55
                return "T4_TIGHT_LE10NT_2GEN", 0.40
            elif arm.startswith("arm2_"):
                ip = float(iptm or 0.0)
                il = float(iplddt or 0.0)
                if ip >= 0.80 and il >= 0.75:
                    return "T1_BOLTZ_IPTM80_IPLDDT75", 0.90
                if ip >= 0.70 and il >= 0.70:
                    return "T2_BOLTZ_IPTM70_IPLDDT70", 0.75
                if ip >= 0.60:
                    return "T3_BOLTZ_IPTM60", 0.55
                return "T4_BOLTZ_LOW", 0.20
            else:
                # arm3_combined
                ip = float(iptm or 0.0)
                il = float(iplddt or 0.0)
                if ng <= 1:
                    return "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE", 0.25
                if ip >= 0.75 and il >= 0.70 and ng >= 3:
                    return "T1_COMBINED_STRONG", 0.92
                if ip >= 0.60 and il >= 0.65 and ng >= 2:
                    return "T2_COMBINED_MODERATE", 0.80
                return "T3_COMBINED_WEAK", 0.45

        dev_eval = defaultdict(lambda: [0, 0])  # (arm, tier) -> [n_same_dev_cpx, n_both_mapped_dev]
        dev_pos_pairs_recalled = defaultdict(set)
        arm_tier_counts = Counter()

        tiers_out = []
        scores_out = []
        is_sg_out = []
        for fa, fb, arm, ng, ng_neg, gap, dirc, iptm, iplddt in zip(
            pa_l, pb_l, arm_l, ng_l, ng_neg_l, gap_l, dir_l, bi_l, bl_l
        ):
            ng_i = int(ng or 0)
            tr, sc = assign_pair_tier(arm, ng_i, int(ng_neg or 0), gap, dirc, iptm, iplddt)
            tiers_out.append(tr)
            scores_out.append(sc)
            is_sg_out.append(arm.startswith(("arm1_", "arm3_")) and ng_i <= 1)
            arm_tier_counts[(arm, tr)] += 1

            # Check dev complex match (strictly non-banned families mapped to s4_dev_complexes.tsv!)
            da = fam_to_dev_accs.get(fa)
            db = fam_to_dev_accs.get(fb)
            if da and db:
                # Check if there exists two DIFFERENT proteins (u in da, v in db, u != v) in the SAME complex
                same = False
                for u in da:
                    cu = dev_cpx_prots[u]
                    for v in db:
                        if u != v and (cu & dev_cpx_prots[v]):
                            same = True
                            pair_uv = (u, v) if u < v else (v, u)
                            dev_pos_pairs_recalled[(arm, tr)].add(pair_uv)
                            break
                    if same:
                        break
                # Only count pairs where u != v (not paralogous hits to the exact same single subunit!)
                if da != db or len(da) > 1:
                    dev_eval[(arm, tr)][0] += int(same)
                    dev_eval[(arm, tr)][1] += 1

        # Compute Laplace-smoothed stated error per (arm_prefix, tier) from dev!
        tier_err_map = {}
        dev_eval_report = {}
        for (arm, tr), (pos, tot) in sorted(dev_eval.items()):
            err = round((tot - pos + 1.0) / (tot + 2.0), 4)
            if arm in ("arm1_spacing_real", "arm2_boltz_real", "arm3_combined_real"):
                tier_err_map[tr] = err
            dev_eval_report[f"{arm}|{tr}"] = {
                "dev_same_complex": pos,
                "dev_both_mapped": tot,
                "dev_precision": round(pos / tot, 4) if tot else None,
                "dev_ci95": wilson_ci(pos, tot),
                "n_unique_dev_prot_pairs_recalled": len(dev_pos_pairs_recalled[(arm, tr)]),
                "stated_error_dev": err,
            }

        stated_err_out = [float(tier_err_map.get(t, 0.50)) for t in tiers_out]

        # 4. Write s4_complex_pairs.parquet
        print("=== [S4 4/5] Writing s4_complex_pairs.parquet and generating s4_complex_subunits.parquet ===", flush=True)
        out_pairs_pq = S4_WORK / "s4_complex_pairs.parquet"
        pq.write_table(pa.table({
            "fam_a": pa.array(pa_l, type=pa.string()),
            "fam_b": pa.array(pb_l, type=pa.string()),
            "stratum_a": pa.array([f[0] for f in pa_l], type=pa.string()),
            "stratum_b": pa.array([f[0] for f in pb_l], type=pa.string()),
            "arm": pa.array(arm_l, type=pa.string()),
            "assertion_type": pa.array(["COMPLEX_PAIR"] * len(pa_l), type=pa.string()),
            "statement": pa.array([f"forms a complex with {fb}" for fb in pb_l], type=pa.string()),
            "n_genera": pa.array([int(x or 0) for x in ng_l], type=pa.int32()),
            "n_families_tax": pa.array([int(x or 0) for x in nf_l], type=pa.int32()),
            "n_phyla": pa.array([int(x or 0) for x in np_l], type=pa.int16()),
            "n_lineages": pa.array([int(x or 0) for x in nl_l], type=pa.int32()),
            "n_genera_overlap_neg": pa.array([int(x or 0) for x in ng_neg_l], type=pa.int32()),
            "mean_gap_bp": pa.array(gap_l, type=pa.float32()),
            "dir_consistency": pa.array(dir_l, type=pa.float32()),
            "is_single_genus": pa.array(is_sg_out, type=pa.bool_()),
            "boltz_cohort": pa.array(bc_l, type=pa.string()),
            "boltz_iptm": pa.array(bi_l, type=pa.float32()),
            "boltz_complex_iplddt": pa.array(bl_l, type=pa.float32()),
            "boltz_ptm": pa.array(bp_l, type=pa.float32()),
            "boltz_n_paired_msa": pa.array(bm_l, type=pa.int32()),
            "score": pa.array(scores_out, type=pa.float32()),
            "tier": pa.array(tiers_out, type=pa.string()),
            "stated_error_dev": pa.array(stated_err_out, type=pa.float32()),
        }), out_pairs_pq, compression="zstd")

        # 5. Subunit transfer ("subunit of complex X") strictly from non-banned partners (NOT IN s4_banned_fams!)
        ban_s4_tsv = shm / "s4_ban_fams.tsv"
        with open(ban_s4_tsv, "wt") as f:
            f.write("fam_id\n")
            for fid in sorted(s4_banned_fams):
                f.write(f"{fid}\n")

        out_sub_pq = S4_WORK / "s4_complex_subunits.parquet"
        sub_sum_tsv = shm / "s4_sub_summary.tsv"
        sql_sub = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';

CREATE TEMP TABLE s4_ban AS SELECT fam_id FROM read_csv('{ban_s4_tsv}', delim='\t', header=true);
CREATE TEMP TABLE donors_cx AS
SELECT fam_id, statement_kind, statement
FROM read_parquet('{SHARED}/donor_labels_complex_subunits.parquet')
WHERE fam_id NOT IN (SELECT fam_id FROM s4_ban);

-- Label-permuted complex donors
CREATE TEMP TABLE cx_perm_map AS
WITH u AS (SELECT DISTINCT fam_id FROM donors_cx),
     o AS (SELECT fam_id, ROW_NUMBER() OVER (ORDER BY fam_id) AS rn FROM u),
     s AS (SELECT fam_id AS new_fid, ROW_NUMBER() OVER (ORDER BY hash(fam_id, 2026121104::BIGINT), fam_id) AS rn FROM u)
SELECT o.fam_id AS old_fid, s.new_fid FROM o JOIN s ON o.rn = s.rn;

CREATE TEMP TABLE donors_cx_perm AS
SELECT m.new_fid AS fam_id, d.statement_kind, d.statement
FROM donors_cx d INNER JOIN cx_perm_map m ON d.fam_id = m.old_fid;

CREATE TEMP TABLE dir_pairs AS
SELECT fam_a AS fam_id, fam_b AS partner_fam_id, arm, n_genera, n_families_tax, n_phyla, n_lineages,
       mean_gap_bp, is_single_genus, boltz_iptm, score, tier, stated_error_dev
FROM read_parquet('{out_pairs_pq}')
WHERE tier NOT IN ('T4_BOLTZ_LOW', 'T3_COMBINED_WEAK')
UNION ALL
SELECT fam_b AS fam_id, fam_a AS partner_fam_id, arm, n_genera, n_families_tax, n_phyla, n_lineages,
       mean_gap_bp, is_single_genus, boltz_iptm, score, tier, stated_error_dev
FROM read_parquet('{out_pairs_pq}')
WHERE tier NOT IN ('T4_BOLTZ_LOW', 'T3_COMBINED_WEAK');

CREATE TEMP TABLE seq_base AS SELECT fam_id, top_v95_cc_go, n_v95_cc_ia2_ge50 FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet');

COPY (
    WITH real_and_ctrl AS (
        SELECT p.*, d.statement_kind, d.statement
        FROM dir_pairs p INNER JOIN donors_cx d ON p.partner_fam_id = d.fam_id
        WHERE p.fam_id != p.partner_fam_id
        UNION ALL
        SELECT p.fam_id, p.partner_fam_id,
               CASE WHEN p.arm = 'arm1_spacing_real' THEN 'arm1_spacing_label_permuted'
                    WHEN p.arm = 'arm2_boltz_real' THEN 'arm2_boltz_label_permuted'
                    ELSE 'arm3_combined_label_permuted' END AS arm,
               p.n_genera, p.n_families_tax, p.n_phyla, p.n_lineages, p.mean_gap_bp, p.is_single_genus,
               p.boltz_iptm, p.score, p.tier, p.stated_error_dev,
               dp.statement_kind, dp.statement
        FROM dir_pairs p INNER JOIN donors_cx_perm dp ON p.partner_fam_id = dp.fam_id
        WHERE p.arm IN ('arm1_spacing_real', 'arm2_boltz_real', 'arm3_combined_real')
          AND p.fam_id != p.partner_fam_id
    ),
    ranked AS (
        SELECT
            r.fam_id, substr(r.fam_id, 1, 1) AS stratum, r.partner_fam_id, r.arm,
            'COMPLEX_SUBUNIT' AS assertion_type, r.statement_kind, r.statement,
            r.n_genera, r.n_families_tax, r.n_phyla, r.n_lineages, r.mean_gap_bp, r.is_single_genus,
            r.boltz_iptm, r.score, r.tier, r.stated_error_dev,
            ROW_NUMBER() OVER (PARTITION BY r.fam_id, r.arm, r.statement_kind ORDER BY r.score DESC, r.n_genera DESC, r.statement ASC)::SMALLINT AS rank_for_fam,
            (b.fam_id IS NOT NULL) AS is_banned
        FROM real_and_ctrl r
        LEFT JOIN s4_ban b ON r.fam_id = b.fam_id
    )
    SELECT
        rk.fam_id, rk.stratum, rk.partner_fam_id, rk.arm, rk.assertion_type, rk.statement_kind, rk.statement,
        rk.rank_for_fam, rk.n_genera, rk.n_families_tax, rk.n_phyla, rk.n_lineages, rk.mean_gap_bp, rk.is_single_genus,
        rk.boltz_iptm, rk.score, rk.tier, rk.stated_error_dev,
        CASE WHEN rk.is_banned THEN NULL WHEN sb.top_v95_cc_go IS NOT NULL THEN sb.top_v95_cc_go ELSE 'none' END AS seq_only_call,
        CASE WHEN rk.is_banned THEN 'REDACTED_EVAL_SET'
             WHEN sb.n_v95_cc_ia2_ge50 IS NULL OR sb.n_v95_cc_ia2_ge50 = 0 THEN 'new'
             WHEN rk.statement_kind = 'GO_CC_COMPLEX' AND sb.top_v95_cc_go = rk.statement THEN 'confirms'
             ELSE 'more_specific' END AS seq_comparison
    FROM ranked rk
    LEFT JOIN seq_base sb ON (NOT rk.is_banned) AND rk.fam_id = sb.fam_id
    WHERE rk.rank_for_fam <= 5
) TO '{out_sub_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, statement_kind, tier, is_single_genus,
           COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{out_sub_pq}')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{sub_sum_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_sub.encode(), check=True)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "n_s4_banned_fams_total": len(s4_banned_fams),
            "n_clean_dev_complex_mapped_fams": len(fam_to_dev_accs),
            "pair_counts_by_arm_and_tier": {f"{k[0]}|{k[1]}": v for k, v in sorted(arm_tier_counts.items())},
            "dev_complex_portal_eval_by_arm_tier": dev_eval_report,
            "subunit_transfer_summary": list(csv.DictReader(open(sub_sum_tsv), delimiter="\t")),
            "outputs": {
                "s4_complex_pairs.parquet": {"bytes": out_pairs_pq.stat().st_size, "sha256": sha256_file(out_pairs_pq)},
                "s4_complex_subunits.parquet": {"bytes": out_sub_pq.stat().st_size, "sha256": sha256_file(out_sub_pq)},
                "s4_members_vs_sprot.parquet": {"bytes": s4_sprot_pq.stat().st_size, "sha256": sha256_file(s4_sprot_pq)},
            },
        }
        with open(S4_WORK / "s4_02_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print("=== S4 DEV COMPLEX PORTAL PRECISION BY ARM & TIER ===", flush=True)
        for k, v in dev_eval_report.items():
            print(f"  {k:55s}: {v['dev_same_complex']:4d}/{v['dev_both_mapped']:4d} = {v['dev_precision']} (uniq_pairs={v['n_unique_dev_prot_pairs_recalled']})", flush=True)
        print(f"=== DONE S4 in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(shm, ignore_errors=True)


if __name__ == "__main__":
    main()
