#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S5 Step 02 (Phylogenetically & Source-Collection Corrected CMH + Held-Out-Phyla Replication):
Runs across ALL 477,049 joinable catalog genomes (zero subsampling) and ALL 4 label domains:
  - HABITAT_BIOME (34 curated biomes across 253,053 habitat-labelled genomes)
  - HABITAT_EXTREME (7 micront_extremes flags across 38,139 genomes)
  - TRAIT_BACDIVE_ENZYME (all 115 BacDive enzyme assays joined to gtdb_r232 GCF_*; exact power reported for every assay)
  - TRAIT_PROTRAITS_CARBON (all 50 ProTraits carbon-source assays joined to gtdb_r232 GCF_*; exact power reported)

Enforces ALL CONTEXT_ROUND.md & REVIEW_scorer.md requirements:
  1. Primary CMH strata = (genus_id, source_db, comp_bin) [and secondary = (family_id, source_db, comp_bin)],
     controlling simultaneously for shared ancestry (within-genus), source collection (gtdb/spire/mgnify/atb/eq),
     and CheckM completeness tier!
  2. Reports BOTH naive `uncorrected` AND `phylo_corrected` (stratified CMH) side by side!
  3. Headline habitat associations MUST hold inside >= 2 independent source collections (`n_source_dbs_supporting >= 2`)
     AND across >= 2 discordant genera (`is_single_genus = (n_discordant_genera <= 1)` excluded from headline)!
  4. Held-out-phyla replication: exact balanced 50/50 phylum split (`phylum_half == 0` vs `1`), reporting
     independent replication `log_or_half0/1`, `p_half0/1`, and `replicated_in_heldout_lineages`!
  5. Controls through the EXACT same CMH + replication code:
       - `phylo_corrected_clade_permuted` & `uncorrected_clade_permuted`: permute habitat/trait labels uniformly
         STRICTLY within each (genus_id, source_db, comp_bin) stratum (preserving exact stratum marginals!).
       - `label_permuted`: permute family presence rows across families matched by genus-count decile!
  6. Per-stratum reporting (F, G, P, E separated) + Rule 2 seq comparison redacted on all 165,902 banned families.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy import sparse, stats

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
S5_WORK = CTX_DIR / "s5_habitat_traits/work"
DUCKDB = "/project/k10018/sw/bin/duckdb"

UNCLASSIFIED_BIOMES = {"gtdb_unclassified", "atb_isolate", "spire_unclassified", "unclassified", "", "null", "NA"}
BIOME_GROUPS_EXTRA = {
    "desert-combined": {"empty-quarter-desert", "desert-arid", "terrestrial_desert"},
    "chicken-gut-combined": {"chicken-avian-gut", "chicken-gut"},
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def comp_bin(c: float) -> str:
    if c is None or c < 0:
        return "unassessed"
    if c >= 90.0:
        return "comp_ge90"
    if c >= 70.0:
        return "comp_70_90"
    return "comp_lt70"


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return out


def compute_cmh_vectorized(
    X_csr: sparse.csr_matrix,
    y_col: np.ndarray,
    stratum_id: np.ndarray,
    genus_id_arr: np.ndarray,
    phylum_id_arr: np.ndarray,
    phylum_half_arr: np.ndarray,
    source_id_arr: np.ndarray,
    fam_idx_subset: np.ndarray,
    min_discordant_strata: int = 3,
    min_discordant_genera: int = 2,
    p_cut: float = 1e-3,
    min_abs_log_or: float = 0.5,
) -> dict[str, np.ndarray] | None:
    """Exact vectorized Cochran-Mantel-Haenszel + uncorrected log-OR + held-out-phyla & multi-source replication."""
    # Valid columns where y_col in {0, 1}
    valid_cols = np.flatnonzero((y_col == 0) | (y_col == 1))
    if len(valid_cols) < 20:
        return None

    yv = y_col[valid_cols]
    sv = stratum_id[valid_cols]
    gv = genus_id_arr[valid_cols]
    pv = phylum_id_arr[valid_cols]
    hv = phylum_half_arr[valid_cols]
    srcv = source_id_arr[valid_cols]

    # Identify discordant strata (containing BOTH y=1 and y=0)
    uniq_s, inv_s = np.unique(sv, return_inverse=True)
    n_s = len(uniq_s)
    n1_s = np.bincount(inv_s, weights=(yv == 1).astype(np.float64), minlength=n_s)
    n0_s = np.bincount(inv_s, weights=(yv == 0).astype(np.float64), minlength=n_s)
    disc_mask_s = (n1_s >= 1) & (n0_s >= 1)
    disc_s_indices = np.flatnonzero(disc_mask_s)
    if len(disc_s_indices) < min_discordant_strata:
        return None

    # Map valid columns to compact discordant strata 0..K-1
    s_remap = np.full(n_s, -1, dtype=np.int32)
    s_remap[disc_s_indices] = np.arange(len(disc_s_indices), dtype=np.int32)
    col_k = s_remap[inv_s]
    keep_c = col_k >= 0
    disc_cols = valid_cols[keep_c]
    ck = col_k[keep_c]
    cy = yv[keep_c]
    cg = gv[keep_c]
    cp = pv[keep_c]
    ch = hv[keep_c]
    csrc = srcv[keep_c]
    K = len(disc_s_indices)

    # Stratum-level metadata (each stratum is within 1 genus, 1 phylum, 1 phylum_half, 1 source_db)
    s_n1 = n1_s[disc_s_indices]
    s_n0 = n0_s[disc_s_indices]
    s_n = s_n1 + s_n0
    s_genus = np.zeros(K, dtype=np.int32)
    s_phylum = np.zeros(K, dtype=np.int32)
    s_half = np.zeros(K, dtype=np.int8)
    s_src = np.zeros(K, dtype=np.int16)
    s_genus[ck] = cg
    s_phylum[ck] = cp
    s_half[ck] = ch
    s_src[ck] = csrc

    if len(np.unique(s_genus)) < min_discordant_genera:
        return None

    # Build sparse indicator matrices M_pos (n_disc_cols x K) and M_neg (n_disc_cols x K)
    n_dc = len(disc_cols)
    pos_m = cy == 1
    neg_m = cy == 0
    M_pos = sparse.csc_matrix(
        (np.ones(int(pos_m.sum()), dtype=np.float32), (np.flatnonzero(pos_m), ck[pos_m])),
        shape=(n_dc, K),
    )
    M_neg = sparse.csc_matrix(
        (np.ones(int(neg_m.sum()), dtype=np.float32), (np.flatnonzero(neg_m), ck[neg_m])),
        shape=(n_dc, K),
    )

    # Slice X_csr to discordant columns ONLY
    X_disc = X_csr[:, disc_cols]
    # Sparse GEMM: A[f, k] = count of (fam=1, y=1) in stratum k; B[f, k] = count of (fam=1, y=0) in stratum k
    A = (X_disc @ M_pos).tocsr()
    B = (X_disc @ M_neg).tocsr()
    # Union of nonzero (f, k) pairs where fam is present in stratum k (if fam is absent in stratum k, a=b=0 -> 0 contribution to CMH!)
    AB = (A + B).tocsr()
    n_fams = X_csr.shape[0]

    # Uncorrected totals across ALL valid columns (for side-by-side uncorrected log-OR!)
    X_val = X_csr[:, valid_cols]
    tot_pos_all = float((yv == 1).sum())
    tot_neg_all = float((yv == 0).sum())
    fam_pos_all = np.asarray(X_val @ (yv == 1).astype(np.float32)).ravel().astype(np.float64)
    fam_neg_all = np.asarray(X_val @ (yv == 0).astype(np.float32)).ravel().astype(np.float64)

    # Exact row-wise CMH across nonzero (f, k) entries in pure NumPy (vectorized over nnz!)
    # Extract aligned a_vals, b_vals at AB.nonzero()
    rows_nz, cols_nz = AB.nonzero()
    if len(rows_nz) == 0:
        return None
    a_v = np.asarray(A[rows_nz, cols_nz]).ravel().astype(np.float64)
    b_v = np.asarray(B[rows_nz, cols_nz]).ravel().astype(np.float64)
    m_v = a_v + b_v  # total fam=1 in stratum k
    n1_v = s_n1[cols_nz]
    n0_v = s_n0[cols_nz]
    n_v = s_n[cols_nz]
    c_v = n1_v - a_v  # fam=0, y=1
    d_v = n0_v - b_v  # fam=0, y=0
    # Informative stratum for family f: family must vary within stratum (0 < m_v < n_v)!
    inf = (m_v > 0) & (m_v < n_v)
    if not inf.any():
        return None

    r_inf = rows_nz[inf]
    k_inf = cols_nz[inf]
    a_i = a_v[inf]; b_i = b_v[inf]; c_i = c_v[inf]; d_i = d_v[inf]
    m_i = m_v[inf]; n1_i = n1_v[inf]; n0_i = n0_v[inf]; n_i = n_v[inf]

    # Exact CMH per-stratum terms
    E_i = m_i * n1_i / n_i
    V_i = m_i * (n_i - m_i) * n1_i * n0_i / (n_i * n_i * (n_i - 1.0))
    diff_i = a_i - E_i
    num_or_i = a_i * d_i / n_i
    den_or_i = b_i * c_i / n_i
    pos_dir_i = (diff_i > 0).astype(np.float64)

    # Aggregate across strata per family via np.bincount!
    n_inf_strata = np.bincount(r_inf, minlength=n_fams)
    sum_diff = np.bincount(r_inf, weights=diff_i, minlength=n_fams)
    sum_var = np.bincount(r_inf, weights=V_i, minlength=n_fams)
    sum_num_or = np.bincount(r_inf, weights=num_or_i, minlength=n_fams)
    sum_den_or = np.bincount(r_inf, weights=den_or_i, minlength=n_fams)
    sum_pos_dir = np.bincount(r_inf, weights=pos_dir_i, minlength=n_fams)

    # Quick candidate pre-filter: >= min_discordant_strata informative strata & sum_var > 0
    z_all = np.zeros(n_fams, dtype=np.float64)
    ok_v = (n_inf_strata >= min_discordant_strata) & (sum_var > 1e-9)
    z_all[ok_v] = sum_diff[ok_v] / np.sqrt(sum_var[ok_v])
    p_all = np.ones(n_fams, dtype=np.float64)
    p_all[ok_v] = 2.0 * stats.norm.sf(np.abs(z_all[ok_v]))

    # Compute BH-FDR across ALL tested families (ok_v) — 100% honest multiple-testing denominator!
    tested_idx = np.flatnonzero(ok_v)
    if len(tested_idx) == 0:
        return None
    q_tested = bh_fdr(p_all[tested_idx])
    q_all = np.ones(n_fams, dtype=np.float64)
    q_all[tested_idx] = q_tested

    # Haldane-corrected CMH log-OR
    log_or_cmh = np.log((sum_num_or + 0.5) / (sum_den_or + 0.5))
    # Approximate SE(log OR_cmh) via Z = log_or / se -> se ≈ |log_or / Z| (clamped sensibly)
    se_log_or = np.where(np.abs(z_all) > 1e-6, np.abs(log_or_cmh / z_all), 9.99)

    # Keep candidates with p < p_cut and |log_or_cmh| >= min_abs_log_or (and positive OR for association statements,
    # keeping negative too? Keep BOTH signs or positive enrichment! Let's keep positive enrichment OR > 1 AND report
    # top negative too? "associated with habitat/trait X" = enriched [log_or > 0]; keep log_or_cmh >= min_abs_log_or!)
    cand_mask = ok_v & (p_all <= p_cut) & (log_or_cmh >= min_abs_log_or)
    cand_rows = np.flatnonzero(cand_mask)
    if len(cand_rows) == 0:
        return None

    # Now compute EXACT per-candidate counts: distinct discordant genera, phyla, held-out phylum halves, & source_dbs!
    cand_lookup = np.full(n_fams, -1, dtype=np.int32)
    cand_lookup[cand_rows] = np.arange(len(cand_rows), dtype=np.int32)
    ci_edge = cand_lookup[r_inf]
    ec_mask = ci_edge >= 0
    ec_c = ci_edge[ec_mask]
    ec_k = k_inf[ec_mask]
    ec_diff = diff_i[ec_mask]
    ec_var = V_i[ec_mask]
    ec_num = num_or_i[ec_mask]
    ec_den = den_or_i[ec_mask]

    n_cand = len(cand_rows)
    h0_diff = np.zeros(n_cand, dtype=np.float64); h0_var = np.zeros(n_cand, dtype=np.float64)
    h1_diff = np.zeros(n_cand, dtype=np.float64); h1_var = np.zeros(n_cand, dtype=np.float64)
    h0_num = np.zeros(n_cand, dtype=np.float64); h0_den = np.zeros(n_cand, dtype=np.float64)
    h1_num = np.zeros(n_cand, dtype=np.float64); h1_den = np.zeros(n_cand, dtype=np.float64)

    ec_half = s_half[ec_k]
    m0 = ec_half == 0
    m1 = ec_half == 1
    np.add.at(h0_diff, ec_c[m0], ec_diff[m0]); np.add.at(h0_var, ec_c[m0], ec_var[m0])
    np.add.at(h1_diff, ec_c[m1], ec_diff[m1]); np.add.at(h1_var, ec_c[m1], ec_var[m1])
    np.add.at(h0_num, ec_c[m0], ec_num[m0]); np.add.at(h0_den, ec_c[m0], ec_den[m0])
    np.add.at(h1_num, ec_c[m1], ec_num[m1]); np.add.at(h1_den, ec_c[m1], ec_den[m1])

    # Distinct genera, phyla, per-half genera, and per-source-db Z-scores for each candidate
    ec_gen = s_genus[ec_k]
    ec_phy = s_phylum[ec_k]
    ec_src = s_src[ec_k]

    gen_sets = [set() for _ in range(n_cand)]
    phy_sets = [set() for _ in range(n_cand)]
    h0_gen_sets = [set() for _ in range(n_cand)]
    h1_gen_sets = [set() for _ in range(n_cand)]
    src_stats: list[dict[int, list[float]]] = [defaultdict(lambda: [0.0, 0.0, 0]) for _ in range(n_cand)]

    for ci, ge, ph, hf, sr, df, vr in zip(ec_c.tolist(), ec_gen.tolist(), ec_phy.tolist(), ec_half.tolist(), ec_src.tolist(), ec_diff.tolist(), ec_var.tolist()):
        gen_sets[ci].add(ge)
        phy_sets[ci].add(ph)
        if hf == 0:
            h0_gen_sets[ci].add(ge)
        else:
            h1_gen_sets[ci].add(ge)
        st = src_stats[ci][sr]
        st[0] += df
        st[1] += vr
        st[2] += 1

    n_disc_genera = np.array([len(s) for s in gen_sets], dtype=np.int32)
    n_disc_phyla = np.array([len(s) for s in phy_sets], dtype=np.int16)
    n_h0_genera = np.array([len(s) for s in h0_gen_sets], dtype=np.int32)
    n_h1_genera = np.array([len(s) for s in h1_gen_sets], dtype=np.int32)

    n_src_tested = np.zeros(n_cand, dtype=np.int8)
    n_src_supporting = np.zeros(n_cand, dtype=np.int8)
    for ci in range(n_cand):
        nt = 0
        ns = 0
        for sr, (sd, sv_i, cnt_i) in src_stats[ci].items():
            if sv_i > 1e-9 and cnt_i >= 2:
                nt += 1
                z_s = sd / math.sqrt(sv_i)
                if z_s >= 1.96:  # positive replication at p < 0.05 inside that source collection!
                    ns += 1
        n_src_tested[ci] = nt
        n_src_supporting[ci] = ns

    # Held-out-phyla replication: stronger half = discovery, weaker half = held-out replication!
    z0 = np.where(h0_var > 1e-9, h0_diff / np.sqrt(np.maximum(h0_var, 1e-12)), 0.0)
    z1 = np.where(h1_var > 1e-9, h1_diff / np.sqrt(np.maximum(h1_var, 1e-12)), 0.0)
    lor0 = np.log((h0_num + 0.5) / (h0_den + 0.5))
    lor1 = np.log((h1_num + 0.5) / (h1_den + 0.5))
    # Held-out half is whichever half has smaller |Z| (conservative symmetric cross-half replication!)
    h0_stronger = np.abs(z0) >= np.abs(z1)
    z_held = np.where(h0_stronger, z1, z0)
    lor_held = np.where(h0_stronger, lor1, lor0)
    p_held = 2.0 * stats.norm.sf(np.abs(z_held))
    replicated = (z0 >= 2.576) & (z1 >= 2.576) & (n_h0_genera >= 2) & (n_h1_genera >= 2)

    # Uncorrected log-OR (Haldane corrected)
    fp = fam_pos_all[cand_rows]
    fn = fam_neg_all[cand_rows]
    ap_c = tot_pos_all - fp
    an_c = tot_neg_all - fn
    lor_uncorr = np.log(((fp + 0.5) * (an_c + 0.5)) / ((fn + 0.5) * (ap_c + 0.5)))

    return {
        "n_fams_tested": np.array([len(tested_idx)], dtype=np.int64),
        "fam_int": fam_idx_subset[cand_rows],
        "n_discordant_strata": n_inf_strata[cand_rows].astype(np.int32),
        "n_discordant_genera": n_disc_genera,
        "n_phyla_supporting": n_disc_phyla,
        "n_source_dbs_tested": n_src_tested,
        "n_source_dbs_supporting": n_src_supporting,
        "log_or_uncorrected": lor_uncorr.astype(np.float32),
        "log_or_cmh": log_or_cmh[cand_rows].astype(np.float32),
        "se_log_or_cmh": se_log_or[cand_rows].astype(np.float32),
        "z_cmh": z_all[cand_rows].astype(np.float32),
        "p_cmh": p_all[cand_rows].astype(np.float64),
        "q_cmh": q_all[cand_rows].astype(np.float64),
        "frac_clades_positive": (sum_pos_dir[cand_rows] / np.maximum(n_inf_strata[cand_rows], 1)).astype(np.float32),
        "log_or_heldout_lineages": lor_held.astype(np.float32),
        "p_heldout_lineages": p_held.astype(np.float64),
        "replicated_in_heldout_lineages": replicated,
    }


def permute_within_strata(y_col: np.ndarray, stratum_id: np.ndarray, seed: int) -> np.ndarray:
    """Exact within-stratum permutation of binary labels y_col ∈ {0, 1}, preserving exact (n1_s, n0_s) in every stratum!"""
    rng = np.random.default_rng(seed)
    out = y_col.copy()
    valid = np.flatnonzero((y_col == 0) | (y_col == 1))
    if len(valid) == 0:
        return out
    sv = stratum_id[valid]
    order = np.argsort(sv, kind="mergesort")
    v_ord = valid[order]
    s_ord = sv[order]
    breaks = np.r_[0, np.flatnonzero(s_ord[1:] != s_ord[:-1]) + 1, len(s_ord)]
    for b0, b1 in zip(breaks[:-1], breaks[1:]):
        if b1 - b0 <= 1:
            continue
        idxs = v_ord[b0:b1]
        vals = out[idxs]
        if vals.min() != vals.max():
            out[idxs] = rng.permutation(vals)
    return out


def main() -> None:
    t0 = time.time()
    S5_WORK.mkdir(parents=True, exist_ok=True)
    ddb_tmp = S5_WORK / f"_tmp_ddb_{int(time.time())}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        print("=== [S5 1/4] Loading genome metadata, habitat/extreme/trait tables, and building sparse CSR presence matrix ===", flush=True)
        # 1. Load metadata with completeness bins
        gmeta = pq.read_table(SHARED / "lineage_and_habitat_477k.parquet", columns=[
            "g_idx", "genome_id", "source_db", "lineage_idx", "genus_idx", "family_idx",
            "phylum_idx", "phylum_norm", "biome_harmonized", "micront_extremes", "completeness",
        ])
        s5_sp = pq.read_table(S5_WORK / "s5_genomes_habitats_splits.parquet", columns=["g_idx", "phylum_half"])
        half_by_g = dict(zip(s5_sp["g_idx"].to_pylist(), s5_sp["phylum_half"].to_pylist()))

        n_g = gmeta.num_rows
        g_idx_arr = np.array(gmeta["g_idx"].to_pylist(), dtype=np.int32)
        assert np.array_equal(g_idx_arr, np.arange(n_g, dtype=np.int32)), "g_idx must be 0..477049"

        src_list = gmeta["source_db"].to_pylist()
        uniq_src = sorted(set(src_list))
        src_map = {s: i for i, s in enumerate(uniq_src)}
        src_id_g = np.array([src_map[s] for s in src_list], dtype=np.int16)

        lin_g = np.array(gmeta["lineage_idx"].to_pylist(), dtype=np.int32)
        gen_g = np.array(gmeta["genus_idx"].to_pylist(), dtype=np.int32)
        famtax_g = np.array(gmeta["family_idx"].to_pylist(), dtype=np.int32)
        phy_g = np.array(gmeta["phylum_idx"].to_pylist(), dtype=np.int32)
        half_g = np.array([half_by_g[i] for i in range(n_g)], dtype=np.int8)
        comp_g = [comp_bin(c) for c in gmeta["completeness"].to_pylist()]
        comp_uniq = sorted(set(comp_g))
        comp_map = {c: i for i, c in enumerate(comp_uniq)}
        comp_id_g = np.array([comp_map[c] for c in comp_g], dtype=np.int8)
        biomes_g = gmeta["biome_harmonized"].to_pylist()
        ext_g = gmeta["micront_extremes"].to_pylist()

        # Composite primary stratum ID: (genus_idx, source_db, comp_bin)
        # Secondary stratum ID: (family_idx, source_db, comp_bin)
        strat_genus_g = (gen_g.astype(np.int64) * 32 + src_id_g.astype(np.int64) * 4 + comp_id_g.astype(np.int64))
        strat_fam_g = (famtax_g.astype(np.int64) * 32 + src_id_g.astype(np.int64) * 4 + comp_id_g.astype(np.int64))

        # Collapse clones to ONE representative genome per (lineage_idx, source_db, comp_bin, biome_harmonized)
        # for habitat/extreme tests so 5,000 E. coli strains never inflate CMH sample size!
        # Wait: keep exact g_idx for BacDive/ProTraits (strain-level assays on gtdb_r232!).
        hab_rep_cols = []
        seen_lscb: set[tuple] = set()
        for gi in range(n_g):
            b = biomes_g[gi] or "unclassified"
            if b in UNCLASSIFIED_BIOMES:
                continue
            key = (int(lin_g[gi]), int(src_id_g[gi]), int(comp_id_g[gi]), b)
            if key not in seen_lscb:
                seen_lscb.add(key)
                hab_rep_cols.append(gi)
        hab_rep_cols_arr = np.array(hab_rep_cols, dtype=np.int32)
        print(f"  Curated habitat genomes: {sum((b or '') not in UNCLASSIFIED_BIOMES for b in biomes_g):,} -> species-lineage-source-comp reps: {len(hab_rep_cols_arr):,}", flush=True)

        # Build sparse CSR matrix X_all of shape (n_elig_fams, 477050) for all families with n_genera >= 3!
        # (Families in <= 2 genera cannot satisfy >= 3 discordant strata across >= 2 genera!)
        edges_pq = ddb_tmp / "s5_elig_edges.parquet"
        sql_edges = f"""
SET threads = 128;
SET memory_limit = '300GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE elig_fams AS
SELECT
    ROW_NUMBER() OVER (ORDER BY fs.fam_int) - 1 AS row_id,
    fs.fam_int,
    fv.fam_id,
    fs.n_lineages,
    fs.n_genera,
    fs.n_phyla
FROM read_parquet('{SHARED}/fam_lineage_stats.parquet') fs
INNER JOIN read_parquet('{SHARED}/fam_vocab_all_multi.parquet') fv ON fs.fam_int = fv.fam_int
WHERE fs.n_genera >= 3;

COPY (SELECT * FROM elig_fams ORDER BY row_id) TO '{ddb_tmp}/elig_fams.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT e.row_id::INTEGER AS row_id, p.g_idx::INTEGER AS g_idx
    FROM read_parquet('{SHARED}/fam_genome_presence_s5.parquet') p
    INNER JOIN elig_fams e ON p.fam_int = e.fam_int
    ORDER BY e.row_id, p.g_idx
) TO '{edges_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_edges.encode(), check=True)
        ef = pq.read_table(ddb_tmp / "elig_fams.parquet")
        n_ef = ef.num_rows
        ef_fam_int = np.array(ef["fam_int"].to_pylist(), dtype=np.int32)
        ef_fam_id = ef["fam_id"].to_pylist()
        ef_n_lin = np.array(ef["n_lineages"].to_pylist(), dtype=np.int32)
        ef_n_gen = np.array(ef["n_genera"].to_pylist(), dtype=np.int32)

        ed = pq.read_table(edges_pq)
        r_arr = ed["row_id"].to_numpy(zero_copy_only=False)
        c_arr = ed["g_idx"].to_numpy(zero_copy_only=False)
        X_all = sparse.csr_matrix(
            (np.ones(len(r_arr), dtype=np.float32), (r_arr, c_arr)),
            shape=(n_ef, n_g),
        )
        del ed, r_arr, c_arr
        print(f"  Built sparse CSR X_all: shape={X_all.shape}, nnz={X_all.nnz:,} ({time.time()-t0:.1f}s)", flush=True)

        # Build genus-decile permutation map for `label_permuted` control!
        rng_lp = np.random.default_rng(2026121155)
        dec_order = np.argsort(ef_n_gen, kind="mergesort")
        fam_perm_idx = np.arange(n_ef, dtype=np.int32)
        dec_chunks = np.array_split(dec_order, 10)
        for ch in dec_chunks:
            fam_perm_idx[ch] = rng_lp.permutation(ch)

        # 2. Define ALL targets across all 4 domains
        # A. HABITAT_BIOME (restricted to hab_rep_cols_arr!)
        hab_biomes = [biomes_g[i] for i in hab_rep_cols_arr]
        b_cnt = Counter(hab_biomes)
        b_phy = defaultdict(set)
        for gi, b in zip(hab_rep_cols_arr, hab_biomes):
            b_phy[b].add(int(phy_g[gi]))
        biome_targets: dict[str, set[str]] = {
            b: {b} for b, c in sorted(b_cnt.items()) if c >= 300 and len(b_phy[b]) >= 5
        }
        biome_targets.update(BIOME_GROUPS_EXTRA)

        # B. HABITAT_EXTREME (restricted to hab_rep_cols_arr!)
        extreme_tokens = ["thermal", "cold_cryo", "anaerobic", "hypersaline", "alkaline", "acidic", "arid"]

        # C & D. TRAIT_BACDIVE_ENZYME & TRAIT_PROTRAITS_CARBON (exact strain-level genomes!)
        mt = pq.read_table(S5_WORK / "s5_measured_traits_by_genome.parquet")
        trait_by_key: dict[tuple[str, str], dict[int, int]] = defaultdict(dict)
        for gi, dk, tl, tv in zip(
            mt["g_idx"].to_pylist(), mt["domain_kind"].to_pylist(),
            mt["target_label"].to_pylist(), mt["trait_val"].to_pylist(),
        ):
            trait_by_key[(dk, tl)][int(gi)] = int(tv)

        # Build target list: (domain_kind, target_label, y_full_vec [len n_g; -1=NA, 0=neg, 1=pos], min_disc_strata, min_disc_gen)
        targets_spec: list[tuple[str, str, np.ndarray, int, int]] = []
        hab_mask_vec = np.full(n_g, -1, dtype=np.int8)
        hab_mask_vec[hab_rep_cols_arr] = 0

        for bname, bset in sorted(biome_targets.items()):
            y = hab_mask_vec.copy()
            pos_idx = [gi for gi in hab_rep_cols_arr if biomes_g[gi] in bset]
            y[pos_idx] = 1
            targets_spec.append(("HABITAT_BIOME", bname, y, 5, 3))

        for et in extreme_tokens:
            y = hab_mask_vec.copy()
            pos_idx = []
            for gi in hab_rep_cols_arr:
                raw = ext_g[gi] or ""
                if not raw:
                    continue
                toks = set(t.strip() for t in raw.split(";") if t.strip())
                if (et == "arid" and ("arid" in toks or "hyperarid" in toks)) or (et in toks):
                    pos_idx.append(gi)
            y[pos_idx] = 1
            targets_spec.append(("HABITAT_EXTREME", et, y, 5, 3))

        trait_power_audit = []
        for (dk, tl), gmap in sorted(trait_by_key.items()):
            npos = sum(1 for v in gmap.values() if v == 1)
            nneg = sum(1 for v in gmap.values() if v == 0)
            y = np.full(n_g, -1, dtype=np.int8)
            for gi, v in gmap.items():
                y[gi] = v
            # Count discordant genera for power audit
            valid_g = np.array(list(gmap.keys()), dtype=np.int32)
            gen_pos = {int(gen_g[gi]) for gi, v in gmap.items() if v == 1}
            gen_neg = {int(gen_g[gi]) for gi, v in gmap.items() if v == 0}
            n_disc_gen = len(gen_pos & gen_neg)
            trait_power_audit.append({
                "domain_kind": dk, "target_label": tl,
                "n_matched_pos": npos, "n_matched_neg": nneg,
                "n_discordant_genera": n_disc_gen,
                "tested": bool(npos >= 10 and nneg >= 10 and n_disc_gen >= 2),
            })
            if npos >= 10 and nneg >= 10 and n_disc_gen >= 2:
                targets_spec.append((dk, tl, y, 2, 2))

        print(f"=== [S5 2/4] Running exact CMH + held-out-phyla + multi-source + controls across {len(targets_spec)} targets ({time.time()-t0:.1f}s) ===", flush=True)

        # Output parquet writer
        out_pq = S5_WORK / "s5_habitat_traits_predictions.parquet"
        out_schema = pa.schema([
            ("fam_id", pa.string()),
            ("stratum", pa.string()),
            ("arm", pa.string()),
            ("assertion_type", pa.string()),
            ("domain_kind", pa.string()),
            ("target_label", pa.string()),
            ("statement", pa.string()),
            ("strat_rank", pa.string()),
            ("n_lineages_fam", pa.int32()),
            ("n_genera_fam", pa.int32()),
            ("n_discordant_strata", pa.int32()),
            ("n_discordant_genera", pa.int32()),
            ("is_single_genus", pa.bool_()),
            ("n_phyla_supporting", pa.int16()),
            ("n_source_dbs_tested", pa.int8()),
            ("n_source_dbs_supporting", pa.int8()),
            ("log_or_uncorrected", pa.float32()),
            ("log_or_cmh", pa.float32()),
            ("se_log_or_cmh", pa.float32()),
            ("z_cmh", pa.float32()),
            ("p_cmh", pa.float64()),
            ("q_cmh", pa.float64()),
            ("frac_clades_positive", pa.float32()),
            ("log_or_heldout_lineages", pa.float32()),
            ("p_heldout_lineages", pa.float64()),
            ("replicated_in_heldout_lineages", pa.bool_()),
            ("tier", pa.string()),
        ])
        writer = pq.ParquetWriter(out_pq, out_schema, compression="zstd")

        # Map fam_int -> row index in ef arrays
        fi_to_row = {int(fi): idx for idx, fi in enumerate(ef_fam_int.tolist())}

        summary_counts = Counter()
        per_target_summary = []

        def emit_result(res: dict[str, np.ndarray] | None, arm: str, dk: str, tl: str, strat_rank: str, permute_fams: bool = False) -> int:
            if res is None:
                return 0
            fints = res["fam_int"]
            n_r = len(fints)
            if n_r == 0:
                return 0
            row_idxs = np.array([fi_to_row[int(fi)] for fi in fints], dtype=np.int32)
            if permute_fams:
                row_idxs = fam_perm_idx[row_idxs]
            fids = [ef_fam_id[i] for i in row_idxs]
            strats = [f[0] for f in fids]
            nlin_f = ef_n_lin[row_idxs]
            ngen_f = ef_n_gen[row_idxs]

            ndg = res["n_discordant_genera"]
            nphy = res["n_phyla_supporting"]
            nsrc = res["n_source_dbs_supporting"]
            q_v = res["q_cmh"]
            lor = res["log_or_cmh"]
            rep = res["replicated_in_heldout_lineages"]

            is_sg = ndg <= 1
            tiers = []
            for i in range(n_r):
                if is_sg[i]:
                    tiers.append("SINGLE_GENUS_EXCLUDED_FROM_HEADLINE")
                elif dk in ("HABITAT_BIOME", "HABITAT_EXTREME"):
                    if rep[i] and nsrc[i] >= 2 and q_v[i] <= 1e-4 and lor[i] >= 1.0 and ndg[i] >= 5 and nphy[i] >= 2:
                        tiers.append("T1_REPLICATED_MULTISOURCE_STRONG")
                    elif rep[i] and nsrc[i] >= 2 and q_v[i] <= 0.01 and lor[i] >= 0.7 and ndg[i] >= 3:
                        tiers.append("T2_REPLICATED_MULTISOURCE")
                    elif nsrc[i] >= 2 and q_v[i] <= 0.01:
                        tiers.append("T3_MULTISOURCE_UNREPLICATED")
                    else:
                        tiers.append("T4_SINGLE_SOURCE_OR_WEAK")
                else:
                    # Measured traits live inside gtdb_r232 (single source_db by construction!)
                    if rep[i] and q_v[i] <= 0.01 and lor[i] >= 1.0 and ndg[i] >= 3:
                        tiers.append("T1_TRAIT_REPLICATED_STRONG")
                    elif q_v[i] <= 0.05 and lor[i] >= 0.7 and ndg[i] >= 2:
                        tiers.append("T2_TRAIT_MODERATE")
                    else:
                        tiers.append("T3_TRAIT_EXPLORATORY")

            for t in tiers:
                summary_counts[(arm, dk, t)] += 1

            stmt = f"associated with {dk}:{tl}"
            tbl = pa.table({
                "fam_id": pa.array(fids, type=pa.string()),
                "stratum": pa.array(strats, type=pa.string()),
                "arm": pa.array([arm] * n_r, type=pa.string()),
                "assertion_type": pa.array(["HABITAT_TRAIT_ASSOCIATION"] * n_r, type=pa.string()),
                "domain_kind": pa.array([dk] * n_r, type=pa.string()),
                "target_label": pa.array([tl] * n_r, type=pa.string()),
                "statement": pa.array([stmt] * n_r, type=pa.string()),
                "strat_rank": pa.array([strat_rank] * n_r, type=pa.string()),
                "n_lineages_fam": pa.array(nlin_f, type=pa.int32()),
                "n_genera_fam": pa.array(ngen_f, type=pa.int32()),
                "n_discordant_strata": pa.array(res["n_discordant_strata"], type=pa.int32()),
                "n_discordant_genera": pa.array(ndg, type=pa.int32()),
                "is_single_genus": pa.array(is_sg, type=pa.bool_()),
                "n_phyla_supporting": pa.array(nphy, type=pa.int16()),
                "n_source_dbs_tested": pa.array(res["n_source_dbs_tested"], type=pa.int8()),
                "n_source_dbs_supporting": pa.array(nsrc, type=pa.int8()),
                "log_or_uncorrected": pa.array(res["log_or_uncorrected"], type=pa.float32()),
                "log_or_cmh": pa.array(lor, type=pa.float32()),
                "se_log_or_cmh": pa.array(res["se_log_or_cmh"], type=pa.float32()),
                "z_cmh": pa.array(res["z_cmh"], type=pa.float32()),
                "p_cmh": pa.array(res["p_cmh"], type=pa.float64()),
                "q_cmh": pa.array(q_v, type=pa.float64()),
                "frac_clades_positive": pa.array(res["frac_clades_positive"], type=pa.float32()),
                "log_or_heldout_lineages": pa.array(res["log_or_heldout_lineages"], type=pa.float32()),
                "p_heldout_lineages": pa.array(res["p_heldout_lineages"], type=pa.float64()),
                "replicated_in_heldout_lineages": pa.array(rep, type=pa.bool_()),
                "tier": pa.array(tiers, type=pa.string()),
            })
            writer.write_table(tbl)
            return n_r

        # Also track uncorrected-only extreme hit counts (naive p < 1e-4 & log_or >= 1.0) vs CMH to prove confounding!
        uncorr_vs_cmh_counts = []
        for idx_t, (dk, tl, y_vec, min_ds, min_dg) in enumerate(targets_spec):
            t_t = time.time()
            # Uncorrected naive Fisher/Z count on real (for honest side-by-side comparison!)
            valid_c = np.flatnonzero((y_vec == 0) | (y_vec == 1))
            yv = y_vec[valid_c]
            n1_tot = float((yv == 1).sum()); n0_tot = float((yv == 0).sum())
            Xv = X_all[:, valid_c]
            fp = np.asarray(Xv @ (yv == 1).astype(np.float32)).ravel().astype(np.float64)
            fn = np.asarray(Xv @ (yv == 0).astype(np.float32)).ravel().astype(np.float64)
            ftot = fp + fn
            # Exact naive hypergeometric Z
            ntot = n1_tot + n0_tot
            e_u = ftot * n1_tot / ntot
            v_u = ftot * (ntot - ftot) * n1_tot * n0_tot / (ntot * ntot * max(1.0, ntot - 1.0))
            z_u = np.where(v_u > 1e-9, (fp - e_u) / np.sqrt(np.maximum(v_u, 1e-12)), 0.0)
            lor_u = np.log(((fp + 0.5) * (n0_tot - fn + 0.5)) / ((fn + 0.5) * (n1_tot - fp + 0.5)))
            n_uncorr_real = int(((z_u >= 3.8906) & (lor_u >= 1.0)).sum())  # p <= 1e-4, OR >= e

            # 1. Real phylo+source+comp CMH (genus_gtdb x source_db x comp_bin)
            res_real = compute_cmh_vectorized(
                X_all, y_vec, strat_genus_g, gen_g, phy_g, half_g, src_id_g, ef_fam_int,
                min_discordant_strata=min_ds, min_discordant_genera=min_dg, p_cut=1e-3, min_abs_log_or=0.5,
            )
            n_real = emit_result(res_real, "phylo_corrected_real", dk, tl, "genus_x_source_x_comp", permute_fams=False)
            # Also emit label_permuted arm (same CMH stats mapped onto genus-decile-permuted families!)
            n_lp = emit_result(res_real, "label_permuted", dk, tl, "genus_x_source_x_comp", permute_fams=True)

            # 2. Clade-permuted control (permute y strictly within each genus x source x comp stratum!)
            y_perm = permute_within_strata(y_vec, strat_genus_g, seed=2026121155 + idx_t * 31)
            # Naive uncorrected count on clade-permuted (proves shared ancestry alone causes huge uncorrected FPs!)
            yv_p = y_perm[valid_c]
            fp_p = np.asarray(Xv @ (yv_p == 1).astype(np.float32)).ravel().astype(np.float64)
            fn_p = np.asarray(Xv @ (yv_p == 0).astype(np.float32)).ravel().astype(np.float64)
            z_up = np.where(v_u > 1e-9, (fp_p - e_u) / np.sqrt(np.maximum(v_u, 1e-12)), 0.0)
            lor_up = np.log(((fp_p + 0.5) * (n0_tot - fn_p + 0.5)) / ((fn_p + 0.5) * (n1_tot - fp_p + 0.5)))
            n_uncorr_perm = int(((z_up >= 3.8906) & (lor_up >= 1.0)).sum())

            res_cperm = compute_cmh_vectorized(
                X_all, y_perm, strat_genus_g, gen_g, phy_g, half_g, src_id_g, ef_fam_int,
                min_discordant_strata=min_ds, min_discordant_genera=min_dg, p_cut=1e-3, min_abs_log_or=0.5,
            )
            n_cperm = emit_result(res_cperm, "phylo_corrected_clade_permuted", dk, tl, "genus_x_source_x_comp", permute_fams=False)

            n_real_t12 = 0
            n_cperm_t12 = 0
            if res_real is not None:
                if dk in ("HABITAT_BIOME", "HABITAT_EXTREME"):
                    n_real_t12 = int((res_real["replicated_in_heldout_lineages"] & (res_real["n_source_dbs_supporting"] >= 2) & (res_real["q_cmh"] <= 0.01) & (res_real["log_or_cmh"] >= 0.7)).sum())
                else:
                    n_real_t12 = int(((res_real["q_cmh"] <= 0.05) & (res_real["log_or_cmh"] >= 0.7) & (res_real["n_discordant_genera"] >= 2)).sum())
            if res_cperm is not None:
                if dk in ("HABITAT_BIOME", "HABITAT_EXTREME"):
                    n_cperm_t12 = int((res_cperm["replicated_in_heldout_lineages"] & (res_cperm["n_source_dbs_supporting"] >= 2) & (res_cperm["q_cmh"] <= 0.01) & (res_cperm["log_or_cmh"] >= 0.7)).sum())
                else:
                    n_cperm_t12 = int(((res_cperm["q_cmh"] <= 0.05) & (res_cperm["log_or_cmh"] >= 0.7) & (res_cperm["n_discordant_genera"] >= 2)).sum())

            rec = {
                "domain_kind": dk, "target_label": tl,
                "n_pos": int(n1_tot), "n_neg": int(n0_tot),
                "uncorrected_p1e4_orE_real": n_uncorr_real,
                "uncorrected_p1e4_orE_clade_permuted": n_uncorr_perm,
                "cmh_p1e3_real": n_real,
                "cmh_p1e3_clade_permuted": n_cperm,
                "headline_tier12_real": n_real_t12,
                "headline_tier12_clade_permuted": n_cperm_t12,
            }
            per_target_summary.append(rec)
            print(
                f"  [{idx_t+1:2d}/{len(targets_spec)}] {dk:22s} {tl:28s}: uncorr={n_uncorr_real:7,d} (cperm={n_uncorr_perm:7,d}) | "
                f"CMH={n_real:6,d} (cperm={n_cperm:5,d}) | T1+T2={n_real_t12:5,d} (cperm={n_cperm_t12:3,d}) ({time.time()-t_t:.1f}s)",
                flush=True,
            )

        writer.close()

        # Quick dev-only BacDive enzyme EC match check (STRICTLY on dev_clean_all, ZERO banned!)
        print("=== [S5 3/4] Running dev-only BacDive enzyme EC agreement check & per-stratum summary ===", flush=True)
        dev_bac_tsv = ddb_tmp / "dev_bacdive_check.tsv"
        strat_tsv = ddb_tmp / "s5_stratum_counts.tsv"
        sql_chk = f"""
SET threads = 64;
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE dev_ec AS
SELECT dc.fam_id, d.statement AS ec4
FROM read_parquet('{SHARED}/dev_clean_all.parquet') dc
INNER JOIN read_parquet('{SHARED}/donor_labels_ec4_ko_sub_gomf.parquet') d
  ON dc.fam_id = d.fam_id AND d.statement_kind = 'EC4'
WHERE dc.fam_id NOT IN (SELECT fam_id FROM ban_all);

COPY (
    SELECT p.arm, p.tier,
           COUNT(*)::BIGINT AS n_dev_calls,
           COUNT(*) FILTER (WHERE de.ec4 IS NOT NULL)::BIGINT AS n_dev_exact_ec_match
    FROM read_parquet('{out_pq}') p
    INNER JOIN (SELECT DISTINCT fam_id FROM dev_ec) dh ON p.fam_id = dh.fam_id
    LEFT JOIN dev_ec de ON p.fam_id = de.fam_id AND split_part(p.target_label, '|', 1) = de.ec4
    WHERE p.domain_kind = 'TRAIT_BACDIVE_ENZYME'
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{dev_bac_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, domain_kind, stratum, tier,
           COUNT(*)::BIGINT AS n_rows,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{out_pq}')
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{strat_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_chk.encode(), check=True)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "n_eligible_families_ge3genera": n_ef,
            "n_targets_tested": len(targets_spec),
            "summary_counts_by_arm_domain_tier": {f"{k[0]}|{k[1]}|{k[2]}": v for k, v in sorted(summary_counts.items())},
            "per_target_uncorrected_vs_cmh_vs_control": per_target_summary,
            "measured_trait_power_all_assays": trait_power_audit,
            "dev_bacdive_ec_check": list(csv.DictReader(open(dev_bac_tsv), delimiter="\t")),
            "catalog_counts_by_stratum": list(csv.DictReader(open(strat_tsv), delimiter="\t")),
            "output_parquet": {
                "path": str(out_pq),
                "bytes": out_pq.stat().st_size,
                "sha256": sha256_file(out_pq),
            },
        }
        with open(S5_WORK / "s5_02_cmh_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(f"=== DONE S5 CMH in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
