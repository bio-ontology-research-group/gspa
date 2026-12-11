#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S1 Step 01 (16-Shard 1-Hop Same-Position Partner Retrieval & Exact Anti-Co-occurrence):
Retrieves 1-hop cross-lineage same-position partner candidates (fam_a < fam_b, ONE round only) across ALL THREE arms:
  - real
  - contig_scrambled (within-contig shuffle)
  - genome_scrambled (cross-contig within-genome shuffle, REVIEW_scorer.md Change B)

Combines BOTH complementary 1-hop channels:
  1. Exact conserved flank-bracket slots (slot_L, slot_R, dir_code) with 2..25 distinct focals.
  2. IDF-weighted shared conserved neighbour profile (n_shared_neighbors >= 2, hub cap deg <= 250, top-25 neighbours/fam).

Enforces strictly:
  - Operon-neighbour exclusion: removes any pair appearing within <= 4 genes on any contig in that arm.
  - Exact lineage AND genus anti-co-occurrence computed from `shared/fam_lineage_presence_ge2.parquet`
    (retains cooccur_frac_lin <= 0.25 so Step 02 tunes exact cutoff on clean dev_train without rerunning Step 01).
  - Independent GENUS counts (n_genera_a, n_genera_b, n_genera_min, n_genera_union, n_families_tax_union, n_phyla_union)
    per REVIEW_scorer.md Change A!
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
S1_WORK = CTX_DIR / "s1_same_position/work"
CAND_DIR = S1_WORK / "cand_shards"
DUCKDB = "/project/k10018/sw/bin/duckdb"
N_SHARDS = 16


def build_arm_candidates(arm: str, shard: int, tmp_dir: Path) -> Path:
    graph_pq = SHARED / f"neighbour_graph_3arm_{arm}.parquet"
    flank_pq = SHARED / f"flank_brackets_3arm_{arm}.parquet"
    raw_cand_pq = tmp_dir / f"raw_cand_{arm}_s{shard:02d}.parquet"
    pres_sub_pq = tmp_dir / f"pres_{arm}_s{shard:02d}.parquet"
    out_pq = tmp_dir / f"scored_cand_{arm}_s{shard:02d}.parquet"
    ddb_tmp = tmp_dir / f"ddb_{arm}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    # Step A: DuckDB 1-hop retrieval (flank brackets + shared conserved neighbours) + operon-neighbour exclusion
    sql = f"""
SET threads = 64;
SET memory_limit = '220GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fstats AS
SELECT fam_int, n_lineages, n_genera, n_phyla
FROM read_parquet('{SHARED}/fam_lineage_stats.parquet')
WHERE n_lineages >= 3;

-- Conserved neighbour edges (either op60 >= 2 genera OR w3_ss >= 2 genera & >= 2 phyla; also keep single-genus >= 3 lineages op60)
CREATE TEMP TABLE dir_e AS
SELECT fam_a AS u, fam_b AS nb,
       GREATEST(n_genera_op60, n_genera_w3_ss)::DOUBLE AS ng,
       GREATEST(n_lineages_op60, n_lineages_w3_ss)::DOUBLE AS nl
FROM read_parquet('{graph_pq}')
WHERE n_genera_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2) OR n_lineages_op60 >= 3
UNION ALL
SELECT fam_b AS u, fam_a AS nb,
       GREATEST(n_genera_op60, n_genera_w3_ss)::DOUBLE AS ng,
       GREATEST(n_lineages_op60, n_lineages_w3_ss)::DOUBLE AS nl
FROM read_parquet('{graph_pq}')
WHERE n_genera_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2) OR n_lineages_op60 >= 3;

-- Drop hyper-hub neighbours (deg > 250) and compute IDF weight
CREATE TEMP TABLE nb_idf AS
SELECT nb, COUNT(*)::INTEGER AS deg,
       (1.0 / ln(2.718281828 + COUNT(*)::DOUBLE))::DOUBLE AS idf
FROM dir_e
GROUP BY nb
HAVING COUNT(*) BETWEEN 2 AND 250;

-- Keep top-25 strongest conserved neighbours per family (only families with n_lineages >= 3)
CREATE TEMP TABLE e_top AS
SELECT e.u, e.nb, (ln(1.0 + e.ng + 0.25 * e.nl) * d.idf)::DOUBLE AS w
FROM dir_e e
INNER JOIN nb_idf d ON e.nb = d.nb
INNER JOIN fstats fs ON e.u = fs.fam_int
QUALIFY ROW_NUMBER() OVER (PARTITION BY e.u ORDER BY (ln(1.0 + e.ng + 0.25 * e.nl) * d.idf) DESC, e.nb ASC) <= 25;

CREATE TEMP TABLE u_norm AS
SELECT u, COUNT(*)::INTEGER AS n_nb, SQRT(SUM(w * w))::DOUBLE AS l2_norm
FROM e_top
GROUP BY u;

-- Shard-partitioned 1-hop shared-neighbour self-join: e1.u % 16 == shard AND e1.u < e2.u
CREATE TEMP TABLE nb_pairs AS
SELECT
    e1.u AS fam_a,
    e2.u AS fam_b,
    COUNT(*)::INTEGER AS n_shared_neighbors,
    (SUM(e1.w * e2.w) / GREATEST(n1.l2_norm * n2.l2_norm, 1e-9))::FLOAT AS neighbor_cosine,
    (COUNT(*)::DOUBLE / GREATEST((n1.n_nb + n2.n_nb - COUNT(*))::DOUBLE, 1.0))::FLOAT AS neighbor_jaccard
FROM e_top e1
INNER JOIN e_top e2 ON e1.nb = e2.nb AND e1.u < e2.u
INNER JOIN u_norm n1 ON e1.u = n1.u
INNER JOIN u_norm n2 ON e2.u = n2.u
WHERE (e1.u % {N_SHARDS}) = {shard}
GROUP BY e1.u, e2.u, n1.l2_norm, n2.l2_norm, n1.n_nb, n2.n_nb
HAVING COUNT(*) >= 2 AND (SUM(e1.w * e2.w) / GREATEST(n1.l2_norm * n2.l2_norm, 1e-9)) >= 0.20;

-- Flank-bracket slot pairs (exact conserved cassette slot with 2..25 focals, shard-partitioned by focal_a % 16 == shard)
CREATE TEMP TABLE fl_valid AS
SELECT f.slot_L, f.slot_R, f.dir_code, f.focal, f.n_genera_focal, f.n_lineages_focal
FROM read_parquet('{flank_pq}') f
INNER JOIN fstats fs ON f.focal = fs.fam_int
WHERE f.n_distinct_focals BETWEEN 2 AND 25 AND f.n_lineages_focal >= 2;

CREATE TEMP TABLE fl_pairs AS
SELECT
    f1.focal AS fam_a,
    f2.focal AS fam_b,
    COUNT(*)::INTEGER AS n_flank_brackets,
    MAX(LEAST(f1.n_genera_focal, f2.n_genera_focal))::INTEGER AS max_flank_min_genera,
    MAX(LEAST(f1.n_lineages_focal, f2.n_lineages_focal))::INTEGER AS max_flank_min_lineages
FROM fl_valid f1
INNER JOIN fl_valid f2
  ON f1.slot_L = f2.slot_L AND f1.slot_R = f2.slot_R AND f1.dir_code = f2.dir_code AND f1.focal < f2.focal
WHERE (f1.focal % {N_SHARDS}) = {shard}
GROUP BY f1.focal, f2.focal;

-- Union both channels and EXCLUDE any pair co-occurring within <= 4 genes on any contig in this arm!
CREATE TEMP TABLE w4_excl AS
SELECT fam_a, fam_b
FROM read_parquet('{graph_pq}')
WHERE (fam_a % {N_SHARDS}) = {shard};

CREATE TEMP TABLE merged_cand AS
SELECT
    COALESCE(n.fam_a, f.fam_a) AS fam_a,
    COALESCE(n.fam_b, f.fam_b) AS fam_b,
    COALESCE(n.n_shared_neighbors, 0)::INTEGER AS n_shared_neighbors,
    COALESCE(n.neighbor_cosine, 0.0)::FLOAT AS neighbor_cosine,
    COALESCE(n.neighbor_jaccard, 0.0)::FLOAT AS neighbor_jaccard,
    COALESCE(f.n_flank_brackets, 0)::INTEGER AS n_flank_brackets,
    COALESCE(f.max_flank_min_genera, 0)::INTEGER AS max_flank_min_genera,
    COALESCE(f.max_flank_min_lineages, 0)::INTEGER AS max_flank_min_lineages,
    fa.n_lineages AS n_lineages_a,
    fb.n_lineages AS n_lineages_b,
    fa.n_genera AS n_genera_a,
    fb.n_genera AS n_genera_b,
    fa.n_phyla AS n_phyla_a,
    fb.n_phyla AS n_phyla_b
FROM nb_pairs n
FULL OUTER JOIN fl_pairs f ON n.fam_a = f.fam_a AND n.fam_b = f.fam_b
INNER JOIN fstats fa ON COALESCE(n.fam_a, f.fam_a) = fa.fam_int
INNER JOIN fstats fb ON COALESCE(n.fam_b, f.fam_b) = fb.fam_int
LEFT JOIN w4_excl w ON COALESCE(n.fam_a, f.fam_a) = w.fam_a AND COALESCE(n.fam_b, f.fam_b) = w.fam_b
WHERE w.fam_a IS NULL;

-- Keep top-40 strongest candidates per fam_a (prevents giant paralog families from blowing up anti-co-occurrence)
COPY (
    SELECT * FROM merged_cand
    QUALIFY ROW_NUMBER() OVER (
        PARTITION BY fam_a
        ORDER BY (CASE WHEN n_flank_brackets > 0 THEN 1 ELSE 0 END) DESC,
                 neighbor_cosine DESC, n_shared_neighbors DESC, n_flank_brackets DESC, fam_b ASC
    ) <= 40
) TO '{raw_cand_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Extract lineage presence ONLY for families participating in raw_cand (fast exact intersection in Python/NumPy!)
CREATE TEMP TABLE cand_fams AS
SELECT fam_a AS fam_int FROM read_parquet('{raw_cand_pq}')
UNION
SELECT fam_b AS fam_int FROM read_parquet('{raw_cand_pq}');

COPY (
    SELECT p.fam_int, p.lineage_idx
    FROM read_parquet('{SHARED}/fam_lineage_presence_ge2.parquet') p
    INNER JOIN cand_fams c ON p.fam_int = c.fam_int
    ORDER BY p.fam_int, p.lineage_idx
) TO '{pres_sub_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
    shutil.rmtree(ddb_tmp, ignore_errors=True)

    # Step B: Exact lineage & genus anti-co-occurrence + pair taxonomic breadth in fast vectorized NumPy
    ctbl = pq.read_table(raw_cand_pq)
    n_cand = ctbl.num_rows
    if n_cand == 0:
        pq.write_table(
            pa.table({
                "fam_a": pa.array([], type=pa.int32()),
                "fam_b": pa.array([], type=pa.int32()),
                "arm": pa.array([], type=pa.string()),
                "n_shared_neighbors": pa.array([], type=pa.int32()),
                "neighbor_cosine": pa.array([], type=pa.float32()),
                "neighbor_jaccard": pa.array([], type=pa.float32()),
                "n_flank_brackets": pa.array([], type=pa.int32()),
                "max_flank_min_genera": pa.array([], type=pa.int32()),
                "n_lineages_a": pa.array([], type=pa.int32()),
                "n_lineages_b": pa.array([], type=pa.int32()),
                "n_genera_a": pa.array([], type=pa.int32()),
                "n_genera_b": pa.array([], type=pa.int32()),
                "n_shared_lineages": pa.array([], type=pa.int32()),
                "cooccur_frac_lin": pa.array([], type=pa.float32()),
                "n_shared_genera": pa.array([], type=pa.int32()),
                "cooccur_frac_gen": pa.array([], type=pa.float32()),
                "n_genera_pair_union": pa.array([], type=pa.int32()),
                "n_families_tax_pair_union": pa.array([], type=pa.int32()),
                "n_phyla_pair_union": pa.array([], type=pa.int16()),
            }),
            out_pq,
            compression="zstd",
        )
        return out_pq

    # Build lineage_idx -> (genus_idx, family_idx, phylum_idx) lookup from lineage_and_habitat_477k.parquet
    lt = pq.read_table(
        SHARED / "lineage_and_habitat_477k.parquet",
        columns=["lineage_idx", "genus_idx", "family_idx", "phylum_idx"],
    )
    l_idx = lt["lineage_idx"].to_numpy(zero_copy_only=False)
    max_l = int(l_idx.max()) + 1
    lin_to_gen = np.zeros(max_l, dtype=np.int32)
    lin_to_fam = np.zeros(max_l, dtype=np.int32)
    lin_to_phy = np.zeros(max_l, dtype=np.int16)
    lin_to_gen[l_idx] = lt["genus_idx"].to_numpy(zero_copy_only=False)
    lin_to_fam[l_idx] = lt["family_idx"].to_numpy(zero_copy_only=False)
    lin_to_phy[l_idx] = lt["phylum_idx"].to_numpy(zero_copy_only=False)
    del lt, l_idx

    # Build CSR of sorted lineage_idx + sorted unique genus/family/phylum arrays per candidate family
    pt = pq.read_table(pres_sub_pq)
    pf = pt["fam_int"].to_numpy(zero_copy_only=False)
    pl = pt["lineage_idx"].to_numpy(zero_copy_only=False)
    del pt
    fam_lin: dict[int, np.ndarray] = {}
    fam_gen: dict[int, np.ndarray] = {}
    fam_taxf: dict[int, np.ndarray] = {}
    fam_phy: dict[int, np.ndarray] = {}
    if len(pf) > 0:
        cuts = np.flatnonzero(np.diff(pf) != 0) + 1
        starts = np.concatenate(([0], cuts))
        ends = np.concatenate((cuts, [len(pf)]))
        for s0, e0 in zip(starts.tolist(), ends.tolist()):
            fi = int(pf[s0])
            arr = pl[s0:e0]
            fam_lin[fi] = arr
            fam_gen[fi] = np.unique(lin_to_gen[arr])
            fam_taxf[fi] = np.unique(lin_to_fam[arr])
            fam_phy[fi] = np.unique(lin_to_phy[arr])
    del pf, pl

    fa_arr = ctbl["fam_a"].to_numpy(zero_copy_only=False)
    fb_arr = ctbl["fam_b"].to_numpy(zero_copy_only=False)
    nsn_arr = ctbl["n_shared_neighbors"].to_numpy(zero_copy_only=False)
    cos_arr = ctbl["neighbor_cosine"].to_numpy(zero_copy_only=False)
    jac_arr = ctbl["neighbor_jaccard"].to_numpy(zero_copy_only=False)
    nfl_arr = ctbl["n_flank_brackets"].to_numpy(zero_copy_only=False)
    mflg_arr = ctbl["max_flank_min_genera"].to_numpy(zero_copy_only=False)
    nla_arr = ctbl["n_lineages_a"].to_numpy(zero_copy_only=False)
    nlb_arr = ctbl["n_lineages_b"].to_numpy(zero_copy_only=False)
    nga_arr = ctbl["n_genera_a"].to_numpy(zero_copy_only=False)
    ngb_arr = ctbl["n_genera_b"].to_numpy(zero_copy_only=False)

    keep_idx = []
    out_sh_l = []
    out_cf_l = []
    out_sh_g = []
    out_cf_g = []
    out_ug = []
    out_uf = []
    out_up = []

    empty_i32 = np.empty(0, dtype=np.int32)
    empty_i16 = np.empty(0, dtype=np.int16)

    for i in range(n_cand):
        a = int(fa_arr[i])
        b = int(fb_arr[i])
        la = fam_lin.get(a, empty_i32)
        lb = fam_lin.get(b, empty_i32)
        min_l = min(len(la), len(lb))
        if min_l == 0:
            continue
        # Fast sorted intersection size via searchsorted on smaller array
        if len(la) <= len(lb):
            pos = np.searchsorted(lb, la)
            sh_l = int(np.sum((pos < len(lb)) & (lb[np.minimum(pos, len(lb) - 1)] == la)))
        else:
            pos = np.searchsorted(la, lb)
            sh_l = int(np.sum((pos < len(la)) & (la[np.minimum(pos, len(la) - 1)] == lb)))
        cf_l = sh_l / float(min_l)
        if cf_l > 0.25:
            continue

        ga = fam_gen.get(a, empty_i32)
        gb = fam_gen.get(b, empty_i32)
        min_g = max(1, min(len(ga), len(gb)))
        if len(ga) <= len(gb):
            pg = np.searchsorted(gb, ga)
            sh_g = int(np.sum((pg < len(gb)) & (gb[np.minimum(pg, len(gb) - 1)] == ga))) if len(gb) else 0
        else:
            pg = np.searchsorted(ga, gb)
            sh_g = int(np.sum((pg < len(ga)) & (ga[np.minimum(pg, len(ga) - 1)] == gb))) if len(ga) else 0
        cf_g = sh_g / float(min_g)
        u_g = len(ga) + len(gb) - sh_g

        tfa = fam_taxf.get(a, empty_i32)
        tfb = fam_taxf.get(b, empty_i32)
        if len(tfa) <= len(tfb):
            ptf = np.searchsorted(tfb, tfa)
            sh_f = int(np.sum((ptf < len(tfb)) & (tfb[np.minimum(ptf, len(tfb) - 1)] == tfa))) if len(tfb) else 0
        else:
            ptf = np.searchsorted(tfa, tfb)
            sh_f = int(np.sum((ptf < len(tfa)) & (tfa[np.minimum(ptf, len(tfa) - 1)] == tfb))) if len(tfa) else 0
        u_f = len(tfa) + len(tfb) - sh_f

        pa_ = fam_phy.get(a, empty_i16)
        pb_ = fam_phy.get(b, empty_i16)
        if len(pa_) <= len(pb_):
            pp = np.searchsorted(pb_, pa_)
            sh_p = int(np.sum((pp < len(pb_)) & (pb_[np.minimum(pp, len(pb_) - 1)] == pa_))) if len(pb_) else 0
        else:
            pp = np.searchsorted(pa_, pb_)
            sh_p = int(np.sum((pp < len(pa_)) & (pa_[np.minimum(pp, len(pa_) - 1)] == pb_))) if len(pa_) else 0
        u_p = len(pa_) + len(pb_) - sh_p

        keep_idx.append(i)
        out_sh_l.append(sh_l)
        out_cf_l.append(cf_l)
        out_sh_g.append(sh_g)
        out_cf_g.append(cf_g)
        out_ug.append(u_g)
        out_uf.append(u_f)
        out_up.append(u_p)

    ki = np.array(keep_idx, dtype=np.int64)
    pq.write_table(
        pa.table({
            "fam_a": pa.array(fa_arr[ki], type=pa.int32()),
            "fam_b": pa.array(fb_arr[ki], type=pa.int32()),
            "arm": pa.array([arm] * len(ki), type=pa.string()),
            "n_shared_neighbors": pa.array(nsn_arr[ki], type=pa.int32()),
            "neighbor_cosine": pa.array(cos_arr[ki], type=pa.float32()),
            "neighbor_jaccard": pa.array(jac_arr[ki], type=pa.float32()),
            "n_flank_brackets": pa.array(nfl_arr[ki], type=pa.int32()),
            "max_flank_min_genera": pa.array(mflg_arr[ki], type=pa.int32()),
            "n_lineages_a": pa.array(nla_arr[ki], type=pa.int32()),
            "n_lineages_b": pa.array(nlb_arr[ki], type=pa.int32()),
            "n_genera_a": pa.array(nga_arr[ki], type=pa.int32()),
            "n_genera_b": pa.array(ngb_arr[ki], type=pa.int32()),
            "n_shared_lineages": pa.array(out_sh_l, type=pa.int32()),
            "cooccur_frac_lin": pa.array(out_cf_l, type=pa.float32()),
            "n_shared_genera": pa.array(out_sh_g, type=pa.int32()),
            "cooccur_frac_gen": pa.array(out_cf_g, type=pa.float32()),
            "n_genera_pair_union": pa.array(out_ug, type=pa.int32()),
            "n_families_tax_pair_union": pa.array(out_uf, type=pa.int32()),
            "n_phyla_pair_union": pa.array(out_up, type=pa.int16()),
        }),
        out_pq,
        compression="zstd",
    )
    raw_cand_pq.unlink(missing_ok=True)
    pres_sub_pq.unlink(missing_ok=True)
    print(f"  [S1 s{shard:02d} arm={arm}] raw={n_cand:,} -> anti_cooccur(<=0.25)={len(ki):,}", flush=True)
    return out_pq


def main() -> None:
    shard = int(sys.argv[1])
    t0 = time.time()
    CAND_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = S1_WORK / f"_tmp_s1_01_s{shard:02d}_{os.getpid()}"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    try:
        arm_pqs = []
        for arm in ("real", "contig_scrambled", "genome_scrambled"):
            arm_pqs.append(build_arm_candidates(arm, shard, tmp_dir))

        out_shard = CAND_DIR / f"s1_cand_s{shard:02d}.parquet"
        tbls = [pq.read_table(p) for p in arm_pqs]
        pq.write_table(pa.concat_tables(tbls), out_shard, compression="zstd")
        rec = {
            "shard": shard,
            "wall_seconds": round(time.time() - t0, 2),
            "rows_by_arm": {arm: t.num_rows for arm, t in zip(("real", "contig_scrambled", "genome_scrambled"), tbls)},
        }
        with open(CAND_DIR / f"receipt_s{shard:02d}.json", "w") as f:
            json.dump(rec, f)
        print(f"DONE S1 01 shard {shard:02d}: {rec}", flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
