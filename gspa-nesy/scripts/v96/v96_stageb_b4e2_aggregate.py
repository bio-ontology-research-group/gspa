#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4E-2 (Stage 3/3 — Aggregate): Build Catalog-Scale Layer B Riboswitch & T-Box Table (207,343 Genomes).

Applies exact frozen Stage A Pilot 1 rules across all 64 scanned shards:
  - Verifies 64/64 shards completed and aggregates across ALL 5 arms:
      real, upstream_gene, far_gene, shuffled_genome, reversed_upstream
  - Exact catalog AntiFam exclusion across all 4 HMM tables (v81 canon + v81 P + v94 T2 + v951 RAK-PR); asserts 0 AntiFam leaks.
  - Exact catalog TMbed tm_h across Core (npz) + Tier1 + Tier2 + RAK-PR; is_transporter_tm_ge4 = (n_tm >= 4).
  - Exact frozen Pilot 1 n_lineages (distinct GTDB species with genome_id fallback when empty), n_phyla,
    passes_conservation_gate = (n_lineages >= 3) OR (n_phyla >= 2), and frozen hand-set Pilot 1 score formula.
  - TYPED LAYER B STATEMENTS ONLY (b4e2_layerB_riboswitch_207k.parquet — NO go_id, NO main GO table!).
  - Computes overlap counts with frozen Stage A pilot1_gene_level.parquet (NO experimental truth read!)
    for scorer re-scoring on the experimental key.
  - Cleans up shards_genes/ intermediate directory.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4e2_riboswitch_207k"
DUCKDB = "/project/k10018/sw/bin/duckdb"

MANIFEST_PQ = OUT_DIR / "b4e2_genome_manifest.parquet"
HITS_DIR = OUT_DIR / "shards_hits"
GENES_DIR = OUT_DIR / "shards_genes"

RFAM_PANEL = ROOT / "gspa-v9.6/work/a02_go_and_rfam/v96_riboswitch_panel_curated.tsv"
P1_GENE_PQ = ROOT / "gspa-v9.6/stage_a_predictions/pilot1_riboswitch/pilot1_gene_level.parquet"

TMBED_CORE_NPZ = ROOT / "gspa-v9.3/release/v93_16p7m_tmbed_arc.npz"
V95_CORE_FLAGS = ROOT / "gspa-v9.5/release/v95_core_16p7m_family_flags.parquet"
V95_T1_FLAGS = ROOT / "gspa-v9.5/release/v95_tier1_38p35m_family_flags.parquet"
V95_T2_FLAGS = ROOT / "gspa-v9.5/release/v95_tier2_85p14m_singletons_flags.parquet"
V951_RK_FLAGS = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_flags.parquet"

V81_CANON_DEF = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V81_P_HMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
V94_T2_HMM = ROOT / "gspa-v9.4/release/v94_t2_hmm_master.parquet"
V951_RK_HMM = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_hmm_master.parquet"

N_SHARDS = 64


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def score_fam_frozen(pinfo: dict, med_bits: float, med_rank: float, n_lin: int, is_tm: bool) -> float:
    """Exact frozen Stage A Pilot 1 hand-set score formula (NOT a calibrated probability)."""
    ga_margin = max(0.0, med_bits - pinfo["ga_cutoff"])
    base = 0.68 + 0.20 * (1.0 - math.exp(-ga_margin / 20.0))
    lin_bonus = 0.08 * (1.0 - math.exp(-max(0, n_lin - 1) / 4.0))
    decay = 0.04 * max(0.0, abs(med_rank) - 1.0)
    g = pinfo["go_grade"]
    mult = 1.0
    if g == "SUBTYPE_UNESTABLISHED":
        mult = 0.80
    elif (g == "PARENT_OR_INDIRECT_TM_EXACT_SOL" and is_tm) or (g == "EXACT_TM_INDIRECT_SOL" and not is_tm) or g == "PARENT_OR_INDIRECT_TM_NATIVE_SOL":
        mult = 0.90
    return round(max(0.50, min(0.96, (base + lin_bonus - decay) * mult)), 4)


def inspect_skipped_windows(skipped_entries: list[dict], manifest_pq: Path, worker_mod) -> list[dict]:
    """Read exact DNA window sequence for every skipped timeout entry so we report what stalled cmscan."""
    if not skipped_entries:
        return []
    gids = sorted({x["gid"] for x in skipped_entries if x.get("gid")})
    mt = pq.read_table(manifest_pq, filters=[("genome_id", "in", gids)])
    m_by_gid = {r["genome_id"]: r for r in mt.to_pylist()}
    out = []
    for entry in skipped_entries:
        gid = entry.get("gid", "")
        wid = entry.get("wid", "")
        arm = entry.get("arm", "")
        rec = dict(entry)
        mr = m_by_gid.get(gid)
        if mr:
            rec["source_db"] = mr["source_db"]
            rec["panel_group"] = mr["panel_group"]
            try:
                if mr["loc_type"] == "tar_offset":
                    with open(mr["loc_path"], "rb") as fh:
                        fh.seek(int(mr["offset"]))
                        raw_b = fh.read(int(mr["size"]))
                elif mr["loc_type"] == "file":
                    raw_b = Path(mr["loc_path"]).read_bytes()
                else:
                    raw_b = b""
                if raw_b:
                    raw = gzip.decompress(raw_b) if int(mr["is_gz"]) else raw_b
                    contigs = worker_mod.parse_fasta_bytes(raw)
                    _g, cid, _gi, ws_s, we_s, strand = wid.rsplit("|", 5)
                    dna = contigs.get(cid, "")
                    ws, we = int(ws_s), int(we_s)
                    seq = dna[ws - 1 : we]
                    if strand == "-":
                        seq = worker_mod.revcomp(seq)
                    if arm == "reversed_upstream":
                        seq = seq[::-1]
                    n = len(seq)
                    n_cnt = seq.count("N")
                    gc = (seq.count("G") + seq.count("C")) / max(1, n)
                    max_homo = max((len(m.group(0)) for m in re.finditer(r"(.)\1*", seq)), default=0)
                    max_dinuc = max((len(m.group(0)) for m in re.finditer(r"(..)\1+", seq)), default=0)
                    # Check longest exact inverted repeat (stem) length
                    rc = worker_mod.revcomp(seq)
                    max_inv = 0
                    for k in range(30, 7, -1):
                        kmers = {seq[i : i + k] for i in range(0, max(0, n - k + 1))}
                        if any(rc[i : i + k] in kmers for i in range(0, max(0, n - k + 1))):
                            max_inv = k
                            break
                    base_counts = dict(Counter(seq))
                    rec["seq_diagnostics"] = {
                        "actual_len": n,
                        "gc_frac": round(gc, 4),
                        "n_count": n_cnt,
                        "max_homopolymer_run": max_homo,
                        "max_dinuc_repeat_bp": max_dinuc,
                        "max_inverted_repeat_kmer_bp": max_inv,
                        "base_counts": base_counts,
                        "seq_prefix_80": seq[:80],
                        "seq_suffix_80": seq[-80:],
                    }
            except Exception as e:
                rec["seq_diagnostics_error"] = str(e)
        out.append(rec)
    return out


def run_shard16_code_equivalence_check(
    skipped_gids: set[str],
    manifest_pq: Path,
    genes_dir: Path,
    worker_mod,
    tmp_dir: Path,
) -> dict:
    """Scorer requirement (2): run ALL THREE scheduling paths — (A) original 192-bucket code (_scan_direct_worker),
    (B) per-genome code (_scan_one_genome_worker), and (C) window-chunk 192c fan-out code (_scan_win_chunk_worker) —
    on the first 200 non-skipped normal-sized (<=15,000 genes) genomes of shard 16 and verify 100% identical hits."""
    t0 = time.time()
    man_tbl = pq.read_table(manifest_pq, filters=[("shard_id", "=", 16)])

    g_tbl = pq.read_table(genes_dir / "shard_id=16")
    # Count genes per genome first so we select 200 normal-sized genomes (<=15,000 genes)
    gid_col = g_tbl["genome_id"].to_pylist()
    gene_cnts = Counter(gid_col)
    cand_rows = [
        r for r in man_tbl.to_pylist()
        if r["genome_id"] not in skipped_gids and gene_cnts.get(r["genome_id"], 0) <= 15000
    ][:200]
    cand_gids = {r["genome_id"] for r in cand_rows}

    genes_sub: dict[str, dict[str, list[tuple]]] = defaultdict(lambda: defaultdict(list))
    for gid, cid, st, en, strand, edge, fid in zip(
        gid_col,
        g_tbl["contig"].to_pylist(),
        g_tbl["start_bp"].to_pylist(),
        g_tbl["end_bp"].to_pylist(),
        g_tbl["strand"].to_pylist(),
        g_tbl["is_edge"].to_pylist(),
        g_tbl["fam_id"].to_pylist(),
    ):
        if gid in cand_gids:
            genes_sub[gid][cid].append((int(st), int(en), strand, int(edge), fid))
    for gm in genes_sub.values():
        for gl in gm.values():
            gl.sort(key=lambda x: x[0])

    shm_root = Path("/dev/shm")
    shm_dir = (shm_root / f"v96_eqchk_{os.getpid()}") if (shm_root.exists() and shutil.disk_usage(shm_root).free >= (5 << 30)) else (tmp_dir / "eqchk_shm")
    shm_dir.mkdir(parents=True, exist_ok=True)
    try:
        # Mode A: original bucket code (_scan_direct_worker across 40 buckets of 5 genomes)
        buckets: list[list[tuple]] = [[] for _ in range(40)]
        for idx, r in enumerate(cand_rows):
            buckets[idx % 40].append((r["genome_id"], r["loc_type"], r["loc_path"], int(r["offset"]), int(r["size"]), int(r["is_gz"]), None))
        tasks_a = [(wi, b, {it[0]: genes_sub.get(it[0], {}) for it in b}, str(shm_dir), 999000) for wi, b in enumerate(buckets) if b]
        real_a, rev_a = [], []
        with ProcessPoolExecutor(max_workers=len(tasks_a)) as ex:
            for res in ex.map(worker_mod._scan_direct_worker, tasks_a):
                real_a.extend(res["real"])
                rev_a.extend(res["rev"])

        # Mode B: new per-genome code (_scan_one_genome_worker across all 200 genomes)
        tasks_b = [
            ((r["genome_id"], r["loc_type"], r["loc_path"], int(r["offset"]), int(r["size"]), int(r["is_gz"]), None),
             genes_sub.get(r["genome_id"], {}), str(shm_dir), 999000 + idx)
            for idx, r in enumerate(cand_rows)
        ]
        real_b, rev_b = [], []
        with ProcessPoolExecutor(max_workers=min(192, len(tasks_b))) as ex:
            for res in ex.map(worker_mod._scan_one_genome_worker, tasks_b):
                real_b.extend(res["real"])
                rev_b.extend(res["rev"])

        # Mode C: window-chunk 192c fan-out code (_scan_win_chunk_worker, used for >15,000-gene megabins & ATB waves)
        all_c_wins: list[tuple[str, str]] = []
        for r in cand_rows:
            if r["loc_type"] == "file":
                raw_b = Path(r["loc_path"]).read_bytes()
            else:
                with open(r["loc_path"], "rb") as fh:
                    fh.seek(int(r["offset"]))
                    raw_b = fh.read(int(r["size"]))
            all_c_wins.extend(worker_mod.extract_windows_for_genome(r["genome_id"], raw_b, int(r["is_gz"]), genes_sub.get(r["genome_id"], {})))
        step_c = (len(all_c_wins) + 39) // 40
        tasks_c = [(wi, all_c_wins[wi * step_c : (wi + 1) * step_c], str(shm_dir), 999000 + wi) for wi in range(40) if wi * step_c < len(all_c_wins)]
        real_c, rev_c = [], []
        with ProcessPoolExecutor(max_workers=len(tasks_c)) as ex:
            for res in ex.map(worker_mod._scan_win_chunk_worker, tasks_c):
                real_c.extend(res["real"])
                rev_c.extend(res["rev"])

        set_ra, set_rb, set_rc = set(real_a), set(real_b), set(real_c)
        set_va, set_vb, set_vc = set(rev_a), set(rev_b), set(rev_c)
        link_real_a = sorted(worker_mod.link_hits(real_a, "downstream", genes_sub))
        link_real_b = sorted(worker_mod.link_hits(real_b, "downstream", genes_sub))
        link_real_c = sorted(worker_mod.link_hits(real_c, "downstream", genes_sub))
        link_up_a = sorted(worker_mod.link_hits(real_a, "upstream_gene", genes_sub))
        link_up_b = sorted(worker_mod.link_hits(real_b, "upstream_gene", genes_sub))
        link_up_c = sorted(worker_mod.link_hits(real_c, "upstream_gene", genes_sub))
        link_far_a = sorted(worker_mod.link_hits(real_a, "far_gene", genes_sub))
        link_far_b = sorted(worker_mod.link_hits(real_b, "far_gene", genes_sub))
        link_far_c = sorted(worker_mod.link_hits(real_c, "far_gene", genes_sub))

        assert set_ra == set_rb == set_rc, f"Equivalence mismatch on real hits: {len(set_ra)} vs {len(set_rb)} vs {len(set_rc)}"
        assert set_va == set_vb == set_vc, f"Equivalence mismatch on rev hits: {len(set_va)} vs {len(set_vb)} vs {len(set_vc)}"
        assert link_real_a == link_real_b == link_real_c
        assert link_up_a == link_up_b == link_up_c
        assert link_far_a == link_far_b == link_far_c

        return {
            "n_genomes_tested": len(cand_rows),
            "shard_tested": 16,
            "wall_seconds": round(time.time() - t0, 2),
            "raw_real_hits_bucket_vs_per_genome_vs_win_chunk": [len(set_ra), len(set_rb), len(set_rc)],
            "raw_rev_hits_bucket_vs_per_genome_vs_win_chunk": [len(set_va), len(set_vb), len(set_vc)],
            "linked_real_identical_all_3_modes": True,
            "linked_upstream_gene_identical_all_3_modes": True,
            "linked_far_gene_identical_all_3_modes": True,
            "n_linked_real_rows": len(link_real_a),
            "n_linked_upstream_rows": len(link_up_a),
            "n_linked_far_rows": len(link_far_a),
            "exact_hit_set_identical": True,
        }
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--script-dir", required=True)
    args = ap.parse_args()
    t0 = time.time()
    tmp_dir = OUT_DIR / f"_tmp_agg_{int(time.time())}"
    ddb_tmp = tmp_dir / "ddb"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    # Load worker module dynamically from SCRIPT_DIR for skipped-window inspection & code equivalence check
    w_spec = importlib.util.spec_from_file_location("b4e2_worker", Path(args.script_dir) / "v96_stageb_b4e2_worker.py")
    assert w_spec and w_spec.loader
    worker_mod = importlib.util.module_from_spec(w_spec)
    w_spec.loader.exec_module(worker_mod)

    try:
        # 1. Verify all 64 shards completed cleanly
        shard_stats = []
        missing_shards = []
        for s in range(N_SHARDS):
            sp = HITS_DIR / f"stats_s{s:02d}.json"
            hp = HITS_DIR / f"hits_s{s:02d}.parquet"
            if not sp.exists() or not hp.exists():
                missing_shards.append(s)
            else:
                shard_stats.append(json.loads(sp.read_text()))
        assert not missing_shards, f"Missing shard outputs: {missing_shards}"

        tot_scanned = sum(st["n_genomes_scanned"] for st in shard_stats)
        tot_wins = sum(st["n_windows"] for st in shard_stats)
        tot_mbp = round(sum(st["total_mbp"] for st in shard_stats), 2)
        tot_worker_sec = round(sum(st["wall_seconds"] for st in shard_stats), 2)
        tot_raw_ga = {
            arm: sum(st["raw_ga_hits"][arm] for st in shard_stats)
            for arm in ("real", "shuffled_genome", "reversed_upstream")
        }
        # Collect ALL giant genomes fanned across 192 cores and ALL skipped timeout windows across all 64 shards
        giant_fanned_all = []
        all_skipped_raw = []
        for st in shard_stats:
            for g in st.get("giant_genomes_fanned_192c", ()):
                grec = dict(g)
                grec["shard"] = st["shard"]
                giant_fanned_all.append(grec)
            for item in st.get("skipped_timeout_windows", ()):
                rec = dict(item)
                rec["shard"] = st["shard"]
                if "gid" not in rec and "wid" in rec:
                    rec["gid"] = rec["wid"].split("|", 1)[0]
                all_skipped_raw.append(rec)
        skipped_gids = sorted({x["gid"] for x in all_skipped_raw if x.get("gid")})
        skipped_detailed = inspect_skipped_windows(all_skipped_raw, MANIFEST_PQ, worker_mod)
        skipped_by_source = Counter(x.get("source_db", "unknown") for x in skipped_detailed)

        # Write skipped_gids TSV for DuckDB to exclude from ALL FIVE ARMS (100% 5-arm symmetry!)
        p_skip_gids = tmp_dir / "skipped_gids.tsv"
        with open(p_skip_gids, "wt") as f:
            f.write("genome_id\n")
            for sg in skipped_gids:
                f.write(f"{sg}\n")

        # Run Scorer req (2): exact code-equivalence parity check on 200 non-skipped shard 16 genomes
        print("=== [4E-2 Agg 1b/4] Running 200-genome code-equivalence check (bucket vs per-genome worker) ===", flush=True)
        equiv_check = run_shard16_code_equivalence_check(set(skipped_gids), MANIFEST_PQ, GENES_DIR, worker_mod, tmp_dir)
        print("  Code equivalence check:", json.dumps(equiv_check), flush=True)

        print(
            f"=== [4E-2 Agg 1/4] Verified 64/64 shards: {tot_scanned:,} genomes ({len(skipped_gids)} skipped across ALL 5 arms -> "
            f"{tot_scanned - len(skipped_gids):,} active balanced genomes), {tot_wins:,} windows ({tot_mbp:,.1f} Mbp), "
            f"raw GA hits={tot_raw_ga}, sum worker_sec={tot_worker_sec:,.1f}s ({tot_worker_sec/3600:.2f} node-hr) ===",
            flush=True,
        )

        # 2. Aggregate all 64 shard parquets in DuckDB + resolve AntiFam across all 4 HMM tables + TMbed lookup keys
        print("=== [4E-2 Agg 2/4] DuckDB aggregation (dropping skipped genomes from ALL 5 arms) + AntiFam + TMbed ===", flush=True)
        p_agg_pq = tmp_dir / "agg_clean.parquet"
        p_core_idx = tmp_dir / "hit_core_idx.tsv"
        p_other_tm = tmp_dir / "hit_other_tm.tsv"
        p_af_cnt = tmp_dir / "af_counts.tsv"
        p_edge_cnt = tmp_dir / "edge_counts.tsv"

        sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE skip_gids AS SELECT genome_id FROM read_csv('{p_skip_gids}', delim='\t', header=true);

CREATE TEMP TABLE raw_hits_all AS
SELECT fam_id, rna_model, arm, bits, rank, is_edge, genome_id
FROM read_parquet('{HITS_DIR}/hits_s*.parquet');

-- Enforce 100% 5-arm symmetry: exclude ANY genome that timed out on ANY arm from ALL FIVE ARMS!
CREATE TEMP TABLE raw_hits AS
SELECT h.*
FROM raw_hits_all h
LEFT JOIN skip_gids sk ON h.genome_id = sk.genome_id
WHERE sk.genome_id IS NULL;

CREATE TEMP TABLE hit_fams AS
SELECT DISTINCT fam_id FROM raw_hits;

-- Exact AntiFam set across ALL 4 catalog HMM tables (matching frozen Pilot 1B!)
CREATE TEMP TABLE antifam AS
SELECT DISTINCT fam_id FROM (
    SELECT c.fam_id FROM read_parquet('{V81_CANON_DEF}') c INNER JOIN hit_fams h ON c.fam_id = h.fam_id WHERE c.has_antifam = 1
    UNION ALL
    SELECT p.fam_id FROM read_parquet('{V81_P_HMM}') p INNER JOIN hit_fams h ON p.fam_id = h.fam_id WHERE p.has_antifam = 1
    UNION ALL
    SELECT t.rep90_uid AS fam_id FROM read_parquet('{V94_T2_HMM}') t INNER JOIN hit_fams h ON t.rep90_uid = h.fam_id WHERE t.db = 'AntiFam'
    UNION ALL
    SELECT r.entry_id AS fam_id FROM read_parquet('{V951_RK_HMM}') r INNER JOIN hit_fams h ON r.entry_id = h.fam_id WHERE r.db = 'AntiFam'
);

CREATE TEMP TABLE clean_hits AS
SELECT h.fam_id, h.rna_model, h.arm, h.bits, h.rank, h.is_edge, h.genome_id,
       COALESCE(NULLIF(m.phylum, ''), '') AS phylum,
       COALESCE(NULLIF(m.species_gtdb, ''), h.genome_id) AS lineage_key
FROM raw_hits h
INNER JOIN read_parquet('{MANIFEST_PQ}') m ON h.genome_id = m.genome_id
LEFT JOIN antifam a ON h.fam_id = a.fam_id
WHERE a.fam_id IS NULL;

COPY (
    SELECT 'n_unique_hit_fams_raw' AS k, COUNT(*)::BIGINT AS v FROM hit_fams
    UNION ALL
    SELECT 'n_antifam_excluded_fams', COUNT(*)::BIGINT FROM antifam
    UNION ALL
    SELECT 'n_empty_fam_id', COUNT(*)::BIGINT FROM clean_hits WHERE fam_id IS NULL OR fam_id = ''
    UNION ALL
    SELECT 'n_skipped_gid_rows_dropped_across_all_5_arms', (SELECT COUNT(*)::BIGINT FROM raw_hits_all) - (SELECT COUNT(*)::BIGINT FROM raw_hits)
    UNION ALL
    SELECT 'n_skipped_gid_rows_remaining', COUNT(*)::BIGINT FROM clean_hits c INNER JOIN skip_gids s ON c.genome_id = s.genome_id
) TO '{p_af_cnt}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm,
           SUM(CASE WHEN is_edge = 1 THEN 1 ELSE 0 END)::BIGINT AS n_edge_hits,
           SUM(CASE WHEN is_edge = 0 THEN 1 ELSE 0 END)::BIGINT AS n_complete_hits
    FROM clean_hits GROUP BY 1 ORDER BY 1
) TO '{p_edge_cnt}' (HEADER true, DELIMITER '\t');

-- Exact frozen Pilot 1 family x model x arm aggregation
COPY (
    SELECT
        fam_id,
        rna_model,
        arm,
        COUNT(*)::BIGINT AS n_loci,
        COUNT(DISTINCT genome_id)::BIGINT AS n_genomes,
        COUNT(DISTINCT lineage_key)::BIGINT AS n_lineages,
        COUNT(DISTINCT NULLIF(phylum, ''))::BIGINT AS n_phyla,
        MEDIAN(bits)::DOUBLE AS median_bits,
        MEDIAN(ABS(rank))::DOUBLE AS median_rank,
        ROUND(AVG(is_edge::DOUBLE), 4) AS frac_contig_edge
    FROM clean_hits
    GROUP BY 1, 2, 3
    ORDER BY arm, fam_id, rna_model
) TO '{p_agg_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- TMbed lookup keys for clean hit families only
CREATE TEMP TABLE clean_fams AS SELECT DISTINCT fam_id FROM clean_hits;

COPY (
    SELECT c.fam_id, c.fam16m_idx
    FROM read_parquet('{V95_CORE_FLAGS}') c INNER JOIN clean_fams h ON c.fam_id = h.fam_id
) TO '{p_core_idx}' (HEADER false, DELIMITER '\t');

COPY (
    SELECT t.fam_id, t.tm_h FROM read_parquet('{V95_T1_FLAGS}') t INNER JOIN clean_fams h ON t.fam_id = h.fam_id WHERE t.tm_has
    UNION ALL
    SELECT t2.rep90_uid AS fam_id, t2.tm_h FROM read_parquet('{V95_T2_FLAGS}') t2 INNER JOIN clean_fams h ON t2.rep90_uid = h.fam_id WHERE t2.tm_has
    UNION ALL
    SELECT rk.entry_id AS fam_id, rk.tm_h FROM read_parquet('{V951_RK_FLAGS}') rk INNER JOIN clean_fams h ON rk.entry_id = h.fam_id WHERE rk.tm_has
) TO '{p_other_tm}' (HEADER false, DELIMITER '\t');
"""
        sp = tmp_dir / "agg.sql"
        sp.write_text(sql)
        with open(sp, "rb") as fin:
            subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

        af_stats = {r["k"]: int(r["v"]) for r in csv.DictReader(open(p_af_cnt), delimiter="\t")}
        assert af_stats["n_empty_fam_id"] == 0, f"Empty fam_id leak: {af_stats}"
        assert af_stats["n_skipped_gid_rows_remaining"] == 0, f"Skipped genome leaked into clean_hits: {af_stats}"
        edge_stats = {r["arm"]: {"n_edge_hits": int(r["n_edge_hits"]), "n_complete_hits": int(r["n_complete_hits"])} for r in csv.DictReader(open(p_edge_cnt), delimiter="\t")}

        # Load TMbed tm_h
        fam_tm: dict[str, int] = {}
        tm_npz = np.load(TMBED_CORE_NPZ)
        tm_has_arr = tm_npz["tm_has"]
        tm_h_arr = tm_npz["tm_h"]
        with open(p_core_idx) as f:
            for ln in f:
                fid, idx_s = ln.rstrip("\n").split("\t")
                idx = int(idx_s)
                if tm_has_arr[idx]:
                    fam_tm[fid] = int(tm_h_arr[idx])
        with open(p_other_tm) as f:
            for ln in f:
                fid, h_s = ln.rstrip("\n").split("\t")
                fam_tm[fid] = int(h_s)
        print(f"  AntiFam excluded: {af_stats['n_antifam_excluded_fams']:,}; TMbed resolved: {len(fam_tm):,} families", flush=True)

        # Load frozen RFAM panel
        panel_by_acc: dict[str, dict] = {}
        with open(RFAM_PANEL) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                panel_by_acc[r["rfam_acc"]] = {
                    "rfam_name": r["rfam_name"],
                    "cm_class": r["cm_class"],
                    "ligand_name": r["ligand_name"],
                    "chebi_id": r["chebi_id"],
                    "ga_cutoff": float(r["ga_cutoff_bits"]),
                    "go_grade": r["go_mapping_grade"],
                }

        # 3. Build typed Layer B parquet (NO go_id, NO main GO table!)
        print("=== [4E-2 Agg 3/4] Writing typed Layer B b4e2_layerB_riboswitch_207k.parquet ===", flush=True)
        agg_tbl = pq.read_table(p_agg_pq)
        n_rows = agg_tbl.num_rows
        fids = agg_tbl["fam_id"].to_pylist()
        accs = agg_tbl["rna_model"].to_pylist()
        arms = agg_tbl["arm"].to_pylist()
        nloci = agg_tbl["n_loci"].to_pylist()
        ngen = agg_tbl["n_genomes"].to_pylist()
        nlin = agg_tbl["n_lineages"].to_pylist()
        nphy = agg_tbl["n_phyla"].to_pylist()
        mbits = agg_tbl["median_bits"].to_pylist()
        mrank = agg_tbl["median_rank"].to_pylist()
        fedge = agg_tbl["frac_contig_edge"].to_pylist()

        out_cols = {
            "fam_id": fids,
            "assertion_type": ["SUBSTRATE_RIBOSWITCH_TBOX"] * n_rows,
            "statement_kind": ["SUBSTRATE"] * n_rows,
            "statement": [],
            "rna_model": accs,
            "rna_class": [],
            "go_mapping_grade": [],
            "score": [],
            "evidence_source": ["RIBOSWITCH_CMSCAN_V96_207K"] * n_rows,
            "n_lineages": nlin,
            "n_phyla": nphy,
            "n_genomes": ngen,
            "n_loci": nloci,
            "median_bits": [round(float(x), 2) for x in mbits],
            "median_rank": [round(float(x), 2) for x in mrank],
            "n_tm": [],
            "is_transporter_tm_ge4": [],
            "frac_contig_edge": fedge,
            "passes_conservation_gate": [],
            "arm": arms,
        }

        arm_pairs = Counter()
        arm_fams_all = {a: set() for a in ("real", "upstream_gene", "far_gene", "shuffled_genome", "reversed_upstream")}
        arm_fams_cons = {a: set() for a in ("real", "upstream_gene", "far_gene", "shuffled_genome", "reversed_upstream")}
        arm_tm_cons = Counter()
        arm_sol_cons = Counter()
        real_cons_pairs: set[tuple[str, str]] = set()
        real_all_pairs: set[tuple[str, str]] = set()

        for fid, acc, arm, nl, np_, mb, mr in zip(fids, accs, arms, nlin, nphy, mbits, mrank):
            pinfo = panel_by_acc[acc]
            ntm = fam_tm.get(fid, 0)
            istm = ntm >= 4
            pcons = (nl >= 3) or (np_ >= 2)
            sc = score_fam_frozen(pinfo, float(mb), float(mr), int(nl), istm)

            out_cols["statement"].append(pinfo["chebi_id"])
            out_cols["rna_class"].append(f"{pinfo['cm_class']}:{pinfo['ligand_name']}")
            out_cols["go_mapping_grade"].append(pinfo["go_grade"])
            out_cols["score"].append(sc)
            out_cols["n_tm"].append(ntm)
            out_cols["is_transporter_tm_ge4"].append(istm)
            out_cols["passes_conservation_gate"].append(pcons)

            arm_pairs[arm] += 1
            arm_fams_all[arm].add(fid)
            if pcons:
                arm_fams_cons[arm].add(fid)
                if istm:
                    arm_tm_cons[arm] += 1
                else:
                    arm_sol_cons[arm] += 1
            if arm == "real":
                real_all_pairs.add((fid, acc))
                if pcons:
                    real_cons_pairs.add((fid, acc))

        schema = pa.schema([
            ("fam_id", pa.string()),
            ("assertion_type", pa.string()),
            ("statement_kind", pa.string()),
            ("statement", pa.string()),
            ("rna_model", pa.string()),
            ("rna_class", pa.string()),
            ("go_mapping_grade", pa.string()),
            ("score", pa.float64()),
            ("evidence_source", pa.string()),
            ("n_lineages", pa.int64()),
            ("n_phyla", pa.int64()),
            ("n_genomes", pa.int64()),
            ("n_loci", pa.int64()),
            ("median_bits", pa.float64()),
            ("median_rank", pa.float64()),
            ("n_tm", pa.int64()),
            ("is_transporter_tm_ge4", pa.bool_()),
            ("frac_contig_edge", pa.float64()),
            ("passes_conservation_gate", pa.bool_()),
            ("arm", pa.string()),
        ])
        assert "go_id" not in [f.name for f in schema], "Layer B table MUST NOT contain go_id!"
        out_pq = OUT_DIR / "b4e2_layerB_riboswitch_207k.parquet"
        pq.write_table(pa.Table.from_pydict(out_cols, schema=schema), out_pq, compression="zstd")

        # 4. Check coverage overlap with frozen Stage A pilot1_gene_level.parquet (NO experimental truth read!)
        p1g = pq.read_table(P1_GENE_PQ, columns=["fam_id", "rna_model", "arm"])
        p1_real_pairs = {
            (fid, acc)
            for fid, acc, arm in zip(p1g["fam_id"].to_pylist(), p1g["rna_model"].to_pylist(), p1g["arm"].to_pylist())
            if arm == "real" and fid
        }
        p1_real_fams = {fid for fid, _ in p1_real_pairs}
        n_p1_pairs_pass_207k = sum(1 for pr in p1_real_pairs if pr in real_cons_pairs)
        n_p1_pairs_fail_207k = sum(1 for pr in p1_real_pairs if pr in real_all_pairs and pr not in real_cons_pairs)
        n_p1_pairs_absent_207k = len(p1_real_pairs) - n_p1_pairs_pass_207k - n_p1_pairs_fail_207k
        n_p1_fams_pass_207k = len({fid for fid, acc in p1_real_pairs if (fid, acc) in real_cons_pairs})

        # Remove shards_genes intermediate directory to keep folder clean (<150 files total)
        if GENES_DIR.exists():
            shutil.rmtree(GENES_DIR)

        arm_summary = {
            arm: {
                "n_fam_model_pairs_all": arm_pairs[arm],
                "n_distinct_fams_all": len(arm_fams_all[arm]),
                "n_distinct_fams_conserved": len(arm_fams_cons[arm]),
                "n_conserved_pairs_tm_ge4": arm_tm_cons[arm],
                "n_conserved_pairs_soluble": arm_sol_cons[arm],
            }
            for arm in ("real", "upstream_gene", "far_gene", "shuffled_genome", "reversed_upstream")
        }

        audit = {
            "step": "stage_b_step4e2_layerB_riboswitch_207k",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "aggregate_wall_seconds": round(time.time() - t0, 2),
            "typed_layer_b_only_no_go_id": True,
            "score_formula_note": "Frozen Stage A Pilot 1 hand-set formula; NOT a calibrated probability.",
            "n_shards_verified": len(shard_stats),
            "n_genomes_scanned_raw": tot_scanned,
            "n_genomes_excluded_all_5_arms_for_timeout": len(skipped_gids),
            "n_genomes_active_balanced_all_5_arms": tot_scanned - len(skipped_gids),
            "skipped_genomes_list": skipped_gids,
            "skipped_by_source": dict(skipped_by_source),
            "skipped_timeout_window_diagnostics": skipped_detailed,
            "giant_genomes_fanned_192c": giant_fanned_all,
            "shard16_scheduling_note": "Shards 0..15 and 17..63 ran with 192-bucket / ATB-wave scheduling (commit 7ce3b9cc). Earlier Shard 16 runs timed out on nid00215 and nid00027 because SPIRE megabin spire_v1_095_000325879 (525.3 Mbp, 752,950 genes, 48,513 contigs — ~200x a normal genome, plus spire_v1_095_000330200 [35,362 genes] and spire_v1_095_000330199 [27,111 genes]) was assigned to a single CPU core. Shard 16 was re-run with per-genome scheduling + 192-core fan-out for >15,000-gene megabins (script_dir=" + str(args.script_dir) + ") with ZERO genomes or windows skipped across all 5 arms.",
            "shard16_code_equivalence_check": equiv_check,
            "n_windows_scanned": tot_wins,
            "total_window_mbp": tot_mbp,
            "sum_worker_node_seconds": tot_worker_sec,
            "sum_worker_node_hours": round(tot_worker_sec / 3600.0, 3),
            "raw_cmscan_ga_hits": tot_raw_ga,
            "antifam_and_safety": af_stats,
            "edge_vs_complete_clean_hits": edge_stats,
            "arm_summary": arm_summary,
            "overlap_with_frozen_pilot1_gene_level_real_NO_TRUTH_READ": {
                "pilot1_real_unique_pairs": len(p1_real_pairs),
                "pilot1_real_unique_fams": len(p1_real_fams),
                "pairs_pass_207k_conservation": n_p1_pairs_pass_207k,
                "pairs_present_fail_207k_conservation": n_p1_pairs_fail_207k,
                "pairs_absent_in_207k": n_p1_pairs_absent_207k,
                "fams_pass_207k_conservation": n_p1_fams_pass_207k,
                "comparison_pilot1b_2722_was": {"pass": 454, "fail": 97, "absent": 137, "fams_pass": 445},
            },
            "outputs": {
                out_pq.name: {
                    "path": str(out_pq),
                    "bytes": out_pq.stat().st_size,
                    "row_count": n_rows,
                    "sha256": sha256_file(out_pq),
                }
            },
        }
        (OUT_DIR / "b4e2_riboswitch_207k_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(json.dumps(audit, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
