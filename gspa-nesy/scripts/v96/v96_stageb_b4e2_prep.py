#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4E-2 (Stage 1/3 — Prep): Index ALL 207,343 DNA-Backed Genomes & Partition Genes into 64 Shards.

Indexes exact DNA locations across all 4 DNA-backed catalog sources (zero redundant scanning during Stage 2):
  - RAK-PR 722 (rakpr_722_inputs.tar.zst) -> Shard 0
  - Empty Quarter 14,426 (EQ_DREP_DIR + EQ_REF_TAR byte offsets + EQ_CLEAN_DIR) -> Shards 0..4
  - SPIRE v1 107,007 (spire_representative_genomes.tar exact byte offsets for O(1) seek) -> Shards 5..37
  - AllTheBacteria 85,188 (atb_selected_targets.tsv.gz greedy bin-packed by .tar.xz) -> Shards 38..63

Partitions gene coordinates (all_v8_genes/*.parquet + v951_eq_rakpr_722_genes.parquet) into 64 compact zstd parquets
under work/stage_b_b4e2_riboswitch_207k/shards_genes/shard_id=S/ with:
  - SPIRE alt_id resolution
  - Tier-2 empty fam_id resolution via COALESCE(NULLIF(g.fam_id, ''), g.gene_uid)
  - Zero sealed labels ever read (Step 4E-2 uses DNA + RFAM CMs + frozen Pilot 1 rules only).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4e2_riboswitch_207k"
DUCKDB = "/project/k10018/sw/bin/duckdb"

V951_GENOMES = ROOT / "gspa-v9.5.1/release/v951_477k_genomes_meta.parquet"
ALL_V8_GENES = ROOT / "gspa-v8.0/work/all_v8_genes"
V951_RAKPR_GENES = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_722_genes.parquet"
RAKPR_TAR_ZST = ROOT / "gspa-v9.5/addon-eq-rakpr/rakpr_722_inputs.tar.zst"
SPIRE_TAR = ROOT / "family-evidence-spacedust68/work/step15_gtdb_spire/spire_representative_genomes.tar"
EQ_DREP_DIR = Path("/project/k10018/empty-quarter/data/catalog/mags/dereplicated")
EQ_REF_TAR = Path("/project/k10018/empty-quarter/data/mobilome/tars/refined_bins_all.tar")
EQ_CLEAN_DIR = Path("/project/k10018/empty-quarter/data/genomes/clean_genomes")
ATB_ARCH = Path("/project/k10018/allthebacteria/archives")
ATB_TARGETS = ROOT / "gspa-v8.0/work/atb_selected_targets.tsv.gz"

N_SHARDS = 64


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tmp_dir = OUT_DIR / f"_tmp_prep_{int(time.time())}"
    ddb_tmp = tmp_dir / "ddb"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Read ALL DNA-backed genomes from v951_477k_genomes_meta + identify exact RAK-PR 722 set
        print("=== [4E-2 Prep 1/4] Loading all DNA-backed genomes from v951_477k_genomes_meta ===", flush=True)
        rk_tbl = pq.read_table(V951_RAKPR_GENES, columns=["genome_id"])
        rakpr_gids = set(rk_tbl["genome_id"].to_pylist())
        print(f"  RAK-PR distinct genomes in gene table: {len(rakpr_gids):,}", flush=True)

        gmeta_tbl = pq.read_table(
            V951_GENOMES,
            columns=["genome_id", "alt_id", "source_db", "domain", "phylum", "species_gtdb"],
        )
        dna_genomes: dict[str, dict] = {}
        by_group: dict[str, list[str]] = defaultdict(list)
        for gid, alt, sdb, dom, phy, sp in zip(
            gmeta_tbl["genome_id"].to_pylist(),
            gmeta_tbl["alt_id"].to_pylist(),
            gmeta_tbl["source_db"].to_pylist(),
            gmeta_tbl["domain"].to_pylist(),
            gmeta_tbl["phylum"].to_pylist(),
            gmeta_tbl["species_gtdb"].to_pylist(),
        ):
            if sdb not in ("atb_stratified", "spire_v1", "empty_quarter"):
                continue
            pg = "RAKPR_722" if gid in rakpr_gids else sdb
            dna_genomes[gid] = {
                "genome_id": gid,
                "alt_id": alt or "",
                "source_db": sdb,
                "panel_group": pg,
                "domain": dom or "",
                "phylum": phy or "",
                "species_gtdb": sp or "",
            }
            by_group[pg].append(gid)

        print("  DNA-backed metadata counts:", {k: len(v) for k, v in sorted(by_group.items())}, f"total={len(dna_genomes):,}", flush=True)

        # 2. Locate DNA coordinates across all 4 sources
        print("=== [4E-2 Prep 2/4] Indexing exact DNA locations (O(1) tar offsets + ATB archives) ===", flush=True)
        manifest_rows: list[dict] = []
        missing_by_group = Counter()

        # 2a. RAK-PR 722 -> Shard 0
        for gid in sorted(by_group["RAKPR_722"]):
            rec = dict(dna_genomes[gid])
            rec.update({
                "shard_id": 0, "loc_type": "rakpr_zst", "loc_path": str(RAKPR_TAR_ZST),
                "member_name": f"{gid}.fna", "offset": 0, "size": 0, "is_gz": 0,
            })
            manifest_rows.append(rec)

        # 2b. Empty Quarter 14,426 -> Shards 0..4
        t1 = time.time()
        eq_set = set(by_group["empty_quarter"])
        eq_loc: dict[str, tuple[str, str, str, int, int, int]] = {}
        for p_fa in sorted(EQ_DREP_DIR.glob("*.fa.gz")):
            gid = "EQ_" + p_fa.name[:-6]
            if gid in eq_set and gid not in eq_loc:
                eq_loc[gid] = ("file", str(p_fa), p_fa.name, 0, p_fa.stat().st_size, 1)
        if len(eq_loc) < len(eq_set):
            with tarfile.open(EQ_REF_TAR, "r") as tf:
                for m in tf:
                    if not m.isfile():
                        continue
                    bn = os.path.basename(m.name)
                    if bn.endswith(".fa.gz"):
                        stem, is_gz = bn[:-6], 1
                    elif bn.endswith(".fa") or bn.endswith(".fna"):
                        stem, is_gz = bn.rsplit(".", 1)[0], 0
                    else:
                        continue
                    gid = "EQ_" + stem
                    if gid in eq_set and gid not in eq_loc:
                        eq_loc[gid] = ("tar_offset", str(EQ_REF_TAR), m.name, int(m.offset_data), int(m.size), is_gz)
        if len(eq_loc) < len(eq_set) and EQ_CLEAN_DIR.exists():
            for p_fa in sorted(EQ_CLEAN_DIR.rglob("*")):
                if not p_fa.is_file():
                    continue
                bn = p_fa.name
                for suf in (".fna.gz", ".fa.gz", ".fna", ".fa"):
                    if bn.endswith(suf):
                        stem = bn[: -len(suf)]
                        for cand in (stem, "EQ_" + stem):
                            if cand in eq_set and cand not in eq_loc:
                                eq_loc[cand] = ("file", str(p_fa), bn, 0, p_fa.stat().st_size, int(suf.endswith(".gz")))
                        break
        eq_found_sorted = sorted(eq_loc.keys())
        missing_by_group["empty_quarter"] = len(eq_set) - len(eq_found_sorted)
        # Distribute EQ across shards 0..4 (shard 0 already has 722 RAK-PR so give it ~2,200 EQ; shards 1..4 get ~3,050 each)
        eq_shard_caps = [2200, 3100, 3100, 3100, 999999]
        eq_idx = 0
        for s_off, cap in enumerate(eq_shard_caps):
            for _ in range(cap):
                if eq_idx >= len(eq_found_sorted):
                    break
                gid = eq_found_sorted[eq_idx]
                eq_idx += 1
                lt, lp, mn, off, sz, igz = eq_loc[gid]
                rec = dict(dna_genomes[gid])
                rec.update({
                    "shard_id": s_off, "loc_type": lt, "loc_path": lp,
                    "member_name": mn, "offset": off, "size": sz, "is_gz": igz,
                })
                manifest_rows.append(rec)
        print(f"  [EQ] Located {len(eq_found_sorted):,}/{len(eq_set):,} ({missing_by_group['empty_quarter']} missing, {time.time()-t1:.1f}s)", flush=True)

        # 2c. SPIRE v1 107,007 -> Shards 5..37 (33 shards, exact byte offsets inside uncompressed SPIRE_TAR!)
        t1 = time.time()
        spire_stem_to_gid: dict[str, str] = {}
        for gid in by_group["spire_v1"]:
            spire_stem_to_gid[gid] = gid
            alt = dna_genomes[gid]["alt_id"]
            if alt:
                spire_stem_to_gid[alt] = gid
        spire_loc: dict[str, tuple[str, int, int]] = {}
        with tarfile.open(SPIRE_TAR, "r") as tf:
            for m in tf:
                if not m.isfile() or not m.name.endswith(".fa.gz"):
                    continue
                stem = os.path.basename(m.name)[:-6]
                gid = spire_stem_to_gid.get(stem)
                if gid is not None and gid not in spire_loc:
                    spire_loc[gid] = (m.name, int(m.offset_data), int(m.size))
        spire_found_sorted = sorted(spire_loc.keys())
        missing_by_group["spire_v1"] = len(by_group["spire_v1"]) - len(spire_found_sorted)
        n_sp_shards = 33
        for idx, gid in enumerate(spire_found_sorted):
            mn, off, sz = spire_loc[gid]
            rec = dict(dna_genomes[gid])
            rec.update({
                "shard_id": 5 + (idx * n_sp_shards) // max(1, len(spire_found_sorted)),
                "loc_type": "tar_offset", "loc_path": str(SPIRE_TAR),
                "member_name": mn, "offset": off, "size": sz, "is_gz": 1,
            })
            manifest_rows.append(rec)
        print(f"  [SPIRE] Located {len(spire_found_sorted):,}/{len(by_group['spire_v1']):,} ({missing_by_group['spire_v1']} missing, {time.time()-t1:.1f}s)", flush=True)

        # 2d. ATB 85,188 -> Shards 38..63 (26 shards, greedy bin-packed by tar_xz archive so each .tar.xz is read once!)
        t1 = time.time()
        atb_set = set(by_group["atb_stratified"])
        atb_by_tar: dict[str, list[tuple[str, str]]] = defaultdict(list)
        atb_seen: set[str] = set()
        with gzip.open(ATB_TARGETS, "rt") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                gid = r["genome_id"]
                if gid in atb_set and gid not in atb_seen:
                    atb_seen.add(gid)
                    atb_by_tar[r["tar_xz"]].append((gid, r["filename_in_tar_xz"]))
        missing_by_group["atb_stratified"] = len(atb_set) - len(atb_seen)
        # Greedy LPT bin packing across shards 38..63 (26 shards)
        atb_shard_loads = [(0, s) for s in range(38, N_SHARDS)]
        for txz, members in sorted(atb_by_tar.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            atb_shard_loads.sort()
            load, s_id = atb_shard_loads[0]
            atb_shard_loads[0] = (load + len(members), s_id)
            txz_path = str(ATB_ARCH / txz)
            for gid, fn in members:
                rec = dict(dna_genomes[gid])
                rec.update({
                    "shard_id": s_id, "loc_type": "atb_txz", "loc_path": txz_path,
                    "member_name": fn, "offset": 0, "size": 0, "is_gz": 0,
                })
                manifest_rows.append(rec)
        print(f"  [ATB] Located {len(atb_seen):,}/{len(atb_set):,} across {len(atb_by_tar):,} .tar.xz ({missing_by_group['atb_stratified']} missing, {time.time()-t1:.1f}s)", flush=True)

        assert len(manifest_rows) >= 206000, f"Too few DNA genomes located: {len(manifest_rows)}"
        manifest_pq = OUT_DIR / "b4e2_genome_manifest.parquet"
        pq.write_table(pa.Table.from_pylist(manifest_rows), manifest_pq, compression="zstd")

        # 3. Partition gene coordinates into 64 clean zstd parquets via DuckDB (COALESCE empty fam_id -> gene_uid!)
        print("=== [4E-2 Prep 3/4] Partitioning all gene coordinates across 64 shards via DuckDB ===", flush=True)
        t1 = time.time()
        genes_dir = OUT_DIR / "shards_genes"
        if genes_dir.exists():
            shutil.rmtree(genes_dir)
        genes_dir.mkdir(parents=True, exist_ok=True)
        p_gstats = tmp_dir / "gene_shard_stats.tsv"

        sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE man AS
SELECT genome_id, alt_id, panel_group, shard_id::INT AS shard_id
FROM read_parquet('{manifest_pq}');

CREATE TEMP TABLE match_keys AS
SELECT genome_id AS match_id, genome_id AS canon_gid, shard_id FROM man WHERE panel_group != 'RAKPR_722'
UNION
SELECT alt_id AS match_id, genome_id AS canon_gid, shard_id FROM man
WHERE panel_group != 'RAKPR_722' AND alt_id != '' AND alt_id != genome_id;

CREATE TEMP TABLE all_shard_genes AS
SELECT k.shard_id, k.canon_gid AS genome_id, g.contig_id AS contig,
       g.start_bp::INT AS start_bp, g.end_bp::INT AS end_bp, g.strand,
       g.is_contig_edge::TINYINT AS is_edge,
       COALESCE(NULLIF(g.fam_id, ''), g.gene_uid) AS fam_id
FROM read_parquet([
    '{ALL_V8_GENES}/atb_s0.parquet', '{ALL_V8_GENES}/atb_s1.parquet',
    '{ALL_V8_GENES}/atb_s2.parquet', '{ALL_V8_GENES}/atb_s3.parquet',
    '{ALL_V8_GENES}/spire_s0.parquet', '{ALL_V8_GENES}/spire_s1.parquet',
    '{ALL_V8_GENES}/spire_s2.parquet', '{ALL_V8_GENES}/spire_s3.parquet',
    '{ALL_V8_GENES}/eq_s0.parquet', '{ALL_V8_GENES}/eq_cultures.parquet'
]) g
INNER JOIN match_keys k ON g.genome_id = k.match_id
UNION ALL
SELECT m.shard_id, r.genome_id, r.contig,
       r.start_bp::INT AS start_bp, r.end_bp::INT AS end_bp, r.strand,
       CASE WHEN r.is_contig_edge THEN 1::TINYINT ELSE 0::TINYINT END AS is_edge,
       r.entry_id AS fam_id
FROM read_parquet('{V951_RAKPR_GENES}') r
INNER JOIN man m ON r.genome_id = m.genome_id AND m.panel_group = 'RAKPR_722'
WHERE NOT r.is_antifam;

COPY (
    SELECT shard_id, COUNT(*)::BIGINT AS n_genes, COUNT(DISTINCT genome_id)::BIGINT AS n_genomes,
           SUM(CASE WHEN fam_id IS NULL OR fam_id = '' THEN 1 ELSE 0 END)::BIGINT AS n_empty_fid
    FROM all_shard_genes GROUP BY 1 ORDER BY 1
) TO '{p_gstats}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT shard_id, genome_id, contig, start_bp, end_bp, strand, is_edge, fam_id
    FROM all_shard_genes
    ORDER BY shard_id, genome_id, contig, start_bp
) TO '{genes_dir}' (FORMAT PARQUET, PARTITION_BY (shard_id), COMPRESSION ZSTD);
"""
        sp = tmp_dir / "prep_genes.sql"
        sp.write_text(sql)
        with open(sp, "rb") as fin:
            subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

        gstats = list(csv.DictReader(open(p_gstats), delimiter="\t"))
        tot_genes = sum(int(r["n_genes"]) for r in gstats)
        tot_g_gen = sum(int(r["n_genomes"]) for r in gstats)
        tot_empty = sum(int(r["n_empty_fid"]) for r in gstats)
        assert tot_empty == 0, f"Found {tot_empty} empty fam_ids!"
        assert len(gstats) == N_SHARDS, f"Expected {N_SHARDS} shards, got {len(gstats)}"

        print(f"=== [4E-2 Prep 4/4] Done ({time.time()-t1:.1f}s): {tot_genes:,} genes across {tot_g_gen:,} genomes in {N_SHARDS} shards ===", flush=True)

        shard_counts = Counter(r["shard_id"] for r in manifest_rows)
        prep_audit = {
            "step": "stage_b_step4e2_prep",
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "n_shards": N_SHARDS,
            "n_dna_genomes_meta": len(dna_genomes),
            "n_dna_genomes_located": len(manifest_rows),
            "n_genomes_with_genes": tot_g_gen,
            "n_total_genes": tot_genes,
            "n_empty_fam_id": tot_empty,
            "by_group_meta": {k: len(v) for k, v in sorted(by_group.items())},
            "missing_dna_by_group": dict(missing_by_group),
            "min_genomes_per_shard": min(shard_counts.values()),
            "max_genomes_per_shard": max(shard_counts.values()),
            "manifest_parquet": {
                "path": str(manifest_pq),
                "bytes": manifest_pq.stat().st_size,
                "sha256": sha256_file(manifest_pq),
            },
        }
        (OUT_DIR / "b4e2_prep_audit.json").write_text(json.dumps(prep_audit, indent=2) + "\n")
        print(json.dumps(prep_audit, indent=2), flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
