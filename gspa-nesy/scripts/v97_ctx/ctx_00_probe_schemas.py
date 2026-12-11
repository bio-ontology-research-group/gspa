#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Label-Free Schema, Coverage, and ATB Species-Count Probe.

Strictly label-free: inspects schemas, row counts, biome/lineage counts, Boltz pair categories,
ATB species counts, and reference table headers ONLY. Never inspects any family's functional
label, and explicitly counts overlap/union across all 5 public target lists.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

import pyarrow.parquet as pq

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
ATLAS_REFS = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs")
ATB_CAT = Path("/project/k10018/allthebacteria/pipeline/catalog")
ATB_MAN = Path("/project/k10018/allthebacteria/pipeline/wave2/manifests")
PUB_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/public")
OUT_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/shared")
OUT_JSON = OUT_DIR / "ctx_00_schema_probe.json"


def load_tar_index(tar_name: str) -> dict[str, tuple[int, int]]:
    idx_path = ARCHIVE_DIR / f"{tar_name}.index.tsv"
    res: dict[str, tuple[int, int]] = {}
    with open(idx_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[1] == "f":
                res[ps[0]] = (int(ps[4]), int(ps[2]))
    return res


def read_tar_member_bytes(tar_name: str, member: str, idx: dict[str, tuple[int, int]]) -> bytes:
    off, sz = idx[member]
    with open(ARCHIVE_DIR / tar_name, "rb") as f:
        f.seek(off)
        return f.read(sz)


def probe_parquet_bytes(data: bytes) -> dict:
    pf = pq.ParquetFile(io.BytesIO(data))
    schema = {f.name: str(f.type) for f in pf.schema_arrow}
    return {"num_rows": pf.metadata.num_rows, "num_row_groups": pf.metadata.num_row_groups, "schema": schema}


def probe_parquet_path(path: Path) -> dict:
    pf = pq.ParquetFile(path)
    schema = {f.name: str(f.type) for f in pf.schema_arrow}
    return {"path": str(path), "num_rows": pf.metadata.num_rows, "schema": schema}


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report: dict = {"timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # 1. Public target lists audit (strictly counts & overlaps)
    pub_audit = {}
    ban_all: set[str] = set()
    dev_all: set[str] = set()
    for fname in ["targets_pilot2.tsv", "targets_stageB.tsv", "targets_b3.tsv", "targets_systems.tsv", "targets_ctx.tsv"]:
        p = PUB_DIR / fname
        c_part = Counter()
        c_strat = Counter()
        with open(p) as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                fid = row["fam_id"]
                part = row["part"]
                c_part[part] += 1
                if "stratum" in row:
                    c_strat[(part, row["stratum"])] += 1
                if part in ("sealed", "decoy"):
                    ban_all.add(fid)
                elif part == "dev":
                    dev_all.add(fid)
        pub_audit[fname] = {
            "parts": dict(c_part),
            "part_stratum": {f"{k[0]}:{k[1]}": v for k, v in sorted(c_strat.items())},
        }
    report["public_targets"] = {
        "files": pub_audit,
        "unique_banned_sealed_plus_decoy": len(ban_all),
        "unique_dev": len(dev_all),
        "overlap_dev_vs_banned": len(dev_all & ban_all),
    }

    # 2. v951_477k_genomes_meta.parquet & v9.6 refs schemas
    meta_p = REFS_V96 / "v951_477k_genomes_meta.parquet"
    meta_tbl = pq.read_table(meta_p)
    meta_info = {
        "num_rows": meta_tbl.num_rows,
        "schema": {f.name: str(f.type) for f in meta_tbl.schema},
        "source_db": dict(Counter(meta_tbl["source_db"].to_pylist())),
        "domain": dict(Counter(meta_tbl["domain"].to_pylist())),
        "n_distinct_phylum": len(set(x for x in meta_tbl["phylum"].to_pylist() if x)),
        "n_distinct_class": len(set(x for x in meta_tbl["class_gtdb"].to_pylist() if x)),
        "n_distinct_order": len(set(x for x in meta_tbl["order_gtdb"].to_pylist() if x)),
        "n_distinct_family": len(set(x for x in meta_tbl["family_gtdb"].to_pylist() if x)),
        "n_distinct_genus": len(set(x for x in meta_tbl["genus_gtdb"].to_pylist() if x)),
        "n_distinct_species": len(set(x for x in meta_tbl["species_gtdb"].to_pylist() if x)),
        "biome_harmonized_counts": dict(Counter(meta_tbl["biome_harmonized"].to_pylist()).most_common(50)),
        "mimag_tier": dict(Counter(meta_tbl["mimag_tier"].to_pylist())),
    }
    report["v951_477k_genomes_meta"] = meta_info

    # 3. Other v9.6 ref parquet schemas
    report["v96_refs_schemas"] = {}
    for rel in [
        "v93_16p7m_fam_vocab.parquet",
        "v93_476k_fam_operon_edges_16p7m.parquet",
        "v81_canon_amr_def_master.parquet",
        "v81_p_novel_profile_hmm_master.parquet",
        "v72_specialist_defense_and_expert.parquet",
        "v951_eq_rakpr_72k_hmm_master.parquet",
        "a01_crosswalk/v96_family_crosswalk.parquet",
        "a01_crosswalk/v96_atlas_to_v951_bridge.parquet",
    ]:
        p = REFS_V96 / rel
        if p.exists():
            report["v96_refs_schemas"][rel] = probe_parquet_path(p)

    # 4. Tar-archived schemas: v8.0, v8.1, v9.5, v9.5.1
    idx_v80 = load_tar_index("gspa-v8.0.tar")
    idx_v81 = load_tar_index("gspa-v8.1.tar")
    idx_v951 = load_tar_index("gspa-v9.5.1.tar")
    idx_v95 = load_tar_index("gspa-v9.5.tar")

    # v8.0 eq_cultures.parquet (tiny 368KB sample of all_v8_genes) + v80_genome_catalog + v80_boltz2
    tar_probes = {}
    for tname, idx, mem in [
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/work/all_v8_genes/eq_cultures.parquet"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/release/v80_genome_catalog.parquet"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/release/v80_boltz2_planetary_new.parquet"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/release/v80_planetary_operon_pairs.parquet"),
        ("gspa-v8.0.tar", idx_v80, "gspa-v8.0/release/v80_law6_planetary_biome_envelope.parquet"),
        ("gspa-v8.1.tar", idx_v81, "gspa-v8.1/release/v81_boltz10k_deep_msa_complexes.parquet"),
        ("gspa-v9.5.1.tar", idx_v951, "gspa-v9.5.1/release/v951_eq_rakpr_722_genes.parquet"),
        ("gspa-v9.5.1.tar", idx_v951, "gspa-v9.5.1/release/v951_planetary_140p26m_go_ia2_ge50.parquet"),
        ("gspa-v9.5.1.tar", idx_v951, "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_go_ge20.parquet"),
    ]:
        if mem in idx:
            raw = read_tar_member_bytes(tname, mem, idx)
            info = probe_parquet_bytes(raw)
            if mem.endswith("v81_boltz10k_deep_msa_complexes.parquet") or mem.endswith("v80_boltz2_planetary_new.parquet"):
                t = pq.read_table(io.BytesIO(raw))
                sample_rows = []
                cols = t.column_names
                for i in range(min(5, t.num_rows)):
                    row = {c: t[c][i].as_py() for c in cols}
                    # Avoid printing any family label columns if any exist
                    sample_rows.append({k: v for k, v in row.items() if "go" not in k.lower() and "desc" not in k.lower() and "prod" not in k.lower()})
                info["sample_rows_nonlabel"] = sample_rows
                for cat_col in ["category", "source", "pair_type", "arm", "is_decoy", "cohort", "stratum", "target_id", "pair_id"]:
                    if cat_col in cols:
                        vals = t[cat_col].to_pylist()
                        if cat_col in ("target_id", "pair_id"):
                            prefs = Counter("_".join(str(x).split("_")[:2]) for x in vals)
                            info[f"{cat_col}_prefixes"] = dict(prefs.most_common(20))
                        else:
                            info[f"{cat_col}_counts"] = dict(Counter(vals).most_common(20))
            if mem.endswith("eq_cultures.parquet") or mem.endswith("v951_eq_rakpr_722_genes.parquet"):
                t = pq.read_table(io.BytesIO(raw))
                info["strand_values"] = dict(Counter(t["strand"].to_pylist()).most_common(10))
                fcol = "fam_id" if "fam_id" in t.column_names else "entry_id"
                vals = t[fcol].to_pylist()
                info["fam_prefix_counts"] = dict(Counter((v[:2] if v else "<EMPTY>") for v in vals).most_common(15))
            if mem.endswith("v80_genome_catalog.parquet"):
                t = pq.read_table(io.BytesIO(raw))
                for bc in ["biome_harmonized", "biome_raw", "sub_biome", "biome_confidence", "micront_extremes"]:
                    if bc in t.column_names:
                        c = Counter(t[bc].to_pylist())
                        info[f"{bc}_n_distinct"] = len(c)
                        info[f"{bc}_top15"] = dict(c.most_common(15))
            tar_probes[mem] = info
    report["tar_parquet_probes"] = tar_probes

    # Also check v95 core/tier1/tier2 parquet footer/schema from gspa-v9.5.tar without loading full 3.8GB file
    v95_go_members = [
        "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet",
        "gspa-v9.5/release/v95_tier1_38p35m_family_go_ge20.parquet",
        "gspa-v9.5/release/v95_tier2_85p14m_singletons_go_ge20.parquet",
    ]
    v95_meta = {}
    with open(ARCHIVE_DIR / "gspa-v9.5.tar", "rb") as tf:
        for mem in v95_go_members:
            if mem in idx_v95:
                off, sz = idx_v95[mem]
                # Read parquet footer (last 1MB is plenty)
                tail = min(sz, 1 << 20)
                tf.seek(off + sz - tail)
                buf = tf.read(tail)
                magic_ok = buf[-4:] == b"PAR1"
                v95_meta[mem] = {"offset": off, "size_bytes": sz, "parquet_magic_ok": magic_ok}
    report["v95_go_archive_members"] = v95_meta

    # 5. AllTheBacteria species distribution across ALL 2.4M+ genomes (wave2 manifests + file_list)
    atb_sp_counts = Counter()
    atb_phy_counts = Counter()
    atb_batch_count = 0
    atb_total_genomes = 0
    for mp in sorted(ATB_MAN.glob("*.tsv")):
        atb_batch_count += 1
        with open(mp) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            sp_i = hdr.index("species") if "species" in hdr else -1
            ph_i = hdr.index("phylum") if "phylum" in hdr else -1
            for line in f:
                ps = line.rstrip("\n").split("\t")
                atb_total_genomes += 1
                if sp_i >= 0 and sp_i < len(ps):
                    atb_sp_counts[ps[sp_i]] += 1
                if ph_i >= 0 and ph_i < len(ps):
                    atb_phy_counts[ps[ph_i]] += 1

    # Also check file_list.all.latest.tsv.gz header and total count
    fl_path = ATB_CAT / "file_list.all.latest.tsv.gz"
    fl_hdr = []
    fl_n = 0
    fl_sp = Counter()
    if fl_path.exists():
        with gzip.open(fl_path, "rt") as f:
            fl_hdr = f.readline().rstrip("\n").split("\t")
            sp_idx = fl_hdr.index("species") if "species" in fl_hdr else -1
            for line in f:
                fl_n += 1
                if sp_idx >= 0:
                    ps = line.rstrip("\n").split("\t")
                    if sp_idx < len(ps):
                        fl_sp[ps[sp_idx]] += 1

    def sp_thresholds(c: Counter) -> dict:
        valid = {k: v for k, v in c.items() if k and k.lower() not in ("unknown", "unclassified", "na", "")}
        out = {"n_species_total": len(valid), "n_genomes_named_species": sum(valid.values()), "unknown_genomes": sum(c.values()) - sum(valid.values())}
        for th in [10, 20, 30, 50, 100, 200, 500, 1000]:
            elig = [v for v in valid.values() if v >= th]
            out[f"ge_{th}"] = {"n_species": len(elig), "n_genomes": sum(elig)}
        out["top25_species"] = dict(Counter(valid).most_common(25))
        return out

    report["atb_species_distribution"] = {
        "wave2_manifests_files": atb_batch_count,
        "wave2_total_genomes": atb_total_genomes,
        "wave2_species": sp_thresholds(atb_sp_counts),
        "wave2_top_phyla": dict(atb_phy_counts.most_common(20)),
        "file_list_header": fl_hdr,
        "file_list_rows": fl_n,
        "file_list_species": sp_thresholds(fl_sp) if fl_sp else {},
    }

    # 6. Check reference tables in atlas-refinement-v2/in/refs
    ref_headers = {}
    for rel in [
        "complex-terms/complex_terms.tsv",
        "tcdb_substrates.tsv",
        "tcdb_families.tsv",
        "tcdb_go.tsv",
        "kegg_link_ko_module.tsv",
        "kegg_list_module.tsv",
        "kegg_list_ko.tsv",
        "taxon-constraints/go-taxon-constraints.tsv",
        "taxon-constraints/ncbi-taxon-hierarchy.tsv",
    ]:
        p = ATLAS_REFS / rel
        if p.exists():
            with open(p) as f:
                lines = [f.readline().rstrip("\n") for _ in range(5)]
            with open(p) as f:
                n_lines = sum(1 for _ in f)
            ref_headers[rel] = {"n_lines": n_lines, "first_5_lines": lines}
    report["atlas_ref_tables"] = ref_headers

    # 7. Extract ONLY swap45 python code (no data/labels) for architectural reference
    swap_code_dir = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s6_within_species/ref_swap45_code")
    swap_code_dir.mkdir(parents=True, exist_ok=True)
    swap_tar = Path("/project/k10018/gspa-v3/out-archive/family-evidence-swap45/family-evidence-swap45.tar.zst")
    if swap_tar.exists():
        cmd = [
            "bash", "-c",
            f"zstd -dc {swap_tar} | tar -xf - -C {swap_code_dir} --wildcards './code/benchmark/v3/family_evidence/network/species_swaps/*.py' './code/benchmark/v3/family_evidence/network/species_swaps/shaheen/*' './in/selection_receipt.json' 2>/dev/null || true"
        ]
        subprocess.run(cmd, check=False)
        report["swap45_extracted_code"] = sorted(str(p.relative_to(swap_code_dir)) for p in swap_code_dir.rglob("*") if p.is_file())

    report["wall_seconds"] = round(time.time() - t0, 2)
    with open(OUT_JSON, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {OUT_JSON} in {report['wall_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
