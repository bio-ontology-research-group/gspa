#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — W0 Read-Only Data Dictionary Probe.
Reads ONLY parquet footers (direct and zero-extract byte-sliced inside .tar archives),
small text/JSON/TSV headers, and public/reference metadata.
Strictly NEVER reads sealed folders (eval_sealed/, gspa-v96-sealed/, v921_holdout/)
and NEVER inspects labels of any hidden/banned family.
"""
from __future__ import annotations

import gzip
import io
import json
import os
import sqlite3
import subprocess
import time
from pathlib import Path

import pyarrow.parquet as pq

OUT_JSON = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/w0_data_dict/p0_probe_results.json")
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")


class TarSliceFile(io.RawIOBase):
    """Read-only seekable slice of a .tar file so pyarrow can read parquet footers without extraction."""

    def __init__(self, tar_path: Path, offset: int, size: int):
        self._fd = os.open(str(tar_path), os.O_RDONLY)
        self._offset = offset
        self._size = size
        self._pos = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self._pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            new_pos = offset
        elif whence == io.SEEK_CUR:
            new_pos = self._pos + offset
        elif whence == io.SEEK_END:
            new_pos = self._size + offset
        else:
            raise ValueError(f"Invalid whence: {whence}")
        if new_pos < 0:
            raise ValueError("Negative seek position")
        self._pos = min(new_pos, self._size)
        return self._pos

    def readinto(self, b) -> int:
        rem = self._size - self._pos
        if rem <= 0:
            return 0
        n = min(len(b), rem)
        chunk = os.pread(self._fd, n, self._offset + self._pos)
        got = len(chunk)
        b[:got] = chunk
        self._pos += got
        return got

    def close(self) -> None:
        if self._fd >= 0:
            os.close(self._fd)
            self._fd = -1
        super().close()


def probe_parquet(path: Path) -> dict:
    if not path.exists():
        return {"exists": False, "path": str(path)}
    st = path.stat()
    pf = pq.ParquetFile(str(path))
    md = pf.metadata
    schema = {f.name: str(f.type) for f in pf.schema_arrow}
    return {
        "exists": True,
        "path": str(path),
        "size_bytes": st.st_size,
        "num_rows": md.num_rows,
        "num_row_groups": md.num_row_groups,
        "num_columns": len(schema),
        "schema": schema,
    }


def load_tar_index(tar_name: str) -> dict[str, tuple[int, int, str]]:
    idx: dict[str, tuple[int, int, str]] = {}
    p = ARCHIVE_DIR / f"{tar_name}.index.tsv"
    if not p.exists():
        return idx
    with open(p, "r", encoding="utf-8") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 5 and parts[1] == "f":
                idx[parts[0]] = (int(parts[4]), int(parts[2]), parts[3])
    return idx


def probe_tar_parquet(tar_name: str, idx: dict[str, tuple[int, int, str]], member: str) -> dict:
    tar_path = ARCHIVE_DIR / tar_name
    if member not in idx:
        return {"exists": False, "tar": str(tar_path), "member": member}
    off, sz, sha = idx[member]
    with TarSliceFile(tar_path, off, sz) as raw:
        buf = io.BufferedReader(raw, buffer_size=1024 * 1024)
        pf = pq.ParquetFile(buf)
        md = pf.metadata
        schema = {f.name: str(f.type) for f in pf.schema_arrow}
    return {
        "exists": True,
        "tar": str(tar_path),
        "member": member,
        "offset": off,
        "size_bytes": sz,
        "sha256": sha,
        "num_rows": md.num_rows,
        "num_row_groups": md.num_row_groups,
        "num_columns": len(schema),
        "schema": schema,
    }


def probe_tar_gz_head(tar_name: str, idx: dict[str, tuple[int, int, str]], member: str, n_lines: int = 3) -> dict:
    tar_path = ARCHIVE_DIR / tar_name
    if member not in idx:
        return {"exists": False, "tar": str(tar_path), "member": member}
    off, sz, sha = idx[member]
    lines = []
    with TarSliceFile(tar_path, off, sz) as raw:
        with gzip.GzipFile(fileobj=io.BufferedReader(raw), mode="rb") as gz:
            for _ in range(n_lines):
                ln = gz.readline()
                if not ln:
                    break
                lines.append(ln.decode("utf-8", errors="replace").rstrip("\n")[:240])
    return {
        "exists": True,
        "tar": str(tar_path),
        "member": member,
        "offset": off,
        "size_bytes": sz,
        "sha256": sha,
        "head": lines,
    }


def main() -> None:
    t0 = time.time()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    res: dict = {"timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # 1. Direct parquet files on /project
    direct_parquets = {
        # Genome & lineage & shared_refs
        "lineage_and_habitat_477k": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/lineage_and_habitat_477k.parquet",
        "genome_join_keys_477k": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/genome_join_keys_477k.parquet",
        "v951_477k_genomes_meta": "/project/k10018/gspa-v3/gspa-v9.6/refs/v951_477k_genomes_meta.parquet",
        "v80_genome_catalog": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/refs_ctx/v80_genome_catalog.parquet",
        "fam_vocab_all_multi": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/fam_vocab_all_multi.parquet",
        "fam_lineage_stats": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/fam_lineage_stats.parquet",
        "banlist_all_165902": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/banlist_all_165902.parquet",
        "antifam_all": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/antifam_all.parquet",
        "dev_clean_all": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/dev_clean_all.parquet",
        "dev_annot_strata_clean": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/dev_annot_strata_clean.parquet",
        "v95_seq_baseline_nonbanned": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/v95_seq_baseline_nonbanned.parquet",
        "v951_planetary_140p26m_go_ia2_ge50": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/refs_ctx/v951_planetary_140p26m_go_ia2_ge50.parquet",
        "v951_eq_rakpr_722_genes": "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/refs_ctx/v951_eq_rakpr_722_genes.parquet",
        # v9.6 refs
        "v96_family_crosswalk": "/project/k10018/gspa-v3/gspa-v9.6/refs/a01_crosswalk/v96_family_crosswalk.parquet",
        "v96_atlas_to_v951_bridge": "/project/k10018/gspa-v3/gspa-v9.6/refs/a01_crosswalk/v96_atlas_to_v951_bridge.parquet",
        "v96_statement_to_go_map": "/project/k10018/gspa-v3/gspa-v9.6/refs/a02_go_and_rfam/v96_statement_to_go_map.parquet",
        "v93_16p7m_fam_vocab": "/project/k10018/gspa-v3/gspa-v9.6/refs/v93_16p7m_fam_vocab.parquet",
        "v93_476k_fam_operon_edges_16p7m": "/project/k10018/gspa-v3/gspa-v9.6/refs/v93_476k_fam_operon_edges_16p7m.parquet",
        "v951_eq_rakpr_operon_edges": "/project/k10018/gspa-v3/gspa-v9.6/refs/v951_eq_rakpr_operon_edges.parquet",
        "v81_p_novel_profile_hmm_master": "/project/k10018/gspa-v3/gspa-v9.6/refs/v81_p_novel_profile_hmm_master.parquet",
        "v81_canon_amr_def_master": "/project/k10018/gspa-v3/gspa-v9.6/refs/v81_canon_amr_def_master.parquet",
        "v951_eq_rakpr_72k_hmm_master": "/project/k10018/gspa-v3/gspa-v9.6/refs/v951_eq_rakpr_72k_hmm_master.parquet",
        "v72_specialist_defense_and_expert": "/project/k10018/gspa-v3/gspa-v9.6/refs/v72_specialist_defense_and_expert.parquet",
        "b3_pdb_manifest": "/project/k10018/gspa-v3/gspa-v9.6/refs/b3_pdb_manifest.parquet",
        "v5_c1_foldseek_template_hub_audit": "/project/k10018/gspa-v3/gspa-v9.6/refs/v5_c1_foldseek_template_hub_audit.parquet",
        # v9.6.1 release (5 parquets)
        "v961_chemistry_class_ec3": "/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/v96_layerB_chemistry_class_ec3.parquet",
        "v961_exact_ec4_fold_only": "/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/v96_layerB_exact_ec4_fold_only.parquet",
        "v961_systems_operon": "/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/v96_layerB_systems_operon.parquet",
        "v961_riboswitch_207k": "/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/v96_layerB_riboswitch_207k.parquet",
        "v961_summary_by_family": "/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/v96_layerB_summary_by_family.parquet",
        # v9.6 stage B/C side tables
        "c4_domain_chop_ec3_fallback": "/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c4_domain_chop_60k/c4_layerB_domain_chop_ec3_fallback.parquet",
        "c4_merizo_domains_60k": "/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c4_domain_chop_60k/c4_merizo_domains_60k.parquet",
        "c1_members_vs_sprot": "/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c1_members_vs_sprot/c1_members_vs_sprot.parquet",
        "b4e2_riboswitch_207k_all_arms": "/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e2_riboswitch_207k/b4e2_layerB_riboswitch_207k.parquet",
        # Frozen context-round tables (s1..s7)
        "ctx_s1_partner_pairs": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s1_same_position/s1_partner_pairs.parquet",
        "ctx_s1_function_calls": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s1_same_position/s1_function_calls.parquet",
        "ctx_s1_uncapped_sw_flips": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s1_same_position/s1_uncapped_sw_flips.parquet",
        "ctx_s2_neighbours_process": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet",
        "ctx_s3_system_members": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s3_system_members/s3_system_members_predictions.parquet",
        "ctx_s3_masked_anchors": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s3_system_members/s3_masked_anchors.parquet",
        "ctx_s4_complex_pairs": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s4_complex_subunits/s4_complex_pairs.parquet",
        "ctx_s4_complex_subunits": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s4_complex_subunits/s4_complex_subunits.parquet",
        "ctx_s4_members_vs_sprot": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s4_complex_subunits/s4_members_vs_sprot.parquet",
        "ctx_s5_habitat_traits": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s5_habitat_traits/s5_habitat_traits_predictions.parquet",
        "ctx_s6_swaps": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s6_within_species/s6_swaps_predictions.parquet",
        "ctx_s6_accessory_units": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s6_within_species/s6_accessory_units_predictions.parquet",
        "ctx_s7_catalog_flags": "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s7_lineage_rules/s7_catalog_flags.parquet",
        # Atlas v1 legacy family metadata
        "atlas_family_qc_and_metadata": "/project/k10018/gspa-atlas-v1/atlas_parquet/family_qc_and_metadata.parquet",
    }
    res["direct_parquets"] = {k: probe_parquet(Path(v)) for k, v in direct_parquets.items()}

    # 2. Archived parquets inside scratch-archive-20261210/*.tar (zero extraction via pread!)
    tar_specs = {
        "gspa-v9.5.tar": [
            "gspa-v9.5/release/v95_core_16p7m_family_go_ge20.parquet",
            "gspa-v9.5/release/v95_tier1_38p35m_family_go_ge20.parquet",
            "gspa-v9.5/release/v95_tier2_85p14m_singletons_go_ge20.parquet",
            "gspa-v9.5/release/v95_core_16p7m_family_flags.parquet",
            "gspa-v9.5/release/v95_tier1_38p35m_family_flags.parquet",
            "gspa-v9.5/release/v95_tier2_85p14m_singletons_flags.parquet",
            "gspa-v9.5/release/v95_planetary_140m_go_ia2_ge50.parquet",
        ],
        "gspa-v9.5.1.tar": [
            "gspa-v9.5.1/release/v951_eq_rakpr_722_genomes.parquet",
            "gspa-v9.5.1/release/v951_477k_genome_coverage.parquet",
            "gspa-v9.5.1/release/v951_eq_rakpr_722_genome_family_edges.parquet",
            "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_flags.parquet",
            "gspa-v9.5.1/release/v951_eq_rakpr_72k_new_entries_go_ge20.parquet",
        ],
        "gspa-v9.4.2.tar": [
            "gspa-v9.4.2/release/v942_hgt_strict_verified_events.parquet",
            "gspa-v9.4.2/release/v942_hgt_all_589k_chimerism_annotated.parquet",
        ],
        "gspa-v9.3.tar": [
            "gspa-v9.3/release/v93_planetary_hgt_unified_events.parquet",
            "gspa-v9.3/release/v93_planetary_hgt_unified_reconciliation.parquet",
            "gspa-v9.3/release/v93_hyphy_dark_100pct_planetary.parquet",
        ],
        "gspa-v8.0.tar": [
            "gspa-v8.0/release/v80_family_planetary_summary.parquet",
            "gspa-v8.0/release/v80_planetary_operon_pairs.parquet",
            "gspa-v8.0/release/v80_dnds_whole_gene.parquet",
            "gspa-v8.0/release/v80_mk_within_species.parquet",
            "gspa-v8.0/release/v80_biome_selection_contrast.parquet",
        ],
        "gspa-v8.1.tar": [
            "gspa-v8.1/release/v81_esmfold_dark_monomers_3d_fel.parquet",
            "gspa-v8.1/release/v81_boltz10k_deep_msa_complexes.parquet",
            "gspa-v8.1/release/v81_afdb214M_top20k_benchmark.parquet",
            "gspa-v8.1/release/v81_prostt5_pdb2026_hits.parquet",
            "gspa-v8.1/release/v81_hyphy_tree_selection.parquet",
            "gspa-v8.1/release/v81_mk_asymptotic_fixed.parquet",
        ],
        "gspa-v7.2.tar": [
            "gspa-v7.2/release/v72_new_t1prok3di_calls.parquet",
            "gspa-v7.2/release/v72_core_annotations.parquet",
        ],
        "gspa-ml-v5.tar": [
            "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet",
            "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet",
            "gspa-ml-v5/out/v5_c1_surgical_foldseek_ec.parquet",
            "gspa-ml-v5/out/v5_b2_profile_vs_sprot.parquet",
            "gspa-ml-v5/out/v5_b2_profile_vs_t1prok.parquet",
        ],
    }
    tar_results = {}
    idx_cache = {}
    for tname, members in tar_specs.items():
        idx = load_tar_index(tname)
        idx_cache[tname] = idx
        tar_results[tname] = {m: probe_tar_parquet(tname, idx, m) for m in members}
    res["tar_parquets"] = tar_results

    # 3. All 16 gspa-v8.0/work/all_v8_genes/*.parquet shards (exact row sum via parquet footers!)
    idx80 = idx_cache["gspa-v8.0.tar"]
    v8_gene_shards = sorted(m for m in idx80 if m.startswith("gspa-v8.0/work/all_v8_genes/") and m.endswith(".parquet"))
    shard_info = {}
    total_v8_genes = 0
    total_v8_bytes = 0
    for m in v8_gene_shards:
        info = probe_tar_parquet("gspa-v8.0.tar", idx80, m)
        shard_info[m] = {"num_rows": info.get("num_rows"), "size_bytes": info.get("size_bytes"), "offset": info.get("offset")}
        if info.get("num_rows"):
            total_v8_genes += info["num_rows"]
        if info.get("size_bytes"):
            total_v8_bytes += info["size_bytes"]
    sample_gene_schema = probe_tar_parquet("gspa-v8.0.tar", idx80, v8_gene_shards[0]).get("schema", {}) if v8_gene_shards else {}
    res["v80_all_v8_genes"] = {
        "n_shards": len(v8_gene_shards),
        "total_rows": total_v8_genes,
        "total_bytes": total_v8_bytes,
        "schema": sample_gene_schema,
        "shards": shard_info,
    }

    # 4. Sample v9.3 tree shard headers (hgt_10sp_out & hyphy_dark_out)
    idx93 = idx_cache["gspa-v9.3.tar"]
    res["v93_tree_shards"] = {
        "n_hgt_10sp_tree_shards": sum(1 for m in idx93 if "hgt_10sp_out/" in m and m.endswith("_trees.tsv.gz")),
        "n_hyphy_dark_tree_shards": sum(1 for m in idx93 if "hyphy_dark_out/" in m and m.endswith("_trees.tsv.gz")),
        "sample_hgt_10sp": probe_tar_gz_head("gspa-v9.3.tar", idx93, "gspa-v9.3/work/planetary_phylogeny/hgt_10sp_out/shard_000_trees.tsv.gz", 3),
        "sample_hyphy_dark": probe_tar_gz_head("gspa-v9.3.tar", idx93, "gspa-v9.3/work/planetary_phylogeny/hyphy_dark_out/shard_000_trees.tsv.gz", 3),
    }

    # 5. Check prefix counts in v96_family_crosswalk & source_db / isolate-vs-bin / biome in lineage_and_habitat_477k (via DuckDB, strictly non-label!)
    duckdb_bin = "/project/k10018/sw/bin/duckdb"
    sql = """
    SELECT 'xwalk_prefix', id_prefix, v95_tier, COUNT(*) FROM read_parquet('/project/k10018/gspa-v3/gspa-v9.6/refs/a01_crosswalk/v96_family_crosswalk.parquet') GROUP BY 1,2,3 ORDER BY 2,3;
    SELECT 'lh_src', source_db, COUNT(*), SUM(CASE WHEN completeness>=90 AND contamination<5 THEN 1 ELSE 0 END) AS n_hq, SUM(CASE WHEN biome_harmonized NOT IN ('gtdb_unclassified','atb_isolate','spire_unclassified','unclassified','') AND biome_harmonized IS NOT NULL THEN 1 ELSE 0 END) AS n_hab FROM read_parquet('/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/lineage_and_habitat_477k.parquet') GROUP BY 1,2 ORDER BY 2;
    SELECT 'v951_go_tier', tier, COUNT(*), COUNT(DISTINCT seq_id) FROM read_parquet('/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/refs_ctx/v951_planetary_140p26m_go_ia2_ge50.parquet') GROUP BY 1,2 ORDER BY 2;
    SELECT 's2_arm_kind', arm, statement_kind, COUNT(*) FROM read_parquet('/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet') GROUP BY 1,2,3 ORDER BY 2,3;
    """
    out = subprocess.check_output([duckdb_bin, ":memory:", "-csv", "-c", sql], text=True)
    res["duckdb_checks"] = out.strip().splitlines()

    # 6. Check Empty Quarter lat/lon coordinates existence
    eq_coord_hits = []
    for p in sorted(Path("/project/k10018/empty-quarter-zenodo-v1.0.0").glob("*.tsv")) + sorted(Path("/project/k10018/empty-quarter/meta").glob("*.tsv")):
        try:
            with open(p, "r", encoding="utf-8", errors="replace") as f:
                hdr = f.readline().strip()
            if any(k in hdr.lower() for k in ["lat", "lon", "coord", "gps", "elev", "ph", "temp", "isolate"]):
                eq_coord_hits.append({"file": str(p), "header": hdr[:300]})
        except Exception:
            pass
    res["eq_coord_header_hits"] = eq_coord_hits

    # 7. Check key software versions in eq-biodt-revision & system
    vers = {}
    for label, cmd in [
        ("eq_biodt_python", ["/project/k10018/sw/envs/eq-biodt-revision/bin/python", "-c",
                             "import sys, duckdb, pyarrow, numpy, pandas, scipy; print(sys.version.split()[0], 'duckdb', duckdb.__version__, 'pyarrow', pyarrow.__version__, 'numpy', numpy.__version__, 'pandas', pandas.__version__, 'scipy', scipy.__version__)"]),
        ("duckdb_cli", ["/project/k10018/sw/bin/duckdb", "--version"]),
    ]:
        try:
            vers[label] = subprocess.check_output(cmd, text=True, stderr=subprocess.STDOUT).strip()
        except Exception as e:
            vers[label] = f"ERR: {e}"
    res["versions"] = vers

    # 8. Check key reference FASTAs & tar sizes
    ref_files = [
        ("gspa-v8.0.tar", "gspa-v8.0/work/ref_db/gspa_ref_10M.faa"),
        ("gspa-v8.0.tar", "gspa-v8.0/work/planetary_novel_P_reps.faa.gz"),
        ("gspa-v9.5.tar", "gspa-v9.5/addon-eq-rakpr/map/new_entries.faa"),
        ("gspa-v9.4.2.tar", "gspa-v9.4.2/web-seqs/served.faa.zst"),
    ]
    res["ref_fastas_in_tar"] = {}
    for tname, member in ref_files:
        idx = idx_cache.get(tname) or load_tar_index(tname)
        if member in idx:
            off, sz, sha = idx[member]
            res["ref_fastas_in_tar"][f"{tname}::{member}"] = {"offset": off, "size_bytes": sz, "sha256": sha}

    # Count stage3b / stage3c shards in v8.0
    res["v80_rep90_shards"] = {
        "stage3b_rep90_faa_gz": {
            "count": sum(1 for m in idx80 if m.startswith("gspa-v8.0/work/stage3b/") and m.endswith("_rep90.faa.gz")),
            "total_bytes": sum(idx80[m][1] for m in idx80 if m.startswith("gspa-v8.0/work/stage3b/") and m.endswith("_rep90.faa.gz")),
        },
        "stage3c_unmatched_rep90_faa_gz": {
            "count": sum(1 for m in idx80 if m.startswith("gspa-v8.0/work/stage3c/") and m.endswith("_unmatched_rep90.faa.gz")),
            "total_bytes": sum(idx80[m][1] for m in idx80 if m.startswith("gspa-v8.0/work/stage3c/") and m.endswith("_unmatched_rep90.faa.gz")),
        },
    }

    res["wall_seconds"] = round(time.time() - t0, 2)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"DONE in {res['wall_seconds']}s -> {OUT_JSON} ({OUT_JSON.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
