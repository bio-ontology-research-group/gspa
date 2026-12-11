#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S5 Step 01 (Label-Free):
Build the genome-level habitat, extreme-environment, BacDive enzyme, and ProTraits carbon-source
trait matrix joined onto the 477,050-genome catalog, plus balanced held-out-phyla splits (2-half
and 5-fold phylum-blocked) and within-clade habitat permutation assignments.
Strictly label-free: uses genome metadata & public phenotypic assay tables ONLY (no family labels).
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
S5_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s5_habitat_traits")
WORK_DIR = S5_DIR / "work"
TRAIT_REFS = S5_DIR / "refs"

GCF_RE = re.compile(r"(GC[FA]_\d{9})(?:\.\d+)?")
UNCLASSIFIED_BIOMES = {"gtdb_unclassified", "atb_isolate", "spire_unclassified", "unclassified", "", "null", "NA"}


def load_v80_extremes() -> dict[str, str]:
    idx_path = ARCHIVE_DIR / "gspa-v8.0.tar.index.tsv"
    off = sz = 0
    with open(idx_path) as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[0] == "gspa-v8.0/release/v80_genome_catalog.parquet":
                off, sz = int(ps[4]), int(ps[2])
                break
    import io
    with open(ARCHIVE_DIR / "gspa-v8.0.tar", "rb") as f:
        f.seek(off)
        buf = f.read(sz)
    t = pq.read_table(io.BytesIO(buf), columns=["genome_id", "micront_extremes"])
    out = {}
    for gid, ext in zip(t["genome_id"].to_pylist(), t["micront_extremes"].to_pylist()):
        if ext and ext not in ("null", "NA", ""):
            out[gid] = ext
    return out


def norm_phylum(p: str | None) -> str:
    if not p or p in ("", "p__"):
        return "p__Unclassified"
    if p in ("p__Cyanobacteria", "p__Cyanobacteriota"):
        return "p__Cyanobacteriota"
    if p.startswith("p__Firmicutes") or p.startswith("p__Bacillota"):
        return "p__Bacillota"
    if p in ("p__Actinobacteriota", "p__Actinomycetota"):
        return "p__Actinomycetota"
    if p in ("p__Proteobacteria", "p__Pseudomonadota"):
        return "p__Pseudomonadota"
    if p.startswith("p__Bacteroidota"):
        return "p__Bacteroidota"
    return p


def main() -> None:
    t0 = time.time()
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    meta = pq.read_table(REFS_V96 / "v951_477k_genomes_meta.parquet")
    ext_map = load_v80_extremes()

    g_idxs = meta["g_idx"].to_pylist()
    gids = meta["genome_id"].to_pylist()
    alts = meta["alt_id"].to_pylist()
    phyla_raw = meta["phylum"].to_pylist()
    genera = meta["genus_gtdb"].to_pylist()
    fams_tax = meta["family_gtdb"].to_pylist()
    species = meta["species_gtdb"].to_pylist()
    biomes = meta["biome_harmonized"].to_pylist()
    sources = meta["source_db"].to_pylist()

    # Map normalized GCF/GCA base accession (without version) -> list of g_idx
    acc_to_gidx: dict[str, list[int]] = defaultdict(list)
    acc_ver_to_gidx: dict[str, list[int]] = defaultdict(list)
    phylum_genome_counts = Counter()

    lineage_ids = []
    phyla_norm = []
    genus_ids = []
    family_ids = []
    for gi, gid, alt, ph, ge, fa, sp in zip(g_idxs, gids, alts, phyla_raw, genera, fams_tax, species):
        pn = norm_phylum(ph)
        phyla_norm.append(pn)
        phylum_genome_counts[pn] += 1
        lid = sp.strip() if (sp and sp.strip() not in ("", "s__", "unknown", "unclassified", "NA")) else gid
        lineage_ids.append(lid)
        gid_t = ge.strip() if (ge and ge.strip() not in ("", "g__", "unknown", "unclassified", "NA")) else lid
        genus_ids.append(gid_t)
        fid_t = fa.strip() if (fa and fa.strip() not in ("", "f__", "unknown", "unclassified", "NA")) else gid_t
        family_ids.append(fid_t)
        for s in (gid, alt or ""):
            m = GCF_RE.search(s)
            if m:
                acc_to_gidx[m.group(1)].append(gi)
                acc_ver_to_gidx[m.group(0)].append(gi)

    # Balanced deterministic held-out-phyla split: greedy bin-packing by phylum size into 2 halves & 5 folds
    phyla_sorted = sorted(phylum_genome_counts.items(), key=lambda kv: (-kv[1], kv[0]))
    half_loads = [0, 0]
    phylum_half: dict[str, int] = {}
    fold5_loads = [0] * 5
    phylum_fold5: dict[str, int] = {}
    for pn, cnt in phyla_sorted:
        h = 0 if half_loads[0] <= half_loads[1] else 1
        phylum_half[pn] = h
        half_loads[h] += cnt
        f5 = int(np.argmin(fold5_loads))
        phylum_fold5[pn] = f5
        fold5_loads[f5] += cnt

    # Build HABITAT_BIOME binary target rows (genome-level, curated habitat genomes only)
    # Harmonize desert-combined and chicken-gut-combined alongside canonical biomes
    curated_gidxs = [gi for gi, b in zip(g_idxs, biomes) if (b or "") not in UNCLASSIFIED_BIOMES]
    biome_counts = Counter(b for b in biomes if (b or "") not in UNCLASSIFIED_BIOMES)
    biome_phyla: dict[str, set[str]] = defaultdict(set)
    for b, pn in zip(biomes, phyla_norm):
        if (b or "") not in UNCLASSIFIED_BIOMES:
            biome_phyla[b].add(pn)

    selected_biomes = sorted([b for b, cnt in biome_counts.items() if cnt >= 500 and len(biome_phyla[b]) >= 5])
    # Also add combined desert and chicken-gut
    biome_groups = {b: {b} for b in selected_biomes}
    biome_groups["desert-combined"] = {"empty-quarter-desert", "desert-arid", "terrestrial_desert"}
    biome_groups["chicken-gut-combined"] = {"chicken-avian-gut", "chicken-gut"}

    # Build HABITAT_EXTREME binary targets from micront_extremes
    extreme_tokens = ["thermal", "cold_cryo", "anaerobic", "hypersaline", "alkaline", "acidic", "arid"]
    ext_counts = Counter()
    for gi, gid in zip(g_idxs, gids):
        raw = ext_map.get(gid, "")
        if not raw:
            continue
        toks = set(t.strip() for t in raw.split(";") if t.strip())
        for et in extreme_tokens:
            if et == "arid" and ("arid" in toks or "hyperarid" in toks):
                ext_counts[et] += 1
            elif et in toks:
                ext_counts[et] += 1

    # Join BacDive enzyme assays & ProTraits carbon-source assays onto gtdb_r232 genomes
    trait_rows: list[tuple[int, str, str, int]] = []  # (g_idx, domain_kind, target_label, value 0/1)
    bac_path = TRAIT_REFS / "gapseq_bacdive_enzyme_17893_real.tsv"
    bac_matched_strains = set()
    bac_total_strains = set()
    bac_assays_matched = 0
    if bac_path.exists():
        # Deduplicate per (g_idx, target_label): if conflicting +/- on same genome, drop ambiguous
        bac_votes: dict[tuple[int, str], set[int]] = defaultdict(set)
        with open(bac_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                act = (r.get("activity") or "").strip()
                if act not in ("+", "-"):
                    continue
                gacc = (r.get("genome") or "").strip()
                ec = (r.get("ec") or "").strip()
                enz = (r.get("enzyme") or "").strip()
                if not gacc or not ec:
                    continue
                m = GCF_RE.search(gacc)
                if not m:
                    continue
                bac_total_strains.add(m.group(1))
                matched = acc_ver_to_gidx.get(m.group(0)) or acc_to_gidx.get(m.group(1)) or []
                if matched:
                    bac_matched_strains.add(m.group(1))
                    lbl = f"EC:{ec}|{enz[:40]}"
                    val = 1 if act == "+" else 0
                    for gi in matched:
                        bac_votes[(gi, lbl)].add(val)
        for (gi, lbl), vs in bac_votes.items():
            if len(vs) == 1:
                trait_rows.append((gi, "TRAIT_BACDIVE_ENZYME", lbl, next(iter(vs))))
                bac_assays_matched += 1

    pro_path = TRAIT_REFS / "gapseq_carbon_source_2332_real.tsv"
    pro_matched_strains = set()
    pro_total_strains = set()
    pro_assays_matched = 0
    if pro_path.exists():
        pro_votes: dict[tuple[int, str], set[int]] = defaultdict(set)
        with open(pro_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                pt = r.get("protraits", "").strip().upper()
                if pt not in ("TRUE", "FALSE"):
                    continue
                gacc = r.get("org.gapseq", "").strip()
                sub = r.get("name", "").strip()
                if not gacc or not sub:
                    continue
                m = GCF_RE.search(gacc)
                if not m:
                    continue
                pro_total_strains.add(m.group(1))
                matched = acc_ver_to_gidx.get(m.group(0)) or acc_to_gidx.get(m.group(1)) or []
                if matched:
                    pro_matched_strains.add(m.group(1))
                    val = 1 if pt == "TRUE" else 0
                    for gi in matched:
                        pro_votes[(gi, sub)].add(val)
        for (gi, sub), vs in pro_votes.items():
            if len(vs) == 1:
                trait_rows.append((gi, "TRAIT_PROTRAITS_CARBON", sub, next(iter(vs))))
                pro_assays_matched += 1

    # Save genome split & extreme flags table
    ext_col = [ext_map.get(gid, "") for gid in gids]
    g_tbl = pa.table({
        "g_idx": pa.array(g_idxs, type=pa.int32()),
        "genome_id": pa.array(gids, type=pa.string()),
        "source_db": pa.array(sources, type=pa.string()),
        "lineage_id": pa.array(lineage_ids, type=pa.string()),
        "genus_id": pa.array(genus_ids, type=pa.string()),
        "family_id": pa.array(family_ids, type=pa.string()),
        "phylum_norm": pa.array(phyla_norm, type=pa.string()),
        "phylum_half": pa.array([phylum_half[p] for p in phyla_norm], type=pa.int8()),
        "phylum_fold5": pa.array([phylum_fold5[p] for p in phyla_norm], type=pa.int8()),
        "biome_harmonized": pa.array([b or "unclassified" for b in biomes], type=pa.string()),
        "has_curated_habitat": pa.array([(b or "") not in UNCLASSIFIED_BIOMES for b in biomes], type=pa.bool_()),
        "micront_extremes": pa.array(ext_col, type=pa.string()),
    })
    pq.write_table(g_tbl, WORK_DIR / "s5_genomes_habitats_splits.parquet", compression="zstd")

    t_tbl = pa.table({
        "g_idx": pa.array([r[0] for r in trait_rows], type=pa.int32()),
        "domain_kind": pa.array([r[1] for r in trait_rows], type=pa.string()),
        "target_label": pa.array([r[2] for r in trait_rows], type=pa.string()),
        "trait_val": pa.array([r[3] for r in trait_rows], type=pa.int8()),
    })
    pq.write_table(t_tbl, WORK_DIR / "s5_measured_traits_by_genome.parquet", compression="zstd")

    # Count distinct traits with >= 10 pos and >= 10 neg matched genomes
    tr_pos = Counter((r[1], r[2]) for r in trait_rows if r[3] == 1)
    tr_neg = Counter((r[1], r[2]) for r in trait_rows if r[3] == 0)
    qual_bac = [k[1] for k in tr_pos if k[0] == "TRAIT_BACDIVE_ENZYME" and tr_pos[k] >= 10 and tr_neg[k] >= 10]
    qual_pro = [k[1] for k in tr_pos if k[0] == "TRAIT_PROTRAITS_CARBON" and tr_pos[k] >= 10 and tr_neg[k] >= 10]

    audit = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "n_genomes_total": len(g_idxs),
        "n_genomes_curated_habitat": len(curated_gidxs),
        "phylum_half_loads": half_loads,
        "phylum_fold5_loads": fold5_loads,
        "n_selected_biome_targets": len(biome_groups),
        "selected_biome_targets": sorted(biome_groups.keys()),
        "extreme_counts": dict(ext_counts),
        "bacdive": {
            "total_strains_in_tsv": len(bac_total_strains),
            "matched_strains_in_477k": len(bac_matched_strains),
            "matched_unambiguous_genome_assays": bac_assays_matched,
            "n_enzymes_ge10pos_ge10neg": len(qual_bac),
            "sample_enzymes": sorted(qual_bac)[:15],
        },
        "protraits": {
            "total_strains_in_tsv": len(pro_total_strains),
            "matched_strains_in_477k": len(pro_matched_strains),
            "matched_unambiguous_genome_assays": pro_assays_matched,
            "n_substrates_ge10pos_ge10neg": len(qual_pro),
            "sample_substrates": sorted(qual_pro)[:15],
        },
    }
    with open(WORK_DIR / "s5_01_prep_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
