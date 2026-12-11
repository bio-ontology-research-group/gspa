#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Step 01 (Label-Free):
Select ALL qualifying named AllTheBacteria species (>= 20 HQ-passing genomes on disk; NOT capped at 200),
keeping all HQ genomes for 20..200 and sampling 200 batch-stratified HQ genomes for mega-species > 200.
Outputs:
  - s6_eligible_species.tsv (species, genus, phylum, total_hq_genomes, selected_genomes, n_archives, proposed_split)
  - s6_selected_genomes.parquet (sample, species, genus, phylum, tar_xz, filename_in_tar_xz, shard_id)
  - s6_genecall_plan_32shards.json (bin-packed by tar_xz across 32 shards for fast streaming Pyrodigal)
  - s6_01_select_audit.json
Strictly label-free.
"""
from __future__ import annotations

import csv
import glob
import gzip
import hashlib
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ATB_ROOT = Path("/project/k10018/allthebacteria")
STATUS_GZ = ATB_ROOT / "pipeline/catalog/status.202505.tsv.gz"
FILE_LIST_GZ = ATB_ROOT / "pipeline/catalog/file_list.all.latest.tsv.gz"
W2_GLOB = str(ATB_ROOT / "pipeline/wave2/manifests/w2_*.tsv")
ARCH_DIR = ATB_ROOT / "archives"

S6_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s6_within_species")
WORK_DIR = S6_DIR / "work"

SEED = 2026121106
MIN_HQ = 20
MAX_PER_SPECIES = 200
N_SHARDS = 32


def is_named_species(sp: str) -> bool:
    sp = (sp or "").strip()
    if not sp or sp.lower() in ("unknown", "unclassified", "na") or " " not in sp:
        return False
    parts = sp.split()
    if len(parts) < 2:
        return False
    if parts[1].lower() in ("sp.", "sp", "cf.", "aff.", "genomosp.", "bacterium", "archaeon"):
        return False
    return True


def genus_of(sp: str) -> str:
    return sp.split()[0].split("_")[0]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.time()
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    present_archives = {p.name for p in ARCH_DIR.glob("*.tar.xz")}
    print(f"Present ATB .tar.xz archives on disk: {len(present_archives):,}", flush=True)

    # 1. Load HQ PASS samples from status.202505.tsv.gz
    hq_pass: set[str] = set()
    with gzip.open(STATUS_GZ, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_s = hdr.index("Sample")
        i_st = hdr.index("Status")
        i_hq = hdr.index("HQ_filter")
        for line in fh:
            ps = line.rstrip("\n").split("\t")
            if ps[i_st] == "PASS" and ps[i_hq] == "PASS":
                hq_pass.add(ps[i_s])
    print(f"Loaded {len(hq_pass):,} HQ_filter=PASS samples ({time.time()-t0:.1f}s)", flush=True)

    # 2. Scan all 1,027 wave2 manifests for (sample, species, phylum, tar_xz, filename_in_tar_xz)
    #    keeping only HQ PASS samples whose archive is present on disk
    species_rows: dict[str, list[tuple[str, str, str]]] = defaultdict(list)  # sp -> [(sample, tar_xz, member)]
    species_phylum_votes: dict[str, Counter] = defaultdict(Counter)
    seen_samples: set[str] = set()

    for mf in sorted(glob.glob(W2_GLOB)):
        with open(mf, "r", encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            i_samp = hdr.index("sample")
            i_tar = hdr.index("tar_xz")
            i_fn = hdr.index("filename_in_tar_xz")
            i_sp = hdr.index("species")
            i_ph = hdr.index("phylum") if "phylum" in hdr else -1
            for line in fh:
                ps = line.rstrip("\n").split("\t")
                samp = ps[i_samp]
                if samp not in hq_pass or samp in seen_samples:
                    continue
                tar_xz = ps[i_tar]
                if tar_xz not in present_archives:
                    continue
                sp = ps[i_sp].strip()
                if not is_named_species(sp):
                    continue
                seen_samples.add(samp)
                species_rows[sp].append((samp, tar_xz, ps[i_fn]))
                if i_ph >= 0 and i_ph < len(ps):
                    ph = ps[i_ph].strip()
                    if ph and ph != "p__Unclassified_Bacteria":
                        species_phylum_votes[sp][ph] += 1

    print(f"Scanned wave2 manifests: {len(seen_samples):,} HQ named-species genomes across {len(species_rows):,} species ({time.time()-t0:.1f}s)", flush=True)

    # 3. Keep ALL named species with >= MIN_HQ HQ genomes (ZERO 200-species cap!)
    qual_species = sorted(
        [(sp, len(rows)) for sp, rows in species_rows.items() if len(rows) >= MIN_HQ],
        key=lambda x: (-x[1], x[0]),
    )
    print(f"Qualifying named species (>= {MIN_HQ} HQ genomes): {len(qual_species):,}", flush=True)

    # 4. Propose deterministic genus-blocked 50/50 tuning vs heldout split stratified by phylum
    by_phylum_genera: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    sp_phylum: dict[str, str] = {}
    for sp, _ in qual_species:
        ph = species_phylum_votes[sp].most_common(1)[0][0] if species_phylum_votes[sp] else "p__Unknown"
        sp_phylum[sp] = ph
        by_phylum_genera[ph][genus_of(sp)].append(sp)

    sp_proposed_split: dict[str, str] = {}
    split_sp_counts = Counter()
    split_gen_counts = Counter()
    for ph in sorted(by_phylum_genera.keys(), key=lambda p: (-sum(len(v) for v in by_phylum_genera[p].values()), p)):
        genera_sorted = sorted(by_phylum_genera[ph].items(), key=lambda kv: (-len(kv[1]), kv[0]))
        ph_loads = [0, 0]
        for gen, sps in genera_sorted:
            # Assign entire genus to the lighter side within this phylum (breaking ties by global load)
            if ph_loads[0] < ph_loads[1]:
                side = 0
            elif ph_loads[1] < ph_loads[0]:
                side = 1
            else:
                side = 0 if split_sp_counts["tuning"] <= split_sp_counts["heldout"] else 1
            label = "tuning" if side == 0 else "heldout"
            ph_loads[side] += len(sps)
            split_sp_counts[label] += len(sps)
            split_gen_counts[label] += 1
            for sp in sps:
                sp_proposed_split[sp] = label

    # 5. Select genomes per species: ALL if <= MAX_PER_SPECIES, else batch-stratified MAX_PER_SPECIES
    rng = np.random.default_rng(SEED)
    sp_meta_rows = []
    selected_genomes = []
    for sp, total_hq in qual_species:
        rows = sorted(species_rows[sp], key=lambda x: (x[1], x[0]))
        if len(rows) <= MAX_PER_SPECIES:
            sel = rows
        else:
            # Stratified across tar_xz batches so mega-species span all Miniphy subclusters
            by_tar: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
            for r in rows:
                by_tar[r[1]].append(r)
            tars = sorted(by_tar.keys())
            sel = []
            # Proportional allocation across batches, min 1 per batch if <= MAX_PER_SPECIES batches
            if len(tars) >= MAX_PER_SPECIES:
                chosen_tars = sorted(int(i) for i in rng.choice(len(tars), size=MAX_PER_SPECIES, replace=False))
                for ti in chosen_tars:
                    bucket = by_tar[tars[ti]]
                    sel.append(bucket[int(rng.integers(0, len(bucket)))])
            else:
                # Round-robin proportional allocation
                quotas = {}
                rem = MAX_PER_SPECIES
                for t in tars:
                    q = max(1, int(round(MAX_PER_SPECIES * len(by_tar[t]) / len(rows))))
                    q = min(q, len(by_tar[t]))
                    quotas[t] = q
                # Adjust sum to exactly MAX_PER_SPECIES
                while sum(quotas.values()) > MAX_PER_SPECIES:
                    cand = max([t for t in tars if quotas[t] > 1], key=lambda t: quotas[t])
                    quotas[cand] -= 1
                while sum(quotas.values()) < MAX_PER_SPECIES:
                    cand = max([t for t in tars if quotas[t] < len(by_tar[t])], key=lambda t: len(by_tar[t]) - quotas[t])
                    quotas[cand] += 1
                for t in tars:
                    bucket = by_tar[t]
                    q = quotas[t]
                    if q >= len(bucket):
                        sel.extend(bucket)
                    else:
                        idx = sorted(int(i) for i in rng.choice(len(bucket), size=q, replace=False))
                        sel.extend(bucket[i] for i in idx)
            sel.sort(key=lambda x: x[0])

        n_arch = len({r[1] for r in sel})
        ph = sp_phylum[sp]
        gen = genus_of(sp)
        sp_meta_rows.append({
            "species": sp,
            "genus": gen,
            "phylum": ph,
            "total_hq_genomes": total_hq,
            "selected_genomes": len(sel),
            "n_archives": n_arch,
            "proposed_split": sp_proposed_split[sp],
        })
        for samp, tar_xz, member in sel:
            selected_genomes.append((samp, sp, gen, ph, tar_xz, member))

    # 6. Greedy bin-pack archives across N_SHARDS so each shard streams each .tar.xz at most once!
    tar_to_rows: dict[str, list[tuple[str, str, str, str, str, str]]] = defaultdict(list)
    for rec in selected_genomes:
        tar_to_rows[rec[4]].append(rec)

    tar_sorted = sorted(tar_to_rows.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    shard_loads = [0] * N_SHARDS
    shard_archives: list[list[str]] = [[] for _ in range(N_SHARDS)]
    tar_to_shard: dict[str, int] = {}
    for tname, recs in tar_sorted:
        s = int(np.argmin(shard_loads))
        tar_to_shard[tname] = s
        shard_loads[s] += len(recs)
        shard_archives[s].append(tname)

    # Write s6_eligible_species.tsv
    sp_tsv = WORK_DIR / "s6_eligible_species.tsv"
    with open(sp_tsv, "wt", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["species", "genus", "phylum", "total_hq_genomes", "selected_genomes", "n_archives", "proposed_split"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(sp_meta_rows)

    # Write s6_selected_genomes.parquet
    tbl = pa.table({
        "sample": pa.array([r[0] for r in selected_genomes], type=pa.string()),
        "species": pa.array([r[1] for r in selected_genomes], type=pa.string()),
        "genus": pa.array([r[2] for r in selected_genomes], type=pa.string()),
        "phylum": pa.array([r[3] for r in selected_genomes], type=pa.string()),
        "tar_xz": pa.array([r[4] for r in selected_genomes], type=pa.string()),
        "filename_in_tar_xz": pa.array([r[5] for r in selected_genomes], type=pa.string()),
        "shard_id": pa.array([tar_to_shard[r[4]] for r in selected_genomes], type=pa.int16()),
    })
    pq.write_table(tbl, WORK_DIR / "s6_selected_genomes.parquet", compression="zstd")

    plan = {
        "n_shards": N_SHARDS,
        "shard_genome_counts": shard_loads,
        "shard_archive_counts": [len(a) for a in shard_archives],
        "shards": {str(i): sorted(shard_archives[i]) for i in range(N_SHARDS)},
    }
    with open(WORK_DIR / "s6_genecall_plan_32shards.json", "w") as f:
        json.dump(plan, f, indent=2)

    phylum_sp_counts = Counter(r["phylum"] for r in sp_meta_rows)
    audit = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "seed": SEED,
        "min_hq_genomes": MIN_HQ,
        "max_per_species": MAX_PER_SPECIES,
        "hq_pass_samples_total": len(hq_pass),
        "hq_named_species_on_disk": len(species_rows),
        "selected_species_count": len(sp_meta_rows),
        "selected_genomes_count": len(selected_genomes),
        "n_distinct_phyla": len(phylum_sp_counts),
        "n_distinct_genera": len({r["genus"] for r in sp_meta_rows}),
        "n_archives_touched": len(tar_to_rows),
        "proposed_split_species": dict(split_sp_counts),
        "proposed_split_genera": dict(split_gen_counts),
        "phylum_species_counts": dict(phylum_sp_counts.most_common(30)),
        "shard_min_max_genomes": [min(shard_loads), max(shard_loads)],
        "s6_eligible_species_sha256": sha256_file(sp_tsv),
    }
    with open(WORK_DIR / "s6_01_select_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
