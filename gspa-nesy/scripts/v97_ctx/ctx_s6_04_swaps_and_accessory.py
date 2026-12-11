#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Step 04 (16-Shard Within-Species Swaps & Accessory Units across All 882 ATB Species):
Processes species shard S (0..15; ~55 complete ATB species, ~5,065 HQ genomes/shard; all 882 named species with >=20 HQ
genomes, capped at 200 stratified HQ genomes for mega-species >200).
Runs the EXACT SAME label-free extraction code across ALL FOUR arms (`REVIEW_scorer.md` Change B + plans/s6):
  1. `real`
  2. `contig_scrambled` (permute fam_id uniformly within each contig)
  3. `genome_scrambled` (permute fam_id uniformly across all contigs of the same genome!)
  4. `moved_var_scrambled` (hold core single-copy anchor genes fixed; permute variable genes across variable slots!)

Extracts BOTH signals cleanly:
  - Signal 6A (`swaps`): conserved single-copy flanking slots (f_L, f_R, dir_code) with 1..3 intervening genes,
    excluding pairs within <=5 genes on any contig in >=2 strains, requiring low within-species strain co-occurrence
    (`cooccur_frac <= 0.15` stored so Step 05 tunes exact cutoff strictly on `split == 'tuning'` species!).
  - Signal 6B (`accessory_units`): variable families (5% <= prev <= 90%, >=5 strains) within <=5 genes on same contig
    with within-species strain Jaccard >= 0.50 and co-localization fraction >= 0.50.
Strictly label-free: zero functional labels read; species split column (`tuning` vs `heldout`) carried passively for Step 05.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
S6_WORK = CTX_DIR / "s6_within_species/work"
SP_DIR = S6_WORK / "species_genes"
OUT_DIR = S6_WORK / "sp_signals"


def process_one_species(sp_tuple: tuple) -> tuple[str, list[tuple], list[tuple], dict]:
    """Process one complete species across all 4 arms in pure int32/NumPy memory."""
    sp, genus, phylum, split, samples_arr, cidx_arr, strand_arr, fam_arr = sp_tuple

    # Encode sample -> 0..G-1 and fam_id -> 0..F-1
    uniq_samples, s_inv = np.unique(samples_arr, return_inverse=True)
    G = len(uniq_samples)
    if G < 20:
        return sp, [], [], {"species": sp, "n_genomes": G, "skipped": True}

    uniq_fams, f_inv = np.unique(fam_arr, return_inverse=True)
    F = len(uniq_fams)
    st_arr = (strand_arr == "+").astype(np.int8) * 2 - 1  # +1 / -1
    s_inv = s_inv.astype(np.int32)
    f_inv = f_inv.astype(np.int32)
    cidx_i = cidx_arr.astype(np.int32)

    # Precompute exact per-family strain presence sets (invariant across all 4 within-genome permutations!)
    # Group genes by (sample, contig_idx) runs (input is ALREADY sorted by sample, contig_idx, pos_in_contig!)
    n_genes = len(s_inv)
    # Count copies per (sample, fam)
    sf_keys = s_inv.astype(np.int64) * np.int64(F) + f_inv.astype(np.int64)
    u_sf, sf_counts = np.unique(sf_keys, return_counts=True)
    u_s = (u_sf // F).astype(np.int32)
    u_f = (u_sf % F).astype(np.int32)

    # Sort by u_f so each family has a contiguous sorted strain array!
    ord_f = np.argsort(u_f, kind="mergesort")
    u_f_s = u_f[ord_f]
    u_s_s = u_s[ord_f]
    sf_c_s = sf_counts[ord_f]

    fam_n_strains = np.zeros(F, dtype=np.int32)
    fam_n_sc = np.zeros(F, dtype=np.int32)
    fam_strains: list[np.ndarray | None] = [None] * F
    if len(u_f_s) > 0:
        cuts = np.flatnonzero(np.diff(u_f_s) != 0) + 1
        starts = np.concatenate(([0], cuts))
        ends = np.concatenate((cuts, [len(u_f_s)]))
        for a0, b0 in zip(starts.tolist(), ends.tolist()):
            fi = int(u_f_s[a0])
            arr_s = u_s_s[a0:b0]
            fam_n_strains[fi] = len(arr_s)
            fam_n_sc[fi] = int(np.sum(sf_c_s[a0:b0] == 1))
            fam_strains[fi] = arr_s

    min_slot_strains = max(10, math.ceil(0.25 * G))
    # Core single-copy anchors for flanking slots (>= 25% strains, >= 90% single-copy where present)
    is_anchor = (fam_n_strains >= min_slot_strains) & (fam_n_sc >= 0.90 * np.maximum(fam_n_strains, 1))
    # Strict fixed core for moved_var_scrambled (>= 90% prevalence, >= 85% single-copy)
    is_fixed_core = (fam_n_strains >= math.ceil(0.90 * G)) & (fam_n_sc >= 0.85 * np.maximum(fam_n_strains, 1))
    # Variable families for accessory units (5% <= prev <= 90%, >= 5 strains)
    min_var = max(5, math.ceil(0.05 * G))
    max_var = math.floor(0.90 * G)
    is_var = (fam_n_strains >= min_var) & (fam_n_strains <= max_var)

    # Identify genome boundaries and contig boundaries once
    g_cuts = np.flatnonzero(np.diff(s_inv) != 0) + 1
    g_starts = np.concatenate(([0], g_cuts))
    g_ends = np.concatenate((g_cuts, [n_genes]))

    c_change = (np.diff(s_inv) != 0) | (np.diff(cidx_i) != 0)
    c_cuts = np.flatnonzero(c_change) + 1
    c_starts = np.concatenate(([0], c_cuts))
    c_ends = np.concatenate((c_cuts, [n_genes]))
    c_sample = s_inv[c_starts]

    seed_base = int(hashlib.md5(sp.encode("utf-8")).hexdigest()[:8], 16)

    def count_shared_strains(fa: int, fb: int) -> int:
        a = fam_strains[fa]
        b = fam_strains[fb]
        if a is None or b is None or len(a) == 0 or len(b) == 0:
            return 0
        if len(a) <= len(b):
            pos = np.searchsorted(b, a)
            return int(np.sum((pos < len(b)) & (b[np.minimum(pos, len(b) - 1)] == a)))
        pos = np.searchsorted(a, b)
        return int(np.sum((pos < len(a)) & (a[np.minimum(pos, len(a) - 1)] == b)))

    swap_rows: list[tuple] = []
    acc_rows: list[tuple] = []
    arm_stats: dict[str, dict[str, int]] = {}

    for arm_idx, arm in enumerate(("real", "contig_scrambled", "genome_scrambled", "moved_var_scrambled")):
        rng = np.random.default_rng(seed_base + arm_idx * 1000003)
        if arm == "real":
            f_arm = f_inv
        elif arm == "contig_scrambled":
            f_arm = f_inv.copy()
            for cs, ce in zip(c_starts.tolist(), c_ends.tolist()):
                if ce - cs > 1:
                    f_arm[cs:ce] = f_arm[cs:ce][rng.permutation(ce - cs)]
        elif arm == "genome_scrambled":
            f_arm = f_inv.copy()
            for gs, ge in zip(g_starts.tolist(), g_ends.tolist()):
                if ge - gs > 1:
                    f_arm[gs:ge] = f_arm[gs:ge][rng.permutation(ge - gs)]
        else:
            # moved_var_scrambled: keep >=90% core single-copy genes FIXED, permute variable positions within each genome!
            f_arm = f_inv.copy()
            for gs, ge in zip(g_starts.tolist(), g_ends.tolist()):
                sub = f_arm[gs:ge]
                vpos = np.flatnonzero(~is_fixed_core[sub])
                if len(vpos) > 1:
                    sub[vpos] = sub[vpos][rng.permutation(len(vpos))]
                    f_arm[gs:ge] = sub

        # Single pass over all contigs: extract (a) conserved flanking slots (1..3 intervening genes),
        # (b) same-contig dist<=5 pairs for swap exclusion, and (c) variable-gene dist<=5 pairs for accessory units!
        slot_strains: dict[tuple[int, int, int], set[int]] = defaultdict(set)
        slot_focal_strains: dict[tuple[int, int, int], dict[int, set[int]]] = defaultdict(lambda: defaultdict(set))
        close_pair_strains: dict[tuple[int, int], set[int]] = defaultdict(set)  # only tracked for pairs that need it
        var_close_strains: dict[tuple[int, int], set[int]] = defaultdict(set)
        var_close_dists: dict[tuple[int, int], list[int]] = defaultdict(list)

        # Pass 1: find slots + variable close pairs
        for cs, ce, samp in zip(c_starts.tolist(), c_ends.tolist(), c_sample.tolist()):
            clen = ce - cs
            if clen < 2:
                continue
            cf = f_arm[cs:ce].tolist()
            cst = st_arr[cs:ce].tolist()

            # A. Conserved flanking slots with 1..3 intervening genes
            if clen >= 3:
                anc_pos = [idx for idx, fi in enumerate(cf) if is_anchor[fi]]
                for ai in range(len(anc_pos) - 1):
                    pL = anc_pos[ai]
                    pR = anc_pos[ai + 1]
                    m = pR - pL - 1
                    if 1 <= m <= 3:
                        fL, dL = cf[pL], cst[pL]
                        fR, dR = cf[pR], cst[pR]
                        if (fL < fR) or (fL == fR and dL <= -dR):
                            dc = (1 if dL > 0 else 0) * 2 + (1 if dR > 0 else 0)
                            skey = (fL, fR, dc)
                        else:
                            dc = (1 if -dR > 0 else 0) * 2 + (1 if -dL > 0 else 0)
                            skey = (fR, fL, dc)
                        slot_strains[skey].add(samp)
                        foc_map = slot_focal_strains[skey]
                        for mid in range(pL + 1, pR):
                            fm = cf[mid]
                            if fm != fL and fm != fR:
                                foc_map[fm].add(samp)

            # B. Variable-gene pairs within <= 5 genes on same contig (for Signal 6B accessory units!)
            v_pos = [idx for idx, fi in enumerate(cf) if is_var[fi]]
            nv = len(v_pos)
            for i in range(nv):
                pi = v_pos[i]
                fi = cf[pi]
                for j in range(i + 1, nv):
                    pj = v_pos[j]
                    dist = pj - pi
                    if dist > 5:
                        break
                    fj = cf[pj]
                    if fi == fj:
                        continue
                    pk = (fi, fj) if fi < fj else (fj, fi)
                    var_close_strains[pk].add(samp)
                    var_close_dists[pk].append(dist)

        # Candidate swap families across valid slots (>= min_slot_strains, 2..25 focals with >=3 strains)
        valid_swap_cand: dict[tuple[int, int], int] = Counter()  # (fa, fb) -> n_slots
        swap_fams_involved: set[int] = set()
        for skey, sset in slot_strains.items():
            if len(sset) < min_slot_strains:
                continue
            fmap = slot_focal_strains[skey]
            qual_focs = [fm for fm, fss in fmap.items() if len(fss) >= 3]
            if not (2 <= len(qual_focs) <= 25):
                continue
            qual_focs.sort()
            for i in range(len(qual_focs)):
                fa = qual_focs[i]
                for j in range(i + 1, len(qual_focs)):
                    fb = qual_focs[j]
                    valid_swap_cand[(fa, fb)] += 1
                    swap_fams_involved.add(fa)
                    swap_fams_involved.add(fb)

        # Pass 2 (ONLY over swap_fams_involved!): check if candidate swap pair ever sits within <= 5 genes in >= 2 strains!
        if valid_swap_cand:
            for cs, ce, samp in zip(c_starts.tolist(), c_ends.tolist(), c_sample.tolist()):
                clen = ce - cs
                if clen < 2:
                    continue
                cf = f_arm[cs:ce].tolist()
                s_pos = [idx for idx, fi in enumerate(cf) if fi in swap_fams_involved]
                ns = len(s_pos)
                for i in range(ns):
                    pi = s_pos[i]
                    fi = cf[pi]
                    for j in range(i + 1, ns):
                        pj = s_pos[j]
                        if pj - pi > 5:
                            break
                        fj = cf[pj]
                        if fi == fj:
                            continue
                        pk = (fi, fj) if fi < fj else (fj, fi)
                        if pk in valid_swap_cand:
                            close_pair_strains[pk].add(samp)

        # Emit clean Signal 6A swaps (not close_pair in >=2 strains, cooccur_frac <= 0.15)
        n_sw = 0
        for (fa, fb), n_sl in valid_swap_cand.items():
            if len(close_pair_strains.get((fa, fb), ())) >= 2:
                continue
            na = int(fam_n_strains[fa])
            nb = int(fam_n_strains[fb])
            sh = count_shared_strains(fa, fb)
            cf_val = sh / float(max(1, min(na, nb)))
            if cf_val <= 0.15:
                swap_rows.append((
                    sp, genus, phylum, split, arm,
                    str(uniq_fams[fa]), str(uniq_fams[fb]),
                    int(n_sl), na, nb, sh, float(cf_val), int(G),
                ))
                n_sw += 1

        # Emit clean Signal 6B accessory units (n_close >= 5, strain_jaccard >= 0.50, close_frac >= 0.50)
        n_ac = 0
        for (fa, fb), cset in var_close_strains.items():
            n_cl = len(cset)
            if n_cl < 5:
                continue
            na = int(fam_n_strains[fa])
            nb = int(fam_n_strains[fb])
            sh = count_shared_strains(fa, fb)
            if sh < 5:
                continue
            jac = sh / float(na + nb - sh)
            cl_frac = n_cl / float(sh)
            if jac >= 0.50 and cl_frac >= 0.50:
                dists = var_close_dists[(fa, fb)]
                dists.sort()
                med_d = float(dists[len(dists) // 2])
                acc_rows.append((
                    sp, genus, phylum, split, arm,
                    str(uniq_fams[fa]), str(uniq_fams[fb]),
                    na, nb, sh, n_cl, float(jac), med_d, int(G),
                ))
                n_ac += 1

        arm_stats[arm] = {"n_swaps": n_sw, "n_acc": n_ac}

    return sp, swap_rows, acc_rows, {"species": sp, "n_genomes": G, "arms": arm_stats}


def main() -> None:
    shard = int(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 32
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    in_pq = SP_DIR / f"sp_shard_{shard:02d}.parquet"
    assert in_pq.exists(), f"Missing {in_pq}"

    tbl = pq.read_table(in_pq, columns=["species", "genus", "phylum", "split", "sample", "contig_idx", "strand", "fam_id"])
    sp_col = tbl["species"].to_numpy(zero_copy_only=False)
    gen_col = tbl["genus"].to_numpy(zero_copy_only=False)
    phy_col = tbl["phylum"].to_numpy(zero_copy_only=False)
    spl_col = tbl["split"].to_numpy(zero_copy_only=False)
    samp_col = tbl["sample"].to_numpy(zero_copy_only=False)
    cidx_col = tbl["contig_idx"].to_numpy(zero_copy_only=False)
    str_col = tbl["strand"].to_numpy(zero_copy_only=False)
    fam_col = tbl["fam_id"].to_numpy(zero_copy_only=False)
    del tbl

    # Split sorted table into per-species tasks
    n = len(sp_col)
    cuts = np.flatnonzero(sp_col[1:] != sp_col[:-1]) + 1
    starts = np.concatenate(([0], cuts))
    ends = np.concatenate((cuts, [n]))
    tasks = []
    for a, b in zip(starts.tolist(), ends.tolist()):
        tasks.append((
            str(sp_col[a]), str(gen_col[a]), str(phy_col[a]), str(spl_col[a]),
            samp_col[a:b], cidx_col[a:b], str_col[a:b], fam_col[a:b],
        ))
    print(f"[S6 04 shard {shard:02d}] Loaded {n:,} genes across {len(tasks)} species ({time.time()-t0:.1f}s); running workers={workers}", flush=True)

    all_swaps: list[tuple] = []
    all_acc: list[tuple] = []
    sp_summaries: list[dict] = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(process_one_species, t) for t in tasks]
        for fut in as_completed(futs):
            _sp, sw, ac, st = fut.result()
            all_swaps.extend(sw)
            all_acc.extend(ac)
            sp_summaries.append(st)

    sw_pq = OUT_DIR / f"s6_swaps_s{shard:02d}.parquet"
    ac_pq = OUT_DIR / f"s6_acc_s{shard:02d}.parquet"

    if all_swaps:
        cols = list(zip(*all_swaps))
        pq.write_table(pa.table({
            "species": pa.array(cols[0], type=pa.string()),
            "genus": pa.array(cols[1], type=pa.string()),
            "phylum": pa.array(cols[2], type=pa.string()),
            "split": pa.array(cols[3], type=pa.string()),
            "arm": pa.array(cols[4], type=pa.string()),
            "fam_a": pa.array(cols[5], type=pa.string()),
            "fam_b": pa.array(cols[6], type=pa.string()),
            "n_slots_in_sp": pa.array(cols[7], type=pa.int32()),
            "n_strains_a": pa.array(cols[8], type=pa.int32()),
            "n_strains_b": pa.array(cols[9], type=pa.int32()),
            "n_shared_strains": pa.array(cols[10], type=pa.int32()),
            "cooccur_frac": pa.array(cols[11], type=pa.float32()),
            "n_genomes_sp": pa.array(cols[12], type=pa.int32()),
        }), sw_pq, compression="zstd")
    else:
        pq.write_table(pa.table({
            "species": pa.array([], type=pa.string()), "genus": pa.array([], type=pa.string()),
            "phylum": pa.array([], type=pa.string()), "split": pa.array([], type=pa.string()),
            "arm": pa.array([], type=pa.string()), "fam_a": pa.array([], type=pa.string()),
            "fam_b": pa.array([], type=pa.string()), "n_slots_in_sp": pa.array([], type=pa.int32()),
            "n_strains_a": pa.array([], type=pa.int32()), "n_strains_b": pa.array([], type=pa.int32()),
            "n_shared_strains": pa.array([], type=pa.int32()), "cooccur_frac": pa.array([], type=pa.float32()),
            "n_genomes_sp": pa.array([], type=pa.int32()),
        }), sw_pq, compression="zstd")

    if all_acc:
        cols = list(zip(*all_acc))
        pq.write_table(pa.table({
            "species": pa.array(cols[0], type=pa.string()),
            "genus": pa.array(cols[1], type=pa.string()),
            "phylum": pa.array(cols[2], type=pa.string()),
            "split": pa.array(cols[3], type=pa.string()),
            "arm": pa.array(cols[4], type=pa.string()),
            "fam_a": pa.array(cols[5], type=pa.string()),
            "fam_b": pa.array(cols[6], type=pa.string()),
            "n_strains_a": pa.array(cols[7], type=pa.int32()),
            "n_strains_b": pa.array(cols[8], type=pa.int32()),
            "n_shared_strains": pa.array(cols[9], type=pa.int32()),
            "n_strains_close": pa.array(cols[10], type=pa.int32()),
            "strain_jaccard": pa.array(cols[11], type=pa.float32()),
            "median_dist_genes": pa.array(cols[12], type=pa.float32()),
            "n_genomes_sp": pa.array(cols[13], type=pa.int32()),
        }), ac_pq, compression="zstd")
    else:
        pq.write_table(pa.table({
            "species": pa.array([], type=pa.string()), "genus": pa.array([], type=pa.string()),
            "phylum": pa.array([], type=pa.string()), "split": pa.array([], type=pa.string()),
            "arm": pa.array([], type=pa.string()), "fam_a": pa.array([], type=pa.string()),
            "fam_b": pa.array([], type=pa.string()), "n_strains_a": pa.array([], type=pa.int32()),
            "n_strains_b": pa.array([], type=pa.int32()), "n_shared_strains": pa.array([], type=pa.int32()),
            "n_strains_close": pa.array([], type=pa.int32()), "strain_jaccard": pa.array([], type=pa.float32()),
            "median_dist_genes": pa.array([], type=pa.float32()), "n_genomes_sp": pa.array([], type=pa.int32()),
        }), ac_pq, compression="zstd")

    arm_tot = defaultdict(lambda: [0, 0])
    for st in sp_summaries:
        for arm, d in st.get("arms", {}).items():
            arm_tot[arm][0] += d["n_swaps"]
            arm_tot[arm][1] += d["n_acc"]
    rec = {
        "shard": shard,
        "wall_seconds": round(time.time() - t0, 2),
        "n_species": len(tasks),
        "n_swap_rows_total": len(all_swaps),
        "n_acc_rows_total": len(all_acc),
        "by_arm": {a: {"swaps": v[0], "acc": v[1]} for a, v in sorted(arm_tot.items())},
    }
    with open(OUT_DIR / f"receipt_s{shard:02d}.json", "w") as f:
        json.dump(rec, f, indent=2)
    print(f"DONE S6 04 shard {shard:02d}: {rec}", flush=True)


if __name__ == "__main__":
    main()
