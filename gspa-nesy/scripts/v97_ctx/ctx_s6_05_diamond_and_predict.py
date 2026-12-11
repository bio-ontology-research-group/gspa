#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S6 Step 05 (DIAMOND --ultra-sensitive -e 1e-3 + Foldseek Homology Check,
Tuning-Species-Only Calibration, & Full 882-Species Predictions for Swaps & Accessory Units):

Scope (stated everywhere per REVIEW_scorer.md):
  - All 882 named AllTheBacteria species with >= 20 HQ genomes (81,083 selected HQ genomes; deterministic
    stratified 200-genome cap for mega-species > 200 HQ genomes).
  - Mapping proteins to catalog families at >= 50% id / >= 80% cov assigned MEMBERSHIP ONLY (zero labels rode along).

Strict blindness & honesty:
  - Runs `diamond blastp --ultra-sensitive -e 1e-3` on ALL swap candidate families (both catalog E/F/G/P/R reps
    and novel WS* reps) PLUS 100% label-free Foldseek structural overlap (sprot + t1prok, e<=1e-3).
  - Separates detectable homologs (`~is_non_homologous`) and EXCLUDES them from headline!
  - Tunes thresholds/tiers/stated_error_dev STRICTLY on `split == 'tuning'` species (from public/s6_species_split.tsv)
    AND clean `dev_clean_all` families (ZERO banned families, ZERO inspection of `heldout` species during tuning!).
  - Separates multi-genus (`n_genera_supporting >= 2`) & multi-species (`n_species_supporting >= 2`) from
    `"single-species only"` / `is_single_genus = True` (excluded from headline per Change A & CONTEXT_ROUND.md!).
  - Reports per stratum (`E, F, G, P, WS`) without pooling `P` with `F/G` (Change C!).
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
S6_WORK = CTX_DIR / "s6_within_species/work"
SIG_DIR = S6_WORK / "sp_signals"
DUCKDB = "/project/k10018/sw/bin/duckdb"
DIAMOND = "/project/k10018/sw/envs/diamond-2.1.11/bin/diamond"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_tar_member(tar_name: str, member: str, dst: Path) -> None:
    off = sz = 0
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[0] == member:
                off, sz = int(ps[4]), int(ps[2])
                break
    assert sz > 0, f"Not found: {tar_name}:{member}"
    with open(ARCHIVE_DIR / tar_name, "rb") as fin, open(dst, "wb") as fout:
        fin.seek(off)
        rem = sz
        while rem > 0:
            chunk = fin.read(min(16 << 20, rem))
            if not chunk:
                break
            fout.write(chunk)
            rem -= len(chunk)


def assign_swap_tier(is_non_hom: bool, n_gen: int, n_sp: int, cf: float, n_slots: int) -> tuple[str, float]:
    if not is_non_hom:
        return "HOMOLOGOUS_EXCLUDED_FROM_HEADLINE", 0.10
    if n_gen >= 2 and cf <= 0.05:
        return "T1_MULTIGENUS_NONHOM_CF05", 0.90
    if n_gen >= 2 and cf <= 0.10:
        return "T1B_MULTIGENUS_NONHOM_CF10", 0.80
    if n_sp >= 2 and cf <= 0.05:
        return "T2_MULTISPECIES_SINGLE_GENUS_CF05", 0.75
    if n_sp >= 2 and cf <= 0.10:
        return "T3_MULTISPECIES_SINGLE_GENUS_CF10", 0.60
    if n_sp == 1 and cf <= 0.05 and n_slots >= 2:
        return "SINGLE_SPECIES_ONLY_MULTI_SLOT", 0.50
    return "SINGLE_SPECIES_ONLY", 0.35


def assign_acc_tier(n_gen: int, n_sp: int, jac: float, dist: float) -> tuple[str, float]:
    if n_gen >= 2 and jac >= 0.75 and dist <= 3.0:
        return "T1_MULTIGENUS_JACC75_DIST3", 0.92
    if n_gen >= 2 and jac >= 0.60:
        return "T2_MULTIGENUS_JACC60", 0.80
    if n_gen >= 2:
        return "T2B_MULTIGENUS_LOW_JACC", 0.65
    if n_sp >= 2 and jac >= 0.75:
        return "T3_MULTISPECIES_SINGLE_GENUS_JACC75", 0.70
    if n_sp >= 2:
        return "T4_MULTISPECIES_SINGLE_GENUS", 0.55
    if jac >= 0.85 and dist <= 2.0:
        return "SINGLE_SPECIES_ONLY_STRONG", 0.45
    return "SINGLE_SPECIES_ONLY", 0.30


def canonical_stratum(fid: str) -> str:
    if fid.startswith("WS"):
        return "WS"
    if fid.startswith("rak"):
        return "R"
    return fid[0]


def load_go_dag(path: Path) -> set[tuple[str, str]]:
    pairs: set[tuple[str, str]] = set()
    with open(path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                pairs.add((ps[0], ps[1]))
    return pairs


def main() -> None:
    t0 = time.time()
    assert len(list(SIG_DIR.glob("receipt_s*.json"))) == 16, "Not all 16 S6 Step 04 shards completed!"
    shm = Path(f"/dev/shm/ctx_s6_05_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)
    ddb_tmp = S6_WORK / f"_tmp_ddb_05_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Aggregate swap pairs across all 882 species & collect all unique swap families for DIAMOND + Foldseek
        print("=== [S6 05 1/5] Aggregating within-species swaps across all 882 ATB species x 4 arms ===", flush=True)
        agg_swaps_pq = shm / "s6_agg_swaps.parquet"
        uniq_sw_fams_tsv = shm / "s6_uniq_sw_fams.tsv"
        sql_sw = f"""
SET threads = 64;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';

CREATE TEMP TABLE raw_sw AS
SELECT * FROM read_parquet('{SIG_DIR}/s6_swaps_s*.parquet');

COPY (
    SELECT
        arm,
        fam_a,
        fam_b,
        COUNT(DISTINCT species)::INTEGER AS n_species_supporting,
        COUNT(DISTINCT genus)::INTEGER AS n_genera_supporting,
        COUNT(DISTINCT phylum)::SMALLINT AS n_phyla_supporting,
        SUM(n_slots_in_sp)::INTEGER AS n_slots_total,
        SUM(n_strains_a)::INTEGER AS n_strains_a_total,
        SUM(n_strains_b)::INTEGER AS n_strains_b_total,
        SUM(n_shared_strains)::INTEGER AS n_shared_strains_total,
        MEDIAN(cooccur_frac)::FLOAT AS median_cooccur_frac,
        MIN(cooccur_frac)::FLOAT AS min_cooccur_frac,
        CASE
            WHEN COUNT(DISTINCT CASE WHEN split = 'tuning' THEN species END) > 0
             AND COUNT(DISTINCT CASE WHEN split = 'heldout' THEN species END) > 0 THEN 'both'
            WHEN COUNT(DISTINCT CASE WHEN split = 'tuning' THEN species END) > 0 THEN 'tuning_only'
            ELSE 'heldout_only'
        END AS species_split,
        COUNT(DISTINCT CASE WHEN split = 'tuning' THEN species END)::INTEGER AS n_tuning_species,
        COUNT(DISTINCT CASE WHEN split = 'heldout' THEN species END)::INTEGER AS n_heldout_species
    FROM raw_sw
    GROUP BY arm, fam_a, fam_b
) TO '{agg_swaps_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT DISTINCT fam_id FROM (
        SELECT fam_a AS fam_id FROM read_parquet('{agg_swaps_pq}')
        UNION ALL SELECT fam_b AS fam_id FROM read_parquet('{agg_swaps_pq}')
    ) ORDER BY fam_id
) TO '{uniq_sw_fams_tsv}' (HEADER false);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_sw.encode(), check=True)
        sw_fams = {line.strip() for line in open(uniq_sw_fams_tsv) if line.strip()}
        print(f"  Aggregated swaps; unique families for DIAMOND/Foldseek homology check: {len(sw_fams):,} ({time.time()-t0:.1f}s)", flush=True)

        # 2. Mandatory DIAMOND blastp --ultra-sensitive -e 1e-3 (catalog reps + novel WS* reps) + Foldseek 3Di overlap!
        print("=== [S6 05 2/5] Running DIAMOND blastp --ultra-sensitive -e 1e-3 + label-free Foldseek check on ALL swap pairs ===", flush=True)
        sw_faa = shm / "s6_sw_reps.faa"
        idx_tbl = pq.read_table(SHARED / "catalog_reps_md5_index.parquet", columns=["fam_id", "faa_offset"])
        offsets = [(off, fid) for fid, off in zip(idx_tbl["fam_id"].to_pylist(), idx_tbl["faa_offset"].to_pylist()) if fid in sw_fams]
        del idx_tbl
        offsets.sort()
        n_cat_ext = 0
        n_ws_ext = 0
        with open(sw_faa, "wb", buffering=16 << 20) as fout:
            with open(SHARED / "catalog_reps_multi.faa", "rb") as fin:
                for off, _fid in offsets:
                    fin.seek(off)
                    fout.write(fin.readline())
                    fout.write(fin.readline())
                    n_cat_ext += 1
            ws_faa = S6_WORK / "s6_ws_novel_reps.faa"
            if ws_faa.exists():
                with open(ws_faa, "rb", buffering=16 << 20) as fws:
                    while True:
                        h = fws.readline()
                        if not h:
                            break
                        seq = fws.readline()
                        if not h.startswith(b">") or not seq:
                            continue
                        wid = h[1:].strip().split()[0].decode("ascii")
                        if wid in sw_fams:
                            fout.write(h)
                            fout.write(seq)
                            n_ws_ext += 1
        print(f"  Extracted {n_cat_ext:,} catalog reps + {n_ws_ext:,} WS* reps ({n_cat_ext+n_ws_ext:,}/{len(sw_fams):,}) ({time.time()-t0:.1f}s)", flush=True)

        # Build exact candidate pair lookup so we keep ONLY exact swap pair DIAMOND hits
        sw_tbl = pq.read_table(agg_swaps_pq)
        want_pairs: dict[str, set[str]] = defaultdict(set)
        for a, b in zip(sw_tbl["fam_a"].to_pylist(), sw_tbl["fam_b"].to_pylist()):
            want_pairs[a].add(b)
            want_pairs[b].add(a)

        dmnd_db = shm / "s6_sw.dmnd"
        dmnd_tmp = shm / "dmnd_tmp"
        dmnd_tmp.mkdir(parents=True, exist_ok=True)
        subprocess.run([DIAMOND, "makedb", "--in", str(sw_faa), "-d", str(dmnd_db), "--threads", "128", "--quiet"], check=True)
        proc = subprocess.Popen([
            DIAMOND, "blastp",
            "-q", str(sw_faa), "-d", str(dmnd_db),
            "--ultra-sensitive", "-e", "1e-3",
            "--max-target-seqs", "1000",
            "--block-size", "2.0", "--index-chunks", "1",
            "--tmpdir", str(dmnd_tmp), "--threads", "128",
            "--outfmt", "6", "qseqid", "sseqid", "evalue", "pident",
            "--quiet",
        ], stdout=subprocess.PIPE, text=True, bufsize=4 << 20)
        assert proc.stdout is not None
        dmnd_hits: dict[tuple[str, str], tuple[float, float]] = {}
        for line in proc.stdout:
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 4:
                continue
            q, t = ps[0], ps[1]
            if t not in want_pairs.get(q, ()):
                continue
            ev, pi = float(ps[2]), float(ps[3])
            k = (q, t) if q < t else (t, q)
            prev = dmnd_hits.get(k)
            if prev is None or ev < prev[0] or (ev == prev[0] and pi > prev[1]):
                dmnd_hits[k] = (ev, pi)
        proc.stdout.close()
        assert proc.wait() == 0
        shutil.rmtree(dmnd_tmp, ignore_errors=True)
        sw_faa.unlink(missing_ok=True)
        dmnd_db.unlink(missing_ok=True)
        print(f"  DIAMOND --ultra-sensitive -e 1e-3 flagged {len(dmnd_hits):,} homologous swap pairs ({time.time()-t0:.1f}s)", flush=True)

        # Label-free Foldseek structural overlap (sprot + t1prok, e<=1e-3; reads ONLY query/target/evalue!)
        p_fs_sp = shm / "v5_3di_sprot.parquet"
        p_fs_t1 = shm / "v5_3di_t1prok.parquet"
        extract_tar_member("gspa-ml-v5.tar", "gspa-ml-v5/out/v5_a1_planetary_3di_vs_sprot.parquet", p_fs_sp)
        extract_tar_member("gspa-ml-v5.tar", "gspa-ml-v5/out/v5_a1_planetary_3di_vs_t1prok.parquet", p_fs_t1)
        fs_hits_pq = shm / "s6_fs_hits.parquet"
        sql_fs = f"""
SET threads = 64;
SET memory_limit = '200GB';
CREATE TEMP TABLE cand_u AS SELECT DISTINCT fam_a, fam_b FROM read_parquet('{agg_swaps_pq}');
CREATE TEMP TABLE cand_f AS SELECT fam_id FROM read_csv('{uniq_sw_fams_tsv}', header=false, columns={{'fam_id':'VARCHAR'}});
CREATE TEMP TABLE id_br AS
SELECT DISTINCT raw_id, v951_id FROM (
    SELECT fam_id AS raw_id, fam_id AS v951_id FROM cand_f
    UNION ALL
    SELECT atlas_v1_fam_id AS raw_id, fam_id AS v951_id
    FROM read_parquet('{REFS_V96}/a01_crosswalk/v96_family_crosswalk.parquet')
    WHERE atlas_v1_fam_id IS NOT NULL AND fam_id IN (SELECT fam_id FROM cand_f)
);
CREATE TEMP TABLE fam_tpl AS
SELECT b.v951_id AS fam_id, 'SP:' || s.target AS tpl_id, MIN(s.evalue)::DOUBLE AS eval
FROM read_parquet('{p_fs_sp}') s INNER JOIN id_br b ON s.fam_id = b.raw_id WHERE s.evalue <= 1e-3 GROUP BY 1, 2
UNION ALL
SELECT b.v951_id AS fam_id, 'T1:' || t.target AS tpl_id, MIN(t.evalue)::DOUBLE AS eval
FROM read_parquet('{p_fs_t1}') t INNER JOIN id_br b ON t.fam_id = b.raw_id WHERE t.evalue <= 1e-3 GROUP BY 1, 2;
CREATE TEMP TABLE fs_direct AS
SELECT LEAST(bq.v951_id, bt.v951_id) AS fam_a, GREATEST(bq.v951_id, bt.v951_id) AS fam_b
FROM read_parquet('{p_fs_t1}') t INNER JOIN id_br bq ON t.fam_id = bq.raw_id INNER JOIN id_br bt ON t.target = bt.raw_id
WHERE t.evalue <= 1e-3 AND bq.v951_id != bt.v951_id GROUP BY 1, 2;
CREATE TEMP TABLE fs_shared AS
SELECT c.fam_a, c.fam_b FROM cand_u c
INNER JOIN fam_tpl a ON c.fam_a = a.fam_id INNER JOIN fam_tpl b ON c.fam_b = b.fam_id AND a.tpl_id = b.tpl_id
GROUP BY 1, 2;
COPY (
    SELECT DISTINCT fam_a, fam_b FROM (SELECT * FROM fs_direct UNION ALL SELECT * FROM fs_shared)
) TO '{fs_hits_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_fs.encode(), check=True)
        p_fs_sp.unlink(missing_ok=True)
        p_fs_t1.unlink(missing_ok=True)
        fst = pq.read_table(fs_hits_pq)
        fs_hit_set = set(zip(fst["fam_a"].to_pylist(), fst["fam_b"].to_pylist()))
        print(f"  Foldseek structural homology flagged {len(fs_hit_set):,} swap pairs ({time.time()-t0:.1f}s)", flush=True)

        # 3. Annotate every swap pair with homology flags, tiers, & transfer functions (EC4, KO, TRANSPORTER_SUBSTRATE, GO_MF)
        #    STRICTLY calibrating stated_error_dev on `split == 'tuning'` species x clean `dev` families ONLY!
        print("=== [S6 05 3/5] Building swap partner + function predictions (tuning-species-only calibration!) ===", flush=True)
        ban_all = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())
        dev_strata_tbl = pq.read_table(SHARED / "dev_annot_strata_clean.parquet")
        dev_stratum_map = dict(zip(dev_strata_tbl["fam_id"].to_pylist(), dev_strata_tbl["annotator_stratum"].to_pylist()))
        del dev_strata_tbl

        # Load clean non-banned donors (EC4, KO, TRANSPORTER_SUBSTRATE, GO_MF) + label_permuted donors
        don_tbl = pq.read_table(SHARED / "donor_labels_ec4_ko_sub_gomf.parquet", columns=["fam_id", "statement_kind", "statement"])
        don_map: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
        for fid, sk, st in zip(don_tbl["fam_id"].to_pylist(), don_tbl["statement_kind"].to_pylist(), don_tbl["statement"].to_pylist()):
            if fid not in ban_all:
                don_map[fid][sk].add(st)
        del don_tbl
        # Deterministic label_permuted donor map (permute donor fam_id -> label bundle)
        don_fams_sorted = sorted(don_map.keys())
        rng_p = np.random.default_rng(2026121106)
        perm_ord = rng_p.permutation(len(don_fams_sorted))
        don_perm_map = {don_fams_sorted[i]: don_map[don_fams_sorted[int(perm_ord[i])]] for i in range(len(don_fams_sorted))}

        # Sequence baseline (strictly non-banned ONLY; NULL / REDACTED_EVAL_SET on all 165,902 banned families!)
        sb_tbl = pq.read_table(SHARED / "v95_seq_baseline_nonbanned.parquet", columns=["fam_id", "top_v95_mf_go", "n_v95_mf_ia2_ge50"])
        seq_mf_map = dict(zip(sb_tbl["fam_id"].to_pylist(), sb_tbl["top_v95_mf_go"].to_pylist()))
        seq_has_mf = set(f for f, n in zip(sb_tbl["fam_id"].to_pylist(), sb_tbl["n_v95_mf_ia2_ge50"].to_pylist()) if (n or 0) > 0)
        del sb_tbl
        go_dag = load_go_dag(SHARED / "refs_ctx/go-dag.tsv")

        # Evaluate dev accuracy STRICTLY on tuning-species swaps (species_split == 'tuning_only' OR n_tuning_species >= 1
        # — even stricter: ONLY swaps discovered within `split == 'tuning'` species, NEVER touching heldout_only!)
        arm_l = sw_tbl["arm"].to_pylist()
        fa_l = sw_tbl["fam_a"].to_pylist()
        fb_l = sw_tbl["fam_b"].to_pylist()
        nsp_l = sw_tbl["n_species_supporting"].to_pylist()
        ngen_l = sw_tbl["n_genera_supporting"].to_pylist()
        nphy_l = sw_tbl["n_phyla_supporting"].to_pylist()
        nsl_l = sw_tbl["n_slots_total"].to_pylist()
        nsa_l = sw_tbl["n_strains_a_total"].to_pylist()
        nsb_l = sw_tbl["n_strains_b_total"].to_pylist()
        cf_l = sw_tbl["median_cooccur_frac"].to_pylist()
        spl_l = sw_tbl["species_split"].to_pylist()
        ntun_l = sw_tbl["n_tuning_species"].to_pylist()

        # Pass 1: tuning-species-only dev calibration (strictly `species_split == 'tuning_only'` & `fam_id in dev_stratum_map`!)
        tuning_dev_stats = defaultdict(lambda: [0, 0])  # (kind, tier, annot_stratum) -> [n_ok, n_tot]
        tuning_dev_tier = defaultdict(lambda: [0, 0])   # (kind, tier) -> [n_ok, n_tot]
        pair_meta = []
        swap_pair_counts = Counter()

        for arm, a, b, nsp, ngen, nphy, nsl, nsa, nsb, cf, spl, ntun in zip(
            arm_l, fa_l, fb_l, nsp_l, ngen_l, nphy_l, nsl_l, nsa_l, nsb_l, cf_l, spl_l, ntun_l
        ):
            dh = dmnd_hits.get((a, b))
            has_dmnd = dh is not None
            ev = float(dh[0]) if dh else None
            pi = float(dh[1]) if dh else None
            has_fs = (a, b) in fs_hit_set
            non_hom = (not has_dmnd) and (not has_fs)
            tier, sc = assign_swap_tier(non_hom, int(ngen), int(nsp), float(cf), int(nsl))
            pair_meta.append((arm, a, b, int(nsp), int(ngen), int(nphy), int(nsl), int(nsa), int(nsb), float(cf), spl, has_dmnd, ev, pi, has_fs, non_hom, tier, sc))
            swap_pair_counts[(arm, tier, spl)] += 1

            # Strictly tuning_only species + clean dev families for dev error calibration!
            if arm == "real" and spl == "tuning_only":
                for tg, pt in ((a, b), (b, a)):
                    if tg in dev_stratum_map and pt not in ban_all and pt in don_map:
                        astr = dev_stratum_map[tg]
                        tg_truth = don_map.get(tg, {})
                        pt_lbls = don_map[pt]
                        for sk in ("EC4", "KO", "GO_MF"):
                            if tg_truth.get(sk) and pt_lbls.get(sk):
                                ok = int(bool(tg_truth[sk] & pt_lbls[sk]))
                                tuning_dev_stats[(sk, tier, astr)][0] += ok
                                tuning_dev_stats[(sk, tier, astr)][1] += 1
                                tuning_dev_tier[(sk, tier)][0] += ok
                                tuning_dev_tier[(sk, tier)][1] += 1

        tier_stated_err: dict[tuple[str, str], float] = {}
        tuning_dev_report = {}
        for (sk, tr), (ok, tot) in sorted(tuning_dev_tier.items()):
            err = round((tot - ok + 1.0) / (tot + 2.0), 4)
            tier_stated_err[(sk, tr)] = err
            tuning_dev_report[f"{sk}|{tr}"] = {"ok": ok, "tot": tot, "acc": round(ok / tot, 4) if tot else None, "stated_error_dev": err}
        tuning_dev_by_annot_stratum = {
            f"{k[0]}|{k[1]}|{k[2]}": {"ok": v[0], "tot": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None}
            for k, v in sorted(tuning_dev_stats.items())
        }

        # Emit unified s6_swaps_predictions.parquet (BOTH partner statements AND 1-hop function transfers across all arms!)
        print("=== [S6 05 4/5] Writing s6_swaps_predictions.parquet and s6_accessory_units_predictions.parquet ===", flush=True)
        sw_rows = defaultdict(list)

        def add_sw_row(
            fid: str, pt: str, arm: str, spl: str, atype: str, skind: str, stmt: str,
            nsp: int, ngen: int, nphy: int, nsl: int, nst_t: int, nst_p: int, cf: float,
            has_dmnd: bool, ev: float | None, has_fs: bool, non_hom: bool, sc: float, tr: str, serr: float,
        ) -> None:
            strat = canonical_stratum(fid)
            is_ban = fid in ban_all
            if is_ban:
                s_call, s_cmp = None, "REDACTED_EVAL_SET"
            elif skind == "PARTNER":
                s_call, s_cmp = None, "N/A_PARTNER"
            else:
                smf = seq_mf_map.get(fid)
                s_call = smf if smf else "none"
                if fid not in seq_has_mf:
                    s_cmp = "new"
                elif skind == "GO_MF":
                    if smf == stmt or (smf is not None and (smf, stmt) in go_dag):
                        s_cmp = "confirms"
                    elif smf is not None and (stmt, smf) in go_dag:
                        s_cmp = "more_specific"
                    else:
                        s_cmp = "contradicts"
                else:
                    s_cmp = "more_specific"
            sw_rows["fam_id"].append(fid)
            sw_rows["stratum"].append(strat)
            sw_rows["partner_fam_id"].append(pt)
            sw_rows["arm"].append(arm)
            sw_rows["species_split"].append(spl)
            sw_rows["assertion_type"].append(atype)
            sw_rows["statement_kind"].append(skind)
            sw_rows["statement"].append(stmt)
            sw_rows["n_species_supporting"].append(nsp)
            sw_rows["n_genera_supporting"].append(ngen)
            sw_rows["n_phyla_supporting"].append(nphy)
            sw_rows["is_multi_species"].append(nsp >= 2)
            sw_rows["is_single_genus"].append(ngen <= 1)
            sw_rows["single_species_flag"].append(nsp == 1)
            sw_rows["n_slots_total"].append(nsl)
            sw_rows["n_strains_target"].append(nst_t)
            sw_rows["n_strains_partner"].append(nst_p)
            sw_rows["cooccur_frac"].append(cf)
            sw_rows["has_seq_sim_dmnd_1e3"].append(has_dmnd)
            sw_rows["dmnd_evalue"].append(ev)
            sw_rows["has_struct_sim_foldseek"].append(has_fs)
            sw_rows["is_non_homologous"].append(non_hom)
            sw_rows["score"].append(sc)
            sw_rows["tier"].append(tr)
            sw_rows["stated_error_dev"].append(serr)
            sw_rows["seq_only_call"].append(s_call)
            sw_rows["seq_comparison"].append(s_cmp)

        func_counts = Counter()
        for arm, a, b, nsp, ngen, nphy, nsl, nsa, nsb, cf, spl, has_dmnd, ev, pi, has_fs, non_hom, tier, sc in pair_meta:
            p_err = float(tier_stated_err.get(("KO", tier), 0.50))
            # Emit both directed partner statements ("does the same job as X")
            add_sw_row(a, b, arm, spl, "WITHIN_SPECIES_SWAP_PARTNER", "PARTNER", f"does the same job as {b}", nsp, ngen, nphy, nsl, nsa, nsb, cf, has_dmnd, ev, has_fs, non_hom, sc, tier, p_err)
            add_sw_row(b, a, arm, spl, "WITHIN_SPECIES_SWAP_PARTNER", "PARTNER", f"does the same job as {a}", nsp, ngen, nphy, nsl, nsb, nsa, cf, has_dmnd, ev, has_fs, non_hom, sc, tier, p_err)

            # 1-hop function transfer strictly from non-banned partners (real + controls + label_permuted!)
            for tg, pt, nst_t, nst_p in ((a, b, nsa, nsb), (b, a, nsb, nsa)):
                if pt in ban_all:
                    continue
                if pt in don_map:
                    for sk, st_set in don_map[pt].items():
                        ferr = float(tier_stated_err.get((sk, tier), 0.50))
                        for st in sorted(st_set)[:3]:
                            add_sw_row(tg, pt, arm, spl, "WITHIN_SPECIES_SWAP_FUNCTION", sk, st, nsp, ngen, nphy, nsl, nst_t, nst_p, cf, has_dmnd, ev, has_fs, non_hom, sc, tier, ferr)
                            func_counts[(arm, sk, tier, canonical_stratum(tg))] += 1
                if arm == "real" and pt in don_perm_map:
                    for sk, st_set in don_perm_map[pt].items():
                        ferr = float(tier_stated_err.get((sk, tier), 0.50))
                        for st in sorted(st_set)[:3]:
                            add_sw_row(tg, pt, "label_permuted", spl, "WITHIN_SPECIES_SWAP_FUNCTION", sk, st, nsp, ngen, nphy, nsl, nst_t, nst_p, cf, has_dmnd, ev, has_fs, non_hom, sc, tier, ferr)
                            func_counts[("label_permuted", sk, tier, canonical_stratum(tg))] += 1

        out_sw_pq = S6_WORK / "s6_swaps_predictions.parquet"
        pq.write_table(pa.table({
            "fam_id": pa.array(sw_rows["fam_id"], type=pa.string()),
            "stratum": pa.array(sw_rows["stratum"], type=pa.string()),
            "partner_fam_id": pa.array(sw_rows["partner_fam_id"], type=pa.string()),
            "arm": pa.array(sw_rows["arm"], type=pa.string()),
            "species_split": pa.array(sw_rows["species_split"], type=pa.string()),
            "assertion_type": pa.array(sw_rows["assertion_type"], type=pa.string()),
            "statement_kind": pa.array(sw_rows["statement_kind"], type=pa.string()),
            "statement": pa.array(sw_rows["statement"], type=pa.string()),
            "n_species_supporting": pa.array(sw_rows["n_species_supporting"], type=pa.int32()),
            "n_genera_supporting": pa.array(sw_rows["n_genera_supporting"], type=pa.int32()),
            "n_phyla_supporting": pa.array(sw_rows["n_phyla_supporting"], type=pa.int16()),
            "is_multi_species": pa.array(sw_rows["is_multi_species"], type=pa.bool_()),
            "is_single_genus": pa.array(sw_rows["is_single_genus"], type=pa.bool_()),
            "single_species_flag": pa.array(sw_rows["single_species_flag"], type=pa.bool_()),
            "n_slots_total": pa.array(sw_rows["n_slots_total"], type=pa.int32()),
            "n_strains_target": pa.array(sw_rows["n_strains_target"], type=pa.int32()),
            "n_strains_partner": pa.array(sw_rows["n_strains_partner"], type=pa.int32()),
            "cooccur_frac": pa.array(sw_rows["cooccur_frac"], type=pa.float32()),
            "has_seq_sim_dmnd_1e3": pa.array(sw_rows["has_seq_sim_dmnd_1e3"], type=pa.bool_()),
            "dmnd_evalue": pa.array(sw_rows["dmnd_evalue"], type=pa.float64()),
            "has_struct_sim_foldseek": pa.array(sw_rows["has_struct_sim_foldseek"], type=pa.bool_()),
            "is_non_homologous": pa.array(sw_rows["is_non_homologous"], type=pa.bool_()),
            "score": pa.array(sw_rows["score"], type=pa.float32()),
            "tier": pa.array(sw_rows["tier"], type=pa.string()),
            "stated_error_dev": pa.array(sw_rows["stated_error_dev"], type=pa.float32()),
            "seq_only_call": pa.array(sw_rows["seq_only_call"], type=pa.string()),
            "seq_comparison": pa.array(sw_rows["seq_comparison"], type=pa.string()),
        }), out_sw_pq, compression="zstd")
        del sw_rows

        # 5. Aggregate & write s6_accessory_units_predictions.parquet directly in DuckDB (fast & low-RAM!)
        print("=== [S6 05 5/5] Aggregating 3.6M accessory-unit pairs across all 882 species x 4 arms ===", flush=True)
        out_ac_pq = S6_WORK / "s6_accessory_units_predictions.parquet"
        ac_sum_tsv = shm / "s6_acc_summary.tsv"
        sql_ac = f"""
SET threads = 64;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';

COPY (
    WITH agg AS (
        SELECT
            arm,
            fam_a,
            fam_b,
            CASE WHEN fam_a LIKE 'WS%' THEN 'WS' WHEN fam_a LIKE 'rak%' THEN 'R' ELSE substr(fam_a, 1, 1) END AS stratum_a,
            CASE WHEN fam_b LIKE 'WS%' THEN 'WS' WHEN fam_b LIKE 'rak%' THEN 'R' ELSE substr(fam_b, 1, 1) END AS stratum_b,
            COUNT(DISTINCT species)::INTEGER AS n_species_supporting,
            COUNT(DISTINCT genus)::INTEGER AS n_genera_supporting,
            COUNT(DISTINCT phylum)::SMALLINT AS n_phyla_supporting,
            MEDIAN(strain_jaccard)::FLOAT AS median_strain_jaccard,
            MEDIAN(median_dist_genes)::FLOAT AS median_contig_dist_genes,
            CASE
                WHEN COUNT(DISTINCT CASE WHEN split = 'tuning' THEN species END) > 0
                 AND COUNT(DISTINCT CASE WHEN split = 'heldout' THEN species END) > 0 THEN 'both'
                WHEN COUNT(DISTINCT CASE WHEN split = 'tuning' THEN species END) > 0 THEN 'tuning_only'
                ELSE 'heldout_only'
            END AS species_split
        FROM read_parquet('{SIG_DIR}/s6_acc_s*.parquet')
        GROUP BY arm, fam_a, fam_b
    )
    SELECT
        fam_a, fam_b, stratum_a, stratum_b, arm, species_split,
        'WITHIN_SPECIES_ACCESSORY_UNIT' AS assertion_type,
        'same accessory unit as ' || fam_b AS statement,
        n_species_supporting, n_genera_supporting, n_phyla_supporting,
        (n_species_supporting >= 2) AS is_multi_species,
        (n_genera_supporting <= 1) AS is_single_genus,
        (n_species_supporting = 1) AS single_species_flag,
        median_strain_jaccard, median_contig_dist_genes,
        CASE
            WHEN n_genera_supporting >= 2 AND median_strain_jaccard >= 0.75 AND median_contig_dist_genes <= 3.0 THEN 0.92::FLOAT
            WHEN n_genera_supporting >= 2 AND median_strain_jaccard >= 0.60 THEN 0.80::FLOAT
            WHEN n_genera_supporting >= 2 THEN 0.65::FLOAT
            WHEN n_species_supporting >= 2 AND median_strain_jaccard >= 0.75 THEN 0.70::FLOAT
            WHEN n_species_supporting >= 2 THEN 0.55::FLOAT
            WHEN median_strain_jaccard >= 0.85 AND median_contig_dist_genes <= 2.0 THEN 0.45::FLOAT
            ELSE 0.30::FLOAT
        END AS score,
        CASE
            WHEN n_genera_supporting >= 2 AND median_strain_jaccard >= 0.75 AND median_contig_dist_genes <= 3.0 THEN 'T1_MULTIGENUS_JACC75_DIST3'
            WHEN n_genera_supporting >= 2 AND median_strain_jaccard >= 0.60 THEN 'T2_MULTIGENUS_JACC60'
            WHEN n_genera_supporting >= 2 THEN 'T2B_MULTIGENUS_LOW_JACC'
            WHEN n_species_supporting >= 2 AND median_strain_jaccard >= 0.75 THEN 'T3_MULTISPECIES_SINGLE_GENUS_JACC75'
            WHEN n_species_supporting >= 2 THEN 'T4_MULTISPECIES_SINGLE_GENUS'
            WHEN median_strain_jaccard >= 0.85 AND median_contig_dist_genes <= 2.0 THEN 'SINGLE_SPECIES_ONLY_STRONG'
            ELSE 'SINGLE_SPECIES_ONLY'
        END AS tier
    FROM agg
) TO '{out_ac_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, tier, is_multi_species, is_single_genus, COUNT(*)::BIGINT AS n_pairs
    FROM read_parquet('{out_ac_pq}')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{ac_sum_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_ac.encode(), check=True)

        # Direct parquet recount & strict 0-leak / tier-invariant verification!
        recount_sw_tsv = shm / "s6_recount_sw.tsv"
        recount_seq_tsv = shm / "s6_recount_seq.tsv"
        recount_chk_tsv = shm / "s6_recount_chk.tsv"
        sql_rec = f"""
SET threads = 32;
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
COPY (
    SELECT arm, assertion_type, statement_kind, tier, is_non_homologous, is_single_genus, stratum,
           COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{out_sw_pq}')
    GROUP BY 1, 2, 3, 4, 5, 6, 7 ORDER BY 1, 2, 3, 4, 5, 6, 7
) TO '{recount_sw_tsv}' (HEADER true, DELIMITER '\t');
COPY (
    SELECT arm, statement_kind, tier, seq_comparison, COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{out_sw_pq}')
    WHERE assertion_type = 'WITHIN_SPECIES_SWAP_FUNCTION' AND is_non_homologous
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{recount_seq_tsv}' (HEADER true, DELIMITER '\t');
COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{out_sw_pq}'))::BIGINT AS total_sw_rows,
        (SELECT COUNT(*) FROM read_parquet('{out_ac_pq}'))::BIGINT AS total_ac_rows,
        (SELECT COUNT(*) FROM read_parquet('{out_sw_pq}') s INNER JOIN ban_all b ON s.partner_fam_id = b.fam_id
         WHERE s.assertion_type = 'WITHIN_SPECIES_SWAP_FUNCTION')::BIGINT AS banned_donor_leaks,
        (SELECT COUNT(*) FROM read_parquet('{out_sw_pq}') s INNER JOIN ban_all b ON s.fam_id = b.fam_id
         WHERE s.seq_only_call IS NOT NULL OR s.seq_comparison != 'REDACTED_EVAL_SET')::BIGINT AS banned_seq_leaks,
        (SELECT COUNT(*) FROM read_parquet('{out_ac_pq}')
         WHERE (tier LIKE 'T1%' OR tier LIKE 'T2%') AND is_single_genus)::BIGINT AS acc_multigenus_tier_mismatch,
        (SELECT COUNT(*) FROM read_parquet('{out_ac_pq}')
         WHERE (tier LIKE 'T3%' OR tier LIKE 'T4%' OR tier LIKE 'SINGLE%') AND NOT is_single_genus)::BIGINT AS acc_singlegenus_tier_mismatch
) TO '{recount_chk_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_rec.encode(), check=True)
        chk_row = list(csv.DictReader(open(recount_chk_tsv), delimiter="\t"))[0]
        assert int(chk_row["banned_donor_leaks"]) == 0, f"Banned donor leak: {chk_row}"
        assert int(chk_row["banned_seq_leaks"]) == 0, f"Banned seq leak: {chk_row}"
        assert int(chk_row["acc_multigenus_tier_mismatch"]) == 0, f"Tier mismatch: {chk_row}"
        assert int(chk_row["acc_singlegenus_tier_mismatch"]) == 0, f"Tier mismatch: {chk_row}"

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "scope_note": (
                "All 882 named AllTheBacteria species with >= 20 HQ genomes (81,083 selected HQ genomes; "
                "deterministic stratified 200-genome cap for mega-species > 200 HQ genomes). "
                "Mapping proteins to catalog families (>=50% id, >=80% cov) assigned membership ONLY; zero labels rode along. "
                "Dev accuracy below is reported STRICTLY on `species_split == 'tuning_only'` species and clean non-banned dev families."
            ),
            "parquet_integrity_checks": chk_row,
            "homology_filter": {
                "n_uniq_swap_fams": len(sw_fams),
                "n_cat_reps_extracted": n_cat_ext,
                "n_ws_reps_extracted": n_ws_ext,
                "n_diamond_homolog_pairs_e1e3": len(dmnd_hits),
                "n_foldseek_homolog_pairs_e1e3": len(fs_hit_set),
            },
            "swap_pair_counts_by_arm_tier_split": {f"{k[0]}|{k[1]}|{k[2]}": v for k, v in sorted(swap_pair_counts.items())},
            "tuning_only_dev_accuracy_by_kind_tier": tuning_dev_report,
            "tuning_only_dev_accuracy_by_annot_stratum": tuning_dev_by_annot_stratum,
            "swap_func_counts_by_arm_kind_tier_stratum": {f"{k[0]}|{k[1]}|{k[2]}|{k[3]}": v for k, v in sorted(func_counts.items())},
            "recount_swaps_by_arm_type_kind_tier_stratum": list(csv.DictReader(open(recount_sw_tsv), delimiter="\t")),
            "recount_swaps_seq_comparison": list(csv.DictReader(open(recount_seq_tsv), delimiter="\t")),
            "accessory_unit_summary": list(csv.DictReader(open(ac_sum_tsv), delimiter="\t")),
            "outputs": {
                "s6_swaps_predictions.parquet": {"bytes": out_sw_pq.stat().st_size, "sha256": sha256_file(out_sw_pq)},
                "s6_accessory_units_predictions.parquet": {"bytes": out_ac_pq.stat().st_size, "sha256": sha256_file(out_ac_pq)},
            },
        }
        with open(S6_WORK / "s6_05_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print("=== S6 TUNING-ONLY DEV ACCURACY ===", flush=True)
        print(json.dumps(tuning_dev_report, indent=2), flush=True)
        print(f"=== DONE S6 Step 05 in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(shm, ignore_errors=True)
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
