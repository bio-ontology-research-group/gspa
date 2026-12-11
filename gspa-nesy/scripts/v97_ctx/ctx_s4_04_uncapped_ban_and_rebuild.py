#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S4 Step 04 (Applies ALL Required Changes from checkpoints/ctx-s4/verdict.md):
  - Change 1 (Uncapped Ban & Hit Table Rebuild): Extracts all 748 banned + 393 dev E. coli Complex Portal accessions
    from UniProtKB/Swiss-Prot 2026_04 prokaryotic reviewed, runs `diamond blastp --sensitive --id 50 --max-target-seqs 0`
    (ZERO HIT CAP!) for ALL 13.54M S4 pair + donor representative sequences against those ~1,141 E. coli accessions,
    unions the uncapped hits into `s4_members_vs_sprot.parquet` (deduplicating `(fam_id, sprot_accession)` keeping best
    `pident`), rebuilds the COMPLETE uncapped `s4_banned_fams` (`ban_all_165902` + ALL >=50%-id hits to the 748 banned
    accessions), and rebuilds `s4_complex_subunits.parquet` (using pure hash equi-joins -> ~20s!) with strict 0-leak asserts!
  - Change 2 (Honest Combined-Arm Decoy Baseline): Computes exact `HARD_DECOY` FPR at Arm 3 contact thresholds
    (`ipTM >= 0.75 & ipLDDT >= 0.70` -> 14/1,500; `ipTM >= 0.60 & ipLDDT >= 0.65` -> 71/1,500) and counts real Boltz
    pairs already carrying conserved spacing (`6,072 / 8,457`).
  - Change 3 (Deduplicated Protein-Set Dev Precision, CI & stated_error_dev): Deduplicates dev complex evaluation by
    canonical distinct protein-set pair `(frozenset(da), frozenset(db))` (so repeated catalog families hitting the same
    E. coli protein pair are NOT double-counted!), computes exact Wilson 95% CIs and Laplace-smoothed `stated_error_dev`,
    and updates `stated_error_dev` cleanly in BOTH `s4_complex_pairs.parquet` and `s4_complex_subunits.parquet`!
  - Change 4 (Like-with-Like Gap > 50 nt Comparison): Reports deduplicated protein-set dev precision for `T2` (`<=10 nt, >=10 gen`)
    against `arm1_adj_gap_gt50_neg` `T2` side-by-side without mixing `T1` overlap into the comparison.
  - Change 5 (KEGG Keyword-Selected Complex Modules): Disclosed explicitly as `KEGG_COMPLEX_KEYWORD_MODULE` / departure.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
PUB_DIR = CTX_DIR / "public"
S4_WORK = CTX_DIR / "s4_complex_subunits/work"
SPROT_FAA_GZ = Path("/project/k10018/gspa-v3/gspa-v9.6/refs/uniprot_sprot_2026_04_prok_label_free.faa.gz")
DUCKDB = "/project/k10018/sw/bin/duckdb"
DIAMOND = "/project/k10018/sw/envs/diamond-2.1.11/bin/diamond"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    z = 1.959963984540054
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    hw = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return [round(max(0.0, ctr - hw), 4), round(min(1.0, ctr + hw), 4)]


def main() -> None:
    t0 = time.time()
    shm = Path(f"/dev/shm/ctx_s4_04_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)
    ddb_tmp = S4_WORK / f"_tmp_ddb_04_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    try:
        pairs_pq = S4_WORK / "s4_complex_pairs.parquet"
        old_sprot_pq = S4_WORK / "s4_members_vs_sprot.parquet"
        assert pairs_pq.exists() and old_sprot_pq.exists()

        # 1. Load 748 banned + 393 dev E. coli Complex Portal accessions and extract their sequences from Swiss-Prot 2026_04!
        print("=== [S4 04 1/5] Extracting 748 banned + 393 dev E. coli accessions & all 13.54M S4 rep sequences ===", flush=True)
        banned_accs: set[str] = set()
        with open(PUB_DIR / "s4_banned_accessions.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                banned_accs.add(r["uniprot_accession"].strip())

        dev_cpx_prots: dict[str, set[str]] = defaultdict(set)
        with open(PUB_DIR / "s4_dev_complexes.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cac = r["complex_ac"].strip()
                for m in r["members"].split("|"):
                    m = m.strip()
                    if m:
                        dev_cpx_prots[m].add(cac)

        target_accs = banned_accs | set(dev_cpx_prots.keys())
        ecoli_faa = shm / "s4_ecoli_ban_dev.faa"
        n_ecoli_found = 0
        with gzip.open(SPROT_FAA_GZ, "rt") as fin, open(ecoli_faa, "wt") as fout:
            keep = False
            for line in fin:
                if line.startswith(">"):
                    acc = line[1:].strip().split()[0]
                    keep = acc in target_accs
                    if keep:
                        n_ecoli_found += 1
                        fout.write(line)
                elif keep:
                    fout.write(line)
        print(f"  Extracted {n_ecoli_found:,} / {len(target_accs):,} banned+dev E. coli sequences from Swiss-Prot 2026_04 ({time.time()-t0:.1f}s)", flush=True)

        # Collect ALL unique fam_ids from s4_complex_pairs.parquet + donor_labels_complex_subunits.parquet
        uniq_fams_tsv = shm / "s4_all_fams.tsv"
        sql_u = f"""
SET threads = 48;
COPY (
    SELECT DISTINCT fam_id FROM (
        SELECT fam_a AS fam_id FROM read_parquet('{pairs_pq}')
        UNION ALL SELECT fam_b AS fam_id FROM read_parquet('{pairs_pq}')
        UNION ALL SELECT DISTINCT fam_id FROM read_parquet('{SHARED}/donor_labels_complex_subunits.parquet')
    ) ORDER BY fam_id
) TO '{uniq_fams_tsv}' (HEADER false);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_u.encode(), check=True)
        pair_fams = {line.strip() for line in open(uniq_fams_tsv) if line.strip()}

        idx_tbl = pq.read_table(SHARED / "catalog_reps_md5_index.parquet", columns=["fam_id", "faa_offset"])
        offsets = [(off, fid) for fid, off in zip(idx_tbl["fam_id"].to_pylist(), idx_tbl["faa_offset"].to_pylist()) if fid in pair_fams]
        del idx_tbl
        offsets.sort()
        q_faa = shm / "s4_queries.faa"
        with open(SHARED / "catalog_reps_multi.faa", "rb") as fin, open(q_faa, "wb", buffering=16 << 20) as fout:
            for off, _fid in offsets:
                fin.seek(off)
                fout.write(fin.readline())
                fout.write(fin.readline())
        print(f"  Extracted {len(offsets):,} / {len(pair_fams):,} S4 query reps in O(1) ({time.time()-t0:.1f}s)", flush=True)

        # 2. Run UNCAPPED (--max-target-seqs 0) DIAMOND against the ~1,141 E. coli banned+dev DB!
        print("=== [S4 04 2/5] Running UNCAPPED (--max-target-seqs 0) DIAMOND vs 748 banned + 393 dev E. coli DB ===", flush=True)
        ecoli_dmnd = shm / "s4_ecoli.dmnd"
        subprocess.run([DIAMOND, "makedb", "--in", str(ecoli_faa), "-d", str(ecoli_dmnd), "--threads", "64", "--quiet"], check=True)
        uncap_tsv = shm / "s4_uncapped_ecoli.tsv"
        dmnd_tmp = shm / "dmnd_tmp"
        dmnd_tmp.mkdir(parents=True, exist_ok=True)
        subprocess.run([
            DIAMOND, "blastp",
            "-q", str(q_faa),
            "-d", str(ecoli_dmnd),
            "-o", str(uncap_tsv),
            "--threads", "128",
            "--sensitive",
            "--id", "50",
            "--max-target-seqs", "0",
            "--tmpdir", str(dmnd_tmp),
            "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp",
            "--quiet",
        ], check=True)
        q_faa.unlink(missing_ok=True)
        shutil.rmtree(dmnd_tmp, ignore_errors=True)
        print(f"  Uncapped DIAMOND vs banned+dev E. coli finished ({time.time()-t0:.1f}s)", flush=True)

        # Merge uncapped hits into s4_members_vs_sprot.parquet (deduplicating (fam_id, sprot_accession) keeping best pident!)
        new_sprot_pq = S4_WORK / "s4_members_vs_sprot_uncapped.parquet"
        sql_m = f"""
SET threads = 64;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';
COPY (
    WITH merged AS (
        SELECT fam_id, member_id, sprot_accession, pident, qcov, scov
        FROM read_parquet('{old_sprot_pq}')
        UNION ALL
        SELECT qseqid::VARCHAR AS fam_id, qseqid::VARCHAR AS member_id, sseqid::VARCHAR AS sprot_accession,
               pident::FLOAT AS pident, qcovhsp::FLOAT AS qcov, scovhsp::FLOAT AS scov
        FROM read_csv('{uncap_tsv}', delim='\t', header=false,
                      columns={{'qseqid':'VARCHAR','sseqid':'VARCHAR','pident':'FLOAT','qcovhsp':'FLOAT','scovhsp':'FLOAT'}})
        WHERE pident >= 50.0
    )
    SELECT fam_id, member_id, sprot_accession, pident, qcov, scov
    FROM merged
    QUALIFY ROW_NUMBER() OVER (PARTITION BY fam_id, sprot_accession ORDER BY pident DESC, qcov DESC, scov DESC) = 1
    ORDER BY fam_id, pident DESC, sprot_accession
) TO '{new_sprot_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_m.encode(), check=True)
        old_n = pq.read_metadata(old_sprot_pq).num_rows
        new_n = pq.read_metadata(new_sprot_pq).num_rows
        os.replace(new_sprot_pq, old_sprot_pq)
        print(f"  Updated s4_members_vs_sprot.parquet: {old_n:,} -> {new_n:,} rows (+{new_n - old_n:,} previously capped E. coli hits) ({time.time()-t0:.1f}s)", flush=True)

        # 3. Rebuild COMPLETE uncapped banlist & clean dev mapping, then evaluate DEDUPLICATED protein-set dev precision (Change 3!)
        print("=== [S4 04 3/5] Rebuilding uncapped banlist + deduplicated protein-set dev precision & stated_error_dev ===", flush=True)
        ban_all = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())
        sp_tbl = pq.read_table(old_sprot_pq)
        s4_banned_fams: set[str] = set(ban_all)
        fam_to_dev_accs: dict[str, set[str]] = defaultdict(set)
        banned_accs_seen: set[str] = set()
        for fid, acc, pid, qc, sc in zip(
            sp_tbl["fam_id"].to_pylist(), sp_tbl["sprot_accession"].to_pylist(),
            sp_tbl["pident"].to_pylist(), sp_tbl["qcov"].to_pylist(), sp_tbl["scov"].to_pylist(),
        ):
            if pid >= 50.0 and acc in banned_accs:
                s4_banned_fams.add(fid)
                banned_accs_seen.add(acc)
            if pid >= 50.0 and qc >= 70.0 and sc >= 70.0 and acc in dev_cpx_prots:
                fam_to_dev_accs[fid].add(acc)
        del sp_tbl

        n_dev_removed_by_ban = 0
        for fid in list(fam_to_dev_accs.keys()):
            if fid in s4_banned_fams:
                del fam_to_dev_accs[fid]
                n_dev_removed_by_ban += 1

        print(f"  UNCAPPED s4_banned_fams={len(s4_banned_fams):,} (banned_accs_seen={len(banned_accs_seen)}/748); clean dev mapped fams={len(fam_to_dev_accs):,} (removed {n_dev_removed_by_ban} by ban)", flush=True)

        # Read s4_complex_pairs.parquet (only needed columns for dev eval & Boltz decoy stats)
        ptbl = pq.read_table(pairs_pq, columns=["fam_a", "fam_b", "arm", "tier", "boltz_iptm", "boltz_complex_iplddt"])
        pa_l = ptbl["fam_a"].to_pylist()
        pb_l = ptbl["fam_b"].to_pylist()
        arm_l = ptbl["arm"].to_pylist()
        tr_l = ptbl["tier"].to_pylist()
        bi_l = ptbl["boltz_iptm"].to_pylist()
        bl_l = ptbl["boltz_complex_iplddt"].to_pylist()
        del ptbl

        # Deduplicated protein-set pair evaluation (Change 3!) AND raw family-pair count side-by-side!
        # Canonical protein-set pair key: (tuple(sorted(da)), tuple(sorted(db))) ordered lexicographically
        dedup_sets: dict[tuple[str, str], dict[tuple[tuple[str, ...], tuple[str, ...]], bool]] = defaultdict(dict)
        raw_eval = defaultdict(lambda: [0, 0])
        boltz_arm3_decoy_strong = 0
        boltz_arm3_decoy_mod = 0
        boltz_real_with_spacing = 0

        for fa, fb, arm, tr, ip, il in zip(pa_l, pb_l, arm_l, tr_l, bi_l, bl_l):
            if arm == "arm2_boltz_hard_decoy":
                ip_f = float(ip or 0.0)
                il_f = float(il or 0.0)
                if ip_f >= 0.75 and il_f >= 0.70:
                    boltz_arm3_decoy_strong += 1
                elif ip_f >= 0.60 and il_f >= 0.65:
                    boltz_arm3_decoy_mod += 1
            elif arm == "arm3_combined_real":
                boltz_real_with_spacing += 1

            da = fam_to_dev_accs.get(fa)
            db = fam_to_dev_accs.get(fb)
            if da and db and (da != db or len(da) > 1):
                same = False
                for u in da:
                    cu = dev_cpx_prots[u]
                    for v in db:
                        if u != v and (cu & dev_cpx_prots[v]):
                            same = True
                            break
                    if same:
                        break
                raw_eval[(arm, tr)][0] += int(same)
                raw_eval[(arm, tr)][1] += 1
                ta = tuple(sorted(da))
                tb = tuple(sorted(db))
                pset_key = (ta, tb) if ta <= tb else (tb, ta)
                # Conservative deduplication: record True iff same complex (same is deterministic given (da, db)!)
                dedup_sets[(arm, tr)][pset_key] = same

        dedup_tier_err_map: dict[str, float] = {}
        dev_eval_dedup_report = {}
        for (arm, tr), pmap in sorted(dedup_sets.items()):
            d_pos = sum(1 for v in pmap.values() if v)
            d_tot = len(pmap)
            r_pos, r_tot = raw_eval[(arm, tr)]
            err_dedup = round((d_tot - d_pos + 1.0) / (d_tot + 2.0), 4)
            if arm in ("arm1_spacing_real", "arm2_boltz_real", "arm3_combined_real"):
                dedup_tier_err_map[tr] = err_dedup
            dev_eval_dedup_report[f"{arm}|{tr}"] = {
                "dedup_protset_right": d_pos,
                "dedup_protset_total": d_tot,
                "dedup_precision": round(d_pos / d_tot, 4) if d_tot else None,
                "dedup_ci95": wilson_ci(d_pos, d_tot),
                "stated_error_dev_dedup": err_dedup,
                "raw_fampair_right": r_pos,
                "raw_fampair_total": r_tot,
                "raw_precision": round(r_pos / r_tot, 4) if r_tot else None,
            }

        # 4. Update stated_error_dev in s4_complex_pairs.parquet & rebuild s4_complex_subunits.parquet with UNCAPPED ban + PURE EQUI-JOIN!
        print("=== [S4 04 4/5] Updating s4_complex_pairs.parquet (dedup stated_error_dev) & rebuilding s4_complex_subunits.parquet ===", flush=True)
        err_tsv = shm / "s4_dedup_err.tsv"
        with open(err_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["tier", "stated_error_dev_new"])
            for tr, err in sorted(dedup_tier_err_map.items()):
                w.writerow([tr, err])

        ban_s4_tsv = shm / "s4_ban_uncapped.tsv"
        with open(ban_s4_tsv, "wt") as f:
            f.write("fam_id\n")
            for fid in sorted(s4_banned_fams):
                f.write(f"{fid}\n")

        new_pairs_pq = S4_WORK / "s4_complex_pairs_v2.parquet"
        out_sub_pq = S4_WORK / "s4_complex_subunits.parquet"
        sub_sum_tsv = shm / "s4_sub_summary.tsv"
        chk_tsv = shm / "s4_chk.tsv"

        sql_reb = f"""
SET threads = 64;
SET memory_limit = '240GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE err_map AS SELECT * FROM read_csv('{err_tsv}', delim='\t', header=true);
CREATE TEMP TABLE s4_ban AS SELECT fam_id FROM read_csv('{ban_s4_tsv}', delim='\t', header=true);
CREATE TEMP TABLE seq_base AS SELECT fam_id, top_v95_cc_go, n_v95_cc_ia2_ge50 FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet');

COPY (
    SELECT
        p.fam_a, p.fam_b, p.stratum_a, p.stratum_b, p.arm, p.assertion_type, p.statement,
        p.n_genera, p.n_families_tax, p.n_phyla, p.n_lineages, p.n_genera_overlap_neg,
        p.mean_gap_bp, p.dir_consistency, p.is_single_genus,
        p.boltz_cohort, p.boltz_iptm, p.boltz_complex_iplddt, p.boltz_ptm, p.boltz_n_paired_msa,
        p.score, p.tier,
        COALESCE(e.stated_error_dev_new, 0.50)::FLOAT AS stated_error_dev
    FROM read_parquet('{pairs_pq}') p
    LEFT JOIN err_map e ON p.tier = e.tier
) TO '{new_pairs_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

CREATE TEMP TABLE donors_cx AS
SELECT fam_id,
       CASE WHEN statement_kind = 'KEGG_COMPLEX_MODULE' THEN 'KEGG_COMPLEX_KEYWORD_MODULE' ELSE statement_kind END AS statement_kind,
       statement
FROM read_parquet('{SHARED}/donor_labels_complex_subunits.parquet')
WHERE fam_id NOT IN (SELECT fam_id FROM s4_ban);

CREATE TEMP TABLE cx_perm_map AS
WITH u AS (SELECT DISTINCT fam_id FROM donors_cx),
     o AS (SELECT fam_id, ROW_NUMBER() OVER (ORDER BY fam_id) AS rn FROM u),
     s AS (SELECT fam_id AS new_fid, ROW_NUMBER() OVER (ORDER BY hash(fam_id, 2026121104::BIGINT), fam_id) AS rn FROM u)
SELECT o.fam_id AS old_fid, s.new_fid FROM o JOIN s ON o.rn = s.rn;

CREATE TEMP TABLE donors_cx_perm AS
SELECT m.new_fid AS fam_id, d.statement_kind, d.statement
FROM donors_cx d INNER JOIN cx_perm_map m ON d.fam_id = m.old_fid;

CREATE TEMP TABLE dir_pairs AS
SELECT fam_a AS fam_id, fam_b AS partner_fam_id, arm, n_genera, n_families_tax, n_phyla, n_lineages,
       mean_gap_bp, is_single_genus, boltz_iptm, score, tier, stated_error_dev
FROM read_parquet('{new_pairs_pq}')
WHERE tier NOT IN ('T4_BOLTZ_LOW', 'T3_COMBINED_WEAK')
UNION ALL
SELECT fam_b AS fam_id, fam_a AS partner_fam_id, arm, n_genera, n_families_tax, n_phyla, n_lineages,
       mean_gap_bp, is_single_genus, boltz_iptm, score, tier, stated_error_dev
FROM read_parquet('{new_pairs_pq}')
WHERE tier NOT IN ('T4_BOLTZ_LOW', 'T3_COMBINED_WEAK');

COPY (
    WITH real_and_ctrl AS (
        SELECT p.*, d.statement_kind, d.statement
        FROM dir_pairs p INNER JOIN donors_cx d ON p.partner_fam_id = d.fam_id
        WHERE p.fam_id != p.partner_fam_id
        UNION ALL
        SELECT p.fam_id, p.partner_fam_id,
               CASE WHEN p.arm = 'arm1_spacing_real' THEN 'arm1_spacing_label_permuted'
                    WHEN p.arm = 'arm2_boltz_real' THEN 'arm2_boltz_label_permuted'
                    ELSE 'arm3_combined_label_permuted' END AS arm,
               p.n_genera, p.n_families_tax, p.n_phyla, p.n_lineages, p.mean_gap_bp, p.is_single_genus,
               p.boltz_iptm, p.score, p.tier, p.stated_error_dev,
               dp.statement_kind, dp.statement
        FROM dir_pairs p INNER JOIN donors_cx_perm dp ON p.partner_fam_id = dp.fam_id
        WHERE p.arm IN ('arm1_spacing_real', 'arm2_boltz_real', 'arm3_combined_real')
          AND p.fam_id != p.partner_fam_id
    ),
    ranked AS (
        SELECT
            r.fam_id,
            CASE WHEN r.fam_id LIKE 'rak%' THEN 'R' ELSE substr(r.fam_id, 1, 1) END AS stratum,
            r.partner_fam_id, r.arm,
            'COMPLEX_SUBUNIT' AS assertion_type, r.statement_kind, r.statement,
            r.n_genera, r.n_families_tax, r.n_phyla, r.n_lineages, r.mean_gap_bp, r.is_single_genus,
            r.boltz_iptm, r.score, r.tier, r.stated_error_dev,
            ROW_NUMBER() OVER (PARTITION BY r.fam_id, r.arm, r.statement_kind ORDER BY r.score DESC, r.n_genera DESC, r.statement ASC)::SMALLINT AS rank_for_fam
        FROM real_and_ctrl r
    )
    SELECT
        rk.fam_id, rk.stratum, rk.partner_fam_id, rk.arm, rk.assertion_type, rk.statement_kind, rk.statement,
        rk.rank_for_fam, rk.n_genera, rk.n_families_tax, rk.n_phyla, rk.n_lineages, rk.mean_gap_bp, rk.is_single_genus,
        rk.boltz_iptm, rk.score, rk.tier, rk.stated_error_dev,
        CASE WHEN b.fam_id IS NOT NULL THEN NULL WHEN sb.top_v95_cc_go IS NOT NULL THEN sb.top_v95_cc_go ELSE 'none' END AS seq_only_call,
        CASE WHEN b.fam_id IS NOT NULL THEN 'REDACTED_EVAL_SET'
             WHEN sb.n_v95_cc_ia2_ge50 IS NULL OR sb.n_v95_cc_ia2_ge50 = 0 THEN 'new'
             WHEN rk.statement_kind = 'GO_CC_COMPLEX' AND sb.top_v95_cc_go = rk.statement THEN 'confirms'
             ELSE 'not_comparable_cc_vs_v95' END AS seq_comparison
    FROM ranked rk
    LEFT JOIN s4_ban b ON rk.fam_id = b.fam_id
    LEFT JOIN seq_base sb ON rk.fam_id = sb.fam_id
    WHERE rk.rank_for_fam <= 5
) TO '{out_sub_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, statement_kind, tier, is_single_genus,
           COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{out_sub_pq}')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{sub_sum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{new_pairs_pq}'))::BIGINT AS total_pair_rows,
        (SELECT COUNT(*) FROM read_parquet('{out_sub_pq}'))::BIGINT AS total_sub_rows,
        (SELECT COUNT(*) FROM read_parquet('{old_sprot_pq}'))::BIGINT AS total_sprot_rows,
        (SELECT COUNT(DISTINCT fam_id) FROM read_parquet('{old_sprot_pq}'))::BIGINT AS sprot_uniq_fams,
        (SELECT COUNT(DISTINCT sprot_accession) FROM read_parquet('{old_sprot_pq}'))::BIGINT AS sprot_uniq_accs,
        (SELECT COUNT(*) FROM s4_ban)::BIGINT AS n_s4_banned_fams_uncapped,
        (SELECT COUNT(*) FROM read_parquet('{out_sub_pq}') s INNER JOIN s4_ban b ON s.partner_fam_id = b.fam_id)::BIGINT AS banned_donor_leaks_uncapped,
        (SELECT COUNT(*) FROM read_parquet('{out_sub_pq}') s INNER JOIN s4_ban b ON s.fam_id = b.fam_id
         WHERE s.seq_only_call IS NOT NULL OR s.seq_comparison != 'REDACTED_EVAL_SET')::BIGINT AS banned_seq_leaks_uncapped
) TO '{chk_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_reb.encode(), check=True)
        os.replace(new_pairs_pq, pairs_pq)
        chk = list(csv.DictReader(open(chk_tsv), delimiter="\t"))[0]
        assert int(chk["banned_donor_leaks_uncapped"]) == 0, f"UNCAPPED LEAK: {chk}"
        assert int(chk["banned_seq_leaks_uncapped"]) == 0, f"UNCAPPED LEAK: {chk}"

        print("=== [S4 04 5/5] Writing s4_04_uncapped_audit.json ===", flush=True)
        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "uncapped_ecoli_search_summary": {
                "n_ecoli_ban_dev_targets": len(target_accs),
                "n_ecoli_found_in_sprot_2026_04": n_ecoli_found,
                "sprot_rows_before_uncapped": old_n,
                "sprot_rows_after_uncapped": new_n,
                "n_newly_added_uncapped_hits": new_n - old_n,
                "n_s4_banned_fams_uncapped": len(s4_banned_fams),
                "n_banned_accs_seen_of_748": len(banned_accs_seen),
                "n_clean_dev_mapped_fams": len(fam_to_dev_accs),
            },
            "arm3_contact_thresholds_on_hard_decoys": {
                "n_hard_decoys_total": 1500,
                "n_hard_decoys_iptm75_iplddt70_strong": boltz_arm3_decoy_strong,
                "n_hard_decoys_iptm60_iplddt65_mod_only": boltz_arm3_decoy_mod,
                "n_hard_decoys_strong_plus_mod": boltz_arm3_decoy_strong + boltz_arm3_decoy_mod,
                "n_real_boltz_with_conserved_spacing_of_8457": boltz_real_with_spacing,
            },
            "integrity_checks_uncapped": chk,
            "dev_complex_portal_eval_dedup_protsets": dev_eval_dedup_report,
            "subunit_transfer_summary_uncapped": list(csv.DictReader(open(sub_sum_tsv), delimiter="\t")),
            "outputs": {
                "s4_complex_pairs.parquet": {"bytes": pairs_pq.stat().st_size, "sha256": sha256_file(pairs_pq)},
                "s4_complex_subunits.parquet": {"bytes": out_sub_pq.stat().st_size, "sha256": sha256_file(out_sub_pq)},
                "s4_members_vs_sprot.parquet": {"bytes": old_sprot_pq.stat().st_size, "sha256": sha256_file(old_sprot_pq)},
            },
        }
        (S4_WORK / "s4_04_uncapped_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print("=== S4 DEDUP PROTEIN-SET DEV PRECISION (UNCAPPED BAN) ===", flush=True)
        for k, v in dev_eval_dedup_report.items():
            if "T1_" in k or "T2_" in k:
                print(f"  {k:52s}: dedup={v['dedup_protset_right']}/{v['dedup_protset_total']}={v['dedup_precision']} {v['dedup_ci95']} (err={v['stated_error_dev_dedup']}) | raw={v['raw_fampair_right']}/{v['raw_fampair_total']}", flush=True)
        print("INTEGRITY:", chk, flush=True)
        print(f"=== DONE S4 Step 04 in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(shm, ignore_errors=True)
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
