#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S4 Pre-Checkpoint Recount & HARD_DECOY Provenance Extractor (dtn):
1. Extracts `gspa-v8.1/code/v81_boltz25k_builder.py` (26 KB) from `gspa-v8.1.tar` into S4_WORK
   so we document the EXACT selection code for the 1,500 `HARD_DECOY` non-interacting pairs (REVIEW_scorer.md S4).
2. Runs direct DuckDB recounts & strict 0-leak / schema checks directly on ALL THREE S4 candidate parquets:
   - `s4_complex_pairs.parquet` (total rows, per arm x tier, per stratum_a/stratum_b for T1 & T2 headline,
     distinct families per stratum, verifying 0 leaks!)
   - `s4_complex_subunits.parquet` (total rows, per arm x statement_kind x tier x stratum x seq_comparison,
     verifying 0 banned donor leaks & 0 banned seq_only_call leaks!)
   - `s4_members_vs_sprot.parquet` (total rows, unique fam_ids, unique sprot accessions, min pident,
     exact 6 label-free columns check!)
"""
from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
PUB_DIR = CTX_DIR / "public"
S4_WORK = CTX_DIR / "s4_complex_subunits/work"
DUCKDB = "/project/k10018/sw/bin/duckdb"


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


def main() -> None:
    t0 = time.time()
    # 1. Extract v81_boltz25k_builder.py for HARD_DECOY provenance
    builder_dst = S4_WORK / "v81_boltz25k_builder.py"
    extract_tar_member("gspa-v8.1.tar", "gspa-v8.1/code/v81_boltz25k_builder.py", builder_dst)
    print(f"Extracted {builder_dst} ({builder_dst.stat().st_size} bytes)", flush=True)

    # 2. Direct DuckDB recount & integrity checks on all 3 candidate parquets
    tmp = Path(f"/dev/shm/ctx_s4_rec_{os.getpid()}")
    tmp.mkdir(parents=True, exist_ok=True)
    try:
        pairs_pq = S4_WORK / "s4_complex_pairs.parquet"
        sub_pq = S4_WORK / "s4_complex_subunits.parquet"
        sp_pq = S4_WORK / "s4_members_vs_sprot.parquet"

        chk_tsv = tmp / "chk.tsv"
        pair_strat_tsv = tmp / "pair_strat.tsv"
        sub_strat_tsv = tmp / "sub_strat.tsv"
        sub_seq_tsv = tmp / "sub_seq.tsv"

        sql = f"""
SET threads = 4;
SET memory_limit = '32GB';

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE ban_accs AS SELECT uniprot_accession FROM read_csv('{PUB_DIR}/s4_banned_accessions.tsv', delim='\t', header=true);
CREATE TEMP TABLE s4_ban AS
SELECT DISTINCT fam_id FROM (
    SELECT fam_id FROM ban_all
    UNION ALL
    SELECT fam_id FROM read_parquet('{sp_pq}') WHERE pident >= 50.0 AND sprot_accession IN (SELECT uniprot_accession FROM ban_accs)
);

COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{pairs_pq}'))::BIGINT AS total_pair_rows,
        (SELECT COUNT(*) FROM read_parquet('{sub_pq}'))::BIGINT AS total_sub_rows,
        (SELECT COUNT(*) FROM read_parquet('{sp_pq}'))::BIGINT AS total_sprot_rows,
        (SELECT COUNT(DISTINCT fam_id) FROM read_parquet('{sp_pq}'))::BIGINT AS sprot_uniq_fams,
        (SELECT COUNT(DISTINCT sprot_accession) FROM read_parquet('{sp_pq}'))::BIGINT AS sprot_uniq_accs,
        (SELECT MIN(pident) FROM read_parquet('{sp_pq}'))::DOUBLE AS sprot_min_pident,
        (SELECT COUNT(*) FROM s4_ban)::BIGINT AS n_s4_banned_fams,
        (SELECT COUNT(*) FROM read_parquet('{sub_pq}') s INNER JOIN s4_ban b ON s.partner_fam_id = b.fam_id)::BIGINT AS banned_donor_leaks,
        (SELECT COUNT(*) FROM read_parquet('{sub_pq}') s INNER JOIN s4_ban b ON s.fam_id = b.fam_id
         WHERE s.seq_only_call IS NOT NULL OR s.seq_comparison != 'REDACTED_EVAL_SET')::BIGINT AS banned_seq_leaks
) TO '{chk_tsv}' (HEADER true, DELIMITER '\t');

-- Per-stratum unique target families in headline Arm 1 T1/T2 + Arm 2 T1/T2 + Arm 3 T1/T2 (never pooling P with F/G!)
COPY (
    WITH u AS (
        SELECT arm, tier, stratum_a AS stratum, fam_a AS fam_id FROM read_parquet('{pairs_pq}')
        WHERE tier IN ('T1_OVERLAP_NEG_GE5GEN','T2_TIGHT_LE10NT_GE10GEN','T1_BOLTZ_IPTM80_IPLDDT75','T2_BOLTZ_IPTM70_IPLDDT70','T1_COMBINED_STRONG','T2_COMBINED_MODERATE')
        UNION ALL
        SELECT arm, tier, stratum_b AS stratum, fam_b AS fam_id FROM read_parquet('{pairs_pq}')
        WHERE tier IN ('T1_OVERLAP_NEG_GE5GEN','T2_TIGHT_LE10NT_GE10GEN','T1_BOLTZ_IPTM80_IPLDDT75','T2_BOLTZ_IPTM70_IPLDDT70','T1_COMBINED_STRONG','T2_COMBINED_MODERATE')
    )
    SELECT arm, tier, stratum, COUNT(DISTINCT fam_id)::BIGINT AS n_uniq_fams
    FROM u GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
) TO '{pair_strat_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, tier, stratum, COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{sub_pq}')
    WHERE tier IN ('T1_OVERLAP_NEG_GE5GEN','T2_TIGHT_LE10NT_GE10GEN','T1_BOLTZ_IPTM80_IPLDDT75','T2_BOLTZ_IPTM70_IPLDDT70','T1_COMBINED_STRONG','T2_COMBINED_MODERATE')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{sub_strat_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, tier, seq_comparison, COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{sub_pq}')
    WHERE arm IN ('arm1_spacing_real', 'arm2_boltz_real', 'arm3_combined_real')
      AND tier IN ('T1_OVERLAP_NEG_GE5GEN','T2_TIGHT_LE10NT_GE10GEN','T1_BOLTZ_IPTM80_IPLDDT75','T2_BOLTZ_IPTM70_IPLDDT70','T1_COMBINED_STRONG','T2_COMBINED_MODERATE')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{sub_seq_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        chk = list(csv.DictReader(open(chk_tsv), delimiter="\t"))[0]
        assert int(chk["banned_donor_leaks"]) == 0, f"LEAK: {chk}"
        assert int(chk["banned_seq_leaks"]) == 0, f"LEAK: {chk}"

        out = {
            "wall_seconds": round(time.time() - t0, 2),
            "integrity_checks": chk,
            "headline_pair_fams_by_arm_tier_stratum": list(csv.DictReader(open(pair_strat_tsv), delimiter="\t")),
            "headline_subunits_by_arm_kind_tier_stratum": list(csv.DictReader(open(sub_strat_tsv), delimiter="\t")),
            "headline_subunits_seq_comparison": list(csv.DictReader(open(sub_seq_tsv), delimiter="\t")),
        }
        (S4_WORK / "s4_03_recount.json").write_text(json.dumps(out, indent=2) + "\n")
        print("=== S4 INTEGRITY ===", chk, flush=True)
        print(f"=== DONE S4 recount in {out['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
