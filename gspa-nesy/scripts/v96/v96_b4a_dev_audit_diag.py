#!/usr/bin/env python3
"""DEV-ONLY (part='dev', ZERO sealed rows!) diagnostic for Step 4A label normalization vs systems_vocabulary_dev.tsv."""
from __future__ import annotations

import csv
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
DUCKDB = "/project/k10018/sw/bin/duckdb"
TARGETS_SYS = ROOT / "gspa-v9.6/eval/stage_b/targets_systems.tsv"
VOCAB_DEV = ROOT / "gspa-v9.6/eval/stage_b/systems_vocabulary_dev.tsv"
V81_CANON = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V81_PHMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b4a_systems"

PADLOC_NUM_SUFFIX = re.compile(r"_\d{5}$")


def main() -> None:
    dev_vocab = set()
    with open(VOCAB_DEV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            dev_vocab.add(r["system_type"])

    tmp = Path(tempfile.mkdtemp(dir=str(OUT_DIR), prefix="_tmp_devdiag_"))
    try:
        p_canon = tmp / "dev_canon.tsv"
        p_phmm = tmp / "dev_phmm.tsv"
        p_cols = tmp / "cols.txt"
        sql = f"""
SET threads = 64;
SET memory_limit = '128GB';
CREATE TEMP TABLE dev_t AS
SELECT fam_id FROM read_csv('{TARGETS_SYS}', delim='\t', header=true) WHERE part = 'dev';

COPY (SELECT * FROM read_parquet('{V81_CANON}') c INNER JOIN dev_t d USING (fam_id)) TO '{p_canon}' (HEADER true, DELIMITER '\t');
COPY (SELECT * FROM read_parquet('{V81_PHMM}') p INNER JOIN dev_t d USING (fam_id)) TO '{p_phmm}' (HEADER true, DELIMITER '\t');
"""
        sp = tmp / "q.sql"
        sp.write_text(sql)
        with open(sp, "rb") as fin:
            subprocess.run([DUCKDB, ":memory:"], stdin=fin, check=True)

        canon_rows = {}
        with open(p_canon) as f:
            rdr = csv.DictReader(f, delimiter="\t")
            print("V81_CANON cols:", rdr.fieldnames)
            for r in rdr:
                canon_rows[r["fam_id"]] = r

        phmm_rows = {}
        with open(p_phmm) as f:
            rdr = csv.DictReader(f, delimiter="\t")
            print("V81_PHMM cols:", rdr.fieldnames)
            for r in rdr:
                phmm_rows[r["fam_id"]] = r

        all_dev = set()
        with open(TARGETS_SYS) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["part"] == "dev":
                    all_dev.add(r["fam_id"])

        print(f"Total DEV={len(all_dev)}, in V81_CANON={len(canon_rows)}, in V81_PHMM={len(phmm_rows)}, union={len(set(canon_rows)|set(phmm_rows))}")

        # Check which raw df_name / padloc_name / amr_type / expert_title fail to match dev_vocab!
        df_unmatched = Counter()
        pad_unmatched = Counter()
        amr_unmatched = Counter()
        exp_unmatched = Counter()
        zero_hit_fams = []

        for fid in sorted(all_dev):
            cr = canon_rows.get(fid)
            pr = phmm_rows.get(fid)
            matched = []
            raw_info = []
            for tag, r in (("C", cr), ("P", pr)):
                if not r:
                    continue
                if r.get("has_df") in ("1", "true", "True"):
                    dn = r.get("df_name", "")
                    raw_info.append(f"{tag}:df={dn}")
                    for tok in re.split(r"[;,]+", dn.strip()):
                        tok = tok.strip()
                        if not tok:
                            continue
                        b = tok.split("__", 1)[0].strip()
                        c = f"DefenseFinder:{b}"
                        if c not in dev_vocab and "_" in b and f"DefenseFinder:{b.rsplit('_',1)[0]}" in dev_vocab:
                            c = f"DefenseFinder:{b.rsplit('_',1)[0]}"
                        if c in dev_vocab:
                            matched.append(c)
                        else:
                            df_unmatched[f"{tag}:{tok} -> {c}"] += 1
                if r.get("has_padloc") in ("1", "true", "True"):
                    pn = r.get("padloc_name", "")
                    raw_info.append(f"{tag}:pad={pn}")
                    for tok in re.split(r"[;,]+", pn.strip()):
                        tok = tok.strip()
                        if not tok:
                            continue
                        b = PADLOC_NUM_SUFFIX.sub("", tok)
                        c = f"PADLOC:{b}"
                        if c in dev_vocab:
                            matched.append(c)
                        else:
                            pad_unmatched[f"{tag}:{tok} -> {c}"] += 1
                if r.get("has_amrfinder") in ("1", "true", "True") or r.get("has_amrprot") in ("1", "true", "True") or r.get("has_amrfinder_hmm") in ("1", "true", "True") or r.get("has_dmnd_amrprot") in ("1", "true", "True"):
                    at = r.get("amr_type", "")
                    raw_info.append(f"{tag}:amr={at}|sub={r.get('amr_subtype','')}|af={r.get('has_amrfinder')}|ap={r.get('has_amrprot')}|pid={r.get('amrprot_pident')}|qc={r.get('amrprot_qcov')}")
                    c = f"AMR:{at.strip().upper()}"
                    if c in dev_vocab:
                        matched.append(c)
                    else:
                        amr_unmatched[f"{tag}:{at} -> {c}"] += 1
                if r.get("has_dmnd_expert") in ("1", "true", "True") or r.get("has_bakta_expert") in ("1", "true", "True"):
                    et = r.get("expert_title", "") or r.get("bakta_expert_title", "")
                    raw_info.append(f"{tag}:exp={et}")
                    c = f"Bakta_Expert:{et.strip()[:20]}"
                    if c in dev_vocab:
                        matched.append(c)
                    else:
                        exp_unmatched[f"{tag}:{et} -> {c}"] += 1
            if not matched:
                zero_hit_fams.append((fid, raw_info, {k: v for k, v in (cr or {}).items() if v not in ("", "0", "0.0", "false", "False")} if cr else None))

        print(f"\nZero-matched DEV fams: {len(zero_hit_fams)}")
        for x in zero_hit_fams[:25]:
            print("  ZERO:", x)
        print("\nTop DF unmatched:", df_unmatched.most_common(25))
        print("\nTop PADLOC unmatched:", pad_unmatched.most_common(25))
        print("\nTop AMR unmatched:", amr_unmatched.most_common(15))
        print("\nTop EXPERT unmatched:", exp_unmatched.most_common(15))
    finally:
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
