#!/usr/bin/env python3
"""Prep job for Step 4A (dev-only schema inspection of system tables) & Step 4C (RCSB/SIFTS reviewed enzyme candidate selection)."""
from __future__ import annotations

import csv
import gzip
import json
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
DUCKDB = "/project/k10018/sw/bin/duckdb"
OUT_4C = ROOT / "gspa-v9.6/work/stage_b_b4c_multidom"

TARGETS_SYS = ROOT / "gspa-v9.6/eval/stage_b/targets_systems.tsv"
V81_CANON = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V81_PHMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
V951_RK = ROOT / "gspa-v9.5.1/release/v951_eq_rakpr_72k_hmm_master.parquet"
V93_OP = ROOT / "gspa-v9.3/release/v93_476k_fam_operon_edges_16p7m.parquet"

SPROT_META = ROOT / "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz"
SIFTS_UP = ROOT / "gspa-ml-v5/refs/sifts_pdb_chain_uniprot.tsv.gz"
FSDB_SPROT_LOOKUP = ROOT / "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k.lookup"

EC4_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(\d+)$")
EC3_RE = re.compile(r"^(\d+)\.(\d+)\.(\d+)\.(?:-|n\d+|\d+)$")


def parse_ec_tokens(raw: str) -> tuple[set[str], set[str]]:
    ec3s, ec4s = set(), set()
    if not raw:
        return ec3s, ec4s
    for tok in re.split(r"[;,\s]+", raw.strip()):
        tok = tok.replace("EC:", "").replace("ec:", "").strip()
        if not tok:
            continue
        m4 = EC4_RE.match(tok)
        if m4:
            ec4s.add(tok)
            ec3s.add(f"{m4.group(1)}.{m4.group(2)}.{m4.group(3)}.-")
        else:
            m3 = EC3_RE.match(tok)
            if m3:
                ec3s.add(f"{m3.group(1)}.{m3.group(2)}.{m3.group(3)}.-")
    return ec3s, ec4s


def prep_4a_schema() -> None:
    print("=== [4A Prep] Schema & DEV-ONLY sample of system master tables (ZERO sealed rows touched!) ===", flush=True)
    sql = f"""
SET threads = 16;
CREATE TEMP TABLE dev_sys AS
SELECT fam_id FROM read_csv('{TARGETS_SYS}', delim='\t', header=true) WHERE part = 'dev';

SELECT '=== DESCRIBE v81_canon_amr_def_master ===' AS s;
DESCRIBE SELECT * FROM read_parquet('{V81_CANON}');
SELECT COUNT(*) AS n_canon_rows, COUNT(DISTINCT fam_id) AS n_canon_fams FROM read_parquet('{V81_CANON}');
SELECT * FROM read_parquet('{V81_CANON}') WHERE fam_id IN (SELECT fam_id FROM dev_sys) LIMIT 5;

SELECT '=== DESCRIBE v81_p_novel_profile_hmm_master ===' AS s;
DESCRIBE SELECT * FROM read_parquet('{V81_PHMM}');
SELECT * FROM read_parquet('{V81_PHMM}') WHERE fam_id IN (SELECT fam_id FROM dev_sys) LIMIT 5;

SELECT '=== DESCRIBE v951_eq_rakpr_72k_hmm_master ===' AS s;
DESCRIBE SELECT * FROM read_parquet('{V951_RK}');

SELECT '=== DESCRIBE v93_476k_fam_operon_edges_16p7m ===' AS s;
DESCRIBE SELECT * FROM read_parquet('{V93_OP}');
SELECT COUNT(*) AS n_edges FROM read_parquet('{V93_OP}');

SELECT '=== Targets overlap with v81_canon / v81_phmm (DEV ONLY!) ===' AS s;
SELECT
    (SELECT COUNT(*) FROM dev_sys) AS n_dev,
    (SELECT COUNT(DISTINCT fam_id) FROM read_parquet('{V81_CANON}') WHERE fam_id IN (SELECT fam_id FROM dev_sys)) AS dev_in_canon,
    (SELECT COUNT(DISTINCT fam_id) FROM read_parquet('{V81_PHMM}') WHERE fam_id IN (SELECT fam_id FROM dev_sys)) AS dev_in_phmm;
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)


def prep_4c_rcsb() -> None:
    print("\n=== [4C Prep] Counting reviewed prokaryotic enzymes in Swiss-Prot x SIFTS RCSB PDB ===", flush=True)
    OUT_4C.mkdir(parents=True, exist_ok=True)

    # Load Swiss-Prot accessions in fsdb_sprot217k
    fsdb_accs = set()
    with open(FSDB_SPROT_LOOKUP) as f:
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 2:
                fsdb_accs.add(ps[1])

    # Load reviewed prokaryotic Swiss-Prot enzymes
    sprot_prok: dict[str, dict] = {}
    with gzip.open(SPROT_META, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        print("  sprot_all_tax_ec_go header:", hdr, flush=True)
        ix_acc = 0
        ix_lin = hdr.index("Taxonomic lineage (Ids)")
        ix_ec = hdr.index("EC number")
        ix_len = hdr.index("Length") if "Length" in hdr else -1
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) <= max(ix_lin, ix_ec, ix_len):
                continue
            lin = " " + ps[ix_lin]
            if " 2 (" in lin:
                dom = "Bacteria"
            elif " 2157 (" in lin:
                dom = "Archaea"
            else:
                continue
            ec3s, ec4s = parse_ec_tokens(ps[ix_ec])
            if not ec3s:
                continue
            alen = int(ps[ix_len]) if (ix_len >= 0 and ps[ix_len].isdigit()) else 0
            sprot_prok[ps[ix_acc]] = {
                "acc": ps[ix_acc],
                "domain": dom,
                "aa_len": alen,
                "ec3s": sorted(ec3s),
                "ec4s": sorted(ec4s),
                "in_fsdb": ps[ix_acc] in fsdb_accs,
            }

    print(f"  Reviewed prok Swiss-Prot enzymes: {len(sprot_prok):,} (len>=250: {sum(1 for v in sprot_prok.values() if v['aa_len']>=250):,}, len>=300: {sum(1 for v in sprot_prok.values() if v['aa_len']>=300):,})", flush=True)

    # Read SIFTS pdb_chain_uniprot.tsv.gz to find best full-length crystal structure per UniProt accession
    best_pdb: dict[str, tuple[int, float, str, str, int, int]] = {}
    with gzip.open(SIFTS_UP, "rt") as f:
        for ln in f:
            if ln.startswith("#") or ln.startswith("PDB\t"):
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 9:
                continue
            pdb_id, chain, sp_acc = ps[0].lower(), ps[1], ps[2]
            info = sprot_prok.get(sp_acc)
            if info is None:
                continue
            try:
                sp_beg, sp_end = int(ps[7]), int(ps[8])
            except ValueError:
                continue
            span = sp_end - sp_beg + 1
            if span < 220:
                continue
            alen = info["aa_len"] or span
            cov = span / max(1, alen)
            if cov < 0.75:
                continue
            # Prefer highest coverage, then longest span, deterministic tiebreak by pdb_id/chain
            cand = (span, round(cov, 4), pdb_id, chain, sp_beg, sp_end)
            prev = best_pdb.get(sp_acc)
            if prev is None or (cand[1], cand[0], -len(pdb_id)) > (prev[1], prev[0], -len(prev[2])):
                best_pdb[sp_acc] = cand

    rows = []
    for acc, (span, cov, pdb_id, chain, sp_beg, sp_end) in sorted(best_pdb.items()):
        info = sprot_prok[acc]
        rows.append({
            "uniprot_acc": acc,
            "domain": info["domain"],
            "aa_len": info["aa_len"],
            "pdb_id": pdb_id,
            "chain_id": chain,
            "sp_beg": sp_beg,
            "sp_end": sp_end,
            "pdb_span": span,
            "pdb_cov": cov,
            "n_ec3": len(info["ec3s"]),
            "ec3_list": ";".join(info["ec3s"]),
            "ec4_list": ";".join(info["ec4s"]),
            "in_fsdb_sprot217k": int(info["in_fsdb"]),
        })

    out_tsv = OUT_4C / "b4c_rcsb_sprot_prok_candidates.tsv"
    with open(out_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    n_250 = sum(1 for r in rows if r["aa_len"] >= 250)
    n_300 = sum(1 for r in rows if r["aa_len"] >= 300)
    n_s1_250 = sum(1 for r in rows if r["aa_len"] >= 250 and r["n_ec3"] == 1)
    n_s1_300 = sum(1 for r in rows if r["aa_len"] >= 300 and r["n_ec3"] == 1)
    print(json.dumps({
        "total_rcsb_prok_enzymes_span220_cov75": len(rows),
        "aa_len_ge250": n_250,
        "aa_len_ge300": n_300,
        "single_ec3_ge250": n_s1_250,
        "single_ec3_ge300": n_s1_300,
        "unique_pdb_ids": len({r["pdb_id"] for r in rows}),
        "out_tsv": str(out_tsv),
    }, indent=2), flush=True)


if __name__ == "__main__":
    prep_4a_schema()
    prep_4c_rcsb()
