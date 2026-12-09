#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 3 — Build PDB-to-v9.5.1 Manifest (NO labels read!).

Streams ONLY FASTA & tiny TSV metadata members from:
  - /project/k10018/empty-quarter/data/orix-structures-20261118/eq-gpu-annot-20261030.tar
    (out/esmfold_dark/chunk_*.tsv.gz + out/esmfold_ctrl/chunk_*.tsv.gz +
     inputs/dark_family_reps.faa + inputs/ctrl_family_reps.faa + inputs/dark_reps.faa.gz)
  - /project/k10018/empty-quarter/data/orix-structures-20261118/folding-esmfold.files.tsv
Maps protein_id -> aa_md5 -> v9.5.1 fam_id via pure sequence MD5 against
v96_family_crosswalk.parquet (ZERO functional labels inspected!).

Writes:
  /scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b3_domain_chop/b3_pdb_manifest.parquet
  /scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b3_domain_chop/b3_pdb_manifest_audit.json
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import tarfile
import time
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/stage_b_b3_domain_chop"
TMP_DIR = OUT_DIR / "_tmp_b3_man"
DDB_TMP = OUT_DIR / "_ddb_b3_man"
DUCKDB = "/project/k10018/sw/bin/duckdb"

ORIX_DIR = Path("/project/k10018/empty-quarter/data/orix-structures-20261118")
EQ_ANNOT_TAR = ORIX_DIR / "eq-gpu-annot-20261030.tar"
NOVELFOLD_FILES_TSV = ORIX_DIR / "folding-esmfold.files.tsv"
XWALK_PQ = ROOT / "gspa-v9.6/work/a01_crosswalk/v96_family_crosswalk.parquet"
EQ_GENES_S0 = ROOT / "gspa-v8.0/work/all_v8_genes/eq_s0.parquet"
EQ_GENES_CULT = ROOT / "gspa-v8.0/work/all_v8_genes/eq_cultures.parquet"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_fasta_md5(fh, out_map: dict[str, tuple[str, int]]) -> int:
    n = 0
    pid = None
    buf = []
    for line in fh:
        if line.startswith(">"):
            if pid is not None:
                seq = "".join(buf).strip().rstrip("*").upper()
                if seq:
                    out_map[pid] = (hashlib.md5(seq.encode("ascii")).hexdigest(), len(seq))
                    n += 1
            pid = line[1:].strip().split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if pid is not None:
        seq = "".join(buf).strip().rstrip("*").upper()
        if seq:
            out_map[pid] = (hashlib.md5(seq.encode("ascii")).hexdigest(), len(seq))
            n += 1
    return n


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    DDB_TMP.mkdir(parents=True, exist_ok=True)

    print("=== [1/3] Streaming FASTAs & chunk TSVs from eq-gpu-annot-20261030.tar ===", flush=True)
    id_to_md5_len: dict[str, tuple[str, int]] = {}
    pdb_rows: list[dict] = []  # raw PDB entries before MD5 -> fam_id join

    with tarfile.open(EQ_ANNOT_TAR, "r") as tf:
        for m in tf:
            if not m.isfile():
                continue
            name = m.name
            if name in (
                "eq-gpu-annot-20261030/inputs/dark_family_reps.faa",
                "eq-gpu-annot-20261030/inputs/ctrl_family_reps.faa",
            ):
                ef = tf.extractfile(m)
                if ef is not None:
                    n = parse_fasta_md5(ef.read().decode("ascii").splitlines(), id_to_md5_len)
                    print(f"  Parsed {name}: {n:,} seqs", flush=True)
            elif name == "eq-gpu-annot-20261030/inputs/dark_reps.faa.gz":
                ef = tf.extractfile(m)
                if ef is not None:
                    with gzip.open(io.BytesIO(ef.read()), "rt", encoding="ascii") as gz:
                        n = parse_fasta_md5(gz, id_to_md5_len)
                    print(f"  Parsed {name}: {n:,} seqs", flush=True)
            elif (
                name.startswith("eq-gpu-annot-20261030/out/esmfold_dark/chunk_")
                or name.startswith("eq-gpu-annot-20261030/out/esmfold_ctrl/chunk_")
            ) and name.endswith(".tsv.gz"):
                cohort = "esmfold_dark" if "/esmfold_dark/" in name else "esmfold_ctrl"
                chunk_tar = name[:-7] + ".tar"
                ef = tf.extractfile(m)
                if ef is None:
                    continue
                with gzip.open(io.BytesIO(ef.read()), "rt", encoding="ascii") as gz:
                    for r in csv.DictReader(gz, delimiter="\t"):
                        if r.get("status") != "ok":
                            continue
                        pdb_rows.append({
                            "protein_id": r["id"],
                            "cohort_tag": cohort,
                            "source_archive": str(EQ_ANNOT_TAR),
                            "chunk_tar": chunk_tar,
                            "pdb_member": r["tar_member"],
                            "aa_len": int(r["length"]),
                            "mean_plddt": round(float(r["mean_plddt_ca_unit"]), 4),
                            "ptm": round(float(r["ptm"]), 4),
                        })

    print(f"  Loaded {len(pdb_rows):,} eq-gpu-annot PDB entries & {len(id_to_md5_len):,} sequence MD5s ({time.time()-t0:.1f}s)", flush=True)

    # Also add folding-esmfold.tar novelfold PDB entries whose protein_id is in dark_reps.faa.gz
    n_nf = 0
    if NOVELFOLD_FILES_TSV.exists():
        with open(NOVELFOLD_FILES_TSV) as f:
            for ln in f:
                ps = ln.rstrip("\n").split("\t")
                if len(ps) < 2:
                    continue
                path_s = ps[1]
                if path_s.startswith("folding/novelfold/pdb/") and path_s.endswith(".pdb"):
                    pid = os.path.basename(path_s)[:-4]
                    ml = id_to_md5_len.get(pid)
                    if ml is not None:
                        pdb_rows.append({
                            "protein_id": pid,
                            "cohort_tag": "folding_novelfold",
                            "source_archive": str(ORIX_DIR / "folding-esmfold.tar"),
                            "chunk_tar": "",
                            "pdb_member": path_s,
                            "aa_len": ml[1],
                            "mean_plddt": -1.0,  # not tabulated in novelfold files.tsv; computed if selected
                            "ptm": -1.0,
                        })
                        n_nf += 1
    print(f"  Added {n_nf:,} folding-esmfold novelfold entries with known MD5", flush=True)

    # Write unique MD5s & gene coordinates -> join to v96_family_crosswalk + eq_s0/eq_cultures (ZERO labels!)
    print("=== [2/3] Joining MD5 & exact EQ gene coordinates -> v9.5.1 fam_id via DuckDB ===", flush=True)
    md5_tsv = TMP_DIR / "b3_md5s.tsv"
    uniq_md5s = {id_to_md5_len[r["protein_id"]][0] for r in pdb_rows if r["protein_id"] in id_to_md5_len}
    with open(md5_tsv, "wt") as f:
        for m in sorted(uniq_md5s):
            f.write(m + "\n")

    coord_tsv = TMP_DIR / "b3_coords.tsv"
    seen_pid = set()
    with open(coord_tsv, "wt") as f:
        for r in pdb_rows:
            pid = r["protein_id"]
            if pid in seen_pid:
                continue
            seen_pid.add(pid)
            rhs = pid.split("::", 1)[-1]
            if "_" in rhs:
                cid, pos_s = rhs.rsplit("_", 1)
                if pos_s.isdigit():
                    f.write(f"{pid}\t{cid}\t{int(pos_s)}\t{r['aa_len']}\n")

    map_md5_tsv = TMP_DIR / "b3_md5_to_fam.tsv"
    map_coord_tsv = TMP_DIR / "b3_coord_to_fam.tsv"
    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{DDB_TMP}';

CREATE TEMP TABLE xw AS
SELECT fam_id, v95_tier, id_prefix, COALESCE(n_genomes_v95, 1)::BIGINT AS n_lineages, aa_md5
FROM read_parquet('{XWALK_PQ}');

COPY (
    SELECT m.aa_md5, MIN(x.fam_id) AS fam_id, MIN(x.v95_tier) AS v95_tier, MIN(x.id_prefix) AS id_prefix,
           MAX(x.n_lineages)::BIGINT AS n_lineages
    FROM read_csv('{md5_tsv}', header=false, columns={{'aa_md5':'VARCHAR'}}) m
    INNER JOIN xw x ON m.aa_md5 = x.aa_md5
    GROUP BY 1
) TO '{map_md5_tsv}' (HEADER false, DELIMITER '\t');

CREATE TEMP TABLE eq_genes AS
SELECT contig_id, pos_in_contig, aa_len, COALESCE(NULLIF(fam_id, ''), gene_uid) AS fam_id, match_fident
FROM read_parquet(['{EQ_GENES_S0}', '{EQ_GENES_CULT}'])
WHERE COALESCE(NULLIF(fam_id, ''), gene_uid) != '';

COPY (
    SELECT c.protein_id,
           ANY_VALUE(g.fam_id) AS fam_id,
           ANY_VALUE(COALESCE(x.v95_tier, 'UNKNOWN')) AS v95_tier,
           ANY_VALUE(COALESCE(x.id_prefix, '')) AS id_prefix,
           MAX(COALESCE(x.n_lineages, 1))::BIGINT AS n_lineages,
           MAX(COALESCE(g.match_fident, 0.0))::DOUBLE AS match_fident
    FROM read_csv('{coord_tsv}', delim='\t', header=false,
                  columns={{'protein_id':'VARCHAR','contig_id':'VARCHAR','pos_in_contig':'INTEGER','aa_len':'INTEGER'}}) c
    INNER JOIN eq_genes g
      ON c.contig_id = g.contig_id
     AND c.pos_in_contig = g.pos_in_contig
     AND ABS(c.aa_len - g.aa_len) <= 1
    LEFT JOIN xw x ON g.fam_id = x.fam_id
    GROUP BY 1
) TO '{map_coord_tsv}' (HEADER false, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    md5_to_fam: dict[str, tuple[str, str, str, int]] = {}
    with open(map_md5_tsv) as f:
        for ln in f:
            m, fid, tier, pfx, nlin = ln.rstrip("\n").split("\t")
            md5_to_fam[m] = (fid, tier, pfx, int(nlin))

    coord_to_fam: dict[str, tuple[str, str, str, int, float]] = {}
    with open(map_coord_tsv) as f:
        for ln in f:
            pid, fid, tier, pfx, nlin, mf = ln.rstrip("\n").split("\t")
            coord_to_fam[pid] = (fid, tier, pfx, int(nlin), float(mf))

    print(
        f"  MD5 matches: {len(md5_to_fam):,}/{len(uniq_md5s):,}; "
        f"EQ gene-coord matches: {len(coord_to_fam):,}/{len(seen_pid):,}",
        flush=True,
    )

    # Deduplicate to one best PDB per fam_id (preferring exact MD5 or higher pLDDT / longer protein)
    print("=== [3/3] Writing b3_pdb_manifest.parquet ===", flush=True)
    best_by_fam: dict[str, dict] = {}
    n_unmapped = 0
    join_counts = Counter()
    for r in pdb_rows:
        pid = r["protein_id"]
        ml = id_to_md5_len.get(pid)
        md5 = ml[0] if ml is not None else ""
        fm = md5_to_fam.get(md5) if md5 else None
        if fm is not None:
            fid, tier, pfx, nlin = fm
            jmethod = "EXACT_REP_MD5"
            mfident = 1.0
        else:
            cm = coord_to_fam.get(pid)
            if cm is None:
                n_unmapped += 1
                continue
            fid, tier, pfx, nlin, mfident = cm
            jmethod = "EXACT_EQ_GENE_COORD"
        join_counts[jmethod] += 1
        rec = {
            "fam_id": fid,
            "v95_tier": tier,
            "id_prefix": pfx,
            "n_lineages": nlin,
            "join_method": jmethod,
            "member_match_fident": round(mfident, 4),
            "protein_id": pid,
            "cohort_tag": r["cohort_tag"],
            "source_archive": r["source_archive"],
            "chunk_tar": r["chunk_tar"],
            "pdb_member": r["pdb_member"],
            "aa_len": r["aa_len"],
            "mean_plddt": r["mean_plddt"],
            "ptm": r["ptm"],
            "aa_md5": md5,
        }
        prev = best_by_fam.get(fid)
        rank_new = (1 if jmethod == "EXACT_REP_MD5" else 0, rec["mean_plddt"], rec["aa_len"])
        rank_old = (1 if prev["join_method"] == "EXACT_REP_MD5" else 0, prev["mean_plddt"], prev["aa_len"]) if prev else None
        if prev is None or rank_new > rank_old:
            best_by_fam[fid] = rec

    final_rows = [best_by_fam[k] for k in sorted(best_by_fam.keys())]
    out_pq = OUT_DIR / "b3_pdb_manifest.parquet"
    pq.write_table(pa.Table.from_pylist(final_rows), out_pq, compression="zstd")

    c_cohort = Counter(r["cohort_tag"] for r in final_rows)
    c_len200_pl70 = Counter(r["cohort_tag"] for r in final_rows if r["aa_len"] >= 200 and r["mean_plddt"] >= 0.70)
    c_len250_pl70 = Counter(r["cohort_tag"] for r in final_rows if r["aa_len"] >= 250 and r["mean_plddt"] >= 0.70)
    c_prefix = Counter((r["cohort_tag"], r["id_prefix"]) for r in final_rows)
    c_jmeth = Counter(r["join_method"] for r in final_rows)

    audit = {
        "step": "stage_b_b3_pdb_manifest",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "n_raw_pdb_rows": len(pdb_rows),
        "n_unmapped_raw_rows": n_unmapped,
        "raw_join_methods": dict(join_counts),
        "n_unique_fams_mapped": len(final_rows),
        "unique_join_methods": dict(c_jmeth),
        "by_cohort": dict(c_cohort),
        "by_cohort_len_ge200_plddt_ge70": dict(c_len200_pl70),
        "by_cohort_len_ge250_plddt_ge70": dict(c_len250_pl70),
        "by_cohort_prefix": {f"{k[0]}|{k[1]}": v for k, v in sorted(c_prefix.items())},
        "outputs": {
            out_pq.name: {
                "path": str(out_pq),
                "bytes": out_pq.stat().st_size,
                "row_count": len(final_rows),
                "sha256": sha256_file(out_pq),
            }
        },
    }
    (OUT_DIR / "b3_pdb_manifest_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    shutil.rmtree(DDB_TMP, ignore_errors=True)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
