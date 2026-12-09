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

    # Write unique MD5s and join to v96_family_crosswalk.parquet (pure sequence MD5 -> v9.5.1 fam_id!)
    print("=== [2/3] Joining pure sequence MD5 -> v9.5.1 fam_id via DuckDB ===", flush=True)
    md5_tsv = TMP_DIR / "b3_md5s.tsv"
    uniq_md5s = {id_to_md5_len[r["protein_id"]][0] for r in pdb_rows if r["protein_id"] in id_to_md5_len}
    with open(md5_tsv, "wt") as f:
        for m in sorted(uniq_md5s):
            f.write(m + "\n")

    map_tsv = TMP_DIR / "b3_md5_to_fam.tsv"
    sql = f"""
SET threads = 128;
SET memory_limit = '310GB';
SET temp_directory = '{DDB_TMP}';
COPY (
    SELECT m.aa_md5, MIN(x.fam_id) AS fam_id, MIN(x.v95_tier) AS v95_tier, MIN(x.id_prefix) AS id_prefix,
           MAX(COALESCE(x.n_genomes_v95, 1))::BIGINT AS n_lineages
    FROM read_csv('{md5_tsv}', header=false, columns={{'aa_md5':'VARCHAR'}}) m
    INNER JOIN read_parquet('{XWALK_PQ}') x ON m.aa_md5 = x.aa_md5
    GROUP BY 1
) TO '{map_tsv}' (HEADER false, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    md5_to_fam: dict[str, tuple[str, str, str, int]] = {}
    with open(map_tsv) as f:
        for ln in f:
            m, fid, tier, pfx, nlin = ln.rstrip("\n").split("\t")
            md5_to_fam[m] = (fid, tier, pfx, int(nlin))
    print(f"  MD5 matches in v96_family_crosswalk: {len(md5_to_fam):,}/{len(uniq_md5s):,}", flush=True)

    # Deduplicate to one best PDB per (fam_id, cohort_tag) and also prefer eq-gpu-annot (has pLDDT) over novelfold
    print("=== [3/3] Writing b3_pdb_manifest.parquet ===", flush=True)
    best_by_fam: dict[str, dict] = {}
    n_unmapped = 0
    for r in pdb_rows:
        ml = id_to_md5_len.get(r["protein_id"])
        if ml is None:
            n_unmapped += 1
            continue
        md5 = ml[0]
        fm = md5_to_fam.get(md5)
        if fm is None:
            n_unmapped += 1
            continue
        fid, tier, pfx, nlin = fm
        rec = {
            "fam_id": fid,
            "v95_tier": tier,
            "id_prefix": pfx,
            "n_lineages": nlin,
            "protein_id": r["protein_id"],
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
        if prev is None or (rec["mean_plddt"], rec["aa_len"]) > (prev["mean_plddt"], prev["aa_len"]):
            best_by_fam[fid] = rec

    final_rows = [best_by_fam[k] for k in sorted(best_by_fam.keys())]
    out_pq = OUT_DIR / "b3_pdb_manifest.parquet"
    pq.write_table(pa.Table.from_pylist(final_rows), out_pq, compression="zstd")

    c_cohort = Counter(r["cohort_tag"] for r in final_rows)
    c_len200_pl70 = Counter(r["cohort_tag"] for r in final_rows if r["aa_len"] >= 200 and r["mean_plddt"] >= 0.70)
    c_len250_pl70 = Counter(r["cohort_tag"] for r in final_rows if r["aa_len"] >= 250 and r["mean_plddt"] >= 0.70)
    c_prefix = Counter((r["cohort_tag"], r["id_prefix"]) for r in final_rows)

    audit = {
        "step": "stage_b_b3_pdb_manifest",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "n_raw_pdb_rows": len(pdb_rows),
        "n_unmapped_raw_rows": n_unmapped,
        "n_unique_fams_mapped": len(final_rows),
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
