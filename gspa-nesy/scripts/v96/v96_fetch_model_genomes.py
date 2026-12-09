#!/usr/bin/env python3
"""Fetch complete NCBI RefSeq/GenBank genomic .fna.gz assemblies for public/pilot1_model_organisms.tsv.

Writes ONLY to /mnt/data2/leechuck/tmp/v96_model_fna/ (never /tmp), verifies every FASTA,
records exact assembly metadata & SHA-256 in pilot1_model_genomes_manifest.tsv, and packs a
single tar archive pilot1_model_genomes.tar for clean transfer to Shaheen.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import tarfile
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

MODEL_TSV = Path("/mnt/data2/leechuck/tmp/gspa-v96-coord/public/pilot1_model_organisms.tsv")
OUT_DIR = Path("/mnt/data2/leechuck/tmp/v96_model_fna")
FNA_DIR = OUT_DIR / "fna"

HEADERS = {"User-Agent": "GSPA-v96-academic/1.0 (KAUST BORG)"}


def fetch_json(url: str, retries: int = 3) -> dict:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=30) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    return {}


def pick_best_report(taxid: int, reports: list[dict]) -> dict | None:
    if not reports:
        return None

    def rank_key(r: dict) -> tuple:
        acc = r.get("accession", "")
        org_tid = int(r.get("organism", {}).get("tax_id", -1))
        ai = r.get("assembly_info", {})
        lvl = ai.get("assembly_level", "")
        cat = ai.get("refseq_category", "")
        status = ai.get("assembly_status", "")
        return (
            0 if status == "current" else 1,
            0 if org_tid == taxid else 1,
            0 if acc.startswith("GCF_") else 1,
            0 if cat == "reference genome" else (1 if cat else 2),
            0 if lvl == "Complete Genome" else (1 if lvl == "Chromosome" else 2),
            acc,
        )

    reports_sorted = sorted(reports, key=rank_key)
    return reports_sorted[0]


def download_fna(acc: str, dest_gz: Path) -> tuple[int, int, str]:
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA"
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=120) as resp:
                data = resp.read()
            zf = zipfile.ZipFile(io.BytesIO(data))
            fna_names = [n for n in zf.namelist() if n.endswith(".fna") and "/ncbi_dataset/data/" in ("/" + n)]
            if not fna_names:
                fna_names = [n for n in zf.namelist() if n.endswith(".fna")]
            assert fna_names, f"No .fna in zip for {acc}: {zf.namelist()}"
            raw_fna = zf.read(fna_names[0])
            n_contigs = 0
            total_bp = 0
            for line in raw_fna.splitlines():
                if line.startswith(b">"):
                    n_contigs += 1
                else:
                    total_bp += len(line.strip())
            assert n_contigs >= 1 and total_bp >= 100_000, f"Invalid FASTA for {acc}: contigs={n_contigs}, bp={total_bp}"
            with gzip.open(dest_gz, "wb", compresslevel=6) as gz:
                gz.write(raw_fna)
            sha = hashlib.sha256(dest_gz.read_bytes()).hexdigest()
            return n_contigs, total_bp, sha
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed downloading {acc}")


def main() -> None:
    FNA_DIR.mkdir(parents=True, exist_ok=True)
    with open(MODEL_TSV) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    manifest: list[dict] = []
    n_ok = n_named_ok = n_named_tot = 0

    for row in rows:
        taxid = int(row["ncbi_taxon_id"])
        name = row["scientific_name"]
        rank = row["rank"]
        up_file = row.get("uniprot_reference_proteome_file_in_exp296", "").strip()
        is_named = bool(up_file)
        if is_named:
            n_named_tot += 1

        # Query exact taxon RefSeq first, then fallback GenBank
        best = None
        for q in [
            f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxid}/dataset_report?filters.assembly_source=refseq&filters.reference_only=true&page_size=20",
            f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxid}/dataset_report?filters.assembly_source=refseq&page_size=25",
            f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxid}/dataset_report?page_size=25",
        ]:
            try:
                js = fetch_json(q)
                reps = js.get("reports", [])
                if reps:
                    best = pick_best_report(taxid, reps)
                    break
            except Exception:
                continue

        if best is None:
            print(f"  [MISS] taxid={taxid} ({name})", flush=True)
            manifest.append({
                "ncbi_taxon_id": taxid, "scientific_name": name, "rank": rank,
                "uniprot_proteome": up_file, "assembly": "", "assembly_level": "",
                "refseq_category": "", "matched_tax_id": "", "fna_file": "",
                "n_contigs": 0, "total_bp": 0, "sha256_fna_gz": "", "status": "MISSING",
            })
            continue

        acc = best["accession"]
        ai = best.get("assembly_info", {})
        lvl = ai.get("assembly_level", "")
        cat = ai.get("refseq_category", "")
        mtid = best.get("organism", {}).get("tax_id", "")
        fname = f"{taxid}__{acc}.fna.gz"
        dest_gz = FNA_DIR / fname

        if dest_gz.exists() and dest_gz.stat().st_size > 1000:
            raw = gzip.open(dest_gz, "rb").read()
            n_contigs = sum(1 for ln in raw.splitlines() if ln.startswith(b">"))
            total_bp = sum(len(ln.strip()) for ln in raw.splitlines() if not ln.startswith(b">"))
            sha = hashlib.sha256(dest_gz.read_bytes()).hexdigest()
        else:
            n_contigs, total_bp, sha = download_fna(acc, dest_gz)
            time.sleep(0.25)

        n_ok += 1
        if is_named:
            n_named_ok += 1
        print(f"  [OK] taxid={taxid} -> {acc} ({lvl}, {n_contigs} contigs, {total_bp:,} bp) [{name[:45]}]", flush=True)
        manifest.append({
            "ncbi_taxon_id": taxid, "scientific_name": name, "rank": rank,
            "uniprot_proteome": up_file, "assembly": acc, "assembly_level": lvl,
            "refseq_category": cat, "matched_tax_id": mtid, "fna_file": fname,
            "n_contigs": n_contigs, "total_bp": total_bp, "sha256_fna_gz": sha, "status": "OK",
        })

    man_path = OUT_DIR / "pilot1_model_genomes_manifest.tsv"
    with open(man_path, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(manifest[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(manifest)

    tar_path = OUT_DIR / "pilot1_model_genomes.tar"
    with tarfile.open(tar_path, "w") as tf:
        tf.add(man_path, arcname="pilot1_model_genomes_manifest.tsv")
        for p in sorted(FNA_DIR.glob("*.fna.gz")):
            tf.add(p, arcname=f"fna/{p.name}")

    print(f"\nSUMMARY: {n_ok}/{len(rows)} total taxa fetched; {n_named_ok}/{n_named_tot} named strains fetched.", flush=True)
    print(f"Manifest: {man_path}", flush=True)
    print(f"Archive:  {tar_path} ({tar_path.stat().st_size:,} bytes)", flush=True)


if __name__ == "__main__":
    main()
