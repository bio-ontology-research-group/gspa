#!/usr/bin/env python3
"""Prepare label-free UniProtKB/Swiss-Prot Bacteria + Archaea FASTA from official UniProt taxonomic_divisions .dat.gz.

Reads ONLY primary accession (first token on first AC line per entry) and amino-acid sequence (SQ ... //),
verifying declared SQ residue length on every entry and skipping ALL annotation lines (DE/GN/DR/CC/KW/FT/etc.).
Writes strictly `>{primary_accession}\n{sequence}\n` (ZERO annotations, ZERO labels, ZERO headers).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_dat_gz_sequences_only(dat_gz: Path, seen_accs: set[str], out_fh) -> tuple[int, int]:
    """Extract ONLY (primary_accession, sequence) from a UniProt .dat.gz file. Never inspects annotation records."""
    n_entries = 0
    n_aa = 0
    primary_acc: str | None = None
    expected_len: int | None = None
    in_seq = False
    seq_parts: list[str] = []

    with gzip.open(dat_gz, "rt", encoding="ascii", errors="strict") as fh:
        for line in fh:
            if in_seq:
                if line.startswith("//"):
                    assert primary_acc is not None and expected_len is not None
                    seq = "".join(seq_parts).replace(" ", "")
                    assert len(seq) == expected_len, (
                        f"Length mismatch for {primary_acc}: parsed {len(seq)} != SQ {expected_len}"
                    )
                    assert primary_acc not in seen_accs, f"Duplicate primary accession: {primary_acc}"
                    seen_accs.add(primary_acc)
                    out_fh.write(f">{primary_acc}\n{seq}\n")
                    n_entries += 1
                    n_aa += len(seq)
                    primary_acc = None
                    expected_len = None
                    in_seq = False
                    seq_parts = []
                else:
                    seq_parts.append(line.strip())
            elif primary_acc is None and line.startswith("AC   "):
                # Primary accession is the very first semicolon-delimited token on the first AC line of the entry
                tok = line[5:].split(";", 1)[0].strip()
                assert tok, f"Empty AC token in line: {line!r}"
                primary_acc = tok
            elif line.startswith("SQ   SEQUENCE"):
                # Format: "SQ   SEQUENCE   312 AA;  34567 MW;  ... CRC64;"
                parts = line.split()
                assert len(parts) >= 4 and parts[3].startswith("AA"), f"Unexpected SQ header: {line!r}"
                expected_len = int(parts[2])
                in_seq = True
                seq_parts = []
            # All other lines (ID, DE, GN, OS, OC, OX, CC, DR, KW, FT, etc.) are completely ignored!

    assert primary_acc is None and not in_seq, f"Truncated entry at EOF in {dat_gz}"
    return n_entries, n_aa


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reldate", required=True, type=Path)
    ap.add_argument("--archaea-dat-gz", required=True, type=Path)
    ap.add_argument("--bacteria-dat-gz", required=True, type=Path)
    ap.add_argument("--out-faa-gz", required=True, type=Path)
    ap.add_argument("--out-meta-json", required=True, type=Path)
    args = ap.parse_args()

    t0 = time.time()
    reldate_txt = args.reldate.read_text().strip()
    sha_arch = sha256_file(args.archaea_dat_gz)
    sha_bact = sha256_file(args.bacteria_dat_gz)

    seen_accs: set[str] = set()
    args.out_faa_gz.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.out_faa_gz, "wt", encoding="ascii", compresslevel=6) as out_fh:
        n_arch, aa_arch = parse_dat_gz_sequences_only(args.archaea_dat_gz, seen_accs, out_fh)
        n_bact, aa_bact = parse_dat_gz_sequences_only(args.bacteria_dat_gz, seen_accs, out_fh)

    out_sha = sha256_file(args.out_faa_gz)
    meta = {
        "created_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "reldate_txt": reldate_txt,
        "source_urls": {
            "reldate": "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt",
            "archaea": "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/taxonomic_divisions/uniprot_sprot_archaea.dat.gz",
            "bacteria": "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/taxonomic_divisions/uniprot_sprot_bacteria.dat.gz",
        },
        "source_sha256": {
            "uniprot_sprot_archaea.dat.gz": sha_arch,
            "uniprot_sprot_bacteria.dat.gz": sha_bact,
        },
        "counts": {
            "archaea_entries": n_arch,
            "archaea_residues": aa_arch,
            "bacteria_entries": n_bact,
            "bacteria_residues": aa_bact,
            "total_prok_entries": len(seen_accs),
            "total_prok_residues": aa_arch + aa_bact,
        },
        "label_free_fasta": {
            "filename": args.out_faa_gz.name,
            "bytes": args.out_faa_gz.stat().st_size,
            "sha256": out_sha,
            "header_format": ">{primary_accession} ONLY (zero annotations, zero labels)",
        },
    }
    args.out_meta_json.write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == "__main__":
    main()
