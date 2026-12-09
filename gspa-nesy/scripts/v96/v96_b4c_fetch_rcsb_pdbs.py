#!/usr/bin/env python3
"""Fetch experimental crystal chains from RCSB PDB for Step 4C reviewed-protein multi-domain benchmark
and pack clean single-chain PDBs (<uniprot_acc>.pdb, chain A, altloc A/' ') into ONE .tar.gz archive."""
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
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_clean_chain(pdb_bytes: bytes, target_chain: str) -> tuple[bytes | None, int]:
    """Extract ATOM lines for target_chain (first MODEL only), keep altloc ' '/'A', normalize chain to 'A'."""
    text = gzip.decompress(pdb_bytes).decode("ascii", errors="ignore")
    out_lines: list[str] = []
    seen_res_atoms: set[tuple[str, str]] = set()
    res_bb: dict[str, set[str]] = {}
    in_model = False
    model_seen = False

    for ln in text.splitlines():
        if ln.startswith("MODEL "):
            if model_seen:
                break
            in_model = True
            model_seen = True
            continue
        if ln.startswith("ENDMDL") and in_model:
            break
        if not ln.startswith("ATOM  ") or len(ln) < 54:
            continue
        ch = ln[21]
        if ch != target_chain:
            continue
        alt = ln[16]
        if alt not in (" ", "A"):
            continue
        icode = ln[26]
        if icode != " ":
            continue
        res_seq = ln[22:26].strip()
        atom_name = ln[12:16].strip()
        key = (res_seq, atom_name)
        if key in seen_res_atoms:
            continue
        seen_res_atoms.add(key)
        if atom_name in ("N", "CA", "C", "O"):
            res_bb.setdefault(res_seq, set()).add(atom_name)
        # Normalize altloc to ' ' and chain ID to 'A' so Merizo & Foldseek parse uniformly
        norm = ln[:16] + " " + ln[17:21] + "A" + ln[22:]
        out_lines.append(norm)

    complete_res = {r for r, atoms in res_bb.items() if len(atoms) == 4}
    if len(complete_res) < 180:
        return None, len(complete_res)
    # Keep only residues with complete N, CA, C, O backbone
    kept = [ln for ln in out_lines if ln[22:26].strip() in complete_res]
    kept.append("END")
    return ("\n".join(kept) + "\n").encode("ascii"), len(complete_res)


def fetch_one_pdb(pdb_id: str) -> tuple[str, bytes | None, str]:
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb.gz"
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "GSPA-v96-benchmark/1.0"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                return pdb_id, resp.read(), "ok"
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return pdb_id, None, "http_404_cif_only"
            if attempt == 2:
                return pdb_id, None, f"http_{e.code}"
            time.sleep(0.5 * (attempt + 1))
        except Exception as e:
            if attempt == 2:
                return pdb_id, None, f"err:{type(e).__name__}"
            time.sleep(0.5 * (attempt + 1))
    return pdb_id, None, "err:unknown"


def main() -> None:
    t0 = time.time()
    base = Path("/home/leechuck/.gemini/antigravity-cli/brain/a5025a02-1f98-48b4-9d75-5d3e35e91d59/scratch/b4c")
    nr_tsv = base / "b4c_rcsb_nr30_targets.tsv"
    tar_out = base / "b4c_rcsb_nr30_pdbs.tar.gz"
    audit_out = base / "b4c_rcsb_fetch_audit.json"

    rows = list(csv.DictReader(open(nr_tsv), delimiter="\t"))
    by_pdb: dict[str, list[dict]] = {}
    for r in rows:
        by_pdb.setdefault(r["pdb_id"], []).append(r)

    print(f"Fetching {len(by_pdb):,} unique RCSB PDBs for {len(rows):,} nr30 reviewed prokaryotic enzymes...", flush=True)
    status_counts: dict[str, int] = {}
    ok_entries: list[dict] = []

    with tarfile.open(tar_out, "w:gz") as tf:
        with ThreadPoolExecutor(max_workers=24) as ex:
            futs = {ex.submit(fetch_one_pdb, pid): pid for pid in sorted(by_pdb)}
            done = 0
            for fut in as_completed(futs):
                pid, raw, st = fut.result()
                done += 1
                if raw is None:
                    status_counts[st] = status_counts.get(st, 0) + len(by_pdb[pid])
                else:
                    for r in by_pdb[pid]:
                        chain_bytes, n_res = extract_clean_chain(raw, r["chain_id"])
                        if chain_bytes is None:
                            status_counts["short_or_incomplete_bb"] = status_counts.get("short_or_incomplete_bb", 0) + 1
                            continue
                        acc = r["uniprot_acc"]
                        ti = tarfile.TarInfo(name=f"{acc}.pdb")
                        ti.size = len(chain_bytes)
                        tf.addfile(ti, io.BytesIO(chain_bytes))
                        status_counts["ok"] = status_counts.get("ok", 0) + 1
                        ok_entries.append({
                            "uniprot_acc": acc,
                            "pdb_id": pid,
                            "chain_id": r["chain_id"],
                            "n_complete_bb_res": n_res,
                        })
                if done % 300 == 0 or done == len(by_pdb):
                    print(f"  [{done:,}/{len(by_pdb):,}] ok={status_counts.get('ok', 0):,} ({time.time()-t0:.1f}s)", flush=True)

    audit = {
        "wall_seconds": round(time.time() - t0, 2),
        "n_targets_attempted": len(rows),
        "n_unique_pdb_ids": len(by_pdb),
        "status_counts": status_counts,
        "n_clean_single_chain_pdbs": len(ok_entries),
        "tar_path": str(tar_out),
        "tar_bytes": tar_out.stat().st_size,
        "tar_sha256": sha256_file(tar_out),
    }
    audit_out.write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
