#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C2 — Selective Byte-Offset Reference Extraction into /project/.../gspa-v9.6/refs/.

Extracts ONLY the exact 20 approved Stage C reference files (~1,023 MiB total, per GSPA_v96_STAGE_C_PLAN.md Rev 2
& questions/04-stagec-scope-confirm.answer.md) by O(1) byte-offset seek from /project/k10018/gspa-v3/scratch-archive-20261210/,
verifies EVERY file's SHA-256 against its .tar.index.tsv entry, and records EXTRACTED_FROM_ARCHIVE_MANIFEST.tsv.
NEVER unpacks any whole tar archive onto scratch!
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

ARCHIVE = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS_DIR = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")

TARGETS = [
    # 8 core Stage C files (811.5 MiB)
    ("gspa-v9.3", "gspa-v9.3/release/v93_476k_fam_operon_edges_16p7m.parquet", "v93_476k_fam_operon_edges_16p7m.parquet"),
    ("gspa-v9.3", "gspa-v9.3/release/v93_16p7m_fam_vocab.parquet", "v93_16p7m_fam_vocab.parquet"),
    ("gspa-v9.5.1", "gspa-v9.5.1/release/v951_eq_rakpr_operon_edges.parquet", "v951_eq_rakpr_operon_edges.parquet"),
    ("gspa-v9.5.1", "gspa-v9.5.1/release/v951_eq_rakpr_72k_hmm_master.parquet", "v951_eq_rakpr_72k_hmm_master.parquet"),
    ("gspa-v9.5.1", "gspa-v9.5.1/release/v951_477k_genomes_meta.parquet", "v951_477k_genomes_meta.parquet"),
    ("gspa-v8.1", "gspa-v8.1/release/v81_canon_amr_def_master.parquet", "v81_canon_amr_def_master.parquet"),
    ("gspa-v8.1", "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet", "v81_p_novel_profile_hmm_master.parquet"),
    ("gspa-v7.2", "gspa-v7.2/release/v72_specialist_defense_and_expert.parquet", "v72_specialist_defense_and_expert.parquet"),
    # 12 approved Step C4 files (211.6 MiB: 2 metadata + 10 fsdb_sprot217k Foldseek DB files)
    ("gspa-ml-v5", "gspa-ml-v5/refs/sprot_all_tax_ec_go.tsv.gz", "sprot_all_tax_ec_go.tsv.gz"),
    ("gspa-ml-v5", "gspa-ml-v5/out/v5_c1_foldseek_template_hub_audit.parquet", "v5_c1_foldseek_template_hub_audit.parquet"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k", "fsdb_sprot217k/fsdb_sprot217k"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k.dbtype", "fsdb_sprot217k/fsdb_sprot217k.dbtype"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k.index", "fsdb_sprot217k/fsdb_sprot217k.index"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k.lookup", "fsdb_sprot217k/fsdb_sprot217k.lookup"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k_h", "fsdb_sprot217k/fsdb_sprot217k_h"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k_h.dbtype", "fsdb_sprot217k/fsdb_sprot217k_h.dbtype"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k_h.index", "fsdb_sprot217k/fsdb_sprot217k_h.index"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k_ss", "fsdb_sprot217k/fsdb_sprot217k_ss"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k_ss.dbtype", "fsdb_sprot217k/fsdb_sprot217k_ss.dbtype"),
    ("gspa-ml-v5", "gspa-ml-v5/work/a1_a3_planetary3di/fsdb_sprot217k_ss.index", "fsdb_sprot217k/fsdb_sprot217k_ss.index"),
]


def load_index(arch: str) -> dict[str, tuple[int, int, str]]:
    out = {}
    with open(ARCHIVE / f"{arch}.tar.index.tsv") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p, typ, sz, sha, off = ln.rstrip("\n").split("\t")
            if typ == "f":
                out[p] = (int(off), int(sz), sha)
    return out


def main() -> None:
    t0 = time.time()
    REFS_DIR.mkdir(parents=True, exist_ok=True)
    indexes = {a: load_index(a) for a in sorted({t[0] for t in TARGETS})}

    manifest_lines = ["archive\tmember_path\tdst_path\tbytes\toffset\tsha256\tverified\n"]
    tot_bytes = 0
    records = []

    for arch, mpath, dst_rel in TARGETS:
        assert mpath in indexes[arch], f"Missing {mpath} in {arch}.tar.index.tsv"
        off, sz, exp_sha = indexes[arch][mpath]
        dst = REFS_DIR / dst_rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        tar_p = ARCHIVE / f"{arch}.tar"

        h = hashlib.sha256()
        with open(tar_p, "rb") as fin, open(dst, "wb") as fout:
            fin.seek(off)
            rem = sz
            while rem > 0:
                chunk = fin.read(min(8 << 20, rem))
                assert chunk, f"Unexpected EOF reading {mpath} from {tar_p}"
                fout.write(chunk)
                h.update(chunk)
                rem -= len(chunk)
        got_sha = h.hexdigest()
        assert got_sha == exp_sha, f"SHA-256 mismatch for {mpath}: got {got_sha} != {exp_sha}"
        assert dst.stat().st_size == sz
        tot_bytes += sz
        manifest_lines.append(f"{arch}.tar\t{mpath}\t{dst}\t{sz}\t{off}\t{got_sha}\ttrue\n")
        records.append({"archive": f"{arch}.tar", "member": mpath, "dst": str(dst), "bytes": sz, "sha256": got_sha})
        print(f"  EXTRACTED & VERIFIED {dst_rel} ({sz:,} B, sha={got_sha[:12]}...)", flush=True)

    man_p = REFS_DIR / "EXTRACTED_FROM_ARCHIVE_MANIFEST.tsv"
    man_p.write_text("".join(manifest_lines))
    summary = {
        "step": "stage_c_step_c2_extract_refs",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "n_files_extracted": len(records),
        "total_bytes": tot_bytes,
        "total_mib": round(tot_bytes / (1 << 20), 2),
        "all_sha256_verified_against_tar_index": True,
        "manifest_path": str(man_p),
    }
    (REFS_DIR / "c2_extract_refs_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
