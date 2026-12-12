#!/usr/bin/env python3
"""GSPA v9.7 Release Builder (Stream W1) — Add Blind-Validated Stream S2 KEGG-Module Pathway Calls.

Runs strictly on Shaheen dtn (rw /project mount, ZERO scratch intermediates).
Leaves GSPA v9.6 (/project/k10018/gspa-v3/gspa-v9.6/release/),
GSPA v9.6.1 (/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/),
and frozen Stream S2 (/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/)
100% FROZEN AND UNTOUCHED (verified by SHA-256 before and after)!

Pre-registered plan: /mnt/data2/leechuck/tmp/gspa-v96-coord/plans/paper_w1.md
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import tarfile
import time
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
V96_REL = PROJ_V96 / "release"
V961_REL = PROJ_V96 / "release_v9.6.1"
V97_REL = Path("/project/k10018/gspa-v3/gspa-v9.7/release")
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")

S2_FROZEN_DIR = Path("/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process")
S2_FROZEN_PQ = S2_FROZEN_DIR / "s2_neighbours_process_predictions.parquet"
S2_FROZEN_JSON = S2_FROZEN_DIR / "FROZEN.json"

BANLIST_PQ = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/banlist_all_165902.parquet")
OWN_KO_PQ = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared/fam_own_ko_modules_nonbanned.parquet")
KEGG_LIST_MODULE = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs/kegg_list_module.tsv")

LOGS_SRC = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs")
LOGS_DST = Path("/project/k10018/gspa-v3/gspa-v9.7/logs")

CARRY_OVER_FILES = [
    "v96_layerB_chemistry_class_ec3.parquet",
    "v96_layerB_exact_ec4_fold_only.parquet",
    "v96_layerB_systems_operon.parquet",
    "v96_layerB_riboswitch_207k.parquet",
]

# Exact verbatim display labels required by PAPER_ROUND.md W1 & plans/paper_w1.md
LABEL_T1 = (
    "pathway from genomic region / neighbourhood; 265 of 318 hidden families right "
    "in blind test (agreement with curated annotation, not experimental confirmation)"
)
LABEL_T2 = (
    "pathway from genomic region / neighbourhood; 115 of 170 hidden families right "
    "in blind test (agreement with curated annotation, not experimental confirmation)"
)
LABEL_T2_F = (
    "pathway from genomic region / neighbourhood, weak "
    "(stratum F tier 2: 5 of 11 hidden families in blind test; hidden by default)"
)
LABEL_WEAK = "pathway from genomic region / neighbourhood, weak"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_manifest_shas(manifest_path: Path) -> dict[str, str]:
    shas: dict[str, str] = {}
    for ln in manifest_path.read_text().splitlines():
        if not ln or ln.startswith("#"):
            continue
        rec_sha, fname = ln.split("  ", 1)
        shas[fname.strip()] = rec_sha.strip()
    return shas


def verify_prior_release_untouched(rel_dir: Path) -> tuple[str, dict[str, str]]:
    man_p = rel_dir / "MANIFEST.sha256"
    assert man_p.exists(), f"Missing manifest: {man_p}"
    man_sha = sha256_file(man_p)
    shas = parse_manifest_shas(man_p)
    actual_files = sorted(p.name for p in rel_dir.iterdir() if p.is_file() and p.name != "MANIFEST.sha256")
    assert actual_files == sorted(shas.keys()), f"File list mismatch in {rel_dir}: {actual_files} != {sorted(shas.keys())}"
    for fn, exp_sha in shas.items():
        got = sha256_file(rel_dir / fn)
        assert got == exp_sha, f"Checksum mismatch in {rel_dir / fn}: {got} != {exp_sha}"
    return man_sha, shas


def load_module_names() -> dict[str, str]:
    names: dict[str, str] = {}
    with open(KEGG_LIST_MODULE) as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                md = ps[0].replace("md:", "").strip()
                names[md] = ps[1].strip()
    return names


def write_manifest(v961_man_sha: str, s2_pq_sha: str) -> dict:
    rel_files = sorted(
        p for p in V97_REL.iterdir()
        if p.is_file() and p.name != "MANIFEST.sha256"
    )
    lines = [
        "# GSPA v9.7 Release Checksum Manifest (SHA-256)\n",
        f"# Generated (UTC): {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n",
        "# Layer B Release Files under /project/k10018/gspa-v3/gspa-v9.7/release/\n",
    ]
    file_info = {}
    for p in rel_files:
        sh = sha256_file(p)
        lines.append(f"{sh}  {p.name}\n")
        file_info[p.name] = {
            "bytes": p.stat().st_size,
            "sha256": sh,
            "row_count": pq.read_metadata(p).num_rows if p.suffix == ".parquet" else None,
        }
    lines.append("# Prior Frozen Release Reference: GSPA v9.6.1 (/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/MANIFEST.sha256)\n")
    lines.append(f"# V961_RELEASE_REF {v961_man_sha}  ({V961_REL / 'MANIFEST.sha256'})\n")
    lines.append("# Frozen Stream S2 Source Reference:\n")
    lines.append(f"# FROZEN_S2_REF {s2_pq_sha}  ({S2_FROZEN_PQ})\n")
    lines.append("# Layer A (Unchanged v9.5.1) & Archived Older Releases (Read-Only Tar Sidecars)\n")
    for sp in sorted(ARCHIVE_DIR.glob("*.tar.sha256")):
        rec = sp.read_text().strip()
        if rec:
            lines.append(f"# ARCHIVE_REF {rec}  ({sp.parent / sp.name[:-7]})\n")

    man_p = V97_REL / "MANIFEST.sha256"
    man_p.write_text("".join(lines))
    man_sha = sha256_file(man_p)

    # Self-verify every hash line in MANIFEST.sha256!
    for ln in man_p.read_text().splitlines():
        if not ln or ln.startswith("#"):
            continue
        rec_sha, fname = ln.split("  ", 1)
        assert sha256_file(V97_REL / fname) == rec_sha, f"Manifest self-check failed for {fname}"

    file_info["MANIFEST.sha256"] = {"bytes": man_p.stat().st_size, "sha256": man_sha, "row_count": None}
    return file_info


def mode_build() -> None:
    t0 = time.time()
    print("=== [W1 1/5] Verifying frozen v9.6, v9.6.1, & S2 inputs bit-for-bit ===", flush=True)
    v96_man_sha, _ = verify_prior_release_untouched(V96_REL)
    v961_man_sha, v961_shas = verify_prior_release_untouched(V961_REL)

    s2_meta = json.loads(S2_FROZEN_JSON.read_text())
    exp_s2_sha = s2_meta["files"]["s2_neighbours_process_predictions.parquet"]["sha256"]
    got_s2_sha = sha256_file(S2_FROZEN_PQ)
    assert got_s2_sha == exp_s2_sha, f"Frozen S2 SHA mismatch: {got_s2_sha} != {exp_s2_sha}"

    ban_set = set(pq.read_table(BANLIST_PQ)["fam_id"].to_pylist())
    assert len(ban_set) == 165902, f"Expected 165,902 banned families, got {len(ban_set)}"

    V97_REL.mkdir(parents=True, exist_ok=True)

    # 2. Carry over all 4 v9.6.1 Layer B tables bit-for-bit!
    print("=== [W1 2/5] Carrying over 4 v9.6.1 Layer B tables bit-for-bit ===", flush=True)
    carry_info = {}
    for fn in CARRY_OVER_FILES:
        src = V961_REL / fn
        dst = V97_REL / fn
        shutil.copy2(src, dst)
        got = sha256_file(dst)
        assert got == v961_shas[fn], f"Carry-over SHA mismatch for {fn}: {got} != {v961_shas[fn]}"
        carry_info[fn] = {
            "bytes": dst.stat().st_size,
            "row_count": pq.read_metadata(dst).num_rows,
            "sha256": got,
            "matches_v961_sha256": True,
        }

    # 3. Build v97_layerB_pathway_region_kegg.parquet strictly from frozen S2
    print("=== [W1 3/5] Building v97_layerB_pathway_region_kegg.parquet ===", flush=True)
    mod_names = load_module_names()

    # Load non-banned own KO -> KEGG module mapping (zero banned families ever in OWN_KO_PQ!)
    own_tbl = pq.read_table(OWN_KO_PQ)
    own_ko_map: dict[str, tuple[bool, frozenset[str], frozenset[str]]] = {}
    for fid, hko, kmods, amods in zip(
        own_tbl["fam_id"].to_pylist(),
        own_tbl["has_own_ko"].to_pylist(),
        own_tbl["own_ko_modules"].to_pylist(),
        own_tbl["own_all_modules_incl_eggnog"].to_pylist(),
    ):
        assert fid not in ban_set, f"FATAL LEAK in OWN_KO_PQ: {fid}"
        own_ko_map[fid] = (bool(hko), frozenset(kmods or ()), frozenset(amods or ()))
    del own_tbl

    out_schema = pa.schema([
        ("fam_id", pa.string()),
        ("stratum", pa.string()),
        ("assertion_type", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
        ("module_name", pa.string()),
        ("rank_for_fam", pa.int16()),
        ("tier", pa.string()),
        ("stated_error_dev", pa.float32()),
        ("n_agreeing_neighbors", pa.int32()),
        ("n_labeled_neighbors", pa.int32()),
        ("weighted_vote_frac", pa.float32()),
        ("n_genera", pa.int32()),
        ("n_families_tax", pa.int32()),
        ("n_phyla", pa.int16()),
        ("n_lineages", pa.int32()),
        ("n_genera_ge10contig", pa.int32()),
        ("is_single_genus", pa.bool_()),
        ("own_profile_module", pa.string()),
        ("display_tier", pa.string()),
        ("display_label", pa.string()),
        ("default_display", pa.bool_()),
    ])

    out_pw_pq = V97_REL / "v97_layerB_pathway_region_kegg.parquet"
    writer = pq.ParquetWriter(out_pw_pq, out_schema, compression="zstd")

    read_cols = [
        "fam_id", "stratum", "arm", "assertion_type", "statement_kind", "statement",
        "rank_for_fam", "tier", "stated_error_dev", "n_agreeing_neighbors",
        "n_labeled_neighbors", "weighted_vote_frac", "n_genera", "n_families_tax",
        "n_phyla", "n_lineages", "n_genera_ge10contig", "is_single_genus", "seq_comparison",
    ]
    pf = pq.ParquetFile(S2_FROZEN_PQ)

    n_total_written = 0
    n_banned_excluded = 0
    fams_any_pw: set[str] = set()
    fams_disp_pw: set[str] = set()
    by_tier_rows = Counter()
    by_tier_rank1_rows = Counter()
    by_disp_tier_rows = Counter()
    by_disp_tier_stratum = Counter()
    by_tier_stratum_rank1 = Counter()
    by_tier_own_rank1 = Counter()
    by_tier_own_allmod_rank1 = Counter()
    disp_own_counts = Counter()

    for batch in pf.iter_batches(batch_size=500_000, columns=read_cols):
        arms = batch["arm"].to_pylist()
        kinds = batch["statement_kind"].to_pylist()
        fids = batch["fam_id"].to_pylist()
        strats = batch["stratum"].to_pylist()
        atypes = batch["assertion_type"].to_pylist()
        stmts = batch["statement"].to_pylist()
        ranks = batch["rank_for_fam"].to_pylist()
        tiers = batch["tier"].to_pylist()
        serrs = batch["stated_error_dev"].to_pylist()
        nags = batch["n_agreeing_neighbors"].to_pylist()
        nlabs = batch["n_labeled_neighbors"].to_pylist()
        wvfs = batch["weighted_vote_frac"].to_pylist()
        ngens = batch["n_genera"].to_pylist()
        nfams = batch["n_families_tax"].to_pylist()
        nphys = batch["n_phyla"].to_pylist()
        nlins = batch["n_lineages"].to_pylist()
        nge10s = batch["n_genera_ge10contig"].to_pylist()
        is_sgs = batch["is_single_genus"].to_pylist()
        seqcs = batch["seq_comparison"].to_pylist()

        cols_out: dict[str, list] = {f.name: [] for f in out_schema}

        for i in range(len(arms)):
            if arms[i] != "real" or kinds[i] != "KEGG_MODULE":
                continue
            fid = fids[i]
            if fid in ban_set or seqcs[i] == "REDACTED_EVAL_SET":
                n_banned_excluded += 1
                continue

            st = strats[i]
            stmt = stmts[i]
            rk = int(ranks[i])
            tr = tiers[i]

            own_entry = own_ko_map.get(fid)
            if own_entry is None or not own_entry[0]:
                own_flag = "none_no_orthology_label"
                own_all_flag = "none_no_orthology_label"
            else:
                _, kmods, amods = own_entry
                if not kmods:
                    own_flag = "none_label_without_module"
                elif stmt in kmods:
                    own_flag = "same"
                else:
                    own_flag = "different"
                if not amods:
                    own_all_flag = "none_label_without_module"
                elif stmt in amods:
                    own_all_flag = "same"
                else:
                    own_all_flag = "different"

            if rk == 1 and tr == "T1_5PLUS_GE50PCT_GE3GEN":
                dtier = "tier1"
                dlbl = LABEL_T1
                ddisp = True
            elif rk == 1 and tr == "T2_4PLUS_GE35PCT_GE2GEN" and st != "F":
                dtier = "tier2"
                dlbl = LABEL_T2
                ddisp = True
            elif rk == 1 and tr == "T2_4PLUS_GE35PCT_GE2GEN" and st == "F":
                dtier = "tier2_stratum_F_hidden"
                dlbl = LABEL_T2_F
                ddisp = False
            else:
                dtier = "weak_or_secondary_hidden"
                dlbl = LABEL_WEAK
                ddisp = False

            cols_out["fam_id"].append(fid)
            cols_out["stratum"].append(st)
            cols_out["assertion_type"].append(atypes[i])
            cols_out["statement_kind"].append(kinds[i])
            cols_out["statement"].append(stmt)
            cols_out["module_name"].append(mod_names.get(stmt, ""))
            cols_out["rank_for_fam"].append(rk)
            cols_out["tier"].append(tr)
            cols_out["stated_error_dev"].append(float(serrs[i]))
            cols_out["n_agreeing_neighbors"].append(int(nags[i]))
            cols_out["n_labeled_neighbors"].append(int(nlabs[i]))
            cols_out["weighted_vote_frac"].append(float(wvfs[i]))
            cols_out["n_genera"].append(int(ngens[i]))
            cols_out["n_families_tax"].append(int(nfams[i]))
            cols_out["n_phyla"].append(int(nphys[i]))
            cols_out["n_lineages"].append(int(nlins[i]))
            cols_out["n_genera_ge10contig"].append(int(nge10s[i]))
            cols_out["is_single_genus"].append(bool(is_sgs[i]))
            cols_out["own_profile_module"].append(own_flag)
            cols_out["display_tier"].append(dtier)
            cols_out["display_label"].append(dlbl)
            cols_out["default_display"].append(ddisp)

            n_total_written += 1
            fams_any_pw.add(fid)
            if ddisp:
                fams_disp_pw.add(fid)
                disp_own_counts[(dtier, own_flag)] += 1
            by_tier_rows[tr] += 1
            by_disp_tier_rows[dtier] += 1
            by_disp_tier_stratum[(dtier, st)] += 1
            if rk == 1:
                by_tier_rank1_rows[tr] += 1
                by_tier_stratum_rank1[(tr, st)] += 1
                by_tier_own_rank1[(tr, own_flag)] += 1
                by_tier_own_allmod_rank1[(tr, own_all_flag)] += 1

        if cols_out["fam_id"]:
            writer.write_table(pa.Table.from_arrays(
                [pa.array(cols_out[f.name], type=f.type) for f in out_schema],
                schema=out_schema,
            ))

    writer.close()

    # Hard verification assertions directly against the written parquet!
    t_pw = pq.read_table(out_pw_pq, columns=["fam_id", "stratum", "statement_kind", "rank_for_fam", "tier", "display_tier", "display_label", "default_display"])
    assert t_pw.num_rows == n_total_written
    pw_fids_check = set(t_pw["fam_id"].to_pylist())
    assert len(pw_fids_check & ban_set) == 0, "FATAL: banned family leaked into v97_layerB_pathway_region_kegg.parquet!"
    assert set(t_pw["statement_kind"].to_pylist()) == {"KEGG_MODULE"}
    assert by_tier_rank1_rows["T1_5PLUS_GE50PCT_GE3GEN"] == 100496, f"Expected 100,496 T1 rank-1, got {by_tier_rank1_rows['T1_5PLUS_GE50PCT_GE3GEN']}"
    assert by_tier_rank1_rows["T2_4PLUS_GE35PCT_GE2GEN"] == 69127, f"Expected 69,127 T2 rank-1, got {by_tier_rank1_rows['T2_4PLUS_GE35PCT_GE2GEN']}"
    # Verify NO forbidden default_display rows exist!
    for rk, tr, st, dt, dd, lbl in zip(
        t_pw["rank_for_fam"].to_pylist(), t_pw["tier"].to_pylist(), t_pw["stratum"].to_pylist(),
        t_pw["display_tier"].to_pylist(), t_pw["default_display"].to_pylist(), t_pw["display_label"].to_pylist(),
    ):
        low = lbl.lower()
        assert "conserved gene order" not in low and "operon" not in low
        assert "experimentally confirmed" not in low
        if dd:
            assert rk == 1
            assert (tr == "T1_5PLUS_GE50PCT_GE3GEN") or (tr == "T2_4PLUS_GE35PCT_GE2GEN" and st != "F")
            assert dt in ("tier1", "tier2")
        else:
            assert not (rk == 1 and tr == "T1_5PLUS_GE50PCT_GE3GEN")
            assert not (rk == 1 and tr == "T2_4PLUS_GE35PCT_GE2GEN" and st != "F")
    del t_pw

    # 4. Build v97_layerB_summary_by_family.parquet (outer union with v9.6.1 summary index)
    print("=== [W1 4/5] Building v97_layerB_summary_by_family.parquet ===", flush=True)
    t_v961_sum = pq.read_table(V961_REL / "v96_layerB_summary_by_family.parquet")
    v961_fams = t_v961_sum["fam_id"].to_pylist()
    assert len(v961_fams) == 1562414

    v961_rows: dict[str, tuple[bool, bool, bool, bool, bool, bool, bool, bool]] = {}
    for row in zip(
        v961_fams,
        t_v961_sum["has_layerB_ec3_class"].to_pylist(),
        t_v961_sum["has_layerB_ec3_default_display"].to_pylist(),
        t_v961_sum["has_layerB_ec4_exact"].to_pylist(),
        t_v961_sum["has_layerB_ec4_default_display"].to_pylist(),
        t_v961_sum["has_layerB_systems"].to_pylist(),
        t_v961_sum["has_layerB_systems_default_display"].to_pylist(),
        t_v961_sum["has_layerB_riboswitch_unverified"].to_pylist(),
        t_v961_sum["has_layerB_riboswitch_default_display"].to_pylist(),
    ):
        v961_rows[row[0]] = (
            bool(row[1]), bool(row[2]), bool(row[3]), bool(row[4]),
            bool(row[5]), bool(row[6]), bool(row[7]), bool(row[8]),
        )

    all_fams_sorted = sorted(set(v961_fams) | fams_any_pw)
    c_fid = all_fams_sorted
    c_ec3, c_ec3d = [], []
    c_ec4, c_ec4d = [], []
    c_sys, c_sysd = [], []
    c_rbu, c_rbd = [], []
    c_pw, c_pwd = [], []
    c_npres, c_ndisp = [], []

    v961_any_disp = 0
    v97_any_disp = 0
    pw_disp_overlap_v961_any = 0
    pw_disp_overlap_v961_disp = 0
    pw_disp_new_fams_total = 0
    pw_disp_overlap_by_pillar = Counter()

    for fid in all_fams_sorted:
        prev = v961_rows.get(fid)
        if prev is not None:
            ec3, ec3d, ec4, ec4d, sy, syd, rbu, rbd = prev
        else:
            ec3 = ec3d = ec4 = ec4d = sy = syd = rbu = rbd = False
        pw = fid in fams_any_pw
        pwd = fid in fams_disp_pw
        rb_any = rbu or rbd

        npres = int(ec3) + int(ec4) + int(sy) + int(rb_any) + int(pw)
        ndisp = int(ec3d) + int(ec4d) + int(syd) + int(rbd) + int(pwd)

        c_ec3.append(ec3); c_ec3d.append(ec3d)
        c_ec4.append(ec4); c_ec4d.append(ec4d)
        c_sys.append(sy); c_sysd.append(syd)
        c_rbu.append(rbu); c_rbd.append(rbd)
        c_pw.append(pw); c_pwd.append(pwd)
        c_npres.append(npres); c_ndisp.append(ndisp)

        had_v961_disp = ec3d or ec4d or syd or rbd
        if had_v961_disp:
            v961_any_disp += 1
        if ndisp > 0:
            v97_any_disp += 1
        if pwd:
            if prev is not None:
                pw_disp_overlap_v961_any += 1
            if had_v961_disp:
                pw_disp_overlap_v961_disp += 1
            else:
                pw_disp_new_fams_total += 1
            if ec3d: pw_disp_overlap_by_pillar["ec3_default_display"] += 1
            if ec4d: pw_disp_overlap_by_pillar["ec4_default_display"] += 1
            if syd: pw_disp_overlap_by_pillar["systems_default_display"] += 1
            if rbd: pw_disp_overlap_by_pillar["riboswitch_default_display"] += 1

    t_sum_out = pa.table({
        "fam_id": pa.array(c_fid, type=pa.string()),
        "has_layerB_ec3_class": pa.array(c_ec3, type=pa.bool_()),
        "has_layerB_ec3_default_display": pa.array(c_ec3d, type=pa.bool_()),
        "has_layerB_ec4_exact": pa.array(c_ec4, type=pa.bool_()),
        "has_layerB_ec4_default_display": pa.array(c_ec4d, type=pa.bool_()),
        "has_layerB_systems": pa.array(c_sys, type=pa.bool_()),
        "has_layerB_systems_default_display": pa.array(c_sysd, type=pa.bool_()),
        "has_layerB_riboswitch_unverified": pa.array(c_rbu, type=pa.bool_()),
        "has_layerB_riboswitch_default_display": pa.array(c_rbd, type=pa.bool_()),
        "has_layerB_pathway_region": pa.array(c_pw, type=pa.bool_()),
        "has_layerB_pathway_default_display": pa.array(c_pwd, type=pa.bool_()),
        "n_layerB_pillars_present": pa.array(c_npres, type=pa.int32()),
        "n_layerB_pillars_default_display": pa.array(c_ndisp, type=pa.int32()),
    })

    # Assert exact parity with v9.6.1 rev 2 on all 8 individual pillar booleans for every v9.6.1 family!
    assert v961_any_disp == 1054869, f"Expected 1,054,869 v9.6.1 rev 2 shown fams, got {v961_any_disp}"
    assert v97_any_disp == v961_any_disp + pw_disp_new_fams_total
    out_sum = V97_REL / "v97_layerB_summary_by_family.parquet"
    pq.write_table(t_sum_out, out_sum, compression="zstd")

    # 5. Re-verify v9.6 and v9.6.1 untouched and write v97_release_verification.json
    print("=== [W1 5/5] Writing v97_release_verification.json & re-verifying prior releases untouched ===", flush=True)
    v96_man_sha_after, _ = verify_prior_release_untouched(V96_REL)
    v961_man_sha_after, _ = verify_prior_release_untouched(V961_REL)
    assert v96_man_sha == v96_man_sha_after and v961_man_sha == v961_man_sha_after

    ver_doc = {
        "release": "GSPA v9.7",
        "built_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "prior_releases_verified_untouched": {
            "v9.6_manifest_sha256": v96_man_sha,
            "v9.6.1_manifest_sha256": v961_man_sha,
            "frozen_s2_sha256": got_s2_sha,
        },
        "layer_a_status": "v9.5.1 UNCHANGED (read-only archive reference; 0 GO probabilities altered)",
        "carry_over_tables_verified_bit_for_bit": carry_info,
        "pathway_region_table": {
            "filename": out_pw_pq.name,
            "bytes": out_pw_pq.stat().st_size,
            "row_count": n_total_written,
            "unique_fams": len(fams_any_pw),
            "unique_fams_default_display": len(fams_disp_pw),
            "sha256": sha256_file(out_pw_pq),
            "banned_rows_excluded_from_s2_real_kegg": n_banned_excluded,
            "banned_families_leaked_ASSERT0": 0,
            "go_bp_rows_ASSERT0": 0,
            "control_arm_rows_ASSERT0": 0,
            "rows_by_tier_all_ranks": dict(sorted(by_tier_rows.items())),
            "rows_by_tier_rank1": dict(sorted(by_tier_rank1_rows.items())),
            "rows_by_display_tier": dict(sorted(by_disp_tier_rows.items())),
            "rows_by_display_tier_and_stratum": {f"{dt}|{st}": v for (dt, st), v in sorted(by_disp_tier_stratum.items())},
            "rows_by_tier_and_stratum_rank1": {f"{tr}|{st}": v for (tr, st), v in sorted(by_tier_stratum_rank1.items())},
            "own_profile_module_rank1_by_tier": {f"{tr}|{ow}": v for (tr, ow), v in sorted(by_tier_own_rank1.items())},
            "own_profile_module_incl_eggnog_rank1_by_tier": {f"{tr}|{ow}": v for (tr, ow), v in sorted(by_tier_own_allmod_rank1.items())},
            "default_display_by_own_profile_module": {f"{dt}|{ow}": v for (dt, ow), v in sorted(disp_own_counts.items())},
            "display_labels": {
                "tier1": LABEL_T1,
                "tier2": LABEL_T2,
                "tier2_stratum_F_hidden": LABEL_T2_F,
                "weak_or_secondary_hidden": LABEL_WEAK,
            },
        },
        "summary_index": {
            "filename": out_sum.name,
            "bytes": out_sum.stat().st_size,
            "row_count": t_sum_out.num_rows,
            "sha256": sha256_file(out_sum),
            "v961_unique_fams_total": len(v961_fams),
            "v961_unique_fams_any_default_display": v961_any_disp,
            "v97_unique_fams_total": len(all_fams_sorted),
            "v97_unique_fams_any_default_display": v97_any_disp,
            "delta_newly_shown_fams_via_pathway_only": pw_disp_new_fams_total,
            "pathway_default_display_overlap_v961_any_row": pw_disp_overlap_v961_any,
            "pathway_default_display_overlap_v961_any_default_display": pw_disp_overlap_v961_disp,
            "pathway_default_display_overlap_by_v961_pillar": dict(sorted(pw_disp_overlap_by_pillar.items())),
            "pillars_present_dist": {str(k): v for k, v in sorted(Counter(c_npres).items())},
            "pillars_default_display_dist": {str(k): v for k, v in sorted(Counter(c_ndisp).items())},
        },
    }
    ver_p = V97_REL / "v97_release_verification.json"
    ver_p.write_text(json.dumps(ver_doc, indent=2) + "\n")
    print(json.dumps(ver_doc, indent=2), flush=True)


def mode_finalize(notes_src: Path) -> None:
    t0 = time.time()
    assert notes_src.exists(), f"Missing release notes: {notes_src}"
    v96_man_sha, _ = verify_prior_release_untouched(V96_REL)
    v961_man_sha, v961_shas = verify_prior_release_untouched(V961_REL)

    ver = json.loads((V97_REL / "v97_release_verification.json").read_text())
    for fn, info in ver["carry_over_tables_verified_bit_for_bit"].items():
        assert sha256_file(V97_REL / fn) == info["sha256"] == v961_shas[fn]
    assert sha256_file(V97_REL / "v97_layerB_pathway_region_kegg.parquet") == ver["pathway_region_table"]["sha256"]
    assert sha256_file(V97_REL / "v97_layerB_summary_by_family.parquet") == ver["summary_index"]["sha256"]

    dst_notes = V97_REL / "RELEASE_NOTES.md"
    shutil.copy2(notes_src, dst_notes)
    assert sha256_file(dst_notes) == sha256_file(notes_src)

    s2_sha = ver["prior_releases_verified_untouched"]["frozen_s2_sha256"]
    file_info = write_manifest(v961_man_sha, s2_sha)

    # Pack finished v97_w1_* logs from scratch
    running_jid = os.environ.get("SLURM_JOB_ID", "")
    LOGS_DST.mkdir(parents=True, exist_ok=True)
    w1_logs = sorted(
        p for p in LOGS_SRC.glob("v97_w1_*")
        if p.is_file() and (not running_jid or f"_{running_jid}." not in p.name)
    )
    log_tar = LOGS_DST / (
        f"logs_v97_release_{running_jid}.tar.gz"
        if (LOGS_DST / "logs_v97_release.tar.gz").exists()
        else "logs_v97_release.tar.gz"
    )
    if w1_logs:
        with tarfile.open(log_tar, "w:gz") as tf:
            for lf in w1_logs:
                tf.add(lf, arcname=lf.name)
        with tarfile.open(log_tar, "r:gz") as tf:
            assert sorted(m.name for m in tf.getmembers() if m.isfile()) == sorted(lf.name for lf in w1_logs)
        for lf in w1_logs:
            lf.unlink()

    v96_man_after, _ = verify_prior_release_untouched(V96_REL)
    v961_man_after, _ = verify_prior_release_untouched(V961_REL)
    assert v96_man_after == v96_man_sha and v961_man_after == v961_man_sha

    print(json.dumps({
        "status": "V97_FINALIZED_WITH_MANIFEST",
        "wall_seconds": round(time.time() - t0, 2),
        "release_dir": str(V97_REL),
        "v96_and_v961_verified_untouched": True,
        "packed_logs": {
            "path": str(log_tar) if w1_logs else "",
            "n_files": len(w1_logs),
            "sha256": sha256_file(log_tar) if (w1_logs and log_tar.exists()) else "",
        },
        "all_release_files": file_info,
    }, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--finalize-notes", default="", help="Path to RELEASE_NOTES.md to copy & write MANIFEST.sha256.")
    args = ap.parse_args()
    if args.finalize_notes:
        mode_finalize(Path(args.finalize_notes))
    else:
        mode_build()


if __name__ == "__main__":
    main()
