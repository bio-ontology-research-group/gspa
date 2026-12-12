#!/usr/bin/env python3
"""GSPA v9.8 Release Builder (Stream W1b) — Add Blind-Validated Second-Pass KEGG-Module Pathway Calls.

Runs strictly on Shaheen dtn (rw /project mount; reads temporary non-banned
fam_own_ko_modules_nonbanned.parquet rebuilt by frozen p_sh01 and removes
the temporary scratch shared/ directory cleanly upon build success).

Leaves ALL prior frozen releases and frozen streams 100% UNTOUCHED
(verified by SHA-256 before and after every run):
  - GSPA v9.6   (/project/k10018/gspa-v3/gspa-v9.6/release/)
  - GSPA v9.6.1 (/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/)
  - GSPA v9.7   (/project/k10018/gspa-v3/gspa-v9.7/release/)
  - Frozen W3   (/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder/)

Pre-registered plan (Rev 3 — release candidate status & on-file authorization):
  /mnt/data2/leechuck/tmp/gspa-v96-coord/plans/paper_w1b.md
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import tarfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
V96_REL = PROJ_V96 / "release"
V961_REL = PROJ_V96 / "release_v9.6.1"
V97_REL = Path("/project/k10018/gspa-v3/gspa-v9.7/release")
V98_REL = Path("/project/k10018/gspa-v3/gspa-v9.8/release")
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")

P3_FROZEN_DIR = Path("/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder")
P3_FROZEN_PQ = P3_FROZEN_DIR / "p3_pass2_full_predictions.parquet"
P3_FROZEN_JSON = P3_FROZEN_DIR / "FROZEN.json"

CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
BANLIST_PQ = CTX_REFS / "banlist_all_165902.parquet"
ANTIFAM_PQ = CTX_REFS / "antifam_all.parquet"

PAPER_SHARED_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
OWN_KO_PQ = PAPER_SHARED_DIR / "fam_own_ko_modules_nonbanned.parquet"
EXPECTED_OWN_KO_SHA = "65aaae53bc30e7518a88d6982f991c73df203f83d2d683d955fb02481d598d31"
KEGG_LIST_MODULE = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs/kegg_list_module.tsv")

LOGS_SRC = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs")
LOGS_DST = Path("/project/k10018/gspa-v3/gspa-v9.8/logs")

CARRY_OVER_FILES = [
    "v96_layerB_chemistry_class_ec3.parquet",
    "v96_layerB_exact_ec4_fold_only.parquet",
    "v96_layerB_systems_operon.parquet",
    "v96_layerB_riboswitch_207k.parquet",
    "v97_layerB_pathway_region_kegg.parquet",
]

V97_INDEX_COLS = [
    "fam_id",
    "has_layerB_ec3_class",
    "has_layerB_ec3_default_display",
    "has_layerB_ec4_exact",
    "has_layerB_ec4_default_display",
    "has_layerB_systems",
    "has_layerB_systems_default_display",
    "has_layerB_riboswitch_unverified",
    "has_layerB_riboswitch_default_display",
    "has_layerB_pathway_region",
    "has_layerB_pathway_default_display",
    "n_layerB_pillars_present",
    "n_layerB_pillars_default_display",
]

# Exact display labels per plans/paper_w1b.md (distinct second-pass class; never merged with pass 1)
LABEL_P2_NEW_T1 = (
    "pathway from genomic region / neighbourhood (second pass, new tier 1); "
    "344 of 389 hidden families right in blind test "
    "(agreement with curated annotation, not experimental confirmation)"
)
LABEL_P2_UP_T2_T1 = (
    "pathway from genomic region / neighbourhood (second pass, upgraded tier 2 to tier 1); "
    "101 of 118 hidden families right in blind test "
    "(agreement with curated annotation, not experimental confirmation)"
)
LABEL_P2_NEW_T2 = (
    "pathway from genomic region / neighbourhood (second pass, new tier 2; "
    "hidden by default: blind test 266 of 330 right, "
    "stated error in stratum P contradicted by blind result)"
)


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


def verify_frozen_p3_untouched() -> str:
    p3_meta = json.loads(P3_FROZEN_JSON.read_text())
    exp_sha = p3_meta["files"]["p3_pass2_full_predictions.parquet"]["sha256"]
    got_sha = sha256_file(P3_FROZEN_PQ)
    assert got_sha == exp_sha, f"Frozen P3 SHA mismatch: {got_sha} != {exp_sha}"
    return got_sha


def load_module_names() -> dict[str, str]:
    names: dict[str, str] = {}
    with open(KEGG_LIST_MODULE) as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                md = ps[0].replace("md:", "").strip()
                names[md] = ps[1].strip()
    return names


def write_manifest(v97_man_sha: str, p3_pq_sha: str) -> dict:
    rel_files = sorted(
        p for p in V98_REL.iterdir()
        if p.is_file() and p.name != "MANIFEST.sha256"
    )
    lines = [
        "# GSPA v9.8 Release Candidate Checksum Manifest (SHA-256)\n",
        "# Status: RELEASE CANDIDATE ONLY (GSPA v9.7 remains the approved release; public release is Robert's open decision)\n",
        f"# Generated (UTC): {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n",
        "# Layer B Release Candidate Files under /project/k10018/gspa-v3/gspa-v9.8/release/\n",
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
    lines.append("# Prior Frozen Release Reference: GSPA v9.7 (/project/k10018/gspa-v3/gspa-v9.7/release/MANIFEST.sha256)\n")
    lines.append(f"# V97_RELEASE_REF {v97_man_sha}  ({V97_REL / 'MANIFEST.sha256'})\n")
    lines.append("# Frozen Stream W3 (p3_ladder) Source Reference:\n")
    lines.append(f"# FROZEN_P3_REF {p3_pq_sha}  ({P3_FROZEN_PQ})\n")
    lines.append("# Layer A (Unchanged v9.5.1) & Archived Older Releases (Read-Only Tar Sidecars)\n")
    for sp in sorted(ARCHIVE_DIR.glob("*.tar.sha256")):
        rec = sp.read_text().strip()
        if rec:
            lines.append(f"# ARCHIVE_REF {rec}  ({sp.parent / sp.name[:-7]})\n")

    man_p = V98_REL / "MANIFEST.sha256"
    man_p.write_text("".join(lines))
    man_sha = sha256_file(man_p)

    # Self-verify every hash line in MANIFEST.sha256!
    for ln in man_p.read_text().splitlines():
        if not ln or ln.startswith("#"):
            continue
        rec_sha, fname = ln.split("  ", 1)
        assert sha256_file(V98_REL / fname) == rec_sha, f"Manifest self-check failed for {fname}"

    file_info["MANIFEST.sha256"] = {"bytes": man_p.stat().st_size, "sha256": man_sha, "row_count": None}
    return file_info


def mode_build(keep_shared: bool = False) -> None:
    t0 = time.time()
    assert not (V98_REL / "MANIFEST.sha256").exists(), f"Refusing to overwrite finalized release: {V98_REL / 'MANIFEST.sha256'}"

    print("=== [W1b 1/6] Verifying frozen v9.6, v9.6.1, v9.7, & P3 inputs bit-for-bit ===", flush=True)
    v96_man_sha, _ = verify_prior_release_untouched(V96_REL)
    v961_man_sha, _ = verify_prior_release_untouched(V961_REL)
    v97_man_sha, v97_shas = verify_prior_release_untouched(V97_REL)
    p3_pq_sha = verify_frozen_p3_untouched()

    ban_set = set(pq.read_table(BANLIST_PQ)["fam_id"].to_pylist())
    assert len(ban_set) == 165902, f"Expected 165,902 banned families, got {len(ban_set)}"
    antifam_set = set(pq.read_table(ANTIFAM_PQ)["fam_id"].to_pylist())

    # Verify rebuilt non-banned own KO table matches frozen v9.7 SHA-256 bit-for-bit!
    assert OWN_KO_PQ.exists(), f"Missing rebuilt OWN_KO_PQ: {OWN_KO_PQ}"
    got_own_sha = sha256_file(OWN_KO_PQ)
    assert got_own_sha == EXPECTED_OWN_KO_SHA, (
        f"Rebuilt OWN_KO_PQ SHA mismatch: {got_own_sha} != {EXPECTED_OWN_KO_SHA}"
    )

    V98_REL.mkdir(parents=True, exist_ok=True)

    # 2. Carry over all 5 v9.7 Layer B data tables bit-for-bit identical!
    print("=== [W1b 2/6] Carrying over all 5 v9.7 Layer B data tables bit-for-bit ===", flush=True)
    carry_info = {}
    for fn in CARRY_OVER_FILES:
        src = V97_REL / fn
        dst = V98_REL / fn
        shutil.copy2(src, dst)
        got = sha256_file(dst)
        assert got == v97_shas[fn], f"Carry-over SHA mismatch for {fn}: {got} != {v97_shas[fn]}"
        carry_info[fn] = {
            "bytes": dst.stat().st_size,
            "row_count": pq.read_metadata(dst).num_rows,
            "sha256": got,
            "matches_v97_sha256": True,
        }

    # 3. Load read-only v9.7 rank-1 pathway lookup (for Required Change 2 columns:
    #    pass1_statement, pass1_module_relation, pass1_default_display)
    print("=== [W1b 3/6] Building v98_layerB_pathway_region_kegg_pass2.parquet (28 cols) ===", flush=True)
    t_v97_pw_r1 = pq.read_table(
        V98_REL / "v97_layerB_pathway_region_kegg.parquet",
        columns=["fam_id", "rank_for_fam", "statement", "display_tier", "default_display"],
        filters=[("rank_for_fam", "==", 1)],
    )
    v97_r1_map: dict[str, tuple[str, str, bool]] = {
        fid: (stmt, dt, bool(dd))
        for fid, stmt, dt, dd in zip(
            t_v97_pw_r1["fam_id"].to_pylist(),
            t_v97_pw_r1["statement"].to_pylist(),
            t_v97_pw_r1["display_tier"].to_pylist(),
            t_v97_pw_r1["default_display"].to_pylist(),
        )
    }
    del t_v97_pw_r1

    mod_names = load_module_names()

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
        ("pass2_tier", pa.string()),
        ("pass1_tier", pa.string()),
        ("pass1_statement", pa.string()),
        ("pass1_module_relation", pa.string()),
        ("pass1_default_display", pa.bool_()),
        ("pass2_transition", pa.string()),
        ("pass2_class", pa.string()),
        ("stated_error_dev", pa.float32()),
        ("n_agreeing_neighbors", pa.int32()),
        ("n_pass1_t1_supporting_neighbors", pa.int32()),
        ("n_curated_supporting_neighbors", pa.int32()),
        ("n_labeled_neighbors", pa.int32()),
        ("weighted_vote_frac", pa.float32()),
        ("n_genera", pa.int32()),
        ("n_families_tax", pa.int32()),
        ("n_phyla", pa.int16()),
        ("n_lineages", pa.int32()),
        ("n_genera_ge10contig", pa.int32()),
        ("own_profile_module", pa.string()),
        ("display_label", pa.string()),
        ("default_display", pa.bool_()),
    ])

    out_p2_pq = V98_REL / "v98_layerB_pathway_region_kegg_pass2.parquet"
    writer = pq.ParquetWriter(out_p2_pq, out_schema, compression="zstd")

    read_cols = [
        "fam_id", "stratum", "arm", "assertion_type", "statement_kind", "statement",
        "rank_for_fam", "pass2_tier", "pass1_tier", "pass2_transition", "stated_error_dev",
        "n_agreeing_neighbors", "n_pass1_t1_supporting_neighbors", "n_labeled_neighbors",
        "weighted_vote_frac", "n_genera", "n_families_tax", "n_phyla", "n_lineages",
        "n_genera_ge10contig", "supporting_neighbor_fams",
    ]
    pf = pq.ParquetFile(P3_FROZEN_PQ)

    n_total_written = 0
    n_banned_excluded = 0
    n_banned_sup_neighbors = 0
    fams_p2_any: set[str] = set()
    fams_p2_new_t1: set[str] = set()
    fams_p2_up_t2_t1: set[str] = set()
    fams_p2_new_t2: set[str] = set()
    fams_p2_disp: set[str] = set()

    by_class = Counter()
    by_class_stratum = Counter()
    by_class_own = Counter()
    by_class_own_all = Counter()
    by_class_curated_bin = Counter()
    by_class_empty_modname = Counter()
    by_class_p1_overlap = Counter()
    by_class_stratum_p1_overlap = Counter()
    mods_by_class: dict[str, set[str]] = defaultdict(set)
    mods_all: set[str] = set()
    stated_err_vals: dict[tuple[str, str], set[float]] = defaultdict(set)

    for batch in pf.iter_batches(batch_size=500_000, columns=read_cols):
        arms = batch["arm"].to_pylist()
        kinds = batch["statement_kind"].to_pylist()
        ranks = batch["rank_for_fam"].to_pylist()
        trans = batch["pass2_transition"].to_pylist()
        fids = batch["fam_id"].to_pylist()
        strats = batch["stratum"].to_pylist()
        atypes = batch["assertion_type"].to_pylist()
        stmts = batch["statement"].to_pylist()
        p2tiers = batch["pass2_tier"].to_pylist()
        p1tiers = batch["pass1_tier"].to_pylist()
        serrs = batch["stated_error_dev"].to_pylist()
        nags = batch["n_agreeing_neighbors"].to_pylist()
        np1s = batch["n_pass1_t1_supporting_neighbors"].to_pylist()
        nlabs = batch["n_labeled_neighbors"].to_pylist()
        wvfs = batch["weighted_vote_frac"].to_pylist()
        ngens = batch["n_genera"].to_pylist()
        nfams = batch["n_families_tax"].to_pylist()
        nphys = batch["n_phyla"].to_pylist()
        nlins = batch["n_lineages"].to_pylist()
        nge10s = batch["n_genera_ge10contig"].to_pylist()
        sup_fams = batch["supporting_neighbor_fams"].to_pylist()

        cols_out: dict[str, list] = {f.name: [] for f in out_schema}

        for i in range(len(arms)):
            if arms[i] != "real" or kinds[i] != "KEGG_MODULE" or int(ranks[i]) != 1:
                continue
            tr_code = trans[i]
            if tr_code not in ("pass2_only_new_to_T1T2", "upgraded_T2_to_T1"):
                continue

            fid = fids[i]
            if fid in ban_set:
                n_banned_excluded += 1
                continue

            # Defense-in-depth check on supporting_neighbor_fams
            for sf in (sup_fams[i] or ()):
                if sf in ban_set:
                    n_banned_sup_neighbors += 1

            p2t = p2tiers[i]
            if tr_code == "pass2_only_new_to_T1T2" and p2t == "T1_5PLUS_GE50PCT_GE3GEN":
                p2_cls = "pass2_new_tier1"
                dlbl = LABEL_P2_NEW_T1
                ddisp = True
                fams_p2_new_t1.add(fid)
            elif tr_code == "upgraded_T2_to_T1" and p2t == "T1_5PLUS_GE50PCT_GE3GEN":
                p2_cls = "pass2_upgraded_tier2_to_tier1"
                dlbl = LABEL_P2_UP_T2_T1
                ddisp = True
                fams_p2_up_t2_t1.add(fid)
            elif tr_code == "pass2_only_new_to_T1T2" and p2t == "T2_4PLUS_GE35PCT_GE2GEN":
                p2_cls = "pass2_new_tier2"
                dlbl = LABEL_P2_NEW_T2
                ddisp = False
                fams_p2_new_t2.add(fid)
            else:
                raise AssertionError(f"Unexpected (pass2_transition, pass2_tier)=({tr_code}, {p2t}) for {fid}")

            nag = int(nags[i])
            np1 = int(np1s[i])
            ncur = nag - np1
            assert np1 >= 0 and ncur >= 0, f"Invalid neighbor counts for {fid}: nag={nag}, np1={np1}"

            stmt = stmts[i]
            mname = mod_names.get(stmt, "")
            st = strats[i]
            serr_val = float(serrs[i])  # Exact frozen float32 value; ZERO refitting!

            # Required Change 2: exact first-pass overlap columns from v9.7 rank-1 table!
            v97_entry = v97_r1_map.get(fid)
            if v97_entry is None:
                p1_stmt = None
                p1_rel = "none"
                p1_dd = False
                p1_dt = "absent"
            else:
                p1_stmt, p1_dt, p1_dd = v97_entry
                p1_rel = "same" if stmt == p1_stmt else "different"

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

            cols_out["fam_id"].append(fid)
            cols_out["stratum"].append(st)
            cols_out["assertion_type"].append(atypes[i])
            cols_out["statement_kind"].append(kinds[i])
            cols_out["statement"].append(stmt)
            cols_out["module_name"].append(mname)
            cols_out["rank_for_fam"].append(1)
            cols_out["pass2_tier"].append(p2t)
            cols_out["pass1_tier"].append(p1tiers[i])
            cols_out["pass1_statement"].append(p1_stmt)
            cols_out["pass1_module_relation"].append(p1_rel)
            cols_out["pass1_default_display"].append(p1_dd)
            cols_out["pass2_transition"].append(tr_code)
            cols_out["pass2_class"].append(p2_cls)
            cols_out["stated_error_dev"].append(serr_val)
            cols_out["n_agreeing_neighbors"].append(nag)
            cols_out["n_pass1_t1_supporting_neighbors"].append(np1)
            cols_out["n_curated_supporting_neighbors"].append(ncur)
            cols_out["n_labeled_neighbors"].append(int(nlabs[i]))
            cols_out["weighted_vote_frac"].append(float(wvfs[i]))
            cols_out["n_genera"].append(int(ngens[i]))
            cols_out["n_families_tax"].append(int(nfams[i]))
            cols_out["n_phyla"].append(int(nphys[i]))
            cols_out["n_lineages"].append(int(nlins[i]))
            cols_out["n_genera_ge10contig"].append(int(nge10s[i]))
            cols_out["own_profile_module"].append(own_flag)
            cols_out["display_label"].append(dlbl)
            cols_out["default_display"].append(ddisp)

            n_total_written += 1
            fams_p2_any.add(fid)
            if ddisp:
                fams_p2_disp.add(fid)
            by_class[p2_cls] += 1
            by_class_stratum[(p2_cls, st)] += 1
            by_class_own[(p2_cls, own_flag)] += 1
            by_class_own_all[(p2_cls, own_all_flag)] += 1
            by_class_curated_bin[(p2_cls, "0_curated" if ncur == 0 else "ge1_curated")] += 1
            by_class_p1_overlap[(p2_cls, f"p1_shown={p1_dd}|p1_rel={p1_rel}|p1_dt={p1_dt}")] += 1
            by_class_stratum_p1_overlap[(p2_cls, st, f"p1_shown={p1_dd}|p1_rel={p1_rel}")] += 1
            if not mname:
                by_class_empty_modname[p2_cls] += 1
            mods_by_class[p2_cls].add(stmt)
            mods_all.add(stmt)
            stated_err_vals[(p2_cls, st)].add(round(serr_val, 4))

        if cols_out["fam_id"]:
            writer.write_table(pa.Table.from_arrays(
                [pa.array(cols_out[f.name], type=f.type) for f in out_schema],
                schema=out_schema,
            ))

    writer.close()
    del v97_r1_map

    # Hard verification assertions directly against the written pass-2 parquet!
    print("=== [W1b 4/6] Running strict post-write verification on v98_layerB_pathway_region_kegg_pass2.parquet ===", flush=True)
    assert n_banned_sup_neighbors == 0, f"FATAL: {n_banned_sup_neighbors} banned supporting neighbors!"
    t_p2 = pq.read_table(
        out_p2_pq,
        columns=[
            "fam_id", "stratum", "statement_kind", "rank_for_fam",
            "pass2_tier", "pass1_module_relation", "pass1_default_display",
            "pass2_transition", "pass2_class", "stated_error_dev",
            "display_label", "default_display",
        ],
    )
    assert t_p2.num_rows == n_total_written
    p2_fids_list = t_p2["fam_id"].to_pylist()
    p2_fids_set = set(p2_fids_list)
    assert len(p2_fids_set) == t_p2.num_rows, f"Duplicate fam_id in pass2 table: {t_p2.num_rows} rows vs {len(p2_fids_set)} unique"
    assert len(p2_fids_set & ban_set) == 0, "FATAL: banned family leaked into v98_layerB_pathway_region_kegg_pass2.parquet!"
    assert len(p2_fids_set & antifam_set) == 0, "FATAL: AntiFam family leaked into v98_layerB_pathway_region_kegg_pass2.parquet!"
    assert set(t_p2["statement_kind"].to_pylist()) == {"KEGG_MODULE"}
    assert set(t_p2["rank_for_fam"].to_pylist()) == {1}

    # Exact pre-registered counts (plans/paper_w1b.md Rev 2 & paper-w1b verdict recount!)
    assert by_class["pass2_new_tier1"] == 168269, f"Expected 168,269 pass2_new_tier1, got {by_class['pass2_new_tier1']}"
    assert by_class["pass2_upgraded_tier2_to_tier1"] == 40670, f"Expected 40,670 pass2_upgraded_tier2_to_tier1, got {by_class['pass2_upgraded_tier2_to_tier1']}"
    assert by_class["pass2_new_tier2"] == 169115, f"Expected 169,115 pass2_new_tier2, got {by_class['pass2_new_tier2']}"
    assert n_total_written == 378054, f"Expected 378,054 total rows, got {n_total_written}"
    assert len(fams_p2_disp) == 208939, f"Expected 208,939 default_display rows, got {len(fams_p2_disp)}"
    assert len(mods_all) == 463, f"Expected 463 distinct KEGG modules, got {len(mods_all)}"

    # Exact Required Changes 2, 3, 4 assertions!
    assert by_class_stratum[("pass2_new_tier1", "E")] == 11952
    assert by_class_stratum[("pass2_upgraded_tier2_to_tier1", "E")] == 3222
    assert by_class_stratum[("pass2_upgraded_tier2_to_tier1", "F")] == 11113
    assert by_class_stratum[("pass2_new_tier2", "R")] == 2
    assert by_class_p1_overlap[("pass2_upgraded_tier2_to_tier1", "p1_shown=True|p1_rel=same|p1_dt=tier2")] == 26652
    assert by_class_p1_overlap[("pass2_upgraded_tier2_to_tier1", "p1_shown=True|p1_rel=different|p1_dt=tier2")] == 2905
    n_up_p1_shown_false = sum(
        v for (cls, tag), v in by_class_p1_overlap.items()
        if cls == "pass2_upgraded_tier2_to_tier1" and tag.startswith("p1_shown=False|")
    )
    assert n_up_p1_shown_false == 11113, f"Expected 11,113 upgraded stratum-F hidden in v9.7, got {n_up_p1_shown_false}"
    n_nt1_p1_diff = sum(
        v for (cls, tag), v in by_class_p1_overlap.items()
        if cls == "pass2_new_tier1" and "|p1_rel=different|" in tag
    )
    assert n_nt1_p1_diff == 22620, f"Expected 22,620 pass2_new_tier1 with different hidden v9.7 top module, got {n_nt1_p1_diff}"

    # Verify exact frozen stated_error_dev values (ZERO refitting on sealed!)
    expected_err = {
        ("pass2_new_tier1", "F"): 0.1363,
        ("pass2_new_tier1", "G"): 0.1907,
        ("pass2_new_tier1", "P"): 0.0892,
        ("pass2_new_tier1", "E"): 0.1424,
        ("pass2_new_tier1", "R"): 0.1424,
        ("pass2_upgraded_tier2_to_tier1", "F"): 0.1844,
        ("pass2_upgraded_tier2_to_tier1", "G"): 0.2438,
        ("pass2_upgraded_tier2_to_tier1", "P"): 0.2097,
        ("pass2_upgraded_tier2_to_tier1", "E"): 0.2070,
        ("pass2_upgraded_tier2_to_tier1", "R"): 0.2070,
        ("pass2_new_tier2", "F"): 0.2643,
        ("pass2_new_tier2", "G"): 0.3779,
        ("pass2_new_tier2", "P"): 0.1250,
        ("pass2_new_tier2", "E"): 0.2627,
        ("pass2_new_tier2", "R"): 0.2627,
    }
    for (cls, st), vals in stated_err_vals.items():
        assert len(vals) == 1, f"Non-unique stated_error_dev for {(cls, st)}: {vals}"
        got_e = next(iter(vals))
        assert got_e == expected_err[(cls, st)], f"Stated error mismatch for {(cls, st)}: {got_e} != {expected_err[(cls, st)]}"

    # Verify exact default_display rule, pass1_default_display consistency & honest label wording!
    for cls, dd, p1_dd, lbl in zip(
        t_p2["pass2_class"].to_pylist(),
        t_p2["default_display"].to_pylist(),
        t_p2["pass1_default_display"].to_pylist(),
        t_p2["display_label"].to_pylist(),
    ):
        low = lbl.lower()
        assert "conserved gene order" not in low and "operon" not in low
        assert "experimentally confirmed" not in low
        if cls == "pass2_new_tier1":
            assert dd is True and p1_dd is False
        elif cls == "pass2_upgraded_tier2_to_tier1":
            assert dd is True
        elif cls == "pass2_new_tier2":
            assert dd is False and p1_dd is False
        else:
            raise AssertionError(f"Unknown pass2_class: {cls}")
    del t_p2

    # 5. Build v98_layerB_summary_by_family.parquet (preserve ALL 13 v9.7 columns bit-for-bit + 6 new boolean flags ONLY!)
    print("=== [W1b 5/6] Building v98_layerB_summary_by_family.parquet ===", flush=True)
    t_v97_sum = pq.read_table(V97_REL / "v97_layerB_summary_by_family.parquet")
    assert t_v97_sum.column_names == V97_INDEX_COLS, f"Unexpected v9.7 index columns: {t_v97_sum.column_names}"
    v97_fams = t_v97_sum["fam_id"].to_pylist()
    assert len(v97_fams) == 2590358, f"Expected 2,590,358 v9.7 index families, got {len(v97_fams)}"
    v97_fams_set = set(v97_fams)

    v97_rows: dict[str, tuple] = {}
    for row in zip(*(t_v97_sum[c].to_pylist() for c in V97_INDEX_COLS)):
        v97_rows[row[0]] = row[1:]

    all_fams_sorted = sorted(v97_fams_set | fams_p2_any)

    c_v97: dict[str, list] = {c: [] for c in V97_INDEX_COLS[1:]}
    c_p2_any: list[bool] = []
    c_p2_new_t1: list[bool] = []
    c_p2_up: list[bool] = []
    c_p2_new_t2: list[bool] = []
    c_p2_disp: list[bool] = []
    c_any_disp_incl_p2: list[bool] = []

    v97_any_disp = 0
    v98_any_disp_incl_p2 = 0
    p2_overlap = Counter()

    for fid in all_fams_sorted:
        prev = v97_rows.get(fid)
        if prev is not None:
            (ec3, ec3d, ec4, ec4d, sy, syd, rbu, rbd, pw, pwd, npres, ndisp) = prev
        else:
            ec3 = ec3d = ec4 = ec4d = sy = syd = rbu = rbd = pw = pwd = False
            npres = 0
            ndisp = 0

        p2_any = fid in fams_p2_any
        p2_nt1 = fid in fams_p2_new_t1
        p2_up = fid in fams_p2_up_t2_t1
        p2_nt2 = fid in fams_p2_new_t2
        p2_d = p2_nt1 or p2_up
        had_v97_disp = ndisp > 0
        any_d_v98 = had_v97_disp or p2_d

        c_v97["has_layerB_ec3_class"].append(bool(ec3))
        c_v97["has_layerB_ec3_default_display"].append(bool(ec3d))
        c_v97["has_layerB_ec4_exact"].append(bool(ec4))
        c_v97["has_layerB_ec4_default_display"].append(bool(ec4d))
        c_v97["has_layerB_systems"].append(bool(sy))
        c_v97["has_layerB_systems_default_display"].append(bool(syd))
        c_v97["has_layerB_riboswitch_unverified"].append(bool(rbu))
        c_v97["has_layerB_riboswitch_default_display"].append(bool(rbd))
        c_v97["has_layerB_pathway_region"].append(bool(pw))
        c_v97["has_layerB_pathway_default_display"].append(bool(pwd))
        c_v97["n_layerB_pillars_present"].append(int(npres))
        c_v97["n_layerB_pillars_default_display"].append(int(ndisp))

        c_p2_any.append(p2_any)
        c_p2_new_t1.append(p2_nt1)
        c_p2_up.append(p2_up)
        c_p2_new_t2.append(p2_nt2)
        c_p2_disp.append(p2_d)
        c_any_disp_incl_p2.append(any_d_v98)

        if had_v97_disp:
            v97_any_disp += 1
        if any_d_v98:
            v98_any_disp_incl_p2 += 1

        if p2_any:
            cls_tag = "pass2_new_tier1" if p2_nt1 else ("pass2_upgraded_tier2_to_tier1" if p2_up else "pass2_new_tier2")
            p2_overlap[f"{cls_tag}|in_v97_index"] += int(prev is not None)
            p2_overlap[f"{cls_tag}|brand_new_to_layerB_index"] += int(prev is None)
            p2_overlap[f"{cls_tag}|already_v97_default_display"] += int(had_v97_disp)
            p2_overlap[f"{cls_tag}|not_v97_default_display"] += int(not had_v97_disp)
            if p2_d:
                p2_overlap["pass2_disp_total|already_v97_default_display"] += int(had_v97_disp)
                p2_overlap["pass2_disp_total|newly_shown_in_layerB"] += int(not had_v97_disp)
                if ec3d: p2_overlap["pass2_disp_overlap|ec3_default_display"] += 1
                if ec4d: p2_overlap["pass2_disp_overlap|ec4_default_display"] += 1
                if syd: p2_overlap["pass2_disp_overlap|systems_default_display"] += 1
                if rbd: p2_overlap["pass2_disp_overlap|riboswitch_default_display"] += 1
                if pwd: p2_overlap["pass2_disp_overlap|pathway_pass1_default_display"] += 1

    t_sum_out = pa.table({
        "fam_id": pa.array(all_fams_sorted, type=pa.string()),
        "has_layerB_ec3_class": pa.array(c_v97["has_layerB_ec3_class"], type=pa.bool_()),
        "has_layerB_ec3_default_display": pa.array(c_v97["has_layerB_ec3_default_display"], type=pa.bool_()),
        "has_layerB_ec4_exact": pa.array(c_v97["has_layerB_ec4_exact"], type=pa.bool_()),
        "has_layerB_ec4_default_display": pa.array(c_v97["has_layerB_ec4_default_display"], type=pa.bool_()),
        "has_layerB_systems": pa.array(c_v97["has_layerB_systems"], type=pa.bool_()),
        "has_layerB_systems_default_display": pa.array(c_v97["has_layerB_systems_default_display"], type=pa.bool_()),
        "has_layerB_riboswitch_unverified": pa.array(c_v97["has_layerB_riboswitch_unverified"], type=pa.bool_()),
        "has_layerB_riboswitch_default_display": pa.array(c_v97["has_layerB_riboswitch_default_display"], type=pa.bool_()),
        "has_layerB_pathway_region": pa.array(c_v97["has_layerB_pathway_region"], type=pa.bool_()),
        "has_layerB_pathway_default_display": pa.array(c_v97["has_layerB_pathway_default_display"], type=pa.bool_()),
        "n_layerB_pillars_present": pa.array(c_v97["n_layerB_pillars_present"], type=pa.int32()),
        "n_layerB_pillars_default_display": pa.array(c_v97["n_layerB_pillars_default_display"], type=pa.int32()),
        "has_layerB_pathway_pass2_any": pa.array(c_p2_any, type=pa.bool_()),
        "has_layerB_pathway_pass2_new_t1": pa.array(c_p2_new_t1, type=pa.bool_()),
        "has_layerB_pathway_pass2_upgraded_t2_to_t1": pa.array(c_p2_up, type=pa.bool_()),
        "has_layerB_pathway_pass2_new_t2_hidden": pa.array(c_p2_new_t2, type=pa.bool_()),
        "has_layerB_pathway_pass2_default_display": pa.array(c_p2_disp, type=pa.bool_()),
        "has_any_layerB_default_display_incl_pass2": pa.array(c_any_disp_incl_p2, type=pa.bool_()),
    })

    # ACTUAL bit-for-bit equality check of all 13 v9.7 columns on all 2,590,358 v9.7 families!
    v97_mask = pc.is_in(t_sum_out["fam_id"], value_set=t_v97_sum["fam_id"])
    t_sum_v97_slice = t_sum_out.filter(v97_mask).select(V97_INDEX_COLS)
    assert t_sum_v97_slice.num_rows == t_v97_sum.num_rows == 2590358
    assert t_sum_v97_slice.equals(t_v97_sum), "FATAL: v9.8 summary index mutated at least one v9.7 column!"
    del t_sum_v97_slice, t_v97_sum

    # Assert exact Required Change 5 stop conditions!
    n_new_to_index = len(all_fams_sorted) - len(v97_fams)
    assert n_new_to_index == 86385, f"Expected 86,385 new index families, got {n_new_to_index}"
    assert p2_overlap["pass2_new_tier1|brand_new_to_layerB_index"] == 32665
    assert p2_overlap["pass2_new_tier2|brand_new_to_layerB_index"] == 53720
    assert p2_overlap["pass2_upgraded_tier2_to_tier1|brand_new_to_layerB_index"] == 0
    assert len(all_fams_sorted) == 2676743, f"Expected 2,676,743 total index rows, got {len(all_fams_sorted)}"
    assert v97_any_disp == 1174218, f"Expected 1,174,218 v9.7 shown fams, got {v97_any_disp}"
    assert v98_any_disp_incl_p2 == 1328664, f"Expected 1,328,664 v9.8 shown fams incl. pass2, got {v98_any_disp_incl_p2}"
    assert v98_any_disp_incl_p2 == v97_any_disp + p2_overlap["pass2_disp_total|newly_shown_in_layerB"]

    out_sum = V98_REL / "v98_layerB_summary_by_family.parquet"
    pq.write_table(t_sum_out, out_sum, compression="zstd")

    # 6. Clean up temporary scratch shared/ rebuilt by p_sh01 & re-verify all prior frozen artifacts untouched!
    print("=== [W1b 6/6] Re-verifying all prior releases untouched & cleaning temporary scratch shared/ ===", flush=True)
    v96_man_after, _ = verify_prior_release_untouched(V96_REL)
    v961_man_after, _ = verify_prior_release_untouched(V961_REL)
    v97_man_after, _ = verify_prior_release_untouched(V97_REL)
    p3_sha_after = verify_frozen_p3_untouched()
    assert v96_man_after == v96_man_sha and v961_man_after == v961_man_sha
    assert v97_man_after == v97_man_sha and p3_sha_after == p3_pq_sha

    scratch_shared_cleaned = False
    if not keep_shared and PAPER_SHARED_DIR.exists():
        shutil.rmtree(PAPER_SHARED_DIR)
        assert not PAPER_SHARED_DIR.exists()
        scratch_shared_cleaned = True

    ver_doc = {
        "release": "GSPA v9.8 (RELEASE CANDIDATE ONLY; GSPA v9.7 stays the approved release)",
        "built_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "prior_releases_verified_untouched": {
            "v9.6_manifest_sha256": v96_man_sha,
            "v9.6.1_manifest_sha256": v961_man_sha,
            "v9.7_manifest_sha256": v97_man_sha,
            "frozen_p3_pass2_sha256": p3_pq_sha,
        },
        "own_ko_nonbanned_sha256_verified": got_own_sha,
        "scratch_shared_cleaned": scratch_shared_cleaned,
        "layer_a_status": "v9.5.1 UNCHANGED (read-only archive reference; 0 GO probabilities altered)",
        "carry_over_tables_verified_bit_for_bit": carry_info,
        "pathway_pass2_table": {
            "filename": out_p2_pq.name,
            "bytes": out_p2_pq.stat().st_size,
            "row_count": n_total_written,
            "unique_fams": len(fams_p2_any),
            "unique_fams_default_display": len(fams_p2_disp),
            "sha256": sha256_file(out_p2_pq),
            "banned_rows_excluded_from_p3_real_kegg_rank1_p2": n_banned_excluded,
            "banned_families_leaked_ASSERT0": 0,
            "antifam_families_leaked_ASSERT0": 0,
            "banned_supporting_neighbors_ASSERT0": 0,
            "duplicate_fams_ASSERT0": 0,
            "rows_by_pass2_class": dict(sorted(by_class.items())),
            "rows_by_pass2_class_and_stratum": {f"{c}|{s}": v for (c, s), v in sorted(by_class_stratum.items())},
            "stated_error_dev_by_class_and_stratum": {
                f"{c}|{s}": sorted(vals)[0] for (c, s), vals in sorted(stated_err_vals.items())
            },
            "own_profile_module_by_class": {f"{c}|{o}": v for (c, o), v in sorted(by_class_own.items())},
            "own_profile_module_incl_eggnog_by_class": {f"{c}|{o}": v for (c, o), v in sorted(by_class_own_all.items())},
            "curated_supporting_neighbors_by_class": {f"{c}|{b}": v for (c, b), v in sorted(by_class_curated_bin.items())},
            "v97_pass1_overlap_by_class": {f"{c}|{t}": v for (c, t), v in sorted(by_class_p1_overlap.items())},
            "v97_pass1_overlap_by_class_and_stratum": {
                f"{c}|{s}|{t}": v for (c, s, t), v in sorted(by_class_stratum_p1_overlap.items())
            },
            "distinct_kegg_modules_total": len(mods_all),
            "distinct_kegg_modules_by_class": {c: len(s) for c, s in sorted(mods_by_class.items())},
            "empty_module_name_rows_total": sum(by_class_empty_modname.values()),
            "empty_module_name_rows_by_class": dict(sorted(by_class_empty_modname.items())),
            "display_labels": {
                "pass2_new_tier1": LABEL_P2_NEW_T1,
                "pass2_upgraded_tier2_to_tier1": LABEL_P2_UP_T2_T1,
                "pass2_new_tier2": LABEL_P2_NEW_T2,
            },
        },
        "summary_index": {
            "filename": out_sum.name,
            "bytes": out_sum.stat().st_size,
            "row_count": t_sum_out.num_rows,
            "sha256": sha256_file(out_sum),
            "v97_all_13_cols_bit_identical_on_all_2590358_v97_fams_ASSERT_TRUE": True,
            "v97_unique_fams_total": len(v97_fams),
            "v97_unique_fams_any_default_display": v97_any_disp,
            "new_fams_added_to_index": n_new_to_index,
            "v98_unique_fams_total": len(all_fams_sorted),
            "v98_unique_fams_any_default_display_incl_pass2": v98_any_disp_incl_p2,
            "delta_newly_shown_fams_via_pass2": p2_overlap["pass2_disp_total|newly_shown_in_layerB"],
            "pass2_overlap_breakdown": dict(sorted(p2_overlap.items())),
        },
    }
    ver_p = V98_REL / "v98_release_verification.json"
    ver_p.write_text(json.dumps(ver_doc, indent=2) + "\n")
    print(json.dumps(ver_doc, indent=2), flush=True)


def mode_finalize(notes_src: Path) -> None:
    t0 = time.time()
    assert notes_src.exists(), f"Missing release notes: {notes_src}"
    v96_man_sha, _ = verify_prior_release_untouched(V96_REL)
    v961_man_sha, _ = verify_prior_release_untouched(V961_REL)
    v97_man_sha, v97_shas = verify_prior_release_untouched(V97_REL)
    p3_pq_sha = verify_frozen_p3_untouched()

    ver_path = V98_REL / "v98_release_verification.json"
    ver = json.loads(ver_path.read_text())
    for fn, info in ver["carry_over_tables_verified_bit_for_bit"].items():
        assert sha256_file(V98_REL / fn) == info["sha256"] == v97_shas[fn]
    assert sha256_file(V98_REL / "v98_layerB_pathway_region_kegg_pass2.parquet") == ver["pathway_pass2_table"]["sha256"]
    assert sha256_file(V98_REL / "v98_layerB_summary_by_family.parquet") == ver["summary_index"]["sha256"]

    # Stamp explicit release-candidate status & on-file authorization in v98_release_verification.json
    # before hashing into MANIFEST.sha256 (all 7 data/index parquets stay 100% untouched!).
    ver["release"] = "GSPA v9.8 (RELEASE CANDIDATE ONLY; GSPA v9.7 remains the approved release)"
    ver["status"] = "RELEASE_CANDIDATE_ONLY"
    ver["authorization_on_file"] = "/mnt/data2/leechuck/tmp/gspa-v96-coord/questions/paper_w1b_auth.answer.md"
    ver["public_release_decision"] = "OPEN (Robert's decision; GSPA v9.7 stays the approved release)"
    ver_path.write_text(json.dumps(ver, indent=2) + "\n")

    dst_notes = V98_REL / "RELEASE_NOTES.md"
    shutil.copy2(notes_src, dst_notes)
    assert sha256_file(dst_notes) == sha256_file(notes_src)

    file_info = write_manifest(v97_man_sha, p3_pq_sha)

    # Pack finished v98_w1b_* logs from scratch into /project/k10018/gspa-v3/gspa-v9.8/logs/
    running_jid = os.environ.get("SLURM_JOB_ID", "")
    LOGS_DST.mkdir(parents=True, exist_ok=True)
    w1b_logs = sorted(
        p for p in LOGS_SRC.glob("v98_w1b_*")
        if p.is_file() and (not running_jid or f"_{running_jid}." not in p.name)
    )
    log_tar = LOGS_DST / (
        f"logs_v98_release_{running_jid}.tar.gz"
        if (LOGS_DST / "logs_v98_release.tar.gz").exists()
        else "logs_v98_release.tar.gz"
    )
    if w1b_logs:
        with tarfile.open(log_tar, "w:gz") as tf:
            for lf in w1b_logs:
                tf.add(lf, arcname=lf.name)
        with tarfile.open(log_tar, "r:gz") as tf:
            assert sorted(m.name for m in tf.getmembers() if m.isfile()) == sorted(lf.name for lf in w1b_logs)
        for lf in w1b_logs:
            lf.unlink()

    v96_man_after, _ = verify_prior_release_untouched(V96_REL)
    v961_man_after, _ = verify_prior_release_untouched(V961_REL)
    v97_man_after, _ = verify_prior_release_untouched(V97_REL)
    assert v96_man_after == v96_man_sha and v961_man_after == v961_man_sha and v97_man_after == v97_man_sha

    print(json.dumps({
        "status": "V98_RELEASE_CANDIDATE_FINALIZED_WITH_MANIFEST",
        "wall_seconds": round(time.time() - t0, 2),
        "release_dir": str(V98_REL),
        "prior_releases_v96_v961_v97_verified_untouched": True,
        "packed_logs": {
            "path": str(log_tar) if w1b_logs else "",
            "n_files": len(w1b_logs),
            "sha256": sha256_file(log_tar) if (w1b_logs and log_tar.exists()) else "",
        },
        "all_release_files": file_info,
    }, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--finalize-notes", default="", help="Path to RELEASE_NOTES.md to copy & write MANIFEST.sha256.")
    ap.add_argument("--keep-shared", action="store_true", help="Do not delete temporary scratch shared/ folder.")
    args = ap.parse_args()
    if args.finalize_notes:
        mode_finalize(Path(args.finalize_notes))
    else:
        mode_build(keep_shared=args.keep_shared)


if __name__ == "__main__":
    main()
