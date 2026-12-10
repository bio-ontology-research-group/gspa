#!/usr/bin/env python3
"""GSPA v9.6.1 Point Release Builder — Show Validated Curated-Annotation Riboswitch Tiers.

Runs strictly on Shaheen dtn (rw /project mount, ZERO scratch intermediates).
Leaves GSPA v9.6 (/project/k10018/gspa-v3/gspa-v9.6/release/) 100% FROZEN AND UNTOUCHED!

Scope (Robert's 2026-12-10 decision in STATUS_scorer.md):
  1. New folder: /project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/
     Carry over bit-for-bit identical from release/ (exact same SHA-256s):
       - v96_layerB_chemistry_class_ec3.parquet (6110854b...)
       - v96_layerB_exact_ec4_fold_only.parquet (dd9c1d0b...)
       - v96_layerB_systems_operon.parquet      (f366b038...)
  2. Riboswitch table (v96_layerB_riboswitch_207k.parquet):
     - Exact same 283,105 arm=='real' rows (20 frozen 4E-2 columns bit-for-bit identical to v9.6).
     - Exact frozen tiers from c1_riboswitch_tiers.parquet (52b9e92c...): NO threshold, tier rule, or row changes.
     - tier1 (1,302 rows / 1,245 fams) and tier2 (5,879 rows / 5,469 fams) -> default_display=True,
       two distinct labels (tier 1 above tier 2) stating exact curated-annotation blind-test evidence:
         tier1: "tier 1: ligand class agrees with curated annotation in blind test (353/419 pairs; 0.842 [0.804-0.876])"
         tier2: "tier 2: ligand class agrees with curated annotation in blind test (444/654 pairs; 0.679 [0.642-0.715])"
     - unverified (275,924 rows) -> default_display=False, label="element nearby, unverified".
     - Never uses "experimentally confirmed" or "validated function".
  3. Family index (v96_layerB_summary_by_family.parquet):
     - Regenerated ONLY where riboswitch flags depend on default_display:
         * has_layerB_riboswitch_unverified (True iff family has >=1 unverified/hidden riboswitch row)
         * has_layerB_riboswitch_default_display (True iff family has >=1 tier1/tier2 shown riboswitch row)
         * n_layerB_pillars_default_display (now includes riboswitch default_display: 0..4)
     - All other 8 columns (fam_id, ec3/ec4/systems flags, n_layerB_pillars_present) verified 100% bit-for-bit
       identical to v9.6's v96_layerB_summary_by_family.parquet!
  4. Finalize mode (--finalize-notes <path>):
     - Verifies all 5 v9.6.1 parquets unchanged & v9.6 release/ untouched, copies RELEASE_NOTES.md,
       writes MANIFEST.sha256 (plus verifies sha256sum consistency), and packs v961_* loose logs.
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
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")

V96_REL = PROJ_V96 / "release"
V961_REL = PROJ_V96 / "release_v9.6.1"
LOGS_SRC = SCRATCH_V96 / "logs"
LOGS_DST = PROJ_V96 / "logs"

SRC_C1_TIERS = PROJ_V96 / "stage_c_predictions/c1_riboswitch_tiers/c1_riboswitch_tiers.parquet"
SRC_C1_TIERS_SHA = "52b9e92c0540a0576b826385ebb5f329336b264856b041da95c7e02e1fa68905"

SRC_C1_SPROT_FRZ = PROJ_V96 / "stage_c_predictions/c1_members_vs_sprot/FROZEN.json"
SRC_C1_SPROT_PQ = PROJ_V96 / "stage_c_predictions/c1_members_vs_sprot/c1_members_vs_sprot.parquet"
SRC_C1_SPROT_SHA = "d6a749408ae5446bc54014248054ca5fa0c4ec15ae99f1680535081ddf93f1f6"

# Exact frozen v9.6 checksums (MUST remain 100% untouched!)
V96_FROZEN_SHAS = {
    "MANIFEST.sha256": "eb26416b810e1e6a0383f392f1f3588fe67629494db7c8b4366386670dcb0ffe",
    "RELEASE_NOTES.md": "ef3040bd9a9c5f92abe6af43f139db42c3ee82f2dfce8a1e9dab3e00be52016b",
    "v96_compute_accounting.json": "29aaacc170c76a52aaed51c38166937af3b952d3b7e5debd96ce2e4386d8fbb5",
    "v96_layerB_chemistry_class_ec3.parquet": "6110854b431c60f0d78d3973f422fd22dcbdd65fa34ab97d079d5b4015e20295",
    "v96_layerB_exact_ec4_fold_only.parquet": "dd9c1d0b8a73c26d0f54824b704f78270b82de42e438c0ad8e91c79edab67b69",
    "v96_layerB_riboswitch_207k.parquet": "288849525de714ae3f478419916813692c802f0b9327bbb793b0f558e06e4ebd",
    "v96_layerB_summary_by_family.parquet": "7bf4b10265e5bb2c6cd3fe86cf8ccbde6aa0b04b0e46e1e5534f0d6ff32ea92a",
    "v96_layerB_systems_operon.parquet": "f366b03876075bd76d2246452b76b10ab8ff0f3e490af61bc8388122cee48529",
    "v96_release_verification.json": "1cd7d60c7f10dc266f651ce83801c2e22dc35c56729417b990c29877ee82453a",
    "v96_scratch_cleanup_audit.json": "c7b795a0edfed7e3b41ff3ec9bca3cce6d3ed06058a3a25ce8baf1edd0310a83",
}

CARRY_OVER_FILES = [
    "v96_layerB_chemistry_class_ec3.parquet",
    "v96_layerB_exact_ec4_fold_only.parquet",
    "v96_layerB_systems_operon.parquet",
]

# Exact label strings per Robert's decision (STATUS_scorer.md 2026-12-10, points 2 & 3)
# and scorer recount requirement (score_requests/v961_release/result.md: hide 5 weak classes post hoc!)
LABEL_TIER1 = "tier 1: ligand class agrees with curated annotation in blind test (353/419 pairs; 0.842 [0.804-0.876])"
LABEL_TIER2 = "tier 2: ligand class agrees with curated annotation in blind test (444/654 pairs; 0.679 [0.642-0.715])"
LABEL_UNVERIFIED = "element nearby, unverified"

# Exact 16-model weak-class map matching the scorer's blind evaluation (score_requests/v961_release/result.md)
WEAK_CLASS_MODELS: dict[str, tuple[str, str]] = {
    # cobalamin: 28/91
    "RF00174": ("cobalamin", "28/91"),
    "RF01482": ("cobalamin", "28/91"),
    "RF01689": ("cobalamin", "28/91"),
    # c-di-GMP: 10/35
    "RF01051": ("c-di-GMP", "10/35"),
    "RF01786": ("c-di-GMP", "10/35"),
    "RF03167": ("c-di-GMP", "10/35"),
    "RF03168": ("c-di-GMP", "10/35"),
    "RF03169": ("c-di-GMP", "10/35"),
    "RF03170": ("c-di-GMP", "10/35"),
    # guanidine (incl. RF01764 yjdF/azaaromatic grouped with guanidine in scorer map): 8/23
    "RF00442": ("guanidine", "8/23"),
    "RF01068": ("guanidine", "8/23"),
    "RF01763": ("guanidine", "8/23"),
    "RF01764": ("guanidine", "8/23"),
    # c-di-AMP: 9/21
    "RF00379": ("c-di-AMP", "9/21"),
    # NiCo: 0/4
    "RF02683": ("NiCo", "0/4"),
    "RF03164": ("NiCo", "0/4"),
}


def weak_class_label(kn: str) -> str:
    return f"element nearby; ligand class agreed with curated annotation in only {kn} blind-test families of this class"


STATUS_TIER1 = "CURATED_SPROT_KEY2_PASS_TIER1_EXP_KEY1_INCONCLUSIVE"
STATUS_TIER2 = "CURATED_SPROT_KEY2_PASS_TIER2_EXP_KEY1_INCONCLUSIVE"
STATUS_WEAK_HIDDEN = "WEAK_CLASS_POSTHOC_HIDDEN_BELOW_CHANCE"
STATUS_UNVERIFIED = "UNVERIFIED_BELOW_CHANCE_HIDDEN"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assert_v96_untouched() -> None:
    """Verify every single file in frozen v9.6 release/ still matches its exact approved SHA-256."""
    actual = sorted(p.name for p in V96_REL.iterdir() if p.is_file())
    expected = sorted(V96_FROZEN_SHAS.keys())
    assert actual == expected, f"v9.6 release/ file list changed! {actual} != {expected}"
    for fn, exp_sha in V96_FROZEN_SHAS.items():
        got = sha256_file(V96_REL / fn)
        assert got == exp_sha, f"v9.6 release/{fn} SHA changed: {got} != {exp_sha}"


def write_manifest() -> dict:
    rel_files = sorted(
        p for p in V961_REL.iterdir()
        if p.is_file() and p.name != "MANIFEST.sha256"
    )
    lines = [
        "# GSPA v9.6.1 Point Release Checksum Manifest (SHA-256)\n",
        f"# Generated (UTC): {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n",
        "# Layer B Release Files under /project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/\n",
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
    lines.append("# Prior Frozen Release Reference: GSPA v9.6 (/project/k10018/gspa-v3/gspa-v9.6/release/MANIFEST.sha256)\n")
    lines.append(f"# V96_RELEASE_REF {V96_FROZEN_SHAS['MANIFEST.sha256']}  ({V96_REL / 'MANIFEST.sha256'})\n")
    lines.append("# Layer A (Unchanged v9.5.1) & Archived Older Releases (Read-Only Tar Sidecars)\n")
    for sp in sorted(ARCHIVE_DIR.glob("*.tar.sha256")):
        rec = sp.read_text().strip()
        if rec:
            lines.append(f"# ARCHIVE_REF {rec}  ({sp.parent / sp.name[:-7]})\n")

    man_p = V961_REL / "MANIFEST.sha256"
    man_p.write_text("".join(lines))
    man_sha = sha256_file(man_p)

    # Self-verify every hash line in MANIFEST.sha256!
    for ln in man_p.read_text().splitlines():
        if not ln or ln.startswith("#"):
            continue
        rec_sha, fname = ln.split("  ", 1)
        assert sha256_file(V961_REL / fname) == rec_sha, f"Manifest self-check failed for {fname}"

    file_info["MANIFEST.sha256"] = {"bytes": man_p.stat().st_size, "sha256": man_sha, "row_count": None}
    return file_info


def mode_build() -> None:
    t0 = time.time()
    print("=== [1/5] Verifying frozen v9.6 release/ & C1 inputs bit-for-bit ===", flush=True)
    assert_v96_untouched()
    assert sha256_file(SRC_C1_TIERS) == SRC_C1_TIERS_SHA, "c1_riboswitch_tiers.parquet SHA mismatch!"
    assert sha256_file(SRC_C1_SPROT_PQ) == SRC_C1_SPROT_SHA, "c1_members_vs_sprot.parquet SHA mismatch!"

    V961_REL.mkdir(parents=True, exist_ok=True)

    # 2. Carry over the 3 unchanged tables bit-for-bit (exact same SHA-256s as v9.6!)
    print("=== [2/5] Carrying over 3 unchanged Layer B tables bit-for-bit from v9.6 ===", flush=True)
    for fn in CARRY_OVER_FILES:
        src = V96_REL / fn
        dst = V961_REL / fn
        shutil.copy2(src, dst)
        got = sha256_file(dst)
        assert got == V96_FROZEN_SHAS[fn], f"Carry-over SHA mismatch for {fn}: {got}"

    # 3. Build v9.6.1 riboswitch table (arm=='real' ONLY; tier1 & tier2 shown with two distinct curated-annotation labels!)
    print("=== [3/5] Building v9.6.1 v96_layerB_riboswitch_207k.parquet ===", flush=True)
    t_c1 = pq.read_table(SRC_C1_TIERS)
    mask_real = pa.array([a == "real" for a in t_c1["arm"].to_pylist()], type=pa.bool_())
    t_real = t_c1.filter(mask_real)
    assert t_real.num_rows == 283105, f"Expected 283,105 real rows, got {t_real.num_rows}"

    # Verify the 20 base 4E-2 columns match v9.6's v96_layerB_riboswitch_207k.parquet 100% identically!
    t_v96_ribo = pq.read_table(V96_REL / "v96_layerB_riboswitch_207k.parquet")
    base_cols = [c for c in t_real.column_names if c not in ("tier", "display_label", "first_gene_criterion_met", "median_rank_le_cutoff")]
    assert len(base_cols) == 20, f"Expected 20 base columns, got {len(base_cols)}"
    assert t_v96_ribo.column_names[:20] == base_cols
    assert t_real.select(base_cols).equals(t_v96_ribo.select(base_cols)), "Base 20 columns differ from v9.6 riboswitch table!"
    assert "go_id" not in base_cols

    tiers = t_real["tier"].to_pylist()
    fids = t_real["fam_id"].to_pylist()
    rmodels = t_real["rna_model"].to_pylist()
    rclasses = t_real["rna_class"].to_pylist()
    disp_tier: list[str] = []
    disp_lbl: list[str] = []
    def_disp: list[bool] = []
    val_stat: list[str] = []

    tier_row_cnt = Counter()
    tier_fams: dict[str, set[str]] = {"tier1": set(), "tier2": set(), "unverified": set()}
    shown_by_tier_rows = Counter()
    shown_by_tier_fams: dict[str, set[str]] = {"tier1": set(), "tier2": set()}
    weak_by_tier_class = Counter()
    weak_by_tier_model = Counter()
    fams_shown: set[str] = set()
    fams_hidden: set[str] = set()  # any default_display == False row (unverified OR post-hoc hidden weak class)
    fams_unverified_only_tier: set[str] = set()
    fams_weak_hidden: set[str] = set()
    fams_all_ribo: set[str] = set()

    for fid, t, rm, rc in zip(fids, tiers, rmodels, rclasses):
        fams_all_ribo.add(fid)
        tier_row_cnt[t] += 1
        tier_fams[t].add(fid)
        wc = WEAK_CLASS_MODELS.get(rm)
        if t in ("tier1", "tier2"):
            disp_tier.append(t)  # Tier column UNCHANGED!
            if wc is not None:
                cls_name, kn = wc
                disp_lbl.append(weak_class_label(kn))
                def_disp.append(False)
                val_stat.append(STATUS_WEAK_HIDDEN)
                fams_hidden.add(fid)
                fams_weak_hidden.add(fid)
                weak_by_tier_class[(t, cls_name)] += 1
                weak_by_tier_model[(t, cls_name, rm, rc)] += 1
            else:
                disp_lbl.append(LABEL_TIER1 if t == "tier1" else LABEL_TIER2)
                def_disp.append(True)
                val_stat.append(STATUS_TIER1 if t == "tier1" else STATUS_TIER2)
                fams_shown.add(fid)
                shown_by_tier_rows[t] += 1
                shown_by_tier_fams[t].add(fid)
        elif t == "unverified":
            disp_tier.append("unverified")
            disp_lbl.append(LABEL_UNVERIFIED)
            def_disp.append(False)
            val_stat.append(STATUS_UNVERIFIED)
            fams_hidden.add(fid)
            fams_unverified_only_tier.add(fid)
        else:
            raise ValueError(f"Unexpected tier value: {t!r}")

    assert tier_row_cnt["tier1"] == 1302 and len(tier_fams["tier1"]) == 1245
    assert tier_row_cnt["tier2"] == 5879 and len(tier_fams["tier2"]) == 5469
    assert tier_row_cnt["unverified"] == 275924
    # Verify exact scorer per-class weak counts (score_requests/v961_release/result.md)!
    expected_weak = {
        ("tier1", "cobalamin"): 209, ("tier1", "c-di-AMP"): 64, ("tier1", "guanidine"): 39,
        ("tier1", "c-di-GMP"): 29, ("tier1", "NiCo"): 5,
        ("tier2", "cobalamin"): 1391, ("tier2", "c-di-GMP"): 861, ("tier2", "c-di-AMP"): 357,
        ("tier2", "guanidine"): 116, ("tier2", "NiCo"): 26,
    }
    for k, exp_v in expected_weak.items():
        assert weak_by_tier_class[k] == exp_v, f"Weak class count mismatch for {k}: {weak_by_tier_class[k]} != {exp_v}"
    n_weak_t1 = sum(v for (t, _c), v in weak_by_tier_class.items() if t == "tier1")
    n_weak_t2 = sum(v for (t, _c), v in weak_by_tier_class.items() if t == "tier2")
    assert n_weak_t1 == 346 and n_weak_t2 == 2751 and (n_weak_t1 + n_weak_t2) == 3097
    assert shown_by_tier_rows["tier1"] == 1302 - 346 == 956
    assert shown_by_tier_rows["tier2"] == 5879 - 2751 == 3128
    assert sum(def_disp) == 956 + 3128 == 4084
    assert len(fams_all_ribo) == 238086
    # Verify forbidden wording never appears in any label!
    for lbl in set(disp_lbl):
        low = lbl.lower()
        assert "experimentally confirmed" not in low and "validated function" not in low

    # Compute exact Swiss-Prot >=90% relative coverage on BOTH all tier1/2 and the remaining shown rows!
    sprot_fams = set(pq.read_table(SRC_C1_SPROT_PQ, columns=["fam_id"])["fam_id"].to_pylist())
    sprot_cov = {
        "all_tier1_with_sprot90": len(tier_fams["tier1"] & sprot_fams),
        "all_tier2_with_sprot90": len(tier_fams["tier2"] & sprot_fams),
        "all_tier12_with_sprot90": len((tier_fams["tier1"] | tier_fams["tier2"]) & sprot_fams),
        "shown_tier1_with_sprot90": len(shown_by_tier_fams["tier1"] & sprot_fams),
        "shown_tier1_total": len(shown_by_tier_fams["tier1"]),
        "shown_tier2_with_sprot90": len(shown_by_tier_fams["tier2"] & sprot_fams),
        "shown_tier2_total": len(shown_by_tier_fams["tier2"]),
        "shown_union_with_sprot90": len(fams_shown & sprot_fams),
        "shown_union_total": len(fams_shown),
        "shown_union_without_sprot90": len(fams_shown - sprot_fams),
    }

    t_ribo_out = (
        t_real.select(base_cols)
        .append_column("display_tier", pa.array(disp_tier, type=pa.string()))
        .append_column("display_label", pa.array(disp_lbl, type=pa.string()))
        .append_column("default_display", pa.array(def_disp, type=pa.bool_()))
        .append_column("c1_validation_status", pa.array(val_stat, type=pa.string()))
    )
    out_ribo = V961_REL / "v96_layerB_riboswitch_207k.parquet"
    pq.write_table(t_ribo_out, out_ribo, compression="zstd")

    # 4. Regenerate v96_layerB_summary_by_family.parquet ONLY where riboswitch flags depend on default_display!
    print("=== [4/5] Regenerating v9.6.1 v96_layerB_summary_by_family.parquet ===", flush=True)
    t_v96_sum = pq.read_table(V96_REL / "v96_layerB_summary_by_family.parquet")
    sum_fams = t_v96_sum["fam_id"].to_pylist()
    assert len(sum_fams) == 1562414

    ec3_d = t_v96_sum["has_layerB_ec3_default_display"].to_pylist()
    ec4_d = t_v96_sum["has_layerB_ec4_default_display"].to_pylist()
    sys_d = t_v96_sum["has_layerB_systems_default_display"].to_pylist()
    v96_ribo_any = t_v96_sum["has_layerB_riboswitch_unverified"].to_pylist()
    v96_npres = t_v96_sum["n_layerB_pillars_present"].to_pylist()

    # has_layerB_riboswitch_unverified = True iff family has >=1 hidden (default_display==False) riboswitch row
    # (unverified OR post-hoc hidden weak class), preserving exact union == 238,086 == v9.6!
    new_ribo_unv = [f in fams_hidden for f in sum_fams]
    new_ribo_disp = [f in fams_shown for f in sum_fams]
    new_ndisp = [
        int(a) + int(b) + int(c) + int(d)
        for a, b, c, d in zip(ec3_d, ec4_d, sys_d, new_ribo_disp)
    ]

    # Hard invariants: union of (hidden | default_display) == exact v9.6 riboswitch presence on every row!
    for i, (old_any, u, d) in enumerate(zip(v96_ribo_any, new_ribo_unv, new_ribo_disp)):
        assert old_any == (u or d), f"Riboswitch presence mismatch at row {i}: {old_any} != ({u} or {d})"

    t_sum_out = pa.table({
        "fam_id": t_v96_sum["fam_id"],
        "has_layerB_ec3_class": t_v96_sum["has_layerB_ec3_class"],
        "has_layerB_ec3_default_display": t_v96_sum["has_layerB_ec3_default_display"],
        "has_layerB_ec4_exact": t_v96_sum["has_layerB_ec4_exact"],
        "has_layerB_ec4_default_display": t_v96_sum["has_layerB_ec4_default_display"],
        "has_layerB_systems": t_v96_sum["has_layerB_systems"],
        "has_layerB_systems_default_display": t_v96_sum["has_layerB_systems_default_display"],
        "has_layerB_riboswitch_unverified": pa.array(new_ribo_unv, type=pa.bool_()),
        "has_layerB_riboswitch_default_display": pa.array(new_ribo_disp, type=pa.bool_()),
        "n_layerB_pillars_present": t_v96_sum["n_layerB_pillars_present"],
        "n_layerB_pillars_default_display": pa.array(new_ndisp, type=pa.int32()),
    })

    # Assert all 8 non-riboswitch-display columns equal v9.6 bit-for-bit!
    unchanged_cols = [
        "fam_id",
        "has_layerB_ec3_class",
        "has_layerB_ec3_default_display",
        "has_layerB_ec4_exact",
        "has_layerB_ec4_default_display",
        "has_layerB_systems",
        "has_layerB_systems_default_display",
        "n_layerB_pillars_present",
    ]
    assert t_sum_out.select(unchanged_cols).equals(t_v96_sum.select(unchanged_cols))

    out_sum = V961_REL / "v96_layerB_summary_by_family.parquet"
    pq.write_table(t_sum_out, out_sum, compression="zstd")

    # Compute exact delta summary counts
    v96_any_disp = sum(1 for a, b, c in zip(ec3_d, ec4_d, sys_d) if a or b or c)
    v961_any_disp = sum(1 for x in new_ndisp if x > 0)
    newly_shown_fams_only_via_ribo = sum(
        1 for a, b, c, d in zip(ec3_d, ec4_d, sys_d, new_ribo_disp) if (not (a or b or c)) and d
    )
    fams_both_shown_t1_t2 = len(shown_by_tier_fams["tier1"] & shown_by_tier_fams["tier2"])
    fams_both_shown_and_hidden = len(fams_shown & fams_hidden)
    fams_shown_only_no_hidden = len(fams_shown - fams_hidden)

    # 5. Re-verify v9.6 untouched and write v961_release_verification.json
    print("=== [5/5] Writing v961_release_verification.json & re-verifying v9.6 untouched ===", flush=True)
    assert_v96_untouched()
    ver_doc = {
        "release": "GSPA v9.6.1",
        "revision": "r2_weak_classes_hidden",
        "built_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "prior_release_v96_verified_untouched": True,
        "layer_a_status": "v9.5.1 UNCHANGED (read-only archive reference; 0 GO probabilities altered)",
        "carry_over_tables_verified_bit_for_bit": {
            fn: {
                "bytes": (V961_REL / fn).stat().st_size,
                "row_count": pq.read_metadata(V961_REL / fn).num_rows,
                "sha256": sha256_file(V961_REL / fn),
                "matches_v96_sha256": True,
            }
            for fn in CARRY_OVER_FILES
        },
        "riboswitch_table": {
            "filename": out_ribo.name,
            "bytes": out_ribo.stat().st_size,
            "row_count": t_ribo_out.num_rows,
            "unique_fams": len(fams_all_ribo),
            "sha256": sha256_file(out_ribo),
            "base_20_columns_bit_for_bit_equal_to_v96": True,
            "has_go_id": False,
            "rows_by_tier_unchanged": dict(sorted(tier_row_cnt.items())),
            "distinct_fams_by_tier_unchanged": {k: len(v) for k, v in sorted(tier_fams.items())},
            "shown_rows_after_weak_class_exclusion": {
                "tier1": shown_by_tier_rows["tier1"],
                "tier2": shown_by_tier_rows["tier2"],
                "total": sum(def_disp),
            },
            "shown_distinct_fams_after_weak_class_exclusion": {
                "tier1": len(shown_by_tier_fams["tier1"]),
                "tier2": len(shown_by_tier_fams["tier2"]),
                "overlap_tier1_and_tier2": fams_both_shown_t1_t2,
                "total_union": len(fams_shown),
            },
            "weak_classes_posthoc_hidden": {
                "tier1_rows": n_weak_t1,
                "tier2_rows": n_weak_t2,
                "total_rows": n_weak_t1 + n_weak_t2,
                "distinct_fams": len(fams_weak_hidden),
                "by_tier_and_class": {f"{t}|{c}": v for (t, c), v in sorted(weak_by_tier_class.items())},
                "by_tier_class_model_rnaclass": {
                    f"{t}|{c}|{rm}|{rc}": v for (t, c, rm, rc), v in sorted(weak_by_tier_model.items())
                },
                "model_to_class_map": {k: {"class": v[0], "blind_kn": v[1]} for k, v in sorted(WEAK_CLASS_MODELS.items())},
            },
            "default_display_false_rows_total": t_ribo_out.num_rows - sum(def_disp),
            "distinct_fams_with_any_hidden_row": len(fams_hidden),
            "distinct_fams_with_any_unverified_tier_row": len(fams_unverified_only_tier),
            "distinct_fams_both_shown_and_hidden": fams_both_shown_and_hidden,
            "distinct_fams_shown_only_zero_hidden": fams_shown_only_no_hidden,
            "sprot90_relative_coverage": sprot_cov,
            "display_labels": {
                "tier1_shown": LABEL_TIER1,
                "tier2_shown": LABEL_TIER2,
                "unverified": LABEL_UNVERIFIED,
                "weak_classes": {
                    cls: weak_class_label(kn)
                    for cls, kn in sorted({v for v in WEAK_CLASS_MODELS.values()})
                },
            },
            "validation_status_values": {
                "tier1_shown": STATUS_TIER1,
                "tier2_shown": STATUS_TIER2,
                "weak_class_hidden": STATUS_WEAK_HIDDEN,
                "unverified": STATUS_UNVERIFIED,
            },
        },
        "summary_index": {
            "filename": out_sum.name,
            "bytes": out_sum.stat().st_size,
            "row_count": t_sum_out.num_rows,
            "sha256": sha256_file(out_sum),
            "all_8_non_riboswitch_display_columns_bit_for_bit_equal_to_v96": True,
            "has_layerB_riboswitch_unverified_definition": "True iff family has >=1 default_display==False riboswitch row (unverified tier OR post-hoc hidden weak class); union with has_layerB_riboswitch_default_display equals exact 238,086 riboswitch families.",
            "contains_blended_scores": False,
            "v96_unique_fams_any_default_display": v96_any_disp,
            "v961_unique_fams_any_default_display": v961_any_disp,
            "delta_newly_shown_fams_via_riboswitch_only": newly_shown_fams_only_via_ribo,
            "has_layerB_riboswitch_default_display_true": sum(new_ribo_disp),
            "has_layerB_riboswitch_unverified_true": sum(new_ribo_unv),
            "pillars_present_dist": dict(sorted(Counter(v96_npres).items())),
            "pillars_default_display_dist": dict(sorted(Counter(new_ndisp).items())),
        },
        "source_inputs_verified": {
            "c1_riboswitch_tiers.parquet": SRC_C1_TIERS_SHA,
            "c1_members_vs_sprot.parquet": SRC_C1_SPROT_SHA,
        },
    }
    ver_p = V961_REL / "v961_release_verification.json"
    ver_p.write_text(json.dumps(ver_doc, indent=2) + "\n")
    print(json.dumps(ver_doc, indent=2), flush=True)


def mode_finalize(notes_src: Path) -> None:
    t0 = time.time()
    assert notes_src.exists(), f"Missing release notes: {notes_src}"
    assert_v96_untouched()

    # Verify all 5 parquets in release_v9.6.1/ match v961_release_verification.json!
    ver = json.loads((V961_REL / "v961_release_verification.json").read_text())
    for fn, info in ver["carry_over_tables_verified_bit_for_bit"].items():
        assert sha256_file(V961_REL / fn) == info["sha256"] == V96_FROZEN_SHAS[fn]
    assert sha256_file(V961_REL / "v96_layerB_riboswitch_207k.parquet") == ver["riboswitch_table"]["sha256"]
    assert sha256_file(V961_REL / "v96_layerB_summary_by_family.parquet") == ver["summary_index"]["sha256"]

    # Copy RELEASE_NOTES.md into release_v9.6.1/
    dst_notes = V961_REL / "RELEASE_NOTES.md"
    shutil.copy2(notes_src, dst_notes)
    assert sha256_file(dst_notes) == sha256_file(notes_src)

    # Write & self-verify MANIFEST.sha256
    file_info = write_manifest()

    # Cross-check Swiss-Prot >=90% relative coverage on remaining default_display==True rows!
    t_rb = pq.read_table(V961_REL / "v96_layerB_riboswitch_207k.parquet", columns=["fam_id", "display_tier", "default_display"])
    sprot_fams = set(pq.read_table(SRC_C1_SPROT_PQ, columns=["fam_id"])["fam_id"].to_pylist())
    t1_sh = {f for f, t, d in zip(t_rb["fam_id"].to_pylist(), t_rb["display_tier"].to_pylist(), t_rb["default_display"].to_pylist()) if t == "tier1" and d}
    t2_sh = {f for f, t, d in zip(t_rb["fam_id"].to_pylist(), t_rb["display_tier"].to_pylist(), t_rb["default_display"].to_pylist()) if t == "tier2" and d}
    sh_fams = t1_sh | t2_sh
    sprot_overlap_check = {
        "shown_with_sprot90": len(sh_fams & sprot_fams),
        "shown_total": len(sh_fams),
        "tier1_shown_with_sprot90": len(t1_sh & sprot_fams),
        "tier1_shown_total": len(t1_sh),
        "tier2_shown_with_sprot90": len(t2_sh & sprot_fams),
        "tier2_shown_total": len(t2_sh),
        "shown_without_sprot90": len(sh_fams - sprot_fams),
    }

    # Pack finished v961_* logs from scratch into a new archive (never overwrite prior logs_v961_release.tar.gz!)
    running_jid = os.environ.get("SLURM_JOB_ID", "")
    LOGS_DST.mkdir(parents=True, exist_ok=True)
    v961_logs = sorted(
        p for p in LOGS_SRC.glob("v961_*")
        if p.is_file() and (not running_jid or f"_{running_jid}." not in p.name)
    )
    log_tar = LOGS_DST / (f"logs_v961_release_{running_jid}.tar.gz" if (LOGS_DST / "logs_v961_release.tar.gz").exists() else "logs_v961_release.tar.gz")
    if v961_logs:
        with tarfile.open(log_tar, "w:gz") as tf:
            for lf in v961_logs:
                tf.add(lf, arcname=lf.name)
        with tarfile.open(log_tar, "r:gz") as tf:
            assert sorted(m.name for m in tf.getmembers() if m.isfile()) == sorted(lf.name for lf in v961_logs)
        for lf in v961_logs:
            lf.unlink()

    assert_v96_untouched()
    print(json.dumps({
        "status": "V961_FINALIZED_WITH_MANIFEST",
        "wall_seconds": round(time.time() - t0, 2),
        "release_dir": str(V961_REL),
        "v96_release_verified_untouched": True,
        "sprot_overlap_check": sprot_overlap_check,
        "packed_logs": {
            "path": str(log_tar) if v961_logs else "",
            "n_files": len(v961_logs),
            "sha256": sha256_file(log_tar) if (v961_logs and log_tar.exists()) else "",
        },
        "all_release_files": file_info,
    }, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--finalize-notes", default="", help="Path to GSPA_v961_RELEASE_NOTES.md to copy & write MANIFEST.sha256.")
    args = ap.parse_args()
    if args.finalize_notes:
        mode_finalize(Path(args.finalize_notes))
    else:
        mode_build()


if __name__ == "__main__":
    main()
