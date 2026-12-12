#!/usr/bin/env python3
"""Read-only audit of every empty module_name in GSPA v9.7 and v9.8 candidate pathway tables.

Checks:
  1. Every distinct KEGG module ID in v97_layerB_pathway_region_kegg.parquet and
     v98_layerB_pathway_region_kegg_pass2.parquet with module_name == ''.
  2. Exact row counts (total & default_display) per missing module in v9.7 and v9.8 (by pass2_class).
  3. Whether each missing module appears in kegg_list_module.tsv, kegg_modules_definitions.json.gz,
     kegg_link_ko_module.tsv, or ONLY in eggnog_mod.
  4. Whether eggnog.db (/project/k10018/sw/db/eggnog-2.1.12/eggnog.db) stores any KEGG module name table.

Outputs a single small JSON + TSV under /scratch/project/k10018/gspa-v3/gspa-v9.7-paper/w1b_modname_audit/
(zero modification to any frozen release or table!).
"""
from __future__ import annotations

import csv
import gzip
import json
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

V97_PW = Path("/project/k10018/gspa-v3/gspa-v9.7/release/v97_layerB_pathway_region_kegg.parquet")
V98_P2 = Path("/project/k10018/gspa-v3/gspa-v9.8/release/v98_layerB_pathway_region_kegg_pass2.parquet")
REFS = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs")
EGGNOG_DB = Path("/project/k10018/sw/db/eggnog-2.1.12/eggnog.db")
OUT_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/w1b_modname_audit")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load local KEGG ref files
    list_mods: dict[str, str] = {}
    with open(REFS / "kegg_list_module.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                list_mods[ps[0].replace("md:", "").strip()] = ps[1].strip()

    link_mods: set[str] = set()
    with open(REFS / "kegg_link_ko_module.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                for p in ps:
                    if p.startswith("md:"):
                        link_mods.add(p.replace("md:", "").strip())
                    elif p.startswith("M") and len(p) == 6 and p[1:].isdigit():
                        link_mods.add(p.strip())

    with gzip.open(REFS / "kegg_modules_definitions.json.gz", "rt") as f:
        defs_raw = json.load(f)
    if isinstance(defs_raw, dict) and "modules" in defs_raw and isinstance(defs_raw["modules"], dict):
        defs_mods = set(defs_raw["modules"].keys())
    elif isinstance(defs_raw, dict):
        defs_mods = set(defs_raw.keys())
    else:
        defs_mods = set()

    # Check eggnog.db schema (read-only)
    eggnog_tables = []
    if EGGNOG_DB.exists():
        con = sqlite3.connect(f"file:{EGGNOG_DB}?mode=ro", uri=True)
        eggnog_tables = [r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
        con.close()

    # 2. Scan v9.7 pathway table
    t97 = pq.read_table(V97_PW, columns=["statement", "module_name", "default_display", "display_tier"])
    v97_all = Counter()
    v97_disp = Counter()
    v97_missing_all = Counter()
    v97_missing_disp = Counter()
    v97_mods_all: set[str] = set()
    v97_mods_missing: set[str] = set()
    for st, mn, dd in zip(t97["statement"].to_pylist(), t97["module_name"].to_pylist(), t97["default_display"].to_pylist()):
        v97_mods_all.add(st)
        v97_all[st] += 1
        if dd:
            v97_disp[st] += 1
        if not mn:
            v97_mods_missing.add(st)
            v97_missing_all[st] += 1
            if dd:
                v97_missing_disp[st] += 1
    del t97

    # 3. Scan v9.8 pass-2 table
    t98 = pq.read_table(V98_P2, columns=["statement", "module_name", "default_display", "pass2_class"])
    v98_all = Counter()
    v98_disp = Counter()
    v98_missing_all = Counter()
    v98_missing_disp = Counter()
    v98_missing_cls: dict[str, Counter] = defaultdict(Counter)
    v98_mods_all: set[str] = set()
    v98_mods_missing: set[str] = set()
    for st, mn, dd, cls in zip(
        t98["statement"].to_pylist(), t98["module_name"].to_pylist(),
        t98["default_display"].to_pylist(), t98["pass2_class"].to_pylist(),
    ):
        v98_mods_all.add(st)
        v98_all[st] += 1
        if dd:
            v98_disp[st] += 1
        if not mn:
            v98_mods_missing.add(st)
            v98_missing_all[st] += 1
            v98_missing_cls[st][cls] += 1
            if dd:
                v98_missing_disp[st] += 1
    del t98

    union_missing = sorted(v97_mods_missing | v98_mods_missing)
    rows = []
    for m in union_missing:
        rows.append({
            "module_id": m,
            "in_kegg_list_module": m in list_mods,
            "in_kegg_modules_defs": m in defs_mods,
            "in_kegg_link_ko_module": m in link_mods,
            "v97_rows_all": v97_missing_all[m],
            "v97_rows_shown": v97_missing_disp[m],
            "v98_rows_all": v98_missing_all[m],
            "v98_rows_shown": v98_missing_disp[m],
            "v98_new_t1": v98_missing_cls[m]["pass2_new_tier1"],
            "v98_upgraded": v98_missing_cls[m]["pass2_upgraded_tier2_to_tier1"],
            "v98_new_t2_hidden": v98_missing_cls[m]["pass2_new_tier2"],
        })

    rows.sort(key=lambda r: (-r["v98_rows_shown"], -r["v97_rows_shown"], r["module_id"]))
    tsv_p = OUT_DIR / "missing_kegg_modules_v97_v98.tsv"
    with open(tsv_p, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Number range distribution of missing modules
    def bucket(m: str) -> str:
        n = int(m[1:])
        if n < 178:
            return "M00001-M00177 (pathway/other)"
        if n <= 360:
            return "M00178-M00360 (retired KEGG structural complexes & functional sets)"
        if n <= 620:
            return "M00361-M00620 (retired KEGG complexes / regulatory / signature)"
        return "M00621+ (signature / drug resistance / other)"

    by_bucket_mods = Counter(bucket(m) for m in union_missing)
    by_bucket_v98_shown = Counter()
    by_bucket_v97_shown = Counter()
    for r in rows:
        b = bucket(r["module_id"])
        by_bucket_v98_shown[b] += r["v98_rows_shown"]
        by_bucket_v97_shown[b] += r["v97_rows_shown"]

    summary = {
        "kegg_list_module_count": len(list_mods),
        "kegg_modules_defs_count": len(defs_mods),
        "kegg_link_ko_module_distinct_mods": len(link_mods),
        "eggnog_db_tables": eggnog_tables,
        "v97_distinct_mods_total": len(v97_mods_all),
        "v97_distinct_mods_missing_name": len(v97_mods_missing),
        "v97_missing_rows_all": sum(v97_missing_all.values()),
        "v97_missing_rows_shown": sum(v97_missing_disp.values()),
        "v98_distinct_mods_total": len(v98_mods_all),
        "v98_distinct_mods_missing_name": len(v98_mods_missing),
        "v98_missing_rows_all": sum(v98_missing_all.values()),
        "v98_missing_rows_shown": sum(v98_missing_disp.values()),
        "union_distinct_mods_missing_name": len(union_missing),
        "missing_mods_present_in_kegg_list_module": sum(1 for m in union_missing if m in list_mods),
        "missing_mods_present_in_kegg_modules_defs": sum(1 for m in union_missing if m in defs_mods),
        "missing_mods_present_in_kegg_link_ko_module": sum(1 for m in union_missing if m in link_mods),
        "missing_by_id_range_distinct_mods": dict(sorted(by_bucket_mods.items())),
        "missing_by_id_range_v97_shown_rows": dict(sorted(by_bucket_v97_shown.items())),
        "missing_by_id_range_v98_shown_rows": dict(sorted(by_bucket_v98_shown.items())),
        "top_30_missing_by_v98_shown": rows[:30],
    }
    (OUT_DIR / "missing_kegg_modules_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
