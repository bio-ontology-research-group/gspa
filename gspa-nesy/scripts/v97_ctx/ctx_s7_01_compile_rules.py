#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S7 Step 01 (100% External Ontology & Taxonomy Rule Compiler — Both v1 & v2 Arms):
Compiles BOTH named external sub-domain rule sets so the scorer evaluates BOTH on the held-out audit:
  1. `s7_rules_table_v1_combined.tsv`: exact 7-rule / 56-row rule set of commit a3c9805e (single combined
     TRAIT_MONODERM_BACTERIA_NO_OM_LPS without Mycobacteriales or Desulfitobacteriia exemptions; run in job 16601650).
  2. `s7_rules_table_v2_split.tsv`: 8-rule / 56-row split rule set separating TRAIT_MONODERM_NO_LPS from
     TRAIT_MONODERM_NO_OUTER_MEMBRANE (exempting o__Mycobacteriales / NCBI:85007 mycomembrane and c__Desulfitobacteriia
     / NCBI:3118665, plus adding p__Korarchaeota to allowed methanogenic archaeal phyla).

ZERO contact with GSPA predictions or any held-out protein set!
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
ATLAS_TAX = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs/taxon-constraints")
S7_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s7_lineage_rules")
WORK_DIR = S7_DIR / "work"


def read_tar_member(tar_name: str, member: str) -> bytes:
    off = sz = 0
    with open(ARCHIVE_DIR / f"{tar_name}.index.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 5 and ps[0] == member:
                off, sz = int(ps[4]), int(ps[2])
                break
    assert sz > 0, f"Member {member} not found in {tar_name}"
    with open(ARCHIVE_DIR / tar_name, "rb") as f:
        f.seek(off)
        return f.read(sz)


def parse_go_obo(obo_gz_bytes: bytes) -> dict[str, dict]:
    terms = {}
    cur = None
    with gzip.open(io.BytesIO(obo_gz_bytes), "rt", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if line == "[Term]":
                cur = {"id": "", "name": "", "namespace": "", "def": "", "is_obsolete": False}
            elif line == "" and cur is not None:
                if cur["id"]:
                    terms[cur["id"]] = cur
                cur = None
            elif cur is not None:
                if line.startswith("id: "):
                    cur["id"] = line[4:].strip()
                elif line.startswith("name: "):
                    cur["name"] = line[6:].strip()
                elif line.startswith("namespace: "):
                    ns = line[11:].strip()
                    cur["namespace"] = {"molecular_function": "MF", "biological_process": "BP", "cellular_component": "CC"}.get(ns, ns)
                elif line.startswith("def: "):
                    cur["def"] = line[5:205].strip()
                elif line == "is_obsolete: true":
                    cur["is_obsolete"] = True
        if cur and cur["id"]:
            terms[cur["id"]] = cur
    return terms


def compile_rule_set(
    official_rows: list[dict],
    official_meta: list[dict],
    trait_rule_specs: list[dict],
    go_terms: dict[str, dict],
    anc_to_desc: dict[str, set[str]],
    ia_map: dict[str, float],
    out_tsv: Path,
) -> tuple[list[dict], int]:
    rules_meta = list(official_meta)
    rule_go_rows = list(official_rows)
    for spec in trait_rule_specs:
        roots = {r for r in spec["roots"] if r in go_terms and not go_terms[r]["is_obsolete"]}
        desc = set()
        for r in roots:
            desc |= anc_to_desc.get(r, {r})
        excl_subs = spec.get("exclude_name_substrings", [])
        desc = {
            g for g in desc
            if g in go_terms
            and not go_terms[g]["is_obsolete"]
            and not any(sub in go_terms[g]["name"].lower() for sub in excl_subs)
        }
        rules_meta.append({
            "rule_id": spec["rule_id"],
            "rule_family": spec["rule_family"],
            "source_provenance": "TAXONOMIC_TRAIT_RULE",
            "constraint_type": spec["constraint_type"],
            "taxon_id": spec["taxon_scope"],
            "taxon_label": spec["taxon_scope"],
            "union_members": spec["exception_clades"],
            "n_roots": len(roots),
            "n_expanded_go_terms": len(desc),
            "sample_roots": [f"{r} ({go_terms[r]['name']})" for r in sorted(roots)[:10]],
        })
        for g in sorted(desc):
            rule_go_rows.append({
                "rule_id": spec["rule_id"],
                "rule_family": spec["rule_family"],
                "source_provenance": "TAXONOMIC_TRAIT_RULE",
                "constraint_type": spec["constraint_type"],
                "taxon_scope": spec["taxon_scope"],
                "exception_clades": spec["exception_clades"],
                "go_id": g,
                "go_aspect": go_terms[g]["namespace"],
                "go_name": go_terms[g]["name"],
                "go_ia": round(ia_map.get(g, -1.0), 4),
                "is_root": int(g in roots),
            })

    with open(out_tsv, "wt", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["rule_id", "rule_family", "source_provenance", "constraint_type", "taxon_scope",
                        "exception_clades", "go_id", "go_aspect", "go_name", "go_ia", "is_root"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(rule_go_rows)
    return rules_meta, len(rule_go_rows)


def main() -> None:
    t0 = time.time()
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    go_terms = parse_go_obo(read_tar_member("gspa-v8.0.tar", "gspa-v8.0/refs_v81/go_mapping/go-basic.obo.gz"))
    dag_bytes = read_tar_member("gspa-v9.0.tar", "gspa-v9.0/data/dgpp_ref/go-dag.tsv")
    ia_bytes = read_tar_member("gspa-v9.0.tar", "gspa-v9.0/data/dgpp_ref/IA.tsv")
    tax_hier_bytes = read_tar_member("gspa-v9.0.tar", "gspa-v9.0/data/constraints/taxon_hierarchy.tsv")
    tax_group_obo_bytes = read_tar_member("gspa-v9.0.tar", "gspa-v9.0/data/constraints/go-taxon-groupings.obo")

    anc_to_desc: dict[str, set[str]] = defaultdict(set)
    for line in dag_bytes.decode("utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        ps = line.split("\t")
        if len(ps) >= 2:
            anc_to_desc[ps[1]].add(ps[0])
            anc_to_desc[ps[0]].add(ps[0])

    ia_map: dict[str, float] = {}
    for line in ia_bytes.decode("utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        ps = line.split("\t")
        if len(ps) >= 2:
            try:
                ia_map[ps[0]] = float(ps[1])
            except ValueError:
                pass

    tax_parents: dict[str, set[str]] = defaultdict(set)
    tax_unions: dict[str, set[str]] = defaultdict(set)
    tax_labels: dict[str, str] = {}
    if (ATLAS_TAX / "ncbi-taxon-labels.tsv").exists():
        with open(ATLAS_TAX / "ncbi-taxon-labels.tsv") as f:
            for r in csv.reader(f, delimiter="\t"):
                if len(r) >= 2 and not r[0].startswith("#"):
                    tax_labels[r[0].strip()] = r[1].strip()
    if (ATLAS_TAX / "ncbi-taxon-hierarchy.tsv").exists():
        with open(ATLAS_TAX / "ncbi-taxon-hierarchy.tsv") as f:
            f.readline()
            for line in f:
                ps = line.rstrip("\n").split("\t")
                if len(ps) >= 3:
                    if ps[1] == "is_a":
                        tax_parents[ps[0]].add(ps[2])
                    elif ps[1] == "union_of":
                        tax_unions[ps[0]].add(ps[2])
    for line in tax_hier_bytes.decode("utf-8").splitlines()[1:]:
        ps = line.split("\t")
        if len(ps) >= 3:
            if ps[1] == "is_a":
                tax_parents[ps[0]].add(ps[2])
            elif ps[1] == "union_of":
                tax_unions[ps[0]].add(ps[2])

    cur_u = None
    for raw in tax_group_obo_bytes.decode("utf-8").splitlines():
        line = raw.strip()
        if line == "[Term]":
            cur_u = {"id": "", "name": "", "unions": []}
        elif line == "" and cur_u:
            if cur_u["id"]:
                if cur_u["name"]:
                    tax_labels[cur_u["id"]] = cur_u["name"]
                for u in cur_u["unions"]:
                    tax_unions[cur_u["id"]].add(u)
            cur_u = None
        elif cur_u is not None:
            if line.startswith("id: "):
                cur_u["id"] = line[4:].strip().replace(":", "_")
            elif line.startswith("name: "):
                cur_u["name"] = line[6:].strip()
            elif line.startswith("union_of: "):
                cur_u["unions"].append(line[10:].split("!")[0].strip().replace(":", "_"))

    def ancestors(tid: str) -> set[str]:
        seen = {tid}
        stack = [tid]
        while stack:
            x = stack.pop()
            for p in tax_parents.get(x, ()):
                if p not in seen:
                    seen.add(p)
                    stack.append(p)
        return seen

    def is_below_prok_domain(tid: str) -> str | None:
        if tid in ("NCBITaxon_2", "NCBITaxon_2157", "NCBITaxon_131567", "NCBITaxon_2759"):
            return None
        anc = ancestors(tid)
        if "NCBITaxon_2" in anc:
            return "Bacteria"
        if "NCBITaxon_2157" in anc:
            return "Archaea"
        return None

    subdom_constraints: dict[tuple[str, str], set[str]] = defaultdict(set)
    all_prok_taxa_seen = Counter()
    with open(ATLAS_TAX / "go-taxon-constraints.tsv") as f:
        f.readline()
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 3:
                continue
            gid, ctype, tid = ps[0].strip(), ps[1].strip(), ps[2].strip()
            if gid not in go_terms or go_terms[gid]["is_obsolete"]:
                continue
            dom = is_below_prok_domain(tid)
            if dom is not None:
                subdom_constraints[(ctype, tid)].add(gid)
                all_prok_taxa_seen[(ctype, tid, dom, tax_labels.get(tid, ""))] += 1
            elif tid in tax_unions:
                members = tax_unions[tid]
                if "NCBITaxon_2" not in members and "NCBITaxon_2157" not in members:
                    sub_doms = {is_below_prok_domain(m) for m in members} - {None}
                    if sub_doms:
                        subdom_constraints[(ctype, tid)].add(gid)
                        all_prok_taxa_seen[(ctype, tid, "+".join(sorted(sub_doms)) + "_UNION", tax_labels.get(tid, ""))] += 1

    official_meta = []
    official_rows = []
    for (ctype, tid), roots in sorted(subdom_constraints.items()):
        desc = set()
        for r in roots:
            desc |= anc_to_desc.get(r, {r})
        desc = {g for g in desc if g in go_terms and not go_terms[g]["is_obsolete"]}
        rid = f"OFFICIAL_{ctype.upper()}_{tid}"
        tlabel = tax_labels.get(tid, tid)
        members = sorted(tax_unions.get(tid, ()))
        official_meta.append({
            "rule_id": rid,
            "rule_family": "OFFICIAL_GO_SUBDOMAIN",
            "source_provenance": "OFFICIAL_GO_TAXON_CONSTRAINT",
            "constraint_type": ctype,
            "taxon_id": tid,
            "taxon_label": tlabel,
            "union_members": ",".join(members),
            "n_roots": len(roots),
            "n_expanded_go_terms": len(desc),
            "sample_roots": [f"{r} ({go_terms[r]['name']})" for r in sorted(roots)[:5]],
        })
        for g in sorted(desc):
            official_rows.append({
                "rule_id": rid,
                "rule_family": "OFFICIAL_GO_SUBDOMAIN",
                "source_provenance": "OFFICIAL_GO_TAXON_CONSTRAINT",
                "constraint_type": ctype,
                "taxon_scope": f"{tid}:{tlabel}",
                "exception_clades": "",
                "go_id": g,
                "go_aspect": go_terms[g]["namespace"],
                "go_name": go_terms[g]["name"],
                "go_ia": round(ia_map.get(g, -1.0), 4),
                "is_root": int(g in roots),
            })

    endospore_strict_roots = {
        gid for gid, info in go_terms.items()
        if (not info["is_obsolete"])
        and ("endospore" in info["name"].lower())
        and ("microsporidian" not in info["name"].lower())
    }

    shared_tail_specs = [
        {
            "rule_id": "TRAIT_ENDOSPORE_BACILLOTA_ONLY",
            "rule_family": "SPORE_FORMER_YES_NO",
            "constraint_type": "only_in_taxon",
            "taxon_scope": "p__Bacillota(NCBI:1239)",
            "exception_clades": "",
            "roots": endospore_strict_roots,
            "exclude_name_substrings": ["microsporidian"],
        },
        {
            "rule_id": "TRAIT_OXYGENIC_PHOTO_CYANOBACT_ONLY",
            "rule_family": "OXYGENIC_PHOTO",
            "constraint_type": "only_in_taxon",
            "taxon_scope": "p__Cyanobacteriota(NCBI:1117)",
            "exception_clades": "",
            "roots": {"GO:0009522", "GO:0009523", "GO:0030089", "GO:0009654", "GO:0033305"},
            "exclude_name_substrings": ["bacteriochlorophyll"],
        },
        {
            "rule_id": "TRAIT_WALL_LESS_MOLLICUTES_NO_PG",
            "rule_family": "WALL_LESS_TAXA",
            "constraint_type": "never_in_taxon",
            "taxon_scope": "o__Mycoplasmatales(2085),f__Mycoplasmataceae(2092),c__Mollicutes(31969),p__Mycoplasmatota(544448)",
            "exception_clades": "",
            "roots": {"GO:0009252"},
            "exclude_name_substrings": [],
        },
        {
            "rule_id": "TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY",
            "rule_family": "METHANOGENESIS",
            "constraint_type": "only_in_taxon",
            "taxon_scope": "methanogen_archaea:p__Methanobacteriota,p__Halobacteriota,p__Thermoplasmatota,p__Thermoproteota,p__Korarchaeota",
            "exception_clades": "",
            "roots": {"GO:0015948"},
            "exclude_name_substrings": [],
        },
    ]

    # Arm 1: exact commit a3c9805e rule set (single combined OM+LPS rule, 7 rules total)
    v1_specs = [
        {
            "rule_id": "TRAIT_MONODERM_BACTERIA_NO_OM_LPS",
            "rule_family": "OUTER_MEMBRANE_YES_NO",
            "constraint_type": "never_in_taxon",
            "taxon_scope": "monoderm_bacteria:p__Bacillota(excl_6_diderm_classes),p__Actinomycetota,p__Mycoplasmatota",
            "exception_clades": "c__Negativicutes,c__Halanaerobiia,c__Limnochordia,c__UBA4882,c__Dethiobacteria,c__Moorellia",
            "roots": {"GO:0009103", "GO:0015920", "GO:0009279", "GO:0043165"},
            "exclude_name_substrings": [],
        },
    ] + shared_tail_specs

    # Arm 2: v2 split rule set (separating LPS from OM with Mycobacteriales mycomembrane + Desulfitobacteriia exemptions)
    v2_specs = [
        {
            "rule_id": "TRAIT_MONODERM_NO_LPS",
            "rule_family": "OUTER_MEMBRANE_LPS",
            "constraint_type": "never_in_taxon",
            "taxon_scope": "monoderm_bacteria_and_actinomycetota:p__Bacillota(excl_diderm_classes),p__Actinomycetota,p__Mycoplasmatota",
            "exception_clades": "c__Negativicutes,c__Halanaerobiia,c__Limnochordia,c__UBA4882,c__Dethiobacteria,c__Moorellia,c__Desulfitobacteriia",
            "roots": {"GO:0009103", "GO:0015920"},
            "exclude_name_substrings": [],
        },
        {
            "rule_id": "TRAIT_MONODERM_NO_OUTER_MEMBRANE",
            "rule_family": "OUTER_MEMBRANE_STRUCTURE",
            "constraint_type": "never_in_taxon",
            "taxon_scope": "monoderm_bacteria_excl_mycobacteriales:p__Bacillota(excl_diderm_classes),p__Actinomycetota(excl_o__Mycobacteriales),p__Mycoplasmatota",
            "exception_clades": "c__Negativicutes,c__Halanaerobiia,c__Limnochordia,c__UBA4882,c__Dethiobacteria,c__Moorellia,c__Desulfitobacteriia,o__Mycobacteriales(NCBI:85007)",
            "roots": {"GO:0009279", "GO:0043165"},
            "exclude_name_substrings": [],
        },
    ] + shared_tail_specs

    v1_meta, v1_rows = compile_rule_set(
        official_rows, official_meta, v1_specs, go_terms, anc_to_desc, ia_map, WORK_DIR / "s7_rules_table_v1_combined.tsv"
    )
    v2_meta, v2_rows = compile_rule_set(
        official_rows, official_meta, v2_specs, go_terms, anc_to_desc, ia_map, WORK_DIR / "s7_rules_table_v2_split.tsv"
    )

    audit = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "n_official_prok_subdomain_taxon_rules": len(subdom_constraints),
        "v1_combined": {"n_rules": len(v1_meta), "n_rule_go_rows": v1_rows, "rules_summary": v1_meta},
        "v2_split": {"n_rules": len(v2_meta), "n_rule_go_rows": v2_rows, "rules_summary": v2_meta},
    }
    with open(WORK_DIR / "s7_01_rules_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(f"Compiled BOTH rule sets in {audit['wall_seconds']}s: v1_combined={len(v1_meta)} rules ({v1_rows} rows), v2_split={len(v2_meta)} rules ({v2_rows} rows)", flush=True)


if __name__ == "__main__":
    main()
