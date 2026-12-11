#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S7 Step 01 (100% External Ontology & Taxonomy Rule Compiler):
Compiles sub-domain (strictly below Bacteria/Archaea) GO 'only_in_taxon' / 'never_in_taxon' rules
purely from official GO taxon constraints (GO 2025-10) + NCBI taxon hierarchy + GO DAG + established
prokaryotic envelope/endospore/photosynthesis/wall-less/methanogenesis biology.
ZERO contact with GSPA predictions or any held-out protein set!
"""
from __future__ import annotations

import csv
import gzip
import hashlib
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


def main() -> None:
    t0 = time.time()
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load GO OBO, GO DAG, IA.tsv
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

    # 2. Load NCBI taxon hierarchy & labels + GO taxon union groupings
    tax_parents: dict[str, set[str]] = defaultdict(set)
    tax_unions: dict[str, set[str]] = defaultdict(set)
    tax_labels: dict[str, str] = {}

    if (ATLAS_TAX / "ncbi-taxon-labels.tsv").exists():
        with open(ATLAS_TAX / "ncbi-taxon-labels.tsv") as f:
            for r in csv.reader(f, delimiter="\t"):
                if len(r) >= 2 and not r[0].startswith("#"):
                    tax_labels[r[0].strip()] = r[1].strip()

    for p_file in [ATLAS_TAX / "ncbi-taxon-hierarchy.tsv"]:
        if p_file.exists():
            with open(p_file) as f:
                hdr = f.readline()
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

    # Parse go-taxon-groupings.obo for union names & members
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
        """Returns 'Bacteria' or 'Archaea' if tid is strictly below domain, else None."""
        if tid in ("NCBITaxon_2", "NCBITaxon_2157", "NCBITaxon_131567", "NCBITaxon_2759"):
            return None
        anc = ancestors(tid)
        if "NCBITaxon_2" in anc:
            return "Bacteria"
        if "NCBITaxon_2157" in anc:
            return "Archaea"
        return None

    # 3. Audit EVERY official constraint in go-taxon-constraints.tsv touching prokaryotic sub-domains
    c_path = ATLAS_TAX / "go-taxon-constraints.tsv"
    subdom_constraints: dict[tuple[str, str], set[str]] = defaultdict(set)  # (ctype, tax_id) -> set of root GO
    all_prok_taxa_seen = Counter()
    with open(c_path) as f:
        hdr = f.readline()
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
                # Check if union includes at least one sub-domain prokaryotic taxon (and not all of Bacteria/Archaea)
                members = tax_unions[tid]
                if "NCBITaxon_2" not in members and "NCBITaxon_2157" not in members:
                    sub_doms = {is_below_prok_domain(m) for m in members} - {None}
                    if sub_doms:
                        subdom_constraints[(ctype, tid)].add(gid)
                        all_prok_taxa_seen[(ctype, tid, "+".join(sorted(sub_doms)) + "_UNION", tax_labels.get(tid, ""))] += 1

    # 4. Build explicit sub-domain rules table (strictly external ontology + established taxonomy biology)
    # Part A: ALL official GO sub-domain prokaryotic constraints
    rules_meta = []
    rule_go_rows = []

    for (ctype, tid), roots in sorted(subdom_constraints.items()):
        desc = set()
        for r in roots:
            desc |= anc_to_desc.get(r, {r})
        desc = {g for g in desc if g in go_terms and not go_terms[g]["is_obsolete"]}
        rid = f"OFFICIAL_{ctype.upper()}_{tid}"
        tlabel = tax_labels.get(tid, tid)
        members = sorted(tax_unions.get(tid, ()))
        rules_meta.append({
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
            rule_go_rows.append({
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

    # Part B: Established sub-domain taxonomic & cell-envelope / physiology trait rules
    # (100% textbook prokaryotic taxonomy, ZERO derivation from GSPA or held-out proteins!)
    trait_rule_specs = [
        {
            "rule_id": "TRAIT_MONODERM_NO_LPS",
            "rule_family": "OUTER_MEMBRANE_LPS",
            "constraint_type": "never_in_taxon",
            "taxon_scope": "monoderm_bacteria_and_actinomycetota:p__Bacillota(excl_diderm_classes),p__Actinomycetota,p__Mycoplasmatota",
            "exception_clades": "c__Negativicutes,c__Halanaerobiia,c__Limnochordia,c__UBA4882,c__Dethiobacteria,c__Moorellia,c__Desulfitobacteriia",
            # LPS biosynthetic process (GO:0009103) & LPS transport (GO:0015920) — absent in ALL monoderm bacteria
            # AND absent in Actinomycetota (even o__Mycobacteriales mycomembrane lacks lipopolysaccharide!).
            "roots": {"GO:0009103", "GO:0015920"},
            "exclude_name_substrings": [],
        },
        {
            "rule_id": "TRAIT_MONODERM_NO_OUTER_MEMBRANE",
            "rule_family": "OUTER_MEMBRANE_STRUCTURE",
            "constraint_type": "never_in_taxon",
            "taxon_scope": "monoderm_bacteria_excl_mycobacteriales:p__Bacillota(excl_diderm_classes),p__Actinomycetota(excl_o__Mycobacteriales),p__Mycoplasmatota",
            "exception_clades": "c__Negativicutes,c__Halanaerobiia,c__Limnochordia,c__UBA4882,c__Dethiobacteria,c__Moorellia,c__Desulfitobacteriia,o__Mycobacteriales(NCBI:85007)",
            # Cell outer membrane (GO:0009279) & outer membrane assembly (GO:0043165) — explicitly exempts
            # o__Mycobacteriales (Mycobacterium/Corynebacterium/Nocardia mycomembrane; Hoffmann 2008 PNAS, Zuber 2008 JBact)
            # AND diderm Bacillota classes (Antunes 2016, Taib 2020, Megrian 2020)!
            "roots": {"GO:0009279", "GO:0043165"},
            "exclude_name_substrings": [],
        },
        {
            "rule_id": "TRAIT_ENDOSPORE_BACILLOTA_ONLY",
            "rule_family": "SPORE_FORMER_YES_NO",
            "constraint_type": "only_in_taxon",
            "taxon_scope": "p__Bacillota(Firmicutes)",
            "exception_clades": "",
            # Strictly bacterial endospore GO terms (excludes broad GO:0030435 which includes myxospores/exospores
            # in Myxococcota/Actinomycetota, and excludes eukaryotic microsporidian-type endospore GO:0090641!)
            "roots": set(),
            "exclude_name_substrings": ["microsporidian"],
        },
        {
            "rule_id": "TRAIT_OXYGENIC_PHOTO_CYANOBACT_ONLY",
            "rule_family": "OXYGENIC_PHOTO",
            "constraint_type": "only_in_taxon",
            "taxon_scope": "p__Cyanobacteriota",
            "exception_clades": "",
            # Strictly oxygenic photosynthesis: PSI (GO:0009522), PSII (GO:0009523), phycobilisome (GO:0030089),
            # PSII oxygen-evolving complex (GO:0009654), chlorophyll a biosynthesis (GO:0033305).
            # Explicitly excludes GO:0015995 parent and all bacteriochlorophyll terms (anoxygenic phototrophs!).
            "roots": {"GO:0009522", "GO:0009523", "GO:0030089", "GO:0009654", "GO:0033305"},
            "exclude_name_substrings": ["bacteriochlorophyll"],
        },
        {
            "rule_id": "TRAIT_WALL_LESS_MOLLICUTES_NO_PG",
            "rule_family": "WALL_LESS_TAXA",
            "constraint_type": "never_in_taxon",
            "taxon_scope": "o__Mycoplasmatales,f__Mycoplasmataceae,c__Mollicutes",
            "exception_clades": "",
            # Bacterial peptidoglycan biosynthetic process (GO:0009252) — sub-domain rule within Bacteria
            "roots": {"GO:0009252"},
            "exclude_name_substrings": [],
        },
        {
            "rule_id": "TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY",
            "rule_family": "METHANOGENESIS",
            "constraint_type": "only_in_taxon",
            "taxon_scope": "methanogen_archaea_phyla:p__Methanobacteriota,p__Halobacteriota,p__Thermoplasmatota,p__Thermoproteota",
            "exception_clades": "",
            # Methanogenesis (GO:0015948) — never in non-methanogen archaeal phyla or Bacteria
            "roots": {"GO:0015948"},
            "exclude_name_substrings": [],
        },
    ]

    # Auto-populate strictly bacterial endospore GO terms from go-basic.obo.gz (100% ontology definition driven)
    endospore_strict_roots = {
        gid for gid, info in go_terms.items()
        if (not info["is_obsolete"])
        and ("endospore" in info["name"].lower())
        and ("microsporidian" not in info["name"].lower())
    }
    for spec in trait_rule_specs:
        if spec["rule_id"] == "TRAIT_ENDOSPORE_BACILLOTA_ONLY":
            spec["roots"] = endospore_strict_roots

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

    out_tsv = WORK_DIR / "s7_rules_table_draft.tsv"
    with open(out_tsv, "wt", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["rule_id", "rule_family", "source_provenance", "constraint_type", "taxon_scope",
                        "exception_clades", "go_id", "go_aspect", "go_name", "go_ia", "is_root"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(rule_go_rows)

    audit = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "n_official_prok_subdomain_taxon_rules": len(subdom_constraints),
        "official_prok_subdomain_taxa": [
            {"ctype": k[0], "taxon_id": k[1], "domain": k[2], "label": k[3], "n_root_go": v}
            for k, v in all_prok_taxa_seen.most_common()
        ],
        "n_rules_total": len(rules_meta),
        "n_rule_go_rows": len(rule_go_rows),
        "rules_summary": rules_meta,
    }
    with open(WORK_DIR / "s7_01_rules_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(f"Compiled {len(rules_meta)} rules ({len(rule_go_rows)} rule-GO rows) in {audit['wall_seconds']}s", flush=True)
    for rm in rules_meta:
        print(f"  {rm['rule_id']:48s} ({rm['source_provenance']:28s}): {rm['n_roots']:3d} roots -> {rm['n_expanded_go_terms']:4d} GO terms", flush=True)


if __name__ == "__main__":
    main()
