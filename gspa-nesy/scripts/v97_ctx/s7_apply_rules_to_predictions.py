#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S7 Standalone Frozen Rule Applicator (`s7_apply_rules_to_predictions.py`).

Pure external-rule evaluator designed to be frozen and handed to the scorer for ONE single-shot
evaluation on the v9.5 held-out prokaryotic protein audit (and reused identically on the v9.5 catalog!).
ZERO contact with GSPA predictions or any held-out dataset during rule design.

Supports BOTH:
  - GTDB taxonomy strings (domain, phylum_norm, class_gtdb, order_gtdb, family_gtdb) -> catalog mode
  - NCBI TaxID (integer) resolved via NCBI lineage table / TaxID-to-clade mapping -> held-out protein mode

Runs 3 exact arms through the exact same rule engine:
  1. real
  2. wrong_lineage_control (permutes taxon assignments across proteins/genomes deterministically,
     preserving exact taxon frequency distribution!)
  3. label_permuted (replaces each rule's GO term set with aspect- and IA-matched random prokaryotic GO terms)
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import random
from collections import defaultdict
from pathlib import Path

# Established prokaryotic NCBI TaxID roots for our 7 frozen sub-domain rules
# (strictly textbook NCBI Taxonomy IDs; zero derivation from GSPA or held-out data):
NCBI_CLADE_ROOTS = {
    "d__Bacteria": 2,
    "d__Archaea": 2157,
    "p__Cyanobacteriota": 1117,
    "p__Bacillota": 1239,            # Firmicutes / Bacillota
    "p__Actinomycetota": 201174,     # Actinobacteria / Actinomycetota
    "o__Mycobacteriales": 85007,     # Corynebacteriales / Mycobacteriales (mycomembrane diderm exception; Hoffmann 2008 PNAS)
    "p__Mycoplasmatota": 544448,     # Tenericutes / Mycoplasmatota
    "c__Mollicutes": 31969,
    "o__Mycoplasmatales": 2085,
    "f__Mycoplasmataceae": 2092,
    # Documented diderm exceptions inside Bacillota (Antunes 2016, Taib 2020, Megrian 2020):
    "c__Negativicutes": 909932,
    "o__Halanaerobiales": 53433,     # Halanaerobiia / Halanaerobiales
    "c__Limnochordia": 1737404,
    "c__Dethiobacteria": 2916638,
    "f__Moorellaceae": 186801,       # Moorellia / Thermoanaerobacterales diderms
    "g__Moorella": 44260,
    # Documented methanogenic archaeal phyla/classes (Borrel 2019, Evans 2019):
    "p__Euryarchaeota": 28890,       # NCBI umbrella containing Methanobacteriota, Halobacteriota, Thermoplasmatota
    "p__Methanobacteriota": 28890,
    "p__Thermoproteota": 28889,      # Crenarchaeota/Thermoproteota (incl. Verstraetearchaeota/Korarchaeia)
    "c__Methanobacteria": 183925,
    "c__Methanococci": 183939,
    "c__Methanomicrobia": 224756,
    "c__Methanopyri": 183980,
    "o__Methanomassiliicoccales": 1577788,
    "c__Methanonatronarchaeia": 2107708,
}

# GTDB diderm exception classes inside Bacillota (Antunes 2016, Taib 2020, Megrian 2020, plus c__UBA4882)
GTDB_BACILLOTA_DIDERM_EXCEPTIONS = {
    "c__Negativicutes", "c__Halanaerobiia", "c__Limnochordia", "c__UBA4882",
    "c__Dethiobacteria", "c__Moorellia", "c__Desulfitobacteriia",
}

GTDB_METHANOGEN_PHYLA = {
    "p__Methanobacteriota", "p__Methanobacteriota_A", "p__Methanobacteriota_B",
    "p__Halobacteriota", "p__Thermoplasmatota", "p__Thermoproteota",
}


def load_rules_tsv(rules_tsv: Path) -> dict[str, dict]:
    """Load frozen s7_rules_table.tsv into rule_id -> {rule_family, source_provenance, constraint_type, go_terms}."""
    rules: dict[str, dict] = {}
    with open(rules_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rid = r["rule_id"]
            if rid not in rules:
                rules[rid] = {
                    "rule_id": rid,
                    "rule_family": r["rule_family"],
                    "source_provenance": r["source_provenance"],
                    "constraint_type": r["constraint_type"],
                    "taxon_scope": r["taxon_scope"],
                    "go_terms": set(),
                    "go_meta": {},
                }
            gid = r["go_id"]
            rules[rid]["go_terms"].add(gid)
            rules[rid]["go_meta"][gid] = {"aspect": r["go_aspect"], "ia": float(r["go_ia"])}
    return rules


def build_label_permuted_rules(
    rules: dict[str, dict],
    all_go_aspect: dict[str, str],
    all_go_ia: dict[str, float],
    seed: int = 2026121177,
) -> dict[str, dict]:
    """Replace each rule's GO term set with aspect- and IA-bin-matched random GO terms."""
    rng = random.Random(seed)
    pools: dict[tuple[str, int], list[str]] = defaultdict(list)
    for gid, asp in sorted(all_go_aspect.items()):
        if asp not in ("MF", "BP", "CC"):
            continue
        ia = all_go_ia.get(gid, 0.0)
        ia_bin = 0 if ia < 1.0 else (1 if ia < 3.0 else (2 if ia < 6.0 else 3))
        pools[(asp, ia_bin)].append(gid)

    perm_rules: dict[str, dict] = {}
    for rid, info in sorted(rules.items()):
        new_terms: set[str] = set()
        new_meta: dict[str, dict] = {}
        for gid in sorted(info["go_terms"]):
            meta = info["go_meta"][gid]
            asp = meta["aspect"]
            ia = meta["ia"]
            ia_bin = 0 if ia < 1.0 else (1 if ia < 3.0 else (2 if ia < 6.0 else 3))
            pool = pools.get((asp, ia_bin)) or pools.get((asp, 1)) or []
            if not pool:
                continue
            for _ in range(50):
                cand = rng.choice(pool)
                if cand not in info["go_terms"] and cand not in new_terms:
                    new_terms.add(cand)
                    new_meta[cand] = {"aspect": asp, "ia": all_go_ia.get(cand, 0.0)}
                    break
        perm_rules[rid] = dict(info, go_terms=new_terms, go_meta=new_meta)
    return perm_rules


def is_forbidden_gtdb(
    rule_id: str,
    domain: str,
    phylum_norm: str,
    class_gtdb: str,
    order_gtdb: str,
    family_gtdb: str,
) -> bool:
    """Returns True iff rule_id forbids its GO terms in the given GTDB lineage."""
    if rule_id in ("OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117", "OFFICIAL_ONLY_IN_TAXON_NCBITaxon_Union_0000002", "TRAIT_OXYGENIC_PHOTO_CYANOBACT_ONLY"):
        # Only in Cyanobacteriota (forbids all non-Cyanobacteriota prokaryotes with known phylum)
        if not phylum_norm or phylum_norm == "p__Unclassified":
            return False
        return phylum_norm != "p__Cyanobacteriota"

    if rule_id == "TRAIT_MONODERM_NO_LPS":
        # LPS is absent in ALL monoderm bacteria AND all Actinomycetota (even o__Mycobacteriales mycomembrane lacks LPS!)
        if domain != "d__Bacteria":
            return False
        if phylum_norm == "p__Actinomycetota" or phylum_norm == "p__Mycoplasmatota":
            return True
        if phylum_norm == "p__Bacillota":
            return class_gtdb not in GTDB_BACILLOTA_DIDERM_EXCEPTIONS
        if order_gtdb == "o__Mycoplasmatales" or family_gtdb == "f__Mycoplasmataceae":
            return True
        return False

    if rule_id == "TRAIT_MONODERM_NO_OUTER_MEMBRANE":
        # Cell outer membrane is absent in monoderm bacteria EXCEPT o__Mycobacteriales (mycomembrane!) and diderm Bacillota!
        if domain != "d__Bacteria":
            return False
        if phylum_norm == "p__Actinomycetota":
            return order_gtdb != "o__Mycobacteriales"
        if phylum_norm == "p__Mycoplasmatota":
            return True
        if phylum_norm == "p__Bacillota":
            return class_gtdb not in GTDB_BACILLOTA_DIDERM_EXCEPTIONS
        if order_gtdb == "o__Mycoplasmatales" or family_gtdb == "f__Mycoplasmataceae":
            return True
        return False

    if rule_id == "TRAIT_ENDOSPORE_BACILLOTA_ONLY":
        # Strictly bacterial endospore terms: only in p__Bacillota
        if not phylum_norm or phylum_norm == "p__Unclassified":
            return False
        return phylum_norm != "p__Bacillota"

    if rule_id == "TRAIT_WALL_LESS_MOLLICUTES_NO_PG":
        # Strictly wall-less Mollicutes / Mycoplasmatales (sub-domain within Bacteria!)
        return (
            order_gtdb == "o__Mycoplasmatales"
            or family_gtdb == "f__Mycoplasmataceae"
            or phylum_norm == "p__Mycoplasmatota"
            or class_gtdb == "c__Mollicutes"
        )

    if rule_id == "TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY":
        # Methanogenesis: never in Bacteria and never in strictly non-methanogenic archaeal phyla
        if not phylum_norm or phylum_norm == "p__Unclassified":
            return False
        if domain == "d__Bacteria":
            return True
        return phylum_norm not in GTDB_METHANOGEN_PHYLA

    return False


def is_forbidden_ncbi_lineage(rule_id: str, lineage_taxids: set[int]) -> bool:
    """Returns True iff rule_id forbids its GO terms given the full set of NCBI ancestor TaxIDs of a protein/organism."""
    if not lineage_taxids:
        return False
    is_bact = 2 in lineage_taxids
    is_arc = 2157 in lineage_taxids
    if not (is_bact or is_arc):
        return False

    if rule_id in ("OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117", "OFFICIAL_ONLY_IN_TAXON_NCBITaxon_Union_0000002", "TRAIT_OXYGENIC_PHOTO_CYANOBACT_ONLY"):
        return 1117 not in lineage_taxids

    if rule_id == "TRAIT_MONODERM_NO_LPS":
        if not is_bact:
            return False
        if 201174 in lineage_taxids or 544448 in lineage_taxids or 31969 in lineage_taxids or 2085 in lineage_taxids:
            return True
        if 1239 in lineage_taxids:
            diderm_exc = {909932, 53433, 1737404, 2916638, 186801, 44260}
            return not bool(lineage_taxids & diderm_exc)
        return False

    if rule_id == "TRAIT_MONODERM_NO_OUTER_MEMBRANE":
        if not is_bact:
            return False
        if 201174 in lineage_taxids:
            # Exempt o__Mycobacteriales / Corynebacteriales (NCBI 85007: Mycobacterium, Corynebacterium, Nocardia mycomembrane)
            return 85007 not in lineage_taxids
        if 544448 in lineage_taxids or 31969 in lineage_taxids or 2085 in lineage_taxids:
            return True
        if 1239 in lineage_taxids:
            diderm_exc = {909932, 53433, 1737404, 2916638, 186801, 44260}
            return not bool(lineage_taxids & diderm_exc)
        return False

    if rule_id == "TRAIT_ENDOSPORE_BACILLOTA_ONLY":
        return 1239 not in lineage_taxids

    if rule_id == "TRAIT_WALL_LESS_MOLLICUTES_NO_PG":
        return bool(lineage_taxids & {31969, 2085, 2092, 544448})

    if rule_id == "TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY":
        if is_bact:
            return True
        # Within Archaea: allowed in Euryarchaeota/Thermoproteota (where methanogenesis is documented),
        # forbidden in strictly non-methanogen archaeal phyla (Nanoarchaeota 192989, Asgardarchaeota 1935183, DPANN)
        return not bool(lineage_taxids & {28890, 28889, 183925, 183939, 224756, 183980, 1577788, 2107708})

    return False


def apply_rules_to_ncbi_predictions(
    rules_tsv: Path,
    preds_tsv: Path,
    lineage_tsv: Path,
    out_tsv: Path,
    go_obo_gz: Path | None = None,
    ia_tsv: Path | None = None,
    prob_threshold: float = 0.50,
    seed: int = 2026121177,
) -> dict:
    """Standalone CLI entrypoint for the scorer to run ONCE on any NCBI-TaxID-keyed prediction table.

    Input `preds_tsv`: tab-separated with columns `protein_id, taxon_id, go_id, aspect, prob`.
    Input `lineage_tsv`: tab-separated with columns `taxon_id, lineage_taxids` (comma/semicolon-separated ints).
    Outputs `out_tsv` with every flagged/removed call across all 3 arms (`real`, `wrong_lineage_control`, `label_permuted`).
    """
    rules = load_rules_tsv(rules_tsv)
    tax_to_lin: dict[int, set[int]] = {}
    with open(lineage_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tid = int(r["taxon_id"])
            toks = [int(x) for x in r["lineage_taxids"].replace(";", ",").split(",") if x.strip().isdigit()]
            toks.append(tid)
            tax_to_lin[tid] = set(toks)

    # Load all predictions >= prob_threshold
    preds = []
    prot_taxa: dict[str, int] = {}
    with open(preds_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            p = float(r["prob"])
            if p < prob_threshold:
                continue
            pid = r["protein_id"]
            tid = int(r["taxon_id"])
            prot_taxa[pid] = tid
            preds.append((pid, tid, r["go_id"], r["aspect"], p))

    # Build deterministic wrong_lineage_control: permute taxon_id across distinct proteins
    rng = random.Random(seed)
    pids = sorted(prot_taxa.keys())
    orig_tids = [prot_taxa[p] for p in pids]
    perm_tids = orig_tids[:]
    rng.shuffle(perm_tids)
    prot_perm_tax = dict(zip(pids, perm_tids))

    # Optional label_permuted rules if go_obo_gz & ia_tsv provided
    perm_rules = {}
    if go_obo_gz and ia_tsv:
        all_asp: dict[str, str] = {}
        cur_id = cur_ns = ""
        cur_obs = False
        with gzip.open(go_obo_gz, "rt", encoding="utf-8") as f:
            for raw in f:
                line = raw.strip()
                if line == "[Term]":
                    if cur_id and not cur_obs and cur_ns:
                        all_asp[cur_id] = cur_ns
                    cur_id = cur_ns = ""
                    cur_obs = False
                elif line.startswith("id: "):
                    cur_id = line[4:].strip()
                elif line.startswith("namespace: "):
                    cur_ns = {"molecular_function": "MF", "biological_process": "BP", "cellular_component": "CC"}.get(line[11:].strip(), "")
                elif line == "is_obsolete: true":
                    cur_obs = True
            if cur_id and not cur_obs and cur_ns:
                all_asp[cur_id] = cur_ns
        all_ia: dict[str, float] = {}
        with open(ia_tsv) as f:
            for line in f:
                ps = line.strip().split("\t")
                if len(ps) >= 2:
                    try:
                        all_ia[ps[0]] = float(ps[1])
                    except ValueError:
                        pass
        perm_rules = build_label_permuted_rules(rules, all_asp, all_ia, seed=seed)

    def build_go_index(rdict: dict[str, dict]) -> dict[str, list[str]]:
        idx: dict[str, list[str]] = defaultdict(list)
        for rid, info in rdict.items():
            for g in info["go_terms"]:
                idx[g].append(rid)
        return idx

    go_idx_real = build_go_index(rules)
    go_idx_perm = build_go_index(perm_rules) if perm_rules else {}

    counts: dict[str, int] = defaultdict(int)
    with open(out_tsv, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["arm", "protein_id", "taxon_id", "rule_id", "rule_family", "source_provenance", "go_id", "go_aspect", "prob"])
        for arm_name, use_perm_tax, rdict, gidx in [
            ("real", False, rules, go_idx_real),
            ("wrong_lineage_control", True, rules, go_idx_real),
            ("label_permuted", False, perm_rules, go_idx_perm),
        ]:
            if not rdict:
                continue
            for pid, tid, gid, asp, prob in preds:
                rids = gidx.get(gid)
                if not rids:
                    continue
                eff_tid = prot_perm_tax[pid] if use_perm_tax else tid
                lin = tax_to_lin.get(eff_tid, set())
                for rid in rids:
                    if is_forbidden_ncbi_lineage(rid, lin):
                        info = rdict[rid]
                        w.writerow([arm_name, pid, eff_tid, rid, info["rule_family"], info["source_provenance"], gid, asp, f"{prob:.6f}"])
                        counts[f"{arm_name}|{asp}"] += 1
                        counts[f"{arm_name}|ALL"] += 1
    return dict(counts)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rules-tsv", required=True, type=Path)
    ap.add_argument("--preds-tsv", required=True, type=Path)
    ap.add_argument("--lineage-tsv", required=True, type=Path)
    ap.add_argument("--out-tsv", required=True, type=Path)
    ap.add_argument("--go-obo-gz", type=Path, default=None)
    ap.add_argument("--ia-tsv", type=Path, default=None)
    ap.add_argument("--prob-threshold", type=float, default=0.50)
    ap.add_argument("--seed", type=int, default=2026121177)
    a = ap.parse_args()
    res = apply_rules_to_ncbi_predictions(
        a.rules_tsv, a.preds_tsv, a.lineage_tsv, a.out_tsv, a.go_obo_gz, a.ia_tsv, a.prob_threshold, a.seed
    )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
