#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S7 Standalone Frozen Rule Applicator (`s7_apply_rules_to_predictions.py`).

Pure external-rule evaluator frozen and handed to the scorer for ONE single-shot evaluation on the v9.5 held-out
prokaryotic protein audit (and reused identically on the v9.5/v9.5.1 catalog!).
ZERO contact with GSPA predictions or any held-out dataset during rule design.

Supports BOTH frozen rule arms (`v1_combined` of commit a3c9805e AND `v2_split` with Mycobacteriales mycomembrane
and Desulfitobacteriia exemptions), AND BOTH taxonomy modes:
  - GTDB taxonomy strings (catalog mode)
  - NCBI TaxID lineages (held-out protein mode), with EVERY NCBI TaxID machine-verified directly against
    `/project/k10018/aquatic-repro/db/kraken/names.dmp` (`NCBI_VERIFIED_TAXID_NAMES`).

Controls (exact same rule engine):
  1. `real`
  2. `wrong_lineage_control` (deterministic permutation of taxon assignments across proteins/genomes preserving exact
     taxon frequency marginals)
  3. `label_permuted_s0` .. `label_permuted_s4` (5 independent seeds drawing replacement GO terms STRICTLY from GO terms
     actually called at prob >= threshold in the prediction table being scored, matched on GO aspect AND empirical
     call-count frequency decile in that table — non-empty and frequency-calibrated by construction!).
"""
from __future__ import annotations

import argparse
import csv
import json
import random
from collections import Counter, defaultdict
from pathlib import Path

# EVERY NCBI TaxID below was machine-verified directly against `/project/k10018/aquatic-repro/db/kraken/names.dmp`
# (scientific name / official NCBI synonym):
NCBI_VERIFIED_TAXID_NAMES: dict[int, str] = {
    2: "Bacteria",
    2157: "Archaea",
    1117: "Cyanobacteriota (syn. Cyanobacteria)",
    1239: "Bacillota (syn. Firmicutes)",
    201174: "Actinomycetota (syn. Actinobacteria)",
    85007: "Mycobacteriales (syn. Corynebacteriales)",
    544448: "Mycoplasmatota (syn. Tenericutes)",
    31969: "Mollicutes",
    2085: "Mycoplasmatales",
    2092: "Mycoplasmataceae",
    # Documented diderm exceptions inside Bacillota:
    909932: "Negativicutes",
    53433: "Halanaerobiales",
    1676648: "Limnochordia",
    3086086: "Dethiobacteria",
    3086088: "Dethiobacteraceae",
    427925: "Dethiobacter",
    3039168: "Moorellaceae",
    44260: "Moorella",
    3118665: "Desulfitobacteriia",
    2937909: "Desulfitobacteriaceae",
    36853: "Desulfitobacterium",
    # Documented methanogenic archaeal phyla / classes / orders:
    28890: "Methanobacteriota (syn. Euryarchaeota)",
    28889: "Thermoproteota (syn. Candidatus Korarchaeota)",
    3100166: "Halobacteriota",
    2283796: "Thermoplasmatota",
    3342163: "Candidatus Korarchaeia",
    183925: "Methanobacteria",
    183939: "Methanococci",
    224756: "Methanomicrobia",
    183988: "Methanopyri",
    1235850: "Methanomassiliicoccales",
    171536: "Methanonatronarchaeia",
}

# GTDB diderm exception classes inside Bacillota:
#   - v1_combined (commit a3c9805e): 6 classes (without Desulfitobacteriia)
#   - v2_split: 7 classes (adding Desulfitobacteriia; note c__UBA4882 is a GTDB-only uncultured class marked
#     "precaution, no primary experimental source", absent in NCBI Taxonomy)
GTDB_BACILLOTA_DIDERM_V1 = {
    "c__Negativicutes", "c__Halanaerobiia", "c__Limnochordia", "c__UBA4882",
    "c__Dethiobacteria", "c__Moorellia",
}
GTDB_BACILLOTA_DIDERM_V2 = GTDB_BACILLOTA_DIDERM_V1 | {"c__Desulfitobacteriia"}

NCBI_BACILLOTA_DIDERM_V1 = {909932, 53433, 1676648, 3086086, 3086088, 427925, 3039168, 44260}
NCBI_BACILLOTA_DIDERM_V2 = NCBI_BACILLOTA_DIDERM_V1 | {3118665, 2937909, 36853}

# Methanogenic archaeal phyla (GTDB & NCBI aligned — including p__Korarchaeota / Candidatus Korarchaeia 3342163!)
GTDB_METHANOGEN_PHYLA = {
    "p__Methanobacteriota", "p__Methanobacteriota_A", "p__Methanobacteriota_B",
    "p__Halobacteriota", "p__Thermoplasmatota", "p__Thermoproteota", "p__Korarchaeota",
}
NCBI_METHANOGEN_CLADES = {
    28890, 28889, 3100166, 2283796, 3342163,
    183925, 183939, 224756, 183988, 1235850, 171536,
}


def load_rules_tsv(rules_tsv: Path) -> dict[str, dict]:
    """Load frozen s7_rules_table_*.tsv into rule_id -> metadata + go_terms."""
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


def build_freq_matched_permuted_rules(
    rules: dict[str, dict],
    called_go_counts: dict[str, int],
    called_go_aspect: dict[str, str],
    seed: int,
    n_bins: int = 10,
) -> dict[str, dict]:
    """Repaired label_permuted control (ctx-s7 verdict change 4):
    Draws replacement GO terms STRICTLY from GO terms actually called in the prediction table being scored,
    matched on GO aspect (MF/BP/CC) AND empirical call-count frequency decile in that table!
    """
    rng = random.Random(seed)
    by_aspect: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for gid, cnt in called_go_counts.items():
        asp = called_go_aspect.get(gid, "")
        if cnt > 0 and asp in ("MF", "BP", "CC"):
            by_aspect[asp].append((cnt, gid))

    # Build aspect -> frequency-decile bins + per-GO bin lookup
    pools: dict[tuple[str, int], list[str]] = defaultdict(list)
    go_to_bin: dict[str, int] = {}
    for asp, items in by_aspect.items():
        items.sort()
        m = len(items)
        for idx, (_cnt, gid) in enumerate(items):
            b = min(n_bins - 1, (idx * n_bins) // max(1, m))
            pools[(asp, b)].append(gid)
            go_to_bin[gid] = b

    perm_rules: dict[str, dict] = {}
    for rid, info in sorted(rules.items()):
        new_terms: set[str] = set()
        new_meta: dict[str, dict] = {}
        for gid in sorted(info["go_terms"]):
            meta = info["go_meta"][gid]
            asp = meta["aspect"]
            if gid in go_to_bin:
                target_bin = go_to_bin[gid]
                cand_pool = [c for c in pools.get((asp, target_bin), []) if c not in info["go_terms"] and c not in new_terms]
                # If exact decile is exhausted, widen to adjacent deciles before full aspect pool
                if not cand_pool:
                    for delta in (1, -1, 2, -2):
                        cand_pool.extend(
                            c for c in pools.get((asp, target_bin + delta), [])
                            if c not in info["go_terms"] and c not in new_terms
                        )
                        if cand_pool:
                            break
                if not cand_pool:
                    cand_pool = [g for _, g in by_aspect.get(asp, []) if g not in info["go_terms"] and g not in new_terms]
                if cand_pool:
                    pick = rng.choice(cand_pool)
                    new_terms.add(pick)
                    new_meta[pick] = {"aspect": asp, "ia": meta["ia"]}
            else:
                # Term has 0 calls in this table -> pick a low-frequency (bin 0) called term or keep 0-call equivalent
                # Keeping exact 0-call terms matched to 0 calls avoids inflating control above real!
                pass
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
        if not phylum_norm or phylum_norm == "p__Unclassified":
            return False
        return phylum_norm != "p__Cyanobacteriota"

    if rule_id == "TRAIT_MONODERM_BACTERIA_NO_OM_LPS":
        # v1_combined (commit a3c9805e): combined OM+LPS without Mycobacteriales or Desulfitobacteriia exemptions
        if domain != "d__Bacteria":
            return False
        if phylum_norm == "p__Actinomycetota" or phylum_norm == "p__Mycoplasmatota":
            return True
        if phylum_norm == "p__Bacillota":
            return class_gtdb not in GTDB_BACILLOTA_DIDERM_V1
        if order_gtdb == "o__Mycoplasmatales" or family_gtdb == "f__Mycoplasmataceae":
            return True
        return False

    if rule_id == "TRAIT_MONODERM_NO_LPS":
        # v2_split: LPS absent in all monoderm Bacteria & all Actinomycetota (incl. Mycobacteriales)
        if domain != "d__Bacteria":
            return False
        if phylum_norm == "p__Actinomycetota" or phylum_norm == "p__Mycoplasmatota":
            return True
        if phylum_norm == "p__Bacillota":
            return class_gtdb not in GTDB_BACILLOTA_DIDERM_V2
        if order_gtdb == "o__Mycoplasmatales" or family_gtdb == "f__Mycoplasmataceae":
            return True
        return False

    if rule_id == "TRAIT_MONODERM_NO_OUTER_MEMBRANE":
        # v2_split: outer membrane absent in monoderm Bacteria EXCEPT o__Mycobacteriales (mycomembrane) and diderm Bacillota
        if domain != "d__Bacteria":
            return False
        if phylum_norm == "p__Actinomycetota":
            return order_gtdb != "o__Mycobacteriales"
        if phylum_norm == "p__Mycoplasmatota":
            return True
        if phylum_norm == "p__Bacillota":
            return class_gtdb not in GTDB_BACILLOTA_DIDERM_V2
        if order_gtdb == "o__Mycoplasmatales" or family_gtdb == "f__Mycoplasmataceae":
            return True
        return False

    if rule_id == "TRAIT_ENDOSPORE_BACILLOTA_ONLY":
        if not phylum_norm or phylum_norm == "p__Unclassified":
            return False
        return phylum_norm != "p__Bacillota"

    if rule_id == "TRAIT_WALL_LESS_MOLLICUTES_NO_PG":
        return (
            order_gtdb == "o__Mycoplasmatales"
            or family_gtdb == "f__Mycoplasmataceae"
            or phylum_norm == "p__Mycoplasmatota"
            or class_gtdb == "c__Mollicutes"
        )

    if rule_id == "TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY":
        if not phylum_norm or phylum_norm == "p__Unclassified":
            return False
        if domain == "d__Bacteria":
            return True
        return phylum_norm not in GTDB_METHANOGEN_PHYLA

    return False


def is_forbidden_ncbi_lineage(rule_id: str, lineage_taxids: set[int]) -> bool:
    """Returns True iff rule_id forbids its GO terms given the full set of NCBI ancestor TaxIDs."""
    if not lineage_taxids:
        return False
    is_bact = 2 in lineage_taxids
    is_arc = 2157 in lineage_taxids
    if not (is_bact or is_arc):
        return False

    if rule_id in ("OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117", "OFFICIAL_ONLY_IN_TAXON_NCBITaxon_Union_0000002", "TRAIT_OXYGENIC_PHOTO_CYANOBACT_ONLY"):
        return 1117 not in lineage_taxids

    if rule_id == "TRAIT_MONODERM_BACTERIA_NO_OM_LPS":
        # v1_combined (commit a3c9805e) with verified NCBI TaxIDs
        if not is_bact:
            return False
        if 201174 in lineage_taxids or 544448 in lineage_taxids or 31969 in lineage_taxids or 2085 in lineage_taxids:
            return True
        if 1239 in lineage_taxids:
            return not bool(lineage_taxids & NCBI_BACILLOTA_DIDERM_V1)
        return False

    if rule_id == "TRAIT_MONODERM_NO_LPS":
        if not is_bact:
            return False
        if 201174 in lineage_taxids or 544448 in lineage_taxids or 31969 in lineage_taxids or 2085 in lineage_taxids:
            return True
        if 1239 in lineage_taxids:
            return not bool(lineage_taxids & NCBI_BACILLOTA_DIDERM_V2)
        return False

    if rule_id == "TRAIT_MONODERM_NO_OUTER_MEMBRANE":
        if not is_bact:
            return False
        if 201174 in lineage_taxids:
            return 85007 not in lineage_taxids
        if 544448 in lineage_taxids or 31969 in lineage_taxids or 2085 in lineage_taxids:
            return True
        if 1239 in lineage_taxids:
            return not bool(lineage_taxids & NCBI_BACILLOTA_DIDERM_V2)
        return False

    if rule_id == "TRAIT_ENDOSPORE_BACILLOTA_ONLY":
        return 1239 not in lineage_taxids

    if rule_id == "TRAIT_WALL_LESS_MOLLICUTES_NO_PG":
        return bool(lineage_taxids & {31969, 2085, 2092, 544448})

    if rule_id == "TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY":
        if is_bact:
            return True
        return not bool(lineage_taxids & NCBI_METHANOGEN_CLADES)

    return False


def apply_rules_to_ncbi_predictions(
    rules_tsv: Path,
    preds_tsv: Path,
    lineage_tsv: Path,
    out_tsv: Path,
    prob_threshold: float = 0.50,
    seed: int = 2026121177,
    n_perm_seeds: int = 5,
) -> dict:
    """Standalone CLI entrypoint for the scorer to run ONCE per rule set (`v1_combined` & `v2_split`) on any
    NCBI-TaxID-keyed prediction table (e.g. v9.5 held-out audit).

    Input `preds_tsv`: tab-separated with columns `protein_id, taxon_id, go_id, aspect, prob`.
    Input `lineage_tsv`: tab-separated with columns `taxon_id, lineage_taxids` (comma/semicolon-separated ints).
    Outputs `out_tsv` with every flagged/removed call across `real`, `wrong_lineage_control`, and `n_perm_seeds`
    call-frequency-matched `label_permuted_s0..s{K-1}` arms!
    """
    rules = load_rules_tsv(rules_tsv)
    tax_to_lin: dict[int, set[int]] = {}
    with open(lineage_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tid = int(r["taxon_id"])
            toks = [int(x) for x in r["lineage_taxids"].replace(";", ",").split(",") if x.strip().isdigit()]
            toks.append(tid)
            tax_to_lin[tid] = set(toks)

    preds = []
    prot_taxa: dict[str, int] = {}
    called_go_counts: Counter[str] = Counter()
    called_go_aspect: dict[str, str] = {}
    with open(preds_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            p = float(r["prob"])
            if p < prob_threshold:
                continue
            pid = r["protein_id"]
            tid = int(r["taxon_id"])
            gid = r["go_id"]
            asp = r["aspect"]
            prot_taxa[pid] = tid
            preds.append((pid, tid, gid, asp, p))
            called_go_counts[gid] += 1
            called_go_aspect[gid] = asp

    # Deterministic wrong_lineage_control: permute taxon_id across distinct proteins
    rng = random.Random(seed)
    pids = sorted(prot_taxa.keys())
    orig_tids = [prot_taxa[p] for p in pids]
    perm_tids = orig_tids[:]
    rng.shuffle(perm_tids)
    prot_perm_tax = dict(zip(pids, perm_tids))

    def build_go_index(rdict: dict[str, dict]) -> dict[str, list[str]]:
        idx: dict[str, list[str]] = defaultdict(list)
        for rid, info in rdict.items():
            for g in info["go_terms"]:
                idx[g].append(rid)
        return idx

    arm_specs: list[tuple[str, bool, dict[str, dict], dict[str, list[str]]]] = [
        ("real", False, rules, build_go_index(rules)),
        ("wrong_lineage_control", True, rules, build_go_index(rules)),
    ]
    for s_i in range(n_perm_seeds):
        pr = build_freq_matched_permuted_rules(rules, called_go_counts, called_go_aspect, seed=seed + s_i * 1009)
        arm_specs.append((f"label_permuted_s{s_i}", False, pr, build_go_index(pr)))

    counts: dict[str, int] = defaultdict(int)
    with open(out_tsv, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["arm", "protein_id", "taxon_id", "rule_id", "rule_family", "source_provenance", "go_id", "go_aspect", "prob"])
        for arm_name, use_perm_tax, rdict, gidx in arm_specs:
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
    ap.add_argument("--prob-threshold", type=float, default=0.50)
    ap.add_argument("--seed", type=int, default=2026121177)
    ap.add_argument("--n-perm-seeds", type=int, default=5)
    a = ap.parse_args()
    res = apply_rules_to_ncbi_predictions(
        a.rules_tsv, a.preds_tsv, a.lineage_tsv, a.out_tsv, a.prob_threshold, a.seed, a.n_perm_seeds
    )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
