#!/usr/bin/env python3
"""W5-b: fixed trait -> module table, from BacDive test NAMES only (vocabulary written by w5b_bacdive_vocab.py).

Re-runs w5_build_condition_map.py (deterministic, same outputs) to reuse its compound matcher and its
compound -> catabolic module links (rules R1, R2, R5). Rules (plans/paper_w5.md section 4):
  utilisation kinds {carbon source, energy source, assimilation, builds acid from, fermentation, growth} -> carbon-source
  links of the metabolite's KEGG compound; kind 'nitrogen source' -> nitrogen-source links.
  nitrate reduction -> M00530, M00529; oxidase / cytochrome oxidase -> M00155, M00156.
  Pooling (checkpoint change 2): tests are pooled per trait_key = (first linking KEGG compound, class); oxidase tests
  pooled as 'oxidase'. A strain's pooled label = majority of its '+'/'-' results over the pooled tests; ties dropped.
  Traits whose modules are all 'module_not_informative' are listed with informative=no and kept out of pooled figures.
  A trait is listed if >= 20 BacDive strains with a genome carry the test (final inclusion: >= 20 strains matched to
  catalog genomes with >= 5 positive and >= 5 negative, applied in the analysis).
Usage: w5b_build_trait_map.py IN OUT
"""
import csv
import os
import runpy
import sys
from collections import defaultdict

IN, OUT = sys.argv[1], sys.argv[2]
sys.argv = ["w5_build_condition_map.py", IN, OUT]
G = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "w5_build_condition_map.py"))
lookup, links, cpd_names, mods = G["lookup"], G["links"], G["cpd_names"], G["mods"]

cid_mods = defaultdict(set)  # (class, cid) -> modules
for mid, cc, key, rule, det in links:
    if rule in ("R1_kegg_name_substrate", "R2_gapmind_ec", "R5_manual_substrate"):
        cid_mods[(cc, key)].add(mid)

manual = G["manual"]
trait_excl = {r["key"] for r in manual if r["table"] == "trait_exclude"}
not_inf = {r["key"] for r in manual if r["table"] == "module_not_informative"}

UTIL_C = {"carbon source", "energy source", "assimilation", "builds acid from", "fermentation", "growth"}
rows = []
for r in csv.DictReader(open(os.path.join(IN, "meta", "bacdive_vocab_metabolite.tsv")), delimiter="\t"):
    n = int(r["n_strains_tested_with_genome"])
    if n < 20:
        continue
    met, kind = r["metabolite"], r["kind"]
    if f"{met}|{kind}" in trait_excl:
        rows.append(("metabolite", met, kind, "", "", "excluded: diagnostic test (manual table)", n, "", "excluded"))
        continue
    if met.lower() == "nitrate" and kind == "reduction":
        rows.append(("metabolite", met, kind, "C00244", "M00529;M00530", "defined_pathway: nitrate reduction", n, "nitrate_reduction", "yes"))
        continue
    if kind in UTIL_C:
        cc = "carbon source"
    elif kind == "nitrogen source":
        cc = "nitrogen source"
    else:
        continue
    cids, how = lookup(met)
    linking = sorted(c for c in cids if cid_mods.get((cc, c)))
    ms = sorted(set().union(*[cid_mods[(cc, c)] for c in linking])) if linking else []
    key = f"{linking[0]}|{cc}" if linking else ""
    inf = ("no" if ms and set(ms) <= not_inf else "yes") if ms else ""
    rows.append(("metabolite", met, kind, ";".join(sorted(cids)), ";".join(ms),
                 f"utilisation ({cc}); compound match {how}" if ms else f"no module ({how})", n, key, inf))
for r in csv.DictReader(open(os.path.join(IN, "meta", "bacdive_vocab_enzyme.tsv")), delimiter="\t"):
    n = int(r["n_strains_tested_with_genome"])
    if n < 20:
        continue
    if r["enzyme"].lower() in ("oxidase", "cytochrome oxidase"):
        rows.append(("enzyme", r["enzyme"], r["ec"], "", "M00155;M00156", "defined_pathway: cytochrome c oxidase", n, "oxidase", "yes"))

with open(os.path.join(OUT, "w5b_trait_module_map.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["test_type", "test_name", "kind_or_ec", "kegg_cids", "modules", "rule", "n_bacdive_strains_with_genome", "trait_key", "informative"])
    w.writerows(rows)
with_mod = [x for x in rows if x[4]]
inf = [x for x in with_mod if x[8] == "yes"]
print("tests listed", len(rows), "with modules", len(with_mod), "informative tests", len(inf),
      "trait keys (pooled per compound) informative", len({x[7] for x in inf}),
      "not informative", len({x[7] for x in with_mod if x[8] == "no"}),
      "modules", len({m for x in inf for m in x[4].split(";")}), file=sys.stderr)
