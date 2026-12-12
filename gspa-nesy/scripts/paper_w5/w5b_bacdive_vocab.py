#!/usr/bin/env python3
"""W5-b step 1: BacDive vocabulary only (no test outcome is read or written).

Writes, from all downloaded BacDive records:
  bacdive_strain_genomes.tsv   bacdive_id, genus/species (BacDive), INSDC assembly accessions
  bacdive_vocab_metabolite.tsv metabolite, chebi, kind_of_utilization, n_strains_with_test, n_strains_with_test_and_genome
  bacdive_vocab_enzyme.tsv     enzyme value, ec, n_strains_with_test, n_strains_with_test_and_genome
The fields 'utilization activity' and 'activity' are never accessed.
Usage: w5b_bacdive_vocab.py RAWDIR OUTDIR
"""
import collections
import csv
import glob
import gzip
import json
import os
import sys

raw, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)


def aslist(x):
    if x is None:
        return []
    return x if isinstance(x, list) else [x]


met = collections.Counter()
met_g = collections.Counter()
enz = collections.Counter()
enz_g = collections.Counter()
n = 0
with open(os.path.join(out, "bacdive_strain_genomes.tsv"), "w", newline="") as fg:
    wg = csv.writer(fg, delimiter="\t", lineterminator="\n")
    wg.writerow(["bacdive_id", "genus", "species", "type_strain", "insdc_accessions"])
    for f in sorted(glob.glob(os.path.join(raw, "bacdive_*.jsonl.gz"))):
        for line in gzip.open(f, "rt"):
            d = json.loads(line)
            bid, r = d["bacdive_id"], d["record"]
            n += 1
            tax = r.get("Name and taxonomic classification", {}) or {}
            si = r.get("Sequence information", {}) or {}
            accs = sorted({g.get("INSDC accession") for g in aslist(si.get("Genome sequences")) if isinstance(g, dict) and g.get("INSDC accession")})
            wg.writerow([bid, tax.get("genus", ""), tax.get("species", ""), tax.get("type strain", ""), ";".join(accs)])
            pm = r.get("Physiology and metabolism", {}) or {}
            seen_m, seen_e = set(), set()
            for m in aslist(pm.get("metabolite utilization")):
                if isinstance(m, dict) and m.get("metabolite"):
                    seen_m.add((m.get("metabolite"), str(m.get("Chebi-ID", "")), m.get("kind of utilization tested", "")))
            for e in aslist(pm.get("enzymes")):
                if isinstance(e, dict) and e.get("value"):
                    seen_e.add((e.get("value"), e.get("ec", "")))
            for k in seen_m:
                met[k] += 1
                if accs:
                    met_g[k] += 1
            for k in seen_e:
                enz[k] += 1
                if accs:
                    enz_g[k] += 1
with open(os.path.join(out, "bacdive_vocab_metabolite.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["metabolite", "chebi", "kind", "n_strains_tested", "n_strains_tested_with_genome"])
    for k, v in met.most_common():
        w.writerow(list(k) + [v, met_g[k]])
with open(os.path.join(out, "bacdive_vocab_enzyme.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["enzyme", "ec", "n_strains_tested", "n_strains_tested_with_genome"])
    for k, v in enz.most_common():
        w.writerow(list(k) + [v, enz_g[k]])
print("records", n, "metabolite tests", len(met), "enzyme tests", len(enz))
