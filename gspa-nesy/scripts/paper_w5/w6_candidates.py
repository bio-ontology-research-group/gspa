#!/usr/bin/env python3
"""W6 step 1: score candidate calls for the laboratory shortlist by the rule fixed in plans/paper_w5.md section 6.

Pool: target genes of Fitness Browser organisms from W5-a (classes p1_real, pass2_new_t1_real, pass2_upgraded_real;
own_profile_module none_*), plus calls present in Empty Quarter RAK-PR culture genomes (no fitness data).
Points: pathway tier 1 = 2, tier 2 = 1; EC3 structure class (v9.6.1 shown rows) equal to the 3-digit EC of a KO of the
called module = 2; W4 step call in the same module = 2; W5-a max_cofit >= 0.5 = 2, specific sick phenotype in a linked
condition = 3; W5-b strain trait changed wrong -> right with this family's call = 1; tractable organism = 2; assay: module
with a linked growth/drop-out/stress condition = 2, else EC3 class present = 1. Ties: lower stated error, more genera.
Disagreement set: EC3 structure class present but absent from the called module's ECs, or W5-a specific sick phenotype
only in conditions linked to other modules.
Outputs: out/w6/w6_ranked_candidates.tsv, out/w6/w6_candidates.faa (sequences of the top 80 and the disagreement set).
"""
import collections
import csv
import os
import re
import sqlite3

import pyarrow.compute as pc
import pyarrow.parquet as pq

W = "/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5"
O = f"{W}/out/w6"
os.makedirs(O, exist_ok=True)
DB = f"{W}/raw/fitness_browser_20261212/feba.db"
REL = "/project/k10018/gspa-v3/gspa-v9.7/release/v97_layerB_pathway_region_kegg.parquet"
EC3 = "/project/k10018/gspa-v3/gspa-v9.7/release/v96_layerB_chemistry_class_ec3.parquet"
P4 = "/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p4_step/p4_step_predictions.parquet"
KOMOD = "/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs/kegg_link_ko_module.tsv"
KOEC = "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/refs_ctx/ko_ec.tsv"
BAN = "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/banlist_all_165902.parquet"
ban = set(pq.read_table(BAN, columns=["fam_id"]).column("fam_id").to_pylist())

mod_ec3 = collections.defaultdict(set)
ko_ec = collections.defaultdict(set)
for line in open(KOEC):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 2:
        ko_ec[p[0].replace("ko:", "")].add(p[1].replace("ec:", ""))
for line in open(KOMOD):
    k, m = line.rstrip("\n").split("\t")[:2]
    for e in ko_ec.get(k.replace("ko:", ""), ()):
        mod_ec3[m.replace("md:", "")].add(".".join(e.split(".")[:3]))

ec3 = {}
t = pq.read_table(EC3, columns=["fam_id", "statement", "default_display", "score"])
for f, s, d, sc in zip(*[t.column(c).to_pylist() for c in ("fam_id", "statement", "default_display", "score")]):
    if d and f not in ban:
        ec3[f] = (s.replace("EC:", ""), sc)
step = {}
t = pq.read_table(P4, columns=["fam_id", "arm", "module_id", "called_ko", "rank"])
for f, a, m, k, r in zip(*[t.column(c).to_pylist() for c in ("fam_id", "arm", "module_id", "called_ko", "rank")]):
    if a in ("arm_A_unique_ec3", "arm_B_ranked_ec4") and r == 1 and f not in ban:
        step[f] = (m, k)
relinfo = {}
t = pq.read_table(REL, columns=["fam_id", "statement", "rank_for_fam", "stated_error_dev", "n_genera"])
for f, m, r, se, ng in zip(*[t.column(c).to_pylist() for c in ("fam_id", "statement", "rank_for_fam", "stated_error_dev", "n_genera")]):
    if r == 1:
        relinfo[f] = (se, ng)

linked = collections.defaultdict(int)
for r in csv.DictReader(open(f"{W}/code/fixed_tables/w5_module_condition_map.tsv"), delimiter="\t"):
    if int(r["n_fb_conditions"]) > 0:
        linked[r["module"]] += 1

# W5-b: families whose call was present in strains whose prediction moved wrong -> right
w5b_good = set()
pp = f"{W}/out/w5b/w5b_wrong_to_right_families.tsv"
if os.path.exists(pp):
    for r in csv.DictReader(open(pp), delimiter="\t"):
        w5b_good.add(r["fam_id"])

db = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
reann = {(o, l) for o, l in db.execute("select orgId, locusId from Reannotation")}
ginfo = {(o, l): (sn, gn, de) for o, l, sn, gn, de in db.execute("select orgId, locusId, sysName, gene, desc from Gene")}
orginfo = {o: f"{g} {s} {st}" for o, g, s, st in db.execute("select orgId, genus, species, strain from Organism")}

rows = []
for r in csv.DictReader(open(f"{W}/out/w5a/w5a_target_genes.tsv"), delimiter="\t"):
    if r["class"] not in ("p1_real", "pass2_new_t1_real", "pass2_upgraded_real"):
        continue
    f, M, o, l = r["fam_id"], r["module"], r["orgId"], r["locusId"]
    pts = collections.OrderedDict()
    pts["pathway"] = 2 if r["tier"] == "T1" else 1
    e3 = ec3.get(f)
    pts["ec3_agrees"] = 2 if (e3 and e3[0] in mod_ec3.get(M, set())) else 0
    pts["step_call"] = 2 if (f in step and step[f][0] == M) else 0
    mc = float(r["max_cofit"]) if r["max_cofit"] not in ("", "None") else None
    pts["w5a_cofit"] = 2 if (mc is not None and mc >= 0.5) else 0
    pts["w5a_phenotype"] = 3 if r["t2_hit"] == "1" else 0
    pts["w5b"] = 1 if f in w5b_good else 0
    pts["organism"] = 2
    pts["assay"] = 2 if linked.get(M) else (1 if e3 else 0)
    disagree = []
    if e3 and e3[0] not in mod_ec3.get(M, set()):
        disagree.append(f"structure EC {e3[0]} not among module ECs")
    if r["t2_hit"] == "0" and int(r["n_sick_specific"] or 0) > 0:
        disagree.append("specific sick phenotypes only outside the module's linked conditions")
    se, ng = relinfo.get(f, (None, None))
    sn, gn, de = ginfo.get((o, l), ("", "", ""))
    rows.append({"class": r["class"], "orgId": o, "organism": orginfo.get(o, o), "locusId": l, "sysName": sn, "gene": gn,
                 "fb_desc": de, "fam_id": f, "module": M, "tier": r["tier"], "own_flag": r["own_flag"],
                 "fb_annot_in_module": r["fb_annot_in_module"], "max_cofit": r["max_cofit"], "ctrl2_median": r["ctrl2_median"],
                 "t2_hit": r["t2_hit"], "ec3": e3[0] if e3 else "", "step": ";".join(step[f]) if f in step else "",
                 "fb_reannotated": int((o, l) in reann), **{f"pts_{k}": v for k, v in pts.items()},
                 "points": sum(pts.values()), "stated_error": se, "n_genera": ng, "disagreement": "; ".join(disagree)})
# exclusions known now: Fitness Browser reannotation (already characterised from fitness data), FB annotation already
# placing the gene in the module (not unstudied)
for x in rows:
    x["excluded_now"] = "fb_reannotation" if x["fb_reannotated"] else ("fb_annotation_in_module" if x["fb_annot_in_module"] == "1" else "")
rows.sort(key=lambda x: (-x["points"], x["stated_error"] if x["stated_error"] is not None else 9, -(x["n_genera"] or 0), x["orgId"], x["locusId"]))
with open(f"{O}/w6_ranked_candidates.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, delimiter="\t", lineterminator="\n", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
keep = [x for x in rows if not x["excluded_now"]][:80] + [x for x in rows if x["disagreement"] and not x["excluded_now"]][:40]
want = {f"{x['orgId']}:{x['locusId']}" for x in keep}
seq, name = {}, None
for line in open(f"{W}/raw/fitness_browser_20261212/aaseqs"):
    if line.startswith(">"):
        name = line[1:].strip(); seq[name] = [] if name in want else None
    elif seq.get(name) is not None:
        seq[name].append(line.strip())
with open(f"{O}/w6_candidates.faa", "w") as fo:
    for n in sorted(want):
        if seq.get(n):
            fo.write(f">{n}\n{''.join(seq[n])}\n")
print("candidates", len(rows), "kept for literature check", len(want))
