#!/usr/bin/env python3
"""W5-a: build the fixed module -> condition table BEFORE any fitness outcome is joined.

Inputs are definitions and vocabularies only (no GeneFitness, SpecificPhenotype or Cofit table is read):
  - KEGG module records (rest.kegg.jp/get, module DB last update 2026/11/09, 583 modules; same count and
    ids as the catalog's kegg_list_module.tsv used by the pathway calls)
  - KEGG compound list (rest.kegg.jp/list/compound) for compound synonyms
  - GapMind pathway definitions (PaperBLAST commit 05b3f897, gaps/carbon/*.steps, gaps/aa/*.steps): EC numbers per pathway
  - Fitness Browser experiment metadata (Experiment table without QC/outcome columns): condition vocabulary
  - w5_manual_tables.tsv: hand-written rules (stress classes, drop-out media, name overrides), each with a reason

Rules (fixed in plans/paper_w5.md):
  R1 catabolic module: NAME matches degradation|utilization|catabolism|assimilation|uptake|reduction|oxidation
     and does not match biosynthesis; substrate = compounds on the left of '=>' in NAME (matched to the module's
     COMPOUND list by name), else the noun before 'degradation/utilization'.
     -> condition classes carbon source (any substrate), nitrogen source (substrate formula contains N),
        sulfur source (formula contains S).
  R2 GapMind carbon pathway S links KEGG module M if >= 2 EC numbers shared and shared >= 50 % of M's distinct ECs;
     M then inherits S's substrate -> carbon source (and nitrogen source if the substrate has N).
  R3 biosynthesis module: NAME matches biosynthesis; product = right of '=>' (or noun before 'biosynthesis');
     -> 'nutrient dropout' experiments whose medium lacks that product (media-name rule in manual table).
     GapMind aa pathway (product amino acid) links M by the R2 EC rule as well.
  R4 resistance modules (KEGG signature modules for drug resistance / efflux): manual table module -> stress class;
     FB stress compounds -> stress class by manual name rules.
Outputs (TSV): module catalog, FB condition -> KEGG compound map, module -> condition map, summary.
"""
import csv
import glob
import gzip
import json
import os
import re
import sys
from collections import defaultdict

IN = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)


def norm(s):
    s = s.lower()
    s = re.sub(r"<[^>]+>", "", s)
    s = s.replace("\u2032", "'")
    return s.strip()


SALT_WORDS = r"\b(sodium|potassium|disodium|dipotassium|trisodium|monopotassium|monosodium|lithium|calcium|ammonium|" \
             r"dibasic|tribasic|salt|hydrochloride|dihydrochloride|hydrobromide|monohydrate|dihydrate|trihydrate|" \
             r"pentahydrate|hexahydrate|heptahydrate|nonahydrate|hemipentahydrate|hydrate|hyclate|sulfate salt|" \
             r"anhydrous|solution|\(hplc purified\)|\(ultrapure\)|- 70%)\b"


def canon_names(name, strip_salt=True, strip_stereo=False):
    """Return a set of normalized candidate keys for a compound name.
    Level 1 (default): lower case, salt/hydrate words removed, '-ic acid' <-> '-ate'.
    Level 2 (strip_stereo=True): additionally drop a leading D-/L-/DL-/alpha-/beta- prefix (used only when
    level 1 finds nothing and only for the FB side)."""
    n = norm(name)
    n = re.sub(r"\(.*?\)", lambda m: m.group(0) if re.match(r"\([+-]\)|\([rsdl]\)", m.group(0)) else " ", n)
    if strip_salt:
        n = re.sub(SALT_WORDS, " ", n)
    n = re.sub(r"\s+", " ", n).strip(" ,;")
    keys = {n}
    m = re.match(r"^(.*?)ic acid$", n)
    if m:
        keys.add(m.group(1) + "ate")
    m = re.match(r"^(.*?)ate$", n)
    if m:
        keys.add(m.group(1) + "ic acid")
    keys |= {k.replace("-", " ") for k in list(keys)}
    if strip_stereo:
        keys = {re.sub(r"^(d|l|dl|d,l|beta|alpha|b|a)[- ]", "", k) for k in keys}
    return {k.strip() for k in keys if k.strip()}


# ---------------- KEGG compounds ----------------
cpd_names = {}
key2cpd = defaultdict(set)
for line in open(os.path.join(IN, "list_compound.txt")):
    cid, names = line.rstrip("\n").split("\t", 1)
    cid = cid.replace("cpd:", "")
    nl = [x.strip() for x in names.split(";") if x.strip()]
    cpd_names[cid] = nl
    for x in nl:
        for k in canon_names(x, strip_salt=False):
            key2cpd[k].add(cid)


def lookup(name):
    """Tiered name -> KEGG compound ids. Tier 1: exact normalized synonym; tier 2: stereo prefix dropped on the
    FB side, accepting only KEGG compounds whose own name has no stereo prefix or the same one."""
    ks = canon_names(name)
    hit = set().union(*[key2cpd.get(k, set()) for k in ks]) if ks else set()
    if hit:
        return hit, "name_match"
    ks2 = canon_names(name, strip_stereo=True)
    hit = set().union(*[key2cpd.get(k, set()) for k in ks2]) if ks2 else set()
    return hit, ("name_match_nostereo" if hit else "unmatched")
formula = {}
for r in csv.DictReader(open(os.path.join(IN, "meta", "fb_kegg_compound.tsv")), delimiter="\t"):
    formula[r["compound"]] = r["formula"]


def has_elem(cid, el):
    f = formula.get(cid, "")
    return re.search(el + r"(?![a-z])", f) is not None


# ---------------- KEGG modules ----------------
mods = {}
cur = None
section = None
for line in open(os.path.join(IN, "modules_get.txt"), encoding="utf-8", errors="replace"):
    line = line.rstrip("\n")
    if line.startswith("///"):
        cur = None
        continue
    if line[:12].strip():
        section = line[:12].strip()
    body = line[12:]
    if section == "ENTRY":
        mid = body.split()[0]
        cur = mods.setdefault(mid, {"id": mid, "name": "", "class": "", "compounds": [], "orth": [], "type": " ".join(body.split()[1:])})
    elif cur is None:
        continue
    elif section == "NAME":
        cur["name"] = body.strip()
    elif section == "CLASS":
        cur["class"] = body.strip()
    elif section == "COMPOUND":
        p = body.split(None, 1)
        if p and re.match(r"^[CG]\d{5}$", p[0]):
            cur["compounds"].append((p[0], p[1].strip() if len(p) > 1 else ""))
    elif section == "ORTHOLOGY":
        cur["orth"].append(body.strip())
print("modules parsed", len(mods), file=sys.stderr)


def module_ecs(m):
    ecs = set()
    for o in m["orth"]:
        for e in re.findall(r"EC:([0-9.\- ]+)", o):
            for x in e.split():
                if re.match(r"^\d+\.\d+\.\d+\.\d+$", x):
                    ecs.add(x)
    return ecs


CATAB = re.compile(r"degradation|utili[sz]ation|catabolism|assimilation|uptake|dissimilatory|oxidation|reduction", re.I)
BIOS = re.compile(r"biosynthesis", re.I)


def side_names(name, left=True):
    # take the last comma-separated chunk that contains '=>'
    if "=>" not in name:
        return []
    chunk = [c for c in name.split(", ") if "=>" in c]
    chunk = chunk[-1] if chunk else name
    lhs, rhs = chunk.split("=>", 1)
    side = lhs if left else rhs
    parts = re.split(r"\s*(?:\+|/|,)\s*", side.strip())
    return [p.strip() for p in parts if p.strip()]


def match_names_to_cids(names, m):
    out = set()
    mc = {cid: nm for cid, nm in m["compounds"]}
    for n in names:
        ks = canon_names(n)
        hit = {cid for cid, nm in mc.items() if canon_names(nm, strip_salt=False) & ks}
        if not hit:  # within the module's own COMPOUND list a stereo prefix may be dropped on both sides
            ks2 = canon_names(n, strip_stereo=True)
            hit = {cid for cid, nm in mc.items() if canon_names(nm, strip_salt=False, strip_stereo=True) & ks2}
        if not hit:
            hit, _ = lookup(n)
        out |= hit
    return out


mod_rows = []
mod_sub = {}
mod_prod = {}
for mid, m in sorted(mods.items()):
    nm = m["name"]
    kind = "other"
    subs, prods = set(), set()
    if BIOS.search(nm) and not CATAB.search(nm.split(",")[0]):
        kind = "biosynthesis"
        prods = match_names_to_cids(side_names(nm, left=False), m)
        if not prods:
            mm = re.match(r"^(.*?) biosynthesis", nm, re.I)
            if mm:
                prods = match_names_to_cids([mm.group(1)], m)
    elif CATAB.search(nm):
        kind = "catabolic"
        subs = match_names_to_cids(side_names(nm, left=True), m)
        if not subs:
            mm = re.match(r"^(.*?) (degradation|utili[sz]ation|catabolism|assimilation|uptake)", nm, re.I)
            if mm:
                subs = match_names_to_cids([mm.group(1)], m)
    if "Signature" in m["type"] or m["class"].startswith("Signature"):
        kind = "signature:" + kind
    mod_sub[mid] = subs
    mod_prod[mid] = prods
    mod_rows.append({"module": mid, "name": nm, "class": m["class"], "module_type": m["type"], "kind": kind,
                     "substrates": ";".join(sorted(subs)), "substrate_names": ";".join(cpd_names.get(c, [c])[0] for c in sorted(subs)),
                     "products": ";".join(sorted(prods)), "product_names": ";".join(cpd_names.get(c, [c])[0] for c in sorted(prods)),
                     "n_ec": len(module_ecs(m))})

# ---------------- GapMind ----------------
def gapmind_ecs(path):
    ecs = set()
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#") or "\t" not in line:
            continue
        for e in re.findall(r"EC:(\d+\.\d+\.\d+\.\d+)", line):
            ecs.add(e)
    return ecs


gm = {}
for sub in ("carbon", "aa"):
    table = {}
    tp = os.path.join(IN, "gapmind", sub, f"{sub}.table")
    if os.path.exists(tp):
        for r in csv.DictReader(open(tp), delimiter="\t"):
            table[r["pathwayId"]] = r["desc"]
    for f in sorted(glob.glob(os.path.join(IN, "gapmind", sub, "*.steps"))):
        pid = os.path.basename(f)[:-6]
        gm[(sub, pid)] = {"desc": table.get(pid, pid), "ecs": gapmind_ecs(f)}

gm_links = []
for (sub, pid), g in sorted(gm.items()):
    for mid, m in mods.items():
        me = module_ecs(m)
        if not me:
            continue
        sh = me & g["ecs"]
        if len(sh) >= 2 and len(sh) / len(me) >= 0.5:
            gm_links.append((sub, pid, mid, len(sh), len(me)))

# GapMind pathway -> compound (via its description: '<compound> catabolism' / '<compound> biosynthesis')
def gm_compound(sub, pid, desc):
    d = re.sub(r" (catabolism|biosynthesis)$", "", desc.strip(), flags=re.I)
    d = re.sub(r" \(.*?\)", "", d)
    if (sub, pid) in gm_override:
        return set(gm_override[(sub, pid)])
    hits, _ = lookup(d)
    return hits


# ---------------- manual tables ----------------
manual = list(csv.DictReader(open(os.path.join(IN, "w5_manual_tables.tsv")), delimiter="\t"))
name_override = {r["key"]: r["value"].split(";") for r in manual if r["table"] == "fb_name_to_kegg"}
dropout_media = [(r["key"], r["value"]) for r in manual if r["table"] == "dropout_media_regex"]
stress_compound = [(r["key"], r["value"]) for r in manual if r["table"] == "stress_compound_regex"]
module_stress = [(r["key"], r["value"]) for r in manual if r["table"] == "module_stress_class"]
module_exclude = {r["key"] for r in manual if r["table"] == "module_exclude"}
gm_override = {tuple(r["key"].split(":")): r["value"].split(";") for r in manual if r["table"] == "gapmind_compound"}

# ---------------- FB conditions ----------------
exps = list(csv.DictReader(open(os.path.join(IN, "meta", "fb_experiment_metadata.tsv")), delimiter="\t"))
SOURCE_GROUPS = {"carbon source": "carbon source", "carbon source dark aerobic": "carbon source",
                 "nitrogen source": "nitrogen source", "sulfur source": "sulfur source"}
cond_rows = {}
for e in exps:
    g = e["expGroup"].strip().lower()
    c = e["condition_1"].strip()
    if g in SOURCE_GROUPS and c:
        k = (SOURCE_GROUPS[g], c)
        if k not in cond_rows:
            if c in name_override:
                cids = set(x for x in name_override[c] if x)
                how = "manual_override"
            else:
                cids, how = lookup(c)
            cond_rows[k] = {"condition_class": k[0], "fb_compound": c, "kegg_cids": ";".join(sorted(cids)), "how": how, "n_experiments": 0}
        cond_rows[k]["n_experiments"] += 1
with open(os.path.join(OUT, "w5_fb_condition_compounds.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=["condition_class", "fb_compound", "kegg_cids", "how", "n_experiments"])
    w.writeheader()
    for k in sorted(cond_rows):
        w.writerow(cond_rows[k])

# ---------------- module -> condition map ----------------
links = []  # module, condition_class, condition_key, rule, detail
for mid, subs in mod_sub.items():
    if mid in module_exclude:
        continue
    for cid in subs:
        links.append((mid, "carbon source", cid, "R1_kegg_name_substrate", ""))
        if has_elem(cid, "N"):
            links.append((mid, "nitrogen source", cid, "R1_kegg_name_substrate", ""))
        if has_elem(cid, "S"):
            links.append((mid, "sulfur source", cid, "R1_kegg_name_substrate", ""))
for sub, pid, mid, nsh, nme in gm_links:
    if mid in module_exclude:
        continue
    kind = next(r["kind"] for r in mod_rows if r["module"] == mid)
    if sub == "carbon" and "biosynthesis" in kind:
        continue  # R2: a biosynthesis module is not a catabolic route
    if sub == "aa" and "catabolic" in kind:
        continue  # R3: a catabolic module is not a biosynthetic route
    for cid in gm_compound(sub, pid, gm[(sub, pid)]["desc"]):
        det = f"gapmind:{sub}:{pid} shared_ec={nsh}/{nme}"
        if sub == "carbon":
            links.append((mid, "carbon source", cid, "R2_gapmind_ec", det))
            if has_elem(cid, "N"):
                links.append((mid, "nitrogen source", cid, "R2_gapmind_ec", det))
        else:
            links.append((mid, "nutrient dropout", cid, "R3_gapmind_aa_ec", det))
for r in manual:
    if r["table"] == "module_substrate_extra":
        mid, cls = r["key"].split(":")
        for cid in r["value"].split(";"):
            links.append((mid, cls, cid, "R5_manual_substrate", r["reason"]))
for mid, prods in mod_prod.items():
    if mid in module_exclude:
        continue
    for cid in prods:
        links.append((mid, "nutrient dropout", cid, "R3_kegg_name_product", ""))
for mid, cls in module_stress:
    links.append((mid, "stress", cls, "R4_manual_resistance", ""))
links = sorted(set(links))

# expand to FB experiments: which conditions in FB vocabulary each link reaches
cid2cond = defaultdict(set)
for (cc, comp), r in cond_rows.items():
    for cid in r["kegg_cids"].split(";"):
        if cid:
            cid2cond[(cc, cid)].add(comp)
media_drop = {}
for e in exps:
    med = e["media"]
    for rx, cid_list in dropout_media:
        if re.search(rx, med):
            for cid in cid_list.split(";"):
                media_drop.setdefault(cid, set()).add(med)
stress_cls = defaultdict(set)
for e in exps:
    if e["expGroup"].strip().lower() == "stress":
        c = e["condition_1"]
        for rx, cls in stress_compound:
            if re.search(rx, c, re.I):
                stress_cls[cls].add(c)

out = []
for mid, cc, key, rule, det in links:
    if cc in ("carbon source", "nitrogen source", "sulfur source"):
        fb = sorted(cid2cond.get((cc, key), set()))
    elif cc == "nutrient dropout":
        fb = sorted(media_drop.get(key, set()))
    else:
        fb = sorted(stress_cls.get(key, set()))
    out.append({"module": mid, "module_name": mods[mid]["name"], "condition_class": cc, "condition_key": key,
                "condition_key_name": cpd_names.get(key, [key])[0], "rule": rule, "rule_detail": det,
                "fb_conditions": " | ".join(fb), "n_fb_conditions": len(fb)})
with open(os.path.join(OUT, "w5_module_condition_map.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)
with open(os.path.join(OUT, "w5_module_catalog.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=list(mod_rows[0].keys()))
    w.writeheader()
    w.writerows(mod_rows)
with open(os.path.join(OUT, "w5_gapmind_module_links.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["gapmind_set", "pathway", "module", "n_shared_ec", "n_module_ec"])
    w.writerows(gm_links)
with open(os.path.join(OUT, "w5_stress_compound_classes.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["stress_class", "fb_compound"])
    for cls in sorted(stress_cls):
        for c in sorted(stress_cls[cls]):
            w.writerow([cls, c])

summ = defaultdict(int)
for r in out:
    summ[(r["condition_class"], r["rule"], r["n_fb_conditions"] > 0)] += 1
mods_with = {r["module"] for r in out if r["n_fb_conditions"] > 0}
print(json.dumps({"n_modules": len(mods), "n_links": len(out), "n_modules_with_fb_condition": len(mods_with),
                  "by_class_rule_reachesFB": {f"{a}|{b}|{c}": v for (a, b, c), v in sorted(summ.items())},
                  "fb_conditions_matched": sum(1 for r in cond_rows.values() if r["kegg_cids"]),
                  "fb_conditions_total": len(cond_rows)}, indent=1))
