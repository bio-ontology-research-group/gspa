#!/usr/bin/env python3
"""W5-a: agreement of pathway calls with mutant fitness (RB-TnSeq), exactly as in plans/paper_w5.md section 3.

Inputs: out/fb_protein_family.tsv (w5_resolve.py), shared/fam_own_ko_modules_nonbanned.parquet (sha256 65aaae53...),
release v9.7 pathway table, frozen s2 (contig_scrambled arm), frozen p3 pass-2 table, fixed tables
(w5_module_condition_map.tsv etc.), feba.db (read-only).
Outputs: out/w5a/*.tsv and w5a_summary.json.
"""
import collections
import csv
import json
import os
import random
import re
import sqlite3
import sys
import time

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq

W = "/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5"
O = f"{W}/out/w5a"
os.makedirs(O, exist_ok=True)
FIX = f"{W}/code/fixed_tables"
DB = f"{W}/raw/fitness_browser_20261212/feba.db"
REL = "/project/k10018/gspa-v3/gspa-v9.7/release/v97_layerB_pathway_region_kegg.parquet"
S2 = "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet"
P3 = "/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder/p3_pass2_full_predictions.parquet"
OWN = f"{W}/shared/fam_own_ko_modules_nonbanned.parquet"
BAN = "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/banlist_all_165902.parquet"
KOMOD = "/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs/kegg_link_ko_module.tsv"
T1, T2 = "T1_5PLUS_GE50PCT_GE3GEN", "T2_4PLUS_GE35PCT_GE2GEN"
SEED = 20261212
NB = 2000
t0 = time.time()


def log(*a):
    print(f"[{time.time()-t0:7.0f}s]", *a, flush=True)


ban = set(pq.read_table(BAN, columns=["fam_id"]).column("fam_id").to_pylist())
own_t = pq.read_table(OWN, columns=["fam_id", "has_own_ko", "own_ko_modules"])
own = {f: (h, set(m or [])) for f, h, m in zip(own_t.column("fam_id").to_pylist(), own_t.column("has_own_ko").to_pylist(), own_t.column("own_ko_modules").to_pylist())}
log("own table", len(own))


def own_flag(fam, M):
    if fam not in own or not own[fam][0]:
        return "none_no_orthology_label"
    mods = own[fam][1]
    if not mods:
        return "none_label_without_module"
    return "same" if M in mods else "different"


# ---------- calls by class ----------
calls = collections.defaultdict(dict)  # class -> fam -> (M, tier, ownflag)
t = pq.read_table(REL, columns=["fam_id", "statement", "rank_for_fam", "tier", "own_profile_module"])
t = t.filter(pc.and_(pc.equal(t.column("rank_for_fam"), 1), pc.is_in(t.column("tier"), value_set=__import__("pyarrow").array([T1, T2]))))
for f, m, tr, ow in zip(*[t.column(c).to_pylist() for c in ("fam_id", "statement", "tier", "own_profile_module")]):
    if f not in ban:
        calls["p1_real"][f] = (m, "T1" if tr == T1 else "T2", ow)
t = pq.read_table(S2, columns=["fam_id", "arm", "statement_kind", "statement", "rank_for_fam", "tier", "seq_comparison"],
                  filters=[("arm", "=", "contig_scrambled"), ("statement_kind", "=", "KEGG_MODULE"), ("rank_for_fam", "=", 1)])
for f, m, tr, sc in zip(*[t.column(c).to_pylist() for c in ("fam_id", "statement", "tier", "seq_comparison")]):
    if tr in (T1, T2) and f not in ban and sc != "REDACTED_EVAL_SET":
        calls["p1_contig_scrambled"][f] = (m, "T1" if tr == T1 else "T2", own_flag(f, m))
t = pq.read_table(P3, columns=["fam_id", "arm", "statement", "rank_for_fam", "pass1_tier", "pass2_tier", "is_pass2_only"],
                  filters=[("rank_for_fam", "=", 1)])
for f, arm, m, p1, p2, only in zip(*[t.column(c).to_pylist() for c in ("fam_id", "arm", "statement", "pass1_tier", "pass2_tier", "is_pass2_only")]):
    if f in ban or arm not in ("real", "contig_scrambled"):
        continue
    if only and p2 == T1:
        cls = "pass2_new_t1"
    elif p1 == T2 and p2 == T1:
        cls = "pass2_upgraded"
    elif only and p2 == T2:
        cls = "pass2_new_t2"
    else:
        continue
    key = cls + ("_real" if arm == "real" else "_contig_scrambled")
    calls[key][f] = (m, "T1" if p2 == T1 else "T2", own_flag(f, m))
log({k: len(v) for k, v in calls.items()})
any_real_call = set(calls["p1_real"]) | set(calls["pass2_new_t1_real"]) | set(calls["pass2_upgraded_real"]) | set(calls["pass2_new_t2_real"])

ko2mod = collections.defaultdict(set)
for line in open(KOMOD):
    a, b = line.rstrip("\n").split("\t")[:2]
    ko2mod[a.replace("ko:", "")].add(b.replace("md:", ""))

# ---------- protein -> family ----------
gene_fam = {}
for r in csv.DictReader(open(f"{W}/out/fb_protein_family.tsv"), delimiter="\t"):
    if r["status"] == "mapped":
        gene_fam[r["protein"]] = r["fam_id"]
log("mapped FB proteins", len(gene_fam))

# ---------- fixed module -> condition links ----------
mc = list(csv.DictReader(open(f"{FIX}/w5_module_condition_map.tsv"), delimiter="\t"))
stress_cls = collections.defaultdict(set)
for r in csv.DictReader(open(f"{FIX}/w5_stress_compound_classes.tsv"), delimiter="\t"):
    stress_cls[r["stress_class"]].add(r["fb_compound"])
SRC = {"carbon source": {"carbon source", "carbon source dark aerobic"}, "nitrogen source": {"nitrogen source"}, "sulfur source": {"sulfur source"}}

db = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
exps = collections.defaultdict(list)
for o, e, g, c1, med in db.execute("select orgId, expName, lower(expGroup), condition_1, media from Experiment"):
    exps[o].append((e, g, c1, med))


def linked_exps(o):
    """module -> set of expNames of organism o linked by the fixed table."""
    out = collections.defaultdict(set)
    for r in mc:
        conds = set(x.strip() for x in r["fb_conditions"].split(" | ") if x.strip())
        if not conds:
            continue
        cc = r["condition_class"]
        for e, g, c1, med in exps[o]:
            if cc in SRC and g in SRC[cc] and c1 in conds:
                out[r["module"]].add(e)
            elif cc == "nutrient dropout" and med in conds:
                out[r["module"]].add(e)
            elif cc == "stress" and g == "stress" and c1 in stress_cls.get(r["condition_key"], set()):
                out[r["module"]].add(e)
    return out


# FB's own KEGG assignment
fbko = collections.defaultdict(set)
for o, l, kg in db.execute("select b.orgId, b.locusId, m.kgroup from BestHitKEGG b join KEGGMember m on b.keggOrg=m.keggOrg and b.keggId=m.keggId"):
    fbko[(o, l)].add(kg)

orgs = [o for (o, n) in db.execute("select orgId, count(distinct expName) from GeneFitness group by orgId") if n >= 20]
log("organisms with >= 20 experiments", len(orgs))

rng = random.Random(SEED)
gene_rows = []   # one row per (class, target gene) for test 1 and 2
org_rows = []
for o in sorted(orgs):
    genes = list(db.execute("select locusId, scaffoldId, begin, end, strand from Gene where orgId=? order by scaffoldId, begin", (o,)))
    pos = {}
    for i, (l, sc, b, e, s) in enumerate(genes):
        pos[l] = (sc, i, s, b, e)
    # operon runs: same strand, gap <= 300 nt
    run = {}
    rid = 0
    for i, (l, sc, b, e, s) in enumerate(genes):
        if i == 0 or genes[i-1][1] != sc or genes[i-1][4] != s or b - genes[i-1][3] > 300:
            rid += 1
        run[l] = rid
    # fitness matrix
    fit = collections.defaultdict(dict)
    elist = sorted({e for (e,) in db.execute("select distinct expName from GeneFitness where orgId=?", (o,))})
    eidx = {e: k for k, e in enumerate(elist)}
    loci = []
    for l, e, f in db.execute("select locusId, expName, fit from GeneFitness where orgId=?", (o,)):
        fit[l][e] = f
    loci = sorted(fit)
    lidx = {l: k for k, l in enumerate(loci)}
    X = np.zeros((len(loci), len(elist)), dtype=np.float64)
    for l, d in fit.items():
        for e, f in d.items():
            X[lidx[l], eidx[e]] = f
    del fit
    C = np.corrcoef(X)
    sick = collections.defaultdict(set)
    for l, e in db.execute("select s.locusId, s.expName from SpecificPhenotype s join GeneFitness g on g.orgId=s.orgId and g.locusId=s.locusId and g.expName=s.expName where s.orgId=? and g.fit < 0", (o,)):
        sick[l].add(e)
    lexp = linked_exps(o)
    # members per module (catalog labels) and by FB KEGG
    fam_of = {l: gene_fam.get(f"{o}:{l}") for l in pos}
    members = collections.defaultdict(set)
    for l, fam in fam_of.items():
        if fam:
            for M in own.get(fam, (False, set()))[1]:
                members[M].add(l)
    fb_members = collections.defaultdict(set)
    for l in pos:
        for k in fbko.get((o, l), ()):
            for M in ko2mod.get(k, ()):
                fb_members[M].add(l)
    present_mods = [M for M, s in members.items() if s]
    msize = {M: len(members[M]) for M in present_mods}

    def eligible(g, mem, distant=False):
        sc, i, s, _, _ = pos[g]
        out = []
        for m in mem:
            if m == g or m not in lidx:
                continue
            sm, j, ss, _, _ = pos[m]
            if sm == sc:
                if distant and abs(i - j) <= 20:
                    continue
                if ss == s and (abs(i - j) <= 5 or run[m] == run[g]):
                    continue
            out.append(m)
        return out

    def maxcof(g, mem, distant=False, drop_exps=None):
        if g not in lidx:
            return None
        el = eligible(g, mem, distant)
        if not el:
            return None
        if drop_exps:
            keep = [k for e, k in eidx.items() if e not in drop_exps]
            if len(keep) < 20:
                return None
            xg = X[lidx[g], keep]
            vals = [np.corrcoef(xg, X[lidx[m], keep])[0, 1] for m in el]
            return None if np.all(np.isnan(vals)) else float(np.nanmax(vals))
        return float(np.nanmax([C[lidx[g], lidx[m]] for m in el])) if not np.all(np.isnan([C[lidx[g], lidx[m]] for m in el])) else None

    near_cache = {}

    def nearest(g, mem, M=None):
        if M is not None and (g, M) in near_cache:
            return near_cache[(g, M)]
        sc, i, s, _, _ = pos[g]
        best = None
        for m in mem:
            if m == g:
                continue
            sm, j, ss, _, _ = pos[m]
            if sm != sc:
                continue
            d = abs(i - j)
            if best is None or d < best[0]:
                best = (d, ss == s)
        if M is not None:
            near_cache[(g, M)] = best
        return best  # None if no member on the scaffold

    def hit(g, M):
        L = lexp.get(M, set())
        if not L or not sick.get(g):
            return None
        return 1 if (sick[g] & L) else 0

    def random_mods(M, need_lexp=False):
        pool = [m for m in present_mods if m != M and (not need_lexp or lexp.get(m))]
        if not pool:
            return []
        sz = msize.get(M, 0)
        near = [m for m in pool if abs(msize[m] - sz) <= max(1, 0.2 * sz)]
        if len(near) < 20:
            near = sorted(pool, key=lambda m: (abs(msize[m] - sz), m))[:20]
        return [rng.choice(near) for _ in range(100)]

    # control pools: uncalled genes
    uncalled_primary = [l for l, fam in fam_of.items() if fam and fam not in any_real_call and not own.get(fam, (False, set()))[1]]
    uncalled_alt = [l for l, fam in fam_of.items() if fam and fam not in any_real_call]
    n_t = 0
    for cls, cd in calls.items():
        for l, fam in fam_of.items():
            if not fam or fam not in cd:
                continue
            M, tier, ow = cd[fam]
            if ow not in ("none_no_orthology_label", "none_label_without_module"):
                continue
            n_t += 1
            mem = members.get(M, set())
            row = {"class": cls, "orgId": o, "locusId": l, "fam_id": fam, "module": M, "tier": tier, "own_flag": ow,
                   "fb_annot_in_module": int(l in fb_members.get(M, set())), "n_members": len(mem),
                   "n_eligible": len(eligible(l, mem)) if l in lidx else 0, "has_fitness": int(l in lidx)}
            row["max_cofit"] = maxcof(l, mem)
            row["max_cofit_distant"] = maxcof(l, mem, distant=True)
            row["max_cofit_fbmembers"] = maxcof(l, fb_members.get(M, set()))
            row["max_cofit_outside_linked"] = maxcof(l, mem, drop_exps=lexp.get(M)) if lexp.get(M) else row["max_cofit"]
            # control (ii)
            rm = random_mods(M)
            rv = [maxcof(l, members[m]) for m in rm]
            rv = [v for v in rv if v is not None]
            row["ctrl2_median"] = float(np.median(rv)) if rv else None
            row["ctrl2_p95"] = float(np.percentile(rv, 95)) if rv else None
            # control (i), primary and alternative pools
            nb = nearest(l, mem, M)
            for tag, pool in (("ctrl1", uncalled_primary), ("ctrl1alt", uncalled_alt)):
                cands = [c for c in pool if c != l and nearest(c, mem, M) == nb]
                widened = 0
                if not cands and nb is not None:
                    cands = [c for c in pool if c != l and nearest(c, mem, M) is not None and nearest(c, mem, M)[1] == nb[1] and abs(nearest(c, mem, M)[0] - nb[0]) == 1]
                    widened = 1
                cands = sorted(cands)
                rng.shuffle(cands)
                cv = [v for v in (maxcof(c, mem) for c in cands[:5]) if v is not None]
                row[f"{tag}_median"] = float(np.median(cv)) if cv else None
                row[f"{tag}_widened"] = widened
                hv = [v for v in (hit(c, M) for c in cands[:5]) if v is not None]
                row[f"{tag}_hit_mean"] = float(np.mean(hv)) if hv else None
            # test 2
            row["t2_hit"] = hit(l, M)
            rh = [hit(l, m) for m in random_mods(M, need_lexp=True)]
            rh = [v for v in rh if v is not None]
            row["t2_ctrl2_expected"] = float(np.mean(rh)) if rh else None
            row["t2_n_linked_exps"] = len(lexp.get(M, set()))
            row["n_sick_specific"] = len(sick.get(l, ()))
            gene_rows.append(row)
    org_rows.append({"orgId": o, "n_genes": len(pos), "n_with_fitness": len(lidx), "n_experiments": len(elist),
                     "n_mapped": sum(1 for f in fam_of.values() if f), "n_target_rows": n_t})
    log(o, org_rows[-1])

cols = list(gene_rows[0].keys())
with open(f"{O}/w5a_target_genes.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=cols)
    w.writeheader(); w.writerows(gene_rows)
with open(f"{O}/w5a_organisms.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=list(org_rows[0].keys()))
    w.writeheader(); w.writerows(org_rows)


# ---------- family-level statistics ----------
def fam_agg(rows, key):
    d = collections.defaultdict(list)
    for r in rows:
        if r.get(key) is not None:
            d[r["fam_id"]].append(r[key])
    return {f: float(np.mean(v)) for f, v in d.items()}


def paired(rows, a, b, thr):
    fa, fb = fam_agg(rows, a), fam_agg(rows, b)
    fams = sorted(set(fa) & set(fb))
    if not fams:
        return {"n_families": 0}
    A = np.array([fa[f] for f in fams]); B = np.array([fb[f] for f in fams])
    if thr is not None:
        A, B = (A >= thr).astype(float), (B >= thr).astype(float)
    r = np.random.default_rng(SEED)
    diffs = []
    for _ in range(NB):
        k = r.integers(0, len(fams), len(fams))
        diffs.append(A[k].mean() - B[k].mean())
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    return {"n_families": len(fams), "real": round(float(A.mean()), 4), "control": round(float(B.mean()), 4),
            "diff": round(float(A.mean() - B.mean()), 4), "ci95": [round(float(lo), 4), round(float(hi), 4)]}


def dist(rows, key):
    v = np.array(list(fam_agg(rows, key).values()))
    if len(v) == 0:
        return {"n_families": 0}
    return {"n_families": int(len(v)), "median": round(float(np.median(v)), 4), "q25": round(float(np.percentile(v, 25)), 4),
            "q75": round(float(np.percentile(v, 75)), 4), "share_ge_0.5": round(float((v >= 0.5).mean()), 4),
            "share_ge_0.8": round(float((v >= 0.8).mean()), 4)}


summary = {"organisms_ge20_experiments": len(orgs), "classes": {}}
for cls in sorted(calls):
    R = [r for r in gene_rows if r["class"] == cls]
    for split, RR in (("all", R), ("fb_annot_not_in_module", [r for r in R if not r["fb_annot_in_module"]]),
                      ("fb_annot_in_module", [r for r in R if r["fb_annot_in_module"]]),
                      ("tier1", [r for r in R if r["tier"] == "T1"]), ("tier2", [r for r in R if r["tier"] == "T2"])):
        s = {"n_target_genes": len(RR), "n_target_families": len({r["fam_id"] for r in RR}),
             "n_organisms": len({r["orgId"] for r in RR}),
             "test1_scorable_families": len(fam_agg(RR, "max_cofit")),
             "dist_real": dist(RR, "max_cofit"), "dist_ctrl1": dist(RR, "ctrl1_median"), "dist_ctrl2": dist(RR, "ctrl2_median"),
             "primary_vs_ctrl2_ge0.5": paired(RR, "max_cofit", "ctrl2_median", 0.5),
             "vs_ctrl2_ge0.8": paired(RR, "max_cofit", "ctrl2_median", 0.8),
             "vs_ctrl1_ge0.5": paired(RR, "max_cofit", "ctrl1_median", 0.5),
             "vs_ctrl1alt_ge0.5": paired(RR, "max_cofit", "ctrl1alt_median", 0.5),
             "distant_vs_ctrl2_ge0.5": paired(RR, "max_cofit_distant", "ctrl2_median", 0.5),
             "fbmembers_dist": dist(RR, "max_cofit_fbmembers"),
             "outside_linked_vs_ctrl2_ge0.5": paired(RR, "max_cofit_outside_linked", "ctrl2_median", 0.5),
             "share_above_own_random_p95": round(float(np.mean([r["max_cofit"] > r["ctrl2_p95"] for r in RR if r["max_cofit"] is not None and r["ctrl2_p95"] is not None])), 4) if any(r["max_cofit"] is not None and r["ctrl2_p95"] is not None for r in RR) else None,
             "test2_testable_families": len(fam_agg(RR, "t2_hit")),
             "test2_primary_vs_ctrl2": paired([r for r in RR if r["t2_hit"] is not None], "t2_hit", "t2_ctrl2_expected", None),
             "test2_real_share_families_ge0.5": dist([r for r in RR if r["t2_hit"] is not None], "t2_hit"),
             "test2_vs_ctrl1": paired([r for r in RR if r["t2_hit"] is not None], "t2_hit", "ctrl1_hit_mean", None)}
        summary["classes"].setdefault(cls, {})[split] = s
json.dump(summary, open(f"{O}/w5a_summary.json", "w"), indent=1)
log("done")
