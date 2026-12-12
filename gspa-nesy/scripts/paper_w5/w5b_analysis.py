#!/usr/bin/env python3
"""W5-b: measured growth and enzyme tests (BacDive) predicted from KEGG module completeness (plans/paper_w5.md s.4).

Arms: (i) own profile KOs only; (ii) + first-pass real calls (v9.7); (ii-b) + pass-2 classes; (iii) (ii) + W4 step calls;
controls through the same code: label-permuted arm calls, contig-scrambled arm calls, real calls with modules permuted
among called families (20 seeds). Outcomes ('+'/'-') are read here for the first time.
"""
import collections
import csv
import glob
import gzip
import json
import os
import random
import re
import time

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

W = "/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5"
O = f"{W}/out/w5b"
os.makedirs(O, exist_ok=True)
FIX = f"{W}/code/fixed_tables"
REL = "/project/k10018/gspa-v3/gspa-v9.7/release/v97_layerB_pathway_region_kegg.parquet"
S2 = "/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet"
P3 = "/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder/p3_pass2_full_predictions.parquet"
P4 = "/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p4_step/p4_step_predictions.parquet"
OWN = f"{W}/shared/fam_own_ko_modules_nonbanned.parquet"
BAN = "/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/banlist_all_165902.parquet"
DEFS = "/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs/kegg_modules_definitions.json.gz"
T1, T2 = "T1_5PLUS_GE50PCT_GE3GEN", "T2_4PLUS_GE35PCT_GE2GEN"
SEED, NB = 20261212, 2000
t0 = time.time()


def log(*a):
    print(f"[{time.time()-t0:7.0f}s]", *a, flush=True)


ban = set(pq.read_table(BAN, columns=["fam_id"]).column("fam_id").to_pylist())
own_t = pq.read_table(OWN, columns=["fam_id", "own_kos", "own_ko_modules"])
own_kos = {f: set(k or []) for f, k in zip(own_t.column("fam_id").to_pylist(), own_t.column("own_kos").to_pylist())}
own_mods = {f: set(k or []) for f, k in zip(own_t.column("fam_id").to_pylist(), own_t.column("own_ko_modules").to_pylist())}

# ---- module definitions -> top-level blocks ----
defs = json.load(gzip.open(DEFS, "rt"))


def split_top(s, sep=" "):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == sep and depth == 0:
            if cur.strip():
                out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur.strip())
    return out


def ev(expr, kos):
    expr = expr.strip()
    alts = split_top(expr, ",")
    if len(alts) > 1:
        return any(ev(a, kos) for a in alts)
    parts = split_top(expr, " ")
    if len(parts) > 1:
        return all(ev(p, kos) for p in parts)
    subs = split_top(expr, "+")
    if len(subs) > 1:
        return all(ev(p, kos) for p in subs)
    if expr.startswith("(") and expr.endswith(")"):
        return ev(expr[1:-1], kos)
    if expr.startswith("-") or expr == "--":
        return True
    e = re.sub(r"-K\d{5}", "", expr)  # optional subunits
    if re.fullmatch(r"K\d{5}", e):
        return e in kos
    if re.fullmatch(r"M\d{5}", e):
        return module_complete(e, kos)
    return False


blocks = {M: split_top(re.sub(r"\s+", " ", d["definition"])) for M, d in defs.items() if d.get("definition")}


def missing_blocks(M, kos):
    return [i for i, b in enumerate(blocks.get(M, [])) if not ev(b, kos)]


def module_complete(M, kos, fill=0, fill_kos=()):
    if M not in blocks:
        return False
    k2 = kos | set(fill_kos)
    miss = len(missing_blocks(M, k2)) - fill
    nb = len(blocks[M])
    return miss <= (1 if nb >= 3 else 0)


# ---- calls ----
def load_calls():
    c = collections.defaultdict(dict)
    t = pq.read_table(REL, columns=["fam_id", "statement", "rank_for_fam", "tier"])
    for f, m, r, tr in zip(*[t.column(x).to_pylist() for x in ("fam_id", "statement", "rank_for_fam", "tier")]):
        if r == 1 and tr in (T1, T2) and f not in ban:
            c["p1_real"][f] = m
    for arm in ("label_permuted", "contig_scrambled"):
        t = pq.read_table(S2, columns=["fam_id", "arm", "statement_kind", "statement", "rank_for_fam", "tier", "seq_comparison"],
                          filters=[("arm", "=", arm), ("statement_kind", "=", "KEGG_MODULE"), ("rank_for_fam", "=", 1)])
        for f, m, tr, sc in zip(*[t.column(x).to_pylist() for x in ("fam_id", "statement", "tier", "seq_comparison")]):
            if tr in (T1, T2) and f not in ban and sc != "REDACTED_EVAL_SET":
                c[f"p1_{arm}"][f] = m
    t = pq.read_table(P3, columns=["fam_id", "arm", "statement", "rank_for_fam", "pass1_tier", "pass2_tier", "is_pass2_only"],
                      filters=[("rank_for_fam", "=", 1), ("arm", "=", "real")])
    for f, m, p1, p2, only in zip(*[t.column(x).to_pylist() for x in ("fam_id", "statement", "pass1_tier", "pass2_tier", "is_pass2_only")]):
        if f in ban:
            continue
        if only and p2 == T1:
            c["pass2_new_t1"][f] = m
        elif p1 == T2 and p2 == T1:
            c["pass2_upgraded"][f] = m
        elif only and p2 == T2:
            c["pass2_new_t2"][f] = m
    t = pq.read_table(P4, columns=["fam_id", "arm", "module_id", "called_ko", "rank"])
    for f, a, m, k, r in zip(*[t.column(x).to_pylist() for x in ("fam_id", "arm", "module_id", "called_ko", "rank")]):
        if a in ("arm_A_unique_ec3", "arm_B_ranked_ec4") and r == 1 and k and f not in ban:
            c["p4_step"][f] = (m, k)
    return c


calls = load_calls()
log({k: len(v) for k, v in calls.items()})

# ---- strains, genomes, families ----
matched = list(csv.DictReader(open(f"{W}/out/bacdive_matched_genomes.tsv"), delimiter="\t"))
gid2strain = {}
for r in matched:
    for g in (r["genome_id"], r["alt_id"]):
        if g:
            gid2strain[g] = r["bacdive_id"]
genus = {r["bacdive_id"]: r["genus_gtdb"] or ("genus_unknown_" + r["bacdive_id"]) for r in matched}
strain_fams = collections.defaultdict(set)
pf = pq.ParquetFile(f"{W}/out/genome_families.parquet")
for b in pf.iter_batches(columns=["genome_id", "fam_id"], batch_size=2_000_000):
    for g, f in zip(b.column("genome_id").to_pylist(), b.column("fam_id").to_pylist()):
        s = gid2strain.get(g)
        if s and f not in ban:
            strain_fams[s].add(f)
log("strains with family content", len(strain_fams))

# ---- traits and outcomes ----
tm = list(csv.DictReader(open(f"{FIX}/w5b_trait_module_map.tsv"), delimiter="\t"))
test2key, key_mods, key_inf = {}, collections.defaultdict(set), {}
for r in tm:
    if r["modules"] and r["informative"] in ("yes", "no"):
        k = (r["test_type"], r["test_name"], r["kind_or_ec"])
        test2key[k] = r["trait_key"]
        key_mods[r["trait_key"]] |= set(r["modules"].split(";"))
        key_inf[r["trait_key"]] = r["informative"]
votes = collections.defaultdict(lambda: collections.Counter())
want = set(strain_fams)


def aslist(x):
    return x if isinstance(x, list) else ([] if x is None else [x])


for f in sorted(glob.glob(f"{W}/raw/bacdive_api_v2_20261212/bacdive_*.jsonl.gz")):
    for line in gzip.open(f, "rt"):
        d = json.loads(line)
        sid = str(d["bacdive_id"])
        if sid not in want:
            continue
        pm = d["record"].get("Physiology and metabolism", {}) or {}
        for m in aslist(pm.get("metabolite utilization")):
            if isinstance(m, dict):
                k = test2key.get(("metabolite", m.get("metabolite"), m.get("kind of utilization tested", "")))
                a = m.get("utilization activity")
                if k and a in ("+", "-"):
                    votes[(sid, k)][a] += 1
        for e in aslist(pm.get("enzymes")):
            if isinstance(e, dict):
                k = test2key.get(("enzyme", e.get("value"), e.get("ec", "")))
                a = e.get("activity")
                if k and a in ("+", "-"):
                    votes[(sid, k)][a] += 1
labels = {}
for (s, k), c in votes.items():
    if c["+"] != c["-"]:
        labels[(s, k)] = 1 if c["+"] > c["-"] else 0
log("strain-trait labels", len(labels))

# ---- predictions ----
strain_kos = {s: set().union(*[own_kos.get(f, set()) for f in fams]) if fams else set() for s, fams in strain_fams.items()}


def fills(s, cd, modfun=None):
    """module -> number of called families in strain s (own module != same) for call dict cd (fam -> module)."""
    out = collections.Counter()
    for f in strain_fams[s]:
        if f in cd:
            M = cd[f] if modfun is None else modfun(f)
            if M not in own_mods.get(f, set()):
                out[M] += 1
    return out


def predict(s, mods, fill=None, step_kos=()):
    kos = strain_kos[s]
    return int(any(module_complete(M, kos, (fill or {}).get(M, 0), step_kos) for M in mods))


def step_kos_for(s):
    return {k for f in strain_fams[s] if f in calls["p4_step"] for (m, k) in [calls["p4_step"][f]]}


keys = sorted({k for (s, k) in labels})
eligible = []
for k in keys:
    ss = [s for (s, kk) in labels if kk == k]
    pos = sum(labels[(s, k)] for s in ss)
    if len(ss) >= 20 and pos >= 5 and len(ss) - pos >= 5:
        eligible.append(k)
log("eligible traits", len(eligible), "of", len(keys))

rng = random.Random(SEED)
called = sorted(calls["p1_real"])
perm_dicts = []
for i in range(20):
    mods = [calls["p1_real"][f] for f in called]
    rng.shuffle(mods)
    perm_dicts.append(dict(zip(called, mods)))
p2all = {**calls["pass2_new_t1"], **calls["pass2_upgraded"]}

arms = {}
changed_fams = []
rows = []
for k in eligible:
    mods = key_mods[k]
    ss = sorted(s for (s, kk) in labels if kk == k)
    for s in ss:
        y = labels[(s, k)]
        r = {"trait_key": k, "informative": key_inf[k], "bacdive_id": s, "genus": genus[s], "label": y}
        r["pred_i"] = predict(s, mods)
        f_real = fills(s, calls["p1_real"])
        r["pred_ii"] = predict(s, mods, f_real)
        fb = f_real.copy(); fb.update(fills(s, p2all))
        r["pred_iib"] = predict(s, mods, fb)
        fc = f_real.copy(); fc.update(fills(s, calls["pass2_new_t2"]))
        r["pred_iib_newt2"] = predict(s, mods, fc)
        r["pred_iii"] = predict(s, mods, f_real, step_kos_for(s))
        r["pred_ctrl_labelperm"] = predict(s, mods, fills(s, calls["p1_label_permuted"]))
        r["pred_ctrl_contigscr"] = predict(s, mods, fills(s, calls["p1_contig_scrambled"]))
        for i, pd_ in enumerate(perm_dicts):
            r[f"pred_ctrl_modperm_{i}"] = predict(s, mods, fills(s, pd_))
        if r["pred_ii"] != r["pred_i"]:
            for f in strain_fams[s]:
                if f in calls["p1_real"] and calls["p1_real"][f] in mods and calls["p1_real"][f] not in own_mods.get(f, set()):
                    changed_fams.append((f, calls["p1_real"][f], k, s, int(r["pred_ii"] == y)))
        rows.append(r)
with open(f"{O}/w5b_wrong_to_right_families.tsv", "w", newline="") as fo:
    w = csv.writer(fo, delimiter="\t", lineterminator="\n")
    w.writerow(["fam_id", "module", "trait_key", "bacdive_id", "change_is_wrong_to_right"])
    w.writerows(x for x in changed_fams if x[4] == 1)
with open(f"{O}/w5b_changed_families_all.tsv", "w", newline="") as fo:
    w = csv.writer(fo, delimiter="\t", lineterminator="\n")
    w.writerow(["fam_id", "module", "trait_key", "bacdive_id", "change_is_wrong_to_right"])
    w.writerows(changed_fams)
log("prediction rows", len(rows))
cols = list(rows[0].keys())
with open(f"{O}/w5b_predictions.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=cols)
    w.writeheader(); w.writerows(rows)


def bacc(y, p):
    y, p = np.asarray(y), np.asarray(p)
    pos, neg = y == 1, y == 0
    if pos.sum() == 0 or neg.sum() == 0:
        return np.nan
    return 0.5 * ((p[pos] == 1).mean() + (p[neg] == 0).mean())


def boot_diff(R, a, b, by_trait=False):
    """Paired genus bootstrap (2,000 resamples of genera with replacement) of the mean over traits of
    bacc(a) - bacc(b). Vectorised on per-(trait, genus) counts."""
    gen = sorted({r["genus"] for r in R})
    tr = sorted({r["trait_key"] for r in R})
    gi = {g: i for i, g in enumerate(gen)}
    ti = {t: i for i, t in enumerate(tr)}
    A = np.zeros((len(tr), len(gen), 6))  # npos, nneg, tp_a, tn_a, tp_b, tn_b
    for r in R:
        y = r["label"]
        v = A[ti[r["trait_key"]], gi[r["genus"]]]
        v[0] += y; v[1] += 1 - y
        v[2] += y * r[a]; v[3] += (1 - y) * (1 - r[a])
        v[4] += y * r[b]; v[5] += (1 - y) * (1 - r[b])

    def stat(w):
        S = np.tensordot(A, w, axes=([1], [0]))  # traits x 6
        with np.errstate(invalid="ignore", divide="ignore"):
            ba = 0.5 * (S[:, 2] / S[:, 0] + S[:, 3] / S[:, 1])
            bb = 0.5 * (S[:, 4] / S[:, 0] + S[:, 5] / S[:, 1])
        d = ba - bb
        return float(np.nanmean(d)) if np.any(~np.isnan(d)) else np.nan
    obs = stat(np.ones(len(gen)))
    g = np.random.default_rng(SEED)
    bs = [stat(np.bincount(g.integers(0, len(gen), len(gen)), minlength=len(gen)).astype(float)) for _ in range(NB)]
    bs = [x for x in bs if not np.isnan(x)]
    lo, hi = (np.percentile(bs, [2.5, 97.5]) if bs else (np.nan, np.nan))
    return obs, float(lo), float(hi)


per_trait = []
for k in eligible:
    Rk = [r for r in rows if r["trait_key"] == k]
    y = [r["label"] for r in Rk]
    out = {"trait_key": k, "informative": key_inf[k], "modules": ";".join(sorted(key_mods[k])), "n_strains": len(Rk),
           "n_pos": sum(y), "n_genera": len({r["genus"] for r in Rk})}
    for a in ("pred_i", "pred_ii", "pred_iib", "pred_iib_newt2", "pred_iii", "pred_ctrl_labelperm", "pred_ctrl_contigscr"):
        out["bacc_" + a[5:]] = round(bacc(y, [r[a] for r in Rk]), 4)
    for a in ("pred_ii", "pred_iib", "pred_iii", "pred_ctrl_labelperm", "pred_ctrl_contigscr"):
        ch = [r for r in Rk if r[a] != r["pred_i"]]
        out[f"n_changed_{a[5:]}"] = len(ch)
        out[f"wrong_to_right_{a[5:]}"] = sum(1 for r in ch if r[a] == r["label"])
        out[f"right_to_wrong_{a[5:]}"] = sum(1 for r in ch if r["pred_i"] == r["label"])
    d, lo, hi = boot_diff(Rk, "pred_ii", "pred_i")
    out["diff_ii_i"], out["ci_lo"], out["ci_hi"] = round(d, 4), round(lo, 4), round(hi, 4)
    per_trait.append(out)
with open(f"{O}/w5b_per_trait.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=list(per_trait[0].keys()))
    w.writeheader(); w.writerows(per_trait)

R = [r for r in rows if r["informative"] == "yes"]
summ = {"n_strains_matched": len(matched), "n_strains_with_families": len(strain_fams), "n_eligible_traits": len(eligible),
        "n_informative_traits": len({r['trait_key'] for r in R}), "n_strain_trait_pairs_informative": len(R)}
for a in ("pred_ii", "pred_iib", "pred_iib_newt2", "pred_iii", "pred_ctrl_labelperm", "pred_ctrl_contigscr"):
    d, lo, hi = boot_diff(R, a, "pred_i")
    ch = [r for r in R if r[a] != r["pred_i"]]
    wr = sum(1 for r in ch if r[a] == r["label"]); rw = len(ch) - wr
    from math import comb
    n = wr + rw
    p = sum(comb(n, i) for i in range(max(wr, rw), n + 1)) * 2 / 2 ** n if n else 1.0
    summ[a[5:]] = {"pooled_mean_diff_vs_i": round(d, 4), "ci95": [round(lo, 4), round(hi, 4)], "n_changed": len(ch),
                   "wrong_to_right": wr, "right_to_wrong": rw, "binom_two_sided_p": round(min(1.0, p), 6)}
perm = []
for i in range(20):
    d, _, _ = boot_diff(R, f"pred_ctrl_modperm_{i}", "pred_i") if False else (None, None, None)
    tr = sorted({r["trait_key"] for r in R})
    ds = []
    for k in tr:
        Rk = [r for r in R if r["trait_key"] == k]
        y = [r["label"] for r in Rk]
        ds.append(bacc(y, [r[f"pred_ctrl_modperm_{i}"] for r in Rk]) - bacc(y, [r["pred_i"] for r in Rk]))
    perm.append(float(np.nanmean(ds)))
summ["module_permuted_pooled_diffs_20_seeds"] = [round(x, 4) for x in perm]
summ["real_above_all_module_permuted"] = bool(summ["ii"]["pooled_mean_diff_vs_i"] > max(perm))
json.dump(summ, open(f"{O}/w5b_summary.json", "w"), indent=1)
log("done", json.dumps(summ)[:2000])
