#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 03:
Expands shared/donor_labels_clean.parquet (23.3M non-banned, non-AntiFam donor families;
0 overlap with the 165,902 banlist) into standardized donor label tables for S1, S2, S4, and S6:
  1. shared/donor_labels_ec4_ko_sub_gomf.parquet (for S1 & S6: EC4, KO, TRANSPORTER_SUBSTRATE, GO_MF)
  2. shared/donor_labels_kegg_mod_gobp.parquet (for S2: KEGG_MODULE, GO_BP [IA >= 2.0])
  3. shared/donor_labels_complex_subunits.parquet (for S4: GO_CC_COMPLEX [GO:0032991 desc, IA >= 4.0], KEGG_COMPLEX_MODULE)
  4. shared/dev_truth_clean.parquet (strictly for the 79,635 non-banned dev families, with
     annotator_stratum = TWO_ANNOTATORS_AGREE / ONE_ANNOTATOR_BLANK / UNANNOTATED for S1's two-regime test)

ZERO v9.5 neural predictions are ever used as donor labels; ZERO banned families ever enter!
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/shared")
REFS_CTX = SHARED / "refs_ctx"
REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
ATLAS_REFS = Path("/scratch/project/k10018/gspa-v3/atlas-refinement-v2/in/refs")

EC4_RE = re.compile(r"\b(\d+\.\d+\.\d+\.\d+)\b")
KO_RE = re.compile(r"\b(K\d{5})\b")
MOD_RE = re.compile(r"\b(M\d{5})\b")
PFAM_RE = re.compile(r"\b(PF\d{5})\b")
HAMAP_RE = re.compile(r"\b(MF_\d{5})\b")
GO_RE = re.compile(r"GO:\d{7}")
UNIPROT_RE = re.compile(r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b")

# Generic CC ancestors to exclude from specific protein-complex labels
GENERIC_CC_EXCL = {
    "GO:0005575", "GO:0110165", "GO:0032991", "GO:0043226", "GO:0043229",
    "GO:0043228", "GO:0043232", "GO:0005622", "GO:0005737", "GO:0016020",
    "GO:0005886", "GO:0071944", "GO:0098796", "GO:0098797", "GO:1902494",
    "GO:1990204", "GO:1990351",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_go_ontology() -> tuple[dict[str, str], dict[str, float], dict[str, set[str]], set[str]]:
    """Returns (go_aspect, go_ia, child_to_ancs, complex_cc_terms)."""
    go_aspect: dict[str, str] = {}
    go_obs: set[str] = set()
    cur_id = ""
    cur_ns = ""
    cur_obs = False
    with gzip.open(REFS_CTX / "go-basic.obo.gz", "rt", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if line == "[Term]":
                if cur_id and not cur_obs and cur_ns:
                    go_aspect[cur_id] = cur_ns
                cur_id = cur_ns = ""
                cur_obs = False
            elif line.startswith("id: "):
                cur_id = line[4:].strip()
            elif line.startswith("namespace: "):
                ns = line[11:].strip()
                cur_ns = {"molecular_function": "MF", "biological_process": "BP", "cellular_component": "CC"}.get(ns, "")
            elif line == "is_obsolete: true":
                cur_obs = True
        if cur_id and not cur_obs and cur_ns:
            go_aspect[cur_id] = cur_ns

    go_ia: dict[str, float] = {}
    with open(REFS_CTX / "IA.tsv") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            ps = line.split("\t")
            if len(ps) >= 2:
                try:
                    go_ia[ps[0].strip()] = float(ps[1])
                except ValueError:
                    pass

    child_to_ancs: dict[str, set[str]] = defaultdict(set)
    anc_to_descs: dict[str, set[str]] = defaultdict(set)
    with open(REFS_CTX / "go-dag.tsv") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                c, a = ps[0].strip(), ps[1].strip()
                child_to_ancs[c].add(a)
                anc_to_descs[a].add(c)
    for g in go_aspect:
        child_to_ancs[g].add(g)

    # Specific prokaryotic protein-containing complexes: descendants of GO:0032991 with IA >= 4.0
    complex_desc = anc_to_descs.get("GO:0032991", set())
    complex_cc_terms = {
        g for g in complex_desc
        if go_aspect.get(g) == "CC" and go_ia.get(g, 0.0) >= 4.0 and g not in GENERIC_CC_EXCL
    }
    return go_aspect, go_ia, child_to_ancs, complex_cc_terms


def load_mapping_tables() -> dict:
    # 1. KO -> KEGG module (official kegg_link_ko_module.tsv)
    ko_to_mods: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "kegg_link_ko_module.tsv") as f:
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                md = ps[1].replace("md:", "").strip()
                if KO_RE.fullmatch(ko) and MOD_RE.fullmatch(md):
                    ko_to_mods[ko].add(md)

    # Identify structural complex KEGG modules (from kegg_modules_definitions.json.gz or name keywords)
    complex_mods: set[str] = set()
    mod_def_gz = ATLAS_REFS / "kegg_modules_definitions.json.gz"
    if mod_def_gz.exists():
        with gzip.open(mod_def_gz, "rt", encoding="utf-8") as f:
            mdefs = json.load(f)
        if isinstance(mdefs, dict):
            entries = mdefs.get("modules", mdefs)
            for mid, obj in entries.items():
                if not MOD_RE.fullmatch(str(mid)):
                    continue
                txt = json.dumps(obj).lower()
                if '"type": "complex"' in txt or "complex" in str(obj.get("class", "")).lower() or "transport system" in str(obj.get("name", "")).lower() or "atpase" in str(obj.get("name", "")).lower() or "synthase" in str(obj.get("name", "")).lower() or "ribosome" in str(obj.get("name", "")).lower() or "polymerase" in str(obj.get("name", "")).lower() or "secretion system" in str(obj.get("name", "")).lower():
                    complex_mods.add(mid)
    # Also scan kegg_list_module.tsv for structural complexes
    with open(ATLAS_REFS / "kegg_list_module.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2 and MOD_RE.fullmatch(ps[0].strip()):
                nm = ps[1].lower()
                if any(k in nm for k in ("complex", "transport system", "secretion system", "atpase", "atp synthase", "dehydrogenase", "reductase", "oxidase", "ribosome", "polymerase", "flagellar", "chaperonin", "proteasome")):
                    complex_mods.add(ps[0].strip())

    # 2. KO -> EC4 (from kegg_list_ko.tsv + ko_ec.tsv)
    ko_to_ecs: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "kegg_list_ko.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                ko = ps[0].replace("ko:", "").strip()
                if KO_RE.fullmatch(ko):
                    for ec in EC4_RE.findall(ps[1]):
                        ko_to_ecs[ko].add(ec)
    if (REFS_CTX / "ko_ec.tsv").exists():
        with open(REFS_CTX / "ko_ec.tsv") as f:
            for line in f:
                ps = line.strip().split("\t")
                if len(ps) >= 2:
                    ko = ps[0].replace("ko:", "").strip()
                    ec = ps[1].replace("ec:", "").strip()
                    if KO_RE.fullmatch(ko) and EC4_RE.fullmatch(ec):
                        ko_to_ecs[ko].add(ec)

    # 3. ec2go, pfam2go, hamap2go
    ec_to_go: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "ec2go") as f:
        for line in f:
            if line.startswith("!") or " > " not in line:
                continue
            lhs, rhs = line.strip().split(" > ", 1)
            ec = lhs.replace("EC:", "").strip()
            gos = GO_RE.findall(rhs)
            if EC4_RE.fullmatch(ec):
                ec_to_go[ec].update(gos)

    pfam_to_go: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "pfam2go") as f:
        for line in f:
            if line.startswith("!") or " > " not in line:
                continue
            lhs, rhs = line.strip().split(" > ", 1)
            m = PFAM_RE.search(lhs)
            if m:
                pfam_to_go[m.group(1)].update(GO_RE.findall(rhs))

    hamap_to_go: dict[str, set[str]] = defaultdict(set)
    if (ATLAS_REFS / "hamap2go").exists():
        with open(ATLAS_REFS / "hamap2go") as f:
            for line in f:
                if line.startswith("!") or " > " not in line:
                    continue
                lhs, rhs = line.strip().split(" > ", 1)
                m = HAMAP_RE.search(lhs)
                if m:
                    hamap_to_go[m.group(1)].update(GO_RE.findall(rhs))

    # 4. KO -> Rhea -> GO
    ko_to_rn: dict[str, set[str]] = defaultdict(set)
    if (REFS_CTX / "ko_rn.tsv").exists():
        with open(REFS_CTX / "ko_rn.tsv") as f:
            for line in f:
                ps = line.strip().split("\t")
                if len(ps) >= 2:
                    ko = ps[0].replace("ko:", "").strip()
                    rn = ps[1].replace("rn:", "").strip()
                    if KO_RE.fullmatch(ko) and rn.startswith("R"):
                        ko_to_rn[ko].add(rn)
    rn_to_rhea: dict[str, set[str]] = defaultdict(set)
    if (REFS_CTX / "rhea2kegg.tsv").exists():
        with open(REFS_CTX / "rhea2kegg.tsv") as f:
            hdr = f.readline()
            for line in f:
                ps = line.strip().split("\t")
                if len(ps) >= 4:
                    rhea_id = ps[0].strip()
                    kegg_rn = ps[3].strip()
                    if kegg_rn.startswith("R"):
                        rn_to_rhea[kegg_rn].add(rhea_id)
    rhea_to_go: dict[str, set[str]] = defaultdict(set)
    if (ATLAS_REFS / "rhea2go").exists():
        with open(ATLAS_REFS / "rhea2go") as f:
            for line in f:
                if line.startswith("!") or " > " not in line:
                    continue
                lhs, rhs = line.strip().split(" > ", 1)
                rh = lhs.replace("RHEA:", "").strip()
                rhea_to_go[rh].update(GO_RE.findall(rhs))
    ko_to_rhea_go: dict[str, set[str]] = defaultdict(set)
    for ko, rns in ko_to_rn.items():
        for rn in rns:
            for rh in rn_to_rhea.get(rn, ()):
                ko_to_rhea_go[ko].update(rhea_to_go.get(rh, ()))

    # 5. KO -> Transporter substrate (strictly from official KEGG KO transport descriptions in kegg_list_ko.tsv)
    #    AND TCDB GO -> substrate map (tcdb_go.tsv + tcdb_substrates.tsv)
    tcdb_to_subs: dict[str, set[str]] = defaultdict(set)
    with open(ATLAS_REFS / "tcdb_substrates.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                tc = ps[0].strip()
                for tok in ps[1].split("|"):
                    tok = tok.strip()
                    if tok and ";" in tok and not tok.endswith(";molecule"):
                        tcdb_to_subs[tc].add(tok)
    go_to_tcdb_subs: dict[str, Counter] = defaultdict(Counter)
    with open(ATLAS_REFS / "tcdb_go.tsv") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 2:
                gid, tc = ps[0].strip(), ps[1].strip()
                if gid in tcdb_to_subs or tc in tcdb_to_subs:
                    for sub in tcdb_to_subs.get(tc, ()):
                        go_to_tcdb_subs[gid][sub] += 1
    # Keep only GO terms that uniquely/strongly (>80% purity, >=2 TCDB entries) specify a single substrate!
    go_to_clean_sub: dict[str, str] = {}
    for gid, cnt in go_to_tcdb_subs.items():
        tot = sum(cnt.values())
        top_sub, top_n = cnt.most_common(1)[0]
        if tot >= 2 and (top_n / tot) >= 0.80:
            go_to_clean_sub[gid] = top_sub

    # 6. Swiss-Prot accession -> EC4 & GO (from refs/sprot_all_tax_ec_go.tsv.gz)
    sprot_to_ec: dict[str, set[str]] = defaultdict(set)
    sprot_to_go: dict[str, set[str]] = defaultdict(set)
    sp_gz = REFS_V96 / "sprot_all_tax_ec_go.tsv.gz"
    if sp_gz.exists():
        with gzip.open(sp_gz, "rt", encoding="utf-8", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            i_acc = 0
            i_ec = next((i for i, c in enumerate(hdr) if "ec" in c.lower()), -1)
            i_go = next((i for i, c in enumerate(hdr) if "go" in c.lower() or "ontology" in c.lower()), -1)
            for line in f:
                ps = line.rstrip("\n").split("\t")
                if len(ps) <= i_acc:
                    continue
                acc = ps[i_acc].strip()
                if i_ec >= 0 and i_ec < len(ps) and ps[i_ec]:
                    for ec in EC4_RE.findall(ps[i_ec]):
                        sprot_to_ec[acc].add(ec)
                if i_go >= 0 and i_go < len(ps) and ps[i_go]:
                    gos = GO_RE.findall(ps[i_go])
                    if gos:
                        sprot_to_go[acc].update(gos)

    return {
        "ko_to_mods": ko_to_mods,
        "complex_mods": complex_mods,
        "ko_to_ecs": ko_to_ecs,
        "ec_to_go": ec_to_go,
        "pfam_to_go": pfam_to_go,
        "hamap_to_go": hamap_to_go,
        "ko_to_rhea_go": ko_to_rhea_go,
        "go_to_clean_sub": go_to_clean_sub,
        "sprot_to_ec": sprot_to_ec,
        "sprot_to_go": sprot_to_go,
    }


def main() -> None:
    t0 = time.time()
    print("=== [1/3] Loading GO ontology and official mapping tables ===", flush=True)
    go_aspect, go_ia, child_to_ancs, complex_cc_terms = load_go_ontology()
    maps = load_mapping_tables()
    print(
        f"  Loaded GO terms={len(go_aspect):,}, complex_cc={len(complex_cc_terms):,}, "
        f"ko->mod={len(maps['ko_to_mods']):,}, complex_mods={len(maps['complex_mods']):,}, "
        f"ko->ec={len(maps['ko_to_ecs']):,}, pfam->go={len(maps['pfam_to_go']):,}, "
        f"sprot->go={len(maps['sprot_to_go']):,}, go->sub={len(maps['go_to_clean_sub']):,} ({time.time()-t0:.1f}s)",
        flush=True,
    )

    # Pre-load dev_clean_all set and verify banlist exclusion
    dev_tbl = pq.read_table(SHARED / "dev_clean_all.parquet")
    dev_set = set(dev_tbl["fam_id"].to_pylist())
    ban_set = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())

    # Stream shared/donor_labels_clean.parquet in batches and emit 3 compact donor tables
    print("=== [2/3] Expanding 23.3M clean non-banned donor families into S1/S2/S4/S6 label tables ===", flush=True)
    pf = pq.ParquetFile(SHARED / "donor_labels_clean.parquet")

    s1_schema = pa.schema([
        ("fam_int", pa.int32()),
        ("fam_id", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
    ])
    s2_schema = pa.schema([
        ("fam_int", pa.int32()),
        ("fam_id", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
        ("go_ia", pa.float32()),
    ])
    s4_schema = pa.schema([
        ("fam_int", pa.int32()),
        ("fam_id", pa.string()),
        ("statement_kind", pa.string()),
        ("statement", pa.string()),
    ])

    w_s1 = pq.ParquetWriter(SHARED / "donor_labels_ec4_ko_sub_gomf.parquet", s1_schema, compression="zstd")
    w_s2 = pq.ParquetWriter(SHARED / "donor_labels_kegg_mod_gobp.parquet", s2_schema, compression="zstd")
    w_s4 = pq.ParquetWriter(SHARED / "donor_labels_complex_subunits.parquet", s4_schema, compression="zstd")

    dev_annot_strata: dict[str, dict] = {}
    counts = Counter()

    ko_to_mods = maps["ko_to_mods"]
    complex_mods = maps["complex_mods"]
    ko_to_ecs = maps["ko_to_ecs"]
    ec_to_go = maps["ec_to_go"]
    pfam_to_go = maps["pfam_to_go"]
    hamap_to_go = maps["hamap_to_go"]
    ko_to_rhea_go = maps["ko_to_rhea_go"]
    go_to_clean_sub = maps["go_to_clean_sub"]
    sprot_to_ec = maps["sprot_to_ec"]
    sprot_to_go = maps["sprot_to_go"]

    for bi, batch in enumerate(pf.iter_batches(batch_size=250_000)):
        fints = batch["fam_int"].to_pylist()
        fids = batch["fam_id"].to_pylist()
        pfams = batch["pfam"].to_pylist()
        kos = batch["ko_raw"].to_pylist()
        ecs = batch["ec_raw"].to_pylist()
        mods = batch["kegg_mod_raw"].to_pylist()
        hamaps = batch["hamap"].to_pylist()
        spts = batch["sprot_exp"].to_pylist()

        s1_fi, s1_id, s1_sk, s1_st = [], [], [], []
        s2_fi, s2_id, s2_sk, s2_st, s2_ia = [], [], [], [], []
        s4_fi, s4_id, s4_sk, s4_st = [], [], [], []

        for fi, fid, pf_s, ko_s, ec_s, md_s, hm_s, sp_s in zip(fints, fids, pfams, kos, ecs, mods, hamaps, spts):
            assert fid not in ban_set, f"FATAL LEAK: banned family {fid} in donor_labels_clean!"
            counts["donors_scanned"] += 1

            # Parse tokens
            ko_set = set(KO_RE.findall(ko_s)) if ko_s else set()
            ec_set = set(EC4_RE.findall(ec_s)) if ec_s else set()
            mod_set = set(MOD_RE.findall(md_s)) if md_s else set()
            pf_set = set(PFAM_RE.findall(pf_s)) if pf_s else set()
            hm_set = set(HAMAP_RE.findall(hm_s)) if hm_s else set()
            sp_accs = set(UNIPROT_RE.findall(sp_s)) if sp_s else set()

            # Track annotator presence for dev two-regime audit (eggNOG/KOfam vs Pfam/HAMAP/Swiss-Prot)
            has_kegg_ann = bool(ko_set or ec_set or mod_set)
            has_dom_sp_ann = bool(pf_set or hm_set or sp_accs)

            # Expand KO -> EC4 & KO -> KEGG Module
            for k in ko_set:
                mod_set.update(ko_to_mods.get(k, ()))
                # Only add KO->EC4 when KO maps unambiguously (<= 2 ECs)
                kecs = ko_to_ecs.get(k)
                if kecs and len(kecs) <= 2:
                    ec_set.update(kecs)
            for acc in sp_accs:
                ec_set.update(sprot_to_ec.get(acc, ()))

            # Collect direct GO terms strictly from official curated maps (zero v9.5 calls!)
            direct_go: set[str] = set()
            for ec in ec_set:
                direct_go.update(ec_to_go.get(ec, ()))
            for k in ko_set:
                direct_go.update(ko_to_rhea_go.get(k, ()))
            for p in pf_set:
                direct_go.update(pfam_to_go.get(p, ()))
            for h in hm_set:
                direct_go.update(hamap_to_go.get(h, ()))
            for acc in sp_accs:
                direct_go.update(sprot_to_go.get(acc, ()))

            # Propagate GO up DAG (keeping informative terms IA >= 2.0)
            mf_go: set[str] = set()
            bp_go: set[str] = set()
            cc_cx: set[str] = set()
            subs: set[str] = set()

            for g in direct_go:
                if g in go_to_clean_sub:
                    subs.add(go_to_clean_sub[g])
                for anc in child_to_ancs.get(g, (g,)):
                    asp = go_aspect.get(anc)
                    ia = go_ia.get(anc, 0.0)
                    if asp == "MF" and ia >= 2.0 and anc != "GO:0003674":
                        mf_go.add(anc)
                    elif asp == "BP" and ia >= 2.0 and anc != "GO:0008150":
                        bp_go.add(anc)
                    elif anc in complex_cc_terms:
                        cc_cx.add(anc)

            # Emit S1/S6 exact-function labels (EC4, KO, TRANSPORTER_SUBSTRATE, and most-specific MF GO IA>=3.5 to keep compact!)
            for ec in sorted(ec_set):
                s1_fi.append(fi); s1_id.append(fid); s1_sk.append("EC4"); s1_st.append(f"EC:{ec}")
                counts["s1_EC4"] += 1
            for k in sorted(ko_set):
                s1_fi.append(fi); s1_id.append(fid); s1_sk.append("KO"); s1_st.append(k)
                counts["s1_KO"] += 1
            for sb in sorted(subs):
                s1_fi.append(fi); s1_id.append(fid); s1_sk.append("TRANSPORTER_SUBSTRATE"); s1_st.append(sb)
                counts["s1_SUB"] += 1
            # Keep direct + specific MF GO (IA >= 3.0) so table stays crisp and informative
            for g in sorted(mf_go):
                if go_ia.get(g, 0.0) >= 3.0 or g in direct_go:
                    s1_fi.append(fi); s1_id.append(fid); s1_sk.append("GO_MF"); s1_st.append(g)
                    counts["s1_GO_MF"] += 1

            # Emit S2 pathway/process labels (KEGG_MODULE, GO_BP IA >= 2.0)
            for md in sorted(mod_set):
                s2_fi.append(fi); s2_id.append(fid); s2_sk.append("KEGG_MODULE"); s2_st.append(md); s2_ia.append(0.0)
                counts["s2_KEGG_MODULE"] += 1
            for g in sorted(bp_go):
                s2_fi.append(fi); s2_id.append(fid); s2_sk.append("GO_BP"); s2_st.append(g); s2_ia.append(float(go_ia.get(g, 0.0)))
                counts["s2_GO_BP"] += 1

            # Emit S4 complex subunit labels (GO_CC_COMPLEX, KEGG_COMPLEX_MODULE)
            for g in sorted(cc_cx):
                s4_fi.append(fi); s4_id.append(fid); s4_sk.append("GO_CC_COMPLEX"); s4_st.append(g)
                counts["s4_GO_CC_COMPLEX"] += 1
            for md in sorted(mod_set & complex_mods):
                s4_fi.append(fi); s4_id.append(fid); s4_sk.append("KEGG_COMPLEX_MODULE"); s4_st.append(md)
                counts["s4_KEGG_COMPLEX_MODULE"] += 1

            # Record dev annotator stratum (STRICTLY for dev_set, ZERO banned!)
            if fid in dev_set:
                if has_kegg_ann and has_dom_sp_ann:
                    astrat = "TWO_ANNOTATORS_PRESENT"
                elif has_kegg_ann or has_dom_sp_ann:
                    astrat = "ONE_ANNOTATOR_BLANK"
                else:
                    astrat = "UNANNOTATED"
                dev_annot_strata[fid] = {
                    "fam_int": fi,
                    "annotator_stratum": astrat,
                    "has_kegg_ann": has_kegg_ann,
                    "has_dom_sp_ann": has_dom_sp_ann,
                    "n_ec4": len(ec_set),
                    "n_ko": len(ko_set),
                    "n_mod": len(mod_set),
                    "n_gobp": len(bp_go),
                    "n_gomf": len(mf_go),
                    "n_complex": len(cc_cx) + len(mod_set & complex_mods),
                }

        if s1_fi:
            w_s1.write_table(pa.table({
                "fam_int": pa.array(s1_fi, type=pa.int32()),
                "fam_id": pa.array(s1_id, type=pa.string()),
                "statement_kind": pa.array(s1_sk, type=pa.string()),
                "statement": pa.array(s1_st, type=pa.string()),
            }))
        if s2_fi:
            w_s2.write_table(pa.table({
                "fam_int": pa.array(s2_fi, type=pa.int32()),
                "fam_id": pa.array(s2_id, type=pa.string()),
                "statement_kind": pa.array(s2_sk, type=pa.string()),
                "statement": pa.array(s2_st, type=pa.string()),
                "go_ia": pa.array(s2_ia, type=pa.float32()),
            }))
        if s4_fi:
            w_s4.write_table(pa.table({
                "fam_int": pa.array(s4_fi, type=pa.int32()),
                "fam_id": pa.array(s4_id, type=pa.string()),
                "statement_kind": pa.array(s4_sk, type=pa.string()),
                "statement": pa.array(s4_st, type=pa.string()),
            }))
        if (bi + 1) % 20 == 0:
            print(f"  batch {bi+1}: scanned {counts['donors_scanned']:,} donors ({time.time()-t0:.1f}s)", flush=True)

    w_s1.close()
    w_s2.close()
    w_s4.close()

    # Write dev_annot_strata.parquet cleanly merged with dev_clean_all.parquet
    d_fids = dev_tbl["fam_id"].to_pylist()
    d_strats = dev_tbl["stratum"].to_pylist()
    d_in_ctx = dev_tbl["in_ctx_dev"].to_pylist()
    d_fold = dev_tbl["dev_fold"].to_pylist()
    out_dev = pa.table({
        "fam_id": pa.array(d_fids, type=pa.string()),
        "stratum": pa.array(d_strats, type=pa.string()),
        "in_ctx_dev": pa.array(d_in_ctx, type=pa.bool_()),
        "dev_fold": pa.array(d_fold, type=pa.string()),
        "annotator_stratum": pa.array([dev_annot_strata.get(f, {}).get("annotator_stratum", "UNANNOTATED") for f in d_fids], type=pa.string()),
        "has_kegg_ann": pa.array([dev_annot_strata.get(f, {}).get("has_kegg_ann", False) for f in d_fids], type=pa.bool_()),
        "has_dom_sp_ann": pa.array([dev_annot_strata.get(f, {}).get("has_dom_sp_ann", False) for f in d_fids], type=pa.bool_()),
        "n_ec4": pa.array([dev_annot_strata.get(f, {}).get("n_ec4", 0) for f in d_fids], type=pa.int32()),
        "n_ko": pa.array([dev_annot_strata.get(f, {}).get("n_ko", 0) for f in d_fids], type=pa.int32()),
        "n_mod": pa.array([dev_annot_strata.get(f, {}).get("n_mod", 0) for f in d_fids], type=pa.int32()),
        "n_gobp": pa.array([dev_annot_strata.get(f, {}).get("n_gobp", 0) for f in d_fids], type=pa.int32()),
        "n_gomf": pa.array([dev_annot_strata.get(f, {}).get("n_gomf", 0) for f in d_fids], type=pa.int32()),
        "n_complex": pa.array([dev_annot_strata.get(f, {}).get("n_complex", 0) for f in d_fids], type=pa.int32()),
    })
    pq.write_table(out_dev, SHARED / "dev_annot_strata_clean.parquet", compression="zstd")

    dev_str_counts = Counter(out_dev["annotator_stratum"].to_pylist())
    audit = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "counts": dict(counts),
        "dev_annotator_strata": dict(dev_str_counts),
        "outputs": {
            fn: {"bytes": (SHARED / fn).stat().st_size, "sha256": sha256_file(SHARED / fn)}
            for fn in [
                "donor_labels_ec4_ko_sub_gomf.parquet",
                "donor_labels_kegg_mod_gobp.parquet",
                "donor_labels_complex_subunits.parquet",
                "dev_annot_strata_clean.parquet",
            ]
        },
    }
    with open(SHARED / "ctx_shared_03_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
