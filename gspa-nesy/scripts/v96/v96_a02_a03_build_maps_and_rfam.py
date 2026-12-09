#!/usr/bin/env python3
"""GSPA v9.6 Stage A0.2 + A0.3 — Statement->GO Crosswalk & Curated Riboswitch CM DB.

Builds two audited, reproducible assets under /scratch/project/k10018/gspa-v3/gspa-v9.6/work/a02_go_and_rfam/:
  1. Curated Prokaryotic Riboswitch / T-Box / Leader CM database (58 CMs extracted via cmfetch from
     /project/k10018/sw/db/bakta-6.0/db/ncRNA-regions.i1m and pressed with cmpress, ignoring the
     corrupt 492-byte HTML bakta-6.0/db/rfam-go.tsv) + hand-audited ligand->ChEBI->GO table:
       - v96_riboswitches.cm (+ .i1f/.i1i/.i1m/.i1p)
       - v96_riboswitch_panel_curated.tsv
  2. Unified Typed-Assertion -> GO Crosswalk covering EC4, EC3, KO, RIBOSWITCH_TM, RIBOSWITCH_SOL,
     and SYSTEM_ANCHOR, 100% validated against go-basic.obo.gz (zero obsolete terms), go-dag.tsv,
     and IA.tsv (including max propagated IA after ancestor closure):
       - v96_statement_to_go_map.tsv
       - v96_statement_to_go_map.parquet
       - v96_a02_a03_audit.json
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
OUT_DIR = ROOT / "gspa-v9.6/work/a02_go_and_rfam"

GO_DIR = ROOT / "gspa-v9.0/data/dgpp_ref"
GO_MAP_DIR = GO_DIR / "go_mapping"
GO_OBO_GZ = GO_MAP_DIR / "go-basic.obo.gz"
GO_DAG_TSV = GO_DIR / "go-dag.tsv"
IA_TSV = GO_DIR / "IA.tsv"
EC2GO = GO_MAP_DIR / "ec2go"
KO_EC = GO_MAP_DIR / "ko_ec.tsv"
KO_RN = GO_MAP_DIR / "ko_rn.tsv"
RHEA2GO = GO_MAP_DIR / "rhea2go"
RHEA2KEGG = GO_MAP_DIR / "rhea2kegg.tsv"

BAKTA_NCRNA = Path("/project/k10018/sw/db/bakta-6.0/db/ncRNA-regions.i1m")
WITH_SQSH = "/project/k10018/sw/sqsh/with-sqsh"
INFERNAL_BIN = "/project/k10018/sw/envs/rakpr-current/annotation/bin"

# Hand-audited prokaryotic riboswitch, T-box, and transcriptional attenuator leader panel (58 CMs)
# Every GO ID below is programmatically validated against go-basic.obo.gz & go-dag.tsv.
# Format: (rfam_acc, expected_name, cm_class, cm_tier, ligand_name, chebi_id, tm_ge4_gos, sol_gos, go_grade, notes)
CURATED_RIBOSWITCHES: list[tuple[str, str, str, str, str, str, list[str], list[str], str, str]] = [
    # --- Cofactor & Vitamin Riboswitches (21 CMs) ---
    ("RF00050", "FMN", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "FMN/riboflavin", "CHEBI:58210",
     ["GO:0032217", "GO:0032218"], ["GO:0009231", "GO:0006771"], "EXACT_LIGAND", "RFN element; riboflavin biosynthesis & uptake"),
    ("RF00059", "TPP", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "thiamine diphosphate", "CHEBI:58937",
     ["GO:0071934", "GO:0015888"], ["GO:0009228", "GO:0006772"], "EXACT_LIGAND", "THI element; thiamine biosynthesis & uptake"),
    ("RF00162", "SAM", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-I (S-box); TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF00521", "SAM_alpha", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-II (Alphaproteobacteria); TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF00634", "SAM-IV", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-IV (Actinomycetota); TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF01725", "SAM-I-IV", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-I/IV variant; TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF01726", "SAM-II", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-II long-loop; TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF01727", "SAM-SAH", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "SAM/SAH", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM/SAH riboswitch (metK/SAM cycle); TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF01767", "SAM-III", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-III (SMK box); TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF01826", "SAM_V", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-V; TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF02885", "SAM_VI", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-methionine", "CHEBI:59789",
     ["GO:0015821", "GO:0000099"], ["GO:0006556", "GO:0046500", "GO:0000097"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "SAM-VI; TM mapped indirectly to methionine/sulfur-AA transport"),
    ("RF01057", "SAH", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "S-adenosyl-L-homocysteine", "CHEBI:57856",
     [], ["GO:0046500", "GO:0006555"], "EXACT_LIGAND", "SAH recycling enzymes (ahcY/metH); no transporter GO"),
    ("RF00174", "Cobalamin", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "cobalamin", "CHEBI:16304",
     ["GO:0015889"], ["GO:0009236", "GO:0009235"], "EXACT_LIGAND", "Vitamin B12 biosynthesis & transport"),
    ("RF01482", "AdoCbl", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "adenosylcobalamin", "CHEBI:18408",
     ["GO:0015889"], ["GO:0009236", "GO:0009235"], "EXACT_LIGAND", "AdoCbl riboswitch"),
    ("RF01689", "AdoCbl-II", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "adenosylcobalamin", "CHEBI:18408",
     ["GO:0015889"], ["GO:0009236", "GO:0009235"], "EXACT_LIGAND", "AdoCbl-II riboswitch"),
    ("RF01055", "Molybdenum", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "molybdenum cofactor/molybdate", "CHEBI:25372",
     ["GO:0015098", "GO:0015689"], ["GO:0006777", "GO:0019720"], "EXACT_LIGAND", "Moco riboswitch (molybdate uptake & Moco biosynthesis)"),
    ("RF01831", "THF", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "tetrahydrofolate", "CHEBI:20506",
     ["GO:0098838"], ["GO:0046654", "GO:0046653"], "EXACT_LIGAND", "THF-I riboswitch"),
    ("RF02977", "THF-II", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "tetrahydrofolate", "CHEBI:20506",
     ["GO:0098838"], ["GO:0046654", "GO:0046653"], "EXACT_LIGAND", "THF-II riboswitch (folE RNA)"),
    ("RF00522", "PreQ1", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "preQ1/queuosine", "CHEBI:63400",
     ["GO:0005345", "GO:0006863"], ["GO:0008616"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "PreQ1-I; TM mapped to parent purine nucleobase transport (GO:0160286 absent in IA.tsv)"),
    ("RF01054", "preQ1-II", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "preQ1/queuosine", "CHEBI:63400",
     ["GO:0005345", "GO:0006863"], ["GO:0008616"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "PreQ1-II; TM mapped to parent purine nucleobase transport"),
    ("RF02680", "PreQ1-III", "COFACTOR_VITAMIN", "PRIMARY_VALIDATED", "preQ1/queuosine", "CHEBI:63400",
     ["GO:0005345", "GO:0006863"], ["GO:0008616"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "PreQ1-III; TM mapped to parent purine nucleobase transport"),

    # --- Nucleobase, Sugar-Phosphate & Pyrimidine (7 CMs) ---
    ("RF00167", "Purine", "NUCLEOBASE_PYRIMIDINE", "PRIMARY_VALIDATED", "guanine/adenine", "CHEBI:16235|CHEBI:16708",
     ["GO:0005345", "GO:0006863"], ["GO:0009113", "GO:0006144"], "EXACT_LIGAND", "Purine riboswitch (guanine/adenine)"),
    ("RF01510", "2dG-I", "NUCLEOBASE_PYRIMIDINE", "PRIMARY_VALIDATED", "2'-deoxyguanosine", "CHEBI:17172",
     ["GO:0015860"], ["GO:0042278"], "EXACT_LIGAND", "2dG-I riboswitch"),
    ("RF03165", "2dG-II", "NUCLEOBASE_PYRIMIDINE", "SUBTYPE_VARIANT", "2'-deoxyguanosine", "CHEBI:17172",
     ["GO:0015860"], ["GO:0042278"], "SUBTYPE_UNESTABLISHED", "2dG-II variant CM (ligand specificity unestablished)"),
    ("RF03054", "Xanthine", "NUCLEOBASE_PYRIMIDINE", "PRIMARY_VALIDATED", "xanthine", "CHEBI:15318",
     ["GO:0042906", "GO:0005345"], ["GO:0046110", "GO:0006144"], "EXACT_LIGAND", "NMT1 xanthine riboswitch"),
    ("RF00234", "glmS", "SUGAR_PHOSPHATE", "PRIMARY_VALIDATED", "D-glucosamine 6-phosphate", "CHEBI:58725",
     [], ["GO:0006048", "GO:0006047"], "EXACT_LIGAND", "glmS catalytic ribozyme riboswitch (UDP-GlcNAc biosynthesis)"),
    ("RF01750", "ZMP-ZTP", "NUCLEOBASE_PYRIMIDINE", "PRIMARY_VALIDATED", "ZMP/ZTP", "CHEBI:58402",
     [], ["GO:0006730", "GO:0046653"], "EXACT_LIGAND", "pfl motif; folate-stress one-carbon & purine metabolism"),
    ("RF00515", "PyrR", "NUCLEOBASE_PYRIMIDINE", "PRIMARY_VALIDATED", "UMP/pyrimidine", "CHEBI:16695",
     ["GO:0015210", "GO:0015857"], ["GO:0009220", "GO:0009218"], "EXACT_LIGAND", "PyrR attenuation motif (uracil permease pyrP & pyr operon)"),

    # --- Amino Acid Riboswitches, T-box & Validated Attenuator Leaders (12 CMs) ---
    ("RF00168", "Lysine", "AMINO_ACID_RIBOSWITCH", "PRIMARY_VALIDATED", "L-lysine", "CHEBI:32551",
     ["GO:1902022", "GO:0015174"], ["GO:0009085"], "EXACT_LIGAND", "L-box lysine riboswitch"),
    ("RF00504", "Glycine", "AMINO_ACID_RIBOSWITCH", "PRIMARY_VALIDATED", "glycine", "CHEBI:57305",
     ["GO:0015816", "GO:0015171"], ["GO:0006544", "GO:0006546"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "Glycine riboswitch; includes parent amino-acid transporter GO for TM>=4"),
    ("RF03166", "glycine-GGAnGA", "AMINO_ACID_RIBOSWITCH", "SUBTYPE_VARIANT", "glycine", "CHEBI:57305",
     ["GO:0015816", "GO:0015171"], ["GO:0006544", "GO:0006546"], "SUBTYPE_UNESTABLISHED", "Glycine-GGAnGA variant CM (ligand specificity unestablished)"),
    ("RF01739", "Glutamine", "AMINO_ACID_RIBOSWITCH", "PRIMARY_VALIDATED", "L-glutamine", "CHEBI:58359",
     ["GO:0006868"], ["GO:0006541", "GO:1901704"], "EXACT_LIGAND", "glnA glutamine riboswitch"),
    ("RF01704", "Glutamine-II", "AMINO_ACID_RIBOSWITCH", "PRIMARY_VALIDATED", "L-glutamine", "CHEBI:58359",
     ["GO:0006868"], ["GO:0006541", "GO:1901704"], "EXACT_LIGAND", "Glutamine-II (downstream peptide) riboswitch"),
    ("RF00230", "T-box", "TBOX_TRNA", "PRIMARY_VALIDATED", "uncharged tRNA/amino acid", "CHEBI:33709",
     ["GO:0015171"], [], "PARENT_OR_INDIRECT_TM_NATIVE_SOL", "TM>=4 -> parent amino acid transporter; soluble omitted from GO (splits aaRS vs biosynthesis)"),
    ("RF00506", "Thr_leader", "AMINO_ACID_LEADER", "PRIMARY_VALIDATED", "L-threonine", "CHEBI:57926",
     ["GO:0015195", "GO:0015826"], ["GO:0009088"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "Threonine transcriptional attenuator leader (TM transport indirect)"),
    ("RF00512", "Leu_leader", "AMINO_ACID_LEADER", "PRIMARY_VALIDATED", "L-leucine", "CHEBI:57427",
     ["GO:0015820"], ["GO:0009098"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "Leucine transcriptional attenuator leader (TM transport indirect)"),
    ("RF00513", "Trp_leader", "AMINO_ACID_LEADER", "PRIMARY_VALIDATED", "L-tryptophan", "CHEBI:57912",
     ["GO:0015196", "GO:0015827"], ["GO:0000162"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "Tryptophan transcriptional attenuator leader (TM transport indirect)"),
    ("RF02370", "Trp_leader_2", "AMINO_ACID_LEADER", "PRIMARY_VALIDATED", "L-tryptophan", "CHEBI:57912",
     ["GO:0015196", "GO:0015827"], ["GO:0000162"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "Bacillus tryptophan operon leader (TM transport indirect)"),
    ("RF00514", "His_leader", "AMINO_ACID_LEADER", "PRIMARY_VALIDATED", "L-histidine", "CHEBI:57595",
     ["GO:0015817"], ["GO:0000105"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "Histidine transcriptional attenuator leader (TM transport indirect)"),
    ("RF01859", "Phe_leader", "AMINO_ACID_LEADER", "PRIMARY_VALIDATED", "L-phenylalanine", "CHEBI:58095",
     ["GO:0015823"], ["GO:0009094"], "PARENT_OR_INDIRECT_TM_EXACT_SOL", "Phenylalanine transcriptional attenuator leader (TM transport indirect)"),

    # --- Ion & Metal Riboswitches (7 CMs) ---
    ("RF00080", "Manganese", "ION_METAL", "PRIMARY_VALIDATED", "manganese(2+)", "CHEBI:29035",
     ["GO:0005384", "GO:0006828"], ["GO:0055071"], "EXACT_TM_INDIRECT_SOL", "yybP-ykoY Mn2+ riboswitch; soluble mapped indirectly to homeostasis"),
    ("RF00380", "Magnesium", "ION_METAL", "PRIMARY_VALIDATED", "magnesium(2+)", "CHEBI:18420",
     ["GO:0015095", "GO:0015693"], ["GO:0010960"], "EXACT_TM_INDIRECT_SOL", "M-box (ykoK) Mg2+ riboswitch; soluble mapped indirectly to homeostasis"),
    ("RF01056", "Magnesium-II", "ION_METAL", "PRIMARY_VALIDATED", "magnesium(2+)", "CHEBI:18420",
     ["GO:0015095", "GO:0015693"], ["GO:0010960"], "EXACT_TM_INDIRECT_SOL", "mgtA Mg2+ riboswitch; soluble mapped indirectly to homeostasis"),
    ("RF01734", "Fluoride", "ION_METAL", "PRIMARY_VALIDATED", "fluoride", "CHEBI:17051",
     ["GO:1903425", "GO:1903424"], ["GO:1902617"], "EXACT_TM_INDIRECT_SOL", "crcB fluoride riboswitch; soluble mapped indirectly to response to fluoride"),
    ("RF02683", "NiCo", "ION_METAL", "PRIMARY_VALIDATED", "nickel(2+)/cobalt(2+)", "CHEBI:49786|CHEBI:48828",
     ["GO:0046915", "GO:0000041"], [], "PARENT_OR_INDIRECT_TM_NATIVE_SOL", "NiCo riboswitch; GO mapped to parent transition metal ion transport"),
    ("RF03164", "NiCo-AnGGAG", "ION_METAL", "SUBTYPE_VARIANT", "nickel(2+)/cobalt(2+)", "CHEBI:49786|CHEBI:48828",
     ["GO:0046915", "GO:0000041"], [], "SUBTYPE_UNESTABLISHED", "NiCo-AnGGAG variant CM (ligand specificity unestablished)"),
    ("RF03071", "Sodium", "ION_METAL", "PRIMARY_VALIDATED", "sodium(1+)", "CHEBI:29101",
     ["GO:0015081", "GO:0006814"], [], "EXACT_LIGAND", "DUF1646 Na+ riboswitch (White et al. 2022)"),

    # --- Guanidine & Azaaromatic Efflux/Detox Riboswitches (4 CMs) ---
    ("RF00442", "Guanidine-I", "DETOX_EFFLUX", "PRIMARY_VALIDATED", "guanidine", "CHEBI:42820",
     ["GO:0042910", "GO:0042908"], [], "PARENT_OR_INDIRECT_TM_NATIVE_SOL", "ykkC guanidine-I; GO has no guanidine term -> parent xenobiotic transporter for TM>=4"),
    ("RF01068", "Guanidine-II", "DETOX_EFFLUX", "PRIMARY_VALIDATED", "guanidine", "CHEBI:42820",
     ["GO:0042910", "GO:0042908"], [], "PARENT_OR_INDIRECT_TM_NATIVE_SOL", "mini-ykkC guanidine-II"),
    ("RF01763", "Guanidine-III", "DETOX_EFFLUX", "PRIMARY_VALIDATED", "guanidine", "CHEBI:42820",
     ["GO:0042910", "GO:0042908"], [], "PARENT_OR_INDIRECT_TM_NATIVE_SOL", "ykkC-III guanidine-III"),
    ("RF01764", "azaaromatic", "DETOX_EFFLUX", "PRIMARY_VALIDATED", "azaaromatic", "CHEBI:38101",
     ["GO:0042910", "GO:0006855"], [], "PARENT_OR_INDIRECT_TM_NATIVE_SOL", "yjdF azaaromatic riboswitch"),

    # --- Cyclic Dinucleotide Signaling Riboswitches (7 CMs — NATIVE_ONLY, ZERO fabricated substrate GO!) ---
    ("RF00379", "c-di-AMP", "SIGNALING_SECOND_MESSENGER", "PRIMARY_VALIDATED", "cyclic di-AMP", "CHEBI:74082",
     [], [], "NATIVE_ONLY", "ydaO/yuaA second-messenger regulon; intentionally unmapped to GO"),
    ("RF01051", "c-di-GMP-I", "SIGNALING_SECOND_MESSENGER", "PRIMARY_VALIDATED", "cyclic di-GMP", "CHEBI:67038",
     [], [], "NATIVE_ONLY", "c-di-GMP-I second-messenger regulon; intentionally unmapped to GO"),
    ("RF01786", "c-di-GMP-II", "SIGNALING_SECOND_MESSENGER", "PRIMARY_VALIDATED", "cyclic di-GMP", "CHEBI:67038",
     [], [], "NATIVE_ONLY", "c-di-GMP-II second-messenger regulon; intentionally unmapped to GO"),
    ("RF03167", "c-di-GMP-I-GGC", "SIGNALING_SECOND_MESSENGER", "SUBTYPE_VARIANT", "cyclic di-GMP", "CHEBI:67038",
     [], [], "NATIVE_ONLY", "c-di-GMP-I-GGC variant; intentionally unmapped to GO"),
    ("RF03168", "c-di-GMP-I-UAU", "SIGNALING_SECOND_MESSENGER", "SUBTYPE_VARIANT", "cyclic di-GMP", "CHEBI:67038",
     [], [], "NATIVE_ONLY", "c-di-GMP-I-UAU variant; intentionally unmapped to GO"),
    ("RF03169", "c-di-GMP-II-GAG", "SIGNALING_SECOND_MESSENGER", "SUBTYPE_VARIANT", "cyclic di-GMP", "CHEBI:67038",
     [], [], "NATIVE_ONLY", "c-di-GMP-II-GAG variant; intentionally unmapped to GO"),
    ("RF03170", "c-di-GMP-II-GCG", "SIGNALING_SECOND_MESSENGER", "SUBTYPE_VARIANT", "cyclic di-GMP", "CHEBI:67038",
     [], [], "NATIVE_ONLY", "c-di-GMP-II-GCG variant; intentionally unmapped to GO"),
]

# Conservative System-Anchor -> GO-BP mappings (for Pillar 5 held-out systems pilot)
CURATED_SYSTEM_ANCHORS: list[tuple[str, list[str], str]] = [
    ("SYSTEM:DEFENSE_ANTIPHAGE", ["GO:0051607"], "PADLOC/DefenseFinder/CRISPR/Retron anti-phage defense"),
    ("SYSTEM:AMR_ANTIBIOTIC", ["GO:0046677"], "AMRFinder2026 antibiotic resistance"),
    ("SYSTEM:FLAGELLUM", ["GO:0044780", "GO:0044781"], "Bacterial-type flagellum assembly/organization"),
    ("SYSTEM:PROTEIN_SECRETION", ["GO:0009306"], "Type I-IX bacterial protein secretion systems"),
    ("SYSTEM:PUL_POLYSACCHARIDE", ["GO:0000272"], "Polysaccharide utilization loci / CAZy catabolic clusters"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_go_reference():
    print("=== [1/4] Loading go-basic.obo.gz, go-dag.tsv, and IA.tsv ===", flush=True)
    go_meta: dict[str, dict] = {}
    alt_to_primary: dict[str, str] = {}
    ns_map = {"molecular_function": "MF", "biological_process": "BP", "cellular_component": "CC"}

    with gzip.open(GO_OBO_GZ, "rt") as f:
        cur: dict = {}
        in_term = False
        for line in f:
            line = line.rstrip("\n")
            if line == "[Term]":
                if in_term and "id" in cur:
                    go_meta[cur["id"]] = cur
                    for a in cur["alts"]:
                        alt_to_primary[a] = cur["id"]
                cur = {"alts": [], "obsolete": False}
                in_term = True
            elif line.startswith("[") and line != "[Term]":
                if in_term and "id" in cur:
                    go_meta[cur["id"]] = cur
                    for a in cur["alts"]:
                        alt_to_primary[a] = cur["id"]
                in_term = False
            elif in_term:
                if line.startswith("id: "): cur["id"] = line[4:]
                elif line.startswith("name: "): cur["name"] = line[6:]
                elif line.startswith("namespace: "): cur["aspect"] = ns_map.get(line[11:], line[11:])
                elif line.startswith("alt_id: "): cur["alts"].append(line[8:])
                elif line.startswith("is_obsolete: true"): cur["obsolete"] = True
        if in_term and "id" in cur:
            go_meta[cur["id"]] = cur
            for a in cur["alts"]:
                alt_to_primary[a] = cur["id"]

    ia_map: dict[str, float] = {}
    with open(IA_TSV) as f:
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) >= 2 and ps[0].startswith("GO:"):
                ia_map[ps[0]] = float(ps[1])

    dag_anc: dict[str, list[str]] = defaultdict(list)
    with open(GO_DAG_TSV) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c, a = line.rstrip("\n").split("\t")[:2]
            dag_anc[c].append(a)

    print(f"  Loaded {len(go_meta):,} OBO terms, {len(ia_map):,} IA entries, {len(dag_anc):,} DAG children", flush=True)
    return go_meta, alt_to_primary, ia_map, dag_anc


def build_riboswitch_cm_db(go_meta, alt_to_primary, ia_map, dag_anc) -> list[dict]:
    print("=== [2/4] Extracting 58 curated riboswitch/leader CMs & pressing v96_riboswitches.cm ===", flush=True)
    acc_list = OUT_DIR / "_rfam_accs.txt"
    acc_list.write_text("\n".join(r[0] for r in CURATED_RIBOSWITCHES) + "\n")

    cm_out = OUT_DIR / "v96_riboswitches.cm"
    cmd_fetch = (
        f"{WITH_SQSH} {INFERNAL_BIN}/cmfetch -f {BAKTA_NCRNA} {acc_list} > {cm_out}"
    )
    subprocess.run(["bash", "-euo", "pipefail", "-c", cmd_fetch], check=True)

    # Remove old pressed files if re-running, then cmpress
    for ext in [".i1f", ".i1i", ".i1m", ".i1p"]:
        p = Path(str(cm_out) + ext)
        if p.exists():
            p.unlink()
    cmd_press = f"{WITH_SQSH} {INFERNAL_BIN}/cmpress {cm_out}"
    subprocess.run(["bash", "-euo", "pipefail", "-c", cmd_press], check=True)

    # Parse extracted CM headers directly to verify 100% match to CURATED_RIBOSWITCHES
    cm_headers: dict[str, dict] = {}
    cur_acc = cur_name = cur_desc = cur_ga = None
    with open(cm_out, "rt") as f:
        for line in f:
            if line.startswith("INFERNAL1/a"):
                cur_acc = cur_name = cur_desc = cur_ga = None
            elif line.startswith("NAME ") and cur_name is None:
                cur_name = line.split(None, 1)[1].strip()
            elif line.startswith("ACC ") and cur_acc is None:
                cur_acc = line.split(None, 1)[1].strip()
            elif line.startswith("DESC ") and cur_desc is None:
                cur_desc = line.split(None, 1)[1].strip()
            elif line.startswith("GA ") and cur_ga is None:
                cur_ga = float(line.split(None, 1)[1].strip())
            elif line.startswith("//") and cur_acc is not None and cur_acc not in cm_headers:
                cm_headers[cur_acc] = {"name": cur_name, "desc": cur_desc, "ga": cur_ga}
    acc_list.unlink(missing_ok=True)

    assert len(cm_headers) == len(CURATED_RIBOSWITCHES), f"CM count mismatch: {len(cm_headers)} vs {len(CURATED_RIBOSWITCHES)}"

    panel_rows: list[dict] = []
    for acc, exp_name, cm_class, cm_tier, ligand, chebi, tm_gos, sol_gos, grade, notes in CURATED_RIBOSWITCHES:
        assert acc in cm_headers, f"Missing CM {acc} after cmfetch!"
        h = cm_headers[acc]
        assert h["name"] == exp_name, f"CM name mismatch for {acc}: got {h['name']} expected {exp_name}"
        # Validate every GO term strictly
        for gid in tm_gos + sol_gos:
            gid_p = alt_to_primary.get(gid, gid)
            assert gid_p == gid, f"Alt GO ID used instead of primary: {gid} -> {gid_p}"
            assert gid in go_meta and not go_meta[gid]["obsolete"], f"Obsolete/missing GO: {gid}"
            assert gid in dag_anc, f"GO missing from go-dag.tsv: {gid}"
        tm_max_ia = max([max((ia_map.get(a, 0.0) for a in dag_anc[g]), default=0.0) for g in tm_gos], default=0.0)
        sol_max_ia = max([max((ia_map.get(a, 0.0) for a in dag_anc[g]), default=0.0) for g in sol_gos], default=0.0)
        panel_rows.append({
            "rfam_acc": acc,
            "rfam_name": h["name"],
            "cm_class": cm_class,
            "cm_tier": cm_tier,
            "ligand_name": ligand,
            "chebi_id": chebi,
            "ga_cutoff_bits": h["ga"],
            "tm_ge4_go_ids": ";".join(tm_gos),
            "tm_ge4_go_names": ";".join(go_meta[g]["name"] for g in tm_gos),
            "tm_max_propagated_ia": round(tm_max_ia, 3),
            "soluble_go_ids": ";".join(sol_gos),
            "soluble_go_names": ";".join(go_meta[g]["name"] for g in sol_gos),
            "soluble_max_propagated_ia": round(sol_max_ia, 3),
            "go_mapping_grade": grade,
            "rfam_desc": h["desc"],
            "notes": notes,
        })

    panel_tsv = OUT_DIR / "v96_riboswitch_panel_curated.tsv"
    with open(panel_tsv, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(panel_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)
    print(f"  Wrote {len(panel_rows)} verified CMs to {panel_tsv.name} and pressed {cm_out.name}", flush=True)
    return panel_rows


def build_statement_to_go_map(go_meta, alt_to_primary, ia_map, dag_anc, panel_rows):
    print("=== [3/4] Building unified audited v96_statement_to_go_map.{tsv,parquet} ===", flush=True)
    rows: list[dict] = []
    seen: set[tuple[str, str, str]] = set()
    skipped_obsolete = 0
    skipped_missing_dag = 0

    def add_mapping(stmt_type: str, stmt_id: str, raw_go: str, source_file: str, grade: str):
        nonlocal skipped_obsolete, skipped_missing_dag
        gid = alt_to_primary.get(raw_go, raw_go)
        m = go_meta.get(gid)
        if m is None or m["obsolete"]:
            skipped_obsolete += 1
            return
        if gid not in dag_anc:
            skipped_missing_dag += 1
            return
        key = (stmt_type, stmt_id, gid)
        if key in seen:
            return
        seen.add(key)
        direct_ia = ia_map.get(gid, 0.0)
        max_prop_ia = max((ia_map.get(a, 0.0) for a in dag_anc[gid]), default=0.0)
        rows.append({
            "statement_type": stmt_type,
            "statement_id": stmt_id,
            "go_id": gid,
            "go_aspect": m["aspect"],
            "go_name": m["name"],
            "direct_ia": round(direct_ia, 4),
            "max_propagated_ia": round(max_prop_ia, 4),
            "mapping_source": source_file,
            "mapping_grade": grade,
        })

    # 1. EC4 & EC3 from ec2go
    ec_to_gos: dict[str, list[str]] = defaultdict(list)
    with open(EC2GO) as f:
        for line in f:
            if line.startswith("!") or " > " not in line:
                continue
            lhs, rhs = line.strip().split(" > ", 1)
            ec = lhs.replace("EC:", "").strip()
            go_id = rhs.rsplit(";", 1)[-1].strip()
            if not go_id.startswith("GO:"):
                continue
            ec_to_gos[ec].append(go_id)
            parts = ec.split(".")
            if len(parts) == 4 and parts[3] != "-":
                add_mapping("EC4", ec, go_id, "ec2go", "OFFICIAL_EXACT")
            elif len(parts) == 4 and parts[2] != "-" and parts[3] == "-":
                add_mapping("EC3", ec, go_id, "ec2go", "OFFICIAL_EC3_CLASS")

    # 2. KO -> GO via ko_ec.tsv + ec2go AND ko_rn.tsv + rhea2kegg.tsv + rhea2go
    with open(KO_EC) as f:
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) < 2:
                continue
            ko = ps[0].replace("ko:", "")
            ec = ps[1].replace("ec:", "")
            for go_id in ec_to_gos.get(ec, []):
                add_mapping("KO", ko, go_id, "ko_ec+ec2go", "OFFICIAL_EXACT")

    rhea_to_gos: dict[str, list[str]] = defaultdict(list)
    with open(RHEA2GO) as f:
        for line in f:
            if line.startswith("!") or " > " not in line:
                continue
            lhs, rhs = line.strip().split(" > ", 1)
            rhea = lhs.replace("RHEA:", "").strip()
            go_id = rhs.rsplit(";", 1)[-1].strip()
            if go_id.startswith("GO:"):
                rhea_to_gos[rhea].append(go_id)

    rn_to_rhea: dict[str, set[str]] = defaultdict(set)
    with open(RHEA2KEGG) as f:
        hdr = next(f, None)
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) >= 4:
                rhea_id = ps[0].strip()
                master_id = ps[2].strip()
                kegg_rn = ps[3].strip()
                rn_to_rhea[kegg_rn].add(rhea_id)
                rn_to_rhea[kegg_rn].add(master_id)

    with open(KO_RN) as f:
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) < 2:
                continue
            ko = ps[0].replace("ko:", "")
            rn = ps[1].replace("rn:", "")
            for rhea_id in rn_to_rhea.get(rn, []):
                for go_id in rhea_to_gos.get(rhea_id, []):
                    add_mapping("KO", ko, go_id, "ko_rn+rhea2kegg+rhea2go", "OFFICIAL_EXACT")

    # 3. Riboswitch TM>=4 & Soluble from curated panel
    for r in panel_rows:
        acc = r["rfam_acc"]
        if r["tm_ge4_go_ids"]:
            for gid in r["tm_ge4_go_ids"].split(";"):
                add_mapping("RIBOSWITCH_TM", acc, gid, "v96_riboswitch_panel_curated", r["go_mapping_grade"])
        if r["soluble_go_ids"]:
            for gid in r["soluble_go_ids"].split(";"):
                add_mapping("RIBOSWITCH_SOL", acc, gid, "v96_riboswitch_panel_curated", r["go_mapping_grade"])

    # 4. System Anchors (for Pillar 5)
    for sys_id, gos, _desc in CURATED_SYSTEM_ANCHORS:
        for gid in gos:
            add_mapping("SYSTEM_ANCHOR", sys_id, gid, "v96_curated_system_anchors", "CURATED_SYSTEM_BP")

    rows.sort(key=lambda x: (x["statement_type"], x["statement_id"], x["go_id"]))

    tsv_out = OUT_DIR / "v96_statement_to_go_map.tsv"
    with open(tsv_out, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    pq_out = OUT_DIR / "v96_statement_to_go_map.parquet"
    table = pa.Table.from_pylist(rows)
    pq.write_table(table, pq_out, compression="zstd")

    # Summary by statement_type
    by_type = defaultdict(lambda: {"n_pairs": 0, "stmts": set(), "gos": set(), "n_prop_ia_ge2": 0})
    for r in rows:
        d = by_type[r["statement_type"]]
        d["n_pairs"] += 1
        d["stmts"].add(r["statement_id"])
        d["gos"].add(r["go_id"])
        if r["max_propagated_ia"] >= 2.0:
            d["n_prop_ia_ge2"] += 1

    summary = {
        k: {
            "n_pairs": v["n_pairs"],
            "n_distinct_statements": len(v["stmts"]),
            "n_distinct_go_terms": len(v["gos"]),
            "n_pairs_prop_ia_ge2": v["n_prop_ia_ge2"],
        }
        for k, v in sorted(by_type.items())
    }
    print(f"  Wrote {len(rows):,} verified mappings (skipped obsolete={skipped_obsolete}, missing_dag={skipped_missing_dag})", flush=True)
    return summary, skipped_obsolete, skipped_missing_dag


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    go_meta, alt_to_primary, ia_map, dag_anc = load_go_reference()
    panel_rows = build_riboswitch_cm_db(go_meta, alt_to_primary, ia_map, dag_anc)
    summary, sk_obs, sk_dag = build_statement_to_go_map(go_meta, alt_to_primary, ia_map, dag_anc, panel_rows)

    print("=== [4/4] Writing v96_a02_a03_audit.json ===", flush=True)
    by_class = defaultdict(int)
    by_grade = defaultdict(int)
    for r in panel_rows:
        by_class[r["cm_class"]] += 1
        by_grade[r["go_mapping_grade"]] += 1

    key_files = [
        OUT_DIR / "v96_riboswitches.cm",
        OUT_DIR / "v96_riboswitches.cm.i1m",
        OUT_DIR / "v96_riboswitch_panel_curated.tsv",
        OUT_DIR / "v96_statement_to_go_map.tsv",
        OUT_DIR / "v96_statement_to_go_map.parquet",
    ]
    # Count total CMs in source Bakta DB live via cmstat (no hard-coded 288!)
    cmstat_out = subprocess.check_output(
        ["bash", "-euo", "pipefail", "-c", f"{WITH_SQSH} {INFERNAL_BIN}/cmstat {BAKTA_NCRNA}"],
        text=True,
    )
    bakta_total_cms = sum(1 for ln in cmstat_out.splitlines() if ln.strip() and not ln.startswith("#"))

    audit = {
        "stage": "A0.2_A0.3",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "infernal_binary": f"{WITH_SQSH} {INFERNAL_BIN}/cmscan (INFERNAL 1.1.5 inside rakpr-current.sqsh)",
        "bakta_source_cm_db": str(BAKTA_NCRNA),
        "bakta_total_cms": bakta_total_cms,
        "curated_cms_selected": len(panel_rows),
        "bakta_cms_excluded": bakta_total_cms - len(panel_rows),
        "riboswitch_by_class": dict(sorted(by_class.items())),
        "riboswitch_by_go_grade": dict(sorted(by_grade.items())),
        "statement_to_go_summary": summary,
        "skipped_obsolete_official": sk_obs,
        "skipped_missing_dag_official": sk_dag,
        "outputs": {
            p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in key_files
        },
    }
    (OUT_DIR / "v96_a02_a03_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
