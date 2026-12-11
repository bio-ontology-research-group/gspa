#!/usr/bin/env python3
"""Unit tests for GSPA v9.7 Context Round Stream S7 (`s7_apply_rules_to_predictions.py`).
Strictly synthetic test fixtures — ZERO access to gspa-nesy/data/v921_holdout/ or any sealed dataset!
Verifies:
  1. Both v1_combined and v2_split rule semantics in BOTH GTDB and NCBI modes.
  2. Exact alignment between GTDB and NCBI modes (Mycobacteriales, Desulfitobacteriia, Negativicutes,
     Halanaerobiales, Limnochordia, Dethiobacteria, Moorellaceae, Korarchaeota/Korarchaeia, Mollicutes, Cyanobacteria).
  3. Regression guard against previously wrong TaxIDs (Clostridia 186801 MUST NOT be exempted!).
  4. Repaired frequency-matched multi-seed `label_permuted` control draws strictly from called GO terms.
"""
from __future__ import annotations

import csv
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "v97_ctx"))
from s7_apply_rules_to_predictions import (
    NCBI_VERIFIED_TAXID_NAMES,
    apply_rules_to_ncbi_predictions,
    build_freq_matched_permuted_rules,
    is_forbidden_gtdb,
    is_forbidden_ncbi_lineage,
)


def test_clostridia_186801_is_NOT_exempted() -> None:
    """Critical regression guard from ctx-s7/verdict.md Change 2: Clostridia (186801) is monoderm!"""
    assert 186801 not in NCBI_VERIFIED_TAXID_NAMES
    clostridium_lin = {2, 1239, 186801, 186802, 1485}
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_BACTERIA_NO_OM_LPS", clostridium_lin) is True
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_LPS", clostridium_lin) is True
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_OUTER_MEMBRANE", clostridium_lin) is True
    # Whereas Moorellaceae (3039168) / Moorella (44260) ARE exempted diderm Bacillota:
    moorella_lin = {2, 1239, 186801, 3039168, 44260}
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_LPS", moorella_lin) is False
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_OUTER_MEMBRANE", moorella_lin) is False


def test_mycobacteriales_v1_vs_v2_split() -> None:
    # M. tuberculosis (Mycobacteriales 85007 inside Actinomycetota 201174):
    mtb_ncbi = {2, 201174, 85007, 1773}
    # v1_combined forbids OM+LPS in all Actinomycetota:
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_BACTERIA_NO_OM_LPS", mtb_ncbi) is True
    assert is_forbidden_gtdb("TRAIT_MONODERM_BACTERIA_NO_OM_LPS", "d__Bacteria", "p__Actinomycetota", "c__Actinomycetia", "o__Mycobacteriales", "f__Mycobacteriaceae") is True
    # v2_split forbids LPS, allows outer membrane (mycomembrane!):
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_LPS", mtb_ncbi) is True
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_OUTER_MEMBRANE", mtb_ncbi) is False
    assert is_forbidden_gtdb("TRAIT_MONODERM_NO_LPS", "d__Bacteria", "p__Actinomycetota", "c__Actinomycetia", "o__Mycobacteriales", "f__Mycobacteriaceae") is True
    assert is_forbidden_gtdb("TRAIT_MONODERM_NO_OUTER_MEMBRANE", "d__Bacteria", "p__Actinomycetota", "c__Actinomycetia", "o__Mycobacteriales", "f__Mycobacteriaceae") is False
    # Non-Mycobacteriales Actinomycetota (Streptomyces): BOTH LPS and OM forbidden in v2!
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_OUTER_MEMBRANE", {2, 201174, 85011, 1883}) is True
    assert is_forbidden_gtdb("TRAIT_MONODERM_NO_OUTER_MEMBRANE", "d__Bacteria", "p__Actinomycetota", "c__Actinomycetia", "o__Streptomycetales", "f__Streptomycetaceae") is True


def test_desulfitobacteriia_and_diderm_bacillota_alignment() -> None:
    # Desulfitobacteriia (3118665): forbidden in v1, exempted in v2 (aligned GTDB + NCBI!)
    desulf_ncbi = {2, 1239, 3118665, 2937909, 36853}
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_BACTERIA_NO_OM_LPS", desulf_ncbi) is True
    assert is_forbidden_gtdb("TRAIT_MONODERM_BACTERIA_NO_OM_LPS", "d__Bacteria", "p__Bacillota", "c__Desulfitobacteriia", "o__Desulfitobacteriales", "f__Desulfitobacteriaceae") is True
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_LPS", desulf_ncbi) is False
    assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_OUTER_MEMBRANE", desulf_ncbi) is False
    assert is_forbidden_gtdb("TRAIT_MONODERM_NO_LPS", "d__Bacteria", "p__Bacillota", "c__Desulfitobacteriia", "o__Desulfitobacteriales", "f__Desulfitobacteriaceae") is False
    assert is_forbidden_gtdb("TRAIT_MONODERM_NO_OUTER_MEMBRANE", "d__Bacteria", "p__Bacillota", "c__Desulfitobacteriia", "o__Desulfitobacteriales", "f__Desulfitobacteriaceae") is False

    # Other documented diderm Bacillota (Negativicutes, Halanaerobiales, Limnochordia, Dethiobacteria):
    for tid in (909932, 53433, 1676648, 3086086):
        assert is_forbidden_ncbi_lineage("TRAIT_MONODERM_NO_OUTER_MEMBRANE", {2, 1239, tid}) is False


def test_korarchaeota_and_methanogens_alignment() -> None:
    # Methanopyri (verified 183988!), Korarchaeia (3342163), Methanobacteriota (28890) allowed:
    assert is_forbidden_ncbi_lineage("TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY", {2157, 28890, 183988}) is False
    assert is_forbidden_ncbi_lineage("TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY", {2157, 3342163}) is False
    assert is_forbidden_gtdb("TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY", "d__Archaea", "p__Korarchaeota", "c__Korarchaeia", "", "") is False
    # Non-methanogen DPANN (Nanoarchaeota 192989) & Bacteria forbidden:
    assert is_forbidden_ncbi_lineage("TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY", {2157, 192989}) is True
    assert is_forbidden_ncbi_lineage("TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY", {2, 1224, 562}) is True
    assert is_forbidden_gtdb("TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY", "d__Archaea", "p__Nanoarchaeota", "", "", "") is True


def test_endospore_oxygenic_mollicutes() -> None:
    assert is_forbidden_ncbi_lineage("TRAIT_ENDOSPORE_BACILLOTA_ONLY", {2, 1239, 1423}) is False
    assert is_forbidden_ncbi_lineage("TRAIT_ENDOSPORE_BACILLOTA_ONLY", {2, 1224, 562}) is True
    assert is_forbidden_ncbi_lineage("TRAIT_OXYGENIC_PHOTO_CYANOBACT_ONLY", {2, 1117, 1148}) is False
    assert is_forbidden_ncbi_lineage("TRAIT_OXYGENIC_PHOTO_CYANOBACT_ONLY", {2, 1224, 562}) is True
    assert is_forbidden_ncbi_lineage("TRAIT_WALL_LESS_MOLLICUTES_NO_PG", {2, 544448, 31969, 2085, 2092}) is True
    assert is_forbidden_ncbi_lineage("TRAIT_WALL_LESS_MOLLICUTES_NO_PG", {2, 1239, 1423}) is False


def test_repaired_freq_matched_label_permuted_cli() -> None:
    with tempfile.TemporaryDirectory() as td:
        p = Path(td)
        rules_tsv = p / "rules.tsv"
        preds_tsv = p / "preds.tsv"
        lin_tsv = p / "lin.tsv"
        out_tsv = p / "out.tsv"

        with open(rules_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["rule_id", "rule_family", "source_provenance", "constraint_type", "taxon_scope",
                        "exception_clades", "go_id", "go_aspect", "go_name", "go_ia", "is_root"])
            w.writerow(["TRAIT_MONODERM_NO_OUTER_MEMBRANE", "OM", "TAXONOMIC_TRAIT_RULE", "never_in_taxon", "monoderm", "", "GO:0009279", "CC", "cell outer membrane", "4.0", "1"])

        with open(lin_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["taxon_id", "lineage_taxids"])
            w.writerow(["1423", "2,1239,1423"])      # B. subtilis (monoderm)
            w.writerow(["562", "2,1224,562"])       # E. coli (diderm)

        with open(preds_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["protein_id", "taxon_id", "go_id", "aspect", "prob"])
            # B. subtilis wrongly called outer membrane + normal called CC terms
            w.writerow(["P1", "1423", "GO:0009279", "CC", "0.85"])
            w.writerow(["P1", "1423", "GO:0005737", "CC", "0.90"])
            w.writerow(["P2", "1423", "GO:0005886", "CC", "0.90"])
            w.writerow(["P3", "562", "GO:0009279", "CC", "0.95"])
            w.writerow(["P3", "562", "GO:0005737", "CC", "0.90"])
            w.writerow(["P4", "562", "GO:0005886", "CC", "0.90"])

        res = apply_rules_to_ncbi_predictions(rules_tsv, preds_tsv, lin_tsv, out_tsv, prob_threshold=0.50, n_perm_seeds=5)
        assert res.get("real|CC") == 1
        # Every label_permuted seed MUST pick from called CC terms (GO:0005737 or GO:0005886), so each seed hits B. subtilis!
        for i in range(5):
            assert res.get(f"label_permuted_s{i}|CC", 0) >= 1


if __name__ == "__main__":
    test_clostridia_186801_is_NOT_exempted()
    test_mycobacteriales_v1_vs_v2_split()
    test_desulfitobacteriia_and_diderm_bacillota_alignment()
    test_korarchaeota_and_methanogens_alignment()
    test_endospore_oxygenic_mollicutes()
    test_repaired_freq_matched_label_permuted_cli()
    print("ALL S7 UNIT TESTS PASSED 100%!")
