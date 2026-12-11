# Stream S7 (`s7_lineage_rules`) — Complete Candidate Rule Registry, Clade-by-Clade Provenance, and Dropped-Rule Log

**Anti-leakage & revision-history disclosure (`ctx-s7/verdict.md` Change 1):**
- Every rule below was compiled from external ontologies (`GO 2025-10` taxon constraints + `go-basic.obo.gz` DAG + NCBI Taxonomy `names.dmp`) and peer-reviewed prokaryotic microbiology literature. `gspa-nesy/data/v921_holdout/` was **never opened, listed, or searched** at any point.
- **Explicit timeline disclosure:** Initial catalog run **job `16601650`** (commit `a3c9805e`, completed 2026-12-11 13:14) ran `v1_combined` (7 rules / 56 rows: a single combined outer-membrane/LPS rule `TRAIT_MONODERM_BACTERIA_NO_OM_LPS` without `o__Mycobacteriales` or `c__Desulfitobacteriia` exemptions). After that run completed (without inspecting individual families or any held-out data), we realized from microbiology that `o__Mycobacteriales` (*Mycobacterium*, *Corynebacterium*, *Nocardia*) possesses a mycomembrane outer membrane annotated to `GO:0009279` while lacking LPS, and split the rule into `v2_split` (`TRAIT_MONODERM_NO_LPS` + `TRAIT_MONODERM_NO_OUTER_MEMBRANE`), also adding `c__Desulfitobacteriia` and `p__Korarchaeota`.
- Because that split occurred after job `16601650`, **BOTH rule sets are frozen as named arms (`v1_combined` from `a3c9805e` AND `v2_split`)** so the scorer evaluates and reports **both** on the held-out audit.

---

## 1. Frozen Sub-Domain Rule Sets (`v1_combined` [7 rules / 56 rows] & `v2_split` [8 rules / 56 rows])

### Part A — Official GO Taxon Constraints (`OFFICIAL_GO_TAXON_CONSTRAINT`, identical in `v1` & `v2`)

Exhaustive scan of `go-taxon-constraints.tsv` (`26,911` rows) against `ncbi-taxon-hierarchy.tsv` + `go-taxon-groupings.obo` yielded **exactly two** official GO constraints strictly below domain (`NCBITaxon:2` Bacteria / `NCBITaxon:2157` Archaea):

| Rule ID | Constraint Type | Taxon Scope | Root GO Terms | Provenance |
|---|---|---|---|---|
| `OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117` | `only_in_taxon` | `NCBITaxon:1117` (`Cyanobacteriota`) | 1 root -> 1 GO term | GO Consortium (`go-taxon-constraints.tsv`, GO 2025-10); Deegan et al. (2010) *BMC Bioinformatics* 11:530, `doi:10.1186/1471-2105-11-530` |
| `OFFICIAL_ONLY_IN_TAXON_NCBITaxon_Union_0000002` | `only_in_taxon` | `NCBITaxon_Union:0000002` (`Cyanobacteria or Plastids`; prokaryotes = `NCBITaxon:1117`) | 2 roots -> 2 GO terms | GO Consortium (`go-taxon-groupings.obo`, GO 2025-10); Deegan et al. (2010) `doi:10.1186/1471-2105-11-530` |

### Part B — Established Prokaryotic Cell-Envelope & Physiology Rules (`TAXONOMIC_TRAIT_RULE`)

Every NCBI TaxID below is machine-verified directly against `/project/k10018/aquatic-repro/db/kraken/names.dmp` (`NCBI_VERIFIED_TAXID_NAMES` in `s7_apply_rules_to_predictions.py`).

#### Clade-by-Clade Exemption Citations (Monoderm/Diderm & Methanogenesis)

| Clade (GTDB / NCBI TaxID) | Role | Primary Peer-Reviewed Citation / Status |
|---|---|---|
| `p__Bacillota` (`NCBI:1239`, syn. Firmicutes) — core monoderm classes | Monoderm (no OM, no LPS); sole bacterial endospore phylum | Gupta (2011) *Antonie van Leeuwenhoek* 100:171–182 (`doi:10.1007/s10482-011-9616-8`); Galperin (2013) *Microbiology Spectrum* (`doi:10.1128/microbiolspectrum.TBS-0015-2012`); Traag et al. (2010) *PNAS* (`doi:10.1073/pnas.0911299107`) |
| `c__Negativicutes` (`NCBI:909932`) | Exempted diderm `Bacillota` (`v1` & `v2`) | Antunes et al. (2016) *eLife* 5:e14589 (`doi:10.7554/eLife.14589`); Megrian et al. (2020) *Molecular Microbiology* 113:659–671 (`doi:10.1111/mmi.14469`) |
| `c__Halanaerobiia` / `o__Halanaerobiales` (`NCBI:53433`) | Exempted diderm `Bacillota` (`v1` & `v2`) | Antunes et al. (2016) *eLife* (`doi:10.7554/eLife.14589`); Taib et al. (2020) *Nature Ecology & Evolution* (`doi:10.1038/s41559-020-01299-7`) |
| `c__Limnochordia` (`NCBI:1676648`) | Exempted diderm `Bacillota` (`v1` & `v2`) | Watanabe et al. (2015) *IJSEM* 65:2378–2384 (`doi:10.1099/ijs.0.000267`); Taib et al. (2020) *Nature Ecology & Evolution* (`doi:10.1038/s41559-020-01299-7`, identifies *Limnochordia* as the third diderm Firmicutes clade) |
| `c__Dethiobacteria` (`NCBI:3086086`, `3086088`, `427925`) | Exempted `Bacillota` clade (`v1` & `v2`) | **Precaution, no verified primary experimental source** (exempted conservatively to avoid false removals; *Negativicutes*, *Halanaerobiales*, and *Limnochordia* are the three diderm clades documented in Taib et al. 2020 `doi:10.1038/s41559-020-01299-7` and Megrian et al. 2020 `doi:10.1111/mmi.14469`) |
| `c__Moorellia` / `f__Moorellaceae` (`NCBI:3039168`, `g__Moorella` `44260`) | Exempted `Bacillota` clade (`v1` & `v2`) | **Precaution, no verified primary experimental source** (exempted conservatively against false removals in deep-branching *Bacillota*) |
| `c__Desulfitobacteriia` (`NCBI:3118665`, `2937909`, `36853`) | Exempted `Bacillota` clade (`v2` only; included in both GTDB & NCBI modes) | **Precaution, no verified primary experimental source** (exempted conservatively in `v2_split`; note that in NCBI `names.dmp` class `Desulfitobacteriia` does not sit directly under `Bacillota` but is still exempted through its own TaxID) |
| `c__UBA4882` (GTDB-only uncultured class; absent in NCBI Taxonomy) | Exempted `Bacillota` class (`v1` & `v2`, GTDB mode only) | **Precaution, no primary experimental source** (uncultured GTDB class grouping near diderm `Bacillota` lineages; absent from NCBI Taxonomy) |
| `p__Actinomycetota` (`NCBI:201174`) — non-`Mycobacteriales` | Monoderm (no OM, no LPS) | Sutcliffe (2010) *Trends Microbiol* 18:464–469 (`doi:10.1016/j.tim.2010.06.005`); Chiaradia et al. (2017) *Sci Rep* 7:12807 (`doi:10.1038/s41598-017-12718-4`) |
| `o__Mycobacteriales` (`NCBI:85007`, syn. `Corynebacteriales`) | **No LPS** (`TRAIT_MONODERM_NO_LPS`), **OM ALLOWED in `v2_split`** (mycomembrane); forbidden in `v1_combined` | Hoffmann et al. (2008) *PNAS* 105:3963–3967 (`doi:10.1073/pnas.0709530105`); Zuber et al. (2008) *J Bacteriol* 190:5672–5680 (`doi:10.1128/JB.01919-07`); Chiaradia et al. (2017) `doi:10.1038/s41598-017-12718-4` |
| `p__Mycoplasmatota` (`544448`) / `c__Mollicutes` (`31969`) / `o__Mycoplasmatales` (`2085`) / `f__Mycoplasmataceae` (`2092`) | Wall-less & monoderm (no PG, no OM, no LPS) | Razin, Yogev & Naot (1998) *MMBR* 62:1094–1156 (`doi:10.1128/MMBR.62.4.1094-1156.1998`) |
| `p__Cyanobacteriota` (`NCBI:1117`) | Oxygenic photosynthesis (`PSI`, `PSII`, `OEC`, `phycobilisome`, `Chl a`) | Soo et al. (2017) *Science* 355:1436–1440 (`doi:10.1126/science.aal3794`); Cardona (2019) *Open Biology* 9:180246 (`doi:10.1098/rsob.180246`). *Caveat noted:* green sulfur bacteria (`Chlorobiota`) and heliobacteria (`Heliobacteriaceae`) possess type-I reaction centres and chlorophyll *a*, so `GO:0009522`/`GO:0033305` may cause false removals in those clades on the held-out audit. |
| `p__Methanobacteriota` (`28890`), `p__Halobacteriota` (`3100166`), `p__Thermoplasmatota` (`2283796`), `p__Thermoproteota` (`28889`), `p__Korarchaeota` / `Candidatus Korarchaeia` (`3342163`) | Allowed methanogenic archaeal phyla (`v1` & `v2`; `TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY`, aligned in GTDB & NCBI!) | Evans et al. (2019) *Nature Rev Microbiol* 17:219–232 (`doi:10.1038/s41579-018-0136-7`); Borrel et al. (2019) *Nature Microbiol* 4:603–613 (`doi:10.1038/s41564-019-0363-3`); McKay et al. (2019) *Nature Microbiol* 4:614–622 (`doi:10.1038/s41564-019-0362-4`) |

---

## 2. Candidate Rules Considered and DROPPED (External Ontological/Biological Grounds Only)

1. **Broad `GO:0015995` (`chlorophyll biosynthetic process`)** — DROPPED because `go-basic.obo.gz` places anoxygenic `bacteriochlorophyll` terms (`GO:0030494`, `0036069`, `0036070`, `0036354`) under it.
2. **Broad `GO:0030435` (`sporulation resulting in formation of a cellular spore`)** — DROPPED because it covers non-endospore *Streptomyces* exospores and *Myxococcus* myxospores.
3. **`GO:0090641` (`microsporidian-type endospore`)** — DROPPED because it is a eukaryotic fungal (Microsporidia) structure term.
4. **Treating `p__Chloroflexota` as strictly monoderm** — DROPPED because envelope architecture in `Chloroflexota` is heterogeneous/contested (Sutcliffe 2011 *Environ Microbiol* `doi:10.1111/j.1462-2920.2010.02339.x`; Taib et al. 2020 `doi:10.1038/s41559-020-01299-7`).
5. **Patchy HGT-prone traits (`flagellar motility` `GO:0071973`, `nitrogen fixation` `GO:0009399`, `aerobic respiration` `GO:0009060`)** — DROPPED because frequent HGT and intra-phylum loss make clade-level exclusions biologically unsafe.
6. **Domain-only rules (`Bacteria` vs `Archaea`)** — DROPPED from S7 because they are already enforced in v9.5.
