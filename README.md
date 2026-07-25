# AMR_FAERS_Integration_Framework

**Reproducibility package** for a cross-validation study of FDA FAERS pharmacovigilance
disproportionality signals against microbiological AMR surveillance data (Vivli AMR
Register: ATLAS, KEYSTONE, GEARS, SIDERO-WT) and AMR R&D funding data (Global AMR R&D
Hub Dynamic Dashboard).

Analysis period covered by this package: **23 July 2026 - 25 July 2026**.

This package contains **analysis code, derived (non-raw) data, figures, and
supplementary tables only**. Raw source datasets and the manuscript/report documents
are intentionally excluded (see *Data Availability* and *Scope* below).

---

## 1. Project Overview

Spontaneous pharmacovigilance reporting (FAERS) and active microbiological
surveillance (Vivli AMR Register) are two structurally different data sources
sometimes proposed as complementary or substitutable indicators of ecological
antimicrobial resistance (AMR) risk. This project tests, quantitatively and under a
pre-specified, locked analytical framework, whether FAERS disproportionality
measures (PRR, ROR, EBGM, EB05) correlate with independently measured microbiological
resistance burden -- and, as a secondary exploratory question, whether AMR research
funding is aligned with measured resistance burden.

## 2. Objectives

1. Generate a validated FAERS pharmacovigilance disproportionality profile
   (PRR/ROR/EBGM/EB05) for antibiotics across five AMR-related event categories.
2. Derive MIC-based microbiological resistance indicators from Vivli AMR Register
   data under a locked, pre-specified breakpoint reference framework (MBRF) and
   Data Sufficiency Framework.
3. Cross-validate pharmacovigilance signals against microbiological resistance
   burden (primary confirmatory objective), with active-comparator and
   leave-one-out robustness checks.
4. Classify per-antibiotic evidence for FAERS-as-surrogate validity and integrate
   into a three-tier ecological risk framework.
5. Add a supplementary MedDRA-term evidence layer (Level 2: resistance-concept
   terms; Level 3: organism-associated terms) without altering the primary,
   locked analysis.
6. Evaluate AMR R&D funding alignment against measured resistance burden
   (exploratory; descriptive only, no causal claims).

## 3. Data Sources

| Source | Description | Included in this package? |
|---|---|---|
| FDA FAERS | US adverse-event reporting extract, 527,774 case rows | No (raw) -- derived outputs only |
| Vivli AMR Register: ATLAS | 1,011,168 isolates, 2004-2024, native CLSI/EUCAST S/I/R | No (raw) -- derived outputs only |
| Vivli AMR Register: KEYSTONE | 96,303 isolates, omadacycline surveillance, 2015-2025 | No (raw) -- derived outputs only |
| Vivli AMR Register: GEARS | 29,366 isolates, cefepime-taniborbactam-oriented surveillance | No (raw) -- derived outputs only |
| Vivli AMR Register: SIDERO-WT | 47,616 isolates, cefiderocol-focused surveillance | No (raw); excluded from quantitative validation at the framework stage (documented, see MBRF) |
| Global AMR R&D Hub | 21,197 grant records, $20.5B, Dynamic Dashboard export | No (raw) -- derived outputs only |

See **Data Availability** (Section 9) for how to obtain raw source files.

## 4. Software Requirements

- Python >= 3.9
- Packages: `pandas`, `numpy`, `scipy`, `matplotlib`
- No R packages are required (see `analysis/R_scripts/README.md`)

```bash
pip install pandas numpy scipy matplotlib
```

Tested with: Python 3.12, pandas 2.x, numpy 1.26+, scipy 1.11+, matplotlib 3.8+.

## 5. Installation Instructions

```bash
git clone https://github.com/<your-org>/AMR_FAERS_Integration_Framework.git
cd AMR_FAERS_Integration_Framework
pip install pandas numpy scipy matplotlib
```

No compiled dependencies; no build step required.

## 6. Workflow Execution Steps

Scripts are numbered in pipeline order under `analysis/Python_scripts/`. Each script
is independently runnable (`python3 0N_script_name.py`) and prints its outputs and
key summary statistics to stdout as it runs.

### Stage 1 -- requires raw source data (not shipped)
Place raw, converted-to-CSV source files under `raw_inputs/` (create this folder;
see Section 9 for required filenames and schema) before running:

| Script | Requires | Produces |
|---|---|---|
| `01_parse_faers_exposure.py` | `raw_inputs/faers.csv` | case-level exposure table (large; not shipped) |
| `02_faers_disproportionality.py` | output of 01 + `raw_inputs/faers.csv` | `derived_data/FAERS_results.csv` |
| `03_atlas_resistance_indicators.py` | `raw_inputs/atlas.csv` | `derived_data/AMR_framework.csv` |
| `04_mbrf_breakpoint_sufficiency.py` | `raw_inputs/atlas.csv`, `keystone.csv`, `gears.csv` | `derived_data/sensitivity_results.csv` |
| `05_active_comparator_reanalysis.py` | output of 01 | `supplementary_tables/active_comparator_*.csv` |
| `06_meddra_evidence_layer.py` | `raw_inputs/faers.csv` + output of 01 | `supplementary_tables/meddra_level2_3_metrics.csv` |
| `07_funding_alignment.py` | `raw_inputs/funding.csv`, `atlas.csv` | `derived_data/funding_alignment_summary.csv` |
| `12_censored_mic_sensitivity.py` | `raw_inputs/keystone.csv` | `supplementary_tables/censored_mic_sensitivity.csv` |

### Stage 2 -- fully reproducible from shipped `derived_data/` only (no raw data needed)

| Script | Requires | Produces |
|---|---|---|
| `08_cross_validation_correlation.py` | shipped `FAERS_results.csv`, `AMR_framework.csv` | correlation, bootstrap CI, leverage diagnostic tables |
| `09_evidence_classification.py` | shipped `FAERS_results.csv`, `AMR_framework.csv` | evidence classification, integrated risk framework |
| `10_evidence_tier_ci_power.py` | output of 09 | Wilson CIs, power/precision table |
| `11_aware_covariate_test.py` | shipped `FAERS_results.csv`, `AMR_framework.csv` | AWaRe-tier formal statistical tests |
| `13_generate_figures.py` | shipped `derived_data/` files | all 4 package figures |

**Quickest path to verify this package's own internal consistency**: run scripts
08, 09, 10, 11, and 13 in any order -- they require no raw data and will exactly
reproduce every number in `supplementary_tables/` and `figures/` from the shipped
`derived_data/` files alone.

## 7. File Descriptions

```
AMR_FAERS_Integration_Framework/
├── README.md                        <- this file
├── REPRODUCIBILITY_GUIDE.md          <- GitHub/Zenodo/DOI/versioning/citation workflow
├── VALIDATION_NOTES.md               <- script validation log; bugs found & fixed during packaging
├── data_dictionary/                  <- variable-level documentation for every derived file
├── derived_data/
│   ├── FAERS_results.csv             <- primary FAERS disproportionality results (445 rows)
│   ├── AMR_framework.csv             <- primary ATLAS resistance-burden summary (43 antibiotics)
│   ├── sensitivity_results.csv       <- ATLAS vs. KEYSTONE/GEARS cross-dataset sensitivity
│   └── funding_alignment_summary.csv <- exploratory funding-vs-burden alignment summary
├── analysis/
│   ├── Python_scripts/               <- 13 numbered, validated analysis scripts + _paths.py, antibiotic_map.py
│   └── R_scripts/                    <- placeholder (no R code used in this project; see its README)
├── figures/                          <- 4 PNG figures, regenerable via script 13
└── supplementary_tables/             <- 19 CSV files: MBRF, evidence framework, sensitivity checks, etc.
```

## 8. Reproducibility Instructions

1. Every script under `analysis/Python_scripts/` imports its paths from `_paths.py`
   (in the same directory) -- no absolute paths are hardcoded, so the package runs
   unmodified regardless of clone location.
2. Random processes (bootstrap resampling in script 08) use a fixed seed
   (`np.random.seed(42)`) for exact reproducibility.
3. All 13 scripts were executed end-to-end against the original source data during
   packaging and their output was verified to match the published manuscript
   figures exactly, with two exceptions that were identified and corrected during
   this validation -- see `VALIDATION_NOTES.md` for full details.
4. Stage 2 scripts (08-11, 13) are self-contained regression tests: running them
   against the shipped `derived_data/` files is the fastest way for an independent
   researcher to confirm this package reproduces its own reported numbers without
   needing access to any raw, restricted, or large source dataset.

## 9. Data Availability (raw source data -- not included)

Raw datasets are excluded from this package due to size and/or third-party
redistribution restrictions. To run Stage 1 scripts, obtain:

- **FAERS**: US FDA Adverse Event Reporting System quarterly data files,
  https://www.fda.gov/drugs/questions-and-answers-fdas-adverse-event-reporting-system-faers/fda-adverse-event-reporting-system-faers-public-dashboard
- **ATLAS / KEYSTONE / GEARS / SIDERO-WT**: Vivli AMR Register,
  https://amr.vivli.org/
- **Global AMR R&D Hub funding data**: Dynamic Dashboard,
  https://dynamic-dashboard.amrhub.org/

Convert each to CSV and place under a `raw_inputs/` folder you create at the
package root, using the filenames referenced in Section 6 (`faers.csv`,
`atlas.csv`, `keystone.csv`, `gears.csv`, `funding.csv`). Required column names
are documented in the header comments of each Stage 1 script.

## 10. Scope Exclusions

This package deliberately excludes:
- Raw source datasets (see Section 9)
- The main manuscript, final project report, and supplementary appendix (these
  are separate deliverables, not part of the reproducibility package)
- Manuscript/document-generation code (these produce Word documents, not
  analysis results, and are out of scope for a data/code reproducibility package)

## 11. Citation Guidance

If you use this reproducibility package, please cite both the archived repository
release and the associated manuscript once published. See `REPRODUCIBILITY_GUIDE.md`
Section 5 for the recommended citation format and how the Zenodo-issued DOI
resolves to a specific version of this package.

## 12. License

 MIT for code, CC-BY-4.0 for data/tables  See `REPRODUCIBILITY_GUIDE.md` Section 1.

## 13. Contact / Maintainers

Basavaraj Poojar 
              PhD Clinical Pharmacology (MAHE Manipal)
basavaraj.poojar@manipal.edu.my 
https://orcid.org/0000-0002-4974-1921
https://www.researchgate.net/profile/Basavaraj-Poojar?ev=prf_overview

