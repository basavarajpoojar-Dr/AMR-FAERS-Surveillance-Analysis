# Data Dictionary: derived_data/sensitivity_results.csv

Produced by: `analysis/Python_scripts/04_mbrf_breakpoint_sufficiency.py`
Cross-dataset sensitivity comparison: ATLAS (primary source) vs. KEYSTONE/GEARS
(independent sensitivity datasets) resistance prevalence, for the three
MIC-validatable phenotypes (VRE, MRSA, ESBL-proxy).

| Variable | Type | Description |
|---|---|---|
| `phenotype` | string | `VRE`, `MRSA`, or `ESBL_proxy` |
| `atlas_primary_pct` | float | Pooled ATLAS resistance prevalence (%) for this phenotype, primary source |
| `sensitivity_dataset` | string | `KEYSTONE` or `GEARS` |
| `sensitivity_organism` | string | Organism group tested in the sensitivity dataset |
| `sensitivity_antibiotic` | string | Antibiotic tested (breakpoint applied per script 04) |
| `sensitivity_pct` | float | Resistance prevalence (%) from the sensitivity dataset |
| `sensitivity_n_isolates` | int | Isolate count underlying the sensitivity estimate |

**Interpretation**: all three phenotypes show the same rank order and comparable
magnitude between the ATLAS primary estimate and the independent KEYSTONE/GEARS
sensitivity estimates (within ~5-8 percentage points), despite non-overlapping
patient populations, collection periods, and sponsor organisations. This
concordance supports the reliability of the primary ATLAS-derived resistance
estimates used throughout the cross-validation analysis (see
`data_dictionary/AMR_framework_dictionary.md`).

**Breakpoints applied** (KEYSTONE/GEARS only; ATLAS uses native interpretation):
CLSI M100, 33rd edition (2023). Full breakpoint table, guideline references, and
per-combination scientific justification: `supplementary_tables/mbrf_breakpoint_reference.csv`.

**Known limitation**: open-ended MIC readings (e.g. ">2") were interpreted using
a doubling-dilution convention (true value = next tested concentration). See
`supplementary_tables/censored_mic_sensitivity.csv` for the validated sensitivity
check confirming this convention is methodologically necessary for oxacillin
specifically (a literal-value alternative is internally incoherent for this
antibiotic).
