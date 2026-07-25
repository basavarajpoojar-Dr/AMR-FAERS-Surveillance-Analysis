# Data Dictionary: derived_data/AMR_framework.csv

Produced by: `analysis/Python_scripts/03_atlas_resistance_indicators.py`
One row per antibiotic (43 antibiotics with native ATLAS S/I/R interpretation),
giving overall resistance burden pooled across all tested organisms.

| Variable | Type | Description |
|---|---|---|
| `antibiotic` | string | Canonical antibiotic name (matches `FAERS_results.csv` naming) |
| `n_tested_total` | int | Total ATLAS isolates tested against this antibiotic, all organisms pooled |
| `n_resistant_total` | int | Total isolates classified Resistant (native ATLAS interpretation) |
| `n_organisms` | int | Number of distinct organism species contributing to this antibiotic's total |
| `pct_resistant_overall` | float | 100 * n_resistant_total / n_tested_total |

**Source**: ATLAS (Vivli AMR Register), 1,011,168 isolates, 2004-2024, native
CLSI/EUCAST-consistent S/I/R interpretation (47 antibiotics tested; 43 have
sufficient organism coverage to appear in this pooled summary).

**Use in this package**: this is the primary microbiological resistance-burden
reference against which FAERS_results.csv is cross-validated (see
`supplementary_tables/correlation_*.csv`). Analyses restrict to antibiotics with
`n_tested_total >= 100` (37 antibiotics) to avoid unstable small-sample estimates.

For organism-level (not pooled) resistance prevalence, see
`supplementary_tables/atlas_resistance_by_organism.csv`.

For the locked breakpoint definitions used to derive VRE / MRSA / ESBL-proxy
phenotype-specific resistance (a related but methodologically distinct
phenotype-defining analysis, not the pooled "overall" burden in this file), see
`supplementary_tables/mbrf_breakpoint_reference.csv`.
