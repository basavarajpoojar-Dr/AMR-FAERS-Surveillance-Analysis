# Data Dictionary: derived_data/FAERS_results.csv

Produced by: `analysis/Python_scripts/02_faers_disproportionality.py`
One row per antibiotic x AMR-event-category combination (445 rows = 89 antibiotics x 5 events).

| Variable | Type | Description |
|---|---|---|
| `antibiotic` | string | Canonical antibiotic name (curated dictionary; see `antibiotic_map.py`) |
| `event` | string | AMR-event category: `General_AMR_Signal`, `CDI`, `VRE`, `MRSA`, `ESBL` |
| `a` | float | Reported cases: exposed to antibiotic AND event flagged |
| `b` | float | Reported cases: exposed to antibiotic AND event NOT flagged |
| `c` | float | Reported cases: NOT exposed to antibiotic AND event flagged |
| `d` | float | Reported cases: NOT exposed to antibiotic AND event NOT flagged |
| `n_exposed` | int | Total cases exposed to this antibiotic (a + b) |
| `n_event` | int | Total cases with this event flagged, database-wide (a + c) |
| `PRR` | float | Proportional Reporting Ratio = [a/(a+b)] / [c/(c+d)] |
| `ROR` | float | Reporting Odds Ratio = (a*d) / (b*c) |
| `chi2` | float | Chi-square statistic for the 2x2 table (Yates-uncorrected) |
| `p_value` | float | p-value from chi2, 1 df |
| `EBGM` | float | Empirical Bayes Geometric Mean (MGPS/DuMouchel shrinkage estimate) |
| `EB05` | float | Lower 5% credible bound of the EBGM posterior |
| `expected_count` | float | Expected count under independence, E = (a+b)(a+c)/N, used in the MGPS fit |
| `signal` | bool | TRUE if a>=3 AND PRR>=2 AND chi2>=4 AND EB05>=2 (pre-specified signal threshold) |
| `Antibiotic_Class` | string | Antibiotic class (e.g. Fluoroquinolone, Carbapenem) |
| `WHO_AWaRe_Category` | string | WHO AWaRe tier: Access / Watch / Reserve |

**Comparator**: whole-database (all other drugs in the FAERS extract), the pre-specified
primary analysis. See `supplementary_tables/active_comparator_metrics.csv` for the
active-comparator (within-class) sensitivity reanalysis.

**Universe**: N = 418,254 deduplicated FAERS cases (527,774 raw rows). See
`analysis/Python_scripts/01_parse_faers_exposure.py` for the exposure-reconstruction
methodology and the data-integrity finding that motivated it.
