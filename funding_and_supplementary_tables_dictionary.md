# Data Dictionary: derived_data/funding_alignment_summary.csv and Supplementary Tables

## derived_data/funding_alignment_summary.csv
Produced by: `analysis/Python_scripts/07_funding_alignment.py`

| Variable | Type | Description |
|---|---|---|
| `phenotype` | string | `CDI`, `VRE`, `MRSA`, or `ESBL` |
| `n_grants` | int | Number of Global AMR R&D Hub grant records matched to this phenotype (organism-level keyword match; see `funding_keyword_sensitivity.csv`) |
| `amount_usd` | float | Total funding (USD) matched to this phenotype |
| `funding_pct_of_total` | float | 100 * amount_usd / $20,496,589,982 (total funding across all 21,197 grants in the dataset) |
| `atlas_resistance_pct` | float | ATLAS resistance burden (%) for this phenotype (NaN for CDI -- no MIC benchmark available); VRE uses *E. faecium only*; ESBL uses the simple average of E. coli and K. pneumoniae ceftriaxone-resistance % |
| `alignment_ratio` | float | (funding share among VRE/MRSA/ESBL) / (resistance-burden share among VRE/MRSA/ESBL). 1.0 = proportional; <0.7 = potential under-investment; >1.3 = relatively higher investment. NaN for CDI. |
| `burden_rank` | int | Rank by resistance burden among VRE/MRSA/ESBL (1 = highest burden) |
| `funding_rank` | int | Rank by funding share among VRE/MRSA/ESBL (1 = highest funding) |
| `rank_mismatch` | int | \|burden_rank - funding_rank\| |
| `funding_intensity_per_burden_unit` | float | funding_pct_of_total / atlas_resistance_pct (descriptive prioritisation metric only -- NOT an efficiency or effectiveness measure) |
| `interpretation` | string | Text label derived from `alignment_ratio` |

**Important caveats** (see manuscript, "Exploratory AMR Research Investment
Alignment"): (1) funding-phenotype mapping is organism-level, not strict
phenotype-specific -- the underlying dataset's categorical fields contain no
literal "MRSA"/"VRE"/"ESBL"/"CDI" term (confirmed by exhaustive search; see
`funding_keyword_sensitivity.csv`); (2) none of these results should be read as
implying funding causes, prevents, or predicts resistance outcomes; (3) CDI is
excluded from the alignment ratio, rank, and intensity calculations because no
MIC-based resistance benchmark exists for *C. difficile* in any of the four
Vivli datasets examined.

## supplementary_tables/ -- file index

| File | Produced by | Contents |
|---|---|---|
| `atlas_resistance_by_organism.csv` | 03 | Organism x antibiotic resistance prevalence (not pooled), ATLAS native interpretation |
| `mbrf_breakpoint_reference.csv` | 04 | Locked Master Breakpoint Reference Framework: per-combination isolate counts, breakpoints applied, eligibility classification |
| `active_comparator_metrics.csv` | 05 | Full PRR/ROR/EBGM/EB05 results under the active-comparator (within-class) design |
| `active_comparator_vs_primary_correlation.csv` | 05 | Correlation of active-comparator metrics against ATLAS resistance burden, all 5 event categories |
| `meddra_level2_3_metrics.csv` | 06 | Supplementary MedDRA evidence layer: Level 2 (resistance-concept) and Level 3 (organism-associated) disproportionality metrics, 6 antibiotic classes |
| `funding_keyword_sensitivity.csv` | 07 | Strict vs. broad keyword-matching comparison for funding-phenotype mapping |
| `funding_temporal_alignment.csv` | 07 | Annual funding vs. annual resistance prevalence Spearman correlation, per phenotype (exploratory, non-causal) |
| `correlation_general_signal.csv` | 08 | Primary correlation (all 4 metrics) of general-AMR-signal FAERS results vs. ATLAS resistance burden |
| `correlation_phenotype_level.csv` | 08 | Same correlation, computed separately per phenotype (CDI/VRE/MRSA/ESBL) |
| `correlation_bootstrap_ci.csv` | 08 | 95% bootstrap CIs (10,000 resamples, seed=42) for all phenotype-level correlations |
| `correlation_leverage_diagnostic.csv` | 08 | Leave-one-out influence analysis for the general-AMR-signal correlation |
| `evidence_classification.csv` | 09 | Per-antibiotic evidence tier (Strong/Moderate/Limited/No supporting evidence) |
| `integrated_risk_framework.csv` | 09 | Three-tier risk classification combining evidence tier and phenotype-specific signal counts |
| `evidence_tier_wilson_ci.csv` | 10 | Wilson score 95% CIs for evidence-tier proportions |
| `power_precision.csv` | 10 | Minimum detectable \|Spearman rho\| at the study's sample size |
| `aware_tier_tests.csv` | 11 | Kruskal-Wallis and ordinal-Spearman tests of WHO AWaRe tier vs. FAERS EBGM |
| `aware_regression.csv` | 11 | Multiple regression: EBGM ~ resistance burden + AWaRe tier |
| `censored_mic_sensitivity.csv` | 12 | Literal-value vs. doubling-dilution MIC-interpretation sensitivity check |
