"""
08_cross_validation_correlation.py
STAGE 2 -- fully reproducible from shipped package data only
(requires derived_data/FAERS_results.csv and derived_data/AMR_framework.csv,
 both produced by Stage 1 scripts 02 and 03, and shipped with this package)

Primary confirmatory analysis: correlates FAERS disproportionality metrics against
ATLAS overall resistance burden, at both the aggregate (general-AMR-signal) and
phenotype-specific (CDI/VRE/MRSA/ESBL) level, with bootstrap confidence intervals
and a leave-one-out influence (leverage) diagnostic.

Output: supplementary_tables/correlation_general_signal.csv
        supplementary_tables/correlation_phenotype_level.csv
        supplementary_tables/correlation_bootstrap_ci.csv
        supplementary_tables/correlation_leverage_diagnostic.csv

Dependencies: pandas, numpy, scipy
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import DERIVED_DATA, SUPP_TABLES

np.random.seed(42)  # fixed seed for reproducible bootstrap resampling


def bootstrap_rho(x, y, n_boot=10000):
    n = len(x)
    idx = np.arange(n)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        s = np.random.choice(idx, n, replace=True)
        boots[i], _ = stats.spearmanr(x.iloc[s], y.iloc[s])
    return np.percentile(boots, [2.5, 97.5])


def main():
    faers = pd.read_csv(f"{DERIVED_DATA}/FAERS_results.csv")
    overall = pd.read_csv(f"{DERIVED_DATA}/AMR_framework.csv")

    # --- general AMR signal: all four metrics ---
    gen = faers[faers.event == 'General_AMR_Signal']
    m = gen.merge(overall, on='antibiotic', how='inner')
    m = m[m['n_tested_total'] >= 100]
    print(f"n antibiotics with sufficient ATLAS data: {len(m)}")

    rows = []
    for metric in ['PRR', 'ROR', 'EBGM', 'EB05']:
        rho, p = stats.spearmanr(m[metric], m['pct_resistant_overall'])
        r, pp = stats.pearsonr(m[metric], m['pct_resistant_overall'])
        rows.append(dict(metric=metric, n=len(m), spearman_rho=round(rho, 3), spearman_p=round(p, 4),
                          pearson_r=round(r, 3), pearson_p=round(pp, 4)))
    gen_out = pd.DataFrame(rows)
    gen_out.to_csv(f"{SUPP_TABLES}/correlation_general_signal.csv", index=False)
    print(gen_out.to_string(index=False))

    # --- phenotype-level: CDI / VRE / MRSA / ESBL, EBGM ---
    phen_rows = []
    for phen in ['General_AMR_Signal', 'CDI', 'VRE', 'MRSA', 'ESBL']:
        sub = faers[faers.event == phen][['antibiotic', 'EBGM']]
        mm = sub.merge(overall, on='antibiotic', how='inner')
        mm = mm[mm['n_tested_total'] >= 100]
        rho, p = stats.spearmanr(mm['EBGM'], mm['pct_resistant_overall'])
        phen_rows.append(dict(phenotype=phen, metric='EBGM', n=len(mm), spearman_rho=round(rho, 3), spearman_p=round(p, 4)))
    phen_out = pd.DataFrame(phen_rows)
    phen_out.to_csv(f"{SUPP_TABLES}/correlation_phenotype_level.csv", index=False)
    print(phen_out.to_string(index=False))

    # --- bootstrap 95% CIs (10,000 resamples, fixed seed) ---
    boot_rows = []
    for phen in ['General_AMR_Signal', 'CDI', 'VRE', 'MRSA', 'ESBL']:
        sub = faers[faers.event == phen][['antibiotic', 'EBGM']]
        mm = sub.merge(overall, on='antibiotic', how='inner')
        mm = mm[mm['n_tested_total'] >= 100]
        rho, p = stats.spearmanr(mm['EBGM'], mm['pct_resistant_overall'])
        lo, hi = bootstrap_rho(mm['EBGM'], mm['pct_resistant_overall'])
        boot_rows.append(dict(phenotype=phen, n=len(mm), rho=round(rho, 3),
                               ci_lo=round(lo, 3), ci_hi=round(hi, 3), p=round(p, 4)))
    boot_out = pd.DataFrame(boot_rows)
    boot_out.to_csv(f"{SUPP_TABLES}/correlation_bootstrap_ci.csv", index=False)
    print(boot_out.to_string(index=False))

    # --- leave-one-out influence diagnostic (general AMR signal, EBGM) ---
    rho_full, _ = stats.spearmanr(m['EBGM'], m['pct_resistant_overall'])
    m_reset = m.reset_index(drop=True)
    infl_rows = []
    for i in range(len(m_reset)):
        sub_i = m_reset.drop(i)
        r, _ = stats.spearmanr(sub_i['EBGM'], sub_i['pct_resistant_overall'])
        infl_rows.append(dict(antibiotic=m_reset.loc[i, 'antibiotic'], rho_excl=round(r, 3), delta=round(r - rho_full, 3)))
    infl_out = pd.DataFrame(infl_rows).sort_values('delta', key=abs, ascending=False)
    infl_out.to_csv(f"{SUPP_TABLES}/correlation_leverage_diagnostic.csv", index=False)
    print(f"Full-sample rho={rho_full:.3f}; most influential points:")
    print(infl_out.head(5).to_string(index=False))


if __name__ == "__main__":
    main()
