"""
11_aware_covariate_test.py
STAGE 2 -- fully reproducible from shipped package data only
(requires derived_data/FAERS_results.csv, derived_data/AMR_framework.csv)

Formally tests WHO AWaRe tier (Access/Watch/Reserve) as a predictor of FAERS
general-AMR-signal EBGM, both alone (Kruskal-Wallis; ordinal Spearman) and
jointly with resistance burden (multiple OLS regression). This was added
specifically to move the AWaRe-tier pattern discussed qualitatively in the
manuscript from a descriptive observation to a formally tested (here: non-
significant, likely underpowered at n=37) result.

Output: supplementary_tables/aware_tier_tests.csv
        supplementary_tables/aware_regression.csv

Dependencies: pandas, numpy, scipy
"""
import sys
import numpy as np
import numpy.linalg as la
import pandas as pd
from scipy import stats

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import DERIVED_DATA, SUPP_TABLES


def main():
    faers = pd.read_csv(f"{DERIVED_DATA}/FAERS_results.csv")
    overall = pd.read_csv(f"{DERIVED_DATA}/AMR_framework.csv")

    gen = faers[faers.event == 'General_AMR_Signal'][['antibiotic', 'EBGM', 'WHO_AWaRe_Category']]
    m = gen.merge(overall, on='antibiotic', how='inner')
    m = m[m['n_tested_total'] >= 100].copy()
    print(m['WHO_AWaRe_Category'].value_counts())

    groups = [m.loc[m.WHO_AWaRe_Category == t, 'EBGM'].values for t in ['Access', 'Watch', 'Reserve']]
    H, p_kw = stats.kruskal(*groups)
    print(f"Kruskal-Wallis EBGM ~ AWaRe tier: H={H:.3f}, p={p_kw:.4f}")

    tier_map = {'Access': 1, 'Watch': 2, 'Reserve': 3}
    m['aware_ordinal'] = m['WHO_AWaRe_Category'].map(tier_map)
    rho, p_sp = stats.spearmanr(m['aware_ordinal'], m['EBGM'])
    print(f"Spearman AWaRe-ordinal vs EBGM: rho={rho:.3f}, p={p_sp:.4f}")

    tests = pd.DataFrame([
        dict(test='Kruskal-Wallis EBGM~AWaRe', statistic=round(H, 3), p=round(p_kw, 4), n=len(m)),
        dict(test='Spearman AWaRe-ordinal~EBGM', statistic=round(rho, 3), p=round(p_sp, 4), n=len(m)),
    ])
    tests.to_csv(f"{SUPP_TABLES}/aware_tier_tests.csv", index=False)

    X = np.column_stack([np.ones(len(m)), m['pct_resistant_overall'].values, m['aware_ordinal'].values])
    y = m['EBGM'].values
    beta, _, _, _ = la.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n_obs, k = X.shape
    dof = n_obs - k
    mse = np.sum(resid ** 2) / dof
    se = np.sqrt(np.diag(mse * la.inv(X.T @ X)))
    tvals = beta / se
    pvals = 2 * (1 - stats.t.cdf(np.abs(tvals), dof))
    names = ['Intercept', 'pct_resistant_overall', 'AWaRe_ordinal']
    reg = pd.DataFrame({'term': names, 'beta': beta, 'se': se, 't': tvals, 'p': pvals})
    reg.to_csv(f"{SUPP_TABLES}/aware_regression.csv", index=False)
    r2 = 1 - np.sum(resid ** 2) / np.sum((y - y.mean()) ** 2)
    print(reg.to_string(index=False))
    print(f"R^2={r2:.3f}, n={n_obs}")


if __name__ == "__main__":
    main()
