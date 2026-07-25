"""
02_faers_disproportionality.py
STAGE 1 (requires derived_data/faers_dedup_parsed.pkl, produced by script 01)

Computes PRR, ROR, EBGM, and EB05 for every antibiotic x AMR-event-category
combination using the whole-database comparator and a jointly-fit two-component
gamma-Poisson (MGPS / DuMouchel empirical Bayes) shrinkage model.

Output: derived_data/FAERS_results.csv
        (this is the package's primary FAERS results file, shipped with the repo)

Dependencies: pandas, numpy, scipy
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.special import digamma

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import DERIVED_DATA, require_raw

EVENTS = {
    'General_AMR_Signal': 'FAERSFDA_General_AMR_Signal_Flag',
    'CDI': 'FAERSFDA_CDI_Flag',
    'VRE': 'FAERSFDA_VRE_Flag',
    'MRSA': 'FAERSFDA_MRSA_Flag',
    'ESBL': 'FAERSFDA_ESBL_Flag',
}


def fit_mgps(cells):
    """Fit a two-component gamma-Poisson mixture jointly across all cells and
    return per-cell EBGM / EB05 via empirical-Bayes posterior shrinkage."""
    N_total = cells[['a', 'b', 'c', 'd']].iloc[0].sum()
    E = ((cells['a'] + cells['b']) * (cells['a'] + cells['c']) / N_total).values
    n = cells['a'].values

    def neg_ll(params):
        a1, b1, a2, b2, pi = params
        if min(a1, b1, a2, b2) <= 1e-4 or not (0 < pi < 1):
            return 1e10
        p1 = b1 / (b1 + E)
        p2 = b2 / (b2 + E)
        ll1 = stats.nbinom.pmf(n, a1, p1)
        ll2 = stats.nbinom.pmf(n, a2, p2)
        mix = np.clip(pi * ll1 + (1 - pi) * ll2, 1e-300, None)
        return -np.sum(np.log(mix))

    res = optimize.minimize(neg_ll, [0.3, 0.3, 2.0, 2.0, 0.6], method='Nelder-Mead',
                             options=dict(maxiter=20000, xatol=1e-6, fatol=1e-6))
    if not res.success:
        print("WARNING: MGPS optimizer did not report convergence; results may be unstable.")
    a1, b1, a2, b2, pi = res.x

    p1 = b1 / (b1 + E)
    p2 = b2 / (b2 + E)
    ll1 = pi * stats.nbinom.pmf(n, a1, p1)
    ll2 = (1 - pi) * stats.nbinom.pmf(n, a2, p2)
    Q1 = ll1 / (ll1 + ll2 + 1e-300)
    Q2 = 1 - Q1

    ebgm = np.exp(Q1 * (digamma(a1 + n) - np.log(b1 + E)) + Q2 * (digamma(a2 + n) - np.log(b2 + E)))

    eb05 = np.full(len(cells), np.nan)
    for i in range(len(cells)):
        a1n, b1e = a1 + n[i], b1 + E[i]
        a2n, b2e = a2 + n[i], b2 + E[i]
        q1, q2 = Q1[i], Q2[i]

        def cdf(x):
            return q1 * stats.gamma.cdf(x, a1n, scale=1 / b1e) + q2 * stats.gamma.cdf(x, a2n, scale=1 / b2e)

        lo, hi = 1e-6, 1000
        while cdf(hi) < 0.05 and hi < 1e8:
            hi *= 10
        try:
            eb05[i] = optimize.brentq(lambda x: cdf(x) - 0.05, lo, hi)
        except Exception:
            pass

    return ebgm, eb05, E


def main():
    df = pd.read_pickle(f"{DERIVED_DATA}/faers_dedup_parsed.pkl")
    N = len(df)
    for c in EVENTS.values():
        df[c] = df[c].astype(str).str.strip().str.lower().map({'true': True, 'false': False}).fillna(False)

    exploded = df[['FAERSFDA_Case_ID', 'antibiotics']].explode('antibiotics').dropna(subset=['antibiotics'])
    exploded = exploded.rename(columns={'antibiotics': 'antibiotic'})
    drugs = sorted(exploded['antibiotic'].unique())
    print(f"Distinct antibiotics matched: {len(drugs)}")

    rows = []
    for ev_name, ev_col in EVENTS.items():
        event_true_ids = set(df.loc[df[ev_col], 'FAERSFDA_Case_ID'])
        n_event = len(event_true_ids)
        for drug in drugs:
            exposed_ids = set(exploded.loc[exploded['antibiotic'] == drug, 'FAERSFDA_Case_ID'])
            n_exposed = len(exposed_ids)
            a = float(len(exposed_ids & event_true_ids))
            b = float(n_exposed) - a
            c = float(n_event) - a
            d = float(N) - float(n_exposed) - c
            rows.append(dict(antibiotic=drug, event=ev_name, a=a, b=b, c=c, d=d,
                              n_exposed=n_exposed, n_event=n_event))

    cells = pd.DataFrame(rows)

    # NOTE: a, b, c, d are cast to float64 above specifically to avoid an int64
    # overflow bug found during development (a*d - b*c can exceed 2^63 for large
    # FAERS counts, silently wrapping to a negative chi-square statistic).
    cells['PRR'] = (cells['a'] / (cells['a'] + cells['b'])) / (cells['c'] / (cells['c'] + cells['d']))
    cells['ROR'] = (cells['a'] * cells['d']) / (cells['b'] * cells['c'])
    cells['chi2'] = ((cells['a'] * cells['d'] - cells['b'] * cells['c']) ** 2 *
                      (cells['a'] + cells['b'] + cells['c'] + cells['d'])) / \
                    ((cells['a'] + cells['b']) * (cells['c'] + cells['d']) *
                     (cells['a'] + cells['c']) * (cells['b'] + cells['d']))
    cells['p_value'] = 1 - stats.chi2.cdf(cells['chi2'], df=1)

    ebgm, eb05, expected = fit_mgps(cells)
    cells['EBGM'] = ebgm
    cells['EB05'] = eb05
    cells['expected_count'] = expected
    cells['signal'] = (cells['a'] >= 3) & (cells['PRR'] >= 2) & (cells['chi2'] >= 4) & (cells['EB05'] >= 2)

    # Merge in the antibiotic class / WHO AWaRe category dictionary (repurposed from the
    # FAERS extract's static reference table -- see manuscript Methods, "Critical data-
    # integrity finding"; used here as a name->class/AWaRe lookup only, never as exposure).
    lut_path = require_raw("faers.csv")
    lut = pd.read_csv(lut_path, usecols=['Active_Ingredient', 'Antibiotic_Class', 'WHO_AWaRe_Category'],
                       low_memory=False).drop_duplicates('Active_Ingredient')
    cells = cells.merge(lut, left_on='antibiotic', right_on='Active_Ingredient', how='left').drop(columns=['Active_Ingredient'])

    out_path = f"{DERIVED_DATA}/FAERS_results.csv"
    cells.to_csv(out_path, index=False)
    print(f"Saved: {out_path}  ({len(cells)} antibiotic x event cells)")
    print(f"General-AMR-signal antibiotics meeting signal threshold: "
          f"{cells[(cells.event=='General_AMR_Signal') & cells.signal].shape[0]} / {len(drugs)}")


if __name__ == "__main__":
    main()
