"""
05_active_comparator_reanalysis.py
STAGE 1 (requires derived_data/faers_dedup_parsed.pkl, produced by script 01)

Sensitivity reanalysis restricting the FAERS comparator group to other antibiotic-
exposed cases only (active/within-class comparator), rather than all drugs in the
database (whole-database comparator, script 02's primary analysis). Tests whether
the primary finding depends on comparator choice.

Output: supplementary_tables/active_comparator_metrics.csv
        supplementary_tables/active_comparator_vs_primary_correlation.csv

Dependencies: pandas, numpy, scipy
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.special import digamma

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import DERIVED_DATA, SUPP_TABLES

EVENTS = {
    'General_AMR_Signal': 'FAERSFDA_General_AMR_Signal_Flag', 'CDI': 'FAERSFDA_CDI_Flag',
    'VRE': 'FAERSFDA_VRE_Flag', 'MRSA': 'FAERSFDA_MRSA_Flag', 'ESBL': 'FAERSFDA_ESBL_Flag',
}


def fit_mgps(a_arr, E_arr):
    def neg_ll(params):
        a1, b1, a2, b2, pi = params
        if min(a1, b1, a2, b2) <= 1e-4 or not (0 < pi < 1):
            return 1e10
        p1, p2 = b1 / (b1 + E_arr), b2 / (b2 + E_arr)
        mix = np.clip(pi * stats.nbinom.pmf(a_arr, a1, p1) + (1 - pi) * stats.nbinom.pmf(a_arr, a2, p2), 1e-300, None)
        return -np.sum(np.log(mix))

    res = optimize.minimize(neg_ll, [0.3, 0.3, 2.0, 2.0, 0.6], method='Nelder-Mead',
                             options=dict(maxiter=20000, xatol=1e-6, fatol=1e-6))
    a1, b1, a2, b2, pi = res.x
    p1, p2 = b1 / (b1 + E_arr), b2 / (b2 + E_arr)
    ll1 = pi * stats.nbinom.pmf(a_arr, a1, p1)
    ll2 = (1 - pi) * stats.nbinom.pmf(a_arr, a2, p2)
    Q1 = ll1 / (ll1 + ll2 + 1e-300)
    Q2 = 1 - Q1
    ebgm = np.exp(Q1 * (digamma(a1 + a_arr) - np.log(b1 + E_arr)) + Q2 * (digamma(a2 + a_arr) - np.log(b2 + E_arr)))
    eb05 = np.full(len(a_arr), np.nan)
    for i in range(len(a_arr)):
        a1n, b1e, a2n, b2e, q1, q2 = a1 + a_arr[i], b1 + E_arr[i], a2 + a_arr[i], b2 + E_arr[i], Q1[i], Q2[i]

        def cdf(x):
            return q1 * stats.gamma.cdf(x, a1n, scale=1 / b1e) + q2 * stats.gamma.cdf(x, a2n, scale=1 / b2e)

        lo, hi = 1e-6, 1000
        while cdf(hi) < 0.05 and hi < 1e8:
            hi *= 10
        try:
            eb05[i] = optimize.brentq(lambda x: cdf(x) - 0.05, lo, hi)
        except Exception:
            pass
    return ebgm, eb05


def main():
    df = pd.read_pickle(f"{DERIVED_DATA}/faers_dedup_parsed.pkl")
    for c in EVENTS.values():
        df[c] = df[c].astype(str).str.strip().str.lower().map({'true': True, 'false': False}).fillna(False)

    # Active-comparator universe: cases with >=1 recognised antibiotic only
    df_ab = df[df['antibiotics'].apply(len) > 0].copy()
    N = len(df_ab)
    print(f"Active-comparator universe (antibiotic-exposed cases only): {N:,}")

    exploded = df_ab[['FAERSFDA_Case_ID', 'antibiotics']].explode('antibiotics').dropna(subset=['antibiotics'])
    exploded = exploded.rename(columns={'antibiotics': 'antibiotic'})
    drugs = sorted(exploded['antibiotic'].unique())

    rows = []
    for ev_name, ev_col in EVENTS.items():
        event_true_ids = set(df_ab.loc[df_ab[ev_col], 'FAERSFDA_Case_ID'])
        n_event = len(event_true_ids)
        for drug in drugs:
            exposed_ids = set(exploded.loc[exploded['antibiotic'] == drug, 'FAERSFDA_Case_ID'])
            n_exposed = len(exposed_ids)
            a = float(len(exposed_ids & event_true_ids))
            b, c = float(n_exposed) - a, float(n_event) - a
            d = float(N) - float(n_exposed) - c
            rows.append(dict(antibiotic=drug, event=ev_name, a=a, b=b, c=c, d=d, n_exposed=n_exposed, n_event=n_event))

    cells = pd.DataFrame(rows)
    cells['PRR'] = (cells['a'] / (cells['a'] + cells['b'])) / (cells['c'] / (cells['c'] + cells['d']))
    cells['ROR'] = (cells['a'] * cells['d']) / (cells['b'] * cells['c'])
    cells['chi2'] = ((cells['a'] * cells['d'] - cells['b'] * cells['c']) ** 2 *
                      (cells['a'] + cells['b'] + cells['c'] + cells['d'])) / \
                    ((cells['a'] + cells['b']) * (cells['c'] + cells['d']) * (cells['a'] + cells['c']) * (cells['b'] + cells['d']))
    cells['p_value'] = 1 - stats.chi2.cdf(cells['chi2'], df=1)

    E = ((cells['a'] + cells['b']) * (cells['a'] + cells['c']) / N).values
    cells['EBGM'], cells['EB05'] = fit_mgps(cells['a'].values, E)
    cells['signal'] = (cells['a'] >= 3) & (cells['PRR'] >= 2) & (cells['chi2'] >= 4) & (cells['EB05'] >= 2)

    out1 = f"{SUPP_TABLES}/active_comparator_metrics.csv"
    cells.to_csv(out1, index=False)
    print(f"Saved: {out1}")

    overall = pd.read_csv(f"{DERIVED_DATA}/AMR_framework.csv")
    out = []
    for phen in EVENTS:
        sub = cells[cells.event == phen][['antibiotic', 'PRR', 'ROR', 'EBGM', 'EB05']]
        m = sub.merge(overall, on='antibiotic', how='inner')
        m = m[m['n_tested_total'] >= 100]
        for metric in ['PRR', 'ROR', 'EBGM', 'EB05']:
            rho, p = stats.spearmanr(m[metric], m['pct_resistant_overall'])
            out.append(dict(phenotype=phen, metric=metric, n=len(m), rho=round(rho, 3), p=round(p, 4)))
    out2 = f"{SUPP_TABLES}/active_comparator_vs_primary_correlation.csv"
    pd.DataFrame(out).to_csv(out2, index=False)
    print(f"Saved: {out2}")
    print(pd.DataFrame(out).to_string(index=False))


if __name__ == "__main__":
    main()
