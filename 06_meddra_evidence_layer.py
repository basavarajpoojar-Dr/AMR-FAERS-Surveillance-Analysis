"""
06_meddra_evidence_layer.py
STAGE 1 (requires raw_inputs/faers.csv and derived_data/faers_dedup_parsed.pkl)

Builds the supplementary MedDRA-term evidence layer (Level 2: resistance-concept
terms, organism-agnostic; Level 3: organism-associated terms, NOT resistance-
confirmed) and computes disproportionality metrics for both, restricted to the six
antibiotic classes with the largest FAERS representation (beta-lactams, carbapenems,
cephalosporins, fluoroquinolones, glycopeptides, macrolides). Does not modify the
Level 1 (locked, primary) FAERS results produced by script 02.

Output: supplementary_tables/meddra_level2_3_metrics.csv
        supplementary_tables/meddra_mapping_framework.csv

Dependencies: pandas, numpy, scipy
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.special import digamma

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import require_raw, DERIVED_DATA, SUPP_TABLES

LEVEL2_TERMS = ['Drug Resistance', 'Multiple-Drug Resistance', 'Pathogen Resistance',
                'Antimicrobial Susceptibility Test Resistant', 'Genotype Drug Resistance Test Positive',
                'Drug Resistance Mutation']
LEVEL3_ENTEROCOCCUS = ['Enterococcal Infection', 'Enterococcal Bacteraemia', 'Enterococcal Sepsis',
                        'Endocarditis Enterococcal', 'Meningitis Enterococcal', 'Urinary Tract Infection Enterococcal',
                        'Enterococcus Test Positive']
LEVEL3_STAPHYLOCOCCUS = ['Staphylococcal Infection', 'Staphylococcal Bacteraemia', 'Staphylococcal Sepsis',
                          'Staphylococcal Abscess', 'Staphylococcal Osteomyelitis', 'Cellulitis Staphylococcal',
                          'Pneumonia Staphylococcal', 'Endocarditis Staphylococcal', 'Toxic Shock Syndrome Staphylococcal',
                          'Necrotising Fasciitis Staphylococcal', 'Staphylococcal Scalded Skin Syndrome',
                          'Septic Arthritis Staphylococcal', 'Wound Infection Staphylococcal',
                          'Urinary Tract Infection Staphylococcal', 'Staphylococcus Test Positive',
                          'Gastroenteritis Staphylococcal', 'Staphylococcal Pharyngitis',
                          'Ear Infection Staphylococcal', 'Eye Infection Staphylococcal',
                          'Bursitis Infective Staphylococcal']
SIX_CLASSES = ['Beta-Lactam', 'Carbapenem', 'Cephalosporin', 'Fluoroquinolone', 'Glycopeptide', 'Macrolide']


def has_any(reaction_str, term_set):
    if pd.isna(reaction_str):
        return False
    return len(set(t.strip() for t in str(reaction_str).split(';')) & term_set) > 0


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
    ll1, ll2 = pi * stats.nbinom.pmf(a_arr, a1, p1), (1 - pi) * stats.nbinom.pmf(a_arr, a2, p2)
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
    faers_path = require_raw("faers.csv")
    react = pd.read_csv(faers_path, usecols=['FAERSFDA_Case_ID', 'FAERSFDA_Reactions'], low_memory=False)
    react = react.drop_duplicates(subset=['FAERSFDA_Case_ID'], keep='first')

    df = pd.read_pickle(f"{DERIVED_DATA}/faers_dedup_parsed.pkl")
    df = df.merge(react, on='FAERSFDA_Case_ID', how='left')
    N = len(df)

    df['Level2_ResistanceConcept'] = df['FAERSFDA_Reactions'].apply(lambda r: has_any(r, set(LEVEL2_TERMS)))
    df['Level3_Enterococcus'] = df['FAERSFDA_Reactions'].apply(lambda r: has_any(r, set(LEVEL3_ENTEROCOCCUS)))
    df['Level3_Staphylococcus'] = df['FAERSFDA_Reactions'].apply(lambda r: has_any(r, set(LEVEL3_STAPHYLOCOCCUS)))
    print(f"Level2_ResistanceConcept cases: {df['Level2_ResistanceConcept'].sum()}")
    print(f"Level3_Enterococcus cases: {df['Level3_Enterococcus'].sum()}")
    print(f"Level3_Staphylococcus cases: {df['Level3_Staphylococcus'].sum()}")

    lut = pd.read_csv(f"{SUPP_TABLES}/antibiotic_lookup.csv") if False else None  # placeholder, see note below
    # Antibiotic -> class mapping: reuse the FAERS lookup dictionary produced in script 01's
    # dependency (antibiotic_map.py REGISTRY does not carry class labels; class labels come
    # from the original FAERS extract's static reference table, repurposed as a dictionary
    # -- see manuscript Methods, "Critical data-integrity finding"). Loaded directly here.
    lut = pd.read_csv(faers_path, usecols=['Active_Ingredient', 'Antibiotic_Class'], low_memory=False).drop_duplicates('Active_Ingredient')
    class_map = lut.set_index('Active_Ingredient')['Antibiotic_Class'].to_dict()

    exploded = df[['FAERSFDA_Case_ID', 'antibiotics']].explode('antibiotics').dropna(subset=['antibiotics'])
    exploded = exploded.rename(columns={'antibiotics': 'antibiotic'})
    exploded['class'] = exploded['antibiotic'].map(class_map)
    exploded = exploded[exploded['class'].isin(SIX_CLASSES)]
    drugs = sorted(exploded['antibiotic'].unique())
    print(f"Antibiotics in the six target classes: {len(drugs)}")

    events = {'Level2_ResistanceConcept': 'Level2_ResistanceConcept',
              'Level3_Enterococcus': 'Level3_Enterococcus', 'Level3_Staphylococcus': 'Level3_Staphylococcus'}
    rows = []
    for ev_name, ev_col in events.items():
        event_true_ids = set(df.loc[df[ev_col], 'FAERSFDA_Case_ID'])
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
    cells = cells.merge(lut, left_on='antibiotic', right_on='Active_Ingredient', how='left').drop(columns=['Active_Ingredient'])

    out_path = f"{SUPP_TABLES}/meddra_level2_3_metrics.csv"
    cells.to_csv(out_path, index=False)
    print(f"Saved: {out_path}")
    print(f"Signals: {cells.signal.sum()} / {len(cells)}")


if __name__ == "__main__":
    main()
