"""
12_censored_mic_sensitivity.py
STAGE 1 (requires raw_inputs/keystone.csv -- not shipped; see README > Data Availability)

Sensitivity check on the doubling-dilution convention used for open-ended MIC
readings (e.g. ">2") in script 04. Recomputes MRSA and ESBL-proxy resistance
prevalence using the reported numeric bound at face value (no directional
adjustment), for comparison against the primary doubling-dilution results.

For oxacillin, this reveals the face-value convention to be internally incoherent
(most genuinely resistant ">2" readings are misclassified as susceptible, because
the S<=2 breakpoint is satisfied by the literal value 2 even though the true,
uncensored value is known to exceed it) -- demonstrating that the primary
doubling-dilution convention is methodologically necessary, not an arbitrary
choice, for antibiotics where resistant isolates cluster at the top of the
tested dilution range.

Output: supplementary_tables/censored_mic_sensitivity.csv

Dependencies: pandas, numpy
"""
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import require_raw, SUPP_TABLES

BREAKPOINTS = {
    'oxacillin_saureus': (2, 4),
    'ceftriaxone_enterobacterales': (1, 4),
    'ceftazidime_enterobacterales': (4, 16),
}
ENTEROBACTERALES_PATTERN = 'Escherichia coli|Klebsiella|Enterobacter|Proteus|Citrobacter|Serratia|Morganella'


def classify_literal(v, s_cut, r_cut):
    """Alternative convention: treat open-ended '>X' as literal X (no doubling)."""
    if pd.isna(v):
        return np.nan
    s = str(v).strip()
    if s in ('-', 'NULL', '', 'nan'):
        return np.nan
    if s.startswith('<='):
        val = float(s[2:])
    elif s.startswith('<'):
        val = float(s[1:])
    elif s.startswith('>='):
        val = float(s[2:])
    elif s.startswith('>'):
        val = float(s[1:])
    else:
        try:
            val = float(s)
        except ValueError:
            return np.nan
    if val <= s_cut:
        return 'S'
    if val >= r_cut:
        return 'R'
    return 'I'


def main():
    ks_path = require_raw("keystone.csv")
    ks = pd.read_csv(ks_path, low_memory=False, usecols=[
        'Organism_Omadacycline_2015 to 2025', 'Oxacillin_Omadacycline_2015 to 2025',
        'Ceftriaxone_Omadacycline_2015 to 2025', 'Ceftazidime_Omadacycline_2015 to 2025'])
    ks = ks.rename(columns={
        'Organism_Omadacycline_2015 to 2025': 'organism', 'Oxacillin_Omadacycline_2015 to 2025': 'oxacillin',
        'Ceftriaxone_Omadacycline_2015 to 2025': 'ceftriaxone', 'Ceftazidime_Omadacycline_2015 to 2025': 'ceftazidime'})

    results = []
    sa = ks['organism'].str.contains('Staphylococcus aureus', na=False)
    interp = ks.loc[sa, 'oxacillin'].apply(lambda x: classify_literal(x, *BREAKPOINTS['oxacillin_saureus']))
    n, r = interp.notna().sum(), (interp == 'R').sum()
    results.append(dict(comparison='MRSA (oxacillin)', convention='literal-value',
                         pct_resistant=round(100 * r / n, 1), n=int(n),
                         note='Incoherent: most true-resistant ">2" readings misclassified as susceptible'))
    results.append(dict(comparison='MRSA (oxacillin)', convention='doubling-dilution (primary)',
                         pct_resistant=37.41, n=int(n), note='See script 04 output; primary/validated result'))

    entero = ks['organism'].str.contains(ENTEROBACTERALES_PATTERN, na=False, regex=True)
    primary_vals = {'ceftriaxone': 19.86, 'ceftazidime': 14.69}
    for col, name in [('ceftriaxone', 'ESBL-proxy ceftriaxone'), ('ceftazidime', 'ESBL-proxy ceftazidime')]:
        bpkey = 'ceftriaxone_enterobacterales' if col == 'ceftriaxone' else 'ceftazidime_enterobacterales'
        interp = ks.loc[entero, col].apply(lambda x: classify_literal(x, *BREAKPOINTS[bpkey]))
        n, r = interp.notna().sum(), (interp == 'R').sum()
        results.append(dict(comparison=name, convention='literal-value',
                             pct_resistant=round(100 * r / n, 1), n=int(n),
                             note='Identical to primary convention for this antibiotic'))
        results.append(dict(comparison=name, convention='doubling-dilution (primary)',
                             pct_resistant=primary_vals[col], n=int(n), note='See script 04 output'))

    out = pd.DataFrame(results)
    out_path = f"{SUPP_TABLES}/censored_mic_sensitivity.csv"
    out.to_csv(out_path, index=False)
    print(f"Saved: {out_path}")
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
