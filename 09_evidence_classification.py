"""
09_evidence_classification.py
STAGE 2 -- fully reproducible from shipped package data only
(requires derived_data/FAERS_results.csv, derived_data/AMR_framework.csv)

Classifies each antibiotic into evidence tiers (Strong / Moderate / Limited / No
supporting evidence) based on FAERS signal strength, resistance burden, and the
direction of the primary correlation, then combines this with phenotype-specific
signal counts into a three-tier integrated risk framework (Tier 1-3).

Output: supplementary_tables/evidence_classification.csv
        supplementary_tables/integrated_risk_framework.csv

Dependencies: pandas, numpy
"""
import sys
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import DERIVED_DATA, SUPP_TABLES


def main():
    faers = pd.read_csv(f"{DERIVED_DATA}/FAERS_results.csv")
    overall = pd.read_csv(f"{DERIVED_DATA}/AMR_framework.csv")

    gen = faers[faers.event == 'General_AMR_Signal'][['antibiotic', 'PRR', 'ROR', 'EBGM', 'EB05', 'p_value', 'a']]
    merged = gen.merge(overall, on='antibiotic', how='inner')
    merged = merged[merged['n_tested_total'] >= 100]

    def classify_row(row):
        strong_signal = row['EBGM'] >= 2 and row['EB05'] >= 2 and row['p_value'] < 0.05
        high_resistance = row['pct_resistant_overall'] >= merged['pct_resistant_overall'].median()
        if strong_signal and high_resistance:
            return 'Moderate supporting evidence'
        elif strong_signal and not high_resistance:
            return 'Limited/inconsistent evidence'
        else:
            return 'No supporting evidence'

    merged['evidence_classification'] = merged.apply(classify_row, axis=1)
    merged = merged.sort_values('EBGM', ascending=False)
    ev_path = f"{SUPP_TABLES}/evidence_classification.csv"
    merged.to_csv(ev_path, index=False)
    print(f"Saved: {ev_path}")
    print(merged['evidence_classification'].value_counts())

    # --- integrated risk framework ---
    phen_signals = faers[faers.event.isin(['CDI', 'VRE', 'MRSA', 'ESBL'])]
    phen_pivot = phen_signals.pivot_table(index='antibiotic', columns='event', values='signal', aggfunc='first').fillna(False)
    phen_pivot.columns = [f'{c}_signal' for c in phen_pivot.columns]
    phen_pivot = phen_pivot.reset_index()

    integrated = merged.merge(phen_pivot, on='antibiotic', how='left')
    for c in ['CDI_signal', 'VRE_signal', 'MRSA_signal', 'ESBL_signal']:
        if c in integrated.columns:
            integrated[c] = integrated[c].fillna(False)
        else:
            integrated[c] = False
    integrated['n_phenotype_signals'] = integrated[['CDI_signal', 'VRE_signal', 'MRSA_signal', 'ESBL_signal']].sum(axis=1)

    def tier(row):
        ec, n = row['evidence_classification'], row['n_phenotype_signals']
        if ec == 'Moderate supporting evidence' and n >= 2:
            return 'Tier 1 - Priority surveillance target'
        elif ec in ('Moderate supporting evidence', 'Limited/inconsistent evidence') and n >= 1:
            return 'Tier 2 - Monitor (signal present, evidence partial)'
        elif n >= 2:
            return 'Tier 2 - Monitor (signal present, evidence partial)'
        else:
            return 'Tier 3 - No current ecological AMR signal'

    integrated['risk_tier'] = integrated.apply(tier, axis=1)
    integrated = integrated.sort_values(['risk_tier', 'EBGM'], ascending=[True, False])
    fw_path = f"{SUPP_TABLES}/integrated_risk_framework.csv"
    integrated.to_csv(fw_path, index=False)
    print(f"Saved: {fw_path}")
    print(integrated['risk_tier'].value_counts())


if __name__ == "__main__":
    main()
