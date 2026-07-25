"""
07_funding_alignment.py
STAGE 1 (requires raw_inputs/funding.csv and raw_inputs/atlas.csv -- not shipped;
         see README > Data Availability)

Exploratory AMR research-investment alignment analysis:
  1. Funding-resistance burden alignment ratio (VRE/MRSA/ESBL; CDI excluded, no
     MIC benchmark available in any of the four Vivli datasets examined).
  2. Funding-priority vs. resistance-priority rank discordance.
  3. Funding intensity per resistance-burden unit (descriptive prioritisation
     metric only -- NOT an efficiency or effectiveness measure).
  4. Keyword-mapping sensitivity analysis (strict phenotype terms vs. broad
     organism/resistance terms).
  5. Temporal funding-resistance alignment (exploratory Spearman correlation of
     annual series; no causal or lagged-effect interpretation implied).

All interpretation in this script and its outputs is descriptive. Nothing here
implies that funding causes, prevents, or predicts resistance outcomes.

Output: derived_data/funding_alignment_summary.csv
        supplementary_tables/funding_keyword_sensitivity.csv
        supplementary_tables/funding_temporal_alignment.csv

Dependencies: pandas, numpy, scipy
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import require_raw, DERIVED_DATA, SUPP_TABLES

BROAD_TERMS = {
    'CDI': r'Clostrid|C\. diff|C diff',
    'VRE': r'Enterococc',
    'MRSA': r'Staphylococc|MRSA',
    'ESBL': r'Enterobacter|Klebsiella|E\. coli|Escherichia',
}
STRICT_TERMS = {
    'CDI': r'\bCDI\b|Clostridioides difficile|Clostridium difficile',
    'VRE': r'\bVRE\b|vancomycin.resistant enterococc',
    'MRSA': r'\bMRSA\b|methicillin.resistant staphylococc',
    'ESBL': r'\bESBL\b|extended.spectrum.beta.lactamase|extended spectrum betalactamase',
}
ATLAS_ORGANISM_MAP = {
    # NOTE: VRE burden uses Enterococcus faecium ONLY, not pooled with E. faecalis.
    # This matches the manuscript's published methodology and is clinically motivated:
    # E. faecalis vancomycin resistance is documented elsewhere in this study as ~1.7%
    # vs. ~28.6% for E. faecium (Results), so a pooled figure would materially understate
    # the burden the VRE funding comparison is intended to represent. An earlier draft of
    # this script pooled both species (giving 10.6%, matching the ATLAS "primary pooled"
    # figure used for the KEYSTONE/GEARS cross-dataset sensitivity check in script 04 --
    # a different, valid use of a pooled Enterococcus estimate for a different purpose) and
    # was corrected during package validation to match the published funding-alignment figures.
    'VRE': (['Enterococcus faecium'], 'Vancomycin_I_atlas_vivli_2004_2024'),
    'MRSA': (['Staphylococcus aureus'], 'Oxacillin_I_atlas_vivli_2004_2024'),
    'ESBL': (['Escherichia coli', 'Klebsiella pneumoniae'], 'Ceftriaxone_I_atlas_vivli_2004_2024'),
}


def match(fund, pattern):
    return fund['Individual Infectious Agent'].astype(str).str.contains(pattern, case=False, na=False, regex=True) | \
           fund['Categories'].astype(str).str.contains(pattern, case=False, na=False, regex=True)


def main():
    fund_path = require_raw("funding.csv")
    fund = pd.read_csv(fund_path, low_memory=False,
                        usecols=['Individual Infectious Agent', 'Categories', 'Amount USD', 'Start Year'])
    total = fund['Amount USD'].sum()
    print(f"Total funding: ${total:,.0f}, n={len(fund)} grants")

    # ---- 1-3: alignment ratio, rank discordance, funding intensity (needs ATLAS burden) ----
    atlas_path = require_raw("atlas.csv")
    atlas_overall = pd.read_csv(f"{DERIVED_DATA}/AMR_framework.csv") if False else None
    atlas = pd.read_csv(atlas_path, low_memory=False, usecols=[
        'Species_atlas_vivli_2004_2024', 'Vancomycin_I_atlas_vivli_2004_2024',
        'Oxacillin_I_atlas_vivli_2004_2024', 'Ceftriaxone_I_atlas_vivli_2004_2024'])

    burden = {}
    for phen, (species_list, col) in ATLAS_ORGANISM_MAP.items():
        if phen == 'ESBL':
            # ESBL-proxy burden uses the simple (unweighted) average of the per-species
            # resistance percentages, matching the published manuscript methodology,
            # rather than isolate-count-weighted pooling across species.
            per_species_pct = []
            for sp in species_list:
                s = atlas[atlas['Species_atlas_vivli_2004_2024'] == sp][col].dropna()
                s = s[s.isin(['Susceptible', 'Intermediate', 'Resistant'])]
                per_species_pct.append(100 * (s == 'Resistant').mean())
            burden[phen] = float(np.mean(per_species_pct))
        else:
            sub = atlas[atlas['Species_atlas_vivli_2004_2024'].isin(species_list)][col].dropna()
            sub = sub[sub.isin(['Susceptible', 'Intermediate', 'Resistant'])]
            burden[phen] = 100 * (sub == 'Resistant').mean()

    rows = []
    for phen, pat in BROAD_TERMS.items():
        mask = match(fund, pat)
        amt = fund.loc[mask, 'Amount USD'].sum()
        rows.append(dict(phenotype=phen, n_grants=int(mask.sum()), amount_usd=amt,
                          funding_pct_of_total=100 * amt / total,
                          atlas_resistance_pct=round(burden.get(phen, np.nan), 2) if phen != 'CDI' else np.nan))
    summary = pd.DataFrame(rows)

    sub3 = summary[summary.phenotype != 'CDI'].copy()
    sub3['funding_share_of_3'] = sub3['funding_pct_of_total'] / sub3['funding_pct_of_total'].sum()
    sub3['burden_share_of_3'] = sub3['atlas_resistance_pct'] / sub3['atlas_resistance_pct'].sum()
    sub3['alignment_ratio'] = sub3['funding_share_of_3'] / sub3['burden_share_of_3']
    sub3['burden_rank'] = sub3['atlas_resistance_pct'].rank(ascending=False).astype(int)
    sub3['funding_rank'] = sub3['funding_pct_of_total'].rank(ascending=False).astype(int)
    sub3['rank_mismatch'] = (sub3['burden_rank'] - sub3['funding_rank']).abs()
    sub3['funding_intensity_per_burden_unit'] = sub3['funding_pct_of_total'] / sub3['atlas_resistance_pct']

    def interp(r):
        if r < 0.7:
            return 'Potential under-investment relative to burden'
        if r > 1.3:
            return 'Relatively higher investment allocation'
        return 'Approximately proportional to burden'
    sub3['interpretation'] = sub3['alignment_ratio'].apply(interp)

    summary = summary.merge(sub3[['phenotype', 'alignment_ratio', 'burden_rank', 'funding_rank',
                                   'rank_mismatch', 'funding_intensity_per_burden_unit', 'interpretation']],
                             on='phenotype', how='left')
    out1 = f"{DERIVED_DATA}/funding_alignment_summary.csv"
    summary.to_csv(out1, index=False)
    print(f"Saved: {out1}")
    print(summary.to_string(index=False))

    # ---- 4: keyword-mapping sensitivity ----
    kw_rows = []
    for label, mapping in [('broad', BROAD_TERMS), ('strict', STRICT_TERMS)]:
        for phen, pat in mapping.items():
            mask = match(fund, pat)
            amt = fund.loc[mask, 'Amount USD'].sum()
            kw_rows.append(dict(keyword_set=label, phenotype=phen, n_grants=int(mask.sum()),
                                 amount_usd=amt, pct_of_total=100 * amt / total))
    kw = pd.DataFrame(kw_rows)
    out2 = f"{SUPP_TABLES}/funding_keyword_sensitivity.csv"
    kw.to_csv(out2, index=False)
    print(f"Saved: {out2}")

    # ---- 5: temporal alignment (exploratory, non-causal) ----
    atlas_yr = pd.read_csv(atlas_path, low_memory=False, usecols=[
        'Species_atlas_vivli_2004_2024', 'Year_atlas_vivli_2004_2024',
        'Vancomycin_I_atlas_vivli_2004_2024', 'Oxacillin_I_atlas_vivli_2004_2024',
        'Ceftriaxone_I_atlas_vivli_2004_2024'])
    temporal_rows = []
    for phen, pat in BROAD_TERMS.items():
        if phen == 'CDI':
            temporal_rows.append(dict(phenotype=phen, n_years=0, rho=np.nan, p=np.nan,
                                       note='No ATLAS resistance trend available (no MIC surveillance for C. difficile)'))
            continue
        mask = match(fund, pat)
        fyear = fund.loc[mask].groupby('Start Year')['Amount USD'].sum()
        fyear = fyear[(fyear.index >= 2004) & (fyear.index <= 2024)]

        species_list, col = ATLAS_ORGANISM_MAP[phen]
        omask = atlas_yr['Species_atlas_vivli_2004_2024'].isin(species_list)
        s = atlas_yr.loc[omask, ['Year_atlas_vivli_2004_2024', col]].dropna()
        s = s[s[col].isin(['Susceptible', 'Intermediate', 'Resistant'])]
        ryear = s.groupby('Year_atlas_vivli_2004_2024')[col].apply(lambda x: 100 * (x == 'Resistant').mean())

        common_years = sorted(set(fyear.index) & set(ryear.index))
        if len(common_years) < 5:
            temporal_rows.append(dict(phenotype=phen, n_years=len(common_years), rho=np.nan, p=np.nan,
                                       note='Insufficient overlapping years'))
            continue
        rho, p = stats.spearmanr(fyear.loc[common_years].values, ryear.loc[common_years].values)
        temporal_rows.append(dict(phenotype=phen, n_years=len(common_years), rho=round(rho, 3), p=round(p, 4),
                                   note='Annual funding ($) vs. annual %resistant, Spearman -- exploratory, non-causal'))
    out3 = f"{SUPP_TABLES}/funding_temporal_alignment.csv"
    pd.DataFrame(temporal_rows).to_csv(out3, index=False)
    print(f"Saved: {out3}")
    print(pd.DataFrame(temporal_rows).to_string(index=False))


if __name__ == "__main__":
    main()
