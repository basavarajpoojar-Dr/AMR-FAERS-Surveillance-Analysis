"""
04_mbrf_breakpoint_sufficiency.py
STAGE 1 (requires raw_inputs/atlas.csv, keystone.csv, gears.csv -- not shipped;
         see README > Data Availability)

Applies the locked Master Breakpoint Reference Framework (CLSI M100, 33rd ed., 2023)
to derive VRE / MRSA / ESBL-proxy resistance prevalence from ATLAS (primary source,
native S/I/R interpretation) and, as an independent cross-dataset sensitivity check,
from KEYSTONE and GEARS (raw MIC values, breakpoints applied by this script).

Open-ended MIC readings (e.g. ">2") are interpreted using the standard doubling-
dilution convention: the true value is assumed to be the next tested concentration
(2x the reported bound), not the literal reported number. A validated sensitivity
check (script 08) confirms this is methodologically necessary, not an arbitrary
convention, for antibiotics such as oxacillin where resistant isolates cluster at
the top of the tested dilution range.

Each combination is then classified against the pre-defined Data Sufficiency and
Evidence Eligibility Framework: >=100 isolates, >=10 resistant isolates, >=5 years,
>=5 countries -> Eligible - Primary Analysis; lower but non-trivial data -> Eligible
- Sensitivity Analysis. ATLAS combinations are designated Primary by study design
regardless of whether KEYSTONE/GEARS also clear the threshold (they are held at
Sensitivity tier as an independent robustness check, not pooled into the primary
estimate).

Output: supplementary_tables/mbrf_breakpoint_reference.csv
        derived_data/sensitivity_results.csv
        (KEYSTONE/GEARS cross-dataset sensitivity vs. ATLAS primary estimates --
         the package's primary sensitivity-analysis summary file, shipped with the repo)

Dependencies: pandas, numpy
"""
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import require_raw, DERIVED_DATA, SUPP_TABLES

# CLSI M100, 33rd edition (2023), ug/mL, (S<=, R>=)
BREAKPOINTS = {
    'vancomycin_enterococcus': (4, 32),
    'oxacillin_saureus': (2, 4),
    'ceftriaxone_enterobacterales': (1, 4),
    'ceftazidime_enterobacterales': (4, 16),
}

ENTEROBACTERALES_PATTERN = 'Escherichia coli|Klebsiella|Enterobacter|Proteus|Citrobacter|Serratia|Morganella'


def parse_mic_op(v):
    """Parse a raw MIC string into (numeric_value, operator)."""
    if pd.isna(v):
        return (np.nan, None)
    s = str(v).strip()
    if s in ('-', 'NULL', '', 'nan'):
        return (np.nan, None)
    if s.startswith('<='):
        try:
            return (float(s[2:]), 'le')
        except ValueError:
            return (np.nan, None)
    if s.startswith('<'):
        try:
            return (float(s[1:]), 'le')
        except ValueError:
            return (np.nan, None)
    if s.startswith('>='):
        try:
            return (float(s[2:]), 'ge')
        except ValueError:
            return (np.nan, None)
    if s.startswith('>'):
        try:
            return (float(s[1:]), 'gt_next')  # true value is the next doubling dilution
        except ValueError:
            return (np.nan, None)
    try:
        return (float(s), 'eq')
    except ValueError:
        return (np.nan, None)


def classify_mic(v, s_cut, r_cut):
    val, op = parse_mic_op(v)
    if pd.isna(val):
        return np.nan
    if op == 'gt_next':
        val = val * 2  # next standard doubling-dilution concentration (CLSI reporting convention)
    if val <= s_cut:
        return 'S'
    if val >= r_cut:
        return 'R'
    return 'I'


def geo_temporal(df, mask, year_col, country_col):
    sub = df.loc[mask]
    yrs = pd.to_numeric(sub[year_col], errors='coerce').dropna()
    return sub[country_col].nunique(), (int(yrs.min()) if len(yrs) else None, int(yrs.max()) if len(yrs) else None)


def classify_eligibility(row):
    if (row['n_isolates'] >= 100 and row['n_resistant'] >= 10 and
            (row['year_max'] - row['year_min']) >= 5 and row['n_countries'] >= 5):
        return 'Eligible - Primary Analysis'
    elif row['n_isolates'] >= 30 and row['n_resistant'] >= 5:
        return 'Eligible - Sensitivity Analysis'
    else:
        return 'Excluded - insufficient data'


def main():
    rows = []

    # ---- ATLAS (primary source; native S/I/R interpretation) ----
    atlas_path = require_raw("atlas.csv")
    atlas = pd.read_csv(atlas_path, low_memory=False, usecols=[
        'Species_atlas_vivli_2004_2024', 'Country_atlas_vivli_2004_2024', 'Year_atlas_vivli_2004_2024',
        'Vancomycin_I_atlas_vivli_2004_2024', 'Oxacillin_I_atlas_vivli_2004_2024',
        'Ceftriaxone_I_atlas_vivli_2004_2024', 'Ceftazidime_I_atlas_vivli_2004_2024'])

    for species in ['Enterococcus faecium', 'Enterococcus faecalis']:
        m = atlas['Species_atlas_vivli_2004_2024'] == species
        n_c, (y0, y1) = geo_temporal(atlas, m, 'Year_atlas_vivli_2004_2024', 'Country_atlas_vivli_2004_2024')
        interp = atlas.loc[m, 'Vancomycin_I_atlas_vivli_2004_2024']
        n, n_r = interp.notna().sum(), (interp == 'Resistant').sum()
        rows.append(dict(dataset='ATLAS', organism_group=species, antibiotic='Vancomycin', phenotype='VRE',
                          n_isolates=int(n), n_resistant=int(n_r),
                          pct_resistant=round(100 * n_r / n, 2) if n else None,
                          n_countries=n_c, year_min=y0, year_max=y1))

    m = atlas['Species_atlas_vivli_2004_2024'] == 'Staphylococcus aureus'
    n_c, (y0, y1) = geo_temporal(atlas, m, 'Year_atlas_vivli_2004_2024', 'Country_atlas_vivli_2004_2024')
    interp = atlas.loc[m, 'Oxacillin_I_atlas_vivli_2004_2024']
    n, n_r = interp.notna().sum(), (interp == 'Resistant').sum()
    rows.append(dict(dataset='ATLAS', organism_group='Staphylococcus aureus', antibiotic='Oxacillin', phenotype='MRSA',
                      n_isolates=int(n), n_resistant=int(n_r), pct_resistant=round(100 * n_r / n, 2) if n else None,
                      n_countries=n_c, year_min=y0, year_max=y1))

    for species in ['Escherichia coli', 'Klebsiella pneumoniae', 'Klebsiella oxytoca', 'Enterobacter cloacae', 'Proteus mirabilis']:
        m = atlas['Species_atlas_vivli_2004_2024'] == species
        n_c, (y0, y1) = geo_temporal(atlas, m, 'Year_atlas_vivli_2004_2024', 'Country_atlas_vivli_2004_2024')
        for drug, col in [('Ceftriaxone', 'Ceftriaxone_I_atlas_vivli_2004_2024'), ('Ceftazidime', 'Ceftazidime_I_atlas_vivli_2004_2024')]:
            interp = atlas.loc[m, col]
            n, n_r = interp.notna().sum(), (interp == 'Resistant').sum()
            if n == 0:
                continue
            rows.append(dict(dataset='ATLAS', organism_group=species, antibiotic=drug, phenotype='ESBL_proxy',
                              n_isolates=int(n), n_resistant=int(n_r), pct_resistant=round(100 * n_r / n, 2),
                              n_countries=n_c, year_min=y0, year_max=y1))
    print(f"ATLAS phenotype rows: {len(rows)}")

    # ---- KEYSTONE (sensitivity; CLSI breakpoints applied to raw MIC) ----
    ks_path = require_raw("keystone.csv")
    ks = pd.read_csv(ks_path, low_memory=False, usecols=[
        'Organism_Omadacycline_2015 to 2025', 'Country_Omadacycline_2015 to 2025', 'Study Year_Omadacycline_2015 to 2025',
        'Vancomycin_Omadacycline_2015 to 2025', 'Oxacillin_Omadacycline_2015 to 2025',
        'Ceftriaxone_Omadacycline_2015 to 2025', 'Ceftazidime_Omadacycline_2015 to 2025'])
    # NOTE: renamed via an explicit dict, not positional assignment -- pandas read_csv
    # with usecols returns columns in FILE order, not the order requested, which caused
    # a silent drug-column mismatch bug in an earlier version of this analysis.
    ks = ks.rename(columns={
        'Organism_Omadacycline_2015 to 2025': 'organism', 'Country_Omadacycline_2015 to 2025': 'country',
        'Study Year_Omadacycline_2015 to 2025': 'year', 'Vancomycin_Omadacycline_2015 to 2025': 'vancomycin',
        'Oxacillin_Omadacycline_2015 to 2025': 'oxacillin', 'Ceftriaxone_Omadacycline_2015 to 2025': 'ceftriaxone',
        'Ceftazidime_Omadacycline_2015 to 2025': 'ceftazidime'})

    for species_pat, org_label, drugcol, drugname, phen, bpkey in [
        ('Enterococcus', 'Enterococcus spp.', 'vancomycin', 'Vancomycin', 'VRE', 'vancomycin_enterococcus'),
        ('Staphylococcus aureus', 'Staphylococcus aureus', 'oxacillin', 'Oxacillin', 'MRSA', 'oxacillin_saureus'),
    ]:
        m = ks['organism'].str.contains(species_pat, na=False)
        n_c, (y0, y1) = geo_temporal(ks, m, 'year', 'country')
        interp = ks.loc[m, drugcol].apply(lambda x: classify_mic(x, *BREAKPOINTS[bpkey]))
        n, n_r = interp.notna().sum(), (interp == 'R').sum()
        rows.append(dict(dataset='KEYSTONE', organism_group=org_label, antibiotic=drugname, phenotype=phen,
                          n_isolates=int(n), n_resistant=int(n_r), pct_resistant=round(100 * n_r / n, 2) if n else None,
                          n_countries=n_c, year_min=y0, year_max=y1))

    m = ks['organism'].str.contains(ENTEROBACTERALES_PATTERN, na=False, regex=True)
    n_c, (y0, y1) = geo_temporal(ks, m, 'year', 'country')
    for drugcol, drugname in [('ceftriaxone', 'Ceftriaxone'), ('ceftazidime', 'Ceftazidime')]:
        bpkey = 'ceftriaxone_enterobacterales' if drugname == 'Ceftriaxone' else 'ceftazidime_enterobacterales'
        interp = ks.loc[m, drugcol].apply(lambda x: classify_mic(x, *BREAKPOINTS[bpkey]))
        n, n_r = interp.notna().sum(), (interp == 'R').sum()
        rows.append(dict(dataset='KEYSTONE', organism_group='Enterobacterales', antibiotic=drugname, phenotype='ESBL_proxy',
                          n_isolates=int(n), n_resistant=int(n_r), pct_resistant=round(100 * n_r / n, 2) if n else None,
                          n_countries=n_c, year_min=y0, year_max=y1))

    # ---- GEARS (sensitivity; ESBL-proxy via ceftazidime only) ----
    gr_path = require_raw("gears.csv")
    gr = pd.read_csv(gr_path, low_memory=False, usecols=[
        'Organism_Venatorx surveillance data', 'Family_Venatorx surveillance data',
        'Country_Venatorx surveillance data', 'Year_Venatorx surveillance data', 'CAZ_MIC_Venatorx surveillance data'])
    gr = gr.rename(columns={
        'Organism_Venatorx surveillance data': 'organism', 'Family_Venatorx surveillance data': 'family',
        'Country_Venatorx surveillance data': 'country', 'Year_Venatorx surveillance data': 'year',
        'CAZ_MIC_Venatorx surveillance data': 'caz'})
    m = gr['family'].str.contains('Enterobacteriaceae', na=False)
    n_c, (y0, y1) = geo_temporal(gr, m, 'year', 'country')
    interp = gr.loc[m, 'caz'].apply(lambda x: classify_mic(x, *BREAKPOINTS['ceftazidime_enterobacterales']))
    n, n_r = interp.notna().sum(), (interp == 'R').sum()
    rows.append(dict(dataset='GEARS', organism_group='Enterobacteriaceae', antibiotic='Ceftazidime', phenotype='ESBL_proxy',
                      n_isolates=int(n), n_resistant=int(n_r), pct_resistant=round(100 * n_r / n, 2) if n else None,
                      n_countries=n_c, year_min=y0, year_max=y1))

    # ---- SIDERO-WT: evaluated and excluded at the framework stage (documented, not computed) ----
    # SIDERO-WT's antibiotic panel does not include vancomycin, oxacillin, or a plain
    # (non-combination) third-generation cephalosporin, so it cannot support any of the
    # three MIC-validatable phenotypes used here. See supplementary_tables/
    # mbrf_breakpoint_reference.csv for the documented exclusion rationale.

    suff = pd.DataFrame(rows)
    suff['eligibility'] = suff.apply(classify_eligibility, axis=1)
    suff.loc[suff.dataset != 'ATLAS', 'eligibility'] = 'Eligible - Sensitivity Analysis'

    ref_path = f"{SUPP_TABLES}/mbrf_breakpoint_reference.csv"
    suff.to_csv(ref_path, index=False)
    print(f"Saved: {ref_path}")

    # Primary (ATLAS) vs sensitivity (KEYSTONE/GEARS) concordance summary
    primary = suff[suff.eligibility == 'Eligible - Primary Analysis']
    sensitivity = suff[suff.eligibility == 'Eligible - Sensitivity Analysis']
    concordance_rows = []
    for phen in ['VRE', 'MRSA', 'ESBL_proxy']:
        p = primary[primary.phenotype == phen]
        pooled_primary = 100 * p['n_resistant'].sum() / p['n_isolates'].sum() if len(p) else None
        for _, srow in sensitivity[sensitivity.phenotype == phen].iterrows():
            concordance_rows.append(dict(
                phenotype=phen, atlas_primary_pct=round(pooled_primary, 1) if pooled_primary else None,
                sensitivity_dataset=srow['dataset'], sensitivity_organism=srow['organism_group'],
                sensitivity_antibiotic=srow['antibiotic'], sensitivity_pct=srow['pct_resistant'],
                sensitivity_n_isolates=srow['n_isolates']))
    sens_out = pd.DataFrame(concordance_rows)
    sens_path = f"{DERIVED_DATA}/sensitivity_results.csv"
    sens_out.to_csv(sens_path, index=False)
    print(f"Saved: {sens_path}")
    print(sens_out.to_string(index=False))


if __name__ == "__main__":
    main()
