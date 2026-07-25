"""
03_atlas_resistance_indicators.py
STAGE 1 (requires raw_inputs/atlas.csv -- not shipped; see README > Data Availability)

Derives organism x antibiotic resistance prevalence from ATLAS's native CLSI/EUCAST
-consistent S/I/R interpretation columns (47 antibiotics), and an antibiotic-level
overall resistance-burden summary (pooled across organisms, weighted by isolate count).

Output: supplementary_tables/atlas_resistance_by_organism.csv
        derived_data/AMR_framework.csv
        (antibiotic-level overall resistance burden -- the package's primary
         microbiological summary file, shipped with the repo)

Dependencies: pandas
"""
import sys
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import require_raw, DERIVED_DATA, SUPP_TABLES

# ATLAS column-stem -> canonical antibiotic name crosswalk (must match antibiotic_map.py
# canonical names used in the FAERS exposure-parsing stage, so the two data sources can
# be joined by antibiotic name in later pipeline stages).
ATLAS_XWALK = {
    'Amikacin': 'Amikacin', 'Amoxycillin clavulanate': 'Amoxicillin-Clavulanate', 'Ampicillin': 'Ampicillin',
    'Ampicillin sulbactam': 'Ampicillin-Sulbactam', 'Azithromycin': 'Azithromycin', 'Aztreonam': 'Aztreonam',
    'Aztreonam avibactam': 'Aztreonam-Avibactam', 'Cefepime': 'Cefepime', 'Cefiderocol': 'Cefiderocol',
    'Cefixime': 'Cefixime', 'Cefoperazone sulbactam': 'Cefoperazone', 'Cefoxitin': 'Cefoxitin_screen',
    'Cefpodoxime': 'Cefpodoxime', 'Ceftaroline': 'Ceftaroline', 'Ceftazidime': 'Ceftazidime',
    'Ceftazidime avibactam': 'Ceftazidime-Avibactam', 'Ceftibuten': 'Ceftibuten',
    'Ceftolozane tazobactam': 'Ceftolozane-Tazobactam', 'Ceftriaxone': 'Ceftriaxone',
    'Ciprofloxacin': 'Ciprofloxacin', 'Clarithromycin': 'Clarithromycin', 'Clindamycin': 'Clindamycin',
    'Colistin': 'Colistin (Colistimethate)', 'Daptomycin': 'Daptomycin', 'Doripenem': 'Doripenem',
    'Ertapenem': 'Ertapenem', 'Erythromycin': 'Erythromycin', 'Gatifloxacin': 'Gatifloxacin',
    'Gentamicin': 'Gentamicin', 'Imipenem': 'Imipenem-Cilastatin', 'Levofloxacin': 'Levofloxacin',
    'Linezolid': 'Linezolid', 'Meropenem': 'Meropenem', 'Meropenem vaborbactam': 'Meropenem-Vaborbactam',
    'Metronidazole': 'Metronidazole', 'Minocycline': 'Minocycline', 'Moxifloxacin': 'Moxifloxacin',
    'Oxacillin': 'Oxacillin_screen', 'Penicillin': 'Penicillin', 'Piperacillin tazobactam': 'Piperacillin-Tazobactam',
    'Quinupristin dalfopristin': 'Quinupristin-Dalfopristin', 'Teicoplanin': 'Teicoplanin',
    'Tetracycline': 'Tetracycline', 'Tigecycline': 'Tigecycline', 'Trimethoprim sulfa': 'Sulfamethoxazole-Trimethoprim',
    'Vancomycin': 'Vancomycin',
}
SPECIES_COL = 'Species_atlas_vivli_2004_2024'


def main():
    atlas_path = require_raw("atlas.csv")
    usecols = [SPECIES_COL] + [f"{k}_atlas_vivli_2004_2024" for k in ATLAS_XWALK] + \
              [f"{k}_I_atlas_vivli_2004_2024" for k in ATLAS_XWALK]
    atlas = pd.read_csv(atlas_path, usecols=usecols, low_memory=False)
    print(f"ATLAS isolates loaded: {len(atlas):,}")

    recs = []
    for stem, canon in ATLAS_XWALK.items():
        icol = f"{stem}_I_atlas_vivli_2004_2024"
        sub = atlas[[SPECIES_COL, icol]].dropna(subset=[icol])
        sub = sub[sub[icol].isin(['Susceptible', 'Intermediate', 'Resistant'])]
        grp = sub.groupby(SPECIES_COL)[icol].agg(
            n_tested='count', n_resistant=lambda s: (s == 'Resistant').sum()
        ).reset_index()
        grp['antibiotic'] = canon
        grp = grp.rename(columns={SPECIES_COL: 'organism'})
        recs.append(grp)

    atlas_long = pd.concat(recs, ignore_index=True)
    atlas_long['pct_resistant'] = 100 * atlas_long['n_resistant'] / atlas_long['n_tested']
    by_org_path = f"{SUPP_TABLES}/atlas_resistance_by_organism.csv"
    atlas_long.to_csv(by_org_path, index=False)
    print(f"Saved: {by_org_path}  ({len(atlas_long)} organism x antibiotic rows)")

    overall = (atlas_long.groupby('antibiotic')
               .agg(n_tested_total=('n_tested', 'sum'),
                    n_resistant_total=('n_resistant', 'sum'),
                    n_organisms=('organism', 'nunique'))
               .reset_index())
    overall['pct_resistant_overall'] = 100 * overall['n_resistant_total'] / overall['n_tested_total']
    out_path = f"{DERIVED_DATA}/AMR_framework.csv"
    overall.to_csv(out_path, index=False)
    print(f"Saved: {out_path}  ({len(overall)} antibiotics, overall resistance burden)")


if __name__ == "__main__":
    main()
