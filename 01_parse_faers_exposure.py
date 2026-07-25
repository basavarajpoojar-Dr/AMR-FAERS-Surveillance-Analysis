"""
01_parse_faers_exposure.py
STAGE 1 (requires raw_inputs/faers.csv -- not shipped; see README > Data Availability)

Deduplicates the FAERS extract by case ID and reconstructs true per-case antibiotic
exposure by parsing the free-text FAERSFDA_Suspect_Product_Active_Ingredients field
against the curated antibiotic dictionary in antibiotic_map.py.

Background: the bundled Active_Ingredient/Antibiotic_Class/WHO_AWaRe_Category columns
in the raw FAERS extract were found NOT to correspond to true per-case exposure (0%
match in a random-sample audit) -- they are a static 93-row reference table joined
onto case rows independently of the case's actual suspect drug. This script performs
the corrected exposure-reconstruction described in the manuscript Methods.

Input : raw_inputs/faers.csv  (FDA FAERS extract, converted from source .xlsx)
Output: derived_data/faers_exposure_lookup.csv
        (one row per antibiotic-lookup dictionary entry -- ships with the package)
        derived_data/faers_dedup_parsed.pkl
        (full deduplicated, exposure-annotated case table -- NOT shipped, too large;
         regenerated locally when raw_inputs/faers.csv is supplied)

Dependencies: pandas, re (stdlib)
"""
import re
import sys
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import require_raw, DERIVED_DATA
from antibiotic_map import REGISTRY

SALTS = ['sodium', 'sulfate', 'hydrochloride', 'potassium', 'mesylate', 'calcium',
         'besylate', 'acetate', 'citrate', 'phosphate', 'disodium', 'tartrate',
         'hcl', 'maleate', 'tosylate', 'gluconate', 'chloride', 'dihydrate', 'anhydrous',
         'sulphate']

AND_RULES = sorted([r for r in REGISTRY if r[1] == 'AND'], key=lambda r: -len(r[2]))
OR_RULES = sorted([r for r in REGISTRY if r[1] == 'OR'], key=lambda r: -max(len(t) for t in r[2]))


def clean_entry(s):
    s = s.lower()
    s = re.sub(r'\(.*?\)', ' ', s)
    s = s.replace('\\', ' ').replace('/', ' ')
    for salt in SALTS:
        s = re.sub(rf'\b{salt}\b', ' ', s)
    s = re.sub(r'[^a-z\s\-]', ' ', s)
    s = re.sub(r'\s+', ' ', s).strip()
    return s


def match_entry(entry_norm):
    for name, _typ, toks in AND_RULES:
        if all(t in entry_norm for t in toks):
            return name
    for name, _typ, toks in OR_RULES:
        for t in toks:
            if re.search(rf'\b{re.escape(t)}\w*', entry_norm):
                return name
    return None


def get_antibiotics(suspect_str):
    if not isinstance(suspect_str, str) or not suspect_str.strip() or suspect_str.strip() == '-':
        return set()
    found = set()
    for entry in suspect_str.split(';'):
        norm = clean_entry(entry)
        if not norm:
            continue
        m = match_entry(norm)
        if m:
            found.add(m)
    return found


def main():
    faers_path = require_raw("faers.csv")
    cols = ['FAERSFDA_Case_ID', 'FAERSFDA_Suspect_Product_Active_Ingredients',
            'FAERSFDA_AMR_Reaction_Flag', 'FAERSFDA_CDI_Flag', 'FAERSFDA_VRE_Flag',
            'FAERSFDA_MRSA_Flag', 'FAERSFDA_ESBL_Flag', 'FAERSFDA_General_AMR_Signal_Flag',
            'FAERSFDA_Report_Year', 'FAERSFDA_Serious']
    df = pd.read_csv(faers_path, usecols=cols, low_memory=False)
    print(f"Raw rows: {len(df):,}")

    df = df.drop_duplicates(subset=['FAERSFDA_Case_ID'], keep='first').reset_index(drop=True)
    print(f"Deduplicated cases: {len(df):,}")

    df['antibiotics'] = df['FAERSFDA_Suspect_Product_Active_Ingredients'].apply(get_antibiotics)
    n_matched = (df['antibiotics'].apply(len) > 0).sum()
    print(f"Cases with >=1 recognised antibiotic: {n_matched:,} ({n_matched/len(df):.1%})")

    out_pkl = f"{DERIVED_DATA}/faers_dedup_parsed.pkl"
    df.to_pickle(out_pkl)
    print(f"Saved: {out_pkl}  (NOT shipped in the package -- large file; "
          f"regenerate locally by running this script against raw_inputs/faers.csv)")


if __name__ == "__main__":
    main()
