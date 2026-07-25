"""
_paths.py
Shared path configuration for the AMR_FAERS_Integration_Framework reproducibility
package. All analysis scripts import from this module rather than hardcoding
absolute paths, so the package runs unmodified regardless of where it is cloned.

Directory layout assumed (relative to the repository root):
    AMR_FAERS_Integration_Framework/
        derived_data/            <- shipped analysis outputs (this repo)
        supplementary_tables/    <- shipped supplementary CSVs (this repo)
        figures/                 <- generated figures (this repo)
        raw_inputs/              <- NOT shipped; user-supplied (see README)
        analysis/Python_scripts/ <- this file lives here

Raw source files (FAERS extract, Vivli ATLAS/KEYSTONE/GEARS/SIDERO-WT, Global
AMR R&D Hub funding export) are NOT included in this package (see README,
"Data Availability"). Scripts in the "Stage 1" section of the pipeline expect
those files under raw_inputs/ using the filenames documented in the data
dictionary. Scripts in "Stage 2" operate only on the shipped derived_data/ and
supplementary_tables/ files and are fully reproducible without raw data access.
"""
import os

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

DERIVED_DATA = os.path.join(REPO_ROOT, "derived_data")
SUPP_TABLES = os.path.join(REPO_ROOT, "supplementary_tables")
FIGURES = os.path.join(REPO_ROOT, "figures")
RAW_INPUTS = os.path.join(REPO_ROOT, "raw_inputs")  # user-supplied, not shipped

for _d in (DERIVED_DATA, SUPP_TABLES, FIGURES):
    os.makedirs(_d, exist_ok=True)


def require_raw(filename):
    """Raise a clear, actionable error if a required raw input is absent,
    rather than failing with an opaque FileNotFoundError deep in pandas."""
    path = os.path.join(RAW_INPUTS, filename)
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"Required raw input '{filename}' not found at {path}.\n"
            f"This file is not distributed with the reproducibility package "
            f"(see README > Data Availability). Obtain it from the original "
            f"source (FDA FAERS / Vivli AMR Register / Global AMR R&D Hub) "
            f"and place it under raw_inputs/ before re-running Stage 1 scripts."
        )
    return path
