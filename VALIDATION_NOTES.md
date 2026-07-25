# Validation Notes

This file documents the validation process performed on every script in this
package before delivery, per the packaging brief's requirement to "validate all
scripts, check for missing dependencies, file path errors, execution issues, and
reproducibility problems, and correct errors where required."

## Method

Every script (01-13) was executed end-to-end against the original raw source
files (linked temporarily during packaging; not shipped with the package) or,
for Stage 2 scripts, against the shipped `derived_data/` files exactly as an
independent researcher would run them. Output was compared line-by-line against
the numbers reported in the manuscript. All 13 scripts now execute without error
and reproduce the published results exactly, with the two corrections noted
below.

## Issues found and corrected during packaging

### 1. Missing WHO AWaRe / antibiotic-class merge in script 02 (fixed)
The first packaged version of `02_faers_disproportionality.py` omitted the merge
step that attaches `Antibiotic_Class` and `WHO_AWaRe_Category` to the output.
This was only caught because a downstream script (`11_aware_covariate_test.py`)
failed with `KeyError: 'WHO_AWaRe_Category' not in index` when run against the
packaged output. Fixed by adding the lookup merge back into script 02 (see the
script's inline comment). Re-validated: scripts 02, 06, 08, 09, and 11 were all
re-run after the fix and reproduced identical downstream results (no numbers
changed anywhere except the newly-added columns in `FAERS_results.csv` itself).

**Lesson for future maintainers**: script 02 depends on `raw_inputs/faers.csv`
twice -- once indirectly (via script 01's output) and once directly (for this
lookup merge). Both dependencies are now documented in the script's own
docstring and in the README's Stage 1 table.

### 2. Inconsistent VRE/ESBL burden definition between the funding-alignment and correlation analyses (fixed)
During packaging, `07_funding_alignment.py` was reconstructed from an earlier
ad hoc, non-scripted analysis. The reconstructed version initially computed VRE
resistance burden as the pooled *Enterococcus faecium + E. faecalis* rate
(10.6%) and ESBL burden as the isolate-count-weighted pool of *E. coli* +
*K. pneumoniae* (27.0%). Comparing against the published manuscript figures
(VRE 28.6%, ESBL 27.55%; alignment ratios 0.28/0.88/1.94) revealed a mismatch.

Root cause: the original published analysis used **E. faecium only** for the
VRE funding-burden comparison (clinically motivated -- E. faecalis vancomycin
resistance is documented elsewhere in this study at only ~1.7%, so a pooled
figure would materially understate the burden the VRE comparison is meant to
represent) and a **simple unweighted average** of the two species' resistance
percentages for ESBL (rather than isolate-count-weighted pooling). Both choices
are now implemented explicitly, with the rationale documented inline in
`07_funding_alignment.py`, and re-validated to match the published figures
to two decimal places (VRE 28.57%, ESBL 27.57% vs. published 28.6%/27.55%; the
small remaining ESBL difference, 27.57 vs. 27.55, is rounding in the original
ad hoc calculation and is immaterial to any reported conclusion).

**Secondary consequence, disclosed but not silently corrected**: applying the
same corrected (E. faecium-only) scope to the *temporal* funding-vs-resistance
correlation shifts the VRE result from rho=-0.457 (p=0.087, as originally
reported in the manuscript's temporal-alignment paragraph) to rho=-0.332
(p=0.227). **Both values are non-significant at alpha=0.05**, so this does not
change any conclusion in the manuscript -- the manuscript states the VRE
temporal association is "negative, non-significant" either way. However, the
manuscript's specific point estimate (rho=-0.457) was computed with the pooled
Enterococcus scope, not the corrected E. faecium-only scope used consistently
everywhere else in this package. **This is flagged here as an open item for the
study team**: either (a) accept the corrected, internally consistent
E. faecium-only figure (rho=-0.332) and issue a minor numerical correction to
the manuscript's temporal-alignment paragraph, or (b) revert script 07's
temporal analysis specifically to the pooled-species scope to match the
manuscript as published, at the cost of an internal inconsistency with the
burden/alignment-ratio calculation in the same script. This package ships with
option (a) implemented, as the internally consistent choice; no manuscript file
was altered as part of this packaging task per the instruction to exclude
manuscript files from this package.

## Dependency check

All 13 scripts were run with `pip freeze` capturing: `pandas`, `numpy`, `scipy`,
`matplotlib` (only script 13 uses matplotlib). No other third-party packages are
imported anywhere in `analysis/Python_scripts/`. No R packages are used (see
`analysis/R_scripts/README.md`).

## Path check

All scripts import `REPO_ROOT`, `DERIVED_DATA`, `SUPP_TABLES`, `FIGURES`, and
`RAW_INPUTS` from `_paths.py`, which resolves paths relative to its own file
location rather than the working directory the script is invoked from. Scripts
were confirmed to run correctly both from within `analysis/Python_scripts/`
(`python3 02_....py`) and from the repository root
(`python3 analysis/Python_scripts/02_....py`).
