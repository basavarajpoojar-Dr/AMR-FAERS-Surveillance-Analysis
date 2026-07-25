"""
10_evidence_tier_ci_power.py
STAGE 2 -- fully reproducible from shipped package data only
(requires supplementary_tables/evidence_classification.csv, produced by script 09)

Computes Wilson score 95% confidence intervals for the evidence-tier proportions,
and the minimum detectable |Spearman rho| at the study's actual sample size
(n=37) for a two-tailed test at alpha=0.05 and 80% power, using the standard
Fisher-z approximation for Spearman correlation power.

Output: supplementary_tables/evidence_tier_wilson_ci.csv
        supplementary_tables/power_precision.csv

Dependencies: pandas, numpy, scipy
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import SUPP_TABLES


def wilson_ci(c, n, z=1.96):
    p = c / n
    denom = 1 + z ** 2 / n
    centre = p + z ** 2 / (2 * n)
    adj = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2))
    return (centre - adj) / denom, (centre + adj) / denom


def min_detectable_rho(n, alpha=0.05, power=0.80):
    za = stats.norm.ppf(1 - alpha / 2)
    zb = stats.norm.ppf(power)
    z = (za + zb) / np.sqrt(n - 3)
    return np.tanh(z)


def main():
    ev = pd.read_csv(f"{SUPP_TABLES}/evidence_classification.csv")
    n = len(ev)
    counts = ev['evidence_classification'].value_counts()
    rows = []
    for tier, c in counts.items():
        lo, hi = wilson_ci(c, n)
        rows.append(dict(tier=tier, count=int(c), pct=round(100 * c / n, 1),
                          ci_lo=round(100 * lo, 1), ci_hi=round(100 * hi, 1)))
        print(f"{tier}: {c}/{n} = {100*c/n:.1f}% (95% Wilson CI {100*lo:.1f}-{100*hi:.1f}%)")
    pd.DataFrame(rows).to_csv(f"{SUPP_TABLES}/evidence_tier_wilson_ci.csv", index=False)

    mdr = min_detectable_rho(n)
    print(f"\nMinimum detectable |rho| at n={n}, alpha=0.05, power=0.80: {mdr:.3f}")
    pd.DataFrame([dict(n=n, alpha=0.05, power=0.80, min_detectable_abs_rho=round(mdr, 3),
                        prespecified_threshold=0.5,
                        note='Prespecified threshold exceeds minimum detectable effect -- '
                             'study was adequately powered for its own primary criterion')]
                 ).to_csv(f"{SUPP_TABLES}/power_precision.csv", index=False)


if __name__ == "__main__":
    main()
