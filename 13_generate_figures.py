"""
13_generate_figures.py
STAGE 2 -- fully reproducible from shipped package data only
(requires derived_data/FAERS_results.csv, derived_data/AMR_framework.csv,
 derived_data/funding_alignment_summary.csv)

Regenerates the four manuscript figures from shipped derived data:
  Figure 1: Top 15 antibiotics by FAERS general-AMR-signal EBGM
  Figure 2: FAERS EBGM vs. ATLAS resistance prevalence scatter (primary result)
  Figure 4: Funding share vs. resistance burden share (VRE/MRSA/ESBL)
  Figure 5: Investment alignment ratio with burden/funding rank annotations

Output: figures/fig1_top_ebgm.png
        figures/fig2_scatter_validation.png
        figures/fig4_funding_burden_share.png
        figures/fig5_rank_mismatch.png

Dependencies: pandas, numpy, matplotlib
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from _paths import DERIVED_DATA, FIGURES

plt.rcParams['font.family'] = 'DejaVu Sans'


def fig1():
    faers = pd.read_csv(f"{DERIVED_DATA}/FAERS_results.csv")
    top = faers[faers.event == 'General_AMR_Signal'].sort_values('EBGM', ascending=False).head(15)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.barh(top['antibiotic'][::-1], top['EBGM'][::-1], color='#4C72B0')
    ax.axvline(2, color='red', linestyle='--', linewidth=1, label='EBGM=2 signal threshold')
    ax.set_xlabel('EBGM (Empirical Bayes Geometric Mean)')
    ax.set_title('Top 15 Antibiotics by FAERS General AMR-Event Disproportionality')
    ax.legend()
    plt.tight_layout()
    plt.savefig(f"{FIGURES}/fig1_top_ebgm.png", dpi=150)
    plt.close()


def fig2():
    faers = pd.read_csv(f"{DERIVED_DATA}/FAERS_results.csv")
    overall = pd.read_csv(f"{DERIVED_DATA}/AMR_framework.csv")
    gen = faers[faers.event == 'General_AMR_Signal']
    m = gen.merge(overall, on='antibiotic', how='inner')
    m = m[m['n_tested_total'] >= 100]
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(m['pct_resistant_overall'], m['EBGM'], color='#55A868', alpha=0.8)
    for _, r in m.iterrows():
        if r['EBGM'] > 2.5 or r['pct_resistant_overall'] > 40:
            ax.annotate(r['antibiotic'], (r['pct_resistant_overall'], r['EBGM']), fontsize=7, alpha=0.8)
    z = np.polyfit(m['pct_resistant_overall'], m['EBGM'], 1)
    xs = np.linspace(m['pct_resistant_overall'].min(), m['pct_resistant_overall'].max(), 50)
    ax.plot(xs, np.polyval(z, xs), color='red', linestyle='--', linewidth=1, label='Linear fit')
    ax.set_xlabel('ATLAS overall resistance prevalence (%)')
    ax.set_ylabel('FAERS General AMR-signal EBGM')
    ax.set_title('FAERS Disproportionality vs Microbiological Resistance Burden')
    ax.legend()
    plt.tight_layout()
    plt.savefig(f"{FIGURES}/fig2_scatter_validation.png", dpi=150)
    plt.close()


def fig4_fig5():
    fund = pd.read_csv(f"{DERIVED_DATA}/funding_alignment_summary.csv")
    sub = fund[fund.phenotype != 'CDI'].copy()
    sub['funding_share_of_3'] = sub['funding_pct_of_total'] / sub['funding_pct_of_total'].sum()
    sub['burden_share_of_3'] = sub['atlas_resistance_pct'] / sub['atlas_resistance_pct'].sum()

    fig, ax = plt.subplots(figsize=(7, 5))
    x = np.arange(len(sub))
    w = 0.35
    ax.bar(x - w / 2, sub['funding_share_of_3'] * 100, width=w, label='Funding share (%)', color='#4C72B0')
    ax.bar(x + w / 2, sub['burden_share_of_3'] * 100, width=w, label='Resistance burden share (%)', color='#C44E52')
    ax.set_xticks(x)
    ax.set_xticklabels(sub['phenotype'])
    ax.set_ylabel('Share (%)')
    ax.set_title('AMR R&D Funding Share vs. Measured Resistance Burden Share')
    ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(f"{FIGURES}/fig4_funding_burden_share.png", dpi=150)
    plt.close()

    fig, ax = plt.subplots(figsize=(7, 5))
    colors = ['#C44E52' if r < 0.7 else ('#55A868' if r > 1.3 else '#DD8452') for r in sub['alignment_ratio']]
    ax.bar(sub['phenotype'], sub['alignment_ratio'], color=colors)
    ax.axhline(1.0, color='black', linestyle='--', linewidth=1, label='Proportional to burden (ratio = 1.0)')
    for i, (r, bm, fm) in enumerate(zip(sub['alignment_ratio'], sub['burden_rank'], sub['funding_rank'])):
        ax.text(i, r + 0.05, f'burden rank {int(bm)}\nfunding rank {int(fm)}', ha='center', fontsize=8)
    ax.set_ylabel('Burden-adjusted investment alignment ratio')
    ax.set_title('Investment Alignment Ratio by AMR Phenotype (exploratory)')
    ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(f"{FIGURES}/fig5_rank_mismatch.png", dpi=150)
    plt.close()


if __name__ == "__main__":
    fig1()
    fig2()
    fig4_fig5()
    print(f"Figures written to {FIGURES}/")
