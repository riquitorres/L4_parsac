"""M1 (Karenia) monthly budget at 10 m from the v5 diagnostic run (results/v5_test/m1_budget_monthly.csv, 2012-2014)
against the L4 observations. -> results/v5_test/m1_budget.png"""
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]; O = ROOT / 'results/v5_test'
INK, MUTED, BLUE, ORANGE, GREEN, GRAY, RED = '#2b2b2b', '#6b6b6b', '#257de0', '#f47230', '#2a9d5c', '#9c9c9c', '#c8443a'
def rd(f):
    r = [l.split() for l in open(ROOT / 'setups/L4' / f) if l.strip() and not l.startswith('#')]
    return pd.Series([float(a[2]) for a in r], index=pd.to_datetime([a[0] + ' ' + a[1] for a in r]))['2002':'2019']
M = pd.read_csv(O / 'm1_budget_monthly.csv', index_col=0); mo = M.index.values
ob = rd('obs_m1.dat'); po = rd('obs_po4.dat')
def style(ax, t):
    ax.set_title(t, loc='left', fontsize=10, color=INK); ax.tick_params(labelsize=8, colors=MUTED)
    ax.set_xticks(range(1, 13)); ax.set_xticklabels('JFMAMJJASOND')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color('#c8c8c8')
fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
ax = axs[0]
ax.plot(mo, M.C, color=BLUE, lw=2, marker='o', ms=4, label='v5 M1 (10 m, 2012-14)')
ax.plot(mo, ob.groupby(ob.index.month).mean(), color=ORANGE, lw=2, marker='o', ms=4, label='obs mean (2002-19)')
ax.plot(mo, ob.groupby(ob.index.month).quantile(0.75).clip(lower=1e-3), color=ORANGE, lw=1, ls='--', label='obs 75th percentile')
ax.set_yscale('log'); ax.set_ylim(1e-3, 30); ax.set_ylabel('mg C m⁻³', color=MUTED, fontsize=9); style(ax, 'Karenia (M1) biomass')
ax.legend(fontsize=7.5, frameon=False, loc='upper left')
ax = axs[1]
ax.plot(mo, M.phot, color=GREEN, lw=2, label='photosynthesis (gross)')
ax.plot(mo, M.graz_Z2 + M.graz_Z4, color=RED, lw=2, label='grazing (Z2 + Z4)')
ax.plot(mo, M.graz_Z4, color=RED, lw=1, ls=':', label='  of which Z4')
ax.plot(mo, M.M1_Dth, color=GRAY, lw=1.6, label='mortality')
ax.plot(mo, M.net, color=INK, lw=2, marker='o', ms=3.5, label='net change of biomass')
ax.axhline(0, color='#d0d0d0', lw=0.8); ax.set_ylabel('d⁻¹', color=MUTED, fontsize=9); style(ax, 'Rates per unit M1 carbon')
ax.legend(fontsize=7.5, frameon=False, loc='upper left')
ax = axs[2]
ax.plot(mo, M.M1_UmT / 0.37, color=BLUE, lw=2, label='temperature factor (UmT/Um)')
ax.plot(mo, M.M1_PCu, color=GREEN, lw=2, label='P status (PCu)')
ax.plot(mo, M.M1_Sreg, color=GRAY, lw=2, label='salinity factor (Sreg)')
ax2 = ax.twinx(); ax2.plot(mo, M.N1_p, color=ORANGE, lw=1.6, ls='--', label='PO₄ model'); ax2.plot(mo, po.groupby(po.index.month).median(), color=ORANGE, lw=1.6, label='PO₄ obs')
ax2.set_ylabel('PO₄ (µM)', color=ORANGE, fontsize=9); ax2.tick_params(labelsize=8, colors=ORANGE); ax2.spines['top'].set_visible(False)
ax.set_ylim(0, 1.05); style(ax, 'Limiting factors (0-1) and phosphate')
h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels(); ax.legend(h1 + h2, l1 + l2, fontsize=7.5, frameon=False, loc='lower center')
fig.tight_layout(); fig.savefig(O / 'm1_budget.png', dpi=120)
