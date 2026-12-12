"""Figure: Z2 growth vs prey (v4 and fitted) against the literature points, and in L4 monthly prey/temperature.
-> results/virtual_lab/z2/z2_lab.png"""
import json
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = Path(__file__).parent; OUT = H.parents[2] / 'results/virtual_lab/z2'; OUT.mkdir(parents=True, exist_ok=True)
INK, MUTED, BLUE, ORANGE, GRAY, GREEN = '#2b2b2b', '#6b6b6b', '#257de0', '#f47230', '#9c9c9c', '#2a9d5c'
c = pd.read_csv(H / 'z2_curves.csv'); j = json.load(open(H / 'fit_z2.json')); pts = pd.DataFrame(j['points'])
m = pd.read_csv(H / 'l4_monthly_growth.csv', header=[0, 1], index_col=0)
def style(ax, xl, t):
    ax.set_xlabel(xl, color=MUTED, fontsize=9); ax.set_title(t, loc='left', fontsize=10, color=INK)
    ax.axhline(0, color='#d0d0d0', lw=0.8, zorder=0); ax.tick_params(labelsize=8, colors=MUTED)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color('#c8c8c8')
fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
mk = {'Protoperidinium depressum': 'o', 'Protoperidinium excentricum': 's', 'Protoperidinium conicum': '^',
      'Gyrodinium spirale': 'o', 'Gyrodinium dominans': 's'}
for ax, prey, T, gen, title in ((axs[0], 'diatom', 12., 'Protoperidinium', 'Protoperidinium on diatoms, 12 °C'),
                                (axs[1], 'dino', 20., 'Gyrodinium', 'Gyrodinium on dinoflagellates, 20 °C')):
    for st, col, lab in (('v4', GRAY, 'v4 Z2'), ('fit', BLUE, 'fitted Z2')):
        d = c[(c.set == st) & (c.prey == prey) & (c['T'] == T)]; ax.plot(d.prey_C, d.mu, color=col, lw=2, label=lab)
    for sp, g in pts[pts.genus == gen].groupby('species'):
        ax.plot(g.prey_C, g.mu, mk[sp], color=ORANGE, ms=6, mec='white', mew=1.2, ls='none', label=sp,
                alpha=0.55 if sp.endswith('conicum') else 1)
    ax.set_xscale('log'); ax.set_ylim(-0.3, 1.25); style(ax, 'prey (mg C m⁻³)', title)
    ax.legend(fontsize=7.5, frameon=False, loc='upper left')
axs[0].set_ylabel('growth rate (d⁻¹)', color=MUTED, fontsize=9)
ax = axs[2]; mo = m.index.values
for (st, f), col, ls, lab in ((('fit', '1'), BLUE, '-', 'fitted, median prey'), (('fit', '3'), BLUE, '--', 'fitted, 3× median prey'),
                              (('v4', '1'), GRAY, '-', 'v4, median prey'), (('v4', '3'), GRAY, '--', 'v4, 3× median prey')):
    ax.plot(mo, m[(st, f)], color=col, ls=ls, lw=1.8, marker='o', ms=3.5, label=lab)
ax.set_xticks(range(1, 13)); ax.set_xticklabels('JFMAMJJASOND'); ax.set_ylim(-0.3, 0.25)
style(ax, 'month', 'L4: monthly median diatoms + phototrophic dinos, 10 m T')
ax.legend(fontsize=7.5, frameon=False, loc='lower left')
b = j['best']
fig.suptitle(f"Z2 heterotrophic dinoflagellates in the grazing chamber. Fit: Um {b['Um']:.2f}, CRi diatoms {b['CRi_p1']:.4f}, "
             f"CRi dinos {b['CRi_p2']:.4f}, DthCCu {b['DthCCu']:.3f}  (v4: {j['v4']['Um']:.2f}, {j['v4']['CRi_p1']:.5f}, "
             f"{j['v4']['CRi_p2']:.5f}, {j['v4']['DthCCu']:.2f})", fontsize=9.5, color=INK, x=0.01, ha='left')
fig.tight_layout(); fig.savefig(OUT / 'z2_lab.png', dpi=120)
