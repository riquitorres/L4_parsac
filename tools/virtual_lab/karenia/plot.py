"""Figures for the Karenia M1 group: lab curves vs the literature constraints, and the L4 bloom windows.
-> results/virtual_lab/karenia/lab_curves.png, bloom_windows.png"""
import json
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]; H = Path(__file__).parent; OUT = ROOT / 'results/virtual_lab/karenia'
INK, MUTED, BLUE, ORANGE, GREEN, GRAY = '#2b2b2b', '#6b6b6b', '#257de0', '#f47230', '#2a9d5c', '#9c9c9c'
c = pd.read_csv(H / 'curves.csv'); lab = json.load(open(H / 'fit_lab.json'))
mumax = c[(c.series == 'T') & (c.x == 25)].mu.iloc[0]
fig, axs = plt.subplots(2, 3, figsize=(12, 6.6))
def style(ax, xl, title):
    ax.set_xlabel(xl, color=MUTED, fontsize=9); ax.set_title(title, loc='left', fontsize=10, color=INK)
    ax.axhline(0, color='#d0d0d0', lw=0.8, zorder=0); ax.tick_params(labelsize=8, colors=MUTED)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color('#c8c8c8')
def pts(ax, xs, ys, sd=None):
    ax.errorbar(xs, ys, yerr=sd, fmt='o', color=ORANGE, ms=6, mec='white', mew=1.5, elinewidth=1.2, capsize=0,
                label='literature constraint', zorder=3)
ser = lambda k: c[c.series == k]
ax = axs[0, 0]; d = ser('T'); ax.plot(d.x, d.mu, color=BLUE, lw=2, label='M1 (fitted)')
pts(ax, [5, 10, 25, 30], [0, .10, .73, .35], [.1, .08, .03, .15]); ax.set_ylim(-0.4, 0.9)
style(ax, 'temperature (°C)', 'Temperature (25 psu, 200 µmol, replete)'); ax.set_ylabel('growth rate (d⁻¹)', color=MUTED, fontsize=9)
ax.legend(fontsize=8, frameon=False, loc='upper left')
ax = axs[0, 1]; d = ser('I_umol'); ax.plot(d.x, d.mu, color=BLUE, lw=2); ax.set_xscale('log')
pts(ax, [10, 110, 400], [0, .9 * .73, .73], [.05, .05, .05]); style(ax, 'irradiance in the light period (µmol photons m⁻² s⁻¹, 12:12)', 'Light (25 °C)')
ax = axs[0, 2]; d = ser('S'); ax.plot(d.x, d.mu, color=BLUE, lw=2); ax.axvspan(15, 30, color=ORANGE, alpha=0.10, lw=0)
ax.axvline(35.2, color=GRAY, ls='--', lw=1); ax.text(35.4, 0.05, 'L4', color=MUTED, fontsize=8)
style(ax, 'salinity', 'Salinity (25 °C); shaded: culture growth range')
ax = axs[1, 0]; d = ser('NO3_uM'); ax.plot(d.x, d.mu / mumax, color=BLUE, lw=2, label='M1')
x = np.logspace(-1.4, 1.3, 50); ax.plot(x, x / (0.68 + x), color=ORANGE, lw=1.4, ls='--', label='Monod, Ks 0.68 µM')
ax.set_xscale('log'); style(ax, 'NO₃ (µM, no NH₄)', 'Nitrate (relative growth)'); ax.set_ylabel('µ / µmax', color=MUTED, fontsize=9)
ax.legend(fontsize=8, frameon=False, loc='upper left')
ax = axs[1, 1]; d = ser('PO4_uM'); ax.plot(d.x, d.mu / mumax, color=BLUE, lw=2)
x = np.logspace(-2, 0, 50); ax.plot(x, x / (0.145 + x), color=ORANGE, lw=1.4, ls='--'); ax.set_xscale('log')
ax.axvspan(0.04, 0.09, color=GRAY, alpha=0.15, lw=0); ax.text(0.042, 0.9, 'L4 summer', color=MUTED, fontsize=8)
style(ax, 'PO₄ (µM)', 'Phosphate (relative growth; dashed Monod Ks 0.145 µM)')
ax = axs[1, 2]
for prey, col in ((0, GRAY), (30, GREEN), (100, BLUE)):
    d = ser(f'L4_15C_prey{prey}'); ax.plot(d.x, d.mu, 'o-', color=col, lw=1.8, ms=5, label=f'prey {prey} mg C m⁻³ (B1 and P5 each)')
ax.set_xscale('log'); style(ax, 'irradiance (µmol, light period)', 'L4-like summer: 15 °C, 35 psu, NO₃ 0.5, PO₄ 0.05 µM')
ax.legend(fontsize=7.5, frameon=False, loc='upper left')
fig.tight_layout(); fig.savefig(OUT / 'lab_curves.png', dpi=120)

FITS = ('A_dop0', 'S_dop0')
d = pd.concat([pd.read_csv(OUT / f'bloom_{k}.csv', parse_dates=['date']).assign(fit=k) for k in FITS])
fits = json.load(open(OUT / 'bloom_fit.json'))['fits']
yrs = sorted(d.year.unique()); fig, axs = plt.subplots(3, 6, figsize=(16, 7.6), squeeze=False)
for ax, y in zip(axs.flat, yrs):
    g = d[d.year == y]
    for k, col, lab_ in (('A_dop0', BLUE, 'fast strain'), ('S_dop0', GREEN, 'slow strain')):
        m = g[(g.series == 'model') & (g.fit == k)]; ax.plot(m.date, m.C, color=col, lw=1.6, label=lab_)
    o = g[(g.series == 'obs') & (g.fit == 'A_dop0')]
    ax.plot(o.date, o.C, 'o', color=ORANGE, ms=5, mec='white', mew=1, label='K. mikimotoi (obs)')
    ax.set_yscale('log'); ax.set_ylim(0.03, 1000)
    ax.set_title(f"{y} ({'bloom' if g.kind.iloc[0] == 'bloom' else 'no bloom'})", loc='left', fontsize=9, color=INK)
    ax.tick_params(labelsize=7, colors=MUTED); ax.xaxis.set_major_locator(matplotlib.dates.MonthLocator())
    ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter('%b'))
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
for ax in list(axs.flat)[len(yrs):]: ax.axis('off')
axs[0, 0].set_ylabel('mg C m⁻³', color=MUTED, fontsize=9); axs[0, 0].legend(fontsize=7, frameon=False, loc='upper left')
A, B = fits['A_dop0'], fits['S_dop0']
fig.suptitle(f"M1 in the 0-D L4 box, loss fitted. Fast strain (Yamaguchi): loss {A['best']['loss']:.2f} d⁻¹, RMSE {A['rmse_log10']:.2f} log10.  "
             f"Slow strain (batch cultures): loss {B['best']['loss']:.2f} d⁻¹, RMSE {B['rmse_log10']:.2f}", fontsize=10, color=INK, x=0.01, ha='left')
fig.tight_layout(); fig.savefig(OUT / 'bloom_windows.png', dpi=110)

# batch cultures
import fit_batch as FB
b = pd.read_csv(H / 'batch_runs.csv')
fig, axs = plt.subplots(1, 3, figsize=(13, 3.9))
for ax, tr in zip(axs[:2], ('LCHP', 'LCLP')):
    for st, col, lab_ in (('lab', BLUE, 'fast strain (Yamaguchi)'), ('batch_fit', GREEN, 'slow strain (fitted here)')):
        m = b[(b.set == st) & (b.run == f'WANG {tr}')]; ax.plot(m.day, m.cells, color=col, lw=2, label=lab_)
    ax.errorbar(range(11), FB.WANG[tr], yerr=FB.WANG_SD[tr], fmt='o', color=ORANGE, ms=5, mec='white', mew=1, elinewidth=1, label='Wang et al. 2019')
    ax.set_yscale('log'); ax.set_ylim(3e3, 2e5)
    style(ax, 'day', f"Wang et al. 2019, PO₄ {'37.75' if tr == 'LCHP' else '4.67'} µM (cells mL⁻¹)")
axs[0].legend(fontsize=8, frameon=False, loc='upper left')
ax = axs[2]
for st, col in (('lab', BLUE), ('batch_fit', GREEN)):
    for run, ls in (('HUANG DIP', '-'), ('HUANG DOP', '--')):
        m = b[(b.set == st) & (b.run == run)]; ax.plot(m.day, m.cells, color=col, lw=1.8, ls=ls)
ax.plot([], [], color=GRAY, ls='-', label='3 µM phosphate'); ax.plot([], [], color=GRAY, ls='--', label='3 µM organic P (APase)')
ax.axvline(10, color=ORANGE, lw=1.2, ls=':'); ax.text(10.2, 1.1e4, 'observed\nstationary', color=ORANGE, fontsize=8)
ax.legend(fontsize=8, frameon=False, loc='lower right'); style(ax, 'day', 'Huang et al. 2021 set-up (cells mL⁻¹, model)')
fig.tight_layout(); fig.savefig(OUT / 'batch_cultures.png', dpi=120)
