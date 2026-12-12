"""Batch-culture tests of the Karenia CM group (M1) against published K. mikimotoi cultures, and a fit of Um and PCo.

Data (cells mL-1):
  WANG  Wang et al. 2019, Harmful Algae 87:101621; PANGAEA doi:10.1594/PANGAEA.907178 (CC-BY). 10-d batch, 20 C,
        salinity 30, f/2 medium, PO4 37.75 (HP) or 4.67 uM (LP); low-CO2 (450 uatm) treatments LCHP and LCLP used.
        Culture light not given in the dataset: 100 umol m-2 s-1, 12:12 assumed (as Huang et al. 2021).
  HUANG Huang et al. 2021, Microorganisms 9:1961 (text values only): 21 C, 100 umol 12:12, f/2 N, 3 uM P as NaH2PO4 or
        organic P (ATP), 3000 cells mL-1 at the start. DIP from 2.92 to ~0.10 uM within 2 d; stationary from day 10
        (DIP) or 12 (ATP); mu 0.05-0.12 d-1; growth on organic P comparable to or better than on phosphate;
        POC 80-135 pmol C cell-1, POP 0.53-1.53 pmol P cell-1.
Cell carbon: 1.2 ng C cell-1 (100 pmol, Huang et al. 2021).
Fit (least squares on ln cells): Um and PCo (PCopt 0.025, PCm 0.04 fixed), to WANG LCLP days 0-10 and LCHP days 0-6
(+ HUANG DIP: DIP on day 2 and the day-10/day-2 cell ratio) (LCHP stops at ~2.2e4 cells mL-1 with
P to spare, so its stationary phase is set by something the model does not have: light in dense culture, CO2).
Run with use_APase on (no DOP in the WANG medium, so it does not change the fit).
Output: fit_batch.json, batch_runs.csv
"""
import os, sys, json
import numpy as np, pandas as pd
from scipy.optimize import least_squares
_h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_h, os.path.dirname(_h)]
import klab
from lab import Lab

WANG = {'LCHP': [5400, 6458, 6808, 8800, 12333, 16167, 19638, 20225, 22250, 21742, 21967],
        'LCLP': [5540, 5480, 6500, 8680, 9940, 11930, 13170, 12580, 13030, 12700, 11490]}
WANG_SD = {'LCHP': [122, 475, 562, 542, 372, 1064, 435, 1490, 1443, 2469, 1430],
           'LCLP': [621, 774, 1199, 1594, 2310, 3475, 3888, 4460, 4074, 3550, 2421]}
RUNS = {'WANG LCHP': dict(days=10, T=20., S=30., PO4=37.75, cells0=5400),
        'WANG LCLP': dict(days=10, T=20., S=30., PO4=4.67, cells0=5540),
        'HUANG DIP': dict(days=16, T=21., S=30., PO4=3., cells0=3000),
        'HUANG DOP': dict(days=16, T=21., S=30., PO4=0., DOP=3., cells0=3000)}
NAMES = ['Um', 'PCo']; LO = [0.2, 0.004]; HI = [2.5, 0.03]
FIXED = dict(PCopt=0.025, PCm=0.04)   # Huang et al. 2021: POP up to 1.53 pmol cell-1 at 80-135 pmol C -> P:C up to ~0.04-0.05 g/g


def lab(p):
    return Lab(klab.build(params=dict(p, use_APase=True)))


def run(L, name):
    kw = dict(RUNS[name]); days = kw.pop('days')
    return klab.batch(L, days, **kw)


def pars(x, base):
    p = dict(base, **FIXED); p.update(Um=float(x[0]), PCo=float(x[1]))
    return p


def residuals(x, base):
    p = pars(x, base); L = lab(p); r = []
    for tr, last in (('LCLP', 10), ('LCHP', 6)):
        d = run(L, f'WANG {tr}')
        obs = np.array(WANG[tr][:last + 1], float); sd = np.array(WANG_SD[tr][:last + 1], float)
        r.append((np.log(d.cells.values[:last + 1]) - np.log(obs)) / np.maximum(sd / obs, 0.05))
    # HUANG (text values): DIP ~0.10 uM on day 2; cells on day 10 ~2x day 2 (stationary from day 10)
    d = run(L, 'HUANG DIP')
    r.append([np.log((d.DIP[2] + 0.05) / 0.15) / 0.5, np.log(d.cells[10] / d.cells[2] / 2.) / 0.3])
    return np.concatenate(r)


if __name__ == '__main__':
    base = json.load(open(os.path.join(_h, 'fit_lab.json')))['params']
    base0 = dict(base); base0.pop('PCo', None)
    r0 = residuals(np.array([base['Um'], 0.005, base['KtP']]), base) if False else None
    L0 = lab(base); r0 = []
    for tr, last in (('LCLP', 10), ('LCHP', 6)):
        d = run(L0, f'WANG {tr}'); obs = np.array(WANG[tr][:last + 1], float); sd = np.array(WANG_SD[tr][:last + 1], float)
        r0.append((np.log(d.cells.values[:last + 1]) - np.log(obs)) / np.maximum(sd / obs, 0.05))
    r0 = np.concatenate(r0)
    fit = least_squares(residuals, [0.4, 0.012], bounds=(LO, HI), args=(base,), diff_step=0.02, x_scale=[0.1, 0.002])
    best = pars(fit.x, base); best = {k: best[k] for k in NAMES + ['PCopt', 'PCm']}
    J = fit.jac; C = np.linalg.pinv(J.T @ J) * (2 * fit.cost / max(len(fit.fun) - 2, 1))
    print('yaml/lab set (Um from Yamaguchi), WANG only: chi2', round(float(r0 @ r0), 1), '| fit', best, 'chi2', round(2 * fit.cost, 1),
          'sd', np.sqrt(np.diag(C)).round(4))
    rows = []
    for label, p in (('lab', dict(base)), ('batch_fit', dict(base, **best))):
        L = lab(p)
        for name in RUNS:
            d = run(L, name); d['run'] = name; d['set'] = label; rows.append(d)
    out = pd.concat(rows); out.to_csv(os.path.join(_h, 'batch_runs.csv'), index=False)
    # summary numbers against the text values
    summ = {}
    for label in ('lab', 'batch_fit'):
        o = out[out.set == label]; s = {}
        for name in RUNS:
            d = o[o.run == name].reset_index(drop=True)
            k = int(d.cells.idxmax())
            s[name] = dict(max_cells=round(float(d.cells.max())), day_max=float(d.day[k]),
                           mu_d0_4=round(float(np.log(d.cells[4] / d.cells[0]) / 4), 3),
                           DIP_d2=round(float(d.DIP[2]), 3), PC_end=round(float(d.PC.iloc[-1]), 4),
                           Ppmol_cell_end=round(float(d.PC.iloc[-1] * 1.2e3 / 30.97), 3))
        summ[label] = s
    print(json.dumps(summ, indent=1))
    json.dump(dict(best=best, chi2_fit=2 * fit.cost, chi2_lab=float(r0 @ r0), summary=summ), open(os.path.join(_h, 'fit_batch.json'), 'w'), indent=1)
