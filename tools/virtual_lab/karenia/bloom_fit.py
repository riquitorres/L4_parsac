"""Karenia CM group (M1) against the L4 Karenia record in the 0-D bloom box (tools/bloom_lab/box.py).

Box: the pools of the 1-D variant (nutrients relaxed to the observed 10 m values, O2/DIC/TA restored), forced by the
1-D run's mixed-layer PAR, 10 m T and S (results/bloom_lab/forcing_<variant>.csv), plus M1 from
setups/L4/groups/M1_karenia.yaml (or fit_lab.json values) and its prey B1 and P5 held at the monthly medians of the
L4 flow cytometry (obs_b1.dat, obs_p5.dat). An extra linear loss (d-1) stands for grazing, mixing and sinking.

Windows, 2002-2019 (forcing period), from setups/L4/obs_m1_karenia.dat (K. mikimotoi microscopy C, 10 m):
  bloom years (annual maximum > 10 mg C m-3): from the last sample below 5 % of the peak (at most 60 d before it)
    to the peak + 21 d
  no-bloom years (maximum < 3): 1 June to 30 September; the box must stay low
Cost: least squares on log10(C + 0.1) at the sample dates.

Fits: A  lab parameter set, loss only
      B  Um, alpha, Topt and loss free (bloom-only information, compared with the lab values)
      C  nutrient affinities KtP, KtNO3 (KtPo, KtNO3o scaled with them) and loss free
      S  slow-strain set from the batch cultures (fit_batch.json: Um, PCo), loss only
--dop X holds labile DOP (R1p) at X uM (no L4 DOP record in the repository; 0 = R1 left to the box); results are
stored under '<fit>_dop<X>'.
Usage (repository root): python tools/virtual_lab/karenia/bloom_fit.py [--variant v1_2025best] [--fits A B]
  -> results/virtual_lab/karenia/bloom_fit.json, bloom_<fit>.csv
"""
import argparse, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd, yaml
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'tools/bloom_lab')]
from box import Box, KEEP, read_obs

OUT = ROOT / 'results/virtual_lab/karenia'
MIN = 0.1
PREY = {'B1': ('obs_b1.dat', 0.2, 0.03), 'P5': ('obs_p5.dat', 0.15, 0.015)}   # obs, N:C, P:C (g/g)


def build(variant, params):
    inst = yaml.safe_load(open(ROOT / f'setups/L4/fabm_{variant}.yaml'))['instances']
    m = {k: inst[k] for k in KEEP}
    for v in m.values():
        c = v.get('coupling') or {}
        for cc in list(c):
            if str(c[cc]).split('/')[0] not in KEEP: del c[cc]
        if not c: v.pop('coupling', None)
    m['O3']['parameters']['iswASFLUX'] = 0
    g = yaml.safe_load(open(ROOT / 'setups/L4/groups/M1_karenia.yaml'))['M1']
    g['parameters'].update({k: float(v) for k, v in params.items()})
    m['M1'] = g
    for k, (f, nc, pc) in PREY.items():
        m[k] = {'model': 'ersem/pelagic_base', 'parameters': {'composition': 'cnp'},
                'initialization': {'c': 10., 'n': 10 * nc / 14.0067, 'p': 10 * pc / 30.973762}}
    f = OUT / f'box_{os.getpid()}.yaml'
    yaml.safe_dump({'instances': m}, open(f, 'w'), sort_keys=False)
    return f


def prey_hold():
    days = pd.date_range('2001-12-01', '2020-01-31', freq='1D')
    hold = {}
    for k, (f, nc, pc) in PREY.items():
        clim = read_obs(f).groupby(lambda t: t.month).median()
        c = pd.Series(clim.reindex(days.month).values, index=days)
        hold[f'{k}/c'] = c; hold[f'{k}/n'] = c * nc / 14.0067; hold[f'{k}/p'] = c * pc / 30.973762
    return hold


def windows(obs, first=2002, last=2019):
    out = []
    for y in range(first, last + 1):
        o = obs[str(y)]
        if len(o) == 0: continue
        pk = o.idxmax(); mx = o.max()
        if mx > 10:
            pre = o[pk - pd.Timedelta(days=60):pk]
            low = pre[pre < 0.05 * mx]
            t0 = low.index[-1] if len(low) else pre.index[0]
            out.append(('bloom', y, t0, pk + pd.Timedelta(days=21)))
        elif mx < 3:
            out.append(('none', y, pd.Timestamp(f'{y}-06-01'), pd.Timestamp(f'{y}-09-30')))
    return out


class Problem:
    def __init__(self, variant, base, free, dop=0.):
        self.variant, self.base, self.free = variant, base, free
        self.F = pd.read_csv(ROOT / f'results/bloom_lab/forcing_{variant}.csv', parse_dates=['time'], index_col='time')
        self.obs = read_obs('obs_m1_karenia.dat')
        self.hold = prey_hold()
        if dop > 0:
            d = next(iter(self.hold.values())).index
            self.hold['R1/p'] = pd.Series(dop, index=d)
        self.win = []
        for kind, y, t0, t1 in windows(self.obs):
            o = self.obs[t0:t1]
            if len(o) >= 3: self.win.append((kind, y, o.index[0].normalize(), t1, o))

    def simulate(self, p):
        q = dict(self.base); q.update(p); loss = q.pop('loss')
        for k, ko in (('KtP', 'KtPo'), ('KtNO3', 'KtNO3o')):
            if k in p: q[ko] = self.base[ko] * p[k] / self.base[k]
        box = Box(self.variant, 'M1', self.F, yaml_file=build(self.variant, q), hold=self.hold)
        return [box.run(t0, t1, c0=max(o.iloc[0], 0.05), loss=loss) for kind, y, t0, t1, o in self.win]

    def residuals(self, x):
        sims = self.simulate(self.to_p(x)); r = []
        for (kind, y, t0, t1, o), s in zip(self.win, sims):
            m = np.interp(o.index.normalize().values.astype('int64'), s.index.values.astype('int64'), s.values)
            m = np.where(np.isfinite(m), m, 1e6)
            r.append(np.log10(np.maximum(m, 0) + MIN) - np.log10(o.values + MIN))
        return np.concatenate(r)

    def to_x(self, p): return np.array([np.log10(p[k]) if self.free[k][0] else p[k] for k in self.free])
    def to_p(self, x): return {k: float(10 ** v if self.free[k][0] else v) for k, v in zip(self.free, x)}
    def bounds(self):
        f = lambda i: [np.log10(v[i]) if v[0] else v[i] for v in self.free.values()]
        return f(1), f(2)


FITS = {'A': {'loss': (True, 0.005, 1.0)},
        'B': {'Um': (True, 0.3, 4.0), 'alpha': (True, 1e-6, 1e-4), 'Topt': (False, 12., 30.), 'loss': (True, 0.005, 1.0)},
        'C': {'KtP': (True, 2., 200.), 'KtNO3': (True, 2., 100.), 'loss': (True, 0.005, 1.0)},
        'S': {'loss': (True, 0.005, 1.0)}}     # slow-strain set (fit_batch.json: Um, PCo), loss only


if __name__ == '__main__':
    a = argparse.ArgumentParser(); a.add_argument('--variant', default='v1_2025best')
    a.add_argument('--fits', nargs='+', default=['A', 'B']); a.add_argument('--dop', type=float, default=0.); a.add_argument('--max-nfev', type=int, default=60)
    p = a.parse_args(); OUT.mkdir(parents=True, exist_ok=True)
    lab = json.load(open(ROOT / 'tools/virtual_lab/karenia/fit_lab.json'))['params']
    res = {}
    slow = json.load(open(ROOT / 'tools/virtual_lab/karenia/fit_batch.json'))['best']
    for name in p.fits:
        base = dict(lab, **({k: slow[k] for k in ('Um', 'PCo')} if name == 'S' else {}))
        P = Problem(p.variant, base, FITS[name], dop=p.dop)
        if name == p.fits[0]:
            print(f'{len(P.win)} windows: ' + ', '.join(f'{w[1]} {w[0]}' for w in P.win), flush=True)
        x0 = P.to_x({**base, 'loss': 0.1}); lo, hi = P.bounds()
        r = least_squares(P.residuals, np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6), bounds=(lo, hi),
                          diff_step=0.05, max_nfev=p.max_nfev)
        best = P.to_p(r.x); n = len(r.fun)
        per = {}; i = 0
        for kind, y, t0, t1, o in P.win:
            per[f'{y} {kind}'] = float(np.sqrt(np.mean(r.fun[i:i + len(o)] ** 2))); i += len(o)
        key = f'{name}_dop{p.dop:g}'
        res[key] = dict(free=list(FITS[name]), best=best, cost=float(2 * r.cost), rmse_log10=float(np.sqrt(2 * r.cost / n)),
                         n_obs=n, rmse_by_window=per)
        print(key, json.dumps({k: res[key][k] for k in ('best', 'rmse_log10')}), flush=True)
        sims = P.simulate(best)
        rows = []
        for (kind, y, t0, t1, o), s in zip(P.win, sims):
            for t, v in s.items(): rows.append((y, kind, 'model', t.date(), v))
            for t, v in o.items(): rows.append((y, kind, 'obs', t.date(), v))
        pd.DataFrame(rows, columns=['year', 'kind', 'series', 'date', 'C']).to_csv(OUT / f'bloom_{key}.csv', index=False)
    old = json.load(open(OUT / 'bloom_fit.json'))['fits'] if (OUT / 'bloom_fit.json').exists() else {}
    old.update(res)
    json.dump(dict(variant=p.variant, lab=lab, fits=old), open(OUT / 'bloom_fit.json', 'w'), indent=1)
