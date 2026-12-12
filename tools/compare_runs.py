"""Compare plankton groups of 1-D runs (10 m, daily means of parsac_column.nc) with the L4 observations.
Usage: python tools/compare_runs.py work/test/v4/L4 work/test/v5/L4 [--out results/v5_test]"""
import argparse
from pathlib import Path
import netCDF4, numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OBS = {'P11': 'obs_p11.dat', 'P12': 'obs_p12.dat', 'P41': 'obs_p41.dat', 'P5': 'obs_p5.dat', 'M1': 'obs_m1.dat',
       'Z1': 'obs_z1.dat', 'Z2': 'obs_z2.dat', 'Z3': 'obs_z3.dat', 'Z4': 'obs_z4.dat'}


def rd(f):
    r = [l.split() for l in open(ROOT / 'setups/L4' / f) if l.strip() and not l.startswith('#')]
    return pd.Series([float(a[2]) for a in r], index=pd.to_datetime([a[0] + ' ' + a[1] for a in r]))


def at10(folder):
    d = netCDF4.Dataset(Path(folder) / 'parsac_column.nc')
    t = pd.to_datetime([str(i) for i in netCDF4.num2date(d['time'][:], d['time'].units, only_use_cftime_datetimes=False)])
    z = d['z'][0, :, 0, 0]; k = int(np.argmin(abs(z - (z[-1] - 10))))
    out = {}
    for g in OBS:
        cs = [f'{g}_{c}' for c in ('c', 'metc', 'psapp') if f'{g}_{c}' in d.variables]
        if g.startswith('P'): cs = [f'{g}_c'] if f'{g}_c' in d.variables else []
        if cs: out[g] = pd.Series(np.asarray(sum(d[c][:, k, 0, 0] for c in cs)), index=t)
    d.close(); return pd.DataFrame(out)


if __name__ == '__main__':
    a = argparse.ArgumentParser(); a.add_argument('runs', nargs='+'); a.add_argument('--out', default=None)
    a.add_argument('--start', default='2012-01-01'); a.add_argument('--stop', default='2018-12-31')
    p = a.parse_args(); per = slice(p.start, p.stop)
    runs = {Path(r).parent.name: at10(r) for r in p.runs}
    rows = []
    for g, f in OBS.items():
        o = rd(f)[per]; r = dict(group=g, obs_mean=o.mean(), obs_JJA=o[o.index.month.isin([6, 7, 8])].mean())
        for v, D in runs.items():
            if g in D:
                s = D[g][per]; r[f'{v}_mean'] = s.mean(); r[f'{v}_JJA'] = s[s.index.month.isin([6, 7, 8])].mean()
                r[f'{v}_min'] = s.min()
        rows.append(r)
    T = pd.DataFrame(rows).set_index('group'); print(T.round(3).to_string())
    if p.out:
        out = ROOT / p.out; out.mkdir(parents=True, exist_ok=True); T.to_csv(out / 'summary_10m.csv')
        for v, D in runs.items(): D.to_csv(out / f'{v}_10m.csv')
