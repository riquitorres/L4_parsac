"""One-at-a-time M1 (Karenia) parameter tests in the v5 1-D column, 2011-2014 (spin-off of the v5 diagnostic run).

Scenarios (M1 parameters changed; everything else v5):
  base  v5 as is (slow strain: PCo 0.017; DthCCu 0.1, DthCCuH 10 = drama_mixo defaults)
  S1    PCo 0.0142 (fast-strain minimum P:C)
  S2    DthCCu 0.2, DthCCuH 2: C-starvation mortality that acts at moderate C stress (CCu 0.5 -> 0.05 d-1)
  S3    S1 + S2
--run: makes work/m1_sens/<scenario>/L4 from the v5 setup (parsac/variants.py), adds the m1_diag output (daily means,
       M1 budget terms, Z2/Z4 grazing on M1, nutrients), sets stop 2015-01-01, starts from restart_v5.ncr and runs
       bin/gotm (one after another; about 2-3 min each).
Without --run: reads the m1_diag.nc files and writes results/v5_test/m1_sensitivity.csv and m1_sensitivity.png
(monthly means at 10 m, 2012-2014, against the L4 observations 2002-2019).
Usage (repository root): python tools/m1_sensitivity.py --run; python tools/m1_sensitivity.py
"""
import argparse, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd, yaml, netCDF4

ROOT = Path(__file__).resolve().parents[1]; WORK = ROOT / 'work/m1_sens'; OUT = ROOT / 'results/v5_test'
sys.path.insert(0, str(ROOT / 'parsac'))
SCEN = {'base': {}, 'S1': {'PCo': 0.0142}, 'S2': {'DthCCu': 0.2, 'DthCCuH': 2.0},
        'S3': {'PCo': 0.0142, 'DthCCu': 0.2, 'DthCCuH': 2.0}}
LABEL = {'base': 'v5', 'S1': 'PCo 0.0142', 'S2': 'C-starvation mortality', 'S3': 'both'}
DIAG = ['M1_c', 'M1_metc', 'M1_psapp', 'M1_Cfix', 'M1_fprey1c', 'M1_fprey2c', 'M1_DOCup', 'M1_Dth', 'M1_upP', 'M1_upDOP',
        'M1_PCu', 'M1_NCu', 'M1_CCu', 'M1_Hlth', 'M1_UmT', 'M1_Sreg', 'M1_PC', 'M1_BR', 'M1_CatCO2', 'M1_DOClk', 'M1_Cvoid',
        'Z2_IC_p6', 'Z4_IC_p7', 'Z2_ZooCtot', 'Z4_ZooCtot', 'B1_c', 'P5_c', 'N1_p', 'N3_n', 'N4_n', 'R1_p', 'light_parEIR', 'temp']


def setup_and_run():
    import variants as V
    for s, mods in SCEN.items():
        d = V.prepare('v5', work=WORK / s, quiet=True)['L4']
        f = d / 'fabm.yaml'; y = yaml.safe_load(open(f)); y['instances']['M1']['parameters'].update(mods)
        yaml.safe_dump(y, open(f, 'w'), sort_keys=False)
        g = (d / 'gotm.yaml').read_text()
        g = g.replace('  stop: 2019-01-01 00:00:00', '  stop: 2015-01-01 00:00:00')
        g = '\n'.join(('  load: true' if l.startswith('  load:') else l) for l in g.splitlines()) + '\n'
        blk = ('  m1_diag:\n    format: netcdf\n    time_unit: day\n    time_step: 1\n    time_method: mean\n    variables:\n'
               + ''.join(f'    - source: {v}\n' for v in DIAG))
        g = g.replace('output:\n', 'output:\n' + blk, 1)
        (d / 'gotm_diag.yaml').write_text(g)
        (d / 'restart.nc').write_bytes((d / 'restart_init.ncr').read_bytes())
        print(f'{s}: running ...', flush=True)
        r = subprocess.run([str(ROOT / 'bin/gotm'), 'gotm_diag.yaml', '--ignore_unknown_config'], cwd=d,
                           stdout=open(d / 'diag.log', 'w'), stderr=subprocess.STDOUT)
        print(f'{s}: {"ok" if r.returncode == 0 else "FAILED, see " + str(d / "diag.log")}')


def monthly(f):
    d = netCDF4.Dataset(f)
    t = pd.to_datetime([str(i) for i in netCDF4.num2date(d['time'][:], d['time'].units, only_use_cftime_datetimes=False)])
    z = np.asarray(d['z'][0, :, 0, 0]); k = int(np.argmin(abs(z - (z[-1] - 10))))
    g = lambda v: pd.Series(np.asarray(d[v][:, k, 0, 0]), index=t)
    C = g('M1_c') + g('M1_metc') + g('M1_psapp')
    D = pd.DataFrame({'C': C, 'phot': g('M1_Cfix'), 'leak_void': (g('M1_DOClk') + g('M1_Cvoid')) / C, 'Dth': g('M1_Dth'),
                      'graz': (g('Z2_IC_p6') * g('Z2_ZooCtot') + g('Z4_IC_p7') * g('Z4_ZooCtot')) / C,
                      'PCu': g('M1_PCu'), 'PO4': g('N1_p')})['2012':'2014']
    d.close(); return D.groupby(D.index.month).mean()


def rd(f):
    r = [l.split() for l in open(ROOT / 'setups/L4' / f) if l.strip() and not l.startswith('#')]
    return pd.Series([float(a[2]) for a in r], index=pd.to_datetime([a[0] + ' ' + a[1] for a in r]))['2002':'2019']


def plot():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    M = {s: monthly(WORK / s / 'L4/m1_diag.nc') for s in SCEN if (WORK / s / 'L4/m1_diag.nc').exists()}
    ob = rd('obs_m1.dat'); obm = ob.groupby(ob.index.month).mean()
    T = pd.concat({s: m for s, m in M.items()}, axis=1); T.to_csv(OUT / 'm1_sensitivity.csv')
    cols = {'base': '#257de0', 'S1': '#2a9d5c', 'S2': '#9b59b6', 'S3': '#2b2b2b'}
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.2)); mo = range(1, 13)
    for s, m in M.items():
        axs[0].plot(mo, m.C, color=cols[s], lw=2, marker='o', ms=3.5, label=LABEL[s])
        axs[1].plot(mo, m.phot - m.leak_void, color=cols[s], lw=2, label=LABEL[s])
        axs[2].plot(mo, m.Dth + m.graz, color=cols[s], lw=2, label=LABEL[s])
    axs[0].plot(mo, obm, color='#f47230', lw=2, marker='o', ms=3.5, label='obs mean (2002-19)')
    axs[0].set_yscale('log'); axs[0].set_ylim(1e-3, 30); axs[0].set_ylabel('mg C m⁻³', color='#6b6b6b', fontsize=9)
    titles = ('Karenia (M1) at 10 m', 'Photosynthesis kept (gross − leak − voiding), d⁻¹', 'Mortality + grazing, d⁻¹')
    for ax, t in zip(axs, titles):
        ax.set_title(t, loc='left', fontsize=10, color='#2b2b2b'); ax.set_xticks(mo); ax.set_xticklabels('JFMAMJJASOND')
        ax.tick_params(labelsize=8, colors='#6b6b6b'); ax.legend(fontsize=7.5, frameon=False)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    axs[1].axhline(0, color='#d0d0d0', lw=0.8)
    fig.tight_layout(); fig.savefig(OUT / 'm1_sensitivity.png', dpi=120)
    print(pd.DataFrame({LABEL[s]: m.C for s, m in M.items()} | {'obs': obm}).T.round(3).to_string())


if __name__ == '__main__':
    a = argparse.ArgumentParser(); a.add_argument('--run', action='store_true'); p = a.parse_args()
    if p.run: setup_and_run()
    plot()
