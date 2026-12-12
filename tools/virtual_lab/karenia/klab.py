"""Virtual lab for the Karenia CM group (M1, drama_mixo trophic_type 1): 0-D dilution cultures in pyfabm.

build(): 0-D yaml from the L4 variant (pools N1 N3 N4 N5 R1 R2 R6 O2 O3) + setups/L4/groups/M1_karenia.yaml, with the
prey B1 (bacteria) and P5 (Synechococcus) as static ersem/pelagic_base pools (cnp), held at set concentrations.
growth(): semi-continuous culture as lab.acclimated_growth (nutrients, carbonate system and prey held; M1 diluted
back to its start biomass each day; total C = c + metc + psapp), with salinity and prey concentrations as arguments.
"""
import os, sys, copy, yaml, tempfile
import numpy as np
_h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_h, os.path.dirname(_h)]
import paths
from make0d import make0d
from lab import Lab, light_at

PREY = {'B1': dict(c=0.0, n=0.0, p=0.0, NC=0.2, PC=0.03),     # bacteria-like (g/g)
        'P5': dict(c=0.0, n=0.0, p=0.0, NC=0.15, PC=0.015)}    # Synechococcus-like
NMASS, PMASS = 14.0067, 30.973762


def build(variant='v4', group_file=None, params=None, out=None):
    cfg = make0d(paths.setup(variant), [])
    g = yaml.safe_load(open(group_file or paths.group('M1_karenia')))
    for k, v in g.items():
        v = copy.deepcopy(v)
        for kk in [c for c in v.get('coupling', {}) if c.startswith('deposition_target')]:
            del v['coupling'][kk]
        if params:
            v['parameters'].update({k: (float(x) if hasattr(x, 'dtype') else x) for k, x in params.items()})
        cfg['instances'][k] = v
    for k, d in PREY.items():
        cfg['instances'][k] = {'long_name': f'held prey {k}', 'model': 'ersem/pelagic_base',
                               'parameters': {'composition': 'cnp'},
                               'initialization': {'c': 1.0, 'n': d['NC'] / NMASS, 'p': d['PC'] / PMASS}}
    out = out or os.path.join(tempfile.mkdtemp(prefix='klab_'), 'fabm0d.yaml')
    yaml.safe_dump(cfg, open(out, 'w'), sort_keys=False)
    return out


def carbon(L, y, g='M1'):
    return float(sum(y[L.sv[f'{g}/{v}']] for v in ('c', 'metc', 'psapp')))


def growth(L, T=20., PAR=50., S=35., N3n=10., N4n=1., N1p=1.0, preyB=0., preyS=0., DOC=0., days=15, avg_days=4,
           dt=600., c_start=5., light_frac=0.5, g='M1', diags=('NC', 'PC', 'NCu', 'PCu', 'ChlC', 'PMC', 'frac_phot',
                                                                     'Treg', 'Sreg', 'Cfix', 'RelMC', 'ingC', 'Dth')):
    """Specific growth rate (d-1, mean of the last avg_days daily rates) of group g in a dilution culture.
    PAR is the daily mean (W m-2); light_frac 0.5 = 12:12 light:dark at 2 x PAR in the light."""
    L.env(T=T, PAR=PAR, S=S)
    y = L.y0.copy()
    held = {'N1/p': N1p, 'N3/n': N3n, 'N4/n': N4n, 'N5/s': 5., 'O3/c': 2100., 'O3/TA': 2300.,
            'R1/c': DOC, 'R1/n': DOC * 0.1 / NMASS, 'R1/p': DOC * 0.01 / PMASS}   # labile DOM held (0: culture medium)
    for k, (c, d) in (('B1', (preyB, PREY['B1'])), ('P5', (preyS, PREY['P5']))):
        held[f'{k}/c'] = c; held[f'{k}/n'] = c * d['NC'] / NMASS; held[f'{k}/p'] = c * d['PC'] / PMASS
    for k, v in held.items():
        y[L.sv[k]] = v
    idx = [L.sv[k] for k in L.sv if k.startswith(g + '/')]
    y[idx] *= c_start / carbon(L, y, g)
    hi = [L.sv[k] for k in held]; hv = y[hi].copy()
    steps = int(86400 / dt); mus = []; t = 0.; acc = {k: [] for k in diags}
    for d in range(days):
        c0 = carbon(L, y, g)
        for i in range(steps):
            L.dep['downwelling_photosynthetic_radiative_flux'].value = light_at(PAR, light_frac, i, steps)
            L.m.state[:] = y
            r = L.m.getRates(t=t, surface=False, bottom=False); t += dt
            y = np.maximum(y + r * dt, 0.); y[hi] = hv
            if d >= days - avg_days:
                for k in diags:
                    if f'{g}/{k}' in L.dv: acc[k].append(L.diag(f'{g}/{k}'))
        c1 = carbon(L, y, g); mus.append(np.log(max(c1, 1e-12) / c0))
        y[idx] *= c_start / max(c1, 1e-12)
    return float(np.mean(mus[-avg_days:])), {k: float(np.mean(v)) for k, v in acc.items() if v}


def umol(PAR_W):
    """W m-2 PAR -> umol photons m-2 s-1 (4.57, as DRAMA)."""
    return PAR_W * 4.57


def batch(L, days, cells0, cellC=1.2, T=20., PAR_umol=100., S=30., NO3=882., PO4=36., DOP=0., PC0=None,
          light_frac=0.5, dt=600., g='M1', out_every=1.0):
    """Closed batch culture (nutrients drawn down, not held; DIC and TA held as bubbled cultures; no prey).
    cells0: cells mL-1; cellC: ng C cell-1 (1.2 = 100 pmol C, Huang et al. 2021 range 80-135 pmol);
    NO3, PO4, DOP: uM; PAR_umol: irradiance in the light period (umol m-2 s-1); PC0: initial P:C (g/g, default the
    group's yaml value). Returns a DataFrame (day, cells, C, PC, NC, DIP, DOP, NO3, upP, upDOP, mu_day)."""
    import pandas as pd
    PAR = PAR_umol / 4.57 * light_frac
    L.env(T=T, PAR=PAR, S=S)
    y = L.y0.copy()
    C0 = cells0 * cellC                                  # mg C m-3 (cells mL-1 x 1e6 mL m-3 x ng->mg 1e-6)
    idx = [L.sv[k] for k in L.sv if k.startswith(g + '/')]
    y[idx] *= C0 / carbon(L, y, g)
    if PC0 is not None:
        y[L.sv[f'{g}/p']] = PC0 * C0 / PMASS
    init = {'N1/p': PO4, 'N3/n': NO3, 'N4/n': 0., 'N5/s': 100., 'R1/p': DOP, 'R1/n': 0., 'R1/c': DOP * 10 * 12.011,
            'B1/c': 0., 'B1/n': 0., 'B1/p': 0., 'P5/c': 0., 'P5/n': 0., 'P5/p': 0.}
    for k, v in init.items():
        y[L.sv[k]] = v
    held = {k: y[L.sv[k]] for k in ('O3/c', 'O3/TA', 'O2/o')}
    steps = int(86400 / dt); n_out = int(round(out_every * steps)); rows = []; t = 0.
    def rec(day, d):
        C = carbon(L, y, g)
        rows.append(dict(day=day, cells=C / cellC, C=C, PC=y[L.sv[f'{g}/p']] * PMASS / C,
                         NC=y[L.sv[f'{g}/n']] * NMASS / C, DIP=y[L.sv['N1/p']], DOP=y[L.sv['R1/p']],
                         NO3=y[L.sv['N3/n']], **d))
    rec(0., {})
    acc = {'upP': 0., 'upDOP': 0.}
    for i in range(int(days * steps)):
        L.dep['downwelling_photosynthetic_radiative_flux'].value = light_at(PAR, light_frac, i % steps, steps)
        L.m.state[:] = y
        r = L.m.getRates(t=t, surface=False, bottom=False); t += dt
        for k in acc:
            if f'{g}/{k}' in L.dv: acc[k] += L.diag(f'{g}/{k}') / steps
        y = np.maximum(y + r * dt, 0.)
        for k, v in held.items(): y[L.sv[k]] = v
        if (i + 1) % n_out == 0:
            rec((i + 1) / steps, dict(acc)); acc = {k: 0. for k in acc}
    return pd.DataFrame(rows)
