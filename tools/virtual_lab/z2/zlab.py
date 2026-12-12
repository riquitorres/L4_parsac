"""Grazing chamber for the L4 heterotrophic dinoflagellates (Z2, ersem/drama_metazoa).

build(): 0-D yaml from an L4 variant with P12 (diatom prey slot) and P41 (dinoflagellate prey slot) as DRAMA producers
and Z2 reduced to these two prey (prey1 = P12 with the variant's P12 parameters, prey2 = P41); prey3-5 (Z1, Z3, P11)
are dropped from the chamber. Diatom-prey parameters fitted here apply to both diatom slots (P12, P11) afterwards.
acclimate(): grows the prey (nutrients held, daily dilution) so that their quotas and Chl are those of growing cells.
growth(): dark chamber, prey held at set concentrations, Z2 diluted back daily; returns the specific growth rate of
Z2 (total C) over the last days and mean diagnostics (ingestion etc.).
"""
import os, sys, copy, yaml, tempfile
import numpy as np
_h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_h, os.path.dirname(_h)]
import paths
from make0d import make0d
from lab import Lab, carbon

SLOT = {'diatom': ('P12', 1), 'dino': ('P41', 2)}


def build(variant='v4', params=None, out=None):
    cfg = make0d(paths.setup(variant), ['P12', 'P41', 'Z2'])
    z = cfg['instances']['Z2']; p = z['parameters']
    for k in [k for k in p if k.endswith(('_p3', '_p4', '_p5'))]: del p[k]
    p['nprey'] = 2
    for k in ('prey3', 'prey4', 'prey5', 'L2c'): z['coupling'].pop(k, None)
    for k, v in (params or {}).items():
        p[k] = float(v) if hasattr(v, 'dtype') or isinstance(v, float) else v
    out = out or os.path.join(tempfile.mkdtemp(prefix='zlab_'), 'fabm0d.yaml')
    yaml.safe_dump(cfg, open(out, 'w'), sort_keys=False)
    return out


def gvars(L, g):
    return [L.sv[k] for k in L.sv if k.startswith(g + '/')]


def acclimate(L, T=15., PAR=40., days=8, dt=600., conc=100.):
    L.env(T=T, PAR=PAR, S=35.); y = L.y0.copy()
    nut = {'N1/p': 1.0, 'N3/n': 20., 'N4/n': 1., 'N5/s': 20., 'O3/c': 2100., 'O3/TA': 2300.}
    for k, v in nut.items(): y[L.sv[k]] = v
    y[gvars(L, 'Z2')] *= 1e-8
    hold = [L.sv[k] for k in nut]; held = y[hold].copy()
    for d in range(days):
        for g in ('P12', 'P41'): y[gvars(L, g)] *= conc / carbon(L, y, g)
        for i in range(int(86400 / dt)):
            L.m.state[:] = y; r = L.m.getRates(t=0., surface=False, bottom=False)
            y = np.maximum(y + r * dt, 0.); y[hold] = held
            y[gvars(L, 'Z2')] = np.minimum(y[gvars(L, 'Z2')], 1e-6)
    return y


def growth(L, yprey, prey, conc, T=15., days=8, avg=3, dt=300., z_start=2.,
           diags=('ingC', 'CCu', 'IC_p1', 'IC_p2', 'Dth')):
    """Specific growth rate (d-1) of Z2 on one prey type ('diatom' or 'dino') held at conc (mg C m-3), in the dark.
    prey='mix': conc is a dict {'diatom': C, 'dino': C}."""
    L.env(T=T, PAR=0., S=35.); y = yprey.copy()
    cc = conc if prey == 'mix' else {prey: conc}
    for g in ('P12', 'P41'):
        c = max([v for k, v in cc.items() if SLOT[k][0] == g] + [1e-6])
        y[gvars(L, g)] *= c / max(carbon(L, y, g), 1e-12)
    zi = gvars(L, 'Z2'); y[zi] *= z_start / carbon(L, y, 'Z2')
    hold = gvars(L, 'P12') + gvars(L, 'P41') + [L.sv[k] for k in ('N1/p', 'N3/n', 'N4/n', 'N5/s', 'O3/c', 'O3/TA', 'O2/o')]
    held = y[hold].copy(); mus = []; acc = {k: [] for k in diags}
    for d in range(days):
        c0 = carbon(L, y, 'Z2')
        for i in range(int(86400 / dt)):
            L.m.state[:] = y; r = L.m.getRates(t=0., surface=False, bottom=False)
            y = np.maximum(y + r * dt, 0.); y[hold] = held
            if d >= days - avg:
                for k in diags:
                    if f'Z2/{k}' in L.dv: acc[k].append(L.diag(f'Z2/{k}'))
        c1 = carbon(L, y, 'Z2'); mus.append(np.log(max(c1, 1e-12) / c0)); y[zi] *= z_start / max(c1, 1e-12)
    return float(np.mean(mus[-avg:])), {k: float(np.mean(v)) for k, v in acc.items() if v}
