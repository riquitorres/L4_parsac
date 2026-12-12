"""Fit Z2 (L4 heterotrophic dinoflagellates) to literature growth-vs-prey curves in the grazing chamber (zlab.py).

L4 composition (microscopy 1992-2021, 10 m; heterotrophic dinoflagellate C): Gyrodinium ~52 % (G. spirale 29 %),
Protoperidinium ~30 % (P. ovatum 12, P. depressum 7, P. obtusum 5 %), Noctiluca 5.5 %. Weights per genus: Gyrodinium 0.6,
Protoperidinium 0.4, shared equally among each genus' species, then among each species' points.
Data: z2_literature.csv. Protoperidinium curves are on a diatom (Ditylum) -> prey slot P12; Gyrodinium on a
dinoflagellate (Prorocentrum minimum) -> prey slot P41.
Free: Um, CRi_p1 (diatoms; applied to P11 too), CRi_p2 (dinoflagellates), DthCCu (starvation mortality); log scale.
AEm_p1 (v4 0.25) kept: with it free the fit only trades AEm_p1 against CRi_p1 (same product, same chi2).
Temperature response kept from v4 (Topt 19.1, Tlow 8, Ea 0.7).
Output: fit_z2.json, z2_curves.csv
"""
import os, sys, json
import numpy as np, pandas as pd
from scipy.optimize import least_squares
_h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_h, os.path.dirname(_h)]
import zlab
from lab import Lab

D = pd.read_csv(os.path.join(_h, 'z2_literature.csv'), comment='#')
GW = {'Gyrodinium': 0.6, 'Protoperidinium': 0.4}
w = []
for _, r in D.iterrows():
    sp = D[D.genus == r.genus].species.nunique(); n = (D.species == r.species).sum()
    w.append(GW[r.genus] / sp / n)
D['w'] = np.array(w) / np.mean(w)
NAMES = ['Um', 'CRi_p1', 'CRi_p2', 'DthCCu']
LO = np.log10([0.3, 1e-5, 1e-5, 0.005]); HI = np.log10([4., 1., 1., 0.5])


def model(p):
    L = Lab(zlab.build(params=p)); y = zlab.acclimate(L)
    return L, y


def predict(L, y, df):
    return np.array([zlab.growth(L, y, r['prey'], r['prey_C'], T=float(r['T']))[0] for _, r in df.iterrows()])


def residuals(x):
    p = dict(zip(NAMES, 10 ** x)); L, y = model(p)
    return (predict(L, y, D) - D.mu.values) / D.sd.values * np.sqrt(D.w.values)


if __name__ == '__main__':
    import yaml
    v4 = yaml.safe_load(open(os.path.join(zlab.paths.REPO, 'setups/L4/fabm_v4.yaml')))['instances']['Z2']['parameters']
    p0 = {k: float(v4[k]) for k in NAMES}
    r0 = residuals(np.log10([p0[k] for k in NAMES]))
    fit = None
    for x0 in ([1.0, 0.005, 0.005, 0.05], [0.8, 0.02, 0.02, 0.02]):
        f = least_squares(residuals, np.clip(np.log10(x0), LO + 1e-6, HI - 1e-6), bounds=(LO, HI), diff_step=0.02)
        print('start', x0, 'chi2', round(2 * f.cost, 1), dict(zip(NAMES, np.round(10 ** f.x, 4))), flush=True)
        if fit is None or f.cost < fit.cost: fit = f
    best = dict(zip(NAMES, map(float, 10 ** fit.x)))
    L, y = model(best); D['model'] = predict(L, y, D)
    L0, y0 = model(p0); D['v4'] = predict(L0, y0, D)
    print('v4 chi2', round(float(r0 @ r0), 1), '-> fit chi2', round(2 * fit.cost, 1)); print(best)
    print(D[['species', 'T', 'prey_C', 'mu', 'v4', 'model']].round(3).to_string(index=False))
    rows = []
    for lab_, (LL, yy) in (('v4', (L0, y0)), ('fit', (L, y))):
        for prey, T in (('diatom', 12.), ('dino', 20.), ('diatom', 15.), ('dino', 15.)):
            for c in (1, 3, 10, 20, 30, 50, 80, 120, 200, 300, 500, 1000):
                mu, d = zlab.growth(LL, yy, prey, c, T=T)
                rows.append(dict(set=lab_, prey=prey, T=T, prey_C=c, mu=mu, ingC=d.get('ingC', np.nan)))
    pd.DataFrame(rows).to_csv(os.path.join(_h, 'z2_curves.csv'), index=False)
    json.dump(dict(v4=p0, best=best, chi2_v4=float(r0 @ r0), chi2=2 * fit.cost,
                   points=D.drop(columns=['w']).to_dict('records')), open(os.path.join(_h, 'fit_z2.json'), 'w'), indent=1)
