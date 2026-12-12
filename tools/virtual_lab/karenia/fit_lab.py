"""Fit the Karenia CM group (M1) to culture growth constraints from the literature (virtual lab, 0-D dilution cultures).

Constraints (K. mikimotoi; specific growth rate mu in d-1 = ln2 x divisions d-1). Culture conditions as reported:
salinity 25, 12:12 light:dark assumed, nutrient-replete unless stated.
  T  : Yamaguchi & Honjo (1989) / Yamaguchi (1994): optimum 25 C, 1.06 div/d (mu 0.73); grows over 10-30 C
       -> mu(25) = 0.73, mu(30) > 0 (set 0.35, half max, weak), mu(10) small positive (0.10, weak), mu(5) ~ 0 (Gentien 1998:
          survives to 4 C)
  I  : growth starts at ~10 and saturates at ~110 umol photons m-2 s-1 (25 C)
       -> mu(10) = 0, mu(110) = 0.9 mu(25), mu(400) = mu(25) (no photoinhibition in the data)
  N  : Monod Ks for NO3 0.58-0.78 uM -> mu(0.68 uM NO3, no NH4) = 0.5 mu(replete)
  P  : Monod Ks for PO4 0.14-0.15 uM -> mu(0.145 uM) = 0.5 mu(replete)
Step 1 fits Um, alpha, Ea, EH, Tlow, ChlCm to T and I; step 2 fits KtNO3/KtNO3o to N; step 3 KtP/KtPo to P.
Output: fit_lab.json (parameters, constraint table) and curves.csv (model curves for the plots).
"""
import os, sys, json
import numpy as np
from scipy.optimize import least_squares
_h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_h, os.path.dirname(_h)]
import klab
from lab import Lab

I = lambda u: u / 4.57 * 0.5     # light-period irradiance (umol m-2 s-1, 12:12) -> daily mean PAR (W m-2)
S0 = 25.
MU25 = 0.73


def lab(p):
    return Lab(klab.build(params=p))


def mu(L, **kw):
    kw.setdefault('S', S0); kw.setdefault('T', 25.); kw.setdefault('PAR', I(200.))
    return klab.growth(L, **kw)[0]


TI = [  # (label, kwargs, target, sd)
    ('T 5', dict(T=5.), 0.0, 0.10), ('T 10', dict(T=10.), 0.10, 0.08), ('T 25', dict(T=25.), MU25, 0.03),
    ('T 30', dict(T=30.), 0.35, 0.15),
    ('I 10', dict(PAR=I(10.)), 0.0, 0.05), ('I 110', dict(PAR=I(110.)), 0.9 * MU25, 0.05),
    ('I 400', dict(PAR=I(400.)), MU25, 0.05)]
P1 = ['Um', 'alpha', 'Ea', 'EH', 'Tlow', 'ChlCm']
X1 = np.array([0.8, 5e-6, 0.7, 10., 12., 0.03]); LO1 = [0.4, 1e-7, 0.2, 2., 5., 0.01]; HI1 = [2.5, 5e-5, 1.5, 30., 20., 0.08]
LOG1 = [False, True, False, False, False, False]


def unpack(x, names, logs):
    return {n: float(10 ** v if lg else v) for n, v, lg in zip(names, x, logs)}


def res_TI(x, fixed):
    p = dict(fixed); p.update(unpack(x, P1, LOG1)); L = lab(p)
    return np.array([(mu(L, **kw) - t) / sd for _, kw, t, sd in TI])


def fit(fun, x0, lo, hi, logs, fixed):
    x0 = np.array([np.log10(v) if lg else v for v, lg in zip(x0, logs)])
    lo = [np.log10(v) if lg else v for v, lg in zip(lo, logs)]; hi = [np.log10(v) if lg else v for v, lg in zip(hi, logs)]
    return least_squares(fun, x0, bounds=(lo, hi), args=(fixed,), diff_step=0.02, max_nfev=200)


def half(L, key, x, ref):
    return (mu(L, **{key: x, **({'N4n': 0.} if key == 'N3n' else {})}) / ref) - 0.5


if __name__ == '__main__':
    fixed = {'Topt': 25.}
    if '--reuse' in sys.argv:      # keep the step-1 parameters of the last run
        old = json.load(open(os.path.join(_h, 'fit_lab.json')))['params']; fixed.update({k: old[k] for k in P1})
    else:
        r1 = fit(res_TI, X1, LO1, HI1, LOG1, fixed); fixed.update(unpack(r1.x, P1, LOG1))
        print('step 1', {k: round(v, 8) for k, v in fixed.items()}, 'cost', round(r1.cost, 3))
    # steps 2-3: one-parameter fits (bounded, log scale) to the Monod curves mu/mu_max = x/(Ks + x) at 5 concentrations
    # (the response of the DRAMA quota model is flat then steep, so gradient least squares stalls)
    from scipy.optimize import minimize_scalar
    def monod_fit(key, xs, Ks, setp, lo, hi):
        def cost(lk):
            p = dict(fixed); p.update(setp(10 ** lk)); L = lab(p); ref = mu(L)
            extra = {'N4n': 0.} if key == 'N3n' else {}
            return sum((mu(L, **{key: x}, **extra) / ref - x / (Ks + x)) ** 2 for x in xs)
        r = minimize_scalar(cost, bounds=(np.log10(lo), np.log10(hi)), method='bounded', options=dict(xatol=0.01))
        return setp(float(10 ** r.x)), float(r.fun)
    pN, cN = monod_fit('N3n', (0.2, 0.4, 0.68, 1.4, 3.), 0.68, lambda k: dict(KtNO3=k, KtNO3o=k * 3 / 11), 2., 200.)
    fixed.update(pN)
    pP, cP = monod_fit('N1p', (0.04, 0.08, 0.145, 0.3, 0.6), 0.145, lambda k: dict(KtP=k, KtPo=k / 4.5), 2., 500.)
    fixed.update(pP)
    print('N cost', round(cN, 3), 'P cost', round(cP, 3))
    print('fitted', {k: round(v, 8) for k, v in fixed.items()})
    L = lab(fixed); ref = mu(L)
    table = [dict(constraint=n, target=t, sd=sd, model=round(mu(L, **kw), 3)) for n, kw, t, sd in TI]
    table += [dict(constraint='NO3 0.68 uM (mu/mu_max)', target=0.5, sd=0.05,
                   model=round(mu(L, N3n=0.68, N4n=0.) / ref, 3)),
              dict(constraint='PO4 0.145 uM (mu/mu_max)', target=0.5, sd=0.05, model=round(mu(L, N1p=0.145) / ref, 3))]
    for r in table: print(r)
    json.dump(dict(params=fixed, constraints=table), open(os.path.join(_h, 'fit_lab.json'), 'w'), indent=1)
    # curves
    rows = []
    for T in range(2, 33): rows.append(('T', T, mu(L, T=float(T))))
    for u in (2, 5, 10, 15, 20, 30, 50, 75, 110, 150, 200, 300, 400, 600): rows.append(('I_umol', u, mu(L, PAR=I(u))))
    for S in (5, 9, 12, 15, 20, 25, 28, 30, 32, 34, 35, 36, 38): rows.append(('S', S, mu(L, S=float(S))))
    for n in (0.05, 0.1, 0.2, 0.4, 0.68, 1.4, 3, 5, 10, 20): rows.append(('NO3_uM', n, mu(L, N3n=n, N4n=0.)))
    for q in (0.01, 0.02, 0.04, 0.08, 0.145, 0.2, 0.3, 0.6, 1): rows.append(('PO4_uM', q, mu(L, N1p=q)))
    # L4-like conditions (35 psu, 15 C) with and without prey (P5 Synechococcus, B1 bacteria; mg C m-3), low light
    for prey in (0, 10, 30, 100):
        for u in (10, 30, 100):
            rows.append((f'L4_15C_prey{prey}', u, mu(L, T=15., S=35., PAR=I(u), N3n=0.5, N4n=0.1, N1p=0.05,
                                                       preyS=prey, preyB=prey)))
    with open(os.path.join(_h, 'curves.csv'), 'w') as f:
        f.write('series,x,mu\n'); [f.write(f'{a},{b},{c:.4f}\n') for a, b, c in rows]
