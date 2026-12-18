"""Thermal response from the L4 time series (2026-12-18).
Biomass against temperature mixes the temperature effect with season (light, nutrients, grazing). Instead:
  r = ln(B(t2)/B(t1)) / (t2 - t1) between consecutive samples 3-14 d apart (net growth rate, d-1), T = mean 10 m
  temperature over the interval (setups/L4/temp_prof_2002_2020, interpolated in time).
Net growth = gross growth - losses, and is limited by light/nutrients most of the time; the UPPER envelope of r
against T (intervals where growth was least limited) is the estimate of the temperature cap of growth, as in the
Eppley-curve literature (Eppley 1972; Bissinger et al. 2008; Thomas et al. 2012 for realised niches).
Fit: DRAMA's T curve (DRAMA_utils.F90 get_treg; Ea, EH, EL, Tlow, Topt) times a level, by quantile (pinball)
regression at tau = 0.9 and 0.95; plus binned 1 degC quantiles. Also the biomass-weighted temperature (realised niche).
Output: results/thermal/<group>_netgrowth_T.png, results/thermal/summary.csv
Usage: python tools/thermal/net_growth_vs_T.py
"""
from pathlib import Path
import numpy as np, pandas as pd
def days(x):
    return (pd.DatetimeIndex(x) - pd.Timestamp("2000-01-01")) / pd.Timedelta(days=1)


import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]; SET = ROOT / "setups/L4"; OUT = ROOT / "results/thermal"; OUT.mkdir(parents=True, exist_ok=True)
BK = 8.617e-5
GROUPS = {"P11 cold diatoms": "obs_p11.dat", "P12 warm diatoms": "obs_p12.dat", "P41 dinoflagellates": "obs_p41_nokarenia.dat",
          "M1 Karenia": "obs_m1.dat", "P5 Synechococcus": "obs_p5.dat", "P2 nanoflagellates": "obs_p2.dat"}


def read_obs(f):
    t, v = [], []
    for l in open(SET / f):
        if l[:1].isdigit():
            p = l.split(); t.append(" ".join(p[:2])); v.append(float(p[2]))
    return pd.Series(v, index=pd.to_datetime(t)).groupby(level=0).mean()


def read_temp10():
    t, v = [], []
    with open(SET / "temp_prof_2002_2020") as f:
        while True:
            h = f.readline()
            if not h:
                break
            p = h.split()
            if len(p) < 3:
                continue
            n = int(p[2]); prof = np.array([list(map(float, f.readline().split())) for _ in range(n)])
            z, T = -prof[:, 0], prof[:, 1]; o = np.argsort(z)
            t.append(pd.Timestamp(p[0] + " " + p[1])); v.append(np.interp(10, z[o], T[o]))
    return pd.Series(v, index=t).groupby(level=0).mean()


def treg(T, Topt, Tlow, Ea=0.1, EH=5, EL=-10):
    TK, TKo, TKL = T + 273.15, Topt + 273.15, Tlow + 273.15
    ATK = 1 / (np.exp(-Ea / (BK * TKo)) / (1 + Ea / (EH - Ea) * (1 + np.exp((EL / BK) * (1 / TKL - 1 / TKo)))))
    return ATK * np.exp(-Ea / (BK * TK)) / (1 + Ea / (EH - Ea) * (np.exp((EH / BK) * (1 / TKo - 1 / TK)) + np.exp((EL / BK) * (1 / TKL - 1 / TK))))


def pinball(res, tau):
    return np.sum(np.maximum(tau * res, (tau - 1) * res))


def fit(T, r, tau):
    """level * treg(T; Topt, Tlow) on the tau-quantile of r; Ea, EH, EL fixed at generic values (EH 5, EL -10)"""
    best = None
    for Topt0 in (10, 14, 18, 24):
        for Tlow0 in (4, 8, 12):
            f = lambda x: pinball(r - x[0] * treg(T, x[1], x[2]), tau) + 1e3 * (max(0, x[2] - x[1] + 0.5))
            o = minimize(f, [0.3, Topt0, Tlow0], method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-3, fatol=1e-4))
            if best is None or o.fun < best.fun:
                best = o
    return best.x


T10 = read_temp10()
rows = []
for name, f in GROUPS.items():
    B = read_obs(f); B = B[(B.index >= "2002") & (B.index < "2021")]
    B = B[B > 0]
    lnB = np.log(B); t = B.index
    dt = np.diff(t.values).astype("timedelta64[h]").astype(float) / 24
    ok = (dt >= 3) & (dt <= 14)
    r = (np.diff(lnB.values) / dt)[ok]
    tm = t[:-1][ok] + pd.to_timedelta(dt[ok] / 2, unit="D")
    Ti = np.interp(days(tm), days(T10.index), T10.values)
    m = np.isfinite(r) & np.isfinite(Ti); r, Ti = r[m], Ti[m]
    Tb = np.interp(days(B.index), days(T10.index), T10.values)
    wT = np.average(Tb, weights=B.values); q = np.quantile(np.repeat(Tb, 1), [0.1, 0.9])
    fits = {tau: fit(Ti, r, tau) for tau in (0.9, 0.95)}
    bins = np.arange(np.floor(Ti.min()), np.ceil(Ti.max()) + 1)
    bc, b90 = [], []
    for a, b in zip(bins[:-1], bins[1:]):
        s = r[(Ti >= a) & (Ti < b)]
        if len(s) >= 15:
            bc.append((a + b) / 2); b90.append(np.quantile(s, 0.9))
    imax = int(np.argmax(b90)) if b90 else -1
    rows.append(dict(group=name, n_intervals=len(r), T_range=f"{Ti.min():.1f}-{Ti.max():.1f}",
                     biomass_weighted_T=round(wT, 1),
                     bin90_peak_T=bc[imax] if b90 else np.nan, bin90_peak_r=round(b90[imax], 3) if b90 else np.nan,
                     fit90_Topt=round(fits[0.9][1], 1), fit90_Tlow=round(fits[0.9][2], 1), fit90_level=round(fits[0.9][0], 3),
                     fit95_Topt=round(fits[0.95][1], 1), fit95_Tlow=round(fits[0.95][2], 1), fit95_level=round(fits[0.95][0], 3)))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].scatter(Ti, r, s=6, alpha=0.35, color="0.4", label="intervals 3-14 d")
    ax[0].plot(bc, b90, "o-", color="#c0392b", label="90 % per 1 °C bin")
    Tg = np.linspace(Ti.min() - 1, Ti.max() + 1, 200)
    for tau, c in ((0.9, "#2471a3"), (0.95, "#117a65")):
        x = fits[tau]; ax[0].plot(Tg, x[0] * treg(Tg, x[1], x[2]), color=c, lw=2, label=f"DRAMA curve, q{int(tau*100)}: Topt {x[1]:.1f}")
    ax[0].axhline(0, color="k", lw=0.5); ax[0].set_ylim(np.quantile(r, 0.01), np.quantile(r, 0.995) * 1.15)
    ax[0].set_xlabel("temperature at 10 m (°C)"); ax[0].set_ylabel("net growth rate r (d⁻¹)"); ax[0].set_title(name, fontsize=10)
    ax[0].legend(fontsize=7, frameon=False)
    ax[1].hist(Tb, bins=bins, weights=B.values, color="#7d3c98", alpha=0.7)
    ax[1].hist(Tb, bins=bins, weights=np.full(len(Tb), B.sum() / len(Tb)), histtype="step", color="k", label="sampling (scaled)")
    ax[1].axvline(wT, color="#7d3c98", ls="--"); ax[1].set_xlabel("temperature at 10 m (°C)"); ax[1].set_ylabel("biomass")
    ax[1].set_title(f"biomass by temperature (weighted mean {wT:.1f} °C)", fontsize=10); ax[1].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(OUT / f"{name.split()[0]}_netgrowth_T.png", dpi=110); plt.close(fig)
S = pd.DataFrame(rows); S.to_csv(OUT / "summary.csv", index=False)
print(S.to_string(index=False))
