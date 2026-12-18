"""Temperature effect with the season removed (2026-12-18). Same light, different years: within each calendar month,
do warmer years have higher net growth or biomass? For each group and season, regress
  (a) net growth r (consecutive samples 3-14 d) on the temperature anomaly from the monthly climatology, and
  (b) log biomass (monthly mean per year) on the monthly temperature anomaly,
both with the monthly means removed. A positive slope in a season means growth is still rising with T there
(Topt above that season's T); a negative slope that T there is past the optimum (or a T-linked loss).
Output: results/thermal/anomaly_slopes.csv.  Usage: python tools/thermal/anomaly_slopes.py"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import net_growth_vs_T as N   # reuses readers (runs that script's figures too)

SEAS = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}


def ols(x, y):
    x, y = np.asarray(x), np.asarray(y); m = np.isfinite(x) & np.isfinite(y); x, y = x[m], y[m]
    if len(x) < 12:
        return np.nan, np.nan, len(x)
    X = np.c_[np.ones(len(x)), x]; b, res, *_ = np.linalg.lstsq(X, y, rcond=None)
    s2 = np.sum((y - X @ b) ** 2) / (len(x) - 2); se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1])
    return b[1], se, len(x)


T10 = N.read_temp10()
Tm = T10.groupby([T10.index.year, T10.index.month]).mean()
Tclim = Tm.groupby(level=1).mean()
rows = []
for name, f in N.GROUPS.items():
    B = N.read_obs(f); B = B[(B.index >= "2002") & (B.index < "2021") & (B > 0)]
    lnB = np.log(B); t = B.index
    dt = np.diff(t.values).astype("timedelta64[h]").astype(float) / 24; ok = (dt >= 3) & (dt <= 14)
    r = pd.Series((np.diff(lnB.values) / dt)[ok], index=(t[:-1][ok] + pd.to_timedelta(dt[ok] / 2, unit="D")))
    Ti = pd.Series(np.interp(N.days(r.index), N.days(T10.index), T10.values), index=r.index)
    d = pd.DataFrame(dict(r=r, T=Ti)); d["m"] = d.index.month
    d["Ta"] = d["T"] - d.groupby("m")["T"].transform("mean"); d["ra"] = d["r"] - d.groupby("m")["r"].transform("mean")
    lb = lnB.groupby([lnB.index.year, lnB.index.month]).mean()
    e = pd.DataFrame(dict(lb=lb, T=Tm.reindex(lb.index))).dropna()
    e["m"] = [k[1] for k in e.index]
    e["Ta"] = e["T"] - e.groupby("m")["T"].transform("mean"); e["la"] = e["lb"] - e.groupby("m")["lb"].transform("mean")
    for s in ("DJF", "MAM", "JJA", "SON"):
        dd = d[d.m.map(SEAS) == s]; ee = e[e.m.map(SEAS) == s]
        b1, s1, n1 = ols(dd.Ta, dd.ra); b2, s2, n2 = ols(ee.Ta, ee.la)
        rows.append(dict(group=name, season=s, T_clim=round(float(Tclim[[k for k, v in SEAS.items() if v == s]].mean()), 1),
                         growth_slope=round(b1, 3), growth_se=round(s1, 3), n_int=n1,
                         logB_slope=round(b2, 3), logB_se=round(s2, 3), n_months=n2))
S = pd.DataFrame(rows); S.to_csv(N.OUT / "anomaly_slopes.csv", index=False)
pd.set_option("display.width", 200); print(S.to_string(index=False))
