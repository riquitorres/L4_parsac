"""Fit the growth parameters of one phytoplankton group to the L4 blooms it dominates, in the 0-D box (box.py).

Bloom windows: the peaks found in the 2025 analysis (2024-ARF/data/peaks_L4_biomass.py -> may_peaks.json,
summer_peaks.json; copied to data/2025/), restricted to the forcing period (2002-2019):
  P11  spring (may_peaks) peaks dominated by DIATOMS                      obs: total diatoms (DIATOMS.dat)
  P12  summer (summer_peaks) peaks dominated by DIATOMS                   obs: total diatoms
  P5   Synechococcus, one window per year 2009-2019 from the spring minimum to the summer/autumn maximum + 14 d
       (flow cytometry, setups/L4/obs_p5.dat from tools/make_obs_afc.py)
  P41  summer peaks of phototrophic dinoflagellates (Karenia, Tripos,     obs: dino_phototroph.dat
       Scrippsiella, Prorocentrum, Ceratium; heterotrophs excluded)
Total diatoms, not the 2025 winter/summer split: that split (temperature preference per species) puts 85 % of
diatom carbon, spring blooms included, in "summer diatoms" (diat_summer_phototroph).
Window: from max(start of growth, peak - DAYS_BEFORE) to peak + DAYS_AFTER; the box starts from the observed
biomass at the first sample (floor 0.05 mg C m-3).

Fitted (least squares on log10(C + 0.1), all windows of the group together): Um, alpha, Topt and a linear loss rate
(d-1, the grazing/mixing/sinking the box lacks), in log space except Topt. Reported: the best set, its cost
against the 1-D variant's own values (loss refitted alone), and the parameter correlations from the Jacobian
(|r| > 0.9 = the windows do not separate the two).

Usage (repository root):  python tools/bloom_lab/fit.py --group P11 [--variant v1_2025best] [--light PARml]
  -> results/bloom_lab/fit_<group>_<light>.json, fit_<group>_<light>.png
"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd, yaml
from scipy.optimize import least_squares
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

from box import Box, ROOT

DAYS_BEFORE, DAYS_AFTER = 45, 14
PHOTO_DINO = ("Karenia", "Tripos", "Scrippsiella", "Prorocentrum", "Ceratium", "Lingulodinium", "Alexandrium")
OBS = {"P11": "DIATOMS.dat", "P12": "DIATOMS.dat", "P41": "dino_phototroph.dat", "P5": "setups/L4/obs_p5.dat"}
FREE = {  # name: (log?, lower, upper)
    "Um": (True, 0.2, 4.0), "alpha": (True, 1e-6, 1e-4), "Topt": (False, 2., 30.), "loss": (True, 0.005, 1.0)}
MIN = 0.1


def read2025(name):
    path = ROOT / name if "/" in name else ROOT / "data/2025/obs" / name
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    return pd.Series([float(r[2]) for r in rows], index=pd.to_datetime([r[0] + " " + r[1] for r in rows])).sort_index()


def windows(group, first="2002-02-01", last="2019-12-01"):
    if group == "P5":
        return syn_windows(first, last)
    src = "may_peaks.json" if group == "P11" else "summer_peaks.json"
    d = json.load(open(ROOT / "data/2025" / src))
    out = []
    for s, p, g, sp in zip(d["Start_date"], d["Peak_date"], d["Group"], d["Species"]):
        p, s = pd.Timestamp(p), pd.Timestamp(s)
        if not (pd.Timestamp(first) <= p <= pd.Timestamp(last)):
            continue
        ok = (g == "DIATOMS") if group in ("P11", "P12") else (g == "DINOFLAGELLATES" and str(sp).startswith(PHOTO_DINO))
        if ok:
            out.append((max(s, p - pd.Timedelta(days=DAYS_BEFORE)), p, p + pd.Timedelta(days=DAYS_AFTER), str(sp)))
    return out


def syn_windows(first, last, min_obs=10):
    """P5: one window per year of the flow-cytometry record (tools/make_obs_afc.py): from the lowest Synechococcus C
    between April and July (the spring minimum) to 14 days after the year's maximum (June-November)."""
    s = read2025(OBS["P5"])
    out = []
    for y in range(pd.Timestamp(first).year, pd.Timestamp(last).year + 1):
        v = s[f"{y}-06-01":f"{y}-11-30"]
        if len(v) < 5:
            continue
        tp = v.idxmax()
        m = s[f"{y}-04-01":min(tp, pd.Timestamp(f"{y}-07-31"))]
        if len(m) == 0:
            continue
        t0 = m.idxmin()
        if len(s[t0:tp + pd.Timedelta(days=DAYS_AFTER)]) >= min_obs:
            out.append((t0, tp, tp + pd.Timedelta(days=DAYS_AFTER), "Synechococcus"))
    return out


class Problem:
    def __init__(self, variant, group, light):
        self.variant, self.group, self.light = variant, group, light
        self.F = pd.read_csv(ROOT / f"results/bloom_lab/forcing_{variant}.csv", parse_dates=["time"], index_col="time")
        self.obs = read2025(OBS[group])
        self.win = []
        for t0, tp, t1, sp in windows(group):
            o = self.obs[t0:t1]
            if len(o) >= 3:
                self.win.append((o.index[0].normalize(), tp, t1, sp, o))
        self.base = yaml.safe_load(open(ROOT / f"setups/L4/fabm_{variant}.yaml"))["instances"][group]["parameters"]
        self.names = list(FREE)

    def to_x(self, p):
        return np.array([np.log10(p[k]) if FREE[k][0] else p[k] for k in self.names])

    def to_p(self, x):
        return {k: (10 ** v if FREE[k][0] else v) for k, v in zip(self.names, x)}

    def bounds(self):
        lo = [np.log10(FREE[k][1]) if FREE[k][0] else FREE[k][1] for k in self.names]
        hi = [np.log10(FREE[k][2]) if FREE[k][0] else FREE[k][2] for k in self.names]
        return lo, hi

    def simulate(self, p):
        params = {k: v for k, v in p.items() if k != "loss"}
        box = Box(self.variant, self.group, self.F, light=self.light, params=params)
        sims = []
        for t0, tp, t1, sp, o in self.win:
            sims.append(box.run(t0, t1, c0=max(o.iloc[0], 0.05), loss=p["loss"]))
        return sims

    def residuals(self, x):
        sims = self.simulate(self.to_p(x))
        r = []
        for (t0, tp, t1, sp, o), s in zip(self.win, sims):
            m = np.interp(o.index.normalize().values.astype("int64"), s.index.values.astype("int64"), s.values)
            m = np.where(np.isfinite(m), m, 1e6)
            r.append(np.log10(np.maximum(m, 0) + MIN) - np.log10(o.values + MIN))
        return np.concatenate(r)


def correlations(J):
    try:
        C = np.linalg.pinv(J.T @ J)
        sd = np.sqrt(np.abs(np.diag(C)))
        return C / np.outer(sd, sd), sd
    except np.linalg.LinAlgError:
        return None, None


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--group", required=True, choices=sorted(OBS))
    a.add_argument("--variant", default="v1_2025best")
    a.add_argument("--light", default="PARml", choices=["PARml", "PAR10"])
    a.add_argument("--starts", type=int, default=3, help="random starts besides the variant's values")
    p = a.parse_args()
    P = Problem(p.variant, p.group, p.light)
    print(f"{p.group}: {len(P.win)} bloom windows: " + "; ".join(f"{w[1]:%Y-%m-%d} {w[3]}" for w in P.win), flush=True)
    lo, hi = P.bounds()
    # the variant's own values, loss fitted alone
    pv = {k: float(P.base[k]) for k in ("Um", "alpha", "Topt")}
    xv = P.to_x({**pv, "loss": 0.1})
    rl = least_squares(lambda xl: P.residuals(np.r_[xv[:3], xl]), xv[3:], bounds=(lo[3:], hi[3:]), diff_step=0.05)
    cost_variant = 2 * rl.cost
    print(f"  variant values {pv}, loss {10**rl.x[0]:.3f} d-1: cost {cost_variant:.2f}", flush=True)
    rng = np.random.default_rng(1)
    starts = [np.r_[xv[:3], rl.x]] + [rng.uniform(lo, hi) for _ in range(p.starts)]
    best = None
    for i, x0 in enumerate(starts):
        x0 = np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
        r = least_squares(P.residuals, x0, bounds=(lo, hi), diff_step=0.05, max_nfev=150)
        print(f"  start {i}: cost {2*r.cost:.2f} " + ", ".join(f"{k} {v:.4g}" for k, v in P.to_p(r.x).items()), flush=True)
        if best is None or r.cost < best.cost:
            best = r
    pb = P.to_p(best.x)
    R, sd = correlations(best.jac)
    res = dict(group=p.group, variant=p.variant, light=p.light, n_windows=len(P.win), n_obs=int(len(best.fun)),
               windows=[(str(w[1].date()), w[3]) for w in P.win], best=pb, cost=2 * best.cost,
               variant_values=pv, variant_loss=10 ** rl.x[0], variant_cost=cost_variant,
               sd_transformed=dict(zip(P.names, map(float, sd))) if sd is not None else None,
               correlations={f"{P.names[i]}~{P.names[j]}": float(R[i, j]) for i in range(4) for j in range(i + 1, 4)}
               if R is not None else None)
    out = ROOT / "results/bloom_lab" / f"fit_{p.group}_{p.light}"
    json.dump(res, open(f"{out}.json", "w"), indent=1, default=str)
    print(json.dumps({k: res[k] for k in ("best", "cost", "variant_cost", "correlations")}, indent=1, default=str))
    # figure: every window, observations, variant values, best fit
    sv = P.simulate({**pv, "loss": 10 ** rl.x[0]}); sb = P.simulate(pb)
    n = len(P.win); nc = 4; nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4 * nc, 2.8 * nr), squeeze=False)
    for ax, w, a_, b_ in zip(axs.flat, P.win, sv, sb):
        ax.plot(a_.index, a_.values, color="#9c9c9c", lw=1.3, label=f"{p.variant} values")
        ax.plot(b_.index, b_.values, color="#257de0", lw=1.6, label="0-D fit")
        ax.plot(w[4].index, w[4].values, "o", color="#f47230", ms=4, label="obs")
        ax.set_yscale("log"); ax.set_ylim(0.03, max(300, w[4].max() * 3))
        ax.set_title(f"{w[1]:%Y-%m-%d} {w[3][:28]}", fontsize=8.5, loc="left", color="#3d3d3d")
        ax.tick_params(labelsize=7); ax.xaxis.set_major_locator(matplotlib.dates.AutoDateLocator(maxticks=4))
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    for ax in list(axs.flat)[n:]: ax.axis("off")
    axs.flat[0].legend(fontsize=7, frameon=False)
    fig.suptitle(f"{p.group} bloom windows (0-D, {p.light}): fit " + ", ".join(f"{k} {v:.3g}" for k, v in pb.items())
                 + f"  (cost {2*best.cost:.1f}; {p.variant} values {cost_variant:.1f})", fontsize=9.5)
    fig.tight_layout(); fig.savefig(f"{out}.png", dpi=105)
    print(f"{out}.png")
