"""Model run against the calibration targets, one panel per target (log axis where the target is log-scale).

Usage:  python tools/plot_run.py work/v1/L4 [--nc parsac_column.nc] [--out results/figures/v1_prior_L4.png]
"""
import argparse, datetime, sys
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "parsac"))
import targets as T, lnl as L

MODEL, OBS, INK, GRID = "#257de0", "#f47230", "#3d3d3d", "#e3e3e3"   # reference palette slots 1-2

a = argparse.ArgumentParser()
a.add_argument("rundir"); a.add_argument("--nc", default="parsac_column.nc"); a.add_argument("--out", default=None)
a.add_argument("--targets", default=",".join(T.DEFAULT_GROUPS))
p = a.parse_args()
run = Path(p.rundir)
out = Path(p.out or ROOT / "results/figures" / f"{run.parent.name}_{run.name}.png")
tg = [t for t in T.select(p.targets.split(",")) if (run / t[0]).is_file()]
scores = L.lnl(str(run), p.nc, p.targets.split(","))
day0 = datetime.datetime(2018, 1, 1)
to_dt = lambda x: [day0 + datetime.timedelta(days=float(v)) for v in x]

nc_ = 3
fig, axs = plt.subplots(int(np.ceil(len(tg) / nc_)), nc_, figsize=(15, 2.6 * np.ceil(len(tg) / nc_)), sharex=True)
for ax, (obs, expr, kw, g) in zip(axs.flat, tg):
    t, y = L.model_series(str(run / p.nc), expr)
    to, vo, _ = L.read_obs(str(run / obs))
    sel = (to >= t[0]) & (to <= t[-1])
    ax.plot(to_dt(t), y, color=MODEL, lw=1.2, label="model")
    ax.plot(to_dt(to[sel]), vo[sel], "o", ms=3, color=OBS, alpha=.8, label="obs")
    if kw.get("logscale"):
        ax.set_yscale("log"); ax.axhline(kw["minimum"], color=INK, lw=.6, ls=":")
    head = open(run / obs).readline().lstrip("# ").strip()
    ax.set_title(f"{obs[:-4]}  {head}"[:70] + f"\nlnl {scores.get(obs, np.nan):.0f}", fontsize=8.5, color=INK, loc="left")
    ax.grid(color=GRID, lw=.6); ax.tick_params(labelsize=8, colors=INK)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
for ax in list(axs.flat)[len(tg):]:
    ax.axis("off")
axs.flat[0].legend(fontsize=8, frameon=False)
fig.suptitle(f"{run.parent.name} at {run.name}: model (line) vs observations (dots); dotted = target minimum "
             f"(values below it count as it); total lnl {sum(scores.values()):.0f}", fontsize=10, color=INK)
fig.tight_layout()
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=110)
print(out)
