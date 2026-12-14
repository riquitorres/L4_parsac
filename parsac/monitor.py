"""Monitor an L4 PARSAC calibration (calibrate.py) while it runs, or after it has finished.
Ported from lake-erie-parsac/parsac/monitor.py (2026-12-13): same convergence and parameter plots; the station plot is
replaced by one panel per calibration target (whatever targets and groups the run used, M1 variants included).

1. Convergence (read-only from the results database; safe while parsac is writing):
     convergence.png      best and median lnl per generation; % failed runs per generation; lnl per target of the
                          first run (prior means) and of the best set so far
     parameters.png       every evaluated value of each parameter (yaml units) against lnl, coloured by generation;
                          best set (red) and prior mean (dashed)
     best_parameters.txt  best set, with the yaml values it writes
     targets_best.csv     lnl per target: first run, best, gain
2. --rerun: the best set (and, with --prior, the prior-mean set) is written into a copy of the variant's set-up and run
   like a parsac evaluation (gotm_spinup.sh, --spinup cycles from restart_init.ncr); then
     targets_best.png     each target's model series (10 m / column mean, as in targets.py) against its observations
     (+ group means at 10 m printed as a table)
   ~4 min per run (8-year L4 run); both runs in parallel with --prior.

Usage (repository root, on Scylla or a copy of results/):
  python parsac/monitor.py --variant v5 --tag cal1                      # convergence only (seconds)
  python parsac/monitor.py --variant v5 --tag cal1 --rerun --prior      # + best and prior runs against the obs
Output: results/monitor_<variant>_<tag>/
"""
import argparse, json, os, subprocess
from pathlib import Path

import numpy as np, pandas as pd, yaml
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

import calibrate as cal
import catalogue as C
import variants as V
import targets as T
import lnl as L

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PARAMS = {}   # {name: catalogue.Par}, from the calibration's config.json


# ------------------------------------------------------------------ database
def read_db(db, popfactor):
    import sqlite3
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True, timeout=30)
    df = pd.read_sql("SELECT * FROM results", con)
    con.close()
    exc = df["exception"] if "exception" in df else pd.Series(None, index=df.index)
    df["cancelled"] = exc.astype(str).str.contains("Cancelled")
    df = df[~df.cancelled].copy()                       # members cancelled at a chunk pause are run again later
    df["failed"] = exc.reindex(df.index).notna() | ~np.isfinite(df["lnl"].astype(float))
    if "generation" not in df or df["generation"].isna().all():
        npop = int(popfactor * len(PARAMS))
        df["generation"] = np.maximum((np.arange(len(df)) - 1) // npop, -1)
    df["generation"] = df["generation"].fillna(-1).astype(int)
    return df


def yaml_values(row):
    """Free (master) values of a results row -> {name: yaml value}."""
    out = {}
    for name, par in PARAMS.items():
        free, _, _, back = cal.prior(par)
        out[name] = float(back(row[free]))
    return out


def target_cols(cols):
    """{obs file: column of its lnl}"""
    return {c.split("=")[-1].replace(":lnl", ""): c for c in cols if c.endswith(":lnl") and "=" in c}


def plot_convergence(df, out):
    ok = df[~df.failed]
    g = ok.groupby("generation")["lnl"]
    gen = g.max().index
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.6), gridspec_kw=dict(width_ratios=[1.2, 0.8, 1.2]))
    ax = axs[0]
    ax.plot(gen, g.max().cummax(), "k-", lw=2, label="best so far")
    ax.plot(gen, g.max(), "o-", color="#3a6ea5", ms=4, label="best in generation")
    ax.plot(gen, g.median(), "s--", color="#999", ms=3, label="median in generation")
    ax.set_xlabel("generation (0 = initial population)"); ax.set_ylabel("log-likelihood (+ log prior)")
    lo = np.nanpercentile(ok.lnl, 10) if len(ok) > 10 else ok.lnl.min()
    ax.set_ylim(lo, ok.lnl.max() + 0.05 * abs(ok.lnl.max() - lo) + 1); ax.legend(fontsize=8); ax.grid(alpha=.3)
    ax.set_title(f"{len(df)} evaluations, {int(df.failed.sum())} failed")
    ax = axs[1]
    fails = df.groupby("generation").failed.mean()
    ax.bar(fails.index, fails.values * 100, color="#C8383A"); ax.set_ylabel("% failed runs"); ax.set_xlabel("generation")
    ax.grid(alpha=.3)
    best = ok.loc[ok.lnl.idxmax()]
    first = ok.sort_values("id").iloc[0]
    tc = target_cols(df.columns)
    tab = pd.DataFrame({"first": {k: first[c] for k, c in tc.items()}, "best": {k: best[c] for k, c in tc.items()}})
    tab["gain"] = tab["best"] - tab["first"]
    tab = tab.sort_values("gain")
    tab.to_csv(out / "targets_best.csv")
    ax = axs[2]
    y = np.arange(len(tab))
    ax.barh(y, tab.gain, color=np.where(tab.gain >= 0, "#3a6ea5", "#C8383A"))
    ax.set_yticks(y); ax.set_yticklabels([s.replace("obs_", "").replace(".dat", "") for s in tab.index], fontsize=8)
    ax.axvline(0, color="#888", lw=0.8); ax.grid(alpha=.3, axis="x")
    ax.set_xlabel("lnl gain per target: best − first run (prior means), unweighted")
    fig.tight_layout(); fig.savefig(out / "convergence.png", dpi=110); plt.close(fig)
    return best, first


def plot_parameters(df, best, out):
    ok = df[~df.failed].copy()
    vals = pd.DataFrame([yaml_values(r) for _, r in ok.iterrows()], index=ok.index)
    bv = yaml_values(best)
    n = len(PARAMS); ncol = 6 if n > 16 else 4
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(4 * ncol, 2.4 * nrow + 1), squeeze=False)
    lo = np.nanpercentile(ok.lnl, 10) if len(ok) > 10 else ok.lnl.min()
    sc = None
    for ax, (name, par) in zip(axs.flat, PARAMS.items()):
        sc = ax.scatter(vals[name], ok.lnl, c=ok.generation, s=8, cmap="viridis")
        ax.axvline(par.mean, color="#888", ls="--", lw=1); ax.axvline(bv[name], color="#C8383A", lw=1.5)
        ax.set_xlim(par.lo, par.hi); ax.set_ylim(lo, ok.lnl.max() + 1)
        if par.log: ax.set_xscale("log")
        ax.set_title(f"{name}  best {bv[name]:.3g} (prior {par.mean:.3g})", fontsize=9); ax.grid(alpha=.3)
    for ax in axs.flat[n:]: ax.set_visible(False)
    if sc is not None: fig.colorbar(sc, ax=axs, shrink=0.6, label="generation")
    fig.savefig(out / "parameters.png", dpi=110, bbox_inches="tight"); plt.close(fig)
    with open(out / "best_parameters.txt", "w") as f:
        f.write(f"# best lnl {best.lnl:.3f}, generation {best.generation}, results row id {best.id}\n")
        for name, v in bv.items():
            par = PARAMS[name]
            yv = ", ".join(f"{k.split('/')[1]}/{k.split('/')[3]} {x:.6g}" for k, x in par.to_yaml(v).items())
            f.write(f"{name}\t{v:.6g}\t(prior mean {par.mean:.6g})\t{yv}\n")
    return bv


# ------------------------------------------------------------------ re-run
def write_set(d, values):
    """Write {name: yaml value} into d/fabm.yaml (via the catalogue paths; comments are not kept)."""
    y = yaml.safe_load(open(d / "fabm.yaml"))
    for name, v in values.items():
        for path, yv in PARAMS[name].to_yaml(v).items():
            _, inst, _, par = path.split("/")
            pars = y["instances"][inst]["parameters"]
            key = next((k for k in pars if k.lower() == par.lower()), par)
            pars[key] = float(yv)
    yaml.safe_dump(y, open(d / "fabm.yaml", "w"), sort_keys=False)


def rerun(sets, variant, out, gotm, spinup):
    env = dict(os.environ, GOTM_EXE=str(Path(gotm).resolve()), SPINUP_N=str(spinup), SPINUP_RESTART="restart_init.ncr")
    env.pop("GOTM_TIMEOUT", None)
    procs, dirs = [], {}
    for label, values in sets.items():
        d = V.prepare(variant, ["L4"], work=out / "runs" / label, quiet=True)["L4"]
        write_set(d, values)
        dirs[label] = d
        procs.append((label, subprocess.Popen(["bash", str(HERE / "gotm_spinup.sh"), "--ignore_unknown_config"], cwd=d,
                                              env=env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)))
        print(f"running the {label} set ({d}) ...", flush=True)
    for label, p in procs:
        p.wait()
        print(f"  {label}: {'ok' if p.returncode == 0 else 'FAILED (see ' + str(dirs[label]) + '/gotm_cycle*.log)'}")
    return {k: d for k, d in dirs.items() if (d / "parsac_column.nc").is_file()}


def plot_targets(dirs, groups, out):
    """One panel per target: model (each run) against the observations."""
    d0 = next(iter(dirs.values()))
    instances = yaml.safe_load(open(d0 / "fabm.yaml"))["instances"]
    sel = [t for t in T.select(groups, instances=instances) if t[3] != "viab"]
    t0 = pd.Timestamp("2018-01-01")
    ncol = 4; nrow = int(np.ceil(len(sel) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 2.7 * nrow + 0.6), squeeze=False)
    colors = {"best": "#3a6ea5", "prior": "#9c9c9c"}
    scales = {k: {} for k in dirs}          # fitted scale factors: the panels show the model as the lnl compares it
    scores = {k: L.lnl(str(d), "parsac_column.nc", groups, scales=scales[k]) for k, d in dirs.items()}
    # model period (first run): observations outside it are not used by the lnl, so they are not plotted
    tm, _ = L.model_series(str(d0 / "parsac_column.nc"), "time")
    tlo, thi = float(np.min(tm)), float(np.max(tm))
    for ax, (obs, expr, kw, g) in zip(axs.flat, sel):
        f = d0 / obs
        if f.is_file():
            to, vo, _ = L.read_obs(str(f))
            to, vo = np.asarray(to), np.asarray(vo); inside = (to >= tlo) & (to <= thi)
            ax.plot(t0 + pd.to_timedelta(to[inside], "D"), vo[inside], "o", color="#f47230", ms=2.5, mec="none",
                    label=f"obs ({inside.sum()})", zorder=3)
        for k, d in dirs.items():
            try:
                t, y = L.model_series(str(d / "parsac_column.nc"), expr)
            except (KeyError, NameError):
                continue
            sf = scales[k].get(obs)
            ax.plot(t0 + pd.to_timedelta(t, "D"), y * (sf or 1), color=colors.get(k, "#2a9d5c"), lw=1.1,
                    label=f"{k} ({scores[k].get(obs, np.nan):.0f})" + (f" x{sf:.2g}" if sf else ""))
        ax.set_xlim(t0 + pd.to_timedelta(tlo, "D"), t0 + pd.to_timedelta(thi, "D"))
        if kw.get("logscale"): ax.set_yscale("log")
        if kw.get("minimum", 0) >= 1e-3: ax.set_ylim(bottom=kw["minimum"] * 0.5)   # tiny minima (ratios): auto
        ax.set_title(obs.replace("obs_", "").replace(".dat", "") + f"  [{g}]", fontsize=9, loc="left")
        ax.tick_params(labelsize=7); ax.legend(fontsize=6.5, frameon=False, loc="upper left")
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    for ax in axs.flat[len(sel):]: ax.set_visible(False)
    tot = {k: sum(v.values()) for k, v in scores.items()}
    fig.suptitle("lnl per target in the legend (parsac formula, no prior, unweighted); totals: "
                 + ", ".join(f"{k} {v:.0f}" for k, v in tot.items()), fontsize=9, x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(out / "targets_best.png", dpi=110); plt.close(fig)
    rows = []
    for k, d in dirs.items():
        nc = d / "parsac_column.nc"
        for gname in ["P11", "P12", "P41", "P5", "M1", "Z1", "Z2", "Z3", "Z4", "B1"]:
            if gname not in instances: continue
            expr = T.AT10(T._csum((gname,)) if gname != "B1" else "B1_c")
            try:
                t, y = L.model_series(str(nc), expr)
            except (KeyError, NameError):
                continue
            rows.append(dict(run=k, group=gname, mean_10m=float(np.mean(y)), min_10m=float(np.min(y))))
    if rows:
        tab = pd.DataFrame(rows).pivot(index="group", columns="run", values="mean_10m").round(3)
        print("group means at 10 m (mg C m-3):"); print(tab.to_string()); tab.to_csv(out / "groups_10m.csv")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--variant", required=True); a.add_argument("--tag", default="")
    a.add_argument("--db", default=None, help="results database (default results/calibrate_<variant>[_<tag>].results.db)")
    a.add_argument("--out", default=None)
    a.add_argument("--rerun", action="store_true", help="re-run the best set and plot it against the observations")
    a.add_argument("--prior", action="store_true", help="with --rerun: also run the prior-mean set")
    a.add_argument("--spinup", type=int, default=None, help="cycles (default: the calibration's)")
    a.add_argument("--gotm", default=str(ROOT / "bin/gotm"))
    p = a.parse_args()
    run = p.variant + (f"_{p.tag}" if p.tag else "")
    db = Path(p.db or ROOT / "results" / f"calibrate_{run}.results.db")
    cfgf = db.with_suffix("").with_suffix(".config.json")
    if not cfgf.is_file():
        raise SystemExit(f"{cfgf} not found (written by calibrate.py)")
    cfg = json.loads(cfgf.read_text())
    PARAMS.update(C.load(p.variant, ROOT / "setups/L4" / f"fabm_{p.variant}.yaml", ",".join(cfg["params"]),
                         requires=cfg["targets"].replace("+", ",").split(","), quiet=True,
                         catalogue=cfg.get("catalogue")))
    out = Path(p.out or ROOT / "results" / f"monitor_{run}"); out.mkdir(parents=True, exist_ok=True)
    df = read_db(db, cfg.get("popfactor", 10))
    best, first = plot_convergence(df, out)
    bv = plot_parameters(df, best, out)
    print(f"{len(df)} evaluations, generations {df.generation.min()}..{df.generation.max()}, best lnl {best.lnl:.2f} "
          f"(generation {best.generation}); first run {first.lnl:.2f}")
    for k, v in bv.items(): print(f"  {k:16s} {v:.4g}   (prior {PARAMS[k].mean:.4g})")
    if p.rerun:
        sets = {"best": bv}
        if p.prior: sets["prior"] = {k: par.mean for k, par in PARAMS.items()}
        dirs = rerun(sets, p.variant, out, p.gotm, p.spinup or cfg.get("spinup", 1))
        if dirs: plot_targets(dirs, cfg["targets"].replace("+", ",").split(","), out)
    print(f"output in {out}")
