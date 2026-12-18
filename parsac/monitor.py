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
2. --rerun: the best set (and, with --prior, the prior-mean set) is written into a copy of the variant's set-up of
   every calibrated station and run like a parsac evaluation (gotm_spinup.sh, --spinup cycles from restart_init.ncr);
   then, per station (targets differ: E1 has profiles and no microscopy, L4 has the viability/composition targets):
     targets_best_<ST>.png           each single-depth target's model series against its observations
     targets_best_<ST>_profiles.png  stations with depth targets (E1): one row per variable, one column per depth
     groups_10m.csv                  group means at 10 m per station and run (also printed)
   ~4 min per run (8-year L4 run); all runs in parallel.
Stations: from the calibration's config.json ("stations", written by calibrate.py since 2026-12-18), else read from
the results columns (gotm(.../work/<variant>/<ST>)). targets_best.csv and the gain panel are per station and target.

Usage (repository root, on Scylla or a copy of results/):
  python parsac/monitor.py --variant v9 --tag cal7e --rerun                # L4 + E1 calibration: one figure per station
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


def column_station(c):
    """'L4' from 'gotm(/.../work/v9/L4):parsac_column.nc:...'"""
    import re
    m = re.match(r"gotm\((.*?)\):", c)
    return Path(m.group(1)).name if m else "?"


def target_cols(cols):
    """{(station, obs file): column of its lnl}"""
    return {(column_station(c), c.split("=")[-1].replace(":lnl", "")): c for c in cols if c.endswith(":lnl") and "=" in c}


def stations_of(cfg, cols):
    st = cfg.get("stations") or sorted({k[0] for k in target_cols(cols)})
    return [x for x in st if x != "?"] or ["L4"]


STCOL = {"L4": "#3a6ea5", "E1": "#2a9d5c"}


def _gain_bars(ax, tab):
    tab = tab.sort_values("gain")
    y = np.arange(len(tab))
    ax.barh(y, tab.gain, color=np.where(tab.gain >= 0, "#3a6ea5", "#C8383A"))
    ax.set_yticks(y); ax.set_yticklabels([o.replace("obs_", "").replace(".dat", "") for o in tab.target],
                                         fontsize=8 if len(tab) <= 40 else 6)
    ax.axvline(0, color="#888", lw=0.8); ax.grid(alpha=.3, axis="x")
    ax.set_xlabel("lnl gain per target: best − first run (prior means), unweighted")


def plot_convergence(df, out):
    ok = df[~df.failed]
    g = ok.groupby("generation")["lnl"]
    gen = g.max().index
    ntc = len(target_cols(df.columns)) if len({k[0] for k in target_cols(df.columns)}) == 1 else 0
    fig, axs = plt.subplots(1, 3, figsize=(17, max(4.6, 0.13 * ntc)), gridspec_kw=dict(width_ratios=[1.2, 0.8, 1.2]))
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
    tab = pd.DataFrame([dict(station=st, target=obs, first=first[c], best=best[c]) for (st, obs), c in tc.items()])
    tab["gain"] = tab["best"] - tab["first"]
    tab = tab.sort_values(["station", "gain"])
    tab.to_csv(out / "targets_best.csv", index=False)
    ax = axs[2]
    nst = tab.station.nunique()
    if nst == 1:
        _gain_bars(ax, tab)
    else:      # several stations: totals here, per target in targets_gain.png (one panel per station)
        tot = tab.groupby("station")[["first", "best", "gain"]].sum()
        ax.barh(np.arange(len(tot)), tot.gain, color=[STCOL.get(x, "#7d3c98") for x in tot.index])
        ax.set_yticks(np.arange(len(tot))); ax.set_yticklabels([f"{x} ({(tab.station == x).sum()} targets)" for x in tot.index])
        ax.axvline(0, color="#888", lw=0.8); ax.grid(alpha=.3, axis="x")
        ax.set_xlabel("lnl gain per station: best − first run, unweighted (per target: targets_gain.png)")
        g2, a2 = plt.subplots(1, nst, figsize=(5.5 * nst, max(4, 0.16 * tab.groupby("station").size().max() + 1)),
                              squeeze=False)
        for axx, (st, sub) in zip(a2[0], tab.groupby("station")):
            _gain_bars(axx, sub); axx.set_title(f"{st}: total gain {sub.gain.sum():.0f}", fontsize=10)
        g2.tight_layout(); g2.savefig(out / "targets_gain.png", dpi=110); plt.close(g2)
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


def rerun(sets, variant, stations, out, gotm, spinup):
    """Run every set at every station (in parallel). Returns {station: {label: run directory}}."""
    env = dict(os.environ, GOTM_EXE=str(Path(gotm).resolve()), SPINUP_N=str(spinup), SPINUP_RESTART="restart_init.ncr")
    env.pop("GOTM_TIMEOUT", None)
    procs, dirs = [], {}
    for label, values in sets.items():
        prep = V.prepare(variant, stations, work=out / "runs" / label, quiet=True)
        for st, d in prep.items():
            write_set(d, values)
            dirs.setdefault(st, {})[label] = d
            procs.append((st, label, d, subprocess.Popen(["bash", str(HERE / "gotm_spinup.sh"), "--ignore_unknown_config"],
                                                         cwd=d, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)))
            print(f"running the {label} set at {st} ({d}) ...", flush=True)
    for st, label, d, p in procs:
        p.wait()
        print(f"  {st} {label}: {'ok' if p.returncode == 0 else 'FAILED (see ' + str(d) + '/gotm_cycle*.log)'}")
    return {st: {k: d for k, d in v.items() if (d / "parsac_column.nc").is_file()} for st, v in dirs.items()}


COLORS = {"best": "#3a6ea5", "prior": "#9c9c9c"}


def _panel(ax, d0, dirs, scales, scores, obs, expr, kw, g, t0, tlo, thi, title=None):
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
        ax.plot(t0 + pd.to_timedelta(t, "D"), y * (sf or 1), color=COLORS.get(k, "#2a9d5c"), lw=1.1,
                label=f"{k} ({scores[k].get(obs, np.nan):.0f})" + (f" x{sf:.2g}" if sf else ""))
    ax.set_xlim(t0 + pd.to_timedelta(tlo, "D"), t0 + pd.to_timedelta(thi, "D"))
    if kw.get("logscale"): ax.set_yscale("log")
    if kw.get("minimum", 0) >= 1e-3: ax.set_ylim(bottom=kw["minimum"] * 0.5)   # tiny minima (ratios): auto
    ax.set_title(title or (obs.replace("obs_", "").replace(".dat", "") + f"  [{g}]"), fontsize=9, loc="left")
    ax.tick_params(labelsize=7); ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)


def plot_targets(station, dirs, groups, out):
    """Targets of one station: single-depth targets one panel each (targets_best_<ST>.png); depth profiles
    (obs_<v>_<z>m.dat with their 10 m obs_<v>.dat) one row per variable and one column per depth
    (targets_best_<ST>_profiles.png). Only targets whose obs file is in the station's set-up."""
    d0 = next(iter(dirs.values()))
    instances = yaml.safe_load(open(d0 / "fabm.yaml"))["instances"]
    sel = [t for t in T.select(groups, instances=instances) if t[3] != "viab" and (d0 / t[0]).is_file()]
    t0 = pd.Timestamp("2018-01-01")
    scales = {k: {} for k in dirs}          # fitted scale factors: the panels show the model as the lnl compares it
    scores = {k: L.lnl(str(d), "parsac_column.nc", groups, scales=scales[k]) for k, d in dirs.items()}
    tm, _ = L.model_series(str(d0 / "parsac_column.nc"), "time")
    tlo, thi = float(np.min(tm)), float(np.max(tm))
    # depth profiles: stems with at least one *_<z>m file at this station
    stems = {T.profile_stem(t[0]) for t in sel if T.profile_stem(t[0]) and t[0] != f"obs_{T.profile_stem(t[0])}.dat"}
    prof = {stem: sorted([t for t in sel if T.profile_stem(t[0]) == stem], key=lambda t: _depth(t[0])) for stem in stems}
    single = [t for t in sel if T.profile_stem(t[0]) not in stems]
    tot = {k: sum(v.values()) for k, v in scores.items()}
    head = (f"{station}: lnl per target in the legend (parsac formula, no prior, unweighted); station totals: "
            + ", ".join(f"{k} {v:.0f}" for k, v in tot.items()))
    if single:
        ncol = 4; nrow = int(np.ceil(len(single) / ncol))
        fig, axs = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 2.7 * nrow + 0.6), squeeze=False)
        for ax, (obs, expr, kw, g) in zip(axs.flat, single):
            _panel(ax, d0, dirs, scales, scores, obs, expr, kw, g, t0, tlo, thi)
        for ax in axs.flat[len(single):]: ax.set_visible(False)
        fig.suptitle(head, fontsize=9, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(out / f"targets_best_{station}.png", dpi=110); plt.close(fig)
    if prof:
        depths = sorted({_depth(t[0]) for v in prof.values() for t in v})
        fig, axs = plt.subplots(len(prof), len(depths), figsize=(3.6 * len(depths), 2.4 * len(prof) + 0.6),
                                squeeze=False, sharex=True)
        for i, stem in enumerate(sorted(prof)):
            for j, z in enumerate(depths):
                ax = axs[i, j]; t = next((t for t in prof[stem] if _depth(t[0]) == z), None)
                if t is None:
                    ax.set_visible(False); continue
                obs, expr, kw, g = t
                import re
                zz = re.search(r"_(\d+)m\.dat$", obs); zz = zz.group(1) if zz else "10"
                _panel(ax, d0, dirs, scales, scores, obs, expr, kw, g, t0, tlo, thi, title=f"{stem} {zz} m")
        fig.suptitle(head + "; rows: variable, columns: depth", fontsize=9, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.98)); fig.savefig(out / f"targets_best_{station}_profiles.png", dpi=100); plt.close(fig)
    rows = []
    for k, d in dirs.items():
        nc = d / "parsac_column.nc"
        for gname in ["P11", "P12", "P41", "P5", "P2", "M1", "Z1", "Z2", "Z3", "Z4", "B1"]:
            if gname not in instances: continue
            expr = T.AT10(T._csum((gname,)) if gname != "B1" else "B1_c")
            try:
                t, y = L.model_series(str(nc), expr)
            except (KeyError, NameError):
                continue
            rows.append(dict(station=station, run=k, group=gname, mean_10m=float(np.mean(y)), min_10m=float(np.min(y))))
    return rows


def _depth(obs):
    """10 for obs_<v>.dat, z for obs_<v>_<z>m.dat; 0 and 2 m (surface samples of nutrients/chl vs flow cytometry)
    share one column, labelled by the file's own depth"""
    import re
    m = re.search(r"_(\d+)m\.dat$", obs)
    z = float(m.group(1)) if m else 10.0
    return 0.0 if z <= 2 else z


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--variant", required=True); a.add_argument("--tag", default="")
    a.add_argument("--db", default=None, help="results database (default results/calibrate_<variant>[_<tag>].results.db)")
    a.add_argument("--out", default=None)
    a.add_argument("--rerun", action="store_true", help="re-run the best set and plot it against the observations")
    a.add_argument("--prior", action="store_true", help="with --rerun: also run the prior-mean set")
    a.add_argument("--spinup", type=int, default=None, help="cycles (default: the calibration's)")
    a.add_argument("--gotm", default=str(ROOT / "bin/gotm"))
    a.add_argument("--replot", action="store_true", help="with --rerun: redraw from the runs already in <out>/runs")
    a.add_argument("--stations", default=None, help="with --rerun: stations to run (default: those of the calibration)")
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
        stations = p.stations.split(",") if p.stations else stations_of(cfg, df.columns)
        if p.replot:     # figures again from the runs of an earlier --rerun (no GOTM)
            dirs = {st: {k: out / "runs" / k / p.variant / st for k in sets
                         if (out / "runs" / k / p.variant / st / "parsac_column.nc").is_file()} for st in stations}
        else:
            dirs = rerun(sets, p.variant, stations, out, p.gotm, p.spinup or cfg.get("spinup", 1))
        rows = []
        for st, dd in dirs.items():
            if dd:
                rows += plot_targets(st, dd, cfg["targets"].replace("+", ",").split(","), out)
        if rows:
            tab = pd.DataFrame(rows).pivot_table(index=["station", "group"], columns="run", values="mean_10m").round(3)
            print("group means at 10 m (mg C m-3):"); print(tab.to_string()); tab.to_csv(out / "groups_10m.csv")
    print(f"output in {out}")
