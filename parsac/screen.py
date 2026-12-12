"""Morris (elementary effects) screening of the candidate parameters against the calibration targets, per variant.

Each parameter set is evaluated exactly as in calibrate.py (all stations, --spinup cycles from the station restart),
and the log-likelihood of every station x target is recorded, plus the total and the diagnostics. Parameters are
sampled uniformly (log-uniformly for log parameters) over their bounds in the catalogue (parameters_v1.csv); the prior plays no
role here.

Output in results/screen_<variant>/:
  mu_star.csv, sigma.csv   Morris mu* and sigma (lnl units per full parameter range) for every output; steps
                           that involve a failed run are left out (fail_frac in summary.csv)
  summary.csv              per parameter: equal-weight score and rank, mu* on the total lnl and rank, per target
                           group the largest mu* relative to the most influential parameter of each target (0-1),
                           failure rate
  screen.png               heat map of relative mu* (parameters x targets, max over stations) + total-lnl bar chart
  selected.txt             parameters passing the selection rule (input for calibrate.py --params)
Runs are kept in the parsac database results/screen_<variant>.results.db; --analyse-only re-does the analysis.

Selection rule: relative mu* (mu* / largest mu* of that station-target) is maxed over stations per target type
(obs file); eq_score = its mean over target types, so every type counts equally (the total lnl is dominated by the
targets with many observations). Selected: the top --n-eq (25) by eq_score plus the top
--per-type (3) of each target type. Review selected.txt before calibrating.

Usage (repository root):
  python parsac/screen.py --variant v1 --params A --r 10 --workers 120     # (k+1) x r = 520 sets of 8 years (~3.5 min)
  python parsac/screen.py --variant v1 --analyse-only
"""
import argparse, asyncio, json, sqlite3
from pathlib import Path

import numpy as np, pandas as pd
import SALib.sample.morris

import calibrate as cal
import targets as T

ROOT = cal.ROOT


def analyse(out, problem, X, rows, labels, groups_of, p):
    # outputs: per station x target lnl, total lnl (targets only), diagnostics
    Y = {}
    for i, r in enumerate(rows):
        if isinstance(r, BaseException) or r is None:
            continue
        for k, v in r.items():
            name = labels.get(k)
            if name is None or not np.isscalar(v):
                continue
            Y.setdefault(name, np.full(len(rows), np.nan))[i] = float(v)
    target_cols = sorted(c for c in Y if not c.split(":")[1].startswith("diag"))
    Y["TOTAL"] = np.sum([Y[c] for c in target_cols], axis=0)
    failed = ~np.isfinite(Y["TOTAL"])
    # elementary effects per trajectory step, in output units per full parameter range; steps touching a failed
    # set are skipped (failures are reported separately per parameter, not turned into effects)
    k = problem["num_vars"]
    lo = np.array([b[0] for b in problem["bounds"]]); hi = np.array([b[1] for b in problem["bounds"]])
    Xr = X.reshape(-1, k + 1, k); F = failed.reshape(-1, k + 1)
    steps, fail_par, n_par = [], np.zeros(k), np.zeros(k)
    for t in range(Xr.shape[0]):
        for s in range(k):
            dx = Xr[t, s + 1] - Xr[t, s]
            j = int(np.flatnonzero(dx)[0])
            n_par[j] += 1
            if F[t, s] or F[t, s + 1]:
                fail_par[j] += 1
                continue
            steps.append((j, t * (k + 1) + s, t * (k + 1) + s + 1, dx[j] / (hi[j] - lo[j])))
    fail_par /= np.maximum(n_par, 1)
    mu, sg = {}, {}
    for c, y in Y.items():
        ee = [[] for _ in range(k)]
        for j, i0, i1, d in steps:
            if np.isfinite(y[i0]) and np.isfinite(y[i1]):
                ee[j].append((y[i1] - y[i0]) / d)
        mu[c] = np.array([np.mean(np.abs(e)) if e else np.nan for e in ee])
        sg[c] = np.array([np.std(e, ddof=1) if len(e) > 1 else np.nan for e in ee])
    names = [n[len("log10_"):] if n.startswith("log10_") else n for n in problem["names"]]   # catalogue names
    MU = pd.DataFrame(mu, index=names); SG = pd.DataFrame(sg, index=names)
    MU.to_csv(out / "mu_star.csv"); SG.to_csv(out / "sigma.csv")
    rel = (MU / MU.max(axis=0)).fillna(0)
    # targets: collapse stations -> obs file (max over stations)
    tcols = [c for c in MU.columns if c != "TOTAL" and ":diag" not in c]
    by_obs = rel[tcols].T.groupby(lambda c: c.split(":")[1]).max().T
    summ = pd.DataFrame(index=names)
    summ["mu_total"] = MU["TOTAL"]; summ["rel_total"] = rel["TOTAL"]
    summ["rank_total"] = summ.mu_total.rank(ascending=False).astype(int)
    for g in sorted(set(groups_of.values())):
        cols = [o for o in by_obs.columns if groups_of.get(o) == g]
        if cols:
            summ[f"rel_{g}"] = by_obs[cols].max(axis=1)
    summ["rel_max"] = by_obs.max(axis=1)
    summ["top_target"] = by_obs.idxmax(axis=1)
    # equal weight per target type: the total lnl is dominated by targets with many observations (satellite chl)
    summ["eq_score"] = by_obs.mean(axis=1)
    summ["rank_eq"] = summ.eq_score.rank(ascending=False).astype(int)
    summ["fail_frac"] = fail_par
    summ = summ.sort_values("eq_score", ascending=False)
    summ.round(4).to_csv(out / "summary.csv")
    # selection: top --n-eq by eq_score, plus the top --per-type parameters of every target type
    why = {n: f"eq rank {summ.rank_eq[n]}" for n in summ.index[:p.n_eq]}
    for o in by_obs.columns:
        for n in by_obs[o].sort_values(ascending=False).index[:p.per_type]:
            if by_obs.at[n, o] > 0:
                why.setdefault(n, f"top {p.per_type} for {o}")
    sel = summ.loc[[n for n in summ.index if n in why]]
    with open(out / "selected.txt", "w") as f:
        f.write(f"# Morris screen {out.name}: top {p.n_eq} by equal-weight score over target types, plus the top "
                f"{p.per_type} of each target type ({len(sel)} parameters). {int(failed.sum())}/{len(failed)} sets "
                "failed.\n")
        for n, r in sel.iterrows():
            f.write(f"{n}\t# {why[n]}; eq_score {r.eq_score:.2f}, total rank {r.rank_total}, "
                    f"max rel {r.rel_max:.2f} ({r.top_target})\n")
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        order = summ.index
        H = by_obs.loc[order]
        fig, axs = plt.subplots(1, 2, figsize=(4 + 0.45 * H.shape[1], 3 + 0.22 * len(order)),
                                gridspec_kw=dict(width_ratios=[H.shape[1], 4]))
        im = axs[0].imshow(H.values, aspect="auto", cmap="viridis", vmin=0, vmax=1)
        axs[0].set_yticks(range(len(order))); axs[0].set_yticklabels(order, fontsize=7)
        axs[0].set_xticks(range(H.shape[1]))
        axs[0].set_xticklabels([c.replace("obs_", "").replace(".dat", "") for c in H.columns], rotation=60,
                               ha="right", fontsize=7)
        fig.colorbar(im, ax=axs[0], shrink=0.4, label="mu* / max mu* of the target (max over stations)")
        axs[1].barh(range(len(order)), summ.mu_total.values, color=["#3a6ea5" if n in sel.index else "#bbb"
                                                                    for n in order])
        axs[1].set_ylim(len(order) - 0.5, -0.5); axs[1].set_yticks([]); axs[1].set_xlabel("mu* total lnl")
        axs[1].set_title("selected in blue (rows: equal-weight order)", fontsize=8)
        fig.tight_layout(); fig.savefig(out / "screen.png", dpi=110); plt.close(fig)
    except Exception as e:
        print(f"plot skipped: {e}")
    print(summ.round(3).to_string())
    print(f"\n{len(sel)} selected -> {out / 'selected.txt'}; {int(failed.sum())}/{len(failed)} sets failed")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cal.common_args(a, default_params="AB")
    a.add_argument("--r", type=int, default=10, help="Morris trajectories")
    a.add_argument("--levels", type=int, default=4)
    a.add_argument("--seed", type=int, default=1)
    a.add_argument("--n-eq", type=int, default=25, help="parameters taken by equal-weight score")
    a.add_argument("--per-type", type=int, default=3, help="top parameters kept for every target type")
    a.add_argument("--analyse-only", action="store_true", help="re-analyse the database of an earlier screen")
    a.add_argument("--dry", action="store_true", help="show the design, run nothing")
    p = a.parse_args()
    p.quiet = p.dry

    out = ROOT / "results" / f"screen_{p.variant}"; out.mkdir(parents=True, exist_ok=True)
    db = ROOT / "results" / f"screen_{p.variant}.results.db"
    dirs, params, targets = cal.setup_from_args(p)
    groups_of = {t[0]: t[3] for t in targets}
    exe = cal.gotm_env(p) if not p.dry else str(cal.HERE / "gotm_spinup.sh")   # parsac checks the file exists
    experiment = cal.Optimization(max_workers=p.workers, db_file=str(db) if not p.dry else ":memory:")
    labels = cal.build(experiment, dirs, exe, params, targets, sampling=True)
    names = [t.parameter.name for t in experiment.parameters]
    lo, hi = experiment.get_parameter_bounds()
    problem = dict(num_vars=len(names), names=names, bounds=[[float(l), float(h)] for l, h in zip(lo, hi)])
    X = SALib.sample.morris.sample(problem, N=p.r, num_levels=p.levels, seed=p.seed)
    print(f"{len(names)} parameters x {p.r} trajectories -> {len(X)} parameter sets x {len(dirs)} stations "
          f"x {p.spinup} cycles; {len(set(labels.values()))} station-targets")
    design = dict(problem=problem, r=p.r, levels=p.levels, seed=p.seed, params=p.params, targets=p.targets,
                  cdom=p.cdom, cdom_proxy=p.cdom_proxy, labels=labels)
    if p.analyse_only and (out / "design.json").is_file():
        # use the labels saved by the run (they contain the run folders, which may differ here)
        old = json.loads((out / "design.json").read_text())
        if old["problem"] != problem:
            raise SystemExit("the design differs from the saved run (parameters, bounds, --r, --seed?)")
        labels = old["labels"]
        groups_of.update({k.split(":")[1]: g for k, g in ((v, groups_of.get(v.split(":")[1])) for v in labels.values())
                          if g is not None})
    else:
        (out / "design.json").write_text(json.dumps(design, indent=1))
    if p.dry:
        raise SystemExit

    if p.analyse_only:
        con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
        df = pd.read_sql("SELECT * FROM results", con); con.close()
        free = df[names].to_numpy(float)
        rows = []
        for x in X:   # match each design point to its database row
            i = np.flatnonzero(np.all(np.isclose(free, x, rtol=1e-9, atol=1e-12), axis=1))
            rows.append(None if len(i) == 0 or df.iloc[i[-1]]["exception"] is not None and
                        isinstance(df.iloc[i[-1]]["exception"], str) else df.iloc[i[-1]].to_dict())
    else:
        async def go():
            await experiment.start(record=True)
            res = await experiment.batch_eval(X, return_exceptions=True)
            experiment.stop()
            return res
        rows = asyncio.run(go())
    analyse(out, problem, X, rows, labels, groups_of, p)
    # in MPI mode the interpreter would otherwise wait at exit for spawned workers that never answer (Scylla
    # job 2026-12-12 stayed RUNNING after the analysis); the database and results are written by now
    cal.hard_exit(0)
