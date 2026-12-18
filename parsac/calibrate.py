"""PARSAC calibration of the L4 GOTM-FABM (ERSEM/DRAMA) column (E1 to follow: same parameter set, one parsac job
per station; each station's yaml parameters are tied to shared "master" parameters), for any model variant
(fabm_<variant>.yaml in setups/<ST>/). Copied from the Lake Erie phase IV repository (lake-erie-parsac) and adapted.

Fitness = sum over stations and targets of the log-likelihood (log-normal errors, sd estimated per target unless the
obs file gives one; weighted per target class, --weights, see targets.py) + log prior density (truncated Gaussian
priors centred on the variant's yaml values), i.e. a MAP estimate.

Free parameters come from parsac/parameters_v1.csv (see catalogue.py): --params A (tier A), a names file such as
results/screen_<variant>/selected.txt (from screen.py), or a comma-separated list. Targets: targets.py, groups
base,phyto,zoo,bact (default; optional carb).

Every evaluation runs --spinup cycles (default 1) of the whole run period (L4: 2011-2018) from the station restart
setups/<ST>/restart_<variant>.ncr (parsac/spinup.py, spin-up over 2011) with gotm_spinup.sh and compares the last.

Usage (repository root, conda env from environment.yml, GOTM built with build.sh):
  python tools/make_l4_setup.py; python tools/make_l4_yaml.py; python tools/make_obs_l4.py   # once
  python tools/make_parameters_v1.py
  python parsac/spinup.py --variant v1 --cold --cycles 15 --save
  python parsac/calibrate.py --variant v1 --test                       # one evaluation at the prior means
  python parsac/screen.py --variant v1 ...                             # Morris screen -> selected.txt
  python parsac/calibrate.py --variant v1 --params results/screen_v1/selected.txt --workers 120
  (cluster: slurm/calibrate_mpi.sbatch)
"""
import argparse, asyncio, json, os, time
from pathlib import Path

import numpy as np
import scipy.stats
# parsac imports mpi4py, which starts Intel MPI on import; on Scylla login nodes its default InfiniBand provider
# (psm3) is not permitted and aborts every tool (monitor.py, screen.py, --test). TCP unless set otherwise.
os.environ.setdefault("FI_PROVIDER", "tcp")
os.environ.setdefault("I_MPI_FABRICS", "shm:ofi")
import parsac.job.gotm
import parsac.optimize
from parsac.optimize import desolver
from parsac.util import TextFormat

import variants as V
import catalogue as C
import targets as T
import de_resume

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
STATIONS = V.STATIONS
COL = T.COL
ALL_GROUPS = ",".join(T.DEFAULT_GROUPS)        # optional: carb (surface DIC, pH 2008-2014)

# recorded with every evaluation (not in the fitness)
DIAGNOSTICS = {
    **{f"{g}_colmean": f"(({g}_c*h).sum(axis=1)/h.sum(axis=1)).mean()" for g in ("P11", "P12", "P41", "P5", "Z1", "Z2", "Z3", "Z4", "B1")},
    "chl_10m_max": f"({T.AT10('total_chlorophyll')}).max()",
    "TA_surf_mean": "O3_TA[:,-1].mean()",
    "DIC_surf_mean": "O3_c[:,-1].mean()",
}


def prior(par, sampling=False):
    """(free-parameter name, distribution, value -> free value, free value -> yaml value).
    Calibration: truncated Gaussian around the prior mean. sampling=True: uniform / log-uniform over the bounds."""
    lo, hi = par.lo, par.hi
    if par.log:
        if sampling:
            dist = scipy.stats.uniform(np.log10(lo), np.log10(hi) - np.log10(lo))
        else:
            mu, s, a, b = np.log10(par.mean), np.log10(par.prior_sd), np.log10(lo), np.log10(hi)
            dist = scipy.stats.truncnorm((a - mu) / s, (b - mu) / s, loc=mu, scale=s)
        return "log10_" + par.name, dist, np.log10, (lambda x: 10.0 ** x)
    if sampling:
        dist = scipy.stats.uniform(lo, hi - lo)
    else:
        dist = scipy.stats.truncnorm((lo - par.mean) / par.prior_sd, (hi - par.mean) / par.prior_sd,
                                     loc=par.mean, scale=par.prior_sd)
    return par.name, dist, (lambda v: v), (lambda x: x)


def n_obs(f, start, stop):
    """Number of observations in obs file f within the simulated period."""
    import datetime
    n = 0
    for l in open(f):
        if l.strip() and not l.lstrip().startswith("#"):
            t = datetime.datetime.fromisoformat(l[:19])
            n += start <= t <= stop
    return n


def build(experiment, dirs, exe, params, targets, sampling=False, add_targets=True, class_weights=None):
    """Add parameters, station jobs and targets. Returns {lnl output key: 'ST:obs file'}."""
    masters, back = {}, {}
    for name, par in params.items():
        free, dist, _, bwt = prior(par, sampling)
        masters[name] = experiment.add_parameter(free, dist)
        back[name] = bwt
    labels, pending = {}, []
    for st, setup in dirs.items():
        sim = parsac.job.gotm.Simulation(setup, executable=exe, args=("--ignore_unknown_config",))
        for name, par in params.items():
            for path in par.paths:
                fn = (lambda x, b=back[name], f=par.base[path]: f * b(x)) if par.mode == "factor" else back[name]
                sim.get_parameter("fabm.yaml", path).infer(fn, masters[name])
        n = 0
        for obs, expr, kw, group in targets:
            f = setup / obs
            if not f.is_file():
                continue
            nobs = n_obs(f, sim.start_time, sim.stop_time)
            if nobs < 2:   # parsac needs >= 2 observation times (interpolation weights; estimated sd)
                if nobs == 1:
                    print(f"{st}: skipping {obs} (1 observation in the run period)")
                continue
            cmp = sim.request_comparison(COL, expr, f, obs_file_format=TextFormat.DEPTH_INDEPENDENT)
            if cmp is None:
                continue
            pending.append((cmp, kw, obs, nobs, st))
            labels[cmp.name + ":lnl"] = f"{st}:{obs}"
            n += 1
        for dname, expr in DIAGNOSTICS.items():
            labels[sim.record_output(COL, expr).name] = f"{st}:diag_{dname}"
        if not add_targets:      # sensitivity screen: the job must still be registered
            experiment.runners[sim.name] = sim
        print(f"{st}: {n} targets")
    w = T.target_weights([(c.name, obs, nobs, st) for c, _, obs, nobs, st in pending], class_weights)
    experiment.target_weights = {labels[k + ":lnl"]: v for k, v in w.items()}
    if add_targets:
        for cmp, kw, obs, nobs, _ in pending:
            experiment.add_target(cmp, weight=w[cmp.name], **kw)
    if class_weights is not None and not getattr(experiment, "quiet_weights", False):
        print("target weights (x lnl; class weights " + ", ".join(f"{k}={v:g}" for k, v in class_weights.items()) + "):")
        for lab, v in sorted(experiment.target_weights.items(), key=lambda t: t[0].split(":")[1]):
            print(f"  {lab:32s} {v:6.3f}")
    return labels


class WeightedTotalLikelihood(parsac.optimize.TotalLikelihood):
    """parsac's total log-likelihood with a weight per component: sum(w_k lnl_k) + log prior."""
    def __init__(self, priors):
        super().__init__(priors)
        self.weights = {}

    def __call__(self, name2value, name2output):
        lnl = 0.0
        for component in self.components:
            lnl += self.weights.get(component, 1.0) * name2output[component]
        for prior in self.priors:
            lnl += prior.logpdf(name2value)
        name2output["lnl"] = lnl if np.isfinite(lnl) else -np.inf


class Optimization(parsac.optimize.Optimization):
    """parsac Optimization with a configurable population size (parsac uses 10 x number of parameters),
    per-target weights (add_target(..., weight=w)) and, with a checkpoint, differential evolution that can pause
    for a wall-time budget and resume (de_resume.py)."""
    popfactor = 10
    checkpoint = None      # path of the DE state (.npz); None = parsac's own solver, no pausing
    budget = None          # seconds; with a checkpoint, pause before a generation that would not fit
    t_start = None         # time.monotonic() at program start: the budget counts from there
    init_from = None       # (population, fitness, names) of an earlier run: warm start of a new optimisation
    init_frac = 1.0        # share of the new population taken from init_from (rest: prior sample, keeps diversity)
    init_new_sd = None     # with init_from: parameters new to the earlier run start near their prior mean in the carried
                           # members (normal, this fraction of the prior sd); None = prior sample as before
    prior_center = {}      # free name -> (mean, sd) in the transformed space
    init_scale = {}        # catalogue name -> factor applied to the carried values (--init-scale)
    db_path = None         # results database (for the members of the initial population evaluated in earlier jobs)
    paused = False         # set when run_async pauses (the pool is then stopped without waiting)
    margin = float(os.environ.get("PARSAC_CHUNK_MARGIN", 300))   # seconds kept free at the end of a chunk (pause, shutdown, resubmission)

    def known_rows(self, pop, generation):
        """{index: lnl} of the members of pop already in the results database with this generation number (rows of
        earlier jobs; failed runs count as evaluated, with lnl -inf, so a hanging set is not run again)."""
        import sqlite3
        if self.db_path is None or not Path(self.db_path).is_file():
            return {}
        names = [t.parameter.name for t in self.parameters]
        con = sqlite3.connect(f"file:{self.db_path}?mode=ro", uri=True)
        try:
            cols = [r[1] for r in con.execute("pragma table_info(results)")]
            if not all(n in cols for n in names) or "generation" not in cols:
                return {}
            q = ", ".join(f'"{n}"' for n in names)
            # members cancelled when an earlier job paused are recorded with exception CancelledError: not evaluated
            skip = " and (exception is null or exception not like '%Cancelled%')" if "exception" in cols else ""
            rows = con.execute(f'select {q}, lnl from results where generation = ?{skip}', (int(generation),)).fetchall()
        finally:
            con.close()
        if not rows:
            return {}
        vals = np.array([[np.nan if v is None else v for v in r[:-1]] for r in rows], float)
        free = np.column_stack([t.fwt(vals[:, i]) for i, t in enumerate(self.parameters)])
        known = {}
        for i, member in enumerate(pop):
            hit = np.where(np.all(np.isclose(free, member, rtol=1e-9, atol=1e-12), axis=1))[0]
            if hit.size:
                v = rows[hit[-1]][-1]
                known[i] = -np.inf if v is None else float(v)
        return known

    def initial_population(self):
        """Prior sample, or (--init-from) the best members of an earlier run's DE population for the parameters the
        two runs share (same catalogue rows = same transformed space); other parameters keep their prior sample."""
        n = max(int(self.popfactor * len(self.parameters)), 8)
        pop = self.sample_parameters(n)
        if self.init_from is None:
            return pop
        spop, sfit, snames = self.init_from
        names = [t.parameter.name for t in self.parameters]
        order = np.argsort(-np.where(np.isfinite(sfit), sfit, -np.inf))[:max(1, int(round(self.init_frac * n)))]
        shared = [(i, snames.index(nm)) for i, nm in enumerate(names) if nm in snames]
        for i, j in shared:
            pop[:len(order), i] = spop[order, j]
        new = [i for i, nm in enumerate(names) if nm not in snames]
        if self.init_new_sd is not None and new:
            # carried members keep the earlier run's balance; a prior draw of the new parameters (e.g. the P2 group and
            # its grazing in cal6) breaks it (cal6test generation 0: best -1584 against +250 at the prior means)
            rng = np.random.default_rng(12345)
            for i in new:
                mu, sd = self.prior_center[names[i]]
                pop[:len(order), i] = mu + self.init_new_sd * sd * rng.standard_normal(len(order))
        # carried values rescaled by a factor (e.g. Um after a change of the temperature curve, v10): log10 parameters
        # are shifted by log10(factor), linear ones multiplied
        for nm, fac in self.init_scale.items():
            for i, free in enumerate(names):
                if free in (nm, f"log10_{nm}"):
                    pop[:len(order), i] = pop[:len(order), i] + np.log10(fac) if free.startswith("log10_") \
                        else pop[:len(order), i] * fac
                    print(f"init-scale: {nm} x {fac:g} in the {len(order)} carried members")
        # ranges may have changed since the earlier run (e.g. CRi from the encounter model): clip to the new bounds
        lo, hi = self.get_parameter_bounds(transform=True)
        nclip = int(((pop < lo) | (pop > hi)).sum(axis=0).astype(bool).sum())
        clipped = [names[i] for i in range(len(names)) if ((pop[:, i] < lo[i]) | (pop[:, i] > hi[i])).any()]
        pop = np.clip(pop, lo, hi)
        print(f"initial population: {len(order)} of {n} members from the earlier run, {len(shared)} of {len(names)} "
              f"parameters shared (others from the prior"
              + (f"; in the carried members near the prior mean, sd x {self.init_new_sd:g})" if self.init_new_sd is not None
                 else ")")
              + (f"; values clipped to the new bounds for {nclip}: {', '.join(clipped)}" if clipped else ""))
        return pop

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        i = self.global_transforms.index(self.total_lnl)
        self.total_lnl = WeightedTotalLikelihood(self.priors)
        self.global_transforms[i] = self.total_lnl

    def add_target(self, metric, weight=1.0, **kwargs):
        super().add_target(metric, **kwargs)
        self.total_lnl.weights[self.total_lnl.components[-1]] = float(weight)

    def stop(self):
        """In MPI mode (mpi4py.futures, spawned workers) the pool's shutdown(wait=True) can hang for good after
        the last evaluation (job 15819: paused at 16:53, killed by the time limit at 17:00). All results are
        already in the database, so skip it there; the program then leaves with os._exit (see main)."""
        if self.pool is not None and (os.environ.get("MPI4PY_FUTURES_MAX_WORKERS") or self.paused):
            ex = self.pool.executor
            procs = dict(getattr(ex, "_processes", None) or {})
            try:
                ex.shutdown(wait=False, cancel_futures=True)
            except Exception:
                pass
            # paused in the middle of a population (local process pool): stop the workers still running GOTM
            for proc in procs.values():
                try:
                    proc.terminate()
                except Exception:
                    pass
            self.pool = None
            return
        super().stop()

    async def run_async(self, **kwargs):
        """Returns the best parameter set (dict), or None when paused (checkpoint mode)."""
        def cb(igen_finished):
            self.row_metadata["generation"] = igen_finished + 1
        if not self.total_lnl.components:
            raise Exception("No optimization targets defined.")
        if self.checkpoint is not None and Path(self.checkpoint).is_file():
            self.row_metadata["generation"] = int(de_resume.load_state(self.checkpoint)["igen"]) + 1
        else:
            self.row_metadata["generation"] = 0
        await self.start(record=True)
        minbounds, maxbounds = self.get_parameter_bounds(transform=True)
        if self.checkpoint is None:
            pop = self.initial_population()
            result = await desolver.solve(self.get_lnls, minbounds, maxbounds, initial_population=pop, callback=cb,
                                          logger=self.logger.getChild("DE"), **kwargs)
        else:
            pop = None
            if not Path(self.checkpoint).is_file():
                # the initial population is drawn once and kept, so a job that ends before it is complete is
                # continued by the next one (members already in the database are not run again)
                init = Path(str(self.checkpoint).replace(".de.npz", ".init.npy"))
                pop = self.initial_population()
                if init.is_file():
                    old = np.load(init)
                    if old.shape == pop.shape:
                        pop = old
                np.save(init, pop)
            time_left = None
            if self.budget is not None:
                t0 = self.t_start or time.monotonic()
                time_left = lambda: self.budget - (time.monotonic() - t0) - self.margin
            result = await de_resume.solve(self.get_lnls, minbounds, maxbounds, initial_population=pop,
                                           checkpoint=self.checkpoint, callback=cb, known_fn=self.known_rows,
                                           time_left=time_left,
                                           budget=None if self.budget is None else
                                           self.budget - (time.monotonic() - (self.t_start or time.monotonic())),
                                           rng=self.rng, logger=self.logger.getChild("DE"), **kwargs)
            self.paused = result is None
        self.stop()
        return None if result is None else self.unpack_parameters(result)


async def single_run(experiment, values):
    await experiment.start(record=True)
    vec = [t.fwt(values[t.parameter.name]) for t in experiment.parameters]
    res = await experiment.async_eval(vec)
    experiment.stop()
    return res


def setup_from_args(p):
    """Shared by calibrate.py, screen.py and monitor.py: (dirs, params, targets)."""
    p.targets = p.targets.replace("+", ",")     # '+' allowed as separator (EXTRA in slurm/calibrate_mpi.sbatch: no commas)
    p.stations = p.stations.replace("+", ",")   # same for STATIONS (e.g. L4+E1)
    dirs = V.prepare(p.variant, p.stations.split(","), work=p.work, quiet=getattr(p, "quiet", False))
    missing = [st for st, d in dirs.items() if not (d / "restart_init.ncr").is_file()]
    if missing:     # the runs start from restart_init.ncr (gotm_env); *.ncr files are not in git (job 16507)
        raise SystemExit(f"no restart for {p.variant} at {', '.join(missing)}: setups/<ST>/restart_{p.variant}.ncr "
                         f"(or restart_init.ncr) is missing. Copy it, or make it (v5: python tools/make_v5.py; "
                         f"others: parsac/spinup.py)")
    groups = p.targets.split(",")
    params = C.load(p.variant, next(iter(dirs.values())) / "fabm.yaml", p.params, requires=groups,
                    catalogue=getattr(p, "catalogue", None))
    import yaml
    instances = yaml.safe_load(open(next(iter(dirs.values())) / "fabm.yaml"))["instances"]
    targets = T.select(groups, instances=instances, clim_srp=p.clim_srp, cdom=p.cdom, cdom_proxy=p.cdom_proxy)
    return dirs, params, targets


def common_args(a, default_params="A"):
    a.add_argument("--variant", required=True, help="fabm_<variant>.yaml in setups/<ST>/: " + ", ".join(V.variants()))
    a.add_argument("--params", default=default_params,
                   help="A | AB | ABC | names file | name1,name2 (catalogue rows)")
    a.add_argument("--catalogue", default="parameters_v2.csv",
                   help="parameter catalogue in parsac/")
    a.add_argument("--targets", default=ALL_GROUPS, help=f"target groups (default {ALL_GROUPS}; also: carb)")
    a.add_argument("--cdom", default="none", help=argparse.SUPPRESS)               # Lake Erie only
    a.add_argument("--cdom-proxy", default="T1", help=argparse.SUPPRESS)
    a.add_argument("--clim-srp", action="store_true", help=argparse.SUPPRESS)      # Lake Erie only
    a.add_argument("--stations", default=",".join(STATIONS))
    a.add_argument("--spinup", type=int, default=1, help="cycles of the run period per evaluation from the station restart")
    a.add_argument("--gotm", default=str(ROOT / "bin/gotm"))
    a.add_argument("--workers", type=int, default=None)
    a.add_argument("--work", default=str(ROOT / "work"), help="folder for the station run folders (work/<variant>/<ST>)")
    a.add_argument("--weights", default="default",
                   help="per-target weights by class: 'default' (targets.CLASS_WEIGHTS), 'none' (unweighted sum), or "
                        "overrides such as 'comp=1.5,light=0.25' (classes: " + ", ".join(T.CLASS_WEIGHTS) + ")")


def gotm_env(p):
    if not Path(p.gotm).is_file():
        raise SystemExit(f"GOTM executable {p.gotm} not found: run  bash build.sh  first, or give --gotm")
    os.environ["GOTM_EXE"] = str(Path(p.gotm).resolve())
    os.environ["SPINUP_N"] = str(p.spinup)
    os.environ["SPINUP_RESTART"] = "restart_init.ncr"
    script = HERE / "gotm_spinup.sh"
    try:            # copies (OneDrive, scp, git on some systems) can lose the execute bit: workers then fail with
        script.chmod(script.stat().st_mode | 0o111)   # PermissionError (job 16458)
    except OSError:
        pass
    if not os.access(script, os.X_OK):
        raise SystemExit(f"{script} is not executable: chmod +x {script}")
    return str(script)


def install_crash_exit(marker):
    """In MPI mode an uncaught exception in task 0 leaves the job waiting for the spawned workers until the time
    limit (job 16458). Print the traceback, write marker (the job script stops on it) and exit at once."""
    import sys, traceback
    def hook(tp, val, tb):
        traceback.print_exception(tp, val, tb)
        try:
            Path(marker).write_text(f"{tp.__name__}: {val}\n")
        except OSError:
            pass
        hard_exit(1)
    sys.excepthook = hook


def hard_exit(code):
    """Exit; in MPI mode with os._exit, because mpi4py.futures waits at interpreter exit for spawned workers
    that may never answer (the database is complete by now)."""
    import logging, sys
    sys.stdout.flush()
    sys.stderr.flush()
    logging.shutdown()
    if os.environ.get("MPI4PY_FUTURES_MAX_WORKERS"):
        os._exit(code)
    raise SystemExit(code)


if __name__ == "__main__":
    T_START = time.monotonic()
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common_args(a)
    a.add_argument("--test", action="store_true", help="single run at the prior means")
    a.add_argument("--maxgen", type=int, default=60)
    a.add_argument("--reltol", type=float, default=0.01)
    a.add_argument("--popfactor", type=float, default=10, help="DE population = popfactor x number of parameters")
    a.add_argument("--db", default=None, help="default results/calibrate_<variant>[_<tag>][_test].results.db")
    a.add_argument("--tag", default="", help="run label in the default database name, e.g. v28 -> "
                   "results/calibrate_v27_P4mixo_v28.results.db (keeps earlier runs of the variant)")
    a.add_argument("--dry", action="store_true", help="list parameters and targets, run nothing")
    a.add_argument("--chunk", type=float, default=None, metavar="MIN",
                   help="run in chunks: stop (exit code 99) before a generation that would end later than MIN minutes "
                        "after the start, keeping the DE state in results/calibrate_<variant>.de.npz; the next run "
                        "with --chunk resumes from it (slurm/calibrate_chunked.sbatch resubmits itself)")
    a.add_argument("--fresh", action="store_true", help="with --chunk: delete the DE state and the database first")
    a.add_argument("--reopen", action="store_true",
                   help="with --chunk: continue a finished run (checkpoint marked done at the old --maxgen) up to the "
                        "new --maxgen (total generations); the database is appended")
    a.add_argument("--strategy", default="rand", choices=["rand", "best"],
                   help="DE mutation base: rand (DE/rand/1, parsac default, explores) or best (DE/best/1, converges "
                        "faster; for continuing a run)")
    a.add_argument("--F", type=float, default=0.5, help="DE differential weight (default 0.5)")
    a.add_argument("--init-from", default=None, metavar="DB",
                   help="warm start of a NEW optimisation from the DE population of an earlier run: its results "
                        "database (results/calibrate_<run>.results.db, with <run>.de.npz next to it)")
    a.add_argument("--init-frac", type=float, default=1.0, metavar="F",
                   help="with --init-from: share of the new population taken from the earlier run's best members; the "
                        "rest is a prior sample (use < 1 when the earlier population has converged, e.g. 0.5)")
    a.add_argument("--init-new-sd", type=float, default=None, metavar="S",
                   help="with --init-from: parameters the earlier run did not have start, in the carried members, at "
                        "their prior mean + S x prior sd x N(0,1) (S = 0: exactly the mean) instead of a prior draw")
    a.add_argument("--init-scale", nargs="*", default=[], metavar="NAME=FACTOR",
                   help="with --init-from: multiply the carried values of these parameters (e.g. P11_Um=0.70 after the "
                        "v10 temperature curves; tools/make_v10.py prints the factors)")
    p = a.parse_args()

    class_weights = T.parse_weights(p.weights)
    dirs, params, targets = setup_from_args(p)
    print(f"{len(params)} free parameters (min, max, log, prior mean, sd x/÷ if log):")
    for k, v in params.items():
        print(f"  {k:16s} {v.tier} {v.mode:6s} {v.lo:<9.4g} {v.hi:<9.4g} {int(v.log)} {v.mean:<10.4g} {v.prior_sd:.3g}")
    print("targets:", ", ".join(sorted({t[0] for t in targets})))
    if class_weights is not None:
        print("class weights w_c:", ", ".join(f"{k} {v:.2f}" for k, v in T.class_factors(class_weights).items()))
    if p.dry:
        raise SystemExit
    exe = gotm_env(p)

    (ROOT / "results").mkdir(exist_ok=True)
    db = Path(p.db or ROOT / "results" / (f"calibrate_{p.variant}" + (f"_{p.tag}" if p.tag else "")
                                          + ("_test" if p.test else "") + ".results.db"))
    install_crash_exit(db.with_suffix("").with_suffix(".failed"))
    cfg = dict(variant=p.variant, catalogue=p.catalogue, params=sorted(params), targets=p.targets, cdom=p.cdom, cdom_proxy=p.cdom_proxy,
               clim_srp=p.clim_srp, spinup=p.spinup, popfactor=p.popfactor, weights=class_weights,
               stations=p.stations.replace("+", ",").split(","))
    if p.test and db.is_file():
        db.unlink()      # a test database is throw-away; parsac refuses one whose targets/parameters changed
    ckpt = db.with_suffix("").with_suffix(".de.npz")
    if p.chunk is not None and p.fresh:
        for f in (db, ckpt, Path(str(ckpt).replace(".de.npz", ".init.npy")),
                  Path(str(ckpt).replace(".de.npz", ".trials.npz"))):
            if f.is_file():
                f.unlink()
    old_cfg = db.with_suffix("").with_suffix(".config.json")
    if p.chunk is not None and ckpt.is_file() and old_cfg.is_file():
        prev = json.loads(old_cfg.read_text())
        diff = [k for k in cfg if k not in ("target_weights", "de") and prev.get(k) != json.loads(json.dumps(cfg[k]))
                and not (k == "stations" and k not in prev and cfg[k] == ["L4"])]
        if diff:
            raise SystemExit(f"resuming {ckpt}, but the settings differ from the saved run ({', '.join(diff)}): "
                             "use the same settings, or --fresh to start again")
    if p.chunk is not None and p.reopen and ckpt.is_file():
        st = de_resume.load_state(ckpt)
        if st["done"] and st["igen"] < p.maxgen:
            d = dict(np.load(ckpt, allow_pickle=False)); d["done"] = np.array(False)
            np.savez(ckpt, **d)      # same keys; de_resume continues from generation igen
            print(f"reopened {ckpt}: generation {st['igen']} -> up to {p.maxgen}")
    cfg["de"] = dict(strategy=p.strategy, F=p.F, init_from=p.init_from, init_frac=p.init_frac, init_new_sd=p.init_new_sd, init_scale=p.init_scale)
    db.with_suffix("").with_suffix(".config.json").write_text(json.dumps(cfg, indent=1))
    experiment = Optimization(max_workers=p.workers, db_file=str(db))
    experiment.db_path = db
    if p.init_from:
        import pickle, sqlite3
        sdb = Path(p.init_from)
        sck = sdb.with_suffix("").with_suffix(".de.npz")
        con = sqlite3.connect(f"file:{sdb}?mode=ro", uri=True)
        snames = list(pickle.loads(con.execute("select parameters from config").fetchone()[0])["names"]); con.close()
        sst = de_resume.load_state(sck)
        experiment.init_from = (sst["population"], sst["fitness"], snames)
        experiment.init_frac = p.init_frac
        experiment.init_new_sd = p.init_new_sd
        experiment.init_scale = {k: float(v) for k, v in (x.split("=") for x in p.init_scale)}
        for par in params.values():
            free, dist, *_ = prior(par)
            experiment.prior_center[free] = (float(dist.kwds.get("loc", dist.args[2] if len(dist.args) > 2 else 0)),
                                             float(dist.kwds.get("scale", dist.args[3] if len(dist.args) > 3 else 1)))
    experiment.popfactor = p.popfactor
    if p.chunk is not None and not p.test:
        experiment.checkpoint = ckpt
        experiment.budget = 60 * p.chunk
        experiment.t_start = T_START
    labels = build(experiment, dirs, exe, params, targets, class_weights=class_weights)
    cfg["target_weights"] = experiment.target_weights
    db.with_suffix("").with_suffix(".config.json").write_text(json.dumps(cfg, indent=1))
    if p.test:
        values = {prior(par)[0]: prior(par)[2](par.mean) for par in params.values()}   # prior means
        res = asyncio.run(single_run(experiment, values))
        print("\nlog-likelihood per target (higher is better):")
        for k, v in sorted(res.items()):
            if k in labels and labels[k] in experiment.target_weights:
                print(f"  {labels[k]:28s} {v:9.2f}   x {experiment.target_weights[labels[k]]:.3f}")
            elif k in labels:
                print(f"  {labels[k]:28s} {v:9.2f}")
            elif k.rsplit(":", 1)[0] in labels:
                print(f"  {labels[k.rsplit(':', 1)[0]]:28s}   {k.rsplit(':', 1)[1]} {v:.4g}")
            elif k == "lnl":
                print(f"  {'weighted total (incl. log prior)':28s} {v:9.2f}")
    else:
        best = experiment.run(maxgen=p.maxgen, reltol=p.reltol, F=p.F, random_ancestor=(p.strategy == "rand"))
        paused = db.with_suffix("").with_suffix(".paused")     # marker for job scripts (exit codes can be lost)
        if best is None:
            paused.write_text(f"{ckpt}\n")
            print(f"paused; DE state in {ckpt}. Run again with --chunk to continue.\nresults: {db}")
            hard_exit(99)
        paused.unlink(missing_ok=True)
        db.with_suffix("").with_suffix(".finished").write_text("done\n")   # marker for job scripts
        print("\nbest parameter set:")
        for k, v in best.items():
            print(f"  {k} = {v:.6g}")
    print(f"results: {db}")
    hard_exit(0)
