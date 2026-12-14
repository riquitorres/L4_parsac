"""parsac-equivalent log-likelihood per target for a parsac_column.nc file (same targets, expressions and formula as
calibrate.py / targets.py: log10 values clipped at a minimum; sd estimated as in parsac unless the obs file or the
target gives one; optional fitted scale factor for CDOM; no prior).
Usage: python parsac/lnl.py work/v1/L4 [parsac_column.nc] [--targets base,phyto,zoo,bact]"""
import datetime, os
import numpy as np, netCDF4 as nc
import targets as T


def model_series(ncfile, expr):
    d = nc.Dataset(ncfile); d.set_auto_mask(False)
    t = nc.num2date(d["time"][:], d["time"].units, only_use_cftime_datetimes=False)
    t = np.array([(x - datetime.datetime(2018, 1, 1)).total_seconds() / 86400 for x in t])
    ns = {n: getattr(np, n) for n in dir(np)}
    ns.update({k: d[k][:] for k in d.variables})
    y = np.asarray(eval(expr, ns))
    d.close()
    while y.ndim > 1 and y.shape[-1] == 1:
        y = y[..., 0]
    return t, y


def read_obs(f):
    T_, V, S = [], [], []
    for l in open(f):
        if not l.strip() or l.lstrip().startswith("#"): continue
        p = l.split(); dt = datetime.datetime.fromisoformat(p[0] + " " + p[1])
        T_.append((dt - datetime.datetime(2018, 1, 1)).total_seconds() / 86400); V.append(float(p[2]))
        S.append(float(p[3]) if len(p) > 3 else np.nan)
    return np.array(T_), np.array(V), np.array(S)


def lnl(rundir, ncfile, groups=T.DEFAULT_GROUPS, use_clim_srp=False, cdom="none",
        cdom_proxy="T1", scales=None):
    """scales: optional dict, filled with {obs: fitted scale factor} for targets with estimate_scale_factor
    (multiplier of the model; logscale targets)"""
    out = {}
    instances = None
    if os.path.isfile(os.path.join(rundir, "fabm.yaml")):
        import yaml
        instances = yaml.safe_load(open(os.path.join(rundir, "fabm.yaml")))["instances"]
    for obs, expr, kw, g in T.select(groups, instances=instances, clim_srp=use_clim_srp, cdom=cdom,
                                     cdom_proxy=cdom_proxy):
        f = os.path.join(rundir, obs)
        if not os.path.isfile(f): continue
        T_, V, S = read_obs(f)
        try:
            t, y = model_series(os.path.join(rundir, ncfile), expr)
        except (KeyError, NameError) as e:
            print(f"  {obs}: variable {e} not in the output, skipped"); continue
        k = (T_ >= t[0]) & (T_ <= t[-1]); T_, V, S = T_[k], V[k], S[k]
        if len(T_) < 2: continue
        m, o = np.interp(T_, t, y), V
        if "minimum" in kw:
            m, o = np.maximum(m, kw["minimum"]), np.maximum(o, kw["minimum"])
        if kw.get("logscale", False):
            m, o = np.log10(m), np.log10(o)
        if "sd" in kw:
            S = np.full(len(o), float(kw["sd"]))
        if kw.get("estimate_scale_factor"):
            w = 1.0 / (S ** 2) if np.isfinite(S).all() else np.ones(len(o))
            ls = (o - m).dot(w) / w.sum()            # log10 of the scale factor, clipped as in parsac
            lo, hi = kw.get("min_scale_factor"), kw.get("max_scale_factor")
            ls = max(ls, np.log10(lo)) if lo else ls
            ls = min(ls, np.log10(hi)) if hi else ls
            m = m + ls
            if scales is not None and kw.get("logscale", False):
                scales[obs] = float(10 ** ls)
        d2 = (m - o) ** 2
        sd = S if np.isfinite(S).all() else np.sqrt(d2.sum() / (len(d2) - 1))
        out[obs] = float((-np.log(sd) - d2 / (2 * sd * sd)).sum())
    return out


if __name__ == "__main__":
    import argparse
    a = argparse.ArgumentParser(description="parsac-equivalent log-likelihood (no prior) of one GOTM run folder; "
                                "obs_*.dat files are read from the same folder")
    a.add_argument("rundir"); a.add_argument("ncfile", nargs="?", default="parsac_column.nc")
    a.add_argument("--targets", default=",".join(T.DEFAULT_GROUPS))
    p = a.parse_args()
    r = lnl(p.rundir, p.ncfile, p.targets.split(","))
    for k, v in r.items(): print(f"  {k:20s} {v:8.2f}")
    print(f"  {'total':20s} {sum(r.values()):8.2f}")
