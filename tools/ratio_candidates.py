"""Screen candidate ratio targets (composition, zooplankton:phytoplankton, predator:prey) for L4 before adding
them to targets.py. Each ratio is log10(numerator/denominator) at 10 m (Z4: column mean), the obs built from samples
taken on the same day (cross-method pairs within +-3 days).

Printed per candidate:
  n            paired samples in 2011-2018
  noise_cut    1 - var(log ratio) / (var(log num) + var(log den)): how much of the sample-to-sample scatter is
               shared by the two groups and cancels in the ratio (patchiness, water mass, method). Near 0: the ratio
               is as noisy as the two groups apart; positive: the ratio is a sharper signal than the two absolute
               targets.
  obs_med      median observed ratio (not log)
  prior/best:  bias = median model - obs log ratio on the sample days (decades), r_clim = correlation of the monthly
               climatologies (model vs obs). A large bias or low r_clim in the best run = information the existing
               targets did not supply.
Usage: python tools/ratio_candidates.py best.nc [prior.nc] [--plot out.png]
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]; OBS = ROOT / "setups/L4"
OFF = 0.1     # mg C m-3 added to numerator and denominator, as COMP_OFFSET

# name: (obs numerator files, obs denominator files, model numerator, model denominator, method, note)
CAND = {
    "microzoo:microphyto": (["obs_z2", "obs_z3"], ["obs_diat", "obs_p41"], ["Z2", "Z3"], ["P11", "P12", "P41", "M1"],
                            "microscopy", "grazing pressure of the microzooplankton"),
    "hdino:diatoms": (["obs_z2"], ["obs_diat"], ["Z2"], ["P11", "P12"], "microscopy", "Z2 predator:prey"),
    "hdino:dinos": (["obs_z2"], ["obs_p41"], ["Z2"], ["P41", "M1"], "microscopy", "Z2 predator:prey"),
    "ciliates:dinos": (["obs_z3"], ["obs_p41"], ["Z3"], ["P41", "M1"], "microscopy", "Z3 predator:prey"),
    "karenia:dinos": (["obs_m1"], ["obs_p41_nokarenia"], ["M1"], ["P41"], "microscopy", "Karenia share"),
    "hnan:bacteria": (["obs_z1"], ["obs_b1"], ["Z1"], ["B1"], "flow cytometry", "Z1 predator:prey (HNAN C x5 uncertain)"),
    "syn:hnan": (["obs_p5"], ["obs_z1"], ["P5"], ["Z1"], "flow cytometry", "Z1 prey:predator"),
    "meso:micro": (["obs_z4"], ["obs_z2", "obs_z3", "obs_diat", "obs_p41"], ["Z4"], ["Z2", "Z3", "P11", "P12", "P41", "M1"],
                   "net / microscopy", "mesozooplankton:its prey (column vs 10 m)"),
    "zoo:phyto": (["obs_z1", "obs_z2", "obs_z3", "obs_z4"], ["obs_diat", "obs_p41", "obs_p5"],
                  ["Z1", "Z2", "Z3", "Z4"], ["P11", "P12", "P41", "M1", "P5"], "mixed", "total heterotroph:autotroph"),
}
MODEL = {g: f"{g}_protCTot" for g in ("P11", "P12", "P41", "P5")}
MODEL.update({g: f"{g}_ZooCtot" for g in ("Z1", "Z2", "Z3", "Z4")}, B1="B1_c", M1=("M1_c", "M1_metc", "M1_psapp"))


def read_obs(name):
    t, v = [], []
    for l in open(OBS / f"{name}.dat"):
        if l[:1].isdigit():
            p = l.split(); t.append(p[0]); v.append(float(p[2]))
    s = pd.Series(v, index=pd.to_datetime(t)).groupby(level=0).mean()
    return s


def obs_sum(names, tol="3D"):
    """sum of the groups on the days all of them were sampled (nearest within tol of the first)"""
    base = read_obs(names[0]); out = base.copy(); parts = [base]
    for n in names[1:]:
        s = read_obs(n).sort_index()
        m = pd.merge_asof(out.rename("a").to_frame().reset_index(), s.rename("b").to_frame().reset_index(),
                          on="index", direction="nearest", tolerance=pd.Timedelta(tol)).set_index("index")
        out = m.a + m.b; parts.append(m.b)
    return out.dropna(), parts


def model_series(ds, k10, groups):
    import numpy as np
    tot = 0
    for g in groups:
        names = MODEL[g] if isinstance(MODEL[g], tuple) else (MODEL[g],)
        if names[0] not in ds.variables:
            continue
        for n in names:
            x = np.asarray(ds[n][:, :, 0, 0])
            if g == "Z4":     # column mean (net)
                h = np.asarray(ds["h"][:, :, 0, 0]); tot = tot + (x * h).sum(1) / h.sum(1)
            else:
                tot = tot + x[np.arange(len(x)), k10]
    return tot


def load_model(nc):
    import netCDF4
    ds = netCDF4.Dataset(nc)
    t = pd.to_datetime(netCDF4.num2date(ds["time"][:], ds["time"].units, only_use_cftime_datetimes=False).astype(str))
    h = np.asarray(ds["h"][:, :, 0, 0]); zc = np.cumsum(h[:, ::-1], 1)[:, ::-1] - 0.5 * h
    k10 = np.abs(zc - 10).argmin(1)
    return ds, t.normalize(), k10


def main():
    a = argparse.ArgumentParser(); a.add_argument("runs", nargs="+"); a.add_argument("--plot")
    p = a.parse_args()
    models = {Path(r).parts[-4] if len(Path(r).parts) > 4 else r: load_model(r) for r in p.runs}
    rows, clims = [], {}
    for name, (on, od, mn, md, meth, note) in CAND.items():
        num, pn = obs_sum(on); den, pd_ = obs_sum(od)
        m = pd.merge_asof(num.rename("n").to_frame().reset_index(), den.rename("d").to_frame().reset_index(),
                          on="index", direction="nearest", tolerance=pd.Timedelta("3D")).set_index("index").dropna()
        m = m[(m.index >= "2011-01-01") & (m.index < "2019-01-01")]
        lr = np.log10((m.n + OFF) / (m.d + OFF))
        cut = 1 - lr.var() / (np.log10(m.n + OFF).var() + np.log10(m.d + OFF).var())
        row = dict(ratio=name, method=meth, n=len(m), noise_cut=round(cut, 2), obs_med=round(10 ** lr.median(), 3))
        oc = lr.groupby(lr.index.month).median(); clims[name] = {"obs": oc}
        for lab, (ds, t, k10) in models.items():
            mr = pd.Series(np.log10((model_series(ds, k10, mn) + OFF) / (model_series(ds, k10, md) + OFF)), index=t)
            mr = mr.groupby(level=0).mean()
            at = mr.reindex(lr.index.normalize()).values
            row[f"{lab}_bias"] = round(float(np.nanmedian(at - lr.values)), 2)
            mc = mr.groupby(mr.index.month).mean(); clims[name][lab] = mc
            row[f"{lab}_r_clim"] = round(float(np.corrcoef(mc.values, oc.reindex(mc.index).values)[0, 1]), 2)
        row["note"] = note; rows.append(row)
    out = pd.DataFrame(rows); pd.set_option("display.width", 250)
    print(out.to_string(index=False))
    if p.plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        cols = {"obs": "#1a1a1a"}; pal = ["#257de0", "#f47230"]
        for i, lab in enumerate(models): cols[lab] = pal[i % 2]
        n = len(clims); nc_ = 3; nr = -(-n // nc_)
        fig, axs = plt.subplots(nr, nc_, figsize=(11, 2.6 * nr), sharex=True)
        for ax, (name, c) in zip(axs.flat, clims.items()):
            for lab, s in c.items():
                ax.plot(s.index, s.values, color=cols[lab], lw=2 if lab == "obs" else 1.4,
                        marker="o" if lab == "obs" else None, ms=3, label=lab)
            ax.set_title(name, fontsize=9, loc="left"); ax.grid(axis="y", color="#e5e5e5", lw=0.6)
            for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
        for ax in axs.flat[n:]: ax.axis("off")
        for ax in axs[-1]: ax.set_xticks(range(1, 13)); ax.set_xticklabels("JFMAMJJASOND"); ax.set_xlabel("month")
        for ax in axs[:, 0]: ax.set_ylabel("log10 ratio")
        h, l = axs.flat[0].get_legend_handles_labels()
        fig.legend(h, l, loc="lower center", ncol=len(l), frameon=False)
        fig.suptitle("Candidate ratio targets at L4, monthly median 2011-2018: obs vs model", fontsize=10, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0.04, 1, 0.97)); fig.savefig(p.plot, dpi=130)


if __name__ == "__main__":
    main()
