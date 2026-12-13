"""Photosystem C (psapp) share of total C for the DRAMA phototrophs of an L4 variant: is psapp synthesis bounded?

1. Theory (from the fabm yaml and the code defaults). psapp synthesis stops when PSmax >= GPSm, with
     PSmax = psapp/20 * RubT * TCenz / Ctot          (Ctot = c + metc + psapp; TCenz = Q10enz**((T-Topt)/10))
     GPSm  = RelPSm * (UmT*RelUmPS*(1 + NCopt*(redco [+ redcoN2f] + AR)) + CR*UmT),  UmT = Um*Treg(T)
   so the share at which it stops is  f_stop(T) = 20*GPSm/(RubT*TCenz).  If f_stop >= 1 the stop never binds:
   psapp grows until nutrient stress degrades it, and can take over the cell (the case the Lake Erie patch
   PSfmax/PScdeg addresses). Printed for T = 6..20 C. (Synthesis also runs while PSmax < PSo.)
2. Runs: psapp/Ctot at 10 m from gotm output with <G>_c, <G>_metc, <G>_psapp (daily means), per year: mean and
   maximum, plus the trend over the run.
Figure: plot([(label, ps_diag.nc), ...], [fabm.yaml per run], out.png) (see bottom of file).
Usage: python tools/psapp_check.py --variant v4 [--yaml work/.../fabm.yaml] [--run work/psapp/v4/v4/L4/ps_diag.nc ...]
"""
import argparse, re
from pathlib import Path
import numpy as np, pandas as pd, yaml

ROOT = Path(__file__).resolve().parents[1]
BK = 8.62e-5
SRC = {"ersem/drama_primary_producer": ROOT / "code/ersem/src/DRAMA_primary_producer.F90",
       "drama_mixo/mixoplankton": ROOT / "code/drama-mixo/src/mixoplankton.F90"}
NEED = ["Um", "Topt", "Tlow", "Ea", "EH", "EL", "Q10enz", "RubT", "RelPSm", "RelUmPS", "NCopt", "redco", "redcoN2f", "AR",
        "CR", "PSo"]


def defaults(src):
    d = {}
    for m in re.finditer(r"get_parameter\(self%(\w+),\s*'(\w+)'[^\n]*?default\s*=\s*([-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?)",
                         src.read_text()):
        try:
            d.setdefault(m.group(2), float(m.group(3)))
        except ValueError:
            pass
    return d


def treg(T, Tlow, Topt, Ea, EH, EL):
    TK, TKL, TKo = T + 273.15, Tlow + 273.15, Topt + 273.15
    atk = 1 / (np.exp(-Ea / (BK * TKo)) / (1 + Ea / (EH - Ea) * (1 + np.exp((EL / BK) * (1 / TKL - 1 / TKo)))))
    return atk * np.exp(-Ea / (BK * TK)) / (1 + Ea / (EH - Ea) * (np.exp((EH / BK) * (1 / TKo - 1 / TK))
                                                                  + np.exp((EL / BK) * (1 / TKL - 1 / TK))))


def theory(fabm, temps=range(6, 21, 2)):
    inst = yaml.safe_load(open(fabm))["instances"]
    rows = []
    for g, v in inst.items():
        model = v.get("model")
        if model not in SRC:
            continue
        p = dict(defaults(SRC[model])); p.update({k: float(x) for k, x in (v.get("parameters") or {}).items()
                                                   if isinstance(x, (int, float)) and not isinstance(x, bool)})
        if model == "drama_mixo/mixoplankton" and int(v["parameters"].get("trophic_type", 0)) == 0:
            continue
        n2 = p.get("redcoN2f", 0.) if model == "ersem/drama_primary_producer" else 0.
        for T in temps:
            umt = p["Um"] * treg(T, p["Tlow"], p["Topt"], p["Ea"], p["EH"], p["EL"])
            gpsm = p["RelPSm"] * (umt * p["RelUmPS"] * (1 + p["NCopt"] * (p["redco"] + n2 + p["AR"])) + p["CR"] * umt)
            tcenz = p["Q10enz"] ** ((T - p["Topt"]) / 10)
            rows.append(dict(group=g, T=T, f_stop=20 * gpsm / (p["RubT"] * tcenz),
                             f_PSo=20 * p["PSo"] / (p["RubT"] * tcenz)))
    return pd.DataFrame(rows)


def runs(nc):
    import netCDF4
    d = netCDF4.Dataset(nc)
    t = pd.to_datetime([str(i) for i in netCDF4.num2date(d["time"][:], d["time"].units, only_use_cftime_datetimes=False)])
    z = np.asarray(d["z"][0, :, 0, 0]); k = int(np.argmin(abs(z - (z[-1] - 10))))
    out = {}
    for g in sorted({v.split("_")[0] for v in d.variables if v.endswith("_psapp")}):
        c, m, ps = (np.asarray(d[f"{g}_{x}"][:, k, 0, 0]) for x in ("c", "metc", "psapp"))
        out[g] = pd.Series(ps / (c + m + ps), index=t)
    d.close()
    return pd.DataFrame(out)


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--variant", default="v4"); a.add_argument("--yaml", nargs="*")
    a.add_argument("--run", nargs="*", default=[]); a.add_argument("--out", default=None)
    p = a.parse_args()
    pd.set_option("display.width", 200)
    for f in (p.yaml or [ROOT / f"setups/L4/fabm_{p.variant}.yaml"]):
        th = theory(f)
        print(f"\n{f}: share psapp/Ctot at which synthesis stops (f_stop; >= 1: never stops) by temperature")
        print(th.pivot(index="group", columns="T", values="f_stop").round(2).to_string())
    for r in p.run:
        R = runs(r)
        print(f"\n{r}: psapp/Ctot at 10 m, annual mean (max)")
        y = R.groupby(R.index.year)
        print(pd.DataFrame({g: [f"{a_:.3f} ({b_:.3f})" for a_, b_ in zip(y[g].mean(), y[g].max())] for g in R},
                           index=y.mean().index).to_string())
        if p.out:
            R.to_csv(Path(p.out) / (Path(r).parent.parent.parent.name + "_psapp_share.csv"))


def plot(runs_, fabm_files, out):
    """Panels per group: psapp/Ctot at 10 m (daily) for each run; dashed lines = theoretical stop share f_stop at
    10 and 14 C for each run's parameters (line colour = run)."""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    cols = ["#257de0", "#f47230", "#00b894", "#f2a600"]
    data = {lab: runs(nc) for lab, nc in runs_}
    th = {lab: theory(f) for (lab, _), f in zip(runs_, fabm_files)}
    groups = sorted(set().union(*[d.columns for d in data.values()]))
    fig, axs = plt.subplots(len(groups), 1, figsize=(10, 1.9 * len(groups)), sharex=True)
    for ax, g in zip(axs, groups):
        for i, (lab, d) in enumerate(data.items()):
            if g in d:
                ax.plot(d.index, d[g], lw=1, color=cols[i], label=lab)
                t = th[lab]; fs = t[(t.group == g) & (t["T"] == 12)].f_stop
                if len(fs):
                    ax.axhline(float(fs.iloc[0]), color=cols[i], ls="--", lw=0.8)
        ax.set_ylim(0, 1); ax.set_ylabel(f"{g}\npsapp/C"); ax.grid(axis="y", color="#e5e5e5", lw=0.6)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    h = [plt.Line2D([], [], color=cols[i], lw=1.5) for i in range(len(data))]
    fig.legend(h, [f"{k} (v4 prior hidden under v5 where identical)" if False else k for k in data], loc="lower center",
               ncol=len(data), frameon=False, fontsize=8)
    axs[0].set_title("Photosystem share of cell C at 10 m (solid) and theoretical synthesis stop at 12 °C (dashed)",
                     fontsize=10, loc="left")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(out, dpi=130)
