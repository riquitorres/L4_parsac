"""Is pelagic bacteria (B1, ersem/bacteria_docdyn) growth limited by substrate at L4?
Recomputes the B1 uptake terms at 10 m from parsac_column.nc and the fabm.yaml of the run (code
bacteria_docdyn.F90, lines ~298-332):
  rumB1    = sum * etB1 * eO2 * B1c                (potential uptake; eO2 taken as 1)
  substr   = sR1 * (R1c + rR2 R2c + rR3 R3c + sum_i RPc_i sRPiR1 / sR1)   (substrate-limited uptake)
  uptake   = min(rumB1, substr);  sat = substr / rumB1   (sat < 1: substrate-limited, > 1: capacity-limited)
Also: the substrate pools (R1, R2, R3, POM) and their share of the substrate term.
Usage: python tools/b1_limitation.py run1/parsac_column.nc[:label] [run2 ...] [--plot out.png]"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, yaml, netCDF4


def at10(d, v):
    h = np.asarray(d["h"][:, :, 0, 0]); zc = np.cumsum(h[:, ::-1], 1)[:, ::-1] - 0.5 * h
    k = np.abs(zc - 10).argmin(1); x = np.asarray(d[v][:, :, 0, 0]); return x[np.arange(len(x)), k]


def analyse(nc):
    d = netCDF4.Dataset(nc); inst = yaml.safe_load(open(Path(nc).parent / "fabm.yaml"))["instances"]
    p = {k: float(v) for k, v in inst["B1"]["parameters"].items() if not isinstance(v, bool)}
    cp = inst["B1"]["coupling"]
    t = pd.to_datetime(netCDF4.num2date(d["time"][:], d["time"].units, only_use_cftime_datetimes=False).astype(str))
    T = at10(d, "temp"); B = at10(d, "B1_c")
    et = np.maximum(0, p["q10"] ** ((T - 10) / 10) - p["q10"] ** ((T - 32) / 3))
    rum = p["sum"] * et * B
    sR1 = p.get("sR1", 1.0)
    parts = {"R1": at10(d, "R1_c"), "R2": at10(d, "R2_c") * p["rR2"], "R3": at10(d, "R3_c") * p["rR3"]}
    for i in range(1, int(p.get("nRP", 0)) + 1):
        rp = cp[f"RP{i}"]; parts[rp] = at10(d, f"{rp}_c") * p[f"sRP{i}R1"] / sR1
    sub = sR1 * sum(parts.values())
    df = pd.DataFrame(dict(T=T, B1=B, rum=rum, substr=sub, sat=sub / np.maximum(rum, 1e-12),
                           **{f"{k}_c": at10(d, f"{k}_c") for k in ("R1", "R2", "R3")},
                           **{f"share_{k}": v * sR1 / np.maximum(sub, 1e-12) for k, v in parts.items()}), index=t)
    return df


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("runs", nargs="+"); a.add_argument("--plot")
    o = a.parse_args(); res = {}
    for r in o.runs:
        nc, _, lab = r.partition(":"); res[lab or nc] = analyse(nc)
    pd.set_option("display.width", 200)
    for lab, df in res.items():
        m = df.groupby(df.index.month).mean()
        print(f"\n{lab}: monthly means at 10 m (sat < 1 = substrate-limited); fraction of days substrate-limited "
              f"{(df.sat < 1).mean():.2f}")
        print(m[["T", "B1", "R1_c", "R2_c", "R3_c", "sat"] + [c for c in df if c.startswith("share_")]].round(3).to_string())
    if o.plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        cols = ["#257de0", "#f47230", "#00b894"]
        fig, axs = plt.subplots(1, 2, figsize=(10, 3.2))
        for i, (lab, df) in enumerate(res.items()):
            m = df.groupby(df.index.month)
            axs[0].plot(range(1, 13), m.sat.median(), color=cols[i], lw=1.8, label=lab)
            axs[0].fill_between(range(1, 13), m.sat.quantile(.1), m.sat.quantile(.9), color=cols[i], alpha=.15, lw=0)
            axs[1].plot(range(1, 13), m.R1_c.mean(), color=cols[i], lw=1.8, label=f"{lab} R1 (labile)")
            axs[1].plot(range(1, 13), m.R2_c.mean(), color=cols[i], lw=1.2, ls="--", label=f"{lab} R2 (semi-labile)")
        axs[0].axhline(1, color="#777", lw=0.8); axs[0].set_yscale("log")
        axs[0].set_title("Substrate supply / uptake capacity (10 m; <1 = substrate-limited)", fontsize=9, loc="left")
        axs[1].set_title("DOC pools at 10 m (mg C m-3)", fontsize=9, loc="left"); axs[1].set_yscale("log")
        for ax in axs:
            ax.set_xticks(range(1, 13)); ax.set_xticklabels("JFMAMJJASOND"); ax.grid(axis="y", color="#e5e5e5", lw=.6)
            for s in ("top", "right"): ax.spines[s].set_visible(False)
            ax.legend(frameon=False, fontsize=7)
        fig.tight_layout(); fig.savefig(o.plot, dpi=130)
