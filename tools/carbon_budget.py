"""Carbon budget diagnostics at 10 m for an L4 run whose GOTM output 'budget' carries the FABM diagnostics listed in
work/v6cal4/budget/gotm.yaml (producers Cfix/fPIR1c/fPIR2c/fdPSappR2, M1 DOClk, zooplankton ingC_zoo/fZIRDc, bacteria
uptake per pool). Monthly climatology 2011-2018, mg C m-3 d-1, plus specific rates (d-1).
  1. DOC supply to bacteria by source vs bacterial uptake
  2. P41 and Z2: realised specific gross growth / ingestion vs their maximum rates
Usage: python tools/carbon_budget.py budget.nc [--plot out.png]"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4

P = ["P11", "P12", "P41", "P5"]; Z = ["Z1", "Z2", "Z3", "Z4"]


def load(nc):
    d = netCDF4.Dataset(nc)
    t = pd.to_datetime(netCDF4.num2date(d["time"][:], d["time"].units, only_use_cftime_datetimes=False).astype(str))
    h = np.asarray(d["h"][:, :, 0, 0]); zc = np.cumsum(h[:, ::-1], 1)[:, ::-1] - 0.5 * h
    k = np.abs(zc - 10).argmin(1); i = np.arange(len(k))
    g = lambda v: pd.Series(np.asarray(d[v][:, :, 0, 0])[i, k], index=t)
    return d, g


def budget(nc):
    d, g = load(nc)
    src = {}
    for p in P:
        src[f"{p} exudation (R1)"] = g(f"{p}_fPIR1c")
        src[f"{p} death (R2)"] = g(f"{p}_fPIR2c") + g(f"{p}_fdPSappR2")
    src["M1 leak (R1)"] = g("M1_DOClk")
    for z in Z:
        src[f"{z} DOC"] = g(f"{z}_fZIRDc")
    src["B1 own release"] = g("B1_fB1R1c") + g("B1_fB1R2c") + g("B1_fB1R3c")
    S = pd.DataFrame(src)
    U = pd.DataFrame({"B1 uptake R1": g("B1_fR1B1c"), "B1 uptake R2": g("B1_fR2B1c"), "B1 uptake R3": g("B1_fR3B1c"),
                      "B1 uptake POM": g("B1_fRPB1c")})
    # Cfix and ingC_zoo are specific rates (gC gC-1 d-1) in the code
    rates = pd.DataFrame({
        "P41 C (mg m-3)": g("P41_protCTot"),
        "P41 gross fixation (d-1)": g("P41_Cfix"),
        "P41 UmT (d-1)": g("P41_UmT"),
        "Z2 C (mg m-3)": g("Z2_ZooCtot"),
        "Z2 ingestion (d-1)": g("Z2_ingC_zoo"),
        "Z2 UmT (d-1)": g("Z2_UmT"),
        "Z2 GGE": g("Z2_GGE_C"),
    })
    for z in Z:
        rates[f"{z} ingestion (mg m-3 d-1)"] = g(f"{z}_ingC_zoo") * g(f"{z}_ZooCtot")
        rates[f"{z} to POC (mg m-3 d-1)"] = g(f"{z}_fZIRPc")
        rates[f"{z} to DOC (mg m-3 d-1)"] = g(f"{z}_fZIRDc")
    return S, U, rates


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("nc"); a.add_argument("--plot"); o = a.parse_args()
    S, U, R = budget(o.nc); pd.set_option("display.width", 250)
    m = lambda x: x.groupby(x.index.month).mean()
    Sm = m(S); Um = m(U)
    tot = Sm.sum(axis=1); up = Um.sum(axis=1)
    print("DOC supply by source at 10 m (mg C m-3 d-1), monthly mean; columns > 3% of the annual supply")
    keep = Sm.columns[(Sm.sum() / Sm.sum().sum()) > 0.03]
    T = Sm[keep].copy(); T["other"] = Sm.drop(columns=keep).sum(axis=1); T["total supply"] = tot; T["B1 uptake"] = up
    print(T.round(2).T.to_string())
    print("\nannual share of DOC supply (%):"); print((100 * Sm.sum() / Sm.sum().sum()).round(1).sort_values(ascending=False).to_string())
    print("\nP41 / Z2 rates and zooplankton C fate at 10 m (monthly mean):"); print(m(R).round(3).T.to_string())
    if o.plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        cols = ["#257de0", "#f47230", "#00b894", "#f2a600", "#a05fd4", "#8a8a8a", "#c9c9c9"]
        fig, ax = plt.subplots(figsize=(9, 3.6))
        bottom = np.zeros(12)
        for c, col in zip(list(keep) + ["other"], cols):
            v = T[c].values; ax.bar(range(1, 13), v, bottom=bottom, color=col, width=0.8, label=c, edgecolor="white", lw=1); bottom += v
        ax.plot(range(1, 13), T["B1 uptake"].values, color="#1a1a1a", lw=1.8, marker="o", ms=3, label="B1 uptake")
        ax.set_xticks(range(1, 13)); ax.set_xticklabels("JFMAMJJASOND"); ax.set_ylabel("mg C m$^{-3}$ d$^{-1}$")
        ax.set_title("DOC supply to bacteria at 10 m by source (cal4 best, 2011-2018 monthly mean)", fontsize=9, loc="left")
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        ax.grid(axis="y", color="#e5e5e5", lw=0.6); ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
        fig.tight_layout(); fig.savefig(o.plot, dpi=130)
