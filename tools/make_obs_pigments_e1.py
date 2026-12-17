"""E1 HPLC pigments (Airs et al., WCO, BODC doi:10.5285/089dc5c5-1c47-37be-e053-6c86abc05e11, 2002-2013) ->
total chlorophyll a obs files and a tidy pigment table.

Raw file: data/raw/E1/WCO_E1pigments2002-2013.csv (copy of 2024-ARF/data/E1/RN-20261214054936_.../), header on
row 19; ug/L = mg m-3; depths 0, 10, 20 m (2002-2013) and 30, 40, 60 m (fewer casts). Absent values were recorded as
the effective limit of detection (metadata), so low values are LOD, not zero. Duplicates (same date and depth) are
averaged.

Model counterpart: total_chlorophyll vs [TChl a] (Chlide a + DVChl a + Chl a).
E1 pigments after 2013 are not published (BODC PML data inventory 2026-12: "2002-2013 submitted, 2014 pending";
contact Ruth Airs, PML). So in the E1 run period (2009-2017) the chl targets cover 2009-2013 only.

Outputs:
  data/pigments_E1.csv           date, depth and every pigment column (mg m-3), for later diagnostic-pigment use
  setups/E1/obs_chl.dat          TChl a at 10 m
  setups/E1/obs_chl_<z>m.dat     TChl a at 0, 20, 30, 40, 60 m (targets: 60 m default, others group "prof")
Usage:  python tools/make_obs_pigments_e1.py
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/E1/WCO_E1pigments2002-2013.csv"
DST = ROOT / "setups/E1"
RUN = ("2009-01-01", "2017-12-15")         # E1 run period (tools/make_e1_setup.py)


def read(f=RAW):
    d = pd.read_csv(f, encoding="latin1", header=None, skiprows=18, dtype=str)
    d.columns = [str(c).strip() for c in d.iloc[0]]
    d = d.iloc[1:].loc[:, lambda x: ~x.columns.duplicated()]
    d = d[d["Sampling date"].notna()]
    out = pd.DataFrame({"date": pd.to_datetime(d["Sampling date"], dayfirst=True) + pd.Timedelta("10h"),
                        "depth": pd.to_numeric(d["Depth (m)"]), "method": d["HPLC method; instrument"]})
    for c in d.columns:
        if c.startswith("["):
            out[c.strip("[]")] = pd.to_numeric(d[c], errors="coerce")
    num = [c for c in out.columns if c not in ("date", "depth", "method")]
    return out.groupby(["date", "depth"]).agg({**{c: "mean" for c in num}, "method": "first"}).reset_index()


def write(s, name, note):
    s = s.dropna()
    with open(DST / name, "w") as f:
        f.write(f"# {note}\n")
        for t, v in s.items():
            f.write(f"{t:%Y-%m-%d %H:%M:%S}\t{v:.5g}\n")
    n = int(((s.index >= RUN[0]) & (s.index < RUN[1])).sum())
    print(f"{name:20s} {len(s):4d} obs, {n:4d} in the run period, median {s.median():.3g}   {note}")


if __name__ == "__main__":
    d = read()
    d.to_csv(ROOT / "data/pigments_E1.csv", index=False, float_format="%.5g")
    print(f"data/pigments_E1.csv: {len(d)} samples {d.date.min():%Y-%m-%d} - {d.date.max():%Y-%m-%d}")
    for z in (0, 10, 20, 30, 40, 60):
        s = d[d.depth == z].set_index("date")["TChl a"]
        write(s, "obs_chl.dat" if z == 10 else f"obs_chl_{z}m.dat",
              f"total chlorophyll a (HPLC, WCO E1 2002-2013), {z} m, mg m-3")
