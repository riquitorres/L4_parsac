"""E1 observation files (setups/E1/obs_*.dat) and nutrient relaxation profiles (setups/E1/relax_*.dat) from the
Western Channel Observatory E1 data in 2024-ARF/data/E1.

Sources (raw copies kept in data/raw/E1/, see --raw):
  nutrients_e1_2002-2023.csv      bottle nutrients (BODC submission 2024, Woodward & Harris): 0, 10, 20, 30, 40, 60 m,
                                  umol/L (= mmol m-3); "N" = missing, "<" = below detection. Filtered and unfiltered
                                  samples of the same bottle are averaged. Samples were frozen before 2007 (less
                                  reliable, metadata): the relaxation climatology uses 2007 onwards.
  E1_WCO_monthly_timeseries_1903-2021_v2023.03.01.csv   WCO monthly means: DIC and TA at 0 and 60 m (2008-2020).
    Its nutrient and flow cytometry columns are the monthly means of the same samples (checked 2026-12-17: ratio 1.000,
    r >= 0.998 at 0, 10, 30, 60 m), so those come from the sample files (1-3 samples a month; AFC to 2024).

E1 differs from L4: 75 m deep and seasonally stratified. So
  - nutrient obs at all six bottle depths: 10 m as at L4 (obs_<v>.dat), the others obs_<v>_<z>m.dat. Targets
    (parsac/targets.py): 10 and 60 m (below the summer thermocline) by default, 0-40 m in the optional group
    "prof";
  - the relaxation profiles are depth-resolved monthly medians (0-60 m, 60 m value extended to the bottom), not the
    uniform column mean used at L4, so that the relaxation does not erase the summer gradient. With tau 90 d it
    only holds the long-term mean state (closed-column drift, handoff lesson 1).
  - TA relaxed to a constant (median of the 0 and 60 m monthly values) as at L4.

No chlorophyll or pigment file was found in data/E1 (2026-12-17): obs_chl.dat is written only if --chl is given
(a CSV with columns date, depth, chl [mg m-3]; e.g. the WCO E1 extracted-chl or HPLC series).

Output format as tools/make_obs_l4.py: "YYYY-MM-DD HH:MM:SS<TAB>value", model units, no sd column.
Usage:  python tools/make_obs_e1.py [--raw data/raw/E1] [--chl file.csv]
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DST = ROOT / "setups/E1"
RUN = ("2009-01-01", "2017-12-15")         # E1 run period (tools/make_e1_setup.py)
NUT = {"NITRATE+NITRITE": ("no3", "N3n", "nitrate + nitrite"), "PHOSPHATE": ("po4", "N1p", "phosphate"),
       "AMMONIA": ("nh4", "N4n", "ammonium"), "SILICATE": ("si", "N5s", "silicate")}
TIME = "10:00:00"
DEPTHS = (0, 10, 20, 30, 40, 60)           # E1 bottle depths; 10 m = obs_<v>.dat (as L4), others obs_<v>_<z>m.dat                          # sampling time not in the file


def write(s, name, note):
    s = s.dropna().sort_index()
    with open(DST / name, "w") as f:
        f.write(f"# {note}\n")
        for t, v in s.items():
            f.write(f"{t:%Y-%m-%d %H:%M:%S}\t{v:.5g}\n")
    n = int(((s.index >= RUN[0]) & (s.index < RUN[1])).sum())
    print(f"{name:24s} {len(s):5d} obs, {n:4d} in the run period, median {s.median():.3g}   {note}")
    return s


def read_nutrients(raw):
    f = next(Path(raw).glob("nutrients_e1_*.csv"))
    d = pd.read_csv(f, encoding="latin1", skiprows=[1])           # second line: units
    d["t"] = pd.to_datetime(d.Date, dayfirst=True) + pd.Timedelta(TIME)
    for c in NUT:
        d[c] = pd.to_numeric(d[c], errors="coerce")                # "N", "<" -> NaN
    # below detection: not used as 0 (log targets with a minimum handle the low end)
    return d.groupby(["t", "Depth"])[list(NUT)].mean().reset_index()


def relax_profiles(d, out, col, years=range(2007, 2024)):
    """Monthly median per sampling depth (2007-2023) at mid-month as GOTM profile records, surface first
    (up_down 2), the 60 m value extended to -500 m; one record per month for every year of `years`."""
    e = d[d.t.dt.year.isin(years)]
    clim = e.groupby([e.t.dt.month, "Depth"])[col].median().unstack()      # month x depth
    clim = clim.interpolate(axis=1, limit_direction="both")              # a missing depth in a month
    depths = list(clim.columns)
    with open(out, "w") as f:
        for y in range(2001, 2022):
            for m in range(1, 13):
                f.write(f"{y:04d}-{m:02d}-15 00:00:00 {len(depths) + 1} 2\n")
                for z in depths:
                    f.write(f"{-float(z) + 0.0:.1f} {clim.loc[m, z]:.4f}\n")
                f.write(f"-500.0 {clim.loc[m, depths[-1]]:.4f}\n")
    return clim


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", default=str(ROOT / "data/raw/E1"))
    ap.add_argument("--chl", default=None, help="CSV with date, depth, chl (mg m-3)")
    a = ap.parse_args()
    DST.mkdir(parents=True, exist_ok=True)

    nut = read_nutrients(a.raw)
    for col, (short, relax, long) in NUT.items():
        for z in DEPTHS:
            suffix = "" if z == 10 else f"_{z}m"
            s = nut[nut.Depth == z].set_index("t")[col]
            write(s, f"obs_{short}{suffix}.dat", f"{long}, {z} m, mmol m-3 (E1 bottles, filtered/unfiltered mean)")
        clim = relax_profiles(nut, DST / f"relax_{relax}.dat", col)
        print(f"  relax_{relax}.dat: monthly medians 2007-2023, 0 m {clim.iloc[:, 0].min():.2f}-"
              f"{clim.iloc[:, 0].max():.2f}, 60 m {clim.iloc[:, -1].min():.2f}-{clim.iloc[:, -1].max():.2f}")

    w = pd.read_csv(next(Path(a.raw).glob("E1_WCO_monthly_timeseries_*.csv")), encoding="latin1")
    w = w.dropna(subset=["Year", "Month"])
    w.index = pd.to_datetime(dict(year=w.Year.astype(int), month=w.Month.astype(int), day=15))
    write(w["E1_DIC_0m_micromol/kg"], "obs_dic.dat", "DIC, surface, umol kg-1 (WCO monthly means; model O3_c)")
    write(w["E1_DIC_60m_micromol/kg"], "obs_dic_60m.dat", "DIC, 60 m, umol kg-1 (WCO monthly means; model O3_c)")
    ta = pd.concat([w["E1_TA_0m_micromol/kg"], w["E1_TA_60m_micromol/kg"]]).dropna()
    print(f"TA median (0 and 60 m, {len(ta)} monthly values) {ta.median():.0f} umol/kg -> O3/TA relaxation constant "
          f"in tools/make_e1_setup.py")

    if a.chl:
        c = pd.read_csv(a.chl, parse_dates=["date"])
        c = c[(c.depth - 10).abs() < 1.5].groupby("date").chl.mean()
        write(c, "obs_chl.dat", f"total chlorophyll, 10 m, mg m-3 ({Path(a.chl).name})")
