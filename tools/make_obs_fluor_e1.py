"""E1 CTD fluorescence (2008-04 to 2017-12, 162 casts; data/raw/E1/E1_Fluro_2008-2018.nc, made in 2018-19 by
2024-ARF/E1/input_code/Extracting_data_fluro_to_nc.py from the E1 CTD .asc files) -> optional chl proxy target.

Caveats (checked 2026-12-17 against HPLC total chl a at the same date and depth, 2009-2013, 201 pairs):
  - the extraction took whichever fluorescence column a cast had (FlCM, V3 = raw voltage, FlECO-AFL), so the units
    change between casts; the file's "uM" unit is wrong;
  - fluorescence / HPLC chl drifts from ~0.9 (2009) to ~0.3 (2013), and is lower in Q2-Q3 (quenching/physiology);
    log-log correlation per year 0.2-0.8; 2016 has a spike of 17.5 at 10 m.
So it is only a shape/timing proxy: log target with a fitted scale factor (as the Lake Erie phycocyanin proxy), in
the optional group "fluor" (not default); 2014-2017 only by default, where there is no HPLC (--all for every year).
E1_chl.nc from the same folder is the HPLC total chl a (identical to tools/make_obs_pigments_e1.py), not new data.

Output: setups/E1/obs_fluor.dat  (mean of the levels within 0.5 m of 10 m, per cast)
Usage:  python tools/make_obs_fluor_e1.py [--all]
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, netCDF4

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data/raw/E1/E1_Fluro_2008-2018.nc"

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true", help="all years (default: 2014 onwards, after the HPLC series)")
    a = ap.parse_args()
    d = netCDF4.Dataset(SRC)
    f = pd.DataFrame({"t": pd.to_datetime("1960-01-01") + pd.to_timedelta(d["time_ref"][:].astype("int64"), "s"),
                      "z": np.abs(d["depth_ref"][:]), "v": d["Fluro_ref"][:]})
    s = f[(f.z - 10).abs() <= 0.5].groupby("t").v.mean()
    s = s[s > 0]
    if not a.all:
        s = s[s.index >= "2014-01-01"]
    with open(ROOT / "setups/E1/obs_fluor.dat", "w") as out:
        out.write("# CTD fluorescence, 10 m, arbitrary units (mixed sensors; proxy: fitted scale factor)\n")
        for t, v in s.items():
            out.write(f"{t:%Y-%m-%d %H:%M:%S}\t{v:.5g}\n")
    print(f"obs_fluor.dat: {len(s)} casts {s.index.min():%Y-%m-%d} - {s.index.max():%Y-%m-%d}, median {s.median():.3g}")
