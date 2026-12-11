"""L4 observation files for the calibration targets (setups/L4/obs_*.dat) from the 2025 extracted L4 data
(data/2025/obs/, copied from 2024-ARF/parsac/L4_v4; made by 2024-ARF/data/parsac_L4_obs.py, kept in data/2025/).

Output format (parsac TextFormat.DEPTH_INDEPENDENT): "YYYY-MM-DD HH:MM:SS<TAB>value", model units (mmol m-3,
mg C m-3, mg Chl m-3). No sd column: parsac estimates the sd per target (log10 scale), as for the Lake Erie in-situ
series. All years are written; calibrate.py uses those in the run period (2011-2018).

Depth: 10 m (the L4 sampling depth for microscopy; nutrients, chl and flow cytometry are also sampled at 10 m) for
everything except mesozooplankton (WP2 net, 0-50 m: column mean). The model is read at the layer whose centre is
nearest 10 m (targets.py AT10). The 2025 targets read layer [:,-10], which with the L4 grid (50 layers, ddu 2) is
centred at ~2.1 m.

Corrections of the 2025 flow-cytometry conversion (parsac_L4_obs.py, cells/mL -> mg C m-3 with
C = 0.22 pg C um-3 x pi/6 ESD^3):
  - bacteria: the 2025 file is LNA + HNAN (heterotrophic nanoflagellates) instead of LNA + HNA (high-DNA
    bacteria); rebuilt here as LNA + HNA from LNA.dat and HNA.dat (~3x the 2025 values at 10 m).
  - HNAN: converted with ESD 0.5 um (the bacterial value), giving 0.01 mg C m-3; rescaled to ESD 3 um
    (x (3/0.5)^3 = 216; median ~2 mg C m-3). ESD_HNAN below: CHECK against the L4 flow cytometry metadata.

Group mapping (2025 layout; sources as in the 2025 calibration except Z2):
  P11 winter diatoms      diat_winter_phototroph (microscopy)
  P12 summer diatoms      diat_summer_phototroph (microscopy)
  P41 photo-dinoflag.     dino_phototroph (microscopy)
  P5  cyanobacteria       SYN (flow cytometry, 10 m)
  Z1  het. nanoflag.      HNAN (flow cytometry, 10 m, ESD corrected)
  Z2  het. dinoflag.      dino_heterotroph (microscopy). The 2025 target used flagellate_heterotroph.
  Z3  ciliates            ciliate_heterotroph (microscopy; mixotrophic ciliates, ~10x more biomass, not used)
  Z4  mesozooplankton     total_mid_metazoa (copepods, column)
  B1  bacteria            LNA + HNA (flow cytometry, 10 m)
  chl, NO3+NO2, PO4, NH4, Si at 10 m; DIC, pH at the surface (2008-2014; optional group carb).

Usage:  python tools/make_obs_l4.py
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data/2025/obs"
DST = ROOT / "setups/L4"
ESD_HNAN_2025, ESD_HNAN = 0.5, 3.0      # um


def read(f, depth=None):
    """2025 file -> Series indexed by time. Files with a depth column (5 columns) are cut to `depth` (m, negative)."""
    rows = [l.split() for l in open(SRC / f) if l.strip() and not l.startswith("#")]
    if len(rows[0]) >= 5:
        d = pd.DataFrame([(r[0] + " " + r[1], float(r[2]), float(r[3])) for r in rows], columns=["t", "z", "v"])
        if depth is None:
            raise SystemExit(f"{f}: has depths, give one")
        d = d[(d.z - depth).abs() < 0.5]
    else:
        d = pd.DataFrame([(r[0] + " " + r[1], float(r[2])) for r in rows], columns=["t", "v"])
    s = pd.Series(d.v.values, index=pd.to_datetime(d.t)).sort_index()
    return s[~s.index.duplicated()].dropna()


def write(s, name, note):
    with open(DST / name, "w") as f:
        f.write(f"# {note}\n")
        for t, v in s.items():
            f.write(f"{t:%Y-%m-%d %H:%M:%S}\t{v:.5g}\n")
    n_run = int(((s.index >= "2011-01-01") & (s.index < "2019-01-01")).sum())
    print(f"{name:22s} {len(s):5d} obs, {n_run:4d} in 2011-2018, median {s.median():.3g}   {note}")


if __name__ == "__main__":
    DST.mkdir(parents=True, exist_ok=True)
    write(read("total_chl.dat", -10), "obs_chl.dat", "total chlorophyll, 10 m, mg m-3")
    write(read("NITRATE_NIT.dat", -10), "obs_no3.dat", "nitrate + nitrite, 10 m, mmol m-3")
    write(read("PHOSPHATE.dat", -10), "obs_po4.dat", "phosphate, 10 m, mmol m-3")
    write(read("AMMONIA.dat", -10), "obs_nh4.dat", "ammonium, 10 m, mmol m-3")
    write(read("SILICATE.dat", -10), "obs_si.dat", "silicate, 10 m, mmol m-3")
    write(read("diat_winter_phototroph.dat"), "obs_p11.dat", "winter diatoms (microscopy), 10 m, mg C m-3")
    write(read("diat_summer_phototroph.dat"), "obs_p12.dat", "summer diatoms (microscopy), 10 m, mg C m-3")
    write(read("dino_phototroph.dat"), "obs_p41.dat", "phototrophic dinoflagellates (microscopy), 10 m, mg C m-3")
    write(read("SYN.dat", -10), "obs_p5.dat", "Synechococcus (flow cytometry), 10 m, mg C m-3")
    hnan = read("HNAN.dat", -10) * (ESD_HNAN / ESD_HNAN_2025) ** 3
    write(hnan, "obs_z1.dat", f"heterotrophic nanoflagellates (flow cytometry, ESD {ESD_HNAN:g} um), 10 m, mg C m-3")
    write(read("dino_heterotroph.dat"), "obs_z2.dat", "heterotrophic dinoflagellates (microscopy), 10 m, mg C m-3")
    write(read("ciliate_heterotroph.dat"), "obs_z3.dat", "heterotrophic ciliates (microscopy), 10 m, mg C m-3")
    write(read("total_mid_metazoa.dat"), "obs_z4.dat", "mid-size metazoa (copepods; WP2 0-50 m), column mean, mg C m-3")
    lna, hna = read("LNA.dat", -10), read("HNA.dat", -10)
    write((lna + hna).dropna(), "obs_b1.dat", "bacteria LNA + HNA (flow cytometry), 10 m, mg C m-3")
    write(read("DIC.dat", 0), "obs_dic.dat", "DIC, surface, umol kg-1 (model O3_c)")
    write(read("calc.pH.dat", 0), "obs_ph.dat", "pH (calculated), surface")
