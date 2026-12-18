"""E1 flow cytometry (AFC, Tarran et al., Western Channel Observatory) from the raw yearly files -> carbon, and the
calibration obs files for P5 (picophytoplankton: SYN + PEUK), P2 (nano-phytoplankton: NEUK + CRYPTO, variants with P2) and B1
(bacteria). Same carbon conversion as tools/make_obs_afc.py (L4; its ESD and density tables and file reader are
imported, so the two stations stay consistent).

Raw files: data/raw/E1_AFC/ (copies of 2024-ARF/data/E1/E1_AFCdata_*.xlsx), 2014-2024, depths 2, 10, 20, 30, 40,
60 m. 2014-2015: sheet Sheet1, one row per sample; 2016 onwards: sheet AFC_Data, replicates as separate rows (from
2017), averaged here. The 2016 file repeats 2014-2015; for 2019 there are two versions (200113, 220830): the newest
file of each year wins (the date in the name; files without one are the oldest).

Not at E1: HNAN (heterotrophic nanoflagellates). The column is empty in every file 2014-2024, and the BODC metadata
of each file lists the E1 heterotrophs as HNA and LNA bacteria only (not measured, not missing); the WCO monthly
series has no E1 HNAN either. So there is no Z1 target and no HNAN:bacteria ratio at E1;
no microscopy, so no P11/P12/P41/Z2/Z3 targets (and no "comp" microscopy ratios).

Outputs:
  data/afc_E1.csv                    all samples (replicate means): date, depth, cells/mL and mg C m-3 per group
  setups/E1/obs_p5.dat               picophytoplankton SYN + PEUK carbon, 10 m (SYN only before v12, 2026-12-18)
  setups/E1/obs_p2.dat               NEUK + CRYPTO carbon, 10 m (as setups/L4/obs_p2.dat)
  setups/E1/obs_b1.dat               HNA + LNA carbon, 10 m
  setups/E1/obs_{p5,p2,b1}_<z>m.dat  the same at 2 (surface sample), 20, 30, 40 and 60 m
  setups/E1/obs_afc_<group>.dat      PEUK, NEUK, CRYPTO, COCCO, PCYSTIS, DINO at 10 m, for later use (as L4)
and the viability thresholds (0.1 x mean of the 10 m obs) for parsac/targets.py VIAB_E1.
Usage:  python tools/make_obs_afc_e1.py [--raw data/raw/E1_AFC]
"""
import argparse, glob, re, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_obs_afc import GROUPS, ESD, RHO, normalise          # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DST = ROOT / "setups/E1"
RUN = ("2009-01-01", "2017-12-15")         # E1 run period (tools/make_e1_setup.py)


def stamp(f):
    m = re.search(r"_(\d{6})\.xlsx$", f)
    return m.group(1) if m else "000000"


def write(s, name, note):
    s = s.dropna()
    with open(DST / name, "w") as f:
        f.write(f"# {note}\n")
        for t, v in s.items():
            f.write(f"{t:%Y-%m-%d %H:%M:%S}\t{v:.6g}\n")
    n = int(((s.index >= RUN[0]) & (s.index < RUN[1])).sum())
    print(f"{name:22s} {len(s):5d} obs, {n:4d} in the run period, median {s.median():.3g}   {note}")
    return s


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", default=str(ROOT / "data/raw/E1_AFC"))
    a = ap.parse_args()
    DST.mkdir(parents=True, exist_ok=True)
    parts = []
    for f in sorted(glob.glob(f"{a.raw}/E1_AFCdata_*.xlsx")):
        x = pd.ExcelFile(f)
        d = normalise(x.parse("AFC_Data" if "AFC_Data" in x.sheet_names else x.sheet_names[0]), f)
        d["stamp"] = stamp(f)
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    # newest file per (date, depth), then the mean of its replicate rows
    d = d[d.stamp == d.groupby(["date", "depth"]).stamp.transform("max")]
    num = [g for g in GROUPS if g in d]
    n_rep = d.groupby(["date", "depth"]).size().rename("n_rep")
    d = d.groupby(["date", "depth"])[num].mean().join(n_rep).reset_index()
    for g in num:
        d[g + "_C"] = d[g] * RHO[g] * np.pi / 6 * ESD[g] ** 3 * 1e-3
    d["BACT_C"] = d["HNA_C"] + d["LNA_C"]
    d["NANO_C"] = d["NEUK_C"] + d["CRYPTO_C"]
    d["PICO_C"] = d["SYN_C"] + d["PEUK_C"]                              # P5 since v12 (as make_obs_afc.py)
    (ROOT / "data").mkdir(exist_ok=True)
    d.to_csv(ROOT / "data/afc_E1.csv", index=False, float_format="%.6g")
    print(f"data/afc_E1.csv: {len(d)} samples, {d.date.dt.year.min()}-{d.date.dt.year.max()}, depths "
          f"{sorted(d.depth.unique().tolist())}, HNAN values: {int(d['HNAN'].notna().sum())}")

    z10 = d[(d.depth - 10).abs() < 1.5].set_index("date")
    p5 = write(z10["PICO_C"], "obs_p5.dat", "picophytoplankton SYN + PEUK (flow cytometry), 10 m, mg C m-3")
    p2 = write(z10["NANO_C"], "obs_p2.dat", "nano-phytoplankton NEUK + CRYPTO (flow cytometry), 10 m, mg C m-3")
    write(z10["BACT_C"], "obs_b1.dat", "bacteria HNA + LNA (flow cytometry, ESD 0.5 um), 10 m, mg C m-3")
    for z in (2, 20, 30, 40, 60):
        dz = d[(d.depth - z).abs() < 1.5].set_index("date")
        write(dz["PICO_C"], f"obs_p5_{z}m.dat", f"picophytoplankton SYN + PEUK (flow cytometry), {z} m, mg C m-3")
        write(dz["NANO_C"], f"obs_p2_{z}m.dat", f"nano-phytoplankton NEUK + CRYPTO (flow cytometry), {z} m, mg C m-3")
        write(dz["BACT_C"], f"obs_b1_{z}m.dat", f"bacteria HNA + LNA (flow cytometry), {z} m, mg C m-3")
    for g in ("SYN", "PEUK", "NEUK", "CRYPTO", "COCCO", "PCYSTIS", "DINO"):      # same set as L4 (make_obs_afc.py)
        write(z10[g + "_C"], f"obs_afc_{g.lower()}.dat", f"{g} (flow cytometry, ESD {ESD[g]} um), 10 m, mg C m-3")
    print(f"viability thresholds (0.1 x mean at 10 m) for parsac/targets.py VIAB_E1: "
          f"P5={0.1 * p5.mean():.3g}, P2={0.1 * p2.mean():.3g}")
