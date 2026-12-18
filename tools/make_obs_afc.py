"""L4 flow cytometry (AFC, Tarran et al., Western Channel Observatory) from the raw yearly files -> carbon, and the
calibration obs files for P5 (Synechococcus), Z1 (heterotrophic nanoflagellates) and B1 (bacteria).

Raw files: data/raw/L4_AFC/ (copies of 2024-ARF/data/L4_AFC): L4_AFC_GAT_2007-2015.csv (three header layouts),
L4_AFCdata_2016-2023_*.xlsx (sheet AFC_Data). Cells per mL, mean of replicates (n = 3 phytoplankton and bacteria,
2 HNAN), "_Var" / second block = 1 SD; -99 = missing. All depths kept.

Carbon (mg C m-3) = cells/mL x C per cell (pg) x 1e-3, C per cell = density x pi/6 ESD^3:
  - phytoplankton ESD: medians of the size-fractionation experiments at L4, 2013-2014
    (L4_Medians_Summy_WCO_Data_Paper.xlsx): SYN 1.72, PEUK 1.83, NEUK 5.40, COCCO 11.90, CRYPTO 5.48, DINO 15.05 um;
    PCYSTIS 4.95 um (2025 value: single Phaeocystis cells 3-6 um); density 0.22 pg C um-3 (COCCO 0.285)
  - HNAN (heterotrophic nanoflagellates): no L4 size; ESD_HNAN (default 3 um, --esd-hnan), 0.22 pg C um-3
    (Borsheim & Bratbak 1987). The 2025 files used 0.5 um (bacterial size), i.e. 216x less carbon
  - bacteria: HNA + LNA at 0.5 um, 0.22 pg C um-3 (14 fg C per cell). The 2025 bacteria file was LNA + HNAN
Full precision is kept (the 2025 files were rounded to 0.01 mg C m-3, which left HNAN on a few discrete values).

Outputs:
  data/afc_L4.csv                 all samples: date, depth, cells/mL and SD per group, mg C m-3 per group
  setups/L4/obs_p5.dat            picophytoplankton SYN + PEUK carbon, 10 m (SYN only before v12, 2026-12-18)
  setups/L4/obs_z1.dat            HNAN carbon, 10 m (ESD_HNAN)
  setups/L4/obs_b1.dat            HNA + LNA carbon, 10 m
  setups/L4/obs_afc_<group>.dat   the other groups at 10 m (PEUK, NEUK, CRYPTO, COCCO, PCYSTIS, DINO), for later use
Usage:  python tools/make_obs_afc.py [--raw data/raw/L4_AFC] [--esd-hnan 3]
"""
import argparse, glob, re
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
GROUPS = ["SYN", "PEUK", "NEUK", "COCCO", "CRYPTO", "PCYSTIS", "DINO", "HNAN", "HNA", "LNA"]
ESD = dict(SYN=1.72, PEUK=1.83, NEUK=5.40, COCCO=11.90, CRYPTO=5.48, PCYSTIS=4.95, DINO=15.05, HNAN=3.0, HNA=0.5, LNA=0.5)
RHO = dict.fromkeys(GROUPS, 0.22) | dict(COCCO=0.285)


def clean(c):
    c = str(c).replace("?", "").replace("[cells/mL]", "").strip()
    return {"TOTAL\nEUKAR": "TotEuk", "CRYP": "CRYPTO", "PCYS": "PCYSTIS"}.get(c, c)


def read_csv(f):
    lines = open(f, encoding="latin1").read().splitlines()
    k = next(i for i, l in enumerate(lines) if re.match(r'^(Date,|Cruise)', l))
    d = pd.read_csv(f, skiprows=k, encoding="latin1")
    return d


def normalise(d, src):
    cols, seen = {}, set()
    for c in d.columns:
        cc = clean(c)
        if re.search(r"yyyy|^Date$", cc):
            cols[c] = "date"
        elif re.search(r"[Dd]epth", cc):
            cols[c] = "depth"
        elif cc.endswith("_Var") or cc.endswith("_var"):
            cols[c] = cc[:-4].replace("PCYSTI", "PCYSTIS").replace("PCYSTISS", "PCYSTIS") + "_sd"
        elif re.sub(r"\.1$", "", cc) in GROUPS:
            g = re.sub(r"\.1$", "", cc)
            cols[c] = g + "_sd" if (cc.endswith(".1") or g in seen) else g
            seen.add(g)
    d = d.rename(columns=cols)[[c for c in cols.values() if c in ("date", "depth") or c.split("_")[0] in GROUPS]]
    d = d.loc[:, ~d.columns.duplicated()]
    t = d["date"].astype(str).str.strip()
    dt = pd.to_datetime(t, format="%d/%m/%Y", errors="coerce")
    for fmt in ("%Y-%m-%d", "%Y-%m-%dT%H:%M", "%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S"):
        dt = dt.fillna(pd.to_datetime(t, format=fmt, errors="coerce"))
    d["date"] = dt.dt.normalize() + pd.Timedelta("10h")      # sampling time not in all files: 10:00 as in 2025
    for c in d.columns:
        if c != "date":
            d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=["date", "depth"])
    num = [c for c in d.columns if c not in ("date", "depth")]
    d[num] = d[num].where(d[num] >= 0)                        # -99 and other negatives = missing
    d["source"] = Path(src).name
    return d


def write(s, name, note):
    with open(ROOT / "setups/L4" / name, "w") as f:
        f.write(f"# {note}\n")
        for t, v in s.dropna().items():
            f.write(f"{t:%Y-%m-%d %H:%M:%S}\t{v:.6g}\n")
    n = int(((s.index >= "2011-01-01") & (s.index < "2019-01-01")).sum())
    print(f"{name:22s} {s.notna().sum():5d} obs, {n:4d} in 2011-2018, median {s.median():.3g}   {note}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", default=str(ROOT / "data/raw/L4_AFC"))
    ap.add_argument("--esd-hnan", type=float, default=3.0)
    a = ap.parse_args()
    ESD["HNAN"] = a.esd_hnan
    parts = []
    for f in sorted(glob.glob(f"{a.raw}/L4_AFC_GAT_*.csv")):
        parts.append(normalise(read_csv(f), f))
    for f in sorted(glob.glob(f"{a.raw}/L4_AFCdata_*.xlsx")):
        if "NODATAHERE" in f:
            continue
        parts.append(normalise(pd.read_excel(f, sheet_name="AFC_Data"), f))
    d = pd.concat(parts, ignore_index=True).sort_values(["date", "depth"])
    d = d.drop_duplicates(subset=["date", "depth"], keep="last")
    for g in GROUPS:
        if g in d:
            d[g + "_C"] = d[g] * RHO[g] * np.pi / 6 * ESD[g] ** 3 * 1e-3
    d["BACT_C"] = d["HNA_C"] + d["LNA_C"]
    (ROOT / "data").mkdir(exist_ok=True)
    d.to_csv(ROOT / "data/afc_L4.csv", index=False, float_format="%.6g")
    years = d.date.dt.year
    print(f"data/afc_L4.csv: {len(d)} samples, {years.min()}-{years.max()}, depths "
          f"{sorted(d.depth.round(1).unique().tolist())[:8]}")
    z10 = d[(d.depth - 10).abs() < 1.5].set_index("date")
    # P5 = picophytoplankton: Synechococcus + picoeukaryotes (2026-12-18, v12; before: SYN only). PEUK is 59 % of
    # pico carbon (median) and fills the Synechococcus spring minimum; the two co-vary (log r 0.55, anomalies 0.58).
    write(z10["SYN_C"] + z10["PEUK_C"], "obs_p5.dat",
          f"picophytoplankton SYN + PEUK (flow cytometry, ESD {ESD['SYN']} / {ESD['PEUK']} um), 10 m, mg C m-3")
    write(z10["SYN_C"], "obs_afc_syn.dat", f"SYN (flow cytometry, ESD {ESD['SYN']} um), 10 m, mg C m-3")
    write(z10["HNAN_C"], "obs_z1.dat",
          f"heterotrophic nanoflagellates (flow cytometry, ESD {ESD['HNAN']:g} um assumed), 10 m, mg C m-3")
    write(z10["BACT_C"], "obs_b1.dat", "bacteria HNA + LNA (flow cytometry, ESD 0.5 um), 10 m, mg C m-3")
    for g in ("PEUK", "NEUK", "CRYPTO", "COCCO", "PCYSTIS", "DINO"):
        write(z10[g + "_C"], f"obs_afc_{g.lower()}.dat", f"{g} (flow cytometry, ESD {ESD[g]} um), 10 m, mg C m-3")
