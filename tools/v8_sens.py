"""v8 (nano-phytoplankton P2) start-point tests from the cal4 best (fvdDOM 0.25).

Variants are written as copies of work/v8test/v8_cal4_dom with fabm.yaml edits; run them with bin/gotm and
score with parsac/lnl.py (all target groups).
  enc      : P2 grazing CRi from the encounter model (make_v8.py defaults)
  analog   : P2 grazing CRi = the cal4 value of the slot it was copied from (Z1<-P5, Z2<-P41, Z3<-P5, Z4<-P5)
  *_um1    : P2 Um 1.0 instead of 1.5;  *_um12: 1.2
  g_z3-0.03_z4-0.0025 : analog, then the listed P2 grazing CRi set explicitly (any of z1..z4)
Usage: python tools/v8_sens.py make enc_um1 analog analog_um1 ...   |   python tools/v8_sens.py score [names]"""
import sys, shutil
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "work/v8test/v8_cal4_dom"
SLOT = {"Z1": (4, 2), "Z2": (7, 2), "Z3": (6, 1), "Z4": (9, 3)}   # P2 prey slot, cal4 slot it was copied from


def make(name):
    y = yaml.safe_load(open(BASE / "fabm.yaml"))
    I = y["instances"]
    if name.startswith(("analog", "g_")):
        for z, (s, src) in SLOT.items():
            I[z]["parameters"][f"CRi_p{s}"] = I[z]["parameters"][f"CRi_p{src}"]
    if name.startswith("g_"):
        for tok in name.split("_")[1:]:
            if tok[:1] == "z" and "-" in tok:
                z, v = tok.split("-", 1)
                I[z.upper()]["parameters"][f"CRi_p{SLOT[z.upper()][0]}"] = float(v)
    if name.endswith("_um1"):
        I["P2"]["parameters"]["Um"] = 1.0
    if name.endswith("_um12"):
        I["P2"]["parameters"]["Um"] = 1.2
    d = BASE.parent / name
    if d.exists():
        shutil.rmtree(d)
    shutil.copytree(BASE, d, ignore=shutil.ignore_patterns("parsac_column.nc", "*.log"))
    yaml.safe_dump(y, open(d / "fabm.yaml", "w"), sort_keys=False)
    print(d, {z: I[z]["parameters"][f"CRi_p{s}"] for z, (s, _) in SLOT.items()}, "Um", I["P2"]["parameters"]["Um"])


def score(names):
    sys.path.insert(0, str(ROOT / "parsac"))
    import numpy as np, pandas as pd, lnl as L, targets as T
    g = sorted({t[3] for t in T.TARGETS})
    r = {n: L.lnl(str(BASE.parent / n) if n != "cal4" else str(ROOT / "work/v6cal4/best"), "parsac_column.nc", g)
         for n in names}
    df = pd.DataFrame(r); df.loc["total"] = df.sum()
    print(df.round(1).to_string())
    med = {}
    for n in names:
        d = BASE.parent / n if n != "cal4" else ROOT / "work/v6cal4/best"
        row = {}
        for gname in ["P11", "P12", "P41", "P5", "P2", "Z1", "Z2", "Z3", "Z4", "B1"]:
            e = f"{gname}_c" if gname[0] in "ZB" else f"{gname}_protCTot"
            try:
                t, v = L.model_series(str(d / "parsac_column.nc"), T.AT10(e))
            except Exception:
                continue
            t = np.asarray(t); k = (t >= -2557) & (t < 365)     # days since 2018-01-01: 2011-2018
            row[gname] = np.median(v[k])
        med[n] = row
    print("\nmedian 2011-2018 at 10 m (mg C m-3)\n", pd.DataFrame(med).round(2).to_string())


if __name__ == "__main__":
    cmd, names = sys.argv[1], sys.argv[2:]
    if cmd == "make":
        for n in names: make(n)
    else:
        score(names)
