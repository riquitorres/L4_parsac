"""setups/L4/obs_p2.dat (nano-phytoplankton P2 = flow cytometry NEUK + CRYPTO, 10 m, same samples), obs_viab_p2.dat
(viability threshold 0.1 x mean, as tools/make_obs_comp.py) and obs_ratio_zoophyto_nano.dat (heterotrophs :
autotrophs with P2 on the autotroph side; tools/make_obs_comp.py logic). Coccolithophores excluded (2026-12-16).
Usage: python tools/make_obs_p2.py"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]; SET = ROOT / "setups/L4"
sys.path.insert(0, str(ROOT / "tools")); import make_obs_comp as M


def read(f):
    t, v = [], []
    for l in open(SET / f):
        if l[:1].isdigit():
            p = l.split(); t.append(" ".join(p[:2])); v.append(float(p[2]))
    return pd.Series(v, index=pd.to_datetime(t)).groupby(level=0).mean()


s = (read("obs_afc_neuk.dat") + read("obs_afc_crypto.dat")).dropna()
with open(SET / "obs_p2.dat", "w") as f:
    f.write("# nano-phytoplankton P2: flow cytometry NEUK (5.4 um) + CRYPTO (5.5 um), 10 m, mg C m-3\n")
    for t, x in s.items():
        f.write(f"{t:%Y-%m-%d %H:%M:%S}\t{x:.5g}\n")
w = s[(s.index >= "2011-01-01") & (s.index < "2019-01-01")]
print(f"obs_p2.dat: {len(s)} samples ({len(w)} in 2011-2018), median {w.median():.3g}, mean {w.mean():.3g}")
thr = M.viab("p2", "obs_p2.dat", 0.1); print(f"viability threshold P2 {thr:.3g} mg C m-3")
M.logratio(["obs_z1.dat", "obs_z2.dat", "obs_z3.dat", "obs_z4.dat"],
           ["obs_diat.dat", "obs_p41.dat", "obs_p5.dat", "obs_p2.dat"], "obs_ratio_zoophyto_nano.dat",
           "heterotrophs : autotrophs incl. nano-phytoplankton (mixed methods)")
