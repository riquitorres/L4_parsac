"""Composition and viability obs files for L4 (targets.py groups "comp" and "viab").

Composition ("comp"): ratios between observed categories counted by ONE method, mapped to model groups in
targets.COMP (the mapping, not the obs, changes with the functional-group layout). Microscopy only for now:
  obs_comp_diatfrac.dat    diatoms / (diatoms + phototrophic dinoflagellates + 0.1)        model (P11+P12) vs P41
  obs_comp_hdinofrac.dat   het. dinoflagellates / (het. dinos + ciliates + 0.1)             model Z2 vs Z3
The 0.1 mg C m-3 added to the denominator (same on both sides) keeps samples where both groups are near the
detection floor from dominating. No flow-cytometry ratio: SYN's partners (PEUK, NEUK, ...) have no model group.

Viability ("viab"): a penalty when a group's 365-day running mean at 10 m falls below a threshold, so that the
optimiser cannot buy a better fit elsewhere by letting a group die out (Morris screen v4: Z2 dead in 80 % of runs,
the best run had Z1-Z3 all dead). One pseudo-observation of 0 on 1 July of each year (obs_viab_<g>.dat);
targets.py compares min(log10(running mean / threshold), 0) with it, sd fixed at VIAB_SD. Thresholds
(targets.VIAB): 0.1 x the long-term mean of the 10 m observations; Z1 0.02 x (HNAN carbon is uncertain to a
factor ~5, the bound of its fitted scale factor). This script prints them.

Usage: python tools/make_obs_comp.py
"""
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SET = ROOT / "setups" / "L4"
OFFSET = 0.1


def read(name):
    t, v = [], []
    for l in open(SET / name):
        if l[:1].isdigit():
            t.append(l[:19]); v.append(float(l.split()[2]))
    return t, np.array(v)


def ratio(num, den, out, title):
    tn, a = read(num)
    td, b = read(den)
    assert tn == td, f"{num} and {den} have different sample dates"
    r = a / (a + b + OFFSET)
    with open(SET / out, "w") as f:
        f.write(f"# {title}; {num} / ({num} + {den} + {OFFSET}), 10 m\n")
        for t, x in zip(tn, r):
            f.write(f"{t}\t{x:.5f}\n")
    print(f"{out}: {len(r)} samples, median {np.median(r):.2f}")


def viab(g, src, factor=0.1):
    _, v = read(src)
    thr = factor * v.mean()
    with open(SET / f"obs_viab_{g}.dat", "w") as f:
        f.write(f"# viability pseudo-observations for {g.upper()}: 0 on 1 July (threshold {thr:.4g} mg C m-3 = "
                f"{factor:g} x mean of {src})\n")
        for y in range(1990, 2031):
            f.write(f"{y}-07-01 00:00:00\t0.0\n")
    return thr


if __name__ == "__main__":
    ratio("obs_diat.dat", "obs_p41.dat", "obs_comp_diatfrac.dat", "diatom fraction of diatoms + phototrophic dinos")
    ratio("obs_z2.dat", "obs_z3.dat", "obs_comp_hdinofrac.dat", "het. dinoflagellate fraction of het. dinos + ciliates")
    thr = {g: viab(g, f"obs_{g}.dat", 0.02 if g == "z1" else 0.1) for g in ("p41", "p5", "z1", "z2", "z3")}
    print("VIAB thresholds (copy into targets.VIAB if they changed):",
          ", ".join(f"{g.upper()}={v:.3g}" for g, v in thr.items()))
