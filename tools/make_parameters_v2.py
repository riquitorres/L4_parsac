"""Parameter catalogue parsac/parameters_v2.csv: candidates for the first Morris screen of the L4 set-up (base v4).

All rows tier A (the screen selects; review selected.txt). Prior mean = the fabm_v4.yaml value, clipped into the
bounds (catalogue.py), for the later calibration; the screen samples uniformly within the bounds.

Phytoplankton P11, P12, P41, P5 (bounds from the 0-D bloom fits, results/bloom_lab/fit_*.json):
  Um, alpha, Topt, ChlCm, Kt (factor on the nutrient half-saturations KtP/KtPo, KtNO3/KtNO3o, KtNH4/KtNH4o, KtSi),
  Dtho (basal mortality). alpha 1e-6 to 5e-5 for all: the 2025 P41 value (8.6e-8) cannot produce any of the 9 P41
  blooms. P5 Topt 16-30: below ~16 C Synechococcus crashes every July (2025 value 12.8).
Zooplankton Z1-Z4: one row per prey capture rate (CRi_p<i>), so the screen can tell which grazing link matters
  (parameters_v1.csv tied them in one factor per predator). Bounds span both the 2025 prior and the 2025 best value,
  /3 and x3 beyond (the 2025 calibration moved several by x0.005-x48). Plus Um, Topt, AEm (factor on all prey
  assimilation efficiencies, AE < 1), CRi_cann, Dtho; Z4 Minprey (overwintering food threshold).
Bacteria B1: sum (maximum uptake).

Usage:  python tools/make_parameters_v2.py   -> parsac/parameters_v2.csv
"""
import csv
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]
Y = yaml.safe_load(open(ROOT / "setups/L4/fabm_v4.yaml"))["instances"]
Y0 = yaml.safe_load(open(ROOT / "data/2025/fabm_L4_v4.yaml"))["instances"]       # 2025 prior
COLS = ["name", "tier", "group", "mode", "paths", "min", "max", "log", "prior_sd", "variants", "requires", "in_v26",
        "note", "mean"]
rows = []


def row(name, group, paths, lo, hi, log, note="", mode="value"):
    rows.append(dict(name=name, tier="A", group=group, mode=mode, paths=";".join(paths), min=f"{lo:.4g}",
                     max=f"{hi:.4g}", log=int(log), prior_sd="", variants="all", requires="", in_v26=0, note=note,
                     mean=""))


UM = dict(P11=(0.5, 2.5), P12=(0.5, 2.5), P41=(0.2, 1.5), P5=(0.6, 2.5))
TOPT = dict(P11=(4, 14), P12=(12, 26), P41=(14, 28), P5=(16, 30))
for g in ["P11", "P12", "P41", "P5"]:
    p = Y[g]["parameters"]
    row(f"{g}_Um", g, [f"{g}/Um"], *UM[g], True, "maximum growth; bloom-fit range")
    row(f"{g}_alpha", g, [f"{g}/alpha"], 1e-6, 5e-5, True, f"initial P-I slope; v4 {p['alpha']:.3g}")
    row(f"{g}_Topt", g, [f"{g}/Topt"], *TOPT[g], False, f"v4 {p['Topt']:.3g}")
    row(f"{g}_ChlCm", g, [f"{g}/ChlCm"], p["ChlCm"] / 2.5, min(p["ChlCm"] * 2.5, 0.2), True, "maximum Chl:C")
    kt = [f"{g}/{k}" for k in ("KtP", "KtPo", "KtNO3", "KtNO3o", "KtNH4", "KtNH4o", "KtSi") if p.get(k) is not None]
    row(f"{g}_Kt", g, kt, 0.3, 3.0, True, "factor on the nutrient half-saturation constants", mode="factor")
    row(f"{g}_Dtho", g, [f"{g}/Dtho"], 2e-4, 0.02, True, f"basal mortality (d-1); v4 {p['Dtho']:g}")

for z in ["Z1", "Z2", "Z3", "Z4"]:
    p, p0, c = Y[z]["parameters"], Y0[z]["parameters"], Y[z]["coupling"]
    n = int(p["nprey"])
    row(f"{z}_Um", z, [f"{z}/Um"], p["Um"] / 2, p["Um"] * 2, True, "maximum ingestion")
    row(f"{z}_Topt", z, [f"{z}/Topt"], p["Topt"] - 5, p["Topt"] + 5, False)
    amax = max(float(p[f"AEm_p{i}"]) for i in range(1, n + 1))
    row(f"{z}_AEm", z, [f"{z}/AEm_p{i}" for i in range(1, n + 1)], 0.6, min(1.5, 0.99 / amax), False,
        f"factor on all assimilation efficiencies (max v4 {amax:.2f})", mode="factor")
    for i in range(1, n + 1):
        v, v0 = float(p[f"CRi_p{i}"]), float(p0[f"CRi_p{i}"])
        row(f"{z}_CRi_{c[f'prey{i}']}", z, [f"{z}/CRi_p{i}"], min(v, v0) / 3, max(v, v0) * 3, True,
            f"capture rate of {c[f'prey{i}']} (prey{i}); 2025 prior {v0:.3g}, 2025 best {v:.3g}")
    v, v0 = float(p["CRi_cann"]), float(p0["CRi_cann"])
    row(f"{z}_CRi_cann", z, [f"{z}/CRi_cann"], min(v, v0) / 3, max(v, v0) * 3, True, "cannibalism")
    row(f"{z}_Dtho", z, [f"{z}/Dtho"], 0.002, 0.05, True, f"basal mortality; v4 {p['Dtho']:g}")
row("Z4_Minprey", "Z4", ["Z4/Minprey"], 10, 200, True, "food threshold for overwintering (mg C m-2); v4 50")
row("B1_sum", "B1", ["B1/sum"], Y["B1"]["parameters"]["sum"] / 2, Y["B1"]["parameters"]["sum"] * 3, True,
    "bacteria maximum uptake")

out = ROOT / "parsac/parameters_v2.csv"
with open(out, "w", newline="") as f:
    f.write("# v2 catalogue (tools/make_parameters_v2.py): first Morris screen of L4, base v4; prior mean = v4 yaml\n")
    w = csv.DictWriter(f, COLS); w.writeheader(); w.writerows(rows)
print(f"wrote {out}: {len(rows)} parameters")
