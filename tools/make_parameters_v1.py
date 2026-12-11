"""Parameter catalogue parsac/parameters_v1.csv for the first L4 Morris screen (all candidates tier A; the screen
selects; review selected.txt by hand before calibrating).

Candidates = the parameter families freed in the 2025 L4 calibration (2024-ARF/parsac/optimize_gotm_L4_v4.py),
reduced to one row per group and process (100+ free parameters there, with uniform bounds and no priors):
  phytoplankton P11, P12, P41, P5: Um, Topt, alpha, RelPSm, ChlCm, MCopt (+ SiCopt for the diatoms)
  zooplankton Z1-Z4:   Um, Topt, MCm, CRi (factor on all prey capture rates of the predator: keeps the 2025 prey
                       preferences, moves the overall grazing pressure), AEm (factor on all prey assimilation
                       efficiencies), CRi_cann
  bacteria B1:         sum (maximum uptake)
  2025 'beta' (fraction of alpha) is not read by the current code and is not in the catalogue.

Prior mean = the fabm_v1.yaml value (factors: 1); bounds: log parameters yaml x/÷ F, Topt yaml ± 6 C; prior sd
blank = bounds at ±2 sd (catalogue.py). The 2025 bounds are noted where they are narrower.

Usage:  python tools/make_parameters_v1.py   -> parsac/parameters_v1.csv
"""
import csv
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]
Y = yaml.safe_load(open(ROOT / "setups/L4/fabm_v1.yaml"))["instances"]
COLS = ["name", "tier", "group", "mode", "paths", "min", "max", "log", "prior_sd", "variants", "requires", "in_v26",
        "note", "mean"]
rows = []


def row(name, group, paths, lo, hi, log, note="", mode="value"):
    rows.append(dict(name=name, tier="A", group=group, mode=mode, paths=";".join(paths), min=f"{lo:.4g}",
                     max=f"{hi:.4g}", log=int(log), prior_sd="", variants="all", requires="", in_v26=0, note=note,
                     mean=""))


def logrange(name, g, par, f, note=""):
    v = float(Y[g]["parameters"][par])
    row(name, g, [f"{g}/{par}"], v / f, v * f, True, note)


for g in ["P11", "P12", "P41", "P5"]:
    p = Y[g]["parameters"]
    logrange(f"{g}_Um", g, "Um", 2.0, "maximum growth; 2025 bounds 0.4-2")
    row(f"{g}_Topt", g, [f"{g}/Topt"], p["Topt"] - 6, p["Topt"] + 6, False, "2025 bounds 5-20")
    logrange(f"{g}_alpha", g, "alpha", 3.0, "initial slope P-I; 2025 bounds 1e-8-1e-4")
    row(f"{g}_RelPSm", g, [f"{g}/RelPSm"], 1.0, 4.0, True, "2025 bounds 1-3")
    logrange(f"{g}_ChlCm", g, "ChlCm", 2.5, "maximum Chl:C; 2025 bounds 0.01-0.15")
    row(f"{g}_MCopt", g, [f"{g}/MCopt"], 0.1, 0.6, False, "optimum metabolic C fraction; 2025 bounds 0.1-0.6")
    if "SiCopt" in p and p.get("SiCopt"):
        logrange(f"{g}_SiCopt", g, "SiCopt", 3.0, "optimum Si:C; 2025 bounds 0.01-0.5")

for g in ["Z1", "Z2", "Z3", "Z4"]:
    p = Y[g]["parameters"]
    n = int(p["nprey"])
    logrange(f"{g}_Um", g, "Um", 2.0, "2025 bounds 0.3-1.5")
    row(f"{g}_Topt", g, [f"{g}/Topt"], p["Topt"] - 6, p["Topt"] + 6, False, "2025 bounds 7-20")
    row(f"{g}_MCm", g, [f"{g}/MCm"], 0.1, 0.5, False, "2025 bounds 0.1-0.5")
    preys = ",".join(Y[g]["coupling"][f"prey{i}"] for i in range(1, n + 1))
    row(f"{g}_CRi", g, [f"{g}/CRi_p{i}" for i in range(1, n + 1)], 0.2, 5.0, True,
        f"factor on all capture rates (prey {preys}); 2025: each free, 1e-4-0.1", mode="factor")
    amax = max(float(p[f"AEm_p{i}"]) for i in range(1, n + 1))
    row(f"{g}_AEm", g, [f"{g}/AEm_p{i}" for i in range(1, n + 1)], 0.6, min(1.3, 0.99 / amax), False,
        f"factor on all assimilation efficiencies (max yaml {amax:g}: upper bound keeps AE < 1)", mode="factor")
    logrange(f"{g}_CRi_cann", g, "CRi_cann", 3.0, "cannibalism capture rate; 2025 bounds 1e-4-1e-2")

logrange("B1_sum", "B1", "sum", 2.0, "bacteria maximum uptake; 2025 bounds 0.8-2")

out = ROOT / "parsac/parameters_v1.csv"
with open(out, "w", newline="") as f:
    f.write("# v1 catalogue (tools/make_parameters_v1.py): L4 screen candidates; prior means = setups/L4/fabm_v1.yaml\n")
    w = csv.DictWriter(f, COLS)
    w.writeheader()
    w.writerows(rows)
print(f"wrote {out}: {len(rows)} parameters")
