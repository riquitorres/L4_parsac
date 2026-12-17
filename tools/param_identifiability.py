#!/usr/bin/env python
"""How well do the calibrations constrain each free parameter? Input for choosing what to fix (v33).

For each results database: the near-best evaluations are those within DLNL log-likelihood units of the run's best
(default 100). DLNL is wide because neither v31 nor v32b converged: within 10 units of the best there is exactly
1 evaluation in each, within 50 only 34 and 15, while 100 gives 632 and 413. So "width" below measures where the
search still had good sets late on, NOT a posterior credible interval; a narrow width means the optimiser stopped
moving that parameter, which can be real information or just a trade-off it settled into. For every free
parameter, in the transformed space parsac searches (log10 for log parameters):
  best        value of the best set
  p05, p95    5-95 % range among the near-best sets
  width       (p95 - p05) / (max - min): share of the allowed range still compatible with a near-best fit
  at_bound    best value within 2 % of the range from min or max
Then, across runs (e.g. v31 and v32b), whether the near-best ranges overlap and whether the best values agree.

Class (a suggestion, not a rule):
  constrained   width < 0.25 in every run, ranges overlap, not at a bound
  bound         at a bound in any run (the range, prior or model structure is pushing it)
  weak          width > 0.6 in any run (the targets hardly see it)
  drifting      ranges do not overlap between runs (it trades off against something that changed)
  moderate      everything else

Usage (repository root):
  python tools/param_identifiability.py results/calibrate_<v31>.results.db results/calibrate_<v32b>.results.db \\
      --catalogue parsac/parameters_v32.csv --out results/param_identifiability_v32b.csv [--dlnl 10]
"""
import argparse, csv, pickle, sqlite3
from pathlib import Path
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("dbs", nargs="+")
ap.add_argument("--catalogue", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--dlnl", type=float, default=100.0)
a = ap.parse_args()

cat = {r["name"]: r for r in csv.DictReader(l for l in open(a.catalogue) if not l.startswith("#"))}


def bounds(name):
    r = cat[name]
    lo, hi = float(r["min"]), float(r["max"])
    lg = r.get("log", "0").strip() in ("1", "True", "true")
    return (np.log10(lo), np.log10(hi), lg) if lg else (lo, hi, lg)


runs = {}
for db in a.dbs:
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    names = list(pickle.loads(con.execute("select parameters from config").fetchone()[0])["names"])
    df = pd.read_sql("SELECT * FROM results", con)
    con.close()
    df = df[df["exception"].isna() & np.isfinite(df["lnl"].astype(float))]
    best = df.loc[df["lnl"].astype(float).idxmax()]
    near = df[df["lnl"].astype(float) >= best["lnl"] - a.dlnl]
    tag = Path(db).name.replace(".results.db", "").split("_")[-1]
    runs[tag] = dict(names=names, best=best, near=near)
    print(f"{tag}: {len(df)} evaluations, best lnl {best['lnl']:.1f}, {len(near)} within {a.dlnl:g}")

rows = []
for name in cat:
    out = dict(name=name)
    per = []
    for tag, R in runs.items():
        free = next((n for n in R["names"] if n in (name, "log10_" + name)), None)
        if free is None:
            continue
        lo, hi, lg = bounds(name)
        v = R["near"][free].astype(float)
        b = float(R["best"][free])
        p05, p95 = np.percentile(v, [5, 95])
        back = (lambda x: 10 ** x) if lg else (lambda x: x)
        rng = hi - lo
        per.append(dict(tag=tag, b=b, p05=p05, p95=p95, width=(p95 - p05) / rng,
                        at=(b - lo) / rng < 0.02 and "min" or (hi - b) / rng < 0.02 and "max" or ""))
        out.update({f"{tag}_best": back(b), f"{tag}_p05": back(p05), f"{tag}_p95": back(p95),
                    f"{tag}_width": round((p95 - p05) / rng, 3), f"{tag}_at_bound": per[-1]["at"]})
        out.update(min=float(cat[name]["min"]), max=float(cat[name]["max"]), log=int(lg))
    if not per:
        continue
    overlap = max(p["p05"] for p in per) <= min(p["p95"] for p in per)
    out["overlap"] = int(overlap)
    if any(p["at"] for p in per):
        cls = "bound"
    elif len(per) > 1 and not overlap:
        cls = "drifting"
    elif any(p["width"] > 0.6 for p in per):
        cls = "weak"
    elif all(p["width"] < 0.25 for p in per):
        cls = "constrained"
    else:
        cls = "moderate"
    out["class"] = cls
    out["note"] = cat[name].get("note", "")
    rows.append(out)

# Trade-offs: among the near-best sets of the last run, pairs whose transformed values are strongly correlated
# cannot be separated by these targets - fixing one of the pair buys most of the other's identifiability.
R = runs[list(runs)[-1]]
X = R["near"][R["names"]].astype(float)
C = X.corr()
pairs = [(C.index[i], C.columns[j], C.iat[i, j]) for i in range(len(C)) for j in range(i + 1, len(C))
         if abs(C.iat[i, j]) > 0.3]
print("\nstrongest trade-offs among the near-best sets (|r| > 0.3):")
for u, v, r in sorted(pairs, key=lambda t: -abs(t[2]))[:25]:
    print(f"  {u.replace('log10_',''):18s} {v.replace('log10_',''):18s} r = {r:+.2f}")

res = pd.DataFrame(rows)
res.to_csv(a.out, index=False, float_format="%.5g")
last = list(runs)[-1]
show = ["name", "class", f"{last}_best", f"{last}_p05", f"{last}_p95", f"{last}_width"] + \
       [f"{t}_best" for t in runs if t != last] + ["overlap"]
pd.set_option("display.width", 200)
print(res[show].sort_values(["class", "name"]).to_string(index=False, float_format=lambda x: f"{x:.4g}"))
print(f"\nwritten {a.out}")
