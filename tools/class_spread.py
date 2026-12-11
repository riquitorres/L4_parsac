"""Spread (IQR) of the log-likelihood of each target class across Morris screens -> targets.CLASS_SPREAD.

Also prints each class's share of the variance of the weighted total, unweighted and with the current
CLASS_WEIGHTS / CLASS_SPREAD, as a check that no class dominates.

Usage: python tools/class_spread.py results/screen_v1
       (each folder needs design.json; the database is results/<folder name>.results.db)
"""
import json, sqlite3, sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "parsac"))
import targets as T  # noqa: E402


def class_lnl(folder):
    folder = Path(folder)
    db = folder.parent / f"{folder.name}.results.db"
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    df = pd.read_sql("SELECT * FROM results", con)
    con.close()
    labels = {k: v for k, v in json.loads((folder / "design.json").read_text())["labels"].items() if ":obs" in v}
    L = df[[c for c in df.columns if c in labels]].astype(float).rename(columns=labels)
    L = L[[c for c in L.columns if c.split(":")[1] in T.CLASS]].dropna()
    return L.T.groupby(lambda c: T.CLASS[c.split(":")[1]]).sum().T


def shares(cl, w):
    tot = (cl * pd.Series(w)[cl.columns]).sum(axis=1)
    return {c: np.cov(cl[c] * w[c], tot)[0, 1] / tot.var() for c in cl}


if __name__ == "__main__":
    cls = [class_lnl(f) for f in sys.argv[1:]]
    iqr = pd.concat([c.quantile(.75) - c.quantile(.25) for c in cls], axis=1)
    iqr.columns = [Path(f).name for f in sys.argv[1:]]
    iqr["mean"] = iqr.mean(axis=1)
    print("IQR of class lnl:\n" + iqr.round(1).to_string())
    print("\nCLASS_SPREAD = dict(" + ", ".join(f"{c}={v:.1f}" for c, v in iqr["mean"].items()) + ")")
    # weights with the spreads now in targets.py (a class missing there gets their median, as in
    # targets.target_weights) and with the spreads of these screens
    cur = dict(T.CLASS_SPREAD)
    med = sorted(cur.values())[len(cur) // 2]
    variants = [("current", {c: cur.get(c, med) for c in iqr.index}), ("new", iqr["mean"].to_dict())]
    for vlab, spread in variants:
        T.CLASS_SPREAD.clear(); T.CLASS_SPREAD.update(spread)
        f = T.class_factors(T.CLASS_WEIGHTS, list(iqr.index))
        print(f"\nclass weights w_c ({vlab} spreads):", ", ".join(f"{c} {v:.2f}" for c, v in f.items()))
        for name, c in zip(iqr.columns, cls):
            for lab, w in ([("unweighted", {k: 1.0 for k in c})] if vlab == "current" else []) + [(f"w_{vlab}", f)]:
                s = shares(c, w)
                print(f"{name:20s} {lab:10s} " + "  ".join(f"{k} {100 * v:.0f}%" for k, v in
                                                           sorted(s.items(), key=lambda t: -t[1])))
    T.CLASS_SPREAD.clear(); T.CLASS_SPREAD.update(cur)
