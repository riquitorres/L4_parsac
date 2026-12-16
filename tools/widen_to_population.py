"""Copy a parameter catalogue and widen the bounds of the rows that would clip the final population of an earlier
calibration (x/÷ margin), keeping the prior means. Used for cal6 (2026-12-16): parameters_v5.csv has encounter-model
CRi ranges that would clip the cal4 warm start by up to 70x; parameters_v5w.csv widens them to the cal4 population.
Usage: python tools/widen_to_population.py parsac/parameters_v5.csv parsac/parameters_v5w.csv \
         results/calibrate_v6_cal4.results.db parsac/cal6_v8_params.txt [--margin 2]"""
import argparse, csv, io, sqlite3
import numpy as np

a = argparse.ArgumentParser()
a.add_argument("src"); a.add_argument("dst"); a.add_argument("db"); a.add_argument("names")
a.add_argument("--margin", type=float, default=2.0); a.add_argument("--last", type=int, default=3,
               help="generations at the end of the run that make up the population")
o = a.parse_args()
names = [l.strip() for l in open(o.names) if l.strip() and not l.startswith("#")]
c = sqlite3.connect(o.db)
cols = [r[1] for r in c.execute("pragma table_info(results)")]
gmax = c.execute("select max(generation) from results").fetchone()[0]
lines = open(o.src).read().splitlines()
rows = list(csv.DictReader(io.StringIO("\n".join(lines[1:])))); fields = list(rows[0].keys())
changed = []
for r in rows:
    n = r["name"]
    if n not in names:
        continue
    col = f"log10_{n}" if f"log10_{n}" in cols else (n if n in cols else None)
    if col is None:
        continue
    v = np.array([x[0] for x in c.execute(f'select "{col}" from results where generation > ? and lnl is not null',
                                          (gmax - o.last,))], float)
    if col.startswith("log10_"):
        v = 10 ** v
    lo, hi = float(r["min"]), float(r["max"])
    if v.min() >= lo and v.max() <= hi:
        continue                      # population inside: bounds kept (no widening of rows that would not clip)
    nlo, nhi = min(lo, v.min() / o.margin), max(hi, v.max() * o.margin)
    if r["log"] != "1":
        nlo, nhi = min(lo, v.min()), max(hi, v.max())
    if (nlo, nhi) != (lo, hi):
        r["min"], r["max"] = f"{nlo:.4g}", f"{nhi:.4g}"
        r["note"] = (r["note"] + f"; widened {lo:.4g}-{hi:.4g} -> {r['min']}-{r['max']} to hold the final population "
                     f"of {o.db.split('/')[-1]} (x/÷{o.margin:g})").lstrip("; ")
        changed.append(f"{n}: {lo:.3g}-{hi:.3g} -> {r['min']}-{r['max']} (population {v.min():.3g}-{v.max():.3g})")
out = io.StringIO(); w = csv.DictWriter(out, fieldnames=fields, lineterminator="\n"); w.writeheader(); w.writerows(rows)
hdr = lines[0] + (f" {o.dst.split('/')[-1]}: copy with bounds widened to hold the final population of "
                  f"{o.db.split('/')[-1]} (tools/widen_to_population.py).")
open(o.dst, "w").write(hdr + "\n" + out.getvalue())
print("\n".join(changed))
