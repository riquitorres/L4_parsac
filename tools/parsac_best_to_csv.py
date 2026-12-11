"""Best parameter set of a parsac results database -> params CSV for tools/apply_param_csv.py.

Works for any parsac (2025-2026 development version) database: every results row records the value written into
each yaml path ("gotm(<setup>):fabm.yaml:instances/<inst>/parameters/<par>") and the total "lnl". The row with the
highest finite lnl is taken (--rank N for the N-th best). Parameters the current code does not read (P* 'beta',
see tools/make_l4_yaml.py) are listed with apply = 0.

Usage (repository root):
  python tools/parsac_best_to_csv.py optimize_gotm_L4_v4.results.db params/L4_v4_2025best.csv
  python tools/apply_param_csv.py v1 params/L4_v4_2025best.csv 2025best     # -> setups/L4/fabm_v1_2025best.yaml
  python parsac/spinup.py --variant v1_2025best --cycles 10 --save; python parsac/calibrate.py --variant v1_2025best --test
"""
import argparse, csv, re, sqlite3
from pathlib import Path

UNREAD = {"beta", *(f"OptCR_p{i}" for i in range(1, 10))}   # OptCR_p*: encounter model only (swCI 0: unread)
PATH = re.compile(r":fabm\.yaml:instances/([^/]+)/parameters/([^/]+)$")

a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
a.add_argument("db"); a.add_argument("out"); a.add_argument("--rank", type=int, default=1)
a.add_argument("--top", type=int, default=0, help="also write the N best runs (lnl + all yaml values) to <out>_top<N>.csv")
p = a.parse_args()
con = sqlite3.connect(f"file:{p.db}?mode=ro", uri=True)
cols = [r[1] for r in con.execute('PRAGMA table_info("results")')]
pcols = [(c, *PATH.search(c).groups()) for c in cols if PATH.search(c)]
n_ok = con.execute('SELECT count(*) FROM results WHERE lnl IS NOT NULL AND lnl > -1e300').fetchone()[0]
row = con.execute(f'SELECT id, lnl, {", ".join(chr(34) + c + chr(34) for c, _, _ in pcols)} FROM results '
                  f'WHERE lnl IS NOT NULL AND lnl > -1e300 ORDER BY lnl DESC LIMIT 1 OFFSET {p.rank - 1}').fetchone()
if row is None:
    raise SystemExit(f"{p.db}: no finished run with a finite lnl")
rid, lnl, vals = row[0], row[1], row[2:]
seen = {}
for (c, inst, par), v in zip(pcols, vals):
    seen.setdefault((inst, par), v)      # one setup per station: the same master value at every station
Path(p.out).parent.mkdir(parents=True, exist_ok=True)
with open(p.out, "w", newline="") as f:
    f.write(f"# best set (rank {p.rank}) of {Path(p.db).name}: results id {rid}, lnl {lnl:.2f}, {n_ok} finished runs\n")
    w = csv.writer(f)
    w.writerow(["instance", "parameter", "value", "apply", "source", "note"])
    for (inst, par), v in seen.items():
        skip = par in UNREAD
        txt = f"{v:.6g}"
        txt = txt if re.search(r"[.eEn]", txt) else txt + ".0"     # keep reals real (apply_param_csv keeps ints)
        w.writerow([inst, par, txt, 0 if skip else 1, Path(p.db).name,
                    "not read by the current code" if skip else ""])
if p.top:
    names = [f"{i}/{q}" for _, i, q in pcols]
    keep = sorted(set(names), key=names.index)
    idx = [names.index(k) for k in keep]
    rows = con.execute(f'SELECT id, generation, lnl, {", ".join(chr(34) + pcols[i][0] + chr(34) for i in idx)} FROM results '
                       f'WHERE lnl IS NOT NULL AND lnl > -1e300 ORDER BY lnl DESC LIMIT {p.top}').fetchall()
    top = Path(p.out).with_name(Path(p.out).stem + f"_top{p.top}.csv")
    with open(top, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["id", "generation", "lnl"] + keep); w.writerows(rows)
    last = con.execute("SELECT max(generation), count(*) FROM results").fetchone()
    print(f"{top}: {len(rows)} best runs (database: {last[1]} runs, last generation {last[0]})")
print(f"{p.out}: {len(seen)} parameters from run {rid} (lnl {lnl:.2f}; {n_ok} finished runs in the database)")
