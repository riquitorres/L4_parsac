"""Variant <base>_<name> (or <name>): set FABM parameters from a CSV (instance, parameter, value, apply, source, note)
in the station yamls of a base variant (2026-12-05). Rows with apply = 0 are listed but not applied.

Usage (repository root):
  python tools/apply_param_csv.py BASE params/<set>.csv NAME
  e.g.  python tools/apply_param_csv.py v1 params/v2_best.csv final
        -> setups/<ST>/fabm_v1_final.yaml (+ restart copied from the base; re-spin: parsac/spinup.py --save)
Parameters are replaced in the instance's parameters block, keeping the line's comment; a parameter missing from the
yaml is added at the end of that block (reported).
"""
import csv, re, shutil, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "parsac"))
from variants import STATIONS
base, csvf, name = sys.argv[1], sys.argv[2], sys.argv[3]
out = f"{base}_{name}"
rows = [r for r in csv.DictReader(l for l in open(csvf) if not l.startswith("#"))]


def fmt(v):
    s = str(v).strip()
    if s.lower() in ("true", "false"):
        return s.lower()
    if re.match(r"^[-+]?\d+$", s):
        return s                    # written as an integer: integer parameters (e.g. allo_mode) must stay integer
    return repr(float(s)) if re.match(r"^[-+0-9.eE]+$", s) else s


def params_block(txt, inst):
    m = re.search(rf"^  {re.escape(inst)}:\n", txt, flags=re.M)
    if m is None:
        return None
    n = re.search(r"^  \S", txt[m.end():], flags=re.M)
    end = m.end() + (n.start() if n else len(txt) - m.end())
    p = re.search(r"^(\s+)parameters:\s*\n", txt[m.end():end], flags=re.M)
    if p is None:
        return None
    ind = len(p.group(1)); a = m.end() + p.end()
    q = re.search(rf"^ {{0,{ind}}}[^\s#]", txt[a:end], flags=re.M)
    return a, a + (q.start() if q else end - a), ind + 2


for st in STATIONS:
    d = ROOT / "setups" / st
    txt = (d / f"fabm_{base}.yaml").read_text()
    n_set, added, skipped = 0, [], []
    for r in rows:
        if r.get("apply", "1").strip() != "1":
            skipped.append(f"{r['instance']}/{r['parameter']}"); continue
        blk = params_block(txt, r["instance"])
        if blk is None:
            raise SystemExit(f"{st}: instance {r['instance']} (or its parameters block) not found")
        a, b, ind = blk
        sub = txt[a:b]
        m = re.search(rf"^(\s+){re.escape(r['parameter'])}:[ \t]*([^#\n]*?)([ \t]*#.*)?$", sub, flags=re.M)
        val = fmt(r["value"])
        if m and re.match(r"^-?\d+$", m.group(2).strip()) and re.match(r"^-?\d+\.0$", val):
            val = val[:-2]          # keep integer parameters (e.g. ndeposition) integer: FABM rejects "3.0"
        if m:
            new = f"{m.group(1)}{r['parameter']}: {val}{m.group(3) or ''}"
            sub = sub[:m.start()] + new + sub[m.end():]
        else:
            sub = sub.rstrip("\n") + f"\n{' ' * ind}{r['parameter']}: {val}   # added from {Path(csvf).name}\n"
            added.append(f"{r['instance']}/{r['parameter']}")
        txt = txt[:a] + sub + txt[b:]; n_set += 1
    (d / f"fabm_{out}.yaml").write_text(txt)
    rs = d / f"restart_{base}.ncr"
    if rs.is_file():
        shutil.copy(rs, d / f"restart_{out}.ncr")
    print(f"{st}: fabm_{out}.yaml  {n_set} set, {len(added)} added {added[:6]}{'...' if len(added) > 6 else ''}, "
          f"{len(skipped)} not applied")
