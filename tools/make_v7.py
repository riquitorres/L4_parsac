"""setups/L4/fabm_v7.yaml = fabm_v6.yaml + two structural changes (2026-12-16, from the cal4 carbon budget):
1. Zooplankton DOM from voided prey matter: fvdDOM (new DRAMA_zooplankton parameter; share of undigested prey C, N, P
   released as DOM; sloppy feeding, excretion, faecal leaching) and R1R2 (labile share of zooplankton DOC; declared
   but never read before 2026-12-16), written explicitly for Z1-Z4 so the calibration can free them.
   Values: fvdDOM 0 (off, as v6), R1R2 0.5.
2. Ciliates (Z3) as prey of Z4 (prey8): prey-specific parameters copied from the Z2 slot (prey6, also a protist
   grazer), CRi_p8 = median of tools/cri_prior.py (encounter model, setups/L4/groups/cri_traits.yaml).
3. Every zooplankton CRi set to the prior mean of parsac/parameters_v4.csv (encounter-model median,
   tools/cri_prior.py; prey outside the size window nearly off), so that CRi left out of a calibration sit at the
   encounter-model value. --keep-cri keeps the v6 values.
restart_v7.ncr = restart_v6.ncr (no new state variables). Needs a bin/gotm built after 2026-12-16 (fvdDOM, R1R2).
Usage: python tools/make_v7.py [--fvddom 0] [--cri-z4-z3 0.00158]"""
import argparse, shutil
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / "setups/L4"
a = argparse.ArgumentParser(); a.add_argument("--fvddom", type=float, default=0.0)
a.add_argument("--cri-z4-z3", type=float, default=0.00158); a.add_argument("--src", default=str(L4 / "fabm_v6.yaml"))
a.add_argument("--out", default=str(L4 / "fabm_v7.yaml")); a.add_argument("--keep-cri", action="store_true")
a.add_argument("--catalogue", default=str(ROOT / "parsac/parameters_v4.csv")); o = a.parse_args()

cfg = yaml.safe_load(open(o.src)); inst = cfg["instances"]
for z in ("Z1", "Z2", "Z3", "Z4"):
    inst[z]["parameters"].update(fvdDOM=o.fvddom, R1R2=0.5)
z4 = inst["Z4"]; p, c = z4["parameters"], z4["coupling"]
if "Z3" not in [v for k, v in c.items() if k.startswith("prey")]:
    n = int(p["nprey"]) + 1; src = [k for k, v in c.items() if k.startswith("prey") and v == "Z2"][0][4:]
    c[f"prey{n}"] = "Z3"; p["nprey"] = n
    for k in [k for k in list(p) if k.endswith(f"_p{src}")]:
        p[k[: -len(src)] + str(n)] = p[k]
    p[f"CRi_p{n}"] = o.cri_z4_z3
if not o.keep_cri:
    import csv
    for r in csv.DictReader(l for l in open(o.catalogue) if not l.startswith("#")):
        if "/CRi_p" in r["paths"] and r.get("mean"):
            for path in r["paths"].split(";"):
                g, par = path.split("/")
                inst[g]["parameters"][par] = float(r["mean"])
yaml.safe_dump(cfg, open(o.out, "w"), sort_keys=False)
r6 = L4 / "restart_v6.ncr"
if r6.is_file() and Path(o.out).parent == L4:
    shutil.copy2(r6, L4 / "restart_v7.ncr")
print("written", o.out)
