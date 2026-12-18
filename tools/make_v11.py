"""setups/L4/fabm_v11.yaml = fabm_v10.yaml with the diatom grazing moved to size-plausible links (2026-12-18):
  - HNAN (Z1, 2-5 um) no longer graze P11 (Chaetoceros socialis, ~11 um cells in chains/colonies): CRi_p3 = 1e-6
    (encounter model: median 0, 95 % 0.004; cal7b had 0.42). In cal7b this link held the P11 spring bloom at ~0.5
    mg C m-3 (obs ~3.5) and fed the chain P11 -> HNAN -> ciliates; switched off alone, P11 rose to ~20 and the ciliates
    died out.
  - Ciliates (Z3) graze P11: new prey slot (prey-specific parameters copied from Z3's P2 slot), CRi = --z3-p11
    (encounter model: median 7.4e-4, 95 % 0.011, ceiling 0.23).
  - Heterotrophic dinoflagellates: Z2<-P11 (CRi_p5) is calibrated separately from Z2<-P12 (CRi_p1) in cal8
    (catalogue parameters_v7.csv); the yaml keeps the value it has.
restart_v11.ncr = restart_v10.ncr (no new state variables).
Usage: python tools/make_v11.py [--z3-p11 0.05]"""
import argparse, shutil
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / "setups/L4"
a = argparse.ArgumentParser(); a.add_argument("--z3-p11", type=float, default=0.05); o = a.parse_args()
y = yaml.safe_load(open(L4 / "fabm_v10.yaml")); I = y["instances"]
I["Z1"]["parameters"]["CRi_p3"] = 1e-6
p, c = I["Z3"]["parameters"], I["Z3"]["coupling"]
if "P11" not in [v for k, v in c.items() if k.startswith("prey")]:
    s = [k for k, v in c.items() if k.startswith("prey") and v == "P2"][0][4:]
    n = int(p["nprey"]) + 1
    for k in [k for k in list(p) if k.endswith(f"_p{s}")]:
        p[k[: -len(s)] + str(n)] = p[k]
    p["nprey"] = n; c[f"prey{n}"] = "P11"; p[f"CRi_p{n}"] = o.z3_p11
    print(f"Z3: prey{n} = P11 (from the P2 slot prey{s}), CRi {o.z3_p11:g}")
print("Z1: CRi_p3 (P11) = 1e-6")
with open(L4 / "fabm_v11.yaml", "w") as f:
    f.write("# v11 (tools/make_v11.py): v10 with HNAN off diatoms and ciliates on P11\n")
    yaml.safe_dump(y, f, sort_keys=False)
shutil.copy2(L4 / "restart_v10.ncr", L4 / "restart_v11.ncr")
print("wrote setups/L4/fabm_v11.yaml, restart_v11.ncr")
