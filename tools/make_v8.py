"""setups/L4/fabm_v8.yaml = fabm_v7.yaml + a nano-phytoplankton group P2 (2026-12-16).

P2 = autotrophic nano-flagellates 2-10 um including cryptophytes, no coccolithophores; target: flow cytometry
NEUK + CRYPTO at 10 m (setups/L4/obs_p2.dat, median 16 mg C m-3 in 2011-2018; ESD 5.4 / 5.5 um).
Model ersem/drama_primary_producer, structure of P41 (flagellate, no Si, no sinking), parameters:
  Um 1.5 d-1, Topt 18, Tlow 2 (present all year at L4: winter median 9 mg C m-3), EH 8, EL -15, Ea 0.1
  alpha 2e-5 (between P41 and the diatoms/P5 of the cal4 best), ChlCm 0.06, ChlCo 0.029
  KtNH4 4, KtNO3 6 (small cells: between P5 and the diatoms), KtP 31, KtPo 3.1
  stoichiometry as P5 (NCopt 0.15, PCopt 0.04), RelPSm 1.44 (P5), PScdeg 0 / PSfmax 0.6 as v6
  These are starting values: Um, alpha, Topt, ChlCm, KtNO3 are free in the next calibration (parameters_v5.csv).
Grazers (prey-specific parameters copied from the slot of the most similar prey):
  Z1 (HNAN; from its P5 slot), Z2 (het. dinos; from its P41 slot), Z3 (ciliates; from its P5 slot),
  Z4 (copepods; from its P5 slot).
  CRi of P2 (--p2-cri): "start" (default) = values of the best 1-D start-point test from the cal4 best
  (tools/v8_sens.py, g_z3-0.1: Z1 2.34e-4, Z2 1.96e-3, Z3 0.1, Z4 2.52e-2); "encounter" = encounter-model medians
  (tools/cri_prior.py: Z1 0, Z2 8.6e-8, Z3 4.6e-3, Z4 9.4e-8; P2 then grows to ~45 mg C m-3 and ciliates to ~17).
restart_v8.ncr = restart_v7.ncr + P2 (P41's yaml initial state scaled to SEED mg C m-3 of C, uniform in depth).
For cal6 (warm start from cal4) build v7 first with the v6 CRi kept for the links left fixed (2026-12-16):
  python tools/make_v7.py --keep-cri --cri-z4-z3 0.000416 && python tools/make_v8.py
With the encounter-model CRi on the fixed links the cal4 members fall to lnl -3681 (HNAN, P5, Karenia, P2 die).
Usage: python tools/make_v8.py [--seed 1.0] [--p2-cri start|encounter]"""
import argparse, copy, shutil, sys
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / "setups/L4"
sys.path.insert(0, str(ROOT / "tools")); import cri_prior as C
a = argparse.ArgumentParser(); a.add_argument("--seed", type=float, default=1.0)
a.add_argument("--p2-cri", choices=("start", "encounter"), default="start"); o = a.parse_args()
START = {"Z1": 2.33953e-4, "Z2": 1.96271e-3, "Z3": 0.1, "Z4": 2.52257e-2}

cfg = yaml.safe_load(open(L4 / "fabm_v7.yaml")); old = cfg["instances"]
p2 = copy.deepcopy(old["P41"]); p2["long_name"] = "nano_phytoplankton"
p2["coupling"]["RP"] = old["P5"]["coupling"]["RP"]
p2["parameters"].update(Um=1.5, Topt=18.0, Tlow=2.0, EH=8.0, EL=-15.0, Ea=0.1, alpha=2.0e-5, ChlCm=0.06, ChlCo=0.029,
                        KtNH4=4.0, KtNO3=6.0, KtP=31.0, KtPo=3.1, NCo=0.05, NCopt=0.15, PCo=0.005, PCopt=0.04,
                        PCm=0.05, RelPSm=1.43563, PScdeg=0.0, PSfmax=0.6)
inst = {}
for k, v in old.items():
    inst[k] = v
    if k == "P5":
        inst["P2"] = p2
cfg["instances"] = inst

R = C.ranges(ROOT / "setups/L4/groups/cri_traits.yaml")
cri = {(z, p): m for z, p, m in zip(R.pred, R.prey, R.cri_med)}
if o.p2_cri == "start":
    cri.update({(z, "P2"): v for z, v in START.items()})
for z, src in (("Z1", "P5"), ("Z2", "P41"), ("Z3", "P5"), ("Z4", "P5")):
    p, c = inst[z]["parameters"], inst[z]["coupling"]
    if "P2" in [v for k, v in c.items() if k.startswith("prey")]:
        continue
    s = [k for k, v in c.items() if k.startswith("prey") and v == src][0][4:]
    n = int(p["nprey"]) + 1
    for k in [k for k in list(p) if k.endswith(f"_p{s}")]:
        p[k[: -len(s)] + str(n)] = p[k]
    p["nprey"] = n; c[f"prey{n}"] = "P2"; p[f"CRi_p{n}"] = float(cri[(z, "P2")])
    print(f"{z}: prey{n} = P2 (from the {src} slot), CRi {cri[(z, 'P2')]:.3g}")
yaml.safe_dump(cfg, open(L4 / "fabm_v8.yaml", "w"), sort_keys=False)

r7 = L4 / "restart_v7.ncr"
if not r7.is_file():
    sys.exit("restart_v7.ncr missing: run tools/make_v7.py first")
shutil.copy2(r7, L4 / "restart_v8.ncr")
import netCDF4, numpy as np
d = netCDF4.Dataset(L4 / "restart_v8.ncr", "a"); ref = d["P41_c"]
ini = p2["initialization"]; scale = o.seed / (ini["c"] + ini["metc"] + ini["psapp"])
units = {"c": "mg C/m^3", "metc": "mg C/m^3", "psapp": "mg C/m^3", "n": "mmol N/m^3", "p": "mmol P/m^3", "Chl": "mg/m^3"}
for k, u in units.items():
    name = f"P2_{k}"
    v = d[name] if name in d.variables else d.createVariable(name, "f8", ref.dimensions, fill_value=ref._FillValue)
    v.units = u; v.long_name = f"nano-phytoplankton {k}"; v.setncattr("path", f"P2/{k}")
    v[:] = np.full(ref.shape, ini[k] * scale)
d.close()
print("written", L4 / "fabm_v8.yaml", f"+ restart_v8.ncr (v7 restart + P2 at {o.seed} mg C m-3)")
