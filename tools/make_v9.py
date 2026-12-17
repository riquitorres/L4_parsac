"""setups/L4/fabm_v9.yaml = fabm_v8.yaml with Chl:C limits (ChlCm, ChlCo) and the initial slope alpha fixed from
the literature (2026-12-17). Before, ChlCo sat at ~0.48 x ChlCm (C:Chl floor 15-18 for P11/P5) and the calibration
pushed ChlCm to 0.13-0.14 (C:Chl 7) for P5/P2, so the model fitted Chl with ~14 mg C m-3 of autotrophs (obs ~31,
C:Chl median 39) and held P2 ~10x below the flow cytometry.

DRAMA (DRAMA_primary_producer.F90 / mixoplankton.F90): ChlCm = Chl:C reached in low light (operational target
ChlCm x Pinh(PAR)); ChlCo = floor of the nutrient-stress degradation of Chl. Units g Chl / g C.
                 ChlCm  ChlCo   alpha     basis
  P11 (cold diatoms, Chaetoceros socialis)   0.05  0.010  1.39e-5   diatom theta_max ~0.05-0.07, lowered for cold water (Geider 1987)
  P12 (warm diatoms, Guinardia delicatula)   0.04  0.008  1.39e-5   large cells, pigment packaging
  P41 (dinoflagellates, Scrippsiella)        0.02  0.005  1.39e-5   dinoflagellate C:Chl ~3x diatoms (Geider 1987)
  M1  (Karenia mikimotoi)                    0.02  0.005  1.39e-5   as P41 (no species data)
  P5  (Synechococcus)                        0.04  0.007  1.72e-5   theta_max 0.041 (Stawiarski et al. 2018); field cyanobacteria C:Chl ~100-130
  P2  (nano-flagellates incl. cryptophytes)  0.05  0.008  1.39e-5   picoeukaryote theta_max ~0.05 (Stawiarski et al. 2018)
alpha (g C g Chl-1 m2 umol-1) = alpha_B / 3600 with alpha_B (mg C mg Chl-1 h-1 (umol m-2 s-1)-1) of the Celtic Sea /
Western English Channel size classes at the surface (Tilstone et al. 2018 / remote sensing 10:1389): micro 0.050,
nano 0.050, pico 0.062. --keep-alpha keeps the v8 values (alpha left free in the calibration).
restart_v9.ncr = restart_v8.ncr (no new state variables).
Usage: python tools/make_v9.py [--keep-alpha]"""
import argparse, shutil
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / "setups/L4"
FIX = {"P11": (0.05, 0.010, 1.39e-5), "P12": (0.04, 0.008, 1.39e-5), "P41": (0.02, 0.005, 1.39e-5),
       "M1": (0.02, 0.005, 1.39e-5), "P5": (0.04, 0.007, 1.72e-5), "P2": (0.05, 0.008, 1.39e-5)}
a = argparse.ArgumentParser(); a.add_argument("--keep-alpha", action="store_true"); o = a.parse_args()
y = yaml.safe_load(open(L4 / "fabm_v8.yaml"))
for g, (cm, co, al) in FIX.items():
    p = y["instances"][g]["parameters"]
    old = (p.get("ChlCm"), p.get("ChlCo"), p.get("alpha"))
    p["ChlCm"], p["ChlCo"] = cm, co
    if not o.keep_alpha:
        p["alpha"] = al
    print(f"{g}: ChlCm {old[0]} -> {cm}, ChlCo {old[1]} -> {co}, alpha {old[2]} -> {p['alpha']}")
with open(L4 / "fabm_v9.yaml", "w") as f:
    f.write("# v9 (tools/make_v9.py): v8 with literature Chl:C limits" + ("" if o.keep_alpha else " and alpha") + "\n")
    yaml.safe_dump(y, f, sort_keys=False)
shutil.copy2(L4 / "restart_v8.ncr", L4 / "restart_v9.ncr")
print("wrote setups/L4/fabm_v9.yaml, restart_v9.ncr")
