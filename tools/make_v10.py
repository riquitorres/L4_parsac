"""setups/L4/fabm_v10.yaml = fabm_v9.yaml with the temperature curves (Topt, Tlow) fixed from the literature
(2026-12-18; claude.ai project doc claude/thermal_response_from_L4_data.md). Ea, EH, EL unchanged.
  group  taxon                         Topt  Tlow  evidence
  P11    Chaetoceros socialis          13    4     southern strains fastest at 13 C, northern at 2.5-8 C (Degerlund et al. 2012)
  P12    Guinardia delicatula          20    8     no lab curve; summer bloomer, cultures kept at 18 C (low confidence)
  P41    Scrippsiella trochoidea       20    10    temperate strains 11-22 C (culture collections)
  M1     Karenia mikimotoi             22    12    Topt 22.3-22.5 C (Chinese strain), 24-25 C (Japanese strains)
  P5     Synechococcus clade I         22    8     Norwegian Sea clade I Topt ~22 C; English Channel ROS8604 26 C (Pittera et al. 2014)
  P2     cryptophytes (Teleaulax)      18    4     temperate T. amphioxeia 17.6 C (Gaillard et al. 2020)
Tlow values are judgement (growth through the L4 winter, 8 C). The current curves gave Treg at 8 C of 0.01 (P41), 0.18 (P5),
0.34 (P12) and at 16 C of 0.20 (P11).
Note: Q10alpha, Q10enz and Q10up use Topt as reference temperature, so moving Topt also rescales alpha, RuBisCO and uptake
affinity at a given temperature (Q10alpha 1.3: alpha at 13 C changes by 1.3**((Topt_old - Topt_new)/10)).
restart_v10.ncr = restart_v9.ncr.
Um factors: computed against the Topt/Tlow of fabm_v9.yaml, or with --ref against a calibrated fabm.yaml (e.g. the
cal7b best run folder). Use --ref for a warm start: cal7b calibrated P11_Topt (10.4, yaml 8.4) and P2_Topt (23.3,
yaml 18), so against fabm_v9.yaml their factors are wrong (P11 0.70 instead of 0.88, P2 1.00 instead of 0.93).
Usage: python tools/make_v10.py [--ref results/monitor_v9_cal7b/runs/best/v9/L4/fabm.yaml]"""
import argparse, shutil
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / "setups/L4"
ap = argparse.ArgumentParser(); ap.add_argument("--ref", default=str(L4 / "fabm_v9.yaml")); A = ap.parse_args()
FIX = {"P11": (13, 4), "P12": (20, 8), "P41": (20, 10), "M1": (22, 12), "P5": (22, 8), "P2": (18, 4)}
y = yaml.safe_load(open(L4 / "fabm_v9.yaml"))
for g, (to, tl) in FIX.items():
    p = y["instances"][g]["parameters"]
    print(f"{g}: Topt {p.get('Topt')} -> {to}, Tlow {p.get('Tlow')} -> {tl}")
    p["Topt"], p["Tlow"] = float(to), float(tl)
with open(L4 / "fabm_v10.yaml", "w") as f:
    f.write("# v10 (tools/make_v10.py): v9 with literature temperature curves (Topt, Tlow)\n")
    yaml.safe_dump(y, f, sort_keys=False)
shutil.copy2(L4 / "restart_v9.ncr", L4 / "restart_v10.ncr")

# Um factors that keep the mean temperature limitation at L4 (10 m, 2011-2018) as it was in v9, for a warm start
# from a v8/v9 calibration: calibrate.py --init-scale P11_Um=<f> ...  (Um is the rate at Topt)
import sys
sys.path.insert(0, str(ROOT / "tools/thermal"))
from net_growth_vs_T import read_temp10, treg   # noqa: E402  (importing runs that script's figures)
T10 = read_temp10(); T = T10[(T10.index >= "2011") & (T10.index < "2019")].values
v9 = yaml.safe_load(open(A.ref))["instances"]
print(f"Um factors against the temperature curves in {A.ref}")
fac = []
for g in FIX:
    pa, pb = v9[g]["parameters"], y["instances"][g]["parameters"]
    m = lambda p: treg(T, p["Topt"], p["Tlow"], p.get("Ea", 0.5), p.get("EH", 5),
                       p["EL"] if p.get("EL") is not None else -5).mean()
    f = m(pa) / m(pb); fac.append(f"{g}_Um={f:.2f}")
    print(f"{g}: Topt {pa['Topt']:.3g} -> {pb['Topt']:.3g}; mean Treg at L4 ref {m(pa):.2f}, v10 {m(pb):.2f}, Um factor {f:.2f}")
print("--init-scale " + " ".join(fac))
print("wrote setups/L4/fabm_v10.yaml, restart_v10.ncr")
