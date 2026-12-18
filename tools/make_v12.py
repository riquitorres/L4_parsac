"""setups/L4/fabm_v12.yaml = fabm_v11.yaml with P5 as picophytoplankton (Synechococcus + picoeukaryotes) (2026-12-18).

The P5 targets are now flow cytometry SYN + PEUK (tools/make_obs_afc.py, tools/make_obs_afc_e1.py). At L4 (10 m,
2007-2023) PEUK is 59 % of the pico carbon (median), stays at 3.5-5.5 mg C m-3 in Apr-Jun while SYN drops to 0.3-1.3,
and co-varies with SYN (log r 0.55, monthly anomalies 0.58). Western Channel picoeukaryotes are mostly Micromonas
(with Bathycoccus and Ostreococcus).
  Topt  22 (kept): Micromonas strains isolated from 10-14 C waters Topt 23.8 +- 0.6 C, from 16-18 C waters 22.6
        (Demory et al. 2019, ISME J 13:132); Synechococcus clade I ~22 C (v10)
  Tlow  8 -> 4: the same Micromonas strains grow down to ~ -0.7 C (16-18 C isolates ~4 C). In practice no
        effect at L4: 10 m temperature stays above ~8.5 C, and the v11 and v12 curves give the same Treg
        (0.84-0.93 by month). The SYN spring minimum is therefore not a temperature effect in the model either.
  ChlCm 0.04 -> 0.05: theta_max Synechococcus 0.041, Micromonas 0.053 (Stawiarski et al. 2018), carbon-weighted
        (0.41/0.59) 0.048
  ChlCo 0.007 -> 0.008
  alpha unchanged (already the picophytoplankton value, Tilstone et al. 2018); size: cri_traits.yaml P5 ESD
  [1.4, 2.1] -> [1.2, 2.5] um (SYN 1.72, PEUK 1.83; encounter CRi changes < 5 %, so parameters_v7.csv priors stay).
restart_v12.ncr = restart_v11.ncr (L4); setups/E1/restart_v12.ncr = the newest E1 restart of v9-v11 (no new state
variables since v9; without it E1 would cold-start from restart_init.ncr).
Prints the P5_Um factor for a warm start from a v9 calibration (cal7b) that keeps the mean L4 temperature
limitation (10 m, 2011-2018); the other groups keep the v10 factors.
Usage: python tools/make_v12.py"""
import shutil, sys, contextlib, io
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / "setups/L4"
NEW = dict(Tlow=4.0, ChlCm=0.05, ChlCo=0.008)
y = yaml.safe_load(open(L4 / "fabm_v11.yaml")); p = y["instances"]["P5"]["parameters"]
for k, v in NEW.items():
    print(f"P5: {k} {p.get(k)} -> {v}"); p[k] = v
with open(L4 / "fabm_v12.yaml", "w") as f:
    f.write("# v12 (tools/make_v12.py): v11 with P5 = picophytoplankton (Tlow 4, ChlCm 0.05, ChlCo 0.008)\n")
    yaml.safe_dump(y, f, sort_keys=False)
shutil.copy2(L4 / "restart_v11.ncr", L4 / "restart_v12.ncr")
E1 = ROOT / "setups/E1"
src = next((E1 / f"restart_{v}.ncr" for v in ("v11", "v10", "v9") if (E1 / f"restart_{v}.ncr").is_file()), None)
if src:
    shutil.copy2(src, E1 / "restart_v12.ncr"); print(f"setups/E1/restart_v12.ncr = {src.name}")
else:
    print("WARNING: no E1 restart for v9-v11; E1 would cold-start (parsac/spinup.py --stations E1 --save)")

sys.path.insert(0, str(ROOT / "tools/thermal"))
with contextlib.redirect_stdout(io.StringIO()):
    from net_growth_vs_T import read_temp10, treg   # noqa: E402
T10 = read_temp10(); T10 = T10[(T10.index >= "2011") & (T10.index < "2019")]
m = lambda q, T: treg(T, q["Topt"], q["Tlow"], q.get("Ea", 0.5), q.get("EH", 5),
                      q["EL"] if q.get("EL") is not None else -5)
v9 = yaml.safe_load(open(L4 / "fabm_v9.yaml"))["instances"]["P5"]["parameters"]
v11 = yaml.safe_load(open(L4 / "fabm_v11.yaml"))["instances"]["P5"]["parameters"]
for name, q in (("v9", v9), ("v11", v11), ("v12", p)):
    r = m(q, T10.values); mon = __import__("pandas").Series(r, index=T10.index).groupby(T10.index.month).mean()
    print(f"P5 {name} (Topt {q['Topt']}, Tlow {q['Tlow']}): mean Treg {r.mean():.2f}; monthly "
          + " ".join(f"{v:.2f}" for v in mon.values))
print(f"--init-scale P5_Um={m(v9, T10.values).mean() / m(p, T10.values).mean():.2f}  (from a v9 calibration)")
print("wrote setups/L4/fabm_v12.yaml, restart_v12.ncr")
