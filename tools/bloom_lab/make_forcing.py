"""Hourly forcing for the 0-D bloom lab from a 1-D GOTM run of a variant over the whole forcing period (2002-2019):
temperature and salinity at 10 m, PAR at 10 m and averaged over the surface mixed layer, mixed-layer depth
(2002-01-08, the first T/S profile, to 2020-01-01).

Why the 1-D model: a 0-D box at a fixed depth sees far more light than cells mixed over the L4 column in winter and
early spring, which is what sets bloom timing. The mixed layer = from the surface down to where temperature first
differs from the surface layer by more than 0.2 C (at least 10 m, at most the bottom); PAR = FABM light_parEIR
(W m-2), so the light the variant's own attenuation gives.

Usage (repository root):  python tools/bloom_lab/make_forcing.py --variant v1_2025best
  -> results/bloom_lab/forcing_<variant>.csv (time, T10, S10, PAR10, PARml, mld)   (~8 min: 18 model years)
"""
import argparse, os, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4 as nc

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "parsac"))
import variants as V

a = argparse.ArgumentParser()
a.add_argument("--variant", default="v1_2025best")
a.add_argument("--start", default="2002-01-08 00:00:00")   # T/S profiles start 2002-01-07 12:00
a.add_argument("--stop", default="2020-01-01 00:00:00")
a.add_argument("--dT", type=float, default=0.2, help="temperature threshold for the mixed layer (C)")
p = a.parse_args()
st = V.STATIONS[0]
run = V.prepare(p.variant, [st], work=ROOT / "work" / "bloom_forcing", quiet=True)[st]
g = (run / "gotm.yaml").read_text()
g = re.sub(r"(\n  start: ).*", rf"\g<1>{p.start}", g)
g = re.sub(r"(\n  stop: ).*", rf"\g<1>{p.stop}", g)
g = re.sub(r"(\n  load: ).*", r"\g<1>true", g)       # biology from the variant's restart (2011 state)
assert g.rstrip().split("\noutput:")[-1].count("\n") and "\nrestart:" in g.split("\noutput:")[0], "expect output: last"
g = g[:g.index("\noutput:")] + """
output:
  bloom_forcing:
    format: netcdf
    time_unit: hour
    time_step: 1
    time_method: mean
    variables:
    - source: h
    - source: temp
    - source: salt
    - source: light_parEIR
"""
(run / "gotm.yaml").write_text(g)
shutil.copy(run / "restart_init.ncr", run / "restart.nc")
print(f"running GOTM {p.start} - {p.stop} in {run} ...", flush=True)
r = subprocess.run([str(ROOT / "bin/gotm"), "--ignore_unknown_config"], cwd=run, stdout=open(run / "gotm.log", "w"),
                   stderr=subprocess.STDOUT)
if r.returncode:
    raise SystemExit(f"GOTM failed, see {run}/gotm.log")
d = nc.Dataset(run / "bloom_forcing.nc"); d.set_auto_mask(False)
t = nc.num2date(d["time"][:], d["time"].units, only_use_cftime_datetimes=False)
h, T, S, L = (d[v][:, :, 0, 0] for v in ("h", "temp", "salt", "light_parEIR"))
d.close()
zb = np.cumsum(h[:, ::-1], axis=1)[:, ::-1]           # depth of the layer bottom below the surface (index -1 = surface)
zc = zb - 0.5 * h
k10 = np.argmin(np.abs(zc - 10.), axis=1)
ix = np.arange(len(t))
mixed = (np.abs(T - T[:, -1:]) <= p.dT)               # layers within dT of the surface layer
# mixed layer = contiguous from the surface: first layer (from the top) outside the threshold ends it
first_out = np.where((~mixed)[:, ::-1].any(axis=1), (~mixed)[:, ::-1].argmax(axis=1), h.shape[1])
mld = np.array([zb[n, h.shape[1] - k] if k > 0 else h[n, -1] for n, k in enumerate(first_out)])
mld = np.clip(mld, 10., zb[:, 0])
inml = zc <= mld[:, None]
parml = (L * h * inml).sum(1) / (h * inml).sum(1)
out = pd.DataFrame({"time": t, "T10": T[ix, k10], "S10": S[ix, k10], "PAR10": L[ix, k10], "PARml": parml, "mld": mld})
dst = ROOT / "results/bloom_lab" / f"forcing_{p.variant}.csv"
dst.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(dst, index=False, float_format="%.4g")
print(f"{dst}: {len(out)} hours; mld median {np.median(mld):.1f} m (Jan-Mar {np.median(mld[[x.month <= 3 for x in t]]):.1f} m)")
