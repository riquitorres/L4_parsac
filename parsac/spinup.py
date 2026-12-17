"""Spin up a model variant at each station and (optionally) save the end state as its parsac restart.

Runs N cycles of one year per station (gotm_spinup.sh; --stop sets the end of the cycle, default the end of the
first year of the setup: L4 2011) starting from the station restart (see variants.py), or from the initial
conditions in fabm.yaml with --cold, and writes the annual (column-mean) mean of the state variables in
parsac_column.nc per cycle to results/spinup_<variant>/drift_<ST>.csv (largest relative changes of the last cycle
printed; check TA and DIC as well as plankton: handoff lesson, closed-column alkalinity drift).
With --save the final state becomes setups/<ST>/restart_<variant>.ncr, which calibrate.py and monitor.py then use
for this variant. Do this once per variant with the executable you calibrate with.

Usage (repository root):
  python parsac/spinup.py --variant v1 --cold --cycles 15 --save
"""
import argparse, os, shutil, subprocess
from pathlib import Path
import numpy as np, netCDF4

import variants as V

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VARS = (["total_chlorophyll", "N1_p", "N3_n", "N4_n", "N5_s", "O2_o", "O3_c", "O3_TA", "B1_c", "R1_c", "R2_c", "R3_c",
         "R4_c", "R6_c", "R8_c"] + [f"P{i}_c" for i in (11, 12, 41, 5)] + [f"Z{i}_c" for i in (1, 2, 3, 4)])
STOP = {"L4": "2012-01-01 00:00:00", "E1": "2010-01-01 00:00:00"}       # end of the spin-up cycle per station (one forcing year)


def annual_means(f):
    d = netCDF4.Dataset(f); h = d["h"][:, :, 0, 0]
    out = {v: float(((d[v][:, :, 0, 0] * h).sum(1) / h.sum(1)).mean()) for v in VARS if v in d.variables}
    d.close(); return out


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--variant", required=True, help=", ".join(V.variants()))
    a.add_argument("--cycles", type=int, default=10)
    a.add_argument("--stations", default=",".join(V.STATIONS))
    a.add_argument("--gotm", default=str(ROOT / "bin/gotm"))
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--cold", action="store_true", help="start from the fabm.yaml initial conditions, not a restart")
    a.add_argument("--stop", default=None, help="end of each cycle (default per station, STOP)")
    a.add_argument("--save", action="store_true", help="save the final state as setups/<ST>/restart_<variant>.ncr")
    p = a.parse_args()
    out = ROOT / "results" / f"spinup_{p.variant}"
    dirs = V.prepare(p.variant, p.stations.split(","), work=ROOT / "work" / "spinup")
    env = dict(os.environ, GOTM_EXE=str(Path(p.gotm).resolve()), SPINUP_N=str(p.cycles), SPINUP_KEEP="1")
    if not p.cold:
        env["SPINUP_RESTART"] = "restart_init.ncr"
    pending, procs, failed = list(dirs), [], []
    while pending or procs:
        while pending and len(procs) < p.jobs:
            st = pending.pop(0)
            env_st = dict(env, SPINUP_STOP=p.stop or STOP.get(st, ""))
            procs.append((st, subprocess.Popen(["bash", str(HERE / "gotm_spinup.sh"), "--ignore_unknown_config"],
                                               cwd=dirs[st], env=env_st, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)))
            print(f"{st}: {p.cycles} cycles ...", flush=True)
        st, pr = procs.pop(0); pr.wait()
        if pr.returncode: failed.append(st); print(f"{st}: FAILED, see {dirs[st]}/gotm_cycle*.log"); continue
        out.mkdir(parents=True, exist_ok=True)
        rows = [annual_means(dirs[st] / f"parsac_column_cycle{k}.nc") for k in range(1, p.cycles + 1)]
        with open(out / f"drift_{st}.csv", "w") as f:
            f.write("cycle," + ",".join(rows[0]) + "\n")
            for k, r in enumerate(rows, 1): f.write(f"{k}," + ",".join(f"{v:.6g}" for v in r.values()) + "\n")
        if len(rows) > 1:
            ch = {v: abs(rows[-1][v] / rows[-2][v] - 1) if rows[-2][v] else 0 for v in rows[-1]}
            worst = sorted(ch.items(), key=lambda x: -x[1])[:5]
            print(f"{st}: last-cycle change " + ", ".join(f"{k} {100*v:.1f}%" for k, v in worst))
        if p.save:
            shutil.copy2(dirs[st] / "restart.nc", V.SETUPS / st / f"restart_{p.variant}.ncr")
            print(f"{st}: saved setups/{st}/restart_{p.variant}.ncr")
    if failed: raise SystemExit(f"failed: {', '.join(failed)}")
