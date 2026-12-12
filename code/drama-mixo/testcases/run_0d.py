"""0-D test of drama_mixo/mixoplankton with pyfabm.

Integrates a testbed yaml and checks that total C, N and P are conserved.

Usage:  python run_0d.py [yaml] [days] [temperature] [--par W_m2] [--daylength h] [--prey-off]
  --par        mean PAR (W m-2); needed for phototrophic types (default 0)
  --daylength  hours of light per day (default 24 = constant light). With a
               light:dark cycle, PAR during the day is par*24/daylength.
  --prey-off   set all prey biomass to zero at the start (phototrophy + osmotrophy only)
Needs pyfabm built with -DFABM_INSTITUTES="ersem;drama_mixo".
"""
import argparse
import numpy as np
import scipy.integrate
import pyfabm

ap = argparse.ArgumentParser()
ap.add_argument("yaml", nargs="?", default="fabm_protozoo_0d.yaml")
ap.add_argument("days", nargs="?", type=float, default=30.0)
ap.add_argument("temperature", nargs="?", type=float, default=20.0)
ap.add_argument("--par", type=float, default=0.0)
ap.add_argument("--daylength", type=float, default=24.0)
ap.add_argument("--prey-off", action="store_true")
ap.add_argument("--out", default="run_0d_output.npz")
args = ap.parse_args()

model = pyfabm.Model(args.yaml)
deps = {d.name: d for d in model.dependencies}
deps["temperature"].value = args.temperature
for name, value in (("practical_salinity", 0.2), ("pressure", 1.0), ("density", 1000.0), ("wind_speed", 5.0)):
    if name in deps:
        deps[name].value = value
par_dep = deps.get("downwelling_photosynthetic_radiative_flux")
if par_dep is not None:
    par_dep.value = args.par
model.cell_thickness = 1.0

names = [v.path for v in model.state_variables]
ix = {n: i for i, n in enumerate(names)}
if args.prey_off:
    for n in names:
        if n.split("/")[0] in ("B1", "P1"):
            model.state[ix[n]] = 0.0
assert model.start(), "model not ready"
cons = [c.name for c in model.conserved_quantities]


def par_at(t):
    if args.daylength >= 24.0:
        return args.par
    return args.par * 24.0 / args.daylength if (t % 1.0) < args.daylength / 24.0 else 0.0


def dy(t, y):
    model.state[:] = y
    if par_dep is not None:
        par_dep.value = par_at(t)
    return model.getRates() * 86400.0  # pyfabm returns per second


t_eval = np.linspace(0.0, args.days, int(args.days * 24) + 1)
sol = scipy.integrate.solve_ivp(dy, (0.0, args.days), model.state.copy(), method="RK45",
                                t_eval=t_eval, rtol=1e-6, atol=1e-9,
                                max_step=(1.0 / 48 if args.daylength < 24.0 else np.inf))
assert sol.success, sol.message


def totals(y):
    model.state[:] = y
    model.getRates()
    return np.array(model.get_conserved_quantities()).ravel()


tot0, tot1 = totals(sol.y[:, 0]), totals(sol.y[:, -1])
print("conserved quantity             start          end      rel.change")
for name, a, b in zip(cons, tot0, tot1):
    if name in ("total_carbon", "total_nitrogen", "total_phosphorus", "total_silicate"):
        rel = (b - a) / a if a != 0 else b
        print(f"{name:26s} {a:12.5f} {b:12.5f} {rel:12.3e}")

photo = "Z/psapp" in ix
diag = {v.path: v for v in model.diagnostic_variables}
hdr = "day   Ztot     NC     PC    prey1c  prey2c   R1c     RPc    N4n    N1p"
if photo:
    hdr += "    N3n   ChlC   PMC   Cfix  fphot"
if "Z/s" in ix:
    hdr += "    N5s   SiC  SiCu"
print("\n" + hdr)
step = 24 * max(1, int(args.days // 15))
for k in range(0, len(sol.t), step):
    y = sol.y[:, k]
    C = y[ix["Z/c"]] + y[ix["Z/metc"]] + (y[ix["Z/psapp"]] if photo else 0.0)
    NC = y[ix["Z/n"]] * 14.0067 / C
    PC = y[ix["Z/p"]] * 30.973762 / C
    line = (f"{sol.t[k]:4.0f} {C:7.2f} {NC:6.3f} {PC:6.4f} {y[ix['B1/c']]:7.2f} {y[ix['P1/c']]:7.2f} "
            f"{y[ix['R1/c']]:7.2f} {y[ix['RP/c']]:7.1f} {y[ix['N4/n']]:6.2f} {y[ix['N1/p']]:6.3f}")
    if photo:
        # diagnostics at midday of that day
        kk = min(k + 6, len(sol.t) - 1)
        model.state[:] = sol.y[:, kk]
        if par_dep is not None:
            par_dep.value = par_at(sol.t[kk])
        model.getRates()
        g = lambda n: float(diag[n].value)
        line += (f" {y[ix['N3/n']]:6.2f} {g('Z/ChlC'):6.3f} {g('Z/PMC'):5.3f} {g('Z/Cfix'):6.3f} {g('Z/frac_phot'):5.2f}")
        if "Z/s" in ix:
            line += f" {y[ix['N5/s']]:6.2f} {g('Z/SiC'):5.3f} {g('Z/SiCu'):5.2f}"
    print(line)
print("min state value:", sol.y.min(), "at", names[np.unravel_index(sol.y.argmin(), sol.y.shape)[0]])
np.savez(args.out, t=sol.t, y=sol.y, names=names)
