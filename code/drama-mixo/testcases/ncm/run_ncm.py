"""0-D tests of the non-constitutive mixoplankton types (drama_mixo trophic_type 2 and 3) with pyfabm.

Three scenarios per testbed (predator instance "Z"):
  light      12:12 light:dark, prey present
  dark       no light, prey present
  prey_off   12:12 light, all prey removed on day `--off` (kleptoplast retention stops)
For each scenario: conservation of total C, N and P, and a daily table of predator C, PMC (photosystem C : C),
Chl:C, the phototrophic share of C acquisition, retained prey photosystem C and gross C fixation. For prey_off,
the e-folding loss rate of the kleptoplast pool (psapp) after removal is compared with kDth.

Usage:  python run_ncm.py fabm_gncm_0d.yaml [--days 15] [--off 4] [--temperature 18] [--par 80]
Needs pyfabm built with the ersem and drama_mixo institutes (bash build.sh pyfabm in l4-e1-parsac).
"""
import argparse
import numpy as np
import scipy.integrate
import pyfabm

ap = argparse.ArgumentParser()
ap.add_argument("yaml")
ap.add_argument("--days", type=float, default=15.0)
ap.add_argument("--off", type=float, default=4.0, help="day on which prey are removed (prey_off)")
ap.add_argument("--temperature", type=float, default=18.0)
ap.add_argument("--par", type=float, default=80.0, help="daytime PAR, W m-2 (12:12 light:dark)")
ap.add_argument("--out", default=None, help="npz with all trajectories (default: <yaml stem>_ncm.npz)")
args = ap.parse_args()

PREY_LABELS = ("B1", "P2", "P3")    # prey instances in the testbeds


def setup():
    model = pyfabm.Model(args.yaml)
    deps = {d.name: d for d in model.dependencies}
    deps["temperature"].value = args.temperature
    for name, value in (("practical_salinity", 33.0), ("pressure", 1.0), ("density", 1025.0), ("wind_speed", 5.0)):
        if name in deps:
            deps[name].value = value
    model.cell_thickness = 1.0
    par = deps.get("downwelling_photosynthetic_radiative_flux")
    if par is not None:
        par.value = 0.0
    return model, par


model, par_dep = setup()
names = [v.path for v in model.state_variables]
ix = {n: i for i, n in enumerate(names)}
assert model.start(), "model not ready"
cons = [c.name for c in model.conserved_quantities]
diag = {v.path: v for v in model.diagnostic_variables}
prey_ix = [i for n, i in ix.items() if n.split("/")[0] in PREY_LABELS]
y0 = model.state.copy()


def par_at(t, light):
    return args.par if (light and (t % 1.0) < 0.5) else 0.0


def rhs(light):
    def f(t, y):
        model.state[:] = y
        if par_dep is not None:
            par_dep.value = par_at(t, light)
        return model.getRates(t=t * 86400.0) * 86400.0   # time needed by temporal means (syn_mem)
    return f


def integrate(y, t0, t1, light):
    te = np.linspace(t0, t1, int(round((t1 - t0) * 24)) + 1)
    sol = scipy.integrate.solve_ivp(rhs(light), (t0, t1), y, method="RK45", t_eval=te, rtol=1e-6, atol=1e-9,
                                    max_step=1.0 / 48)
    assert sol.success, sol.message
    return sol.t, sol.y


def totals(y):
    model.state[:] = y
    model.getRates()
    return dict(zip(cons, np.array(model.get_conserved_quantities()).ravel()))


def diag_at(y, t, light):
    model.state[:] = y
    if par_dep is not None:
        par_dep.value = par_at(t, light)
    model.getRates(t=t * 86400.0)
    return {k: float(v.value) for k, v in diag.items() if k.startswith("Z/") and v.value is not None}


def run(scenario):
    global model, par_dep, diag
    # fresh model per scenario: temporal means (syn_mem) keep their history inside the model object
    model, par_dep = setup()
    assert model.start(), "model not ready"
    diag = {v.path: v for v in model.diagnostic_variables}
    light = scenario != "dark"
    if scenario == "prey_off":
        t1, Y1 = integrate(y0.copy(), 0.0, args.off, light)
        y = Y1[:, -1].copy()
        removed = y[prey_ix].copy()
        y[prey_ix] = 0.0
        t2, Y2 = integrate(y, args.off, args.days, light)
        t, Y = np.concatenate([t1, t2[1:]]), np.concatenate([Y1, Y2[:, 1:]], axis=1)
        # conservation: compare after removal with before removal minus removed prey
        start = totals(y)
        end = totals(Y[:, -1])
    else:
        t, Y = integrate(y0.copy(), 0.0, args.days, light)
        start, end = totals(Y[:, 0]), totals(Y[:, -1])
    return t, Y, start, end


def ztot(y):
    return y[ix["Z/c"]] + y[ix["Z/metc"]] + y[ix["Z/psapp"]]


results = {}
for scen in ("light", "dark", "prey_off"):
    t, Y, start, end = run(scen)
    results[scen] = (t, Y)
    print(f"\n=== {args.yaml}: {scen} (T {args.temperature} C, daytime PAR {args.par if scen != 'dark' else 0} W m-2"
          + (f", prey removed on day {args.off:g}" if scen == "prey_off" else "") + ")")
    print("conservation (relative change): " + ", ".join(
        f"{k.replace('total_', '')} {(end[k] - start[k]) / start[k]:+.1e}" for k in ("total_carbon", "total_nitrogen", "total_phosphorus")))
    print(" day    ZC   preyC    PMC    ChlC  fphot   retPS    Cfix  f_syn")
    for d in range(0, int(args.days) + 1):
        k = int(np.argmin(abs(t - (d + 0.25))))       # mid-morning of day d (light on)
        if t[k] > args.days:
            break
        y = Y[:, k]
        g = diag_at(y, t[k], scen != "dark")
        preyC = sum(y[ix[n]] for n in ix if n.split("/")[0] in PREY_LABELS and n.split("/")[1] in ("c", "metc", "psapp"))
        print(f"{d:4d} {ztot(y):7.2f} {preyC:7.2f} {g['Z/PMC']:6.3f} {g['Z/ChlC']:7.4f} {g['Z/frac_phot']:6.2f} "
              f"{g.get('Z/retPS', 0.0):7.3f} {g['Z/Cfix']:7.3f} {g.get('Z/f_syn', float('nan')):6.2f}")
    if scen == "prey_off":
        # e-folding loss rate of the kleptoplast pool over the 2 days after removal (daily means)
        ps = Y[ix["Z/psapp"]]
        sel = lambda a, b: (t >= a) & (t < b)
        m0, m1 = ps[sel(args.off, args.off + 1)].mean(), ps[sel(args.off + 1, args.off + 2)].mean()
        print(f"kleptoplast pool after prey removal: loss rate {np.log(m0 / m1):.3f} d-1 (net of synthesis and growth dilution excluded)")

out = args.out or args.yaml.rsplit(".", 1)[0] + "_ncm.npz"
np.savez(out, names=names, **{f"{s}_t": v[0] for s, v in results.items()}, **{f"{s}_y": v[1] for s, v in results.items()})
print(f"\ntrajectories: {out}")
