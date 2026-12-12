"""Shared helpers for the 0-D literature testcases of drama_mixo/mixoplankton.

Builds pyfabm yaml set-ups from ERSEM pools plus mixoplankton instances, and
integrates them with a fixed-step Heun scheme (host-like time step), returning
hourly states and selected diagnostics.
"""
import numpy as np
import yaml
import pyfabm

CM, NM, PM = 12.011, 14.0067, 30.973762
UE_TO_W = 1.0 / 4.57        # umol photons m-2 s-1 -> W m-2 (PAR)

COUPLING = {"N1p": "N1/p", "N4n": "N4/n", "R1c": "R1/c", "R1n": "R1/n", "R1p": "R1/p", "R2c": "R2/c",
            "RPc": "RP/c", "RPn": "RP/n", "RPp": "RP/p", "RPs": "RP/s", "O2o": "O2/o", "O3c": "O3/c"}

# Lab flasks/field incubations exchange with air: switch off pH limitation/mortality.
# The DRAMA tolerance curve still regulates growth inside [pHmin, pHmax], and the
# range narrows with cell health (pHCuH); a very wide range and pHCuH = 0 make
# pHreg ~1 (> 0.99 for pH 6-10.5).
NO_PH_EFFECTS = {"pHopt": 8.0, "pHmin": -40.0, "pHmax": 56.0, "pHCuH": 0.0, "DthpH": 0.0}


def pelagic(comp, init):
    return {"model": "ersem/pelagic_base", "parameters": {"composition": comp}, "initialization": init}


def base_instances(srp, nh4, no3, dic=2000.0, ta=2100.0):
    """Nutrients (mmol m-3), DOM/POM pools, oxygen and carbonate (no air-sea flux)."""
    return {
        "N1": pelagic("p", {"p": srp}),
        "N3": pelagic("n", {"n": no3}),
        "N4": pelagic("n", {"n": nh4}),
        "R1": pelagic("cnp", {"c": 5.0, "n": 0.05, "p": 0.002}),
        "R2": pelagic("c", {"c": 5.0}),
        "RP": pelagic("cnps", {"c": 1.0, "n": 0.01, "p": 0.0005, "s": 0.0}),
        "O2": {"model": "ersem/oxygen", "parameters": {"iswO2": 2}, "initialization": {"o": 280.0}},
        "O3": {"model": "ersem/carbonate", "parameters": {"iswCO2": 1, "iswASFLUX": 0, "iswtalk": 5, "pHscale": 1},
               "initialization": {"c": dic, "TA": ta}},
    }


def static_prey(c, nc_mass, pc_mass):
    """Non-growing prey pool (e.g. bacteria) with fixed C:N:P (mass ratios)."""
    return pelagic("cnp", {"c": c, "n": c * nc_mass / NM, "p": c * pc_mass / PM})


def mixo(trophic_type, c_init, params, prey=None, nc=0.15, pc=0.02, mc=0.2, pmc=0.05, chlc=0.015):
    """drama_mixo/mixoplankton instance. prey: list of instance names."""
    prey = prey or []
    p = {"trophic_type": trophic_type, "nprey": len(prey), "c0": 0.01, "urB1_O2": 0.1}
    p.update(params)
    phot = trophic_type == 1
    init = {"c": (1.0 - mc - (pmc if phot else 0.0)) * c_init, "metc": mc * c_init,
            "n": c_init * nc / NM, "p": c_init * pc / PM}
    coupling = dict(COUPLING)
    for i, name in enumerate(prey):
        coupling[f"prey{i + 1}"] = name
    if phot:
        p.setdefault("uB1c_O2", 0.1)
        init.update({"psapp": pmc * c_init, "chl": chlc * c_init})
        coupling["N3n"] = "N3/n"
    return {"model": "drama_mixo/mixoplankton", "parameters": p, "initialization": init, "coupling": coupling}


def write_yaml(path, instances):
    with open(path, "w") as f:
        yaml.safe_dump({"check_conservation": True, "instances": instances}, f, sort_keys=False)


DEFAULT_DIAGS = ("Ctot", "NH4reg", "PO4reg", "upNH4", "upP", "ingC", "digC", "Cfix", "DOCup", "frac_phot",
                 "PC", "NC", "RelMC", "Sfeed", "GCu", "Dth", "ChlC", "PMC", "PAR_dmean", "phagoEcon")


def run(yaml_path, days, light_fn, temperature=20.0, dt=1.0 / 576, instances=("Z",), diags=DEFAULT_DIAGS,
        dilution=0.0, inflow=None, inflow_keep=("O2/o", "O3/c", "O3/TA"), shading=None,
        events=None, clamp=None):
    """Integrate with fixed-step Heun. light_fn(t_days) -> PAR (W m-2).

    Chemostat option: dilution (d-1) adds D*(X_in - X) to every state variable.
    X_in is taken from inflow[path] (mmol or mg m-3), from the initial value for
    the variables in inflow_keep (gas-equilibrated medium), and is 0 otherwise.
    The same approach (dilution of all FABM state variables by the host) is used
    in the pyFABM lab/mesocosm scripts, with the inflow medium added here.

    Self-shading option: shading = {"depth": m, "kw": m-1, "kc": m2 (mg C)-1,
    "vars": [state paths of C]}. light_fn then gives the surface PAR and the
    model sees the mean over the layer, I0*(1 - exp(-Kd*depth))/(Kd*depth),
    with Kd = kw + kc*sum(vars).

    Additions: events = [(day, {path: amount added}), ...] (e.g. inoculating a
    grazer); applied at the first whole hour >= day and counted in the
    conservation budget.

    Clamp option: clamp = [paths] holds these state variables at their initial
    values (rates set to 0), e.g. nutrients fixed at field values. Clamped
    variables act as external sources/sinks, so conservation is not checked.

    Returns dict with t (days, hourly), y[path], d[path] (diagnostics) and
    cons[name] = (start, end) of conserved quantities, with the net chemostat
    inflow already subtracted from "end" so that end == start means conservation.
    """
    model = pyfabm.Model(yaml_path)
    deps = {d.name: d for d in model.dependencies}
    temp_fn = temperature if callable(temperature) else (lambda t: temperature)
    for name, value in (("practical_salinity", 0.2), ("pressure", 1.0), ("density", 1000.0), ("wind_speed", 0.0)):
        if name in deps:
            deps[name].value = value
    deps["temperature"].value = temp_fn(0.0)
    par = deps.get("downwelling_photosynthetic_radiative_flux")
    if par is not None:
        par.value = light_fn(0.0)
    model.cell_thickness = 1.0
    assert model.start(), "model not ready"
    names = [v.path for v in model.state_variables]
    diag = {v.path: v for v in model.diagnostic_variables}
    shade_idx = None

    def layer_light(t, y=None):
        i0 = light_fn(t)
        if shading is None or y is None or shade_idx is None:
            return i0
        kd = shading["kw"] + shading["kc"] * max(float(np.sum(y[shade_idx])), 0.0)
        x = kd * shading["depth"]
        return i0 * (1.0 - np.exp(-x)) / x if x > 1e-12 else i0

    def set_env(t, y=None):
        deps["temperature"].value = temp_fn(t)
        if par is not None:
            par.value = layer_light(t, y)

    y0 = model.state.copy()
    if shading is not None:
        shade_idx = [names.index(v) for v in shading["vars"]]
    xin = np.zeros_like(y0)
    if dilution > 0.0:
        for i, n in enumerate(names):
            if inflow and n in inflow:
                xin[i] = inflow[n]
            elif n in inflow_keep:
                xin[i] = y0[i]
    # Conserved quantities are linear in the state: weights W so that totals = W @ y
    def totals(y):
        model.state[:] = y
        set_env(0.0)
        model.getRates(t=0.0)        # FABM evaluates conserved quantities during getRates
        return np.array(model.get_conserved_quantities()).ravel()
    t_ref = totals(y0)
    dy = 0.1 * np.maximum(np.abs(y0), 1.0)
    W = np.array([(totals(y0 + dy[j] * np.eye(len(y0))[j]) - t_ref) / dy[j] for j in range(len(y0))]).T
    model.state[:] = y0
    budget = np.zeros(W.shape[0])      # cumulative net inflow of each conserved quantity
    clamp_idx = [[n.lower() for n in names].index(c.lower()) for c in (clamp or [])]

    def rhs(t, y):
        model.state[:] = y
        set_env(t, y)
        r = model.getRates(t=t * 86400.0) * 86400.0   # time (s) needed by FABM temporal means
        if dilution > 0.0:
            r = r + dilution * (xin - y)
        r[clamp_idx] = 0.0
        return r

    nsub = int(round(1.0 / 24 / dt))
    y = model.state.copy()
    ys, ts = [], []
    out = {"d": {}}
    nout = int(round(days * 24)) + 1

    def record(k, t, y):
        # Diagnostics are recorded during the integration (time must not run
        # backwards, or FABM temporal means such as the 1-day mean PAR are corrupted).
        model.state[:] = y
        set_env(t, y)
        out.setdefault("par", np.empty(nout))[k] = float(par.value) if par is not None else 0.0
        model.getRates(t=t * 86400.0)
        for inst in instances:
            for w in diags:
                p = f"{inst}/{w}"
                if p in diag:
                    out["d"].setdefault(p, np.empty(nout))[k] = float(diag[p].value)
        if k in (0, nout - 1):
            out.setdefault("_tot", []).append(np.array(model.get_conserved_quantities()).ravel())
        ys.append(y.copy())
        ts.append(t)

    pending = sorted(events or [], key=lambda e: e[0])

    def apply_events(t, y):
        nonlocal budget
        while pending and pending[0][0] <= t + 1e-9:
            _, adds = pending.pop(0)
            dvec = np.zeros_like(y)
            for path, amount in adds.items():
                dvec[[n.lower() for n in names].index(path.lower())] += amount   # FABM names are case-insensitive
            y = y + dvec
            budget = budget + W @ dvec
        return y

    t = 0.0
    y = apply_events(t, y)
    record(0, t, y)
    for k in range(1, nout):
        y = apply_events(t, y)
        for _ in range(nsub):
            k1 = rhs(t, y)
            y1 = y + dt * k1
            k2 = rhs(t + dt, y1)
            if dilution > 0.0:
                budget += 0.5 * dt * dilution * (W @ (xin - y) + W @ (xin - y1))
            y = y + 0.5 * dt * (k1 + k2)
            t += dt
        record(k, t, y)
    Y = np.array(ys).T
    assert np.all(np.isfinite(Y)), "non-finite state"
    out["t"] = np.array(ts)
    out["y"] = {n: Y[i] for i, n in enumerate(names)}
    tot = out.pop("_tot")
    tot_end = tot[1] - budget
    out["cons"] = {c.name: (a, b) for c, a, b in zip(model.conserved_quantities, tot[0], tot_end)}
    return out


def rel_conservation(res, names=("total_carbon", "total_nitrogen", "total_phosphorus", "total_silicate")):
    return {k: (b - a) / a for k, (a, b) in res["cons"].items() if k in names and a}


def light_cycle(par_day, daylength_h):
    """Square-wave light: par_day (W m-2) for daylength_h hours from t=0 each day."""
    def f(t):
        return par_day if (t % 1.0) < daylength_h / 24.0 else 0.0
    return f


def idx(day):
    return int(round(day * 24))


def growth_rate(res, var, d0, d1):
    """Net specific growth rate (d-1) between two times (use same time of day)."""
    v = res["d"][var] if var in res["d"] else res["y"][var]
    return float(np.log(max(v[idx(d1)], 1e-12) / max(v[idx(d0)], 1e-12)) / (d1 - d0))
