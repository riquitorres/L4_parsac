"""Make setups/E1/ (forcing + gotm.yaml for the current GOTM, schema 7) from the old GOTM 5 namelist set-up of E1
(2024-ARF/E1: gotmrun.nml, gotmmean.nml, gotmturb.nml, airsea.nml, obs.nml, gotm_fabm.nml + forcing files).

GOTM 5 namelists cannot go through GOTM's update_setup.py (that is yaml schema 6 -> 7), so the new gotm.yaml is
setups/L4/gotm.yaml (same GOTM build, so every key is valid) with the E1 values from the namelists put in:
  - location (gotmrun &station), grid nlev/ddu/ddl (gotmrun, gotmmean), time step (gotmrun dt)
  - T and S profile files and relaxation times (obs &tprofile, &sprofile)
  - meteo, precipitation and short-wave files and options (airsea): u10, v10, airp (hPa x 100), airt, humidity
    (hum_method 1 relative, 2 wet bulb, 3 dew point), cloud = columns 1-6 of meteo_file as GOTM 5 read them
  - external pressure (obs &ext_pressure) and elevation (obs &zetaspec) files, tidal constants
  - light extinction (obs &extinct: Jerlov class or A, g1, g2), bottom/surface roughness (gotmmean)
  Turbulence closure, equation of state and FABM numerics stay as at L4 (one model, two stations); the E1 namelist
  values that differ are printed as warnings so they can be carried over by hand if wanted.
Not from the namelists (as tools/make_l4_setup.py for L4):
  - run period 2009-01-01 to 2017-12-15: the E1 forcing does not reach 2018 (T and S profiles 2008-04-15 to
    2017-12-19; meteo, light, precipitation to 2018-04-30), so E1 cannot use the L4 period 2011-2018. Spin-up
    cycles of 2009; flow cytometry targets 2014-2017
  - restart load false; one daily-mean output file parsac_column.nc (same variables as L4)
  - relaxation: N1/p, N3/n, N4/n, N5/s to the depth-resolved monthly climatology of the E1 bottles (relax_*.dat,
    tools/make_obs_e1.py; run that first), tau 90 d; O3/TA to 2332 umol/kg (median of the WCO E1 monthly TA at 0
    and 60 m, 2008-2020); atmospheric CO2 400 ppm. The old set-up relaxed nutrients in January only (tau 7 d,
    nut_relax_rate_Jan_7day.txt); the current GOTM takes one relax_tau per input, and the depth-resolved
    climatology keeps the summer gradient that a uniform profile would erase.
  - fabm.yaml: not here; E1 uses setups/L4/fabm_<variant>.yaml (one parameter set, parsac/variants.py)

Usage:  python tools/make_e1_setup.py [--src data/raw/E1_gotm5]
"""
import argparse, datetime, re, shutil
from pathlib import Path
import yaml

from make_l4_setup import Loader, Dumper, OUT_VARS          # same yaml dialect and output list as L4

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data/raw/E1_gotm5"
TEMPLATE = ROOT / "setups/L4/gotm.yaml"
DST = ROOT / "setups/E1"
RELAX = {"N1/p": "relax_N1p.dat", "N3/n": "relax_N3n.dat", "N4/n": "relax_N4n.dat", "N5/s": "relax_N5s.dat"}
TAU = 90 * 86400.
TA = 2332.
PCO2_AIR = 400.
START, STOP = datetime.datetime(2009, 1, 1), datetime.datetime(2017, 12, 15)   # T/S profiles 2008-04-15 - 2017-12-19,
                                                                              # meteo/light/precip to 2018-04-30
# option names of the current GOTM (code/gotm/src/observations/observations.F90)
JERLOV = {1: "jerlov-i", 2: "jerlov-1-50m", 3: "jerlov-ia", 4: "jerlov-ib", 5: "jerlov-ii", 6: "jerlov-iii", 7: "custom"}
PRESS_TYPE = {0: "elevation", 1: "velocity", 2: "average_velocity"}     # GOTM 5 ext_press_mode = same integers
L4_TURB = dict(turb_method=3, tke_method=2, len_scale_method=8, stab_method=3)   # the L4 closure in GOTM 5 numbers
HUM = {1: "relative", 2: "wet_bulb", 3: "dew_point", 4: "specific"}
LONGWAVE = {1: "clark", 2: "hastenrath", 3: "bignami", 4: "berliand"}
FLUXES = {1: "kondo", 2: "fairall"}
WARN = []


# ---- GOTM 5 namelists ------------------------------------------------------------------------------------------
def _value(v):
    v = v.strip().rstrip(",").strip()
    if not v:
        return None
    if v[0] in "'\"":
        return v[1:v.index(v[0], 1)]
    lo = v.lower()
    if lo in (".true.", "t", ".t."):
        return True
    if lo in (".false.", "f", ".f."):
        return False
    try:
        return int(v)
    except ValueError:
        pass
    try:
        return float(lo.replace("d", "e"))
    except ValueError:
        return v


def _strip_comment(line):
    out, q = [], None
    for c in line:
        if q:
            q = None if c == q else q
        elif c in "'\"":
            q = c
        elif c == "!":
            break
        out.append(c)
    return "".join(out)


def read_nml(f):
    """{group: {key (lower case): value}} for every &group ... / in f (one key = value per line, GOTM style)."""
    groups, cur = {}, None
    if not Path(f).is_file():
        return groups
    for line in open(f, encoding="latin1"):
        line = _strip_comment(line).strip()
        if not line:
            continue
        if line.startswith("&"):
            cur = groups.setdefault(line[1:].split()[0].lower(), {})
            continue
        if line.startswith("/"):
            cur = None
            continue
        if cur is not None and "=" in line:      # several "key = value," per line allowed
            for item in re.split(r",\s*(?=\w+\s*=)", line):
                if "=" in item:
                    k, v = item.split("=", 1)
                    cur[k.strip().lower()] = _value(v)
    return groups


def get(nml, group, key, default=None):
    return nml.get(group, {}).get(key, default)


def warn(msg):
    WARN.append(msg)


# ---- gotm.yaml -------------------------------------------------------------------------------------------------
def file_input(node, fname, column=1, scale=1.0):
    node.update(method="file", file=fname, column=column, scale_factor=scale)
    return fname


def build(src):
    run, mean, turb, air, obs, fab = (read_nml(src / f) for f in
                                      ("gotmrun.nml", "gotmmean.nml", "gotmturb.nml", "airsea.nml", "obs.nml",
                                       "gotm_fabm.nml"))
    if not run:
        raise SystemExit(f"{src}/gotmrun.nml not found: copy the old E1 set-up there first (see README)")
    g = yaml.load(open(TEMPLATE), Loader=Loader)
    files = []

    g["title"] = "GOTM-ERSEM-DRAMA at E1"
    st = run["station"]
    g["location"] = dict(name="E1", latitude=float(st["latitude"]), longitude=float(st["longitude"]),
                         depth=float(st["depth"]))
    ms = run.get("model_setup", {})
    g["grid"]["nlev"] = int(ms.get("nlev", g["grid"]["nlev"]))
    g["time"]["dt"] = float(ms.get("dt", g["time"]["dt"]))
    g["time"]["cnpar"] = float(ms.get("cnpar", g["time"]["cnpar"]))
    g["time"]["start"], g["time"]["stop"] = START, STOP

    mf = mean.get("meanflow", {})
    if mf:
        if get(mean, "meanflow", "grid_method", 0) != 0:
            warn(f"gotmmean grid_method {mf['grid_method']} (only the analytical grid, 0, is carried over)")
        for k in ("ddu", "ddl"):
            if k in mf:
                g["grid"][k] = float(mf[k])
        g["bottom"]["h0b"] = float(mf.get("h0b", g["bottom"]["h0b"]))
        g["bottom"]["max_it_z0b"] = int(mf.get("maxitz0b", g["bottom"]["max_it_z0b"]))
        rough = g["surface"]["roughness"]
        rough["z0s_min"] = float(mf.get("z0s_min", rough["z0s_min"]))
        rough["charnock"] = bool(mf.get("charnock", rough["charnock"]))
        rough["charnock_val"] = float(mf.get("charnock_val", rough["charnock_val"]))
    else:
        warn("gotmmean.nml missing: grid spacing, h0b and roughness as at L4")

    # temperature / salinity profiles
    for var, grp, short in (("temperature", "tprofile", "t"), ("salinity", "sprofile", "s")):
        p, node = obs.get(grp, {}), g[var]
        if p.get(f"{short}_prof_method") == 2:
            files.append(file_input(node, p[f"{short}_prof_file"]))
        else:
            warn(f"obs &{grp} {short}_prof_method {p.get(f'{short}_prof_method')}: {var} kept as at L4 (file)")
        U = short.upper()
        r = node["relax"]
        r["tau"] = float(p.get(f"{short}relaxtaum", r["tau"]))
        r["tau_s"] = float(p.get(f"{short}relaxtaus", r["tau_s"]))
        r["tau_b"] = float(p.get(f"{short}relaxtaub", r["tau_b"]))
        r["h_s"] = float(p.get(f"{short}relaxsurf", r["h_s"]))
        r["h_b"] = float(p.get(f"{short}relaxbott", r["h_b"]))

    # air-sea
    a = air.get("airsea", {})
    if not a:
        raise SystemExit(f"{src}/airsea.nml not found")
    sf = g["surface"]
    if not a.get("calc_fluxes", True):
        warn("airsea calc_fluxes false: the old set-up prescribed fluxes; E1 now uses bulk formulae")
    sf["fluxes"]["method"] = FLUXES.get(a.get("fluxes_method"), sf["fluxes"]["method"])
    sf["longwave_radiation"]["method"] = LONGWAVE.get(a.get("back_radiation_method"),
                                                      sf["longwave_radiation"]["method"])
    met, wf = a["meteo_file"], float(a.get("wind_factor", 1.0))
    files.append(met)
    for k, col, scale in (("u10", 1, wf), ("v10", 2, wf), ("airp", 3, 100.0), ("airt", 4, 1.0), ("hum", 5, 1.0),
                          ("cloud", 6, 1.0)):
        file_input(sf[k], met, col, scale)
    sf["hum"]["type"] = HUM.get(a.get("hum_method"), sf["hum"]["type"])
    sf["calc_evaporation"] = bool(a.get("calc_evaporation", sf["calc_evaporation"]))
    if a.get("precip_method", 0) == 2:
        files.append(file_input(sf["precip"], a["precip_file"], 1, float(a.get("precip_factor", 1.0))))
        sf["precip"]["flux_impact"] = bool(a.get("rain_impact", True))
    else:
        sf["precip"].update(method="constant", constant_value=float(a.get("const_precip", 0.0)))
    swm = a.get("swr_method")
    if swm in (1, 2) and a.get("swr_file"):
        files.append(file_input(sf["swr"], a["swr_file"], 1, float(a.get("swr_factor", 1.0))))
    elif swm == 0:
        sf["swr"].update(method="constant", constant_value=float(a.get("const_swr", 0.0)))
    else:       # 3: computed from time, position and cloud; the current GOTM: method 'calculate' is not in the L4 yaml
        sf["swr"].update(method="calculate", file=None)
        warn(f"airsea swr_method {swm}: short-wave computed from cloud cover (swr method 'calculate'); check that the "
             f"build accepts it, otherwise use E1_light2008-2018.dat (method file)")
    if a.get("heat_method", 0) or a.get("momentum_method", 0):
        warn("airsea heat_method/momentum_method not 0: prescribed heat/momentum fluxes are not carried over")

    # external pressure and elevation
    ep = obs.get("ext_pressure", {})
    mi = g["mimic_3d"]["ext_pressure"]
    if ep.get("ext_press_method") == 2:
        pf = ep["ext_press_file"]
        files.append(pf)
        for k, col in (("h", 1), ("dpdx", 2), ("dpdy", 3)):
            file_input(mi[k], pf, col)
        mode = ep.get("ext_press_mode", 1)
        g["mimic_3d"]["ext_pressure"]["type"] = PRESS_TYPE[mode]
        if mode == 1:       # GOTM 5 took the height above the bed from the namelist, the current GOTM from column 1
            mi["h"].update(method="constant", constant_value=float(ep.get("pressheight", 1.0)))
    elif ep.get("ext_press_method") == 1:
        mi["dpdx"]["method"] = mi["dpdy"]["method"] = "tidal"
        mi["dpdx"]["tidal"].update(amp_1=ep.get("ampmu", 0.0), phase_1=ep.get("phasemu", 0.0),
                                   amp_2=ep.get("ampsu", 0.0), phase_2=ep.get("phasesu", 0.0))
        mi["dpdy"]["tidal"].update(amp_1=ep.get("ampmv", 0.0), phase_1=ep.get("phasemv", 0.0),
                                   amp_2=ep.get("ampsv", 0.0), phase_2=ep.get("phasesv", 0.0))
        mi["h"].update(method="constant", constant_value=float(ep.get("pressheight", 0.0)))
        mi["period_1"], mi["period_2"] = ep.get("periodm", mi["period_1"]), ep.get("periods", mi["period_2"])
        warn("obs ext_press_method 1 (tidal): converted to dpdx/dpdy method tidal; check the yaml")
    else:
        for k in ("dpdx", "dpdy"):
            mi[k].update(method="constant", constant_value=0.0)
        warn(f"obs ext_press_method {ep.get('ext_press_method')}: no external pressure gradient")
    zs, zn = obs.get("zetaspec", {}), g["mimic_3d"]["zeta"]
    if zs.get("zeta_method") == 2:
        files.append(file_input(zn, zs["zeta_file"]))
    elif zs.get("zeta_method") == 1:
        zn["method"] = "tidal"
        zn["tidal"].update({k: zs[k] for k in ("period_1", "amp_1", "phase_1", "period_2", "amp_2", "phase_2")
                            if k in zs})
    else:
        zn.update(method="constant", constant_value=float(zs.get("zeta_0", 0.0)))

    # light extinction
    ex = obs.get("extinct", {})
    lm = ex.get("extinct_method")
    if lm in JERLOV:
        g["light_extinction"]["method"] = JERLOV[lm]
        if lm == 7:
            for k in ("A", "g1", "g2"):
                v = ex.get(k.lower())
                if v is not None:
                    g["light_extinction"][k].update(method="constant", constant_value=float(v))
    else:
        warn(f"obs &extinct extinct_method {lm}: light extinction kept as at L4 ({g['light_extinction']['method']})")

    # settings kept from L4, reported when E1 differed
    gf = fab.get("gotm_fabm_nml", {})
    for k, l4 in (("ode_method", g["fabm"]["numerics"]["ode_method"]),
                  ("split_factor", g["fabm"]["numerics"]["split_factor"])):
        if k in gf:
            warn(f"gotm_fabm {k} = {gf[k]} at E1 (kept the L4 value {l4})")
    tm = turb.get("turbulence", {})
    diff = {k: tm[k] for k in L4_TURB if k in tm and tm[k] != L4_TURB[k]}
    if diff:
        warn(f"turbulence closure kept as at L4 (k-epsilon, second order, Schumann-Gerz); E1 gotmturb differs: {diff}")
    # numerical constants of the closure: E1 values (same names in gotmturb groups and the yaml)
    tt = g["turbulence"]
    for grp, node in (("turb_param", tt["turb_param"]), ("generic", tt["generic"]), ("keps", tt["keps"]),
                      ("my", tt["my"]), ("scnd", tt["scnd"])):
        for k, v in turb.get(grp, {}).items():
            yk = next((y for y in node if y.lower() == k), None)
            if yk is not None and isinstance(v, (int, float)) and not isinstance(v, bool) \
                    and isinstance(node[yk], (int, float)) and not isinstance(node[yk], bool) and node[yk] != v:
                warn(f"turbulence/{grp}/{yk}: {node[yk]} (L4) -> {v} (E1 gotmturb)")
                node[yk] = float(v) if isinstance(node[yk], float) else v
    eqs = run.get("eqstate", {})
    if eqs:
        warn(f"equation of state kept as at L4 ({g['equation_of_state']['method']}); E1 gotmrun eq_state_mode="
             f"{eqs.get('eq_state_mode')}, method={eqs.get('eq_state_method')}")

    # FABM inputs: relaxation (tools/make_obs_e1.py) and air CO2
    inp = g["fabm"].setdefault("input", {})
    for var, rf in RELAX.items():
        if not (DST / rf).is_file():
            raise SystemExit(f"setups/E1/{rf} missing: run python tools/make_obs_e1.py first")
        inp[var] = {"method": "file", "file": rf, "column": 1, "relax_tau": TAU}
    inp["O3/TA"] = {"method": "constant", "constant_value": TA, "relax_tau": TAU}
    inp["mole_fraction_of_carbon_dioxide_in_air"] = {"method": "constant", "constant_value": PCO2_AIR}

    g["restart"] = {"load": False}
    g["fabm"]["yaml_file"] = "fabm.yaml"
    g["output"] = {"parsac_column": {"format": "netcdf", "time_unit": "day", "time_step": 1, "time_method": "mean",
                                     "variables": [{"source": v} for v in OUT_VARS]}}
    return g, sorted(set(files))


def clip_cloud(f, col=6):
    """Cloud cover > 1 (E1 meteo file: 10763 hourly values of 1.00001, rounding) -> 1: the current GOTM stops on values
    above the prescribed maximum (GOTM 5 did not check). Returns the number of values changed."""
    lines, n = [], 0
    for l in open(f):
        p = l.split()
        if len(p) >= 2 + col and re.match(r"\d{4}-", p[0]) and float(p[1 + col]) > 1.0:
            p[1 + col] = "1.0"
            l = p[0] + " " + p[1] + "\t" + "\t".join(p[2:]) + "\n"
            n += 1
        lines.append(l)
    if n:
        open(f, "w").writelines(lines)
    return n


def coverage(f):
    """(first, last) date of a GOTM time-series file."""
    first = last = None
    for l in open(f, encoding="latin1"):
        if re.match(r"\d{4}-\d\d-\d\d", l):
            t = l[:19]
            first = first or t
            last = t
    return first, last


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=str(SRC))
    a = ap.parse_args()
    src = Path(a.src).expanduser()
    DST.mkdir(parents=True, exist_ok=True)
    g, files = build(src)
    for f in files:
        shutil.copy2(src / f, DST / f)
        t0, t1 = coverage(DST / f)
        ok = t0 and t1 and t0 <= f"{START:%Y-%m-%d}" and t1 >= f"{STOP:%Y-%m-%d}"
        print(f"  {f:34s} {t0} - {t1}" + ("" if ok else "   ** does not cover the run period **"))
        if f == g["surface"]["cloud"].get("file"):
            n = clip_cloud(DST / f)
            if n:
                print(f"    cloud > 1 set to 1 in {n} records (GOTM checks the maximum)")
    with open(DST / "gotm.yaml", "w") as f:
        f.write(f"# made by tools/make_e1_setup.py from the GOTM 5 namelists in {src} (template setups/L4/gotm.yaml)\n")
        yaml.dump(g, f, Dumper=Dumper, sort_keys=False, default_flow_style=False)
    loc = g["location"]
    print(f"wrote {DST.relative_to(ROOT)}/gotm.yaml: {loc['latitude']} N {loc['longitude']} E, depth {loc['depth']} m, "
          f"nlev {g['grid']['nlev']}, dt {g['time']['dt']} s, period {START:%Y-%m-%d} - {STOP:%Y-%m-%d}")
    for w in WARN:
        print("  note:", w)
