"""0-D bloom box for one phytoplankton group of a 1-D variant (pyfabm, same ERSEM/DRAMA code as bin/gotm).

The box holds the nutrients, O2, carbonate, DOM/POM and one DRAMA phytoplankton instance with the variant's
parameters (other plankton and the benthos-pelagic coupling left out; benthic pools kept only as deposition
targets, no bottom exchange in 0-D). Forcing, hourly (forcing_<variant>.csv from make_forcing.py):
  - PAR: mixed-layer mean (default) or at 10 m, from the 1-D run, straight into the DRAMA light dependency
  - temperature, salinity: 10 m from the 1-D run
  - nutrients N1/N3/N4/N5: relaxed (tau 1 d) to the observed 10 m values (linear between samples), so growth is
    tested under the observed nutrient conditions, not the box's own drawdown (as in the 2025 driver)
  - O2, O3 (DIC, TA): restored to their initial values (tau 1 d)
  - an extra linear loss `loss` (d-1) on the group, standing for grazing, mixing and sinking that the box lacks
Integration: forward Euler, dt 600 s (as the 1-D model, fabm ode_method fe).
"""
import copy, os, tempfile
from pathlib import Path
import numpy as np, pandas as pd, yaml
import pyfabm

ROOT = Path(__file__).resolve().parents[2]
KEEP = ["N1", "N3", "N4", "N5", "O2", "O3", "R1", "R2", "R3", "R4", "R6", "R8", "Q1", "Q6", "Q7", "Q17", "ben_col"]
NUTS = {"N1/p": "obs_po4.dat", "N3/n": "obs_no3.dat", "N4/n": "obs_nh4.dat", "N5/s": "obs_si.dat"}
DAY = 86400.


def read_obs(name, station="L4"):
    rows = [l.split() for l in open(ROOT / "setups" / station / name) if l.strip() and not l.startswith("#")]
    return pd.Series([float(r[2]) for r in rows], index=pd.to_datetime([r[0] + " " + r[1] for r in rows])).sort_index()


def make_yaml(variant, group, params=None, station="L4"):
    """0-D fabm yaml (path) for `group` of `variant`, with optional {parameter: value} overrides for the group."""
    inst = yaml.safe_load(open(ROOT / "setups" / station / f"fabm_{variant}.yaml"))["instances"]
    keep = KEEP + [group]
    m = copy.deepcopy({k: inst[k] for k in keep})
    for v in m.values():
        c = v.get("coupling") or {}
        for cc in list(c):
            if str(c[cc]).split("/")[0] not in keep:
                del c[cc]
        if not c:
            v.pop("coupling", None)
    m["O3"]["parameters"]["iswASFLUX"] = 0              # DIC/TA restored instead (no wind in the box)
    for k, val in (params or {}).items():
        m[group]["parameters"][k] = float(val)
    f = Path(tempfile.mkdtemp(prefix="bloom0d_")) / "fabm.yaml"
    yaml.safe_dump({"instances": m}, open(f, "w"), sort_keys=False)
    return f


class Box:
    def __init__(self, variant, group, forcing, light="PARml", params=None, station="L4", dt=600., yaml_file=None,
                 hold=None):
        """yaml_file: a ready 0-D yaml (e.g. a group that is not in the variant, built by the caller) instead of
        make_yaml(variant, group, params). hold: {state name: pd.Series} pools (e.g. prey) relaxed like the nutrients."""
        self.group, self.dt, self.light = group, dt, light
        self.yaml = Path(yaml_file) if yaml_file else make_yaml(variant, group, params, station)
        cwd = os.getcwd(); os.chdir(self.yaml.parent)
        try:
            import contextlib, io
            with contextlib.redirect_stdout(io.StringIO()):
                self.m = pyfabm.Model(str(self.yaml))
        finally:
            os.chdir(cwd)
        self.m.setCellThickness(10.)
        self.names = [s.name for s in self.m.state_variables]
        self.ig = [i for i, n in enumerate(self.names) if n.startswith(group + "/")]
        self.ic = [self.names.index(f"{group}/{c}") for c in ("c", "metc", "psapp")]
        self.inut = {self.names.index(k): k for k in NUTS}
        self.irest = [self.names.index(k) for k in ("O2/o", "O3/c", "O3/TA")]
        self.deps = {k: self.m.findDependency(k) for k in
                     ("temperature", "practical_salinity", "density", "pressure",
                      "downwelling_photosynthetic_radiative_flux", "wind_speed", "bottom_stress", "sediment_erosion")}
        self.deps["density"].value = 1025.; self.deps["pressure"].value = 5.; self.deps["wind_speed"].value = 5.
        self.deps["bottom_stress"].value = 0.; self.deps["sediment_erosion"].value = 0.
        self.deps["temperature"].value = 10.; self.deps["practical_salinity"].value = 35.
        self.deps["downwelling_photosynthetic_radiative_flux"].value = 10.
        if not self.m.start(verbose=False):
            raise RuntimeError("pyfabm: model not ready")
        self.init = self.m.state.copy()
        self.forcing = forcing
        self.nuts = {k: read_obs(f, station) for k, f in NUTS.items()}
        self.nuts.update(hold or {})
        self.inut.update({self.names.index(k): k for k in (hold or {})})

    def run(self, t0, t1, c0, loss=0.0, tau_nut=1.0):
        """Run from t0 to t1 with group total C (c+metc+psapp) c0 at t0; daily means of total group C and of the
        group's limitation-free diagnostics are returned as a DataFrame."""
        s = self.init.copy()
        ctot0 = s[self.ic].sum()
        s[self.ig] *= c0 / ctot0                         # whole group scaled: keeps the yaml's quotas
        rest = s[self.irest].copy()
        times = pd.date_range(t0, t1, freq=f"{int(self.dt)}s")
        f = self.forcing.loc[t0 - pd.Timedelta("1h"):t1 + pd.Timedelta("1h")]
        th = (f.index - times[0]).total_seconds().values
        tt = (times - times[0]).total_seconds().values
        par, T, S = (np.interp(tt, th, f[c].values) for c in (self.light, "T10", "S10"))
        nut = {i: np.interp(tt, (self.nuts[k].index - times[0]).total_seconds().values, self.nuts[k].values)
               for i, k in self.inut.items()}
        out = np.empty(len(times)); kn = self.dt / (tau_nut * DAY); kl = loss * self.dt / DAY
        st = self.m.state
        for n in range(len(times)):
            st[:] = s
            self.deps["temperature"].value = T[n]; self.deps["practical_salinity"].value = S[n]
            self.deps["downwelling_photosynthetic_radiative_flux"].value = max(par[n], 0.)
            r = self.m.getRates(surface=False, bottom=False)
            s = s + self.dt * r
            for i, v in nut.items():
                s[i] += (v[n] - s[i]) * kn
            s[self.irest] += (rest - s[self.irest]) * kn
            s[self.ig] *= (1. - kl)
            s = np.maximum(s, 1e-10)
            out[n] = s[self.ic].sum()
            if not np.isfinite(out[n]):
                out[n:] = np.nan; break
        return pd.Series(out, index=times).resample("1D").mean()
