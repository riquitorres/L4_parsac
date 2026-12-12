"""pyfabm 'virtual lab' helpers for DRAMA phytoplankton (0-D, constant environment)."""
import numpy as np, pyfabm, contextlib, os, io

@contextlib.contextmanager
def quiet():
    devnull = os.open(os.devnull, os.O_WRONLY); old = os.dup(1)
    os.dup2(devnull, 1)
    try: yield
    finally:
        os.dup2(old, 1); os.close(devnull)

class Lab:
    def __init__(self, yaml_file):
        with quiet():
            self.m = pyfabm.Model(yaml_file)
        self.sv = {s.name: i for i, s in enumerate(self.m.state_variables)}
        self.dv = {d.name: d for d in self.m.interior_diagnostic_variables}
        for d in self.dv.values(): d.save = True
        self.par = {p.name: p for p in self.m.parameters}
        self.dep = {d.name: d for d in self.m.dependencies}
        self.m.cell_thickness = 1.0
        self.y0 = self.m.state.copy()
        self.p0 = {k: p.value for k, p in self.par.items()}
        self.env()                      # dependencies must have values before start()
        with quiet(): self.m.start()
    def env(self, T=20., PAR=100., S=35., wind=3.):
        # L4 defaults: marine salinity and density (Lake Erie version: S 0.2, density 1000)
        vals = {'temperature': T, 'practical_salinity': S, 'density': 1025., 'pressure': 1.,
                'downwelling_photosynthetic_radiative_flux': PAR, 'wind_speed': wind}
        for k, v in vals.items():
            if k in self.dep: self.dep[k].value = v
        for k, d in self.dep.items():
            if k in ('bottom_stress', 'sediment_erosion'): d.value = 0.
            if k.endswith('/L2c'): d.value = 0.   # calcite coupling of ERSEM-style zooplankton (not used here)
            if k == 'cell_thickness': d.value = 1.
    def _relink(self):
        self.sv = {s.name: i for i, s in enumerate(self.m.state_variables)}
        self.dv = {d.name: d for d in self.m.interior_diagnostic_variables}
        for d in self.dv.values(): d.save = True
        self.par = {p.name: p for p in self.m.parameters}
        self.dep = {d.name: d for d in self.m.dependencies}
        self.m.cell_thickness = 1.0
        self.env()
        with quiet(): self.m.start()
    def setpar(self, name, value):
        """Change one parameter; FABM re-initialises the model, so re-link variables and restart."""
        with quiet(): self.par[name].value = value
        self._relink()
    def setp(self, **kw):
        for k, v in kw.items(): self.setpar(k, v)
    def reset_params(self):
        for k, v in self.p0.items():
            try: self.par[k].value = v
            except Exception: pass
        with quiet(): self.m.start()
    def rates(self, y=None):
        if y is not None: self.m.state[:] = y
        return self.m.getRates(surface=False, bottom=False)   # per second
    def diag(self, name):
        return float(self.dv[name].value)
    def run(self, days, y=None, dt=600., hold=(), save_every=None):
        """Euler integration (dt s). 'hold' = state names kept constant (nutrient-replete chemostat)."""
        y = (self.y0 if y is None else y).copy(); hold_idx = [self.sv[h] for h in hold]; held = y[hold_idx].copy()
        n = int(days * 86400 / dt); out = []
        for i in range(n):
            self.m.state[:] = y
            r = self.m.getRates(t=i * dt, surface=False, bottom=False)
            y = np.maximum(y + r * dt, 0.)
            y[hold_idx] = held
            if save_every and i % save_every == 0: out.append(y.copy())
        self.m.state[:] = y
        return y, np.array(out)


GROUP_VARS = ('c', 'metc', 'psapp', 'n', 'p', 'Chl', 's', 'alloc')
# should this also use alloc?
CARBON_VARS = ('c', 'metc', 'psapp')      # total phytoplankton carbon (DRAMA): core + metabolic + photosynthetic apparatus


def carbon(L, y, g, basis='total'):
    """Carbon of group g in state vector y: 'total' = c + metc + psapp (those present), 'c' = core c only."""
    if basis == 'c': return float(y[L.sv[f'{g}/c']])
    return float(sum(y[L.sv[f'{g}/{v}']] for v in CARBON_VARS if f'{g}/{v}' in L.sv))

def light_at(PAR, light_frac, i, steps):
    """PAR at step i of a day of 'steps' steps: constant PAR if light_frac >= 1, otherwise a square light:dark cycle
    centred on noon, lit for light_frac of the day at PAR / light_frac (so the daily mean stays PAR)."""
    if light_frac >= 1: return PAR
    f = (i % steps) / steps
    return PAR / light_frac if (1 - light_frac) / 2 <= f < (1 + light_frac) / 2 else 0.


def acclimated_growth(L, groups, T=20., PAR=100., N1p=1.0, N3n=30., N4n=2., N5s=40., DIC=1800., TA=1780.,
                      days=12, dt=600., c_start=5.0, avg_days=3, extra=(), basis='total', light_frac=1.0):
    """Semi-continuous dilution culture: nutrients held constant, each day every group is diluted back to c_start
    (all its constituents scaled together). Returns daily specific growth (1/d) averaged over the last avg_days and
    the diagnostics at the end. basis='total': growth and dilution use total carbon c + metc + psapp (default since
    2026-12-09); basis='c': core c only (as used for the deck figures made before 2026-12-09).
    light_frac < 1: square light:dark cycle with daily-mean PAR (e.g. 0.5 = 12:12 at 2 x PAR); 1 = constant light.
    Each day runs midnight to midnight, so daily growth covers one full light:dark cycle."""
    L.env(T=T, PAR=PAR)
    y = L.y0.copy()
    nut = {'N1/p': N1p, 'N3/n': N3n, 'N4/n': N4n, 'N5/s': N5s, 'O3/c': DIC, 'O3/TA': TA}   # carbonate system held too
    for k, v in nut.items(): y[L.sv[k]] = v
    idx = {g: [L.sv[f'{g}/{v}'] for v in GROUP_VARS if f'{g}/{v}' in L.sv] for g in groups}
    for g in groups:
        c0 = max(carbon(L, y, g, basis), 1e-6); y[idx[g]] *= c_start / c0
    hold = [L.sv[k] for k in nut]; held = y[hold].copy()
    steps = int(86400 / dt); mus = {g: [] for g in groups}; t = 0.
    for d in range(days):
        cstart = {g: carbon(L, y, g, basis) for g in groups}
        for i in range(steps):
            if light_frac < 1: L.dep['downwelling_photosynthetic_radiative_flux'].value = light_at(PAR, light_frac, i, steps)
            L.m.state[:] = y
            r = L.m.getRates(t=t, surface=False, bottom=False); t += dt
            y = np.maximum(y + r * dt, 0.); y[hold] = held
        for g in groups:
            c1 = carbon(L, y, g, basis); mus[g].append(np.log(max(c1, 1e-12) / cstart[g]))
            y[idx[g]] *= c_start / max(c1, 1e-12)
    if light_frac < 1: L.dep['downwelling_photosynthetic_radiative_flux'].value = PAR   # end-of-run diagnostics at mean light
    L.m.state[:] = y; L.m.getRates(t=t, surface=False, bottom=False)
    res = {g: float(np.mean(mus[g][-avg_days:])) for g in groups}
    diags = {f'{g}/{k}': L.diag(f'{g}/{k}') for g in groups for k in ('NC', 'PC', 'NCu', 'PCu', 'Treg', 'pHreg', 'Pinh', 'ChlC', 'AS', 'Cu', 'CCu', 'PS', 'PSmax') + tuple(extra) if f'{g}/{k}' in L.dv}
    return res, diags
