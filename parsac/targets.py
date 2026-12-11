"""Calibration targets for L4 (E1 to follow): (obs file, expression on parsac_column.nc, likelihood kwargs, group).

Arrays are (time, z, lat, lon); z index -1 = surface layer. numpy functions are available in expressions without
prefix. Obs files: tools/make_obs_l4.py (no sd column: parsac estimates the sd per target, log10 scale).

Depth: the L4 samples are from 10 m (microscopy, flow cytometry, nutrients, chl); the model is read at the layer
whose centre is nearest 10 m below the surface (AT10; the grid moves with the elevation). Mesozooplankton (WP2 net,
0-50 m) against the column mean. The 2025 targets read X[:,-10], the 10th layer from the surface, centred ~2.1 m.

Groups (switch sets on/off, --targets):
  base : total chl, nutrients (relaxed to the monthly climatology, tau 90 d: partly circular), mesozooplankton
  phyto: carbon of all diatoms (P11 + P12) and P41 phototrophic dinoflagellates (microscopy), P5 Synechococcus
         (flow cytometry); total protist C (protCTot = c + metabolic pools)
  diatsplit: (optional) P11 and P12 against the 2025 winter/summer split files (85 % of diatom C is "summer")
  zoo  : Z1 heterotrophic nanoflagellates (flow cytometry; scale factor fitted: cell size not known), Z2 heterotrophic dinoflagellates, Z3 heterotrophic
         ciliates (microscopy)
  bact : B1 (flow cytometry LNA + HNA)
  carb : surface DIC and pH, 2008-2014 (optional; TA is relaxed to a constant)
"""
COL = "parsac_column.nc"
# index of the layer whose centre is nearest 10 m below the surface, per time: (time, 1, 1, 1)
_ZC = "(cumsum(h[:,::-1],axis=1)[:,::-1]-0.5*h)"          # depth of the layer centre below the surface
_K10 = f"argmin(abs({_ZC}-10.),axis=1)[:,None,:,:]"


def AT10(var):
    return f"take_along_axis({var}, {_K10}, 1)[:,0,0,0]"


def COLMEAN(var):
    return f"(({var})*h).sum(axis=1)[:,0,0]/h.sum(axis=1)[:,0,0]"


CDOM_PROXY = {}     # (Lake Erie only; kept for calibrate.py's arguments)

TARGETS = [
    ("obs_chl.dat", AT10("total_chlorophyll"), dict(logscale=True, minimum=0.05), "base"),
    ("obs_no3.dat", AT10("N3_n"), dict(logscale=True, minimum=0.1), "base"),
    ("obs_po4.dat", AT10("N1_p"), dict(logscale=True, minimum=0.02), "base"),
    ("obs_nh4.dat", AT10("N4_n"), dict(logscale=True, minimum=0.05), "base"),
    ("obs_si.dat", AT10("N5_s"), dict(logscale=True, minimum=0.1), "base"),
    ("obs_z4.dat", COLMEAN("Z4_ZooCtot"), dict(logscale=True, minimum=0.1), "base"),
    ("obs_diat.dat", AT10("P11_protCTot+P12_protCTot"), dict(logscale=True, minimum=0.1), "phyto"),
    ("obs_p11.dat", AT10("P11_protCTot"), dict(logscale=True, minimum=0.1), "diatsplit"),
    ("obs_p12.dat", AT10("P12_protCTot"), dict(logscale=True, minimum=0.1), "diatsplit"),
    ("obs_p41.dat", AT10("P41_protCTot"), dict(logscale=True, minimum=0.1), "phyto"),
    ("obs_p5.dat", AT10("P5_protCTot"), dict(logscale=True, minimum=0.1), "phyto"),
    # HNAN carbon depends on an assumed cell size (3 um, tools/make_obs_afc.py): fitted scale factor, bounded to the
    # carbon range of 2-5 um cells (0.3-4.6x; 0.2-5). Unbounded, a Z1 flat at its floor scored as well as any.
    ("obs_z1.dat", AT10("Z1_ZooCtot"), dict(logscale=True, minimum=0.1, estimate_scale_factor=True,
                                            min_scale_factor=0.2, max_scale_factor=5.0), "zoo"),
    ("obs_z2.dat", AT10("Z2_ZooCtot"), dict(logscale=True, minimum=0.1), "zoo"),
    ("obs_z3.dat", AT10("Z3_ZooCtot"), dict(logscale=True, minimum=0.1), "zoo"),
    ("obs_b1.dat", AT10("B1_c"), dict(logscale=True, minimum=1.0), "bact"),
    ("obs_dic.dat", "O3_c[:,-1,0,0]", dict(logscale=False), "carb"),
    ("obs_ph.dat", "O3_pH[:,-1,0,0]", dict(logscale=False), "carb"),
]
DEFAULT_GROUPS = ("base", "phyto", "zoo", "bact")


def cdom_targets(*_, **__):
    return []


def select(groups=DEFAULT_GROUPS, **_):
    return [t for t in TARGETS if t[3] in groups]


# ---- per-target weights (calibrate.py --weights) -------------------------------------------------------------
# As in Lake Erie: w_c = W_c * S_ref / S_c, S_c = inter-quartile range of the class lnl across a Morris screen
# (tools/class_spread.py), S_ref = median S_c; weights rescaled so that sum(w_c S_c) = sum(S_c).
CLASS = {
    "obs_chl.dat": "chl",
    "obs_no3.dat": "nutrients", "obs_po4.dat": "nutrients", "obs_nh4.dat": "nutrients", "obs_si.dat": "nutrients",
    "obs_diat.dat": "phyto", "obs_p11.dat": "phyto", "obs_p12.dat": "phyto", "obs_p41.dat": "phyto", "obs_p5.dat": "phyto",
    "obs_z1.dat": "zoo", "obs_z2.dat": "zoo", "obs_z3.dat": "zoo", "obs_z4.dat": "zoo",
    "obs_b1.dat": "bact", "obs_dic.dat": "carb", "obs_ph.dat": "carb",
}
# W_c: groups and chl first; relaxed nutrients low (partly circular), bacteria and carbonate lower
CLASS_WEIGHTS = dict(chl=1.0, phyto=1.0, zoo=1.0, nutrients=0.25, bact=0.5, carb=0.25)
# S_c: PLACEHOLDER (all equal) until the first L4 Morris screen; then tools/class_spread.py results/screen_<variant>
CLASS_SPREAD = dict(chl=1.0, phyto=1.0, zoo=1.0, nutrients=1.0, bact=1.0, carb=1.0)


def parse_weights(spec):
    """'default' -> CLASS_WEIGHTS; 'phyto=1.5,bact=0.25' -> overrides; 'none' -> None (plain sum)."""
    if spec in (None, "", "none", "off"):
        return None
    w = dict(CLASS_WEIGHTS)
    if spec != "default":
        for item in spec.split(","):
            k, v = item.split("=")
            if k not in w:
                raise SystemExit(f"unknown target class {k!r}; classes: {', '.join(w)}")
            w[k] = float(v)
    return w


def class_factors(class_weights, classes=None):
    """{class: w_c} for the classes present (all of CLASS_SPREAD by default)."""
    classes = sorted(set(classes or CLASS_SPREAD))
    ref = sorted(CLASS_SPREAD[c] for c in classes)[len(classes) // 2]
    f = {c: class_weights.get(c, 1.0) * ref / CLASS_SPREAD[c] for c in classes}
    scale = sum(CLASS_SPREAD[c] for c in classes) / sum(f[c] * CLASS_SPREAD[c] for c in classes)
    return {c: v * scale for c, v in f.items()}


def target_weights(entries, class_weights):
    """entries: list of (key, obs file, n_obs). Returns {key: weight} (all 1 if class_weights is None)."""
    if class_weights is None:
        return {k: 1.0 for k, _, _ in entries}
    cls = {k: CLASS.get(obs, "other") for k, obs, _ in entries}
    for c in set(cls.values()):
        CLASS_SPREAD.setdefault(c, sorted(CLASS_SPREAD.values())[len(CLASS_SPREAD) // 2])
    f = class_factors(class_weights, cls.values())
    return {k: f[c] for k, c in cls.items()}
