"""Calibration targets for L4 and E1: (obs file, expression on parsac_column.nc, likelihood kwargs, group).

Arrays are (time, z, lat, lon); z index -1 = surface layer. numpy functions are available in expressions without
prefix. Obs files: tools/make_obs_l4.py (no sd column: parsac estimates the sd per target, log10 scale).

Depth: the L4 samples are from 10 m (microscopy, flow cytometry, nutrients, chl); the model is read at the layer
whose centre is nearest 10 m below the surface (AT10; the grid moves with the elevation). Mesozooplankton (WP2 net,
0-50 m) against the column mean. The 2025 targets read X[:,-10], the 10th layer from the surface, centred ~2.1 m.

Groups (switch sets on/off, --targets):
  base : total chl, nutrients (relaxed to the monthly climatology, tau 90 d: partly circular), mesozooplankton
  phyto: carbon of all diatoms (P11 + P12) and P41 phototrophic dinoflagellates (microscopy), P5 picophytoplankton
         (flow cytometry Synechococcus + picoeukaryotes since v12, Synechococcus only before); total protist C
         (protCTot = c + metabolic pools)
  diatsplit: (optional) P11 and P12 against the 2025 winter/summer split files (85 % of diatom C is "summer")
  zoo  : Z1 heterotrophic nanoflagellates (flow cytometry; scale factor fitted: cell size not known), Z2 heterotrophic dinoflagellates, Z3 heterotrophic
         ciliates (microscopy)
  bact : B1 (flow cytometry LNA + HNA)
  comp : (optional) composition ratios within one counting method, model groups mapped in COMP, and log10 ratios
         (LOGRATIO, 2026-12-14): microzooplankton:microphytoplankton (microscopy), HNAN:bacteria (flow cytometry)
         and total heterotrophs:autotrophs (mixed methods); screened with tools/ratio_candidates.py
  viab : viability penalty when a group's annual mean at 10 m drops below a threshold (VIAB), fixed weight 1
  carb : surface DIC and pH, 2008-2014 (optional; TA is relaxed to a constant)

Stations: the target list is shared; a station uses a target only if its obs file is in setups/<ST>/ (calibrate.py
build()). E1 (tools/make_obs_e1.py, tools/make_obs_afc_e1.py) has no microscopy and no HNAN, so only chl (when a
chl file exists), nutrients, P5, P2, B1 and DIC; being stratified, it also has targets at the other sampling depths
(E1_DEPTH, AT(var, z)), all six depths in the default groups, each variable's weight split over its depths
(PROFILE_WEIGHT, target_weights); DIC also at 60 m ("carb"). L4 has no *_<z>m files. The viability pseudo-obs
(obs_viab_*.dat) are only in setups/L4: thresholds are L4 values (VIAB) and the parameters are shared.

Variants with the Karenia CM group M1 (v5; select(..., instances=...)): in "phyto" the P41 target is
obs_p41_nokarenia.dat (P41 without Karenia mikimotoi and Karlodinium veneficum, 64 % of the P41 carbon;
tools/make_obs_p41_nokarenia.py) and M1 has its own target (obs_m1.dat); in "comp" M1 joins P41 among the
dinoflagellates; the P41 viability threshold is 0.1 x the mean of the no-Karenia observations.
"""
COL = "parsac_column.nc"
# index of the layer whose centre is nearest 10 m below the surface, per time: (time, 1, 1, 1)
_ZC = "(cumsum(h[:,::-1],axis=1)[:,::-1]-0.5*h)"          # depth of the layer centre below the surface
_K10 = f"argmin(abs({_ZC}-10.),axis=1)[:,None,:,:]"


def AT10(var):
    return f"take_along_axis({var}, {_K10}, 1)[:,0,0,0]"


def AT(var, depth):
    """var at the layer whose centre is nearest `depth` m below the surface (AT(var, 10) == AT10(var))."""
    k = f"argmin(abs({_ZC}-{float(depth)}),axis=1)[:,None,:,:]"
    return f"take_along_axis({var}, {k}, 1)[:,0,0,0]"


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
    # E1 CTD fluorescence 2014-2017 (tools/make_obs_fluor_e1.py): mixed sensors, drifting vs HPLC -> shape/timing only
    ("obs_fluor.dat", AT10("total_chlorophyll"), dict(logscale=True, minimum=0.05, estimate_scale_factor=True,
                                                     min_scale_factor=0.1, max_scale_factor=10.0), "fluor"),
    # E1 only (stratified, 75 m): nutrients, P5, B1 at the other sampling depths (E1_DEPTH below); P2 in select()
    ("obs_dic_60m.dat", AT("O3_c", 60), dict(logscale=False), "carb"),
    ("obs_ph.dat", "O3_pH[:,-1,0,0]", dict(logscale=False), "carb"),
]

# ---- composition (group "comp", optional) and viability (group "viab") ---------------------------------------
# Obs files: tools/make_obs_comp.py. COMP maps the observed categories (one counting method per ratio) to model
# groups; with another functional-group layout only this mapping changes (e.g. a mixotrophic dinoflagellate
# group would join P41 in "dino"). Same offset in the denominator as the obs files.
COMP_OFFSET = 0.1
COMP = {
    "obs_comp_diatfrac.dat": (("P11", "P12"), ("P41",)),    # microscopy: diatoms vs phototrophic dinoflagellates
    "obs_comp_hdinofrac.dat": (("Z2",), ("Z3",)),            # microscopy: het. dinoflagellates vs ciliates
}


TOTAL_C = {"M1": "M1_c+M1_metc+M1_psapp", "B1": "B1_c"}     # groups without a protCTot/ZooCtot diagnostic


def _csum(groups):
    return "+".join(TOTAL_C.get(g, f"{g}_{'ZooCtot' if g.startswith('Z') else 'protCTot'}") for g in groups)


# Log10 ratios (group "comp"): (num + OFFSET) / (den + OFFSET), each side the sum of its groups at 10 m except Z4
# (WP2 net: column mean), against obs files from samples of the same day (cross-method within 3 days;
# tools/make_obs_comp.py). Same-sample ratios cancel the scatter the two groups share (patchiness, water mass,
# method): 64 % of it for microzoo:microphyto, 23 % for HNAN:bacteria (tools/ratio_candidates.py). Ratios with
# HNAN carbon (cell size assumed) get the fitted scale factor of the Z1 target, so only their pattern counts.
# With M1, M1 joins P41 wherever P41 appears (the obs P41 here include Karenia).
_SCALE = dict(estimate_scale_factor=True, min_scale_factor=0.2, max_scale_factor=5.0)
LOGRATIO = {
    "obs_ratio_microzoo.dat": (("Z2", "Z3"), ("P11", "P12", "P41"), {}),            # microscopy
    "obs_ratio_hnanbact.dat": (("Z1",), ("B1",), _SCALE),                           # flow cytometry
    "obs_ratio_zoophyto.dat": (("Z1", "Z2", "Z3", "Z4"), ("P11", "P12", "P41", "P5"), _SCALE),   # mixed
}


def _side(groups):
    at10 = [g for g in groups if g != "Z4"]
    parts = ([AT10(_csum(at10))] if at10 else []) + ([COLMEAN(_csum(("Z4",)))] if "Z4" in groups else [])
    return "+".join(parts)


def _logratio(num, den):
    return f"(({_side(num)})+{COMP_OFFSET})/(({_side(den)})+{COMP_OFFSET})"


def _frac(num, den):
    a, b = _csum(num), _csum(den)
    return AT10(f"({a})/(({a})+({b})+{COMP_OFFSET})")


# Viability: penalty min(log10(365-day running mean at 10 m / threshold), 0) against pseudo-observations of 0 on
# 1 July, sd VIAB_SD: a group 10x below its threshold costs 0.5/VIAB_SD^2 = 50 per year (~400 over 2011-2018,
# about the inter-quartile range of the total in the v4 screen), 100x below four times that. Thresholds (mg C
# m-3): 0.1 x the mean of the 10 m observations (Z1: 0.02 x; HNAN carbon uncertain ~5x); printed by
# tools/make_obs_comp.py. L4 values: a second station needs its own.
VIAB_SD = 0.1
VIAB = dict(P41=0.803, P5=1.31,     # P5 1.31 since v12 (SYN + PEUK; SYN only 0.663)
            Z1=0.073, Z2=0.49, Z3=0.069)


def _viab(g, thr):
    run = f"convolve({AT10(_csum((g,)))}, ones(365)/365., 'same')"
    return f"minimum(log10(maximum({run}, 1e-12)/{thr}), 0.)"


# E1 depth targets: obs_<v>_<z>m.dat (tools/make_obs_e1.py, make_obs_afc_e1.py, make_obs_pigments_e1.py), every
# sampling depth in the default groups. To keep one variable from counting once per depth, target_weights() divides
# the weight of each depth of a profile (the 10 m obs_<v>.dat + the obs_<v>_<z>m.dat files present at that station)
# by the number of depths, times PROFILE_WEIGHT: the whole E1 profile of a variable weighs PROFILE_WEIGHT x one L4
# target (2026-12-17; before: 10 + 60 m at full weight each, 0-40 m optional).
PROFILE_WEIGHT = 1.0
E1_DEPTH = {   # obs stem: (model expression, kwargs, group, depths [m]); class: E1_CLASS, else by group
    "no3": ("N3_n", dict(logscale=True, minimum=0.1), "base", (0, 20, 30, 40, 60)),
    "po4": ("N1_p", dict(logscale=True, minimum=0.02), "base", (0, 20, 30, 40, 60)),
    "nh4": ("N4_n", dict(logscale=True, minimum=0.05), "base", (0, 20, 30, 40, 60)),
    "si": ("N5_s", dict(logscale=True, minimum=0.1), "base", (0, 20, 30, 40, 60)),
    "p5": ("P5_protCTot", dict(logscale=True, minimum=0.1), "phyto", (2, 20, 30, 40, 60)),
    "b1": ("B1_c", dict(logscale=True, minimum=1.0), "bact", (2, 20, 30, 40, 60)),
    "p2": ("P2_protCTot", dict(logscale=True, minimum=0.1), "phyto", (2, 20, 30, 40, 60)),   # variants with P2
    "chl": ("total_chlorophyll", dict(logscale=True, minimum=0.05), "base", (0, 20, 30, 40, 60)),   # HPLC 2002-2013
}
E1_CLASS = {"chl": "chl"}


def _e1_depth(stem):
    expr, kw, grp, depths = E1_DEPTH[stem]
    return [(f"obs_{stem}_{z}m.dat", AT(expr, z), dict(kw), grp) for z in depths]


def profile_stem(obs):
    """'no3' for obs_no3.dat and obs_no3_<z>m.dat (stems of E1_DEPTH), else None."""
    import re
    m = re.fullmatch(r"obs_([a-z0-9]+?)(?:_\d+m)?\.dat", obs)
    return m.group(1) if m and m.group(1) in E1_DEPTH else None


TARGETS += [t for stem in E1_DEPTH if stem != "p2" for t in _e1_depth(stem)]
TARGETS += [(obs, _frac(num, den), dict(logscale=False), "comp") for obs, (num, den) in COMP.items()]
TARGETS += [(obs, _logratio(num, den), dict(logscale=True, minimum=1e-4, **kw), "comp")
            for obs, (num, den, kw) in LOGRATIO.items()]
TARGETS += [(f"obs_viab_{g.lower()}.dat", _viab(g, thr), dict(logscale=False, sd=VIAB_SD), "viab")
            for g, thr in VIAB.items()]

DEFAULT_GROUPS = ("base", "phyto", "zoo", "bact", "viab")


def cdom_targets(*_, **__):
    return []


VIAB_P2 = 2.52      # 0.1 x mean of obs_p2.dat (tools/make_obs_p2.py; 2026-12-16)
VIAB_M1 = dict(VIAB, P41=0.293, M1=0.51)  # P41 from obs_p41_nokarenia.dat; M1 0.1 x mean of obs_m1.dat (2026-12-14:
                                          # cal1 v5 let M1 die out, its own target cannot see below the 0.1 floor)


def select(groups=DEFAULT_GROUPS, instances=None, **_):
    """Targets of the groups. instances: model instance names of the variant (fabm.yaml).
    With M1 the P41 target, the dinoflagellate side of the composition ratio and the P41 viability threshold change
    (see the module doc). With P2 (nano-phytoplankton, v8): target obs_p2.dat (flow cytometry NEUK + CRYPTO),
    viability threshold VIAB_P2, and the heterotroph:autotroph ratio uses obs_ratio_zoophyto_nano.dat with P2 on the
    autotroph side."""
    sel = [t for t in TARGETS if t[3] in groups]
    inst = set(instances or ())
    m1, p2 = "M1" in inst, "P2" in inst
    if not (m1 or p2):
        return sel
    out = []
    for t in sel:
        if m1 and t[0] == "obs_p41.dat":
            out.append(("obs_p41_nokarenia.dat",) + t[1:])
            out.append(("obs_m1.dat", AT10(TOTAL_C["M1"]), dict(logscale=True, minimum=0.1), "phyto"))
        elif m1 and t[0] == "obs_comp_diatfrac.dat":
            num, den = COMP[t[0]]
            out.append((t[0], _frac(num, den + ("M1",))) + t[2:])
        elif t[0] == "obs_viab_p41.dat":
            out.append((t[0], _viab("P41", VIAB_M1["P41"] if m1 else VIAB["P41"])) + t[2:])
            if m1:
                out.append(("obs_viab_m1.dat", _viab("M1", VIAB_M1["M1"])) + t[2:])
            if p2:
                out.append(("obs_viab_p2.dat", _viab("P2", VIAB_P2)) + t[2:])
        elif t[0] in LOGRATIO:
            num, den, _ = LOGRATIO[t[0]]
            add = (lambda gs: gs + ("M1",) if "P41" in gs else gs) if m1 else (lambda gs: gs)
            name = t[0]
            if p2 and t[0] == "obs_ratio_zoophyto.dat":
                name, den = "obs_ratio_zoophyto_nano.dat", den + ("P2",)
            out.append((name, _logratio(add(num), add(den))) + t[2:])
        elif p2 and t[0] == "obs_p5.dat":
            out.append(t)
            out.append(("obs_p2.dat", AT10("P2_protCTot"), dict(logscale=True, minimum=0.1), "phyto"))
            out += [t for t in _e1_depth("p2") if t[3] in groups]
        else:
            out.append(t)
    return out


# ---- per-target weights (calibrate.py --weights) -------------------------------------------------------------
# As in Lake Erie: w_c = W_c * S_ref / S_c, S_c = inter-quartile range of the class lnl across a Morris screen
# (tools/class_spread.py), S_ref = median S_c; weights rescaled so that sum(w_c S_c) = sum(S_c).
CLASS = {
    "obs_chl.dat": "chl",
    "obs_no3.dat": "nutrients", "obs_po4.dat": "nutrients", "obs_nh4.dat": "nutrients", "obs_si.dat": "nutrients",
    "obs_diat.dat": "phyto", "obs_p11.dat": "phyto", "obs_p12.dat": "phyto", "obs_p41.dat": "phyto", "obs_p5.dat": "phyto",
    "obs_p41_nokarenia.dat": "phyto", "obs_m1.dat": "phyto",
    "obs_z1.dat": "zoo", "obs_z2.dat": "zoo", "obs_z3.dat": "zoo", "obs_z4.dat": "zoo",
    "obs_b1.dat": "bact", "obs_dic.dat": "carb", "obs_ph.dat": "carb",
    "obs_dic_60m.dat": "carb", "obs_fluor.dat": "chl",
    **{f"obs_{stem}_{z}m.dat": E1_CLASS.get(stem, {"base": "nutrients"}.get(v[2], v[2]))
       for stem, v in E1_DEPTH.items() for z in v[3]},
    "obs_comp_diatfrac.dat": "comp", "obs_comp_hdinofrac.dat": "comp",
    **{obs: "comp" for obs in LOGRATIO}, "obs_viab_m1.dat": "viab",
    "obs_p2.dat": "phyto", "obs_viab_p2.dat": "viab", "obs_ratio_zoophyto_nano.dat": "comp",
    **{f"obs_viab_{g.lower()}.dat": "viab" for g in VIAB},
}
# classes outside the spread normalisation: fixed weight (the viability penalty is a constraint, not a fit)
FIXED_WEIGHT = dict(viab=1.0)
# W_c: groups and chl first; relaxed nutrients low (partly circular), bacteria and carbonate lower
CLASS_WEIGHTS = dict(chl=1.0, phyto=1.0, zoo=1.0, nutrients=0.25, bact=0.5, carb=0.25, comp=0.3)   # comp: correlated with phyto/zoo; 0.5 -> 0.3 when 3 log ratios joined the 2 fractions (2026-12-14)
# S_c: PLACEHOLDER (all equal) until the first L4 Morris screen; then tools/class_spread.py results/screen_<variant>
CLASS_SPREAD = dict(chl=126.1, phyto=213.4, zoo=151.3, nutrients=133.9, bact=317.2, carb=150.0)   # screen_v4 IQR; carb not screened (median)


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
    """entries: list of (key, obs file, n_obs[, station]). Returns {key: weight} (all 1 if class_weights is None).
    With stations given, the depths of one profile at one station (profile_stem) share PROFILE_WEIGHT x the class
    weight: each gets PROFILE_WEIGHT / n_depths (a station with only the 10 m file, L4, keeps the full weight)."""
    entries = [tuple(e) + (None,) * (4 - len(e)) for e in entries]
    if class_weights is None:
        return {k: 1.0 for k, *_ in entries}
    cls = {k: CLASS.get(obs, "other") for k, obs, _, _ in entries}
    fit = {c for c in cls.values() if c not in FIXED_WEIGHT}
    for c in fit:     # e.g. comp before it has been screened: the median spread
        CLASS_SPREAD.setdefault(c, sorted(CLASS_SPREAD.values())[len(CLASS_SPREAD) // 2])
    f = class_factors(class_weights, fit) if fit else {}
    f.update(FIXED_WEIGHT)
    from collections import Counter
    n = Counter((st, profile_stem(obs)) for _, obs, _, st in entries if st is not None and profile_stem(obs))
    prof = {k: (PROFILE_WEIGHT / n[(st, profile_stem(obs))] if n.get((st, profile_stem(obs)), 1) > 1 else 1.0)
            for k, obs, _, st in entries}
    return {k: f[c] * prof[k] for k, c in cls.items()}
