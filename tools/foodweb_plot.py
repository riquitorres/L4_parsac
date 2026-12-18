"""Food-web diagram of the L4 model: groups placed by size (ESD, log axis) and trophic layer, links coloured by how the
model capture rate CRi compares with the encounter model (tools/cri_prior.py, setups/L4/groups/cri_traits.yaml).
2026-12-18.

  node: circle at the median ESD (biomass-weighted from l4_taxa_sizes.csv for from_taxa groups, geometric centre of
        the ESD range otherwise); horizontal bar = 5-95 % ESD; circle area grows with log ESD
  link: prey -> predator, width ~ log10 CRi (links below 1e-5 are treated as off and not drawn), colour:
        within the encounter 5-95 % range | above the 95 % but below the ceiling | above the ceiling (every encounter
        captured) | outside the size window (encounter median 0)
Panels: one per fabm.yaml given (e.g. cal7b best and the cal8 v11 start).
Usage: python tools/foodweb_plot.py --yaml A.yaml:"cal7b best (v9)" B.yaml:"cal8 best (v12)" --out results/figures/foodweb.png
  e.g. A = results/monitor_v9_cal7b/runs/best/v9/L4/fabm.yaml, B = results/monitor_v12_cal8/runs/best/v12/L4/fabm.yaml
  (any fabm.yaml; the label after ":" is the panel title)
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd, yaml
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    import cri_prior as C

TRAITS = ROOT / "setups/L4/groups/cri_traits.yaml"
LAYER = {"B1": 0.0, "P5": 0.0, "P2": 0.0, "P11": 0.0, "P12": 0.0, "P41": 0.0, "M1": 0.55,
         "Z1": 1.0, "Z3": 2.0, "Z2": 2.35, "Z4": 3.2}
LABEL = {"B1": "B1 bacteria", "P5": "P5 picophyto-\nplankton", "P2": "P2 nanoflagellates\n(+ cryptophytes)",
         "P11": "P11 cold diatoms", "P12": "P12 warm diatoms", "P41": "P41 dinoflagellates", "M1": "M1 Karenia",
         "Z1": "Z1 HNAN", "Z2": "Z2 het. dinoflagellates", "Z3": "Z3 ciliates", "Z4": "Z4 copepods"}
FILL = {"B1": "#9aa5b1", "P5": "#2a9d5c", "P2": "#58b368", "P11": "#8ab17d", "P12": "#5c946e", "P41": "#e9c46a",
        "M1": "#c8a2c8", "Z1": "#7fb3d5", "Z2": "#5b8db8", "Z3": "#3a6ea5", "Z4": "#1d3557"}
CLS = {"in": ("#6c757d", "within encounter 5–95 %"), "hi": ("#f4a261", "above encounter 95 %"),
       "ceil": ("#d62828", "above encounter ceiling"), "out": ("#d62828", "outside size window (encounter median 0)")}


def sizes():
    t = yaml.safe_load(open(TRAITS)); tax = pd.read_csv(ROOT / t["taxa_sizes"])
    out = {}
    for g, spec in {**t["prey"], **t["predators"]}.items():
        if spec.get("from_taxa") and g in set(tax.group):
            d = tax[tax.group == g].sort_values("esd"); w = d.biomass.cumsum() / d.biomass.sum()
            q = lambda p: float(np.interp(p, w, d.esd))
            out[g] = (q(0.5), q(0.05), q(0.95))
        elif "ESD" in spec:
            lo, hi = spec["ESD"]; out[g] = (float(np.sqrt(lo * hi)), lo, hi)
    return out


def links(fabm):
    I = yaml.safe_load(open(fabm))["instances"]
    for z in ("Z1", "Z2", "Z3", "Z4"):
        c, p = I[z]["coupling"], I[z]["parameters"]
        for k, v in c.items():
            if k.startswith("prey") and k[4:].isdigit():
                yield z, v, float(p.get(f"CRi_p{k[4:]}", 0))


def classify(R, z, prey, cri):
    r = R[(R.pred == z) & (R.prey == prey)]
    if r.empty:
        return "in"
    r = r.iloc[0]
    if r.cri_med <= 0 and cri > r.cri_hi:
        return "out"
    if cri > r.ceiling:
        return "ceil"
    if cri > r.cri_hi:
        return "hi"
    return "in"


def panel(ax, fabm, title, S, R):
    pos = {g: (np.log10(S[g][0]), LAYER[g]) for g in LAYER if g in S}
    pos["P12"] = (pos["P12"][0], pos["P12"][1] - 0.18); pos["P41"] = (pos["P41"][0], pos["P41"][1] + 0.18)
    for z, prey, cri in links(fabm):
        if cri < 1e-5 or prey not in pos or z not in pos:
            continue
        cls = classify(R, z, prey, cri); col = CLS[cls][0]
        w = 0.4 + 0.9 * (np.log10(cri) + 5)          # 1e-5 -> 0.4, 1 -> 4.9
        (x0, y0), (x1, y1) = pos[prey], pos[z]
        rad = 0.25 if x1 >= x0 else -0.25
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
                                     mutation_scale=8 + w, lw=w, color=col, alpha=0.75, zorder=1,
                                     shrinkA=12, shrinkB=14, linestyle="--" if cls == "out" else "-"))
        xm, ym = (x0 + x1) / 2 + rad * (y1 - y0) * 0.18, (y0 + y1) / 2 - rad * (x1 - x0) * 0.25
        ax.text(xm, ym, f"{cri:.2g}", fontsize=6, color=col, ha="center", va="center", zorder=3,
                bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.8))
    for g, (x, y) in pos.items():
        med, lo, hi = S[g]
        ax.plot([np.log10(lo), np.log10(hi)], [y, y], color=FILL[g], lw=2.5, alpha=0.45, zorder=2,
                solid_capstyle="round")
        ax.scatter([x], [y], s=60 + 140 * (np.log10(med) + 0.5), color=FILL[g], ec="white", lw=1.5, zorder=4)
        ax.text(x, y - 0.17 if LAYER[g] < 0.5 else y + 0.17, f"{LABEL[g]}\n{med:.3g} µm", fontsize=7,
                ha="center", va="top" if LAYER[g] < 0.5 else "bottom", zorder=5)
    ax.set_xlim(np.log10(0.3), np.log10(1500)); ax.set_ylim(-0.75, 3.75)
    ticks = [0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
    ax.set_xticks(np.log10(ticks)); ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_xlabel("equivalent spherical diameter (µm, log scale; bar = 5–95 % of biomass)")
    ax.set_yticks([0, 1, 2.15, 3.2]); ax.set_yticklabels(["autotrophs,\nbacteria", "nano-\nheterotrophs",
                                                          "micro-\nzooplankton", "meso-\nzooplankton"])
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_title(title, fontsize=10, loc="left")


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--yaml", nargs="+", required=True)
    a.add_argument("--out", default=str(ROOT / "results/figures/foodweb.png")); o = a.parse_args()
    S = sizes()
    with contextlib.redirect_stdout(io.StringIO()):
        R = C.ranges(TRAITS)
    fig, axs = plt.subplots(len(o.yaml), 1, figsize=(13, 6.2 * len(o.yaml)), squeeze=False)
    for ax, spec in zip(axs[:, 0], o.yaml):
        f, _, t = spec.partition(":")
        panel(ax, f, t or Path(f).parent.name, S, R)
    h = [Line2D([], [], color=c, lw=2, ls="--" if k == "out" else "-", label=l) for k, (c, l) in CLS.items()]
    h += [Line2D([], [], color="#6c757d", lw=0.4 + 0.9 * (np.log10(v) + 5), label=f"CRi {v:g}") for v in (1e-4, 1e-2, 0.3)]
    axs[0, 0].legend(handles=h, fontsize=7, frameon=False, loc="upper left", ncol=2,
                     title="link: prey → predator, label = CRi (d⁻¹ per mg C m⁻³)", title_fontsize=7)
    fig.tight_layout(); Path(o.out).parent.mkdir(parents=True, exist_ok=True); fig.savefig(o.out, dpi=130)
    print("wrote", o.out)
