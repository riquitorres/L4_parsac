"""Prior ranges for the zooplankton capture-rate indices CRi_p (DRAMA_zooplankton, swCI = 0) from the encounter
model of the ZooDRAMA configuration workbook (docs/ZooDRAMA_S_config_v4_lakeErie.xlsx, sheets 'Prey capture' and
'Allometric Grazing') and of the swCI = 2 branch of DRAMA_zooplankton.F90.

For predator Z and prey p (both per organism):
  encounter volume rate  E = 86400 pi (r_p + rXSA)^2 F / 3                        (m3 predator-1 d-1)
      F = (v_s^2 + 3 v_f^2 + 4 w^2) / sqrt(v_f^2 + w^2)   v_f, v_s: the faster and slower of v_Z, v_p (m s-1)
      w^2 = 3.615 (eps rXSA)^(2/3)   turbulent velocity at the predator's reactive scale (Rothschild & Osborn 1988)
      v = 1e-6 * 38.542 ESD^0.5424 for motile protists (Flynn & Mitra 2016), ZooMot for metazoa, 0 for non-motile
  capture       PR = size window of the 'Allometric Grazing' sheet (min, optimum, max prey ESD as % of predator
                ESD; sigmoid shape cESDH, cESDK; at satiation 0, i.e. the widest window) times OptCR (feeding type:
                share of encountered prey of optimal size that is captured)
  CRi = OptCR * PR * E * 1e9 / Czoo        ((gC prey / gC pred / d) per mg C prey m-3), Czoo = pgC per predator
  (Prey C per cell cancels: encounters scale with cells = C / Ccell, ingestion with Ccell.)

Uncertain traits (ESD, motility, Czoo, OptCR, turbulence) are sampled log-uniformly within the ranges of the traits
file; the 5-50-95 % quantiles give lower bound, prior mean and upper bound for each CRi. 'ceiling' is the 95 %
quantile with every encounter captured (OptCR = PR = 1): a CRi above it needs more prey contact than the encounter
physics allows, whatever the feeding type.
Then the CRi of a fabm.yaml (prior variant, a calibration best) are compared with those ranges.

Note: DRAMA_zooplankton.F90 (swCI = 2) computes w2 = 2.41*1.5*(epsilon*rXSA)**(2/3) with rXSA in um, which makes the
turbulent velocity 100 x too large; here rXSA is in m. It does not matter while swCI = 0.

Usage:
  python tools/cri_prior.py [--traits setups/L4/groups/cri_traits.yaml] [--yaml fabm.yaml:label ...]
                            [--csv out.csv] [--check-xlsx]
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, yaml

ROOT = Path(__file__).resolve().parents[1]
N = 20000


def velocity(esd_um, motile, zoomot=None):
    if zoomot is not None:
        return zoomot
    return motile * 1e-6 * 38.542 * esd_um ** 0.5424 + 1e-12


def size_window(esd_p, esd_z, s1, psopt, s5, cH, cK, cSH=0.5, sat=0.0, relative=True):
    """'Allometric Grazing' sheet / DRAMA_zooplankton.F90 swCI=2: capture potential quotient PR_pALT (0-1)"""
    cso, csopt, csm = (esd_z * s1 / 100, esd_z * psopt / 100, esd_z * s5 / 100) if relative else (s1, psopt, s5)
    csoOp = csopt - (1 - sat + 0.01) ** cSH * (csopt - cso)
    csmOp = csopt + (1 - sat + 0.01) ** cSH * (csm - csopt)
    rcso = np.where((esd_p > csoOp) & (esd_p <= csopt), (esd_p - csoOp) / (csopt - csoOp), np.where(esd_p > csopt, 1.0, 0.0))
    rcsm = np.where((esd_p < csmOp) & (esd_p >= csopt), (csmOp - esd_p) / (csmOp - csopt), np.where(esd_p < csopt, 1.0, 0.0))
    f = lambda r: (1 + cK ** cH) * r ** cH / (r ** cH + cK ** cH)
    return f(rcso) * f(rcsm)


def cri(esd_p, mot_p, esd_z, czoo, v_z, eps, optcr, pr, multxsa=1.0):
    rz = multxsa * esd_z / 2 * 1e-6; rp = esd_p / 2 * 1e-6
    v_p = mot_p * 1e-6 * 38.542 * esd_p ** 0.5424 + 1e-12
    w2 = 3.615 * (eps * rz) ** (2 / 3)
    vf, vs = np.maximum(v_p, v_z), np.minimum(v_p, v_z)
    F = (vs ** 2 + 3 * vf ** 2 + 4 * w2) / np.sqrt(vf ** 2 + w2)
    E = 86400 * np.pi * (rp + rz) ** 2 * F / 3
    return optcr * pr * E * 1e9 / czoo


def logu(rng, lo, hi, n):
    lo, hi = float(lo), float(hi)
    return np.full(n, lo) if lo == hi else 10 ** rng.uniform(np.log10(lo), np.log10(hi), n)


def protist_c(esd, a, b):
    return a * (4 / 3 * np.pi * (esd / 2) ** 3) ** b


def taxa_sampler(path):
    """groups of the taxa table of tools/l4_group_sizes.py: draw (ESD, C per organism) of taxa with probability
    proportional to their mean biomass (the size spectrum of the group's carbon)"""
    if not path:
        return {}
    t = pd.read_csv(path if Path(path).is_absolute() else ROOT / path); out = {}
    for g, d in t.groupby("group"):
        w = d.biomass.values / d.biomass.sum(); e, c = d.esd.values, d.cpc.values
        out[g] = lambda rng, n, w=w, e=e, c=c: (lambda i: (e[i], c[i]))(rng.choice(len(w), n, p=w))
    return out


def ranges(traits, n=N, seed=1):
    rng = np.random.default_rng(seed)
    T = yaml.safe_load(open(traits))
    prey, pred, eps = T["prey"], T["predators"], T["turbulence_eps"]
    taxa = taxa_sampler(T.get("taxa_sizes"))
    rows = []
    for z, P in pred.items():
        if P.get("from_taxa") and z in taxa:          # predator size and C from the L4 taxa of the group
            esd_z, czoo = taxa[z](rng, n)
            v_z = logu(rng, *P["ZooMot"], n) if P.get("metazoan") else velocity(esd_z, 1.0)
        else:
            esd_z = logu(rng, *P["ESD"], n)
            if P.get("metazoan"):
                czoo = logu(rng, *P["Czoo"], n); v_z = logu(rng, *P["ZooMot"], n)
            else:
                czoo = protist_c(esd_z, P["a"], P["b"]); v_z = velocity(esd_z, 1.0)
        e = logu(rng, *eps, n)
        for p, oc in P["prey"].items():
            q = prey[p]
            esd_p = taxa[p](rng, n)[0] if q.get("from_taxa") and p in taxa else logu(rng, *q["ESD"], n)
            w = P["window"]
            pr = size_window(esd_p, esd_z, w["s1"], w["psOpt"], w["s5"], w.get("cESDH", 4), w.get("cESDK", 0.5))
            optcr = logu(rng, *oc, n)
            c = cri(esd_p, q["motile"], esd_z, czoo, v_z, e, optcr, pr)
            q5, q50, q95 = np.quantile(c, [0.05, 0.5, 0.95])
            # encounter ceiling: every encounter captured (OptCR = PR = 1), 95 % quantile of the trait ranges
            ceil = np.quantile(cri(esd_p, q["motile"], esd_z, czoo, v_z, e, 1.0, 1.0), 0.95)
            rows.append(dict(pred=z, prey=p, cri_lo=q5, cri_med=q50, cri_hi=q95, ceiling=ceil, pr_med=float(np.median(pr)),
                             feeding=P.get("feeding", "")))
    return pd.DataFrame(rows)


def model_cri(fabm, groups):
    inst = yaml.safe_load(open(fabm))["instances"]; out = {}
    for z in groups:
        if z not in inst:
            continue
        c, p = inst[z].get("coupling", {}), inst[z]["parameters"]
        for i in range(1, int(p.get("nprey", 0)) + 1):
            if f"prey{i}" in c and f"CRi_p{i}" in p:
                out[(z, c[f"prey{i}"])] = float(p[f"CRi_p{i}"])
    return out


def check_xlsx():
    """Reproduce 'Prey capture'!O64 of the Lake Erie workbook: Z4 (ESD 284 um, 1.2e6 pgC, 1.5 mm/s) on prey#1
    (ESD 124 um, motile), OptCR 0.1, turbulence 0, no size window: 0.00147088 (gC/gC/d)/(mgC/m3)."""
    v = cri(np.array([124.07]), 1, 284.0496, 1.2e6, 0.0015, 0.0, 0.1, 1.0)[0]
    print(f"xlsx check: {v:.8f} (workbook 0.00147088)")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--traits", default=str(ROOT / "setups/L4/groups/cri_traits.yaml"))
    a.add_argument("--yaml", nargs="*", default=[f"{ROOT}/setups/L4/fabm_v6.yaml:v6"])
    a.add_argument("--csv"); a.add_argument("--check-xlsx", action="store_true")
    o = a.parse_args()
    if o.check_xlsx:
        check_xlsx()
    R = ranges(o.traits)
    for spec in o.yaml:
        f, _, lab = spec.partition(":"); m = model_cri(f, R.pred.unique())
        R[lab] = [m.get((z, p), np.nan) for z, p in zip(R.pred, R.prey)]
        R[f"{lab}_pos"] = np.where(np.isnan(R[lab]), "", np.where(R[lab] > R.ceiling, "ABOVE CEILING",
                                   np.where(R[lab] < R.cri_lo, "below", np.where(R[lab] > R.cri_hi, "above", "in"))))
    pd.set_option("display.width", 250)
    print(R.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    if o.csv:
        R.to_csv(o.csv, index=False)


def catalogue_rows(R, catalogue, fabm, best=None):
    """Proposed bounds and prior means for the CRi rows of a parameter catalogue. Tied rows (several paths) take the
    union of the ranges and the geometric mean of the medians. Lower bound max(5 % quantile, median / 30) so that
    log-scaled bounds stay finite; prey that fall outside the size window (median 0) are marked 'fix'."""
    import csv
    inst = yaml.safe_load(open(fabm))["instances"]
    rows = [r for r in csv.DictReader(l for l in open(catalogue) if not l.startswith("#")) if "/CRi_p" in r["paths"]]
    rd = {(a, b): r for a, b, r in zip(R.pred, R.prey, R.to_dict("records"))}
    bv = {}
    if best:
        for l in open(best):
            if not l.startswith("#") and l.strip():
                bv[l.split("\t")[0]] = float(l.split("\t")[1])
    out = []
    for r in rows:
        pairs = []
        for path in r["paths"].split(";"):
            z, par = path.split("/"); i = par.replace("CRi_p", "")
            pairs.append((z, inst[z]["coupling"][f"prey{i}"]))
        got = [rd[p] for p in pairs if p in rd]
        if not got:
            continue
        med = float(np.exp(np.mean([np.log(max(g["cri_med"], 1e-30)) for g in got])))
        lo = min(g["cri_lo"] for g in got); hi = max(g["cri_hi"] for g in got); ceil = max(g["ceiling"] for g in got)
        action = "fix" if med < 1e-8 else "bounds"
        new_lo = max(lo, med / 30) if action == "bounds" else np.nan
        cur = bv.get(r["name"], np.nan)
        out.append(dict(name=r["name"], pairs="+".join(f"{a}<-{b}" for a, b in pairs), cat_min=float(r["min"]),
                        cat_max=float(r["max"]), new_min=new_lo, new_mean=med, new_max=hi, ceiling=ceil,
                        best=cur, best_vs_new=("" if np.isnan(cur) else "ABOVE CEILING" if cur > ceil else
                                               "above" if cur > hi else "below" if cur < new_lo else "in"),
                        action=action))
    return pd.DataFrame(out)


def write_catalogue(T, src, dst, header_note):
    """Copy catalogue src to dst with the CRi rows of T given the encounter-model ranges: bounds rows get
    [new_min, new_max] and prior mean new_mean; 'fix' rows (prey outside the size window) get [1e-6, max(new_max,
    1e-5)], i.e. kept but switched nearly off. The note column records the change."""
    import csv, io
    lines = open(src).read().splitlines(); hdr = lines[0]
    rows = list(csv.DictReader(io.StringIO("\n".join(lines[1:])))); fields = list(rows[0].keys())
    t = {r["name"]: r for r in T.to_dict("records")}
    for r in rows:
        if r["name"] not in t:
            continue
        q = t[r["name"]]; old = f"{r['min']}-{r['max']}"
        if q["action"] == "bounds":
            lo, hi, m = q["new_min"], q["new_max"], q["new_mean"]
            note = f"encounter-model range ({q['pairs']}; tools/cri_prior.py, 5-95 %, median prior)"
        else:
            lo, hi = 1e-6, max(q["new_max"], 1e-5); m = float(np.sqrt(lo * hi))
            note = f"prey outside the size window of the encounter model ({q['pairs']}): nearly off"
        r.update(min=f"{lo:.4g}", max=f"{hi:.4g}", mean=f"{m:.4g}", log="1",
                 note=f"{note}; was {old} (2026-12-16)")
    buf = io.StringIO(); w = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    open(dst, "w").write(hdr + " " + header_note + "\n" + buf.getvalue())
