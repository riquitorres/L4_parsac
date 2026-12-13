"""Free-parameter catalogue for the calibration and sensitivity screen (parameters_v1.csv: tools/make_parameters_v1.py).

Each row is one free ("master") parameter, applied at every station:
  mode value   : the yaml parameters in `paths` are set to the free value (several paths = tied, same value)
  mode factor  : each yaml parameter is set to its own variant value x the free factor (ties parameters with
                 different values, e.g. KtPo and KtP, or Z4 NxH_p4 and Z5 NxH_p3); min/max are factors
  log 1        : log-scale (prior Gaussian in log10, sd given as a x/÷ factor; screen samples log-uniformly)
  prior_sd     : blank -> range/4 (linear) or (max/min)**(1/4) (log), i.e. the bounds are ~±2 sd
  variants     : all | mixo (P4mixo variants only) | nomixo
  requires     : optional target the parameter only makes sense with (cdom)
  in_v26       : 1 = one of the 8 parameters of calibrate_v26
  mean         : optional (parameters_v28.csv): prior mean; blank = the variant's fabm.yaml value (factor: 1)

Prior means are the variant's fabm.yaml values (factor parameters: 1), clipped into the bounds, unless the
catalogue gives a mean. Catalogue file: --catalogue (default parameters_v1.csv).

Selections (--params):
  A, AB, ABC... : tiers;  v26 : the 8 v26 parameters;  file.txt : one name per line (e.g. from screen.py);
  name1,name2   : explicit names.
"""
import csv
from pathlib import Path
import yaml

HERE = Path(__file__).resolve().parent
CSV = HERE / "parameters_v2.csv"


class Par:
    def __init__(self, row):
        self.name = row["name"]; self.tier = row["tier"]; self.group = row["group"]; self.mode = row["mode"]
        self.paths = [f"instances/{p.split('/')[0]}/parameters/{p.split('/')[1]}" for p in row["paths"].split(";")]
        self.lo, self.hi = float(row["min"]), float(row["max"])
        self.log = row["log"] == "1"
        self.prior_sd = float(row["prior_sd"]) if row["prior_sd"] else (
            (self.hi / self.lo) ** 0.25 if self.log else (self.hi - self.lo) / 4)
        self.variants = row["variants"]; self.requires = row["requires"]; self.in_v26 = row["in_v26"] == "1"
        self.note = row["note"]
        self.base = {}          # yaml path -> variant value (set by attach_yaml)
        self.mean = 1.0 if self.mode == "factor" else None
        self.mean_override = float(row["mean"]) if row.get("mean") else None

    def attach_yaml(self, fabm_yaml):
        y = yaml.safe_load(open(fabm_yaml))["instances"]
        for p in self.paths:
            _, inst, _, par = p.split("/")
            pars = {k.lower(): (k, v) for k, v in y.get(inst, {}).get("parameters", {}).items()}
            if par.lower() not in pars:
                return False
            self.base[p] = float(pars[par.lower()][1])
        if self.mean_override is not None:
            v = self.mean_override
            eps = 1e-4 * (self.hi - self.lo)
            self.mean = min(max(v, self.lo * 1.0001 if self.log else self.lo + eps),
                            self.hi * 0.9999 if self.log else self.hi - eps)
        elif self.mode == "value":
            v = self.base[self.paths[0]]
            eps = 1e-4 * (self.hi - self.lo)
            self.mean = min(max(v, self.lo * 1.0001 if self.log else self.lo + eps),
                            self.hi * 0.9999 if self.log else self.hi - eps)
            if not (self.lo <= v <= self.hi):
                print(f"warning: {self.name} = {v:g} in the yaml is outside [{self.lo:g}, {self.hi:g}]; prior mean clipped")
        return True

    def to_yaml(self, x):
        """free value -> {yaml path: value}"""
        if self.mode == "factor":
            return {p: b * x for p, b in self.base.items()}
        return {p: x for p in self.paths}

    def tuple(self):
        """(min, max, log, prior mean, prior sd, paths): the layout used by calibrate_v26/monitor.py"""
        return (self.lo, self.hi, self.log, self.mean, self.prior_sd, self.paths)


def catalogue_path(name=None):
    """None -> parameters_v1.csv; a bare name is looked up next to this file."""
    if not name:
        return CSV
    p = Path(name)
    return p if p.is_file() else HERE / name


def load(variant, fabm_yaml, select="A", requires=(), quiet=False, catalogue=None):
    """Parameters for a variant: {name: Par}, in catalogue order."""
    rows = list(csv.DictReader(l for l in open(catalogue_path(catalogue)) if not l.startswith("#")))
    mixo = "P4mixo" in variant
    if select == "v26":
        names = {r["name"] for r in rows if r["in_v26"] == "1"} | ({"P4_CRi_p1"} if mixo else set())
        keep = lambda r: r["name"] in names
    elif "," not in select and len(select) < 250 and Path(select).is_file():
        names = {l.split()[0] for l in open(select) if l.strip() and not l.startswith("#")}
        keep = lambda r: r["name"] in names
    elif set(select) <= set("ABC"):
        keep = lambda r: r["tier"] in select
    else:
        names = set(select.split(","))
        unknown = names - {r["name"] for r in rows}
        if unknown:
            raise SystemExit(f"unknown parameters: {', '.join(sorted(unknown))}")
        keep = lambda r: r["name"] in names
    out = {}
    for r in rows:
        if not keep(r):
            continue
        if (r["variants"] == "mixo" and not mixo) or (r["variants"] == "nomixo" and mixo):
            continue
        if r["requires"] and r["requires"] not in requires:
            if not quiet:
                print(f"note: {r['name']} skipped (needs the {r['requires']} target)")
            continue
        p = Par(r)
        if not p.attach_yaml(fabm_yaml):
            if not quiet:
                print(f"note: {p.name} skipped (not in {Path(fabm_yaml).name})")
            continue
        out[p.name] = p
    seen = {}
    for p in out.values():      # e.g. Z4_CRi_dg together with Z4_CRi_p2: the later one would silently win
        for path in p.paths:
            if path in seen:
                raise SystemExit(f"{p.name} and {seen[path]} both set {path}; select only one of them")
            seen[path] = p.name
    return out
