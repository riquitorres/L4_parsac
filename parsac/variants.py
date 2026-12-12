"""Model variants and run folders.

A variant is the name of a fabm yaml in setups/<ST>/: fabm_<variant>.yaml, e.g.
  v1           the 2025 L4 yaml (2024-ARF/parsac/L4_v4) ported to the current code (tools/make_l4_yaml.py)

prepare() makes work/<variant>/<ST>/ = everything in setups/<ST>/ except the fabm_*.yaml and restart_*.ncr files,
plus fabm.yaml (= fabm_<variant>.yaml) and restart_init.ncr. The restart is setups/<ST>/restart_<variant>.ncr if it
exists (made by spinup.py with the current executable), otherwise setups/<ST>/restart_init.ncr if that exists,
otherwise none (cold start from the fabm.yaml initial values: spinup.py --cold). parsac does not copy *.nc files,
hence the .ncr extension.
"""
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SETUPS = ROOT / "setups"
WORK = ROOT / "work"
STATIONS = ["L4"]          # E1 to follow (same parameter set)


def variants():
    return sorted({p.stem[len("fabm_"):] for p in (SETUPS / STATIONS[0]).glob("fabm_*.yaml")})


def restart_for(st, variant):
    r = SETUPS / st / f"restart_{variant}.ncr"
    return r if r.is_file() else SETUPS / st / "restart_init.ncr"


EXTRA_OUTPUT = {"M1": ["M1_c", "M1_metc", "M1_psapp", "M1_Chl"]}   # groups not in every variant (gotm.yaml is shared)


def add_group_output(d):
    """Add the output variables of the EXTRA_OUTPUT groups present in d/fabm.yaml to the parsac_column output of
    d/gotm.yaml (after its last 'source:' line)."""
    import yaml
    inst = yaml.safe_load(open(d / "fabm.yaml"))["instances"]
    extra = [v for g, vs in EXTRA_OUTPUT.items() if g in inst for v in vs]
    if not extra:
        return
    lines = (d / "gotm.yaml").read_text().splitlines()
    last = max(i for i, l in enumerate(lines) if l.strip().startswith("- source:"))
    ind = lines[last][:len(lines[last]) - len(lines[last].lstrip())]
    lines[last + 1:last + 1] = [f"{ind}- source: {v}" for v in extra if f"source: {v}" not in "\n".join(lines)]
    (d / "gotm.yaml").write_text("\n".join(lines) + "\n")


def prepare(variant, stations=STATIONS, work=WORK, quiet=False):
    """Create work/<variant>/<ST>/ run folders; returns {station: folder}."""
    if variant not in variants():
        raise SystemExit(f"unknown variant {variant}; available: {', '.join(variants())}")
    out = {}
    for st in stations:
        src, d = SETUPS / st, Path(work).resolve() / variant / st
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
        for f in src.iterdir():
            if f.is_file() and not f.name.startswith(("fabm_", "restart_")):
                shutil.copy2(f, d / f.name)
        shutil.copy2(src / f"fabm_{variant}.yaml", d / "fabm.yaml")
        add_group_output(d)
        r = restart_for(st, variant)
        if r.is_file():
            shutil.copy2(r, d / "restart_init.ncr")
        if not quiet:
            print(f"{d.relative_to(ROOT)}: fabm_{variant}.yaml, restart {r.name if r.is_file() else 'none (cold start)'}")
        out[st] = d
    return out
