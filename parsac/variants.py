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
        r = restart_for(st, variant)
        if r.is_file():
            shutil.copy2(r, d / "restart_init.ncr")
        if not quiet:
            print(f"{d.relative_to(ROOT)}: fabm_{variant}.yaml, restart {r.name if r.is_file() else 'none (cold start)'}")
        out[st] = d
    return out
