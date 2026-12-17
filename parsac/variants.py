"""Model variants and run folders.

A variant is the name of a fabm yaml in setups/<ST>/: fabm_<variant>.yaml, e.g.
  v1           the 2025 L4 yaml (2024-ARF/parsac/L4_v4) ported to the current code (tools/make_l4_yaml.py)

prepare() makes work/<variant>/<ST>/ = everything in setups/<ST>/ except the fabm_*.yaml and restart_*.ncr files,
plus fabm.yaml (= fabm_<variant>.yaml) and restart_init.ncr. One parameter set: a station without its own
fabm_<variant>.yaml (E1) uses setups/L4/fabm_<variant>.yaml. The restart is setups/<ST>/restart_<variant>.ncr if it
exists (made by spinup.py with the current executable), otherwise setups/<ST>/restart_init.ncr if that exists,
otherwise none (cold start from the fabm.yaml initial values: spinup.py --cold). parsac does not copy *.nc files,
hence the .ncr extension.
"""
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SETUPS = ROOT / "setups"
WORK = ROOT / "work"
STATIONS = ["L4"]          # default for calibrate/screen/spinup; E1: --stations L4,E1 (same parameter set)
ALL_STATIONS = ["L4", "E1"]


def variants():
    return sorted({p.stem[len("fabm_"):] for p in (SETUPS / STATIONS[0]).glob("fabm_*.yaml")})


def restart_for(st, variant):
    r = SETUPS / st / f"restart_{variant}.ncr"
    return r if r.is_file() else SETUPS / st / "restart_init.ncr"


EXTRA_OUTPUT = {"M1": ["M1_c", "M1_metc", "M1_psapp", "M1_Chl"],    # groups not in every variant (gotm.yaml is shared)
                "P2": ["P2_protCTot", "P2_Chl"]}                    # nano-phytoplankton (v8)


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


def trim_forcing(d, margin_days=40):
    """Cut the time-series input files that d/gotm.yaml reads (meteo, light, profiles, relaxation, ...) to the run
    period (start - margin_days to stop + 2 days, plus the nearest record outside each end). The L4 files cover 2002-2020
    (72 MB per run folder); every parsac worker copies the folder and GOTM reads the files line by line through the
    run, which on /scyllapfs with 60+ runs per node left the runs waiting on the file system (job 16476: 7 % CPU,
    most GOTM processes in state D). Files without date lines are left as they are. Returns bytes saved."""
    import re, datetime as dt
    import yaml
    g = yaml.safe_load(open(d / "gotm.yaml"))
    t0 = g["time"]["start"] - dt.timedelta(days=margin_days); t1 = g["time"]["stop"] + dt.timedelta(days=2)
    files = set(re.findall(r"^\s*file:\s*(\S+)\s*$", (d / "gotm.yaml").read_text(), re.M))
    date = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)")
    saved = 0
    for name in files:
        f = d / name
        if not f.is_file():
            continue
        lines = f.read_text().splitlines(keepends=True)
        blocks, head = [], []                 # (time, lines) per record; profile records span several lines
        for l in lines:
            m = date.match(l)
            if m:
                blocks.append([dt.datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S"), [l]])
            elif blocks:
                blocks[-1][1].append(l)
            else:
                head.append(l)
        if not blocks:
            continue
        # keep one record on each side of the window: GOTM interpolates between records, and sparse files
        # (relaxation data, weekly profiles) must reach past the end of the run (job 16478: GOTM stopped in mid-December
        # 2018 when relax_*.dat ended on 2018-12-15)
        before = [i for i, b in enumerate(blocks) if b[0] < t0]
        after = [i for i, b in enumerate(blocks) if b[0] > t1]
        first = before[-1] if before else 0
        last = after[0] if after else len(blocks) - 1
        keep = blocks[first:last + 1]
        new = "".join(head) + "".join("".join(b[1]) for b in keep)
        old = f.stat().st_size
        f.chmod(0o644); f.write_text(new)
        saved += old - len(new.encode())
    return saved


def prepare(variant, stations=STATIONS, work=WORK, quiet=False, trim=True):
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
        fy = src / f"fabm_{variant}.yaml"
        shutil.copy2(fy if fy.is_file() else SETUPS / STATIONS[0] / fy.name, d / "fabm.yaml")
        add_group_output(d)
        saved = trim_forcing(d) if trim else 0
        r = restart_for(st, variant)
        if r.is_file():
            shutil.copy2(r, d / "restart_init.ncr")
        if not quiet:
            print(f"{d.relative_to(ROOT)}: fabm_{variant}.yaml, restart {r.name if r.is_file() else 'none (cold start)'}"
                  + (f"; input files trimmed to the run period (-{saved / 1e6:.0f} MB)" if saved else ""))
        out[st] = d
    return out
