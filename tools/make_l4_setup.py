"""Make setups/L4/ (forcing + gotm.yaml) from the 2025 L4 PARSAC setup (2024-ARF/parsac/L4_v4).

  - forcing files copied unchanged (meteo, light, precip, bottom pressure, elevation 2002-2020 hourly; T and S
    profiles 2002-2020)
  - gotm.yaml: GOTM schema 6 -> 7 (code/gotm/scripts/python/update_setup.py), then
      run period 2011-01-01 to 2019-01-01 (obs used for calibration: 2011-2018)
      restart: load false (gotm_spinup.sh switches it on for restarted cycles)
      output: one daily-mean file parsac_column.nc with the variables used by targets.py / spinup.py
  - relaxation (fabm input in gotm.yaml), as in Lake Erie: a closed column loses nitrate and alkalinity (v1 cold
    spin-up without relaxation, 15 cycles of 2011: TA 2286 -> 1963 at -22 per cycle, nitrate annual mean
    5.3 -> 0.3 mmol m-3, only P12 left). N1/p, N3/n, N4/n, N5/s relaxed (tau 90 d) to the monthly median
    climatology of the column-mean L4 samples 2000-2024 (relax_*.dat, uniform profiles at mid-month 2001-2021); O3/TA to a
    constant 2330 (median L4 TA 2008-2014, umol/kg as in the model). The nutrient targets are then partly
    circular (low class weight, as in Lake Erie).
  - fabm.yaml: not here (variants: tools/make_l4_yaml.py -> setups/L4/fabm_v1.yaml)

Usage:  python tools/make_l4_setup.py [--src ~/OneDrive/Projects/2024-ARF/parsac/L4_v4]
"""
import argparse, datetime, shutil, subprocess, sys, tempfile
from pathlib import Path
import yaml

# YAML 1.1 booleans: keep GOTM's off/on/yes/no as strings (only true/false are booleans)
import re
class Loader(yaml.SafeLoader):
    pass
Loader.yaml_implicit_resolvers = {k: [r for r in v if r[0] != "tag:yaml.org,2002:bool"]
                                  for k, v in yaml.SafeLoader.yaml_implicit_resolvers.items()}
Loader.add_implicit_resolver("tag:yaml.org,2002:bool", re.compile(r"^(?:true|True|TRUE|false|False|FALSE)$"),
                             list("tTfF"))

class Dumper(yaml.SafeDumper):       # GOTM's parser reads no quotes: write off/on unquoted, None as empty value
    pass
Dumper.yaml_implicit_resolvers = Loader.yaml_implicit_resolvers
Dumper.add_representer(type(None), lambda d, _: d.represent_scalar("tag:yaml.org,2002:null", ""))

ROOT = Path(__file__).resolve().parents[1]
SRC = Path.home() / "OneDrive/Projects/2024-ARF/parsac/L4_v4"
FORCING = ["L4_meteo_2002-2020_1hours.dat", "L4_light_2002-2020_1hours.dat", "L4_precip_2002-2020_1hours.dat",
           "L4_press_2002-2020_bottom.dat", "L4_z_2002-2020.dat", "temp_prof_2002_2020", "sal_prof_2002_2020"]
RELAX = {"N1/p": ("PHOSPHATE.dat", "relax_N1p.dat"), "N3/n": ("NITRATE_NIT.dat", "relax_N3n.dat"),
         "N4/n": ("AMMONIA.dat", "relax_N4n.dat"), "N5/s": ("SILICATE.dat", "relax_N5s.dat")}
TAU = 90 * 86400.
TA = 2330.
PCO2_AIR = 400.
START, STOP = datetime.datetime(2011, 1, 1), datetime.datetime(2019, 1, 1)

# daily means in parsac_column.nc: targets (parsac/targets.py), spin-up drift (parsac/spinup.py), diagnostics
PHY = ["P11", "P12", "P41", "P5"]
ZOO = ["Z1", "Z2", "Z3", "Z4"]
OUT_VARS = (["h", "temp", "salt", "total_chlorophyll", "N1_p", "N3_n", "N4_n", "N5_s", "O2_o",
             "O3_c", "O3_TA", "O3_pH", "O3_pCO2", "B1_c", "R1_c", "R2_c", "R3_c", "R4_c", "R6_c", "R8_c", "light_parEIR"]
            + [f"{p}_{v}" for p in PHY for v in ("c", "Chl", "protCTot")]
            + [f"{z}_{v}" for z in ZOO for v in ("c", "ZooCtot")])


def gotm_v7(src_yaml, dst_yaml):
    """GOTM's own schema update (needs ruamel.yaml)."""
    upd = ROOT / "code/gotm/scripts/python/update_setup.py"
    subprocess.run([sys.executable, str(upd), str(src_yaml), "--out", str(dst_yaml)], check=True,
                   stdout=subprocess.DEVNULL)


def write_relax(obs, out, years=range(2001, 2022)):
    """Monthly median of the column-mean profiles in a 2025 obs file (date time depth value sd) at mid-month, as GOTM
    profile records (uniform over the column: 2 levels, 0 and -500 m; same layout as the Lake Erie relax files)."""
    import pandas as pd
    d = pd.read_csv(obs, sep=r"\s+", comment="#", header=None, names=["d", "t", "z", "v", "sd"])
    prof = d.groupby(pd.to_datetime(d.d)).v.mean()
    clim = prof.groupby(prof.index.month).median()
    with open(out, "w") as f:
        for y in years:
            for m in range(1, 13):
                f.write(f"{y:04d}-{m:02d}-15 00:00:00 2 2\n0.0 {clim[m]:.4f}\n-500.0 {clim[m]:.4f}\n")
    return clim


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=str(SRC))
    a = ap.parse_args()
    src, dst = Path(a.src).expanduser(), ROOT / "setups/L4"
    dst.mkdir(parents=True, exist_ok=True)
    for f in FORCING:
        shutil.copy2(src / f, dst / f)
    with tempfile.TemporaryDirectory() as tmp:
        g7 = Path(tmp) / "gotm.yaml"
        gotm_v7(src / "gotm.yaml", g7)
        g = yaml.load(open(g7), Loader=Loader)
    g["title"] = "GOTM-ERSEM-DRAMA at L4"
    inp = g["fabm"].setdefault("input", {})
    for var, (obs, rf) in RELAX.items():
        clim = write_relax(src / obs, dst / rf)
        inp[var] = {"method": "file", "file": rf, "column": 1, "relax_tau": TAU}
        print(f"{var}: relax to {rf} (monthly {clim.min():.2f}-{clim.max():.2f}), tau {TAU/86400:g} d")
    inp["O3/TA"] = {"method": "constant", "constant_value": TA, "relax_tau": TAU}
    # atmospheric CO2: not set in the 2025 setup (DIC then fell ~7.5 mmol m-3 per spin-up cycle, 2085 -> 1924);
    # 400 ppm ~ the 2011-2018 mean (Lake Erie: 385)
    inp["mole_fraction_of_carbon_dioxide_in_air"] = {"method": "constant", "constant_value": PCO2_AIR}
    g["time"]["start"], g["time"]["stop"] = START, STOP
    g["restart"] = {"load": False}
    g["fabm"]["yaml_file"] = "fabm.yaml"
    g["output"] = {"parsac_column": {"format": "netcdf", "time_unit": "day", "time_step": 1, "time_method": "mean",
                                     "variables": [{"source": v} for v in OUT_VARS]}}
    with open(dst / "gotm.yaml", "w") as f:
        f.write(f"# made by tools/make_l4_setup.py from {src}/gotm.yaml (schema 6 -> 7)\n")
        yaml.dump(g, f, Dumper=Dumper, sort_keys=False, default_flow_style=False)
    print(f"wrote {dst}/gotm.yaml and {len(FORCING)} forcing files; period {START} - {STOP}")
