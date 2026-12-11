"""Make the L4 base variant setups/L4/fabm_v1.yaml from the 2025 L4 yaml (2024-ARF/parsac/L4_v4/fabm.yaml) for the
current ERSEM/DRAMA code (code/ersem, = Lake Erie phase IV).

The 2025 group layout is kept: P11 winter diatoms, P12 summer diatoms, P41 phototrophic dinoflagellates,
P5 cyanobacteria (Synechococcus); Z1 heterotrophic nanoflagellates, Z2 heterotrophic dinoflagellates, Z3 ciliates,
Z4 mesozooplankton (metazoa, ESD 500 um; long_name was "microzooplankton"); B1 bacteria. All parameter values are
the 2025 ones. The changes are only those the current code needs (found by running GOTM until it starts cleanly,
2026-12-11):

  - Z1-Z4: the 2025 yaml carries the encounter-model parameters (ESD_p*, OptCR_p*, a_p*, b_p*, swMot_p*, a, b,
    cESD*, psOpt, s1, s5, swAlloGraz, swMot, swZoo, ZooMot, multXSA) and some the code no longer reads (FeCm,
    RelCcells, csH, csK, rs2-4, swCcell). With swCI = 0 (as in all four groups) the capture rates come from CRi_p*
    and the code does not read the encounter set; FABM stops on unread settings, so they are dropped. No change in
    behaviour.
  - P11, P12, P41, P5: 'beta' is not read by the current DRAMA_primary_producer (the 2025 calibration had it free,
    as a fraction of alpha); dropped.
  - Allelo1 (diatom allelopath): AlloPC, AlloNC (no default in the current code) = Lake Erie values 0.001, 0.002;
    DOC/DON/DOP coupled to R1 (required now; as Lake Erie).
  - Z4 long_name -> mesozooplankton.
  - O3: air-sea CO2 exchange on (iswASFLUX 0 -> 1, Nightingale et al. 2000, as Lake Erie). With it off, DIC fell
    ~7.5 mmol m-3 per spin-up cycle (2085 -> 1924 in 15 cycles; observed L4 DIC ~2120). Atmospheric CO2 is set
    in gotm.yaml (tools/make_l4_setup.py, 400 ppm).

Usage:  python tools/make_l4_yaml.py [--src data/2025/fabm_L4_v4.yaml]   -> setups/L4/fabm_v1.yaml
"""
import argparse, re
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data/2025/fabm_L4_v4.yaml"        # copy of 2024-ARF/parsac/L4_v4/fabm.yaml (April 2025)

ZOO_UNREAD = re.compile(r"^(ESD_p\d+|OptCR_p\d+|a_p\d+|b_p\d+|swMot_p\d+|FeCm|RelCcells|ZooMot|a|b|cESDH|cESDK|cESDsH|"
                        r"csH|csK|multXSA|psOpt|rs2|rs3|rs4|s1|s5|swAlloGraz|swCcell|swMot|swZoo)$")
PHY_UNREAD = {"beta"}


def convert(y):
    log = []
    inst = y["instances"]
    for name, v in inst.items():
        model, p = v.get("model", ""), v.get("parameters") or {}
        if model == "ersem/drama_metazoa":
            if p.get("swCI", 1) != 0:
                raise SystemExit(f"{name}: swCI = {p.get('swCI')}; this script assumes capture rates from CRi_p (swCI 0)")
            gone = [k for k in p if ZOO_UNREAD.match(k)]
        elif model == "ersem/drama_primary_producer":
            gone = [k for k in p if k in PHY_UNREAD]
        else:
            gone = []
        for k in gone:
            del p[k]
        if gone:
            log.append(f"{name}: dropped {len(gone)} unread parameters ({', '.join(sorted(gone))})")
    a = inst["Allelo1"]
    a.setdefault("parameters", {}).setdefault("AlloPC", 0.001)
    a["parameters"].setdefault("AlloNC", 0.002)
    a.setdefault("coupling", {}).update({"DOC": "R1/c", "DON": "R1/n", "DOP": "R1/p"})
    log.append("Allelo1: AlloPC 0.001, AlloNC 0.002 (Lake Erie values), DOC/DON/DOP -> R1")
    inst["Z4"]["long_name"] = "mesozooplankton"
    inst["O3"]["parameters"]["iswASFLUX"] = 1
    log.append("O3: iswASFLUX 0 -> 1 (air-sea CO2 exchange)")
    return y, log


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=str(SRC))
    ap.add_argument("--out", default=str(ROOT / "setups/L4/fabm_v1.yaml"))
    a = ap.parse_args()
    y, log = convert(yaml.safe_load(open(a.src)))
    with open(a.out, "w") as f:
        f.write(f"# made by tools/make_l4_yaml.py from {Path(a.src).name} (2024-ARF/parsac/L4_v4, April 2025)\n")
        yaml.safe_dump(y, f, sort_keys=False, default_flow_style=False)
    print("\n".join(log)); print(f"wrote {a.out}")
