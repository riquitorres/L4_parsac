"""setups/L4/fabm_v6.yaml = fabm_v5.yaml + the photosystem bounds PScdeg/PSfmax (Lake Erie patch, 2026-12) written
explicitly, switched off (PScdeg 0, PSfmax 1), for the DRAMA producers P11, P12, P41, P5 and the CM mixotroph M1.
With them off v6 runs exactly as v5; the keys are there so the calibration can free them (parameters_v3.csv rows
PS_cdeg and PS_fmax, prior means 1 and 0.6 as Lake Erie). Needs a bin/gotm built with the patched
DRAMA_primary_producer.F90 and mixoplankton.F90 (older builds stop on the unknown parameters).
restart_v6.ncr = restart_v5.ncr (same state variables; run make_v5.py first).
Usage: python tools/make_v6.py"""
import shutil
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / 'setups/L4'
GROUPS = ['P11', 'P12', 'P41', 'P5', 'M1']
cfg = yaml.safe_load(open(L4 / 'fabm_v5.yaml'))
for g in GROUPS:
    cfg['instances'][g]['parameters'].update(PScdeg=0.0, PSfmax=1.0)
yaml.safe_dump(cfg, open(L4 / 'fabm_v6.yaml', 'w'), sort_keys=False)
r5 = L4 / 'restart_v5.ncr'
if r5.is_file():
    shutil.copy2(r5, L4 / 'restart_v6.ncr')
    print('written', L4 / 'fabm_v6.yaml', '+ restart_v6.ncr (= restart_v5.ncr)')
else:
    print('written', L4 / 'fabm_v6.yaml', '- restart_v5.ncr missing: run tools/make_v5.py first, then this again')
