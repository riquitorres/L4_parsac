"""setups/L4/fabm_v5.yaml = fabm_v4.yaml + Z2 overrides (groups/Z2_hdino_patch.yaml) + the Karenia CM group M1
(groups/M1_karenia.yaml, slow-strain default). M1 is grazed by Z2 and Z4 with their P41 prey parameters; P41 keeps its v4 parameters (Karenia is still in the
P41 observations). restart_v5.ncr = the v4 restart + M1 (yaml initial state scaled to 0.1 mg C m-3, uniform in depth).
Usage: python tools/make_v5.py"""
import copy, shutil
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]; L4 = ROOT / 'setups/L4'
cfg = yaml.safe_load(open(L4 / 'fabm_v4.yaml'))
patch = yaml.safe_load(open(L4 / 'groups/Z2_hdino_patch.yaml'))['Z2']['parameters']
cfg['instances']['Z2']['parameters'].update(patch)
m1 = yaml.safe_load(open(L4 / 'groups/M1_karenia.yaml'))['M1']
# winter loss: C-starvation mortality acting at moderate C stress (tools/m1_sensitivity.py, scenario S2); calibrated
m1['parameters'].update(DthCCu=0.2, DthCCuH=2.0)
inst = {}
for k, v in cfg['instances'].items():
    inst[k] = v
    if k == 'P5': inst['M1'] = m1                 # after its prey
cfg['instances'] = inst
# M1 as prey of Z2 and Z4, with the parameters of their P41 (dinoflagellate) prey slot (first test showed M1
# accumulating to ~50 mg C m-3 in winter without grazers)
def add_prey(z, src_slot, target='M1'):
    p, c = inst[z]['parameters'], inst[z]['coupling']; n = int(p['nprey']) + 1
    for k in [k for k in list(p) if k.endswith(f'_p{src_slot}')]:
        p[k[:-len(str(src_slot))] + str(n)] = p[k]
    p['nprey'] = n; c[f'prey{n}'] = target
add_prey('Z2', 2); add_prey('Z4', 4)
yaml.safe_dump(cfg, open(L4 / 'fabm_v5.yaml', 'w'), sort_keys=False)
shutil.copy2(L4 / 'restart_v4.ncr', L4 / 'restart_v5.ncr')
# M1 is not in the v4 restart: add it, uniform in depth, as the yaml initial state scaled to SEED mg C m-3 total
import netCDF4, numpy as np
SEED = 0.1
d = netCDF4.Dataset(L4 / 'restart_v5.ncr', 'a'); ref = d['P41_c']
ini = m1['initialization']; scale = SEED / (ini['c'] + ini['metc'] + ini['psapp'])
units = {'c': 'mg C/m^3', 'metc': 'mg C/m^3', 'psapp': 'mg C/m^3', 'n': 'mmol N/m^3', 'p': 'mmol P/m^3', 'Chl': 'mg/m^3'}
for k, u in units.items():
    name = f'M1_{k}'
    v = d[name] if name in d.variables else d.createVariable(name, 'f8', ref.dimensions, fill_value=ref._FillValue)
    v.units = u; v.long_name = f'CM mixoplankton (Karenia mikimotoi) {k}'; v.setncattr('path', f'M1/{k}')
    v[:] = np.full(ref.shape, ini[k] * scale)
d.close()
print('written', L4 / 'fabm_v5.yaml', f'+ restart_v5.ncr (v4 restart + M1 at {SEED} mg C m-3)')
