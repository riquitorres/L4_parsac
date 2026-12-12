"""Build a 0-D FABM configuration with selected DRAMA instances from the GOTM base yaml (for pyfabm 'virtual lab' experiments).
Keeps the pelagic pools the phytoplankton couple to, removes benthic deposition, switches off air-sea CO2 exchange."""
import yaml, sys, copy
def make0d(base, keep, out=None, extra_pools=()):
    y = yaml.safe_load(open(base))['instances']
    pools = ['N1', 'N3', 'N4', 'N5', 'R1', 'R2', 'R4', 'R6', 'O2', 'O3', 'Allelo1'] + list(extra_pools)
    inst = {}
    for k in pools + keep:
        if k not in y: continue
        d = copy.deepcopy(y[k]); p = d.setdefault('parameters', {}) or {}
        d['parameters'] = p
        if 'ndeposition' in p or any(c.startswith('deposition_target') for c in (d.get('coupling') or {})):
            p['ndeposition'] = 0
            for q in [q for q in p if q.startswith('qx') or q == 'vel_crit']: del p[q]
        for c in list((d.get('coupling') or {}).keys()):
            if c.startswith('deposition_target'): del d['coupling'][c]
        if k == 'O3': p['iswASFLUX'] = 0
        if k == 'O2' and 'iswO2' in p: pass
        inst[k] = d
    cfg = {'check_conservation': False, 'instances': inst}
    for d in inst.values():
        for key in ('parameters','coupling','initialization'):
            if key in d and not d[key]: del d[key]
    if out: yaml.safe_dump(cfg, open(out, 'w'), sort_keys=False, default_flow_style=False)
    return cfg
if __name__ == '__main__':
    make0d(sys.argv[1], sys.argv[3:], sys.argv[2])
