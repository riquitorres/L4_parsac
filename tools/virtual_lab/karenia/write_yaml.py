"""Write the fit_lab.json values (fast-strain light, T, N and P-affinity parameters) into setups/L4/groups/M1_karenia.yaml
(keeps comments). Um and PCo stay at the slow-strain values (fit_batch.json), the L4 default."""
import re, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]
p = json.load(open(Path(__file__).parent / 'fit_lab.json'))['params']
f = ROOT / 'setups/L4/groups/M1_karenia.yaml'; s = open(f).read()
# Um and PCo are not written: the L4 default is the slow-strain set from fit_batch.json (2026-12-12)
for k in ['alpha', 'Ea', 'EH', 'Tlow', 'ChlCm', 'KtNO3', 'KtNO3o', 'KtP', 'KtPo']:
    v = f"{p[k]:.3e}" if k == 'alpha' else f"{p[k]:.3g}"
    s, n = re.subn(rf"(\n    {k}: )[^ \n]+", rf"\g<1>{v}", s); assert n == 1, k
open(f, 'w').write(s); print('written', f)
