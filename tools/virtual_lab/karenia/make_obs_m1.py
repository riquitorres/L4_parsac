"""L4 observations for the Karenia CM group (M1): microscopy carbon (mg C m-3, 10 m) of Karenia mikimotoi and
Karlodinium veneficum, from data/L4_Phytoplankton_BIOMASS_1992-2021_DRAFT.xlsx (2024-ARF/data on the user's computer).
Writes setups/L4/obs_m1.dat (sum of both) and setups/L4/obs_m1_karenia.dat (K. mikimotoi only).
Usage: python tools/virtual_lab/karenia/make_obs_m1.py <path to the xlsx>"""
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
x = pd.read_excel(sys.argv[1])
tm = x['TIME'].astype(str).where(x['TIME'].notna(), '10:00:00')          # missing times: 10:00 (the usual sampling time)
t = pd.to_datetime(x['DATE'].astype(str).str[:10] + ' ' + tm, errors='coerce')
x, t = x[t.notna()], t[t.notna()]
k = x['Karenia mikimotoi'].fillna(0.); kv = x['Karlodinium veneficum'].fillna(0.)
for name, v, what in (('obs_m1.dat', k + kv, 'Karenia mikimotoi + Karlodinium veneficum'),
                      ('obs_m1_karenia.dat', k, 'Karenia mikimotoi')):
    with open(ROOT / 'setups/L4' / name, 'w') as f:
        f.write(f'# {what} (microscopy carbon, 10 m), mg C m-3; M1 constitutive mixoplankton group\n')
        for ti, vi in sorted(zip(t, v)):
            f.write(f'{ti:%Y-%m-%d %H:%M:%S}\t{vi:.5g}\n')
print('written')
