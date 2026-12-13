"""setups/L4/obs_p41_nokarenia.dat: P41 phototrophic dinoflagellates without Karenia mikimotoi and Karlodinium
veneficum (now the CM group M1): obs_p41.dat minus obs_m1.dat, matched by sampling day (same microscopy samples; the
two files carry different sampling times). Negative differences (0.8 % of samples, rounding between the two sources)
are set to 0. For variants with M1 (parsac/targets.py swaps the P41 target when the variant has an M1 instance).
Usage: python tools/make_obs_p41_nokarenia.py"""
from pathlib import Path
import pandas as pd

L4 = Path(__file__).resolve().parents[1] / 'setups/L4'


def rd(f):
    r = [l.split() for l in open(L4 / f) if l.strip() and not l.startswith('#')]
    return pd.Series([float(a[2]) for a in r], index=pd.to_datetime([a[0] + ' ' + a[1] for a in r]))


p, m = rd('obs_p41.dat'), rd('obs_m1.dat')
md = m.groupby(m.index.normalize()).sum()
k = md.reindex(p.index.normalize()).values
miss = int(pd.isna(k).sum())
out = (p - pd.Series(k, index=p.index).fillna(0.)).clip(lower=0.)
with open(L4 / 'obs_p41_nokarenia.dat', 'w') as f:
    f.write('# phototrophic dinoflagellates (microscopy) without Karenia mikimotoi and Karlodinium veneficum (group M1), '
            '10 m, mg C m-3\n')
    for t, v in out.items():
        f.write(f'{t:%Y-%m-%d %H:%M:%S}\t{v:.5g}\n')
print(f'{len(out)} samples ({miss} without a Karenia value: unchanged); M1 share of P41 carbon '
      f'{(p.sum() - out.sum()) / p.sum():.2f}')
