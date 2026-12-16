"""Biomass-weighted sizes of the L4 plankton in each model group, from the L4 conversion tables, for the trait file
of tools/cri_prior.py (setups/L4/groups/cri_traits.yaml).

Protists (microscopy, 10 m): data/L4_proteus/'L4 Phyto- and microzooplankton taxa metadata 2012.xlsx' gives cell volume
and C per cell (Menden-Deuer & Lessard 2000) per taxon; data/L4_Phytoplankton_BIOMASS_1992-2021_DRAFT.xlsx the biomass
time series per taxon. ESD = (6 V / pi)^(1/3). Groups from the trophic-mode tables of the 2025 obs
(data/diatoms_feeding.csv, dinoflagellate_trophic_modes.csv, ciliate_trophic_modes.csv,
marine_flagellates_trophic_modes.csv):
  P11 cold-water diatoms; P12 warm and cosmopolitan diatoms; P41 phototrophic + mixotrophic dinoflagellates except
  Karenia; M1 Karenia mikimotoi; Z2 heterotrophic dinoflagellates; Z3 heterotrophic ciliates; NANO autotrophic and
  mixotrophic flagellates, coccolithophores and Phaeocystis (no model group yet)
Mesozooplankton Z4 (WP2 0-50 m): L4_zooplankton_time_series_biomass_1988-2020_v24112021_{biomass,abundance}.csv give
biomass, abundance and C per individual (Atkinson's L4 length-mass conversions, L4_length_mass_convs15_12_2021.xlsx);
copepods = trait codes 35 + 36 (large, small copepods) and copepod nauplii. Prosome length from C with the Uye (1991)
fit of the conversion workbook, log10 C(ug) = 3.13 log10 PL(um) - 8.47, and ESD = 0.5 PL (prolate body,
width/length 0.35).

Output: for each group the 5, 25, 50, 75, 95 % quantiles of ESD (um) and C per organism (pg) over the group's carbon,
2011-2018 mean biomass per taxon as weights.
Usage: python tools/l4_group_sizes.py [--data ~/OneDrive/Projects/2024-ARF/data] [--years 2011 2018] [--csv out.csv]
"""
import argparse, re
from pathlib import Path
import numpy as np, pandas as pd


def wq(x, w, qs=(0.05, 0.25, 0.5, 0.75, 0.95)):
    o = np.argsort(x); x, w = np.asarray(x)[o], np.asarray(w)[o]; c = np.cumsum(w) / w.sum()
    return [float(np.interp(q, c, x)) for q in qs]


def protists(D, y0, y1):
    meta = pd.read_excel(D / "L4_proteus/L4 Phyto- and microzooplankton taxa metadata 2012.xlsx", header=1)
    meta = meta.rename(columns={meta.columns[0]: "taxon", meta.columns[10]: "vol", meta.columns[11]: "cpc"})
    meta = meta[["taxon", "vol", "cpc"]].dropna()
    meta["vol"] = pd.to_numeric(meta.vol, errors="coerce"); meta["cpc"] = pd.to_numeric(meta.cpc, errors="coerce")
    meta = meta.dropna().drop_duplicates("taxon").set_index("taxon")
    bio = pd.read_excel(D / "L4_Phytoplankton_BIOMASS_1992-2021_DRAFT.xlsx")
    bio["DATE"] = pd.to_datetime(bio["DATE"], errors="coerce"); bio = bio[(bio.DATE.dt.year >= y0) & (bio.DATE.dt.year <= y1)]
    cols = list(bio.columns); caps = [i for i, c in enumerate(cols) if isinstance(c, str) and c.isupper()]
    section = {}
    for a, b in zip(caps, caps[1:] + [len(cols)]):
        for c in cols[a + 1:b]:
            section[c] = cols[a]
    mean = bio[[c for c in section]].apply(pd.to_numeric, errors="coerce").mean()
    diat = pd.read_csv(D / "diatoms_feeding.csv").set_index("Species")
    dino = pd.read_csv(D / "dinoflagellate_trophic_modes.csv").set_index("Species")["Trophic Mode"]
    cil = pd.read_csv(D / "ciliate_trophic_modes.csv").set_index("Species")["Trophic Mode"]
    fla = pd.read_csv(D / "marine_flagellates_trophic_modes.csv").set_index("Species")["Trophic Mode"]
    rows = []
    for t, b in mean.items():
        if not (b > 0) or t not in meta.index:
            continue
        s = section[t]; g = None
        if s == "DIATOMS":
            g = "P11" if t in diat.index and diat.loc[t, "Temperature Preference"] == "Cold" else "P12"
        elif s == "DINOFLAGELLATES":
            m = dino.get(t, "Phototrophic")
            g = "M1" if t.startswith("Karenia") else ("Z2" if m == "Heterotrophic" else "P41")
        elif s == "CILIATES":
            g = "Z3" if cil.get(t, "Heterotrophic") == "Heterotrophic" else "CIL_mixo"
        elif s == "FLAGELLATES":
            g = "Z1_micro" if fla.get(t, "Autotroph") == "Heterotroph" else "NANO"
        elif s in ("COCCOLITHOPHORID", "PHAEOCYSTIS"):
            g = "NANO"
        if g:
            v, c = meta.loc[t, "vol"], meta.loc[t, "cpc"]
            rows.append(dict(group=g, taxon=t, biomass=b, esd=(6 * v / np.pi) ** (1 / 3), cpc=c))
    return pd.DataFrame(rows)


def mesozoo(D, y0, y1):
    f = lambda k: pd.read_csv(D / f"L4_zooplankton_time_series_biomass_1988-2020_v24112021_{k}.csv", header=None,
                              encoding="latin1", low_memory=False)
    B, A = f("biomass"), f("abundance")
    names = B.iloc[0, 6:].tolist(); ugc = pd.to_numeric(B.iloc[3, 6:], errors="coerce").values
    codes = B.iloc[10:19, 6:].astype(str)
    cop = [i for i, n in enumerate(names) if isinstance(n, str) and (
        any(codes.iloc[:, i].str.strip().isin(["35", "36"])) or re.search("nauplii", n, re.I) and "Cop" in n)]

    def series(T):
        d = T.iloc[26:, :]; dt = pd.to_datetime(d.iloc[:, 3], format="%d/%m/%Y", errors="coerce")
        v = d.iloc[:, 6:].apply(pd.to_numeric, errors="coerce"); v.index = dt
        return v[(v.index.year >= y0) & (v.index.year <= y1)]
    bm = series(B).mean().values
    rows = []
    for i in cop:
        if not (bm[i] > 0) or not (ugc[i] > 0):
            continue
        pl = 10 ** ((np.log10(ugc[i]) + 8.47) / 3.13)
        rows.append(dict(group="Z4", taxon=names[i].strip(), biomass=bm[i], esd=0.5 * pl, cpc=ugc[i] * 1e6))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--data", default=str(Path.home() / "OneDrive/Projects/2024-ARF/data"))
    a.add_argument("--years", nargs=2, type=int, default=[2011, 2018]); a.add_argument("--csv")
    o = a.parse_args(); D = Path(o.data)
    T = pd.concat([protists(D, *o.years), mesozoo(D, *o.years)])
    out = []
    for g, d in T.groupby("group"):
        e = wq(d.esd, d.biomass); c = wq(d.cpc, d.biomass)
        top = d.nlargest(3, "biomass"); share = top.biomass / d.biomass.sum()
        out.append(dict(group=g, n_taxa=len(d), **{f"ESD_{q}": v for q, v in zip((5, 25, 50, 75, 95), e)},
                        **{f"C_{q}": v for q, v in zip((5, 50, 95), [c[0], c[2], c[4]])},
                        top=", ".join(f"{t} {s:.0%}" for t, s in zip(top.taxon, share))))
    R = pd.DataFrame(out); pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
    print(R.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    if o.csv:
        T.to_csv(o.csv, index=False)
