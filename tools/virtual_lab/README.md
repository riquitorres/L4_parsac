# Virtual lab (L4/E1)

0-D pyfabm experiments on one plankton group at a time, ported from `lake-erie-parsac/tools/virtual_lab`
(`lab.py`, `make0d.py`, `VIRTUAL_LAB_GUIDE.md`). The Erie-specific `zoo_lab.py` is not ported.

Changes for L4: `Lab.env` defaults to salinity 35 and density 1025 and sets only the dependencies the model has;
`paths.py` points at `setups/<station>/fabm_<variant>.yaml` and `setups/<station>/groups/<name>.yaml`.

Build pyfabm first: `rm -f code/gotm/extern/fabm/setup.cfg; bash build.sh pyfabm` (remove setup.cfg again after).

## Groups

| Group | Folder | Model | Status |
|---|---|---|---|
| Z2 heterotrophic dinoflagellates | `z2/` | ersem/drama_metazoa | fitted to literature growth-vs-prey curves; overrides in `setups/L4/groups/Z2_hdino_patch.yaml` (not yet in a variant) |
| M1 CM mixoplankton (*Karenia mikimotoi*, *Karlodinium veneficum*) | `karenia/` | drama_mixo trophic_type 1 (with `use_APase`) | lab fit and batch-culture fit done; bloom box does not reproduce the L4 blooms |

### karenia/

| Script | What it does |
|---|---|
| `klab.py` | 0-D yaml = variant pools + `setups/L4/groups/M1_karenia.yaml` + held prey (B1, P5); `growth()` = dilution culture (T, PAR, S, NO3, NH4, PO4, DOC, prey) |
| `fit_lab.py` | fits Um, alpha, Ea, EH, Tlow, ChlCm to the culture T and light constraints, then KtNO3 and KtP to the Monod curves (Ks 0.68 and 0.145 µM) -> `fit_lab.json`, `curves.csv`. `--reuse` keeps the step-1 values |
| `fit_batch.py` | closed batch cultures (`klab.batch`) against Wang et al. 2019 (PANGAEA.907178, cell counts) and Huang et al. 2021 (text values); fits a slow-strain Um and PCo -> `fit_batch.json`, `batch_runs.csv` |
| `write_yaml.py` | copies the `fit_lab.json` values into `setups/L4/groups/M1_karenia.yaml` |
| `make_obs_m1.py` | `setups/L4/obs_m1.dat` (Karenia + Karlodinium) and `obs_m1_karenia.dat` from the L4 microscopy xlsx |
| `bloom_fit.py` | M1 in the 0-D bloom box (`tools/bloom_lab/box.py`) against 12 bloom and 5 no-bloom summers 2002-2019; fits A (fast strain, loss only), S (slow strain, loss only), B (Um, alpha, Topt, loss), C (KtP, KtNO3, loss); `--dop` holds labile DOP -> `results/virtual_lab/karenia/` |
| `plot.py` | `lab_curves.png`, `batch_cultures.png`, `bloom_windows.png` |

Run time: `fit_lab.py` about 1 min; `bloom_fit.py` about 4.5 s per evaluation (A+B about 7 min).

Order: `fit_lab.py` -> `write_yaml.py` -> `fit_batch.py` -> `bloom_fit.py --fits A S` -> `plot.py`.

drama_mixo change used here: `use_APase` / `relDOP` (code/drama-mixo/src/mixoplankton.F90). P-stressed cells (P:C below
PCopt) add labile DOP (R1p) to the P substrate, weighted by relDOP x PQt; uptake is split between DIP and DOP in
proportion. Default off, so other configurations are unchanged.

L4 default for M1 (2026-12-12): slow-strain Um and PCo from `fit_batch.json`; the other physiology from `fit_lab.json`
(the lab curves in `lab_curves.png` and bloom fit A use the fast-strain Um 1.62).

### z2/

| Script | What it does |
|---|---|
| `zlab.py` | grazing chamber: variant pools + P12 (diatom prey) + P41 (dinoflagellate prey) + Z2 reduced to these two prey; prey acclimated then held; dark; Z2 diluted daily |
| `z2_literature.csv` | growth vs prey points: Menden-Deuer et al. 2005 (Protoperidinium, PANGAEA.823773) and Kim & Jeong 2004 (Gyrodinium, summary values) |
| `fit_z2.py` | fits Um, CRi_p1, CRi_p2, DthCCu -> `fit_z2.json`, `z2_curves.csv` |
| `l4_monthly.csv`, `l4_monthly_growth.csv` | L4 monthly median prey (diatoms, phototrophic dinos), Z2 obs, 10 m T; chamber growth with v4 and fitted Z2 |
| `plot_z2.py` | `results/virtual_lab/z2/z2_lab.png` |

`make0d.py` now also drops `vel_crit` when it switches deposition off (pyfabm rejected it otherwise).
