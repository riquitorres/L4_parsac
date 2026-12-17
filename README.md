# L4 / E1 GOTM-FABM (ERSEM/DRAMA) column calibration with PARSAC

The Lake Erie phase IV workflow (`LakeErie/phaseIV/claude/lake-erie-parsac`, see the project doc
`PARSAC_1D_workflow_handoff.md`) applied to the Western Channel Observatory stations. L4 first, E1 to follow
(two stations, one parameter set). Started 2026-12-11 from the 2025 L4 PARSAC set-up in `2024-ARF/parsac/L4_v4`
(April 2025), keeping its functional-group layout.

Model code = Lake Erie phase IV (`code/ersem`: `ersem_lake_erie` phase4 + uncommitted patches, see
`code/ersem/ORIGIN.md`; `code/gotm` submodule at e13cbac5 + the SSC patch). Cluster: Scylla, repository at
`/work/rict/l4-e1-parsac`.

## Layout

```
build.sh                  GOTM + FABM + ersem/drama institutes -> bin/gotm   (bash build.sh; pyfabm: bash build.sh pyfabm)
code/                     model source (ersem, drama-mixo, gotm submodule, gotm-ssc patch)
data/2025/                the 2025 inputs this set-up is built from: fabm_L4_v4.yaml, gotm_L4_v4.yaml, obs/ (extracted
                          L4 data, made by parsac_L4_obs.py, also kept here)
setups/L4/                gotm.yaml, forcing, relax_*.dat, obs_*.dat, fabm_<variant>.yaml, restart_<variant>.ncr
parsac/                   calibrate.py, screen.py, spinup.py, gotm_spinup.sh, variants.py, catalogue.py, targets.py,
                          lnl.py, de_resume.py; parameters_v1.csv; CALIBRATION_GUIDE.md, SCREENING_GUIDE.md (Lake Erie)
tools/                    make_l4_setup.py, make_l4_yaml.py, make_obs_l4.py, make_parameters_v1.py, apply_param_csv.py,
                          class_spread.py, plot_run.py, parsac_best_to_csv.py, pack_variant.sh
                          bloom_lab/ (0-D bloom fits: make_forcing.py, box.py, fit.py)
slurm/                    env_scylla.sh, build.sbatch, spinup.sbatch, screen.sbatch, calibrate_mpi.sbatch
```

## Rebuild everything (repository root)

```bash
bash init_repo.sh                          # once after copying: git + GOTM submodule (e13cbac5)
conda env create -f environment.yml        # then mpi4py against Scylla's MPI, see environment.yml
bash build.sh                              # bin/gotm
python tools/make_l4_setup.py              # setups/L4: forcing, gotm.yaml (schema 7), relaxation files
python tools/make_l4_yaml.py               # setups/L4/fabm_v1.yaml (2025 yaml for the current code)
python tools/make_obs_l4.py                # setups/L4/obs_*.dat (nutrients, chl, microscopy, zooplankton)
python tools/make_obs_afc.py               # flow cytometry from data/raw/L4_AFC -> obs_p5, obs_z1, obs_b1
python tools/make_parameters_v2.py         # parsac/parameters_v2.csv (65 screen candidates, base v4)
python parsac/spinup.py --variant v1 --cold --cycles 15 --save     # setups/L4/restart_v1.ncr (cycles of 2011)
python parsac/calibrate.py --variant v1 --test                     # one 8-year evaluation at the prior means
sbatch --export=ALL,VARIANT=v1 slurm/screen.sbatch                 # Morris screen -> results/screen_v1/selected.txt
python tools/class_spread.py results/screen_v1                     # -> CLASS_SPREAD in parsac/targets.py
sbatch --export=ALL,VARIANT=v1,PARAMS=results/screen_v1/selected.txt slurm/calibrate_mpi.sbatch
```
`make_l4_setup.py` reads the 2025 forcing from `~/OneDrive/Projects/2024-ARF/parsac/L4_v4` (`--src` to change);
the shell scripts need their execute bit (`chmod +x parsac/*.sh tools/*.sh build.sh` after copying).

## What changed from the 2025 set-up, and why (2026-12-11)

**Code/configuration needed by the current model** (`tools/make_l4_yaml.py`, `tools/make_l4_setup.py`):
- gotm.yaml schema 6 -> 7 (GOTM's `update_setup.py`); one output file `parsac_column.nc` (daily means).
- Z1-Z4: the 2025 yaml carries the encounter-model parameters (ESD_p*, OptCR_p*, a_p*, b_p*, swMot_p*, ...). With
  `swCI: 0` (all four) the code takes capture rates from CRi_p* and does not read them; FABM stops on unread
  settings, so they are removed. No change in behaviour.
- P11/P12/P41/P5 `beta` is not read by the current code (the 2025 calibration had it free): removed.
- Allelo1: AlloPC/AlloNC (no default now; Lake Erie values) and DOC/DON/DOP coupling to R1.
- Z4 is metazoan mesozooplankton (ESD 500 um); long_name was "microzooplankton".

**Closed-column drift** (handoff lesson 1), found in the spin-up (15 cycles of 2011, cold start):
| | no relaxation | + nutrient & TA relaxation | + air-sea CO2 (v1) |
|---|---|---|---|
| TA, column mean (cycle 1 -> 15) | 2286 -> 1963, -22 per cycle | 2325 -> 2321 | 2325 -> 2321 |
| DIC | 2080 -> 1968 | 2085 -> 1924, -7.5 per cycle | 2108 -> 2130 (obs ~2120) |
| NO3, annual mean | 5.3 -> 0.3 | 3.3 -> 3.3 | 3.3 -> 3.2 |
| largest change, last cycle | 30 % | 2 % | 1 % (Z2, near zero) |

- N1/p, N3/n, N4/n, N5/s relaxed (tau 90 d) to the monthly median of the column-mean L4 samples 2000-2024;
  O3/TA to 2330 (median L4 TA). The nutrient targets are partly circular: low class weight.
- `iswASFLUX: 0` in the 2025 yaml switched air-sea CO2 exchange off; now 1 (Nightingale 2000), atmospheric CO2
  400 ppm.

**Targets** (`tools/make_obs_l4.py`, `parsac/targets.py`):
- All at 10 m (the L4 sampling depth), read at the model layer whose centre is nearest 10 m (layer 28 of 50).
  The 2025 targets used layer `[:,-10]`, centred at ~2.1 m with this grid.
- Flow cytometry rebuilt from the raw files (see below): the 2025 bacteria file was LNA + HNAN instead of LNA + HNA
  (~3x too low), HNAN was converted at 0.5 um ESD and rounded to 0.01 mg C m-3.
- Z2 (heterotrophic dinoflagellates) was compared with heterotrophic *flagellates*; now dino_heterotroph.
- Mesozooplankton (mid-size metazoa, WP2 0-50 m) against the column mean of Z4.
- Diatoms: total diatoms against P11 + P12 (`obs_diat.dat`). The 2025 winter/summer split puts 85 % of diatom
  carbon, spring blooms included, in diat_summer_phototroph and 6 % in diat_winter_phototroph (optional group
  `diatsplit`).
- Microscopy groups otherwise as in 2025: P41 dino_phototroph;
  P5 Synechococcus (flow cytometry); Z3 heterotrophic ciliates. Not represented by any model group:
  phototrophic flagellates (largest microscopy group), pico/nano-eukaryotes, coccolithophores, cryptophytes,
  Phaeocystis, mixotrophic ciliates.
- parsac estimates the sd per target (the 2025 files had a fixed 0.1).

## State of v1 (prior means, after spin-up)

`calibrate.py --variant v1 --test`: 14 targets, all finite; weighted total -2325. The carbonate system and nutrients
are stable, but the plankton community is not L4's: P11, P41, P5 and Z1-Z3 sit at their background values
(< 0.01 mg C m-3), P12 summer diatoms (median ~29 vs obs ~2.8 mg C m-3 at 10 m) and Z4 (~26 vs 2.3) dominate.
Figure: `results/figures/v1_prior_L4.png` (`python tools/plot_run.py work/v1/L4`); drift table:
`results/spinup_v1/drift_L4.csv`. This comes from the 2025 parameter set on the current code (it does not depend on the relaxation). A screen run on
this state can only see what moves these groups off their floors; look at the community first (virtual lab /
hand-tuning of growth and grazing), then screen.

## The 2025 calibration best set (`v1_2025best`)

`tools/parsac_best_to_csv.py optimize_gotm_L4_v4.results.db params/L4_v4_2025best.csv --top 200` (run locally: the
database is 1.2 GB; 884,375 runs, 818 generations, best lnl -72746 on the 2025 targets) ->
`tools/apply_param_csv.py v1 params/L4_v4_2025best.csv 2025best`. 85 values applied; 23 not (P* beta and Z* OptCR_p*,
not read with swCI 0, so 36 of the 2025 free dimensions had no effect). Total lnl -1162 vs -1335 for v1 (old diatom
targets): Z4, chl and Si much better, P11 blooms each spring; P41, Z1, Z2 still at background, P12 ~10x too high.
Figure `results/figures/v1_2025best_L4.png`.

## 0-D bloom lab (`tools/bloom_lab/`, 2026-12-11)

Per-group growth tests on the L4 blooms identified in 2025 (`data/2025/may_peaks.json`, `summer_peaks.json`), with
pyfabm built from this repository (`bash build.sh pyfabm`):
- `make_forcing.py --variant V`: one 1-D run 2002-01-08 to 2019-12-31 -> hourly 10 m T/S, PAR at 10 m and averaged
  over the mixed layer (0.2 C criterion), mixed-layer depth (`results/bloom_lab/forcing_V.csv`; MLD ~50 m Jan-Mar).
- `box.py`: 0-D box = nutrients, O2, carbonate, DOM/POM and one DRAMA group with the variant's parameters; PAR
  (mixed-layer mean) fed directly; nutrients relaxed (1 d) to the observed 10 m values; one extra linear loss (d-1)
  for the grazing, mixing and sinking the box lacks.
- `fit.py --group G`: least squares (log10 C) of Um, alpha, Topt and the loss over all windows of the group
  (P11: 10 spring diatom blooms, P12: 5 summer diatom blooms, P41: 9 phototrophic dinoflagellate blooms,
  2002-2019; P11 and P12 against total diatoms, P41 against dino_phototroph). Output `results/bloom_lab/fit_G_*.{json,png}`.

Results (cost = sum of squared log10 residuals; variant values with only the loss refitted):
| group | windows/obs | v1_2025best values | free fit | note |
|---|---|---|---|---|
| P11 | 10 / 76 | 17.0 (loss 0.73 d-1) | 13.2 | 2025 values reproduce the spring blooms; Um-loss r 0.81, alpha-loss 0.92 |
| P12 | 5 / 30 | 7.2 (loss 0.33) | 2.9 | Topt-loss r -0.95: not separated |
| P41 | 9 / 64 | 63.3 (cannot grow) | 33-35 | 2025 alpha 8.6e-8 rejected; any alpha ~1e-6-1e-4 grows; fits at bounds, several optima |

The blooms constrain net growth well and the individual parameters poorly. Use the fits as prior ranges, not values.

1-D tests of what the 0-D results suggest (2011-2018, current targets; total lnl):
- `v1_2025best` -1008. Diatoms (P11 + P12) 30.7 mg C m-3 median at 10 m (obs 3.6), P41 0.06 (obs 0.4).
- `v2` = + P41 Um/alpha/Topt back to the 2025 prior (`params/v2_P41prior.csv`): -1451. P41 takes over (median 66).
- `v3` = v2 + 2025-prior capture rates of P41 by Z2 and Z4 (`params/v3_P41grazing.csv`): -1009. P41 back to 0.014.
The 2025 calibration cut P41 growth (alpha x0.006) and P41 grazing (Z4 x0.005, Z2 x0.04) at the same time; P41 is
on a knife edge between runaway and exclusion, and diatoms are ~8x too high with the 2025 grazing. The 0-D fits say
the groups' growth is consistent with the blooms given net losses of ~0.1-0.7 d-1; the 1-D problem is the loss side
(grazing), so the next calibration should free the zooplankton capture rates with the phytoplankton growth
parameters held to the 0-D ranges.

## Flow cytometry from the raw files and the P5 fit (2026-12-11)

`tools/make_obs_afc.py` reads the raw L4 AFC files (`data/raw/L4_AFC/`, copies of 2024-ARF/data/L4_AFC: three csv
layouts 2007-2015, xlsx 2016-2023) -> `data/afc_L4.csv` (2,753 samples, all depths, cells/mL, SD, carbon) and the
10 m targets `obs_p5.dat` (SYN), `obs_z1.dat` (HNAN), `obs_b1.dat` (HNA + LNA), plus `obs_afc_<group>.dat` for PEUK,
NEUK, CRYPTO, COCCO, PCYSTIS, DINO (no model group yet). Phytoplankton ESD = the L4 size-fractionation medians
(`L4_Medians_Summy_WCO_Data_Paper.xlsx`, as in 2025: SYN and PEUK carbon identical to the 2025 files); HNAN 3 um
assumed (no L4 measurement), bacteria 0.5 um. Full precision (HNAN: 634 distinct values at 10 m vs 10 in 2025).
Run after `make_obs_l4.py`, which no longer writes these three files.

Z1 target: log scale with a fitted scale factor bounded to 0.2-5 (the carbon range of 2-5 um cells), i.e. timing and
seasonal shape. Unbounded, a Z1 flat at its floor scored as well as any (+292 for every variant).

P5 in the bloom lab (`fit.py --group P5`): one window per year 2009-2019 from the spring Synechococcus minimum
(April-July) to the summer/autumn maximum + 14 d (11 windows, 169 samples). The 2025 best set (Topt 12.8) grows in
early summer and crashes every July, when 10 m temperature passes its optimum (cost 373). Fits: Topt 26.0,
Um 1.50, alpha 1.16e-6, loss 0.11 d-1 (cost 31.9); Topt 16.1, Um 1.30 (cost 33.7): Topt and loss are not separated
(r -0.97), the data say "Topt above the L4 summer maximum". `results/bloom_lab/fit_P5_PARml.png`.

`v4` = v1_2025best + the P5 fit (`params/v4_P5fit.csv`): total lnl -740 vs -829 (current targets; P5 -313 -> -250,
Z3 -84 -> -51). P5 now peaks in late summer in 1-D, but falls to ~0.06 mg C m-3 from October to June (obs ~3-4).
The 2025 calibration raised Z3's capture of P5 x48 (0.0011 -> 0.053): ciliate grazing is the first suspect.
Figure `results/figures/v4_L4.png`.

Current targets, total lnl: v1 -1068, v1_2025best -829, v3 -829, v4 -740.

## First Morris screen (base v4, catalogue v2; 2026-12-11)

`tools/make_parameters_v2.py` -> `parsac/parameters_v2.csv`, 65 candidates (default catalogue from now on):
- P11, P12, P41, P5: Um, alpha, Topt, ChlCm, Kt (factor on all nutrient half-saturations), Dtho. Ranges from the
  0-D bloom fits; alpha 1e-6 to 5e-5 (excludes the 2025 P41 value 8.6e-8), P5 Topt 16-30 C.
- Z1-Z4: each prey capture rate separately (`Z3_CRi_P5`, `Z4_CRi_P41`, ...), bounds spanning the 2025 prior and
  the 2025 best value with /3 and x3 margins; Um, Topt, AEm factor, CRi_cann, Dtho; Z4 Minprey.
- B1 sum.
Targets: default groups (base, phyto, zoo, bact): 13 targets. 66 x 10 = 660 runs of 2011-2018 from `restart_v4.ncr`.

Local test of the pipeline (3 parameters, R = 1, 4 runs, 9.4 min on 2 workers: ~4.7 min per run): no failures,
summary/selected/screen.png and `tools/class_spread.py` work. P41_alpha had by far the largest effect on the total;
Z3_CRi_P5 moved P5, Z4, nutrients and Z1.

On Scylla (repository at /work/rict/l4-e1-parsac; copy this folder without work/, build/, bin/):
```bash
cd /work/rict/l4-e1-parsac
bash init_repo.sh                     # git + GOTM submodule (e13cbac5)
source slurm/env_scylla.sh            # modules + conda env lake_erie_parsac (same packages; CONDA_ENV=... to change)
bash build.sh                         # bin/gotm (or sbatch slurm/build.sbatch)
sbatch --time=00:40:00 --export=ALL,VARIANT=v4,PARAMS=parsac/screen_test_params.txt,R=1 slurm/screen.sbatch
#   check results/screen_v4/summary.csv, then:  rm -r results/screen_v4 results/screen_v4.results.db
sbatch --export=ALL,VARIANT=v4 slurm/screen.sbatch            # the screen: 660 runs on one 64-core node
python tools/class_spread.py results/screen_v4                # -> CLASS_SPREAD in parsac/targets.py
```
Then bring back `results/screen_v4/` (summary.csv, mu_star.csv, selected.txt, screen.png, design.json) and the
database `results/screen_v4.results.db` for the analysis.

## Screen results and calibration 1 set-up (2026-12-12)

Screen v4: 660 runs, 0 failed. Largest effects: P12_alpha and P12_ChlCm (diatoms, chl, nutrients), Z3_CRi_P5,
P5_alpha, Z4 (Topt, CRi on P41/P5/P11/P12), P41_alpha/Um, Z3_CRi_B1. sigma/mu* 1.2-1.6 for the top parameters:
interactions. CLASS_SPREAD set from the screen (tools/class_spread.py): effective weights chl 2.0, zoo 1.7,
phyto 1.2, nutrients 0.48, bact 0.40.

Dead groups: in v4, P41, Z1 and Z2 stay at their floor (column means 0.04, 0.012, 0.008 mg C m-3; observed
medians at 10 m 0.4, 3.0, 1.7). In the screen Z2 is dead (column mean < 0.05) in 80 % of runs, Z1 52 %, Z3 44 %;
the best run (lnl -188 vs v4 -740) had Z1-Z3 all dead: a dead group costs a fixed penalty and the rest fits
better without its grazing. Parameters of the dead groups rank low for that reason (Z2_*, Z1_CRi_B1).

Added (parsac/targets.py, tools/make_obs_comp.py):
- `viab` (default): min(log10(365-day running mean at 10 m / threshold), 0) against 0 on 1 July of each year,
  sd 0.1, fixed weight 1; thresholds 0.1 x mean of the 10 m obs (Z1 0.02 x): P41 0.80, P5 0.66, Z1 0.073,
  Z2 0.49, Z3 0.069. v4: P41 -529, Z1 -242, Z2 -1264 (P5, Z3 pass).
- `comp`: diatoms / (diatoms + phototrophic dinos + 0.1) and het. dinos / (het. dinos + ciliates + 0.1), microscopy,
  model groups mapped in targets.COMP; class weight 0.5. v4: +190 and -87.
- parsac/cal1_v4_params.txt: the 25 of selected.txt + Z2_CRi_P11, Z2_CRi_P12, Z2_Um, Z1_CRi_B1, Z1_Um.

```bash
sbatch --nodes=2 --time=01:00:00 --export=ALL,VARIANT=v4,TAG=cal1,MAXGEN=2 slurm/calibrate_mpi.sbatch   # test
sbatch --export=ALL,VARIANT=v4,TAG=cal1 slurm/calibrate_mpi.sbatch
```

## Not ported yet (in lake-erie-parsac)

monitor.py (convergence and best-run plots), tools/figures/score_runs.py, tools/analyse_calibration.py,
tools/virtual_lab/ (pyfabm 0-D experiments): Lake Erie-specific plots and stations; port when needed.


## E1 (added 2026-12-17)

Second station, same parameter set: `setups/E1/` has its own gotm.yaml, forcing, relaxation and obs files but no
fabm yaml (`parsac/variants.py` copies `setups/L4/fabm_<variant>.yaml`). Data: `2024-ARF/data/E1` (copies in
`data/raw/E1/`, `data/raw/E1_AFC/`); old GOTM 5 set-up: `2024-ARF/E1` (namelists; copy in `data/raw/E1_gotm5/`).

```bash
cp ../E1/*.nml ../E1/fabm.yaml ../E1/*.dat ../E1/*.txt data/raw/E1_gotm5/   # once: plain copies (the originals are hard links)
python tools/make_obs_e1.py        # setups/E1: nutrients at 0-60 m (6 depths), DIC 0 + 60 m, relax_*.dat (depth-resolved)
python tools/make_obs_pigments_e1.py   # setups/E1: HPLC total chl a 2002-2013 at 6 depths; data/pigments_E1.csv
python tools/make_obs_afc_e1.py    # setups/E1: P5, P2 (NEUK+CRYPTO), B1 at 2-60 m (6 depths); data/afc_E1.csv
python tools/make_e1_setup.py      # setups/E1/gotm.yaml (schema 7) + forcing, from the namelists; read the notes
python parsac/spinup.py --variant v9 --stations E1 --cold --cycles 15 --save   # cycles of 2009; drift check incl. TA/DIC
python parsac/calibrate.py --variant v9 --stations L4,E1 --test
```

- Run period 2009-01-01 to 2017-12-15 (not 2011-2018 as L4: the E1 T/S profiles end 2017-12-19 and meteo/light/
  precipitation 2018-04-30); spin-up cycles of 2009. Flow cytometry 2014-2017, nutrients ~150 per depth, DIC
  monthly means (WCO).
- No microscopy and no HNAN at E1: the P11/P12/P41/Z1-Z3 targets and the microscopy ratios exist only at L4
  (a target is used at a station only if its obs file is there). Viability pseudo-obs only at L4 (shared parameters;
  E1 thresholds would be P5 0.89, P2 2.19 mg C m-3).
- Sources: the per-sample files (bottle nutrients, AFC xlsx). The WCO monthly file has the same nutrients and flow
  cytometry at the six depths, but as monthly means of these samples (checked: identical); it is used for DIC/TA only.
- E1 is stratified: obs and targets at every sampling depth (`E1_DEPTH`, `AT(var, z)` in targets.py). Each
  variable's weight is split over its depths (`PROFILE_WEIGHT`, `target_weights`), so the E1 profile of a variable
  weighs as much as the single 10 m target at L4 (chl, nutrients, bacteria: same class totals at both stations); nutrient
  relaxation to monthly profiles at 0-60 m (2007-2023 medians), tau 90 d, so the summer gradient is not erased.
  TA relaxed to 2332 umol/kg (WCO E1 0 and 60 m median); air CO2 400 ppm.
- Chlorophyll: HPLC total chl a 2002-2013 (`python tools/make_obs_pigments_e1.py`, all six depths; also
  `data/pigments_E1.csv` with every pigment), so chl targets cover 2009-2013 of the run. Later E1 pigments are not
  published (BODC PML inventory: "2014 pending"; contact Ruth Airs, PML). `E1_chl.nc` (old set-up) is the same HPLC
  series. CTD fluorescence 2014-2017 (`tools/make_obs_fluor_e1.py`) as an optional proxy, group `fluor`: mixed
  sensors and a 3x drift against HPLC in 2009-2013, so log target with a fitted scale factor only.
- From the namelists: 70 m, 100 levels (ddu 2, ddl 1), dt 900 s; T/S relaxed to the CTD profiles (tau 1 yr); meteo,
  light (file), precipitation; external pressure as depth-averaged velocities (`E1_press_2008-2018_a.txt`, type
  average_velocity) and elevation (`zeta_2008-2018.txt`); Jerlov III; k_min 2e-5 (L4 1e-6). Same closure as L4;
  equation of state kept as L4 (TEOS-10; E1 namelist had Jackett).
