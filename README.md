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
                          class_spread.py, plot_run.py, pack_variant.sh
slurm/                    env_scylla.sh, build.sbatch, spinup.sbatch, screen.sbatch, calibrate_mpi.sbatch
```

## Rebuild everything (repository root)

```bash
bash init_repo.sh                          # once after copying: git + GOTM submodule (e13cbac5)
conda env create -f environment.yml        # then mpi4py against Scylla's MPI, see environment.yml
bash build.sh                              # bin/gotm
python tools/make_l4_setup.py              # setups/L4: forcing, gotm.yaml (schema 7), relaxation files
python tools/make_l4_yaml.py               # setups/L4/fabm_v1.yaml (2025 yaml for the current code)
python tools/make_obs_l4.py                # setups/L4/obs_*.dat
python tools/make_parameters_v1.py         # parsac/parameters_v1.csv (51 screen candidates)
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
- Bacteria: the 2025 file was LNA + HNAN (nanoflagellates) instead of LNA + HNA; rebuilt (~3x larger).
- HNAN (Z1): converted in 2025 with ESD 0.5 um (bacterial size), giving ~0.01 mg C m-3; now ESD 3 um (x216).
  **Check the ESD** against the flow-cytometry metadata. The 2025 file also stored HNAN rounded to 0.01 mg C m-3,
  so after the rescaling Z1 obs take only a few discrete values (steps of ~2.2): **rebuild Z1 (and ideally all
  flow-cytometry targets) from the raw AFC files** (2024-ARF/data/L4_AFC) before calibrating against it.
- Z2 (heterotrophic dinoflagellates) was compared with heterotrophic *flagellates*; now dino_heterotroph.
- Mesozooplankton (mid-size metazoa, WP2 0-50 m) against the column mean of Z4.
- Microscopy groups as in 2025: P11 diat_winter_phototroph, P12 diat_summer_phototroph, P41 dino_phototroph;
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

## Not ported yet (in lake-erie-parsac)

monitor.py (convergence and best-run plots), tools/figures/score_runs.py, tools/analyse_calibration.py,
tools/virtual_lab/ (pyfabm 0-D experiments): Lake Erie-specific plots and stations; port when needed.
