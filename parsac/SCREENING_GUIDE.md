# PARSAC parameter screening guide

This guide describes the Morris screening implemented in [`screen.py`](screen.py)
for the Lake Erie GOTM-FABM calibration. It explains how to run it, what the
outputs measure, and how to select parameters for calibration. It describes the
current code; older screens and documentation can use different target sets or
selection rules.

## 1. Purpose and workflow

Screening asks: **which candidate parameters most affect the agreement between
the model and the selected observations over their specified ranges?** It is a
pre-calibration sensitivity analysis, not a search for the best parameter values.

1. Choose a model variant, candidate catalogue, bounds, stations, observation
   targets and spin-up settings.
2. Generate Morris trajectories through the candidate parameter space.
3. Run each parameter set at each station and calculate target log-likelihoods
   and ecological diagnostics.
4. Rank parameters, inspect failures and the sensitivity of individual targets,
   and review the automatically selected list.
5. Calibrate a scientifically defensible subset; compare the fitted model with
   observations and independent diagnostics.

The standard stations are WE12, WE04, 45005 and 45142. A single set of free
parameters is applied across stations; each station has its own forcing,
observations and restart. Each evaluation uses the final cycle of the repeated
2018 forcing, starting from the variant restart. The default is two cycles, not
necessarily a fully equilibrated model. See [`variants.py`](variants.py) and
[`calibrate.py`](calibrate.py).

## 2. Method: Morris elementary effects

For `k` free parameters and `r` trajectories, SALib creates `r * (k + 1)`
parameter sets. Along each trajectory, one parameter changes at a time. At each
step the code calculates, for each output:

```text
elementary effect = (output_after - output_before) / (change / parameter_range)
mu*               = mean(abs(elementary effect))
sigma             = sample standard deviation of signed elementary effects
```

The signed denominator accounts for whether a trajectory step goes up or down.
`mu*` is the typical magnitude of the effect, expressed per full range of the
sampled parameter. `sigma` describes how much the effect varies across
trajectories. A large sigma can reflect nonlinearity, interactions, or changing
effect direction; it does not identify which mechanism is responsible.

The defaults are `--r 10`, `--levels 4`, `--seed 1`. Linear parameters use
their catalogue bounds directly; log parameters use `log10(parameter)` and
logarithmic bounds, so sampling is on a log-spaced Morris grid. Thus an effect
for a log parameter is normalized over its **full log range**, not per unit
of the physical parameter. Parameter ranges and transformations are essential
to interpreting and comparing sensitivities. The screen does not sample the
calibration priors: it uses the bounds, not prior means or prior densities.
Morris is a relatively economical global screen, not a variance decomposition,
confidence interval, or proof that a parameter is identifiable.

For example, 68 parameters and 10 trajectories require 690 parameter sets.
With four stations and two cycles this is 2,760 station simulations, each
running two cycles; the actual elapsed time depends on workers and model cost.

## 3. Inputs and preparation

Work from the `lake-erie-parsac` repository root. You need the environment in
[`environment.yml`](../environment.yml), a built GOTM executable (normally
`bin/gotm`), forcing and observation files under `setups/<station>/`, and
`fabm_<variant>.yaml` for every selected station. Generate and check
variant-specific restarts with the current executable and forcing/relaxation
settings before screening; see the [repository quick start](../README.md).
If `restart_<variant>.ncr` is absent, the code falls back to
`restart_init.ncr`, which may represent an older model configuration.

### Parameters

[`parameters_v27.csv`](parameters_v27.csv) is the default catalogue;
`--catalogue parameters_v28.csv` chooses another. Each row represents one
free **master** parameter. The important columns are:

| Column | Meaning |
|---|---|
| `name`, `tier`, `group` | Free parameter identifier, evidence tier and model group. `--params AB` screens tiers A and B. |
| `paths` | FABM instance/parameter paths changed together at every station. |
| `mode` | `value` sets all listed paths to the same value; `factor` multiplies each path's variant baseline by the same factor. |
| `min`, `max`, `log` | Bounds and whether the free parameter is sampled in log10 space. For `factor`, bounds refer to the multiplier. |
| `variants`, `requires` | Restrict availability to a model structure or require a target group. Missing paths or unmet requirements cause skips. |
| `note` | Reason/evidence for the candidate, not an outcome of the current screen. |

Inspect the printed skips and design count. A tied parameter tests a combined
change; its screen cannot distinguish the individual paths. The loader
rejects overlapping paths assigned by two selected free parameters.

### Targets: what is being screened?

The primary outputs are **log-likelihoods of model–observation comparisons**,
not the raw concentrations. A high `mu*` means the *fit score* responds to a
parameter, not necessarily that the raw model variable changes most. The target
definition and transform, floors, observational uncertainty, timing and number
of observations all affect the result. Most targets use log-scale comparisons;
some use provided uncertainty and others estimate it. Target files with fewer
than two observations in the simulation period are skipped.

See [`targets.py`](targets.py) for the exact expressions, units, floors and
groups. The current default target groups are
`base,comp,light,toxin,bact,doc,f98tot,offcomp,cyanochl,z5floor`; the older
v27 screen used `base,comp,light,toxin,bact,doc,f98`.

| Group / examples | What to look at and interpretation |
|---|---|
| `base`: `obs_chl`, `obs_sat_chl_monthly`, `obs_clim_chl` | Total surface chlorophyll, including satellite/climatological comparisons; biomass/seasonal fit, not composition. |
| `base`: `obs_srp`, `obs_nox`, `obs_nhx`, climatologies | Surface soluble reactive phosphorus, nitrate/NOx and ammonium/NHx. Nutrient relaxation makes some targets partly circular; offshore SRP climatology is excluded unless `--clim-srp`. |
| `base`: `obs_zoo`, `obs_clim_zoo` | Column-mean Z4 biomass compared to zooplankton observations or climatology; check its group mapping and observation conversion. |
| `comp`: `obs_share_diatoms`, `obs_share_cyano`, `obs_share_crypto` | Surface group chlorophyll / total chlorophyll: P1, P3+P5 and P4. A share can change because either the numerator or the other groups change; it does not fix absolute biomass. Greens share is optional `greenshare`. |
| `light`: `obs_sat_kdpar_monthly`, `obs_kd` | Satellite and profile light attenuation, using different model averaging. Useful for separating light-environment effects from biological parameters. |
| `toxin`: `obs_mc_ratio`, `obs_mc_diss` | Particulate microcystin relative to cyanobacterial chlorophyll and dissolved microcystin. The dissolved comparison is affected by its detection floor. |
| `bact`, `doc`: `obs_bact_lit`, `obs_clim_doc` | Bacterial carbon against literature values and surface dissolved organic carbon against a climatology. Literature is not station-specific; DOC relaxation makes the DOC target partly circular. |
| `f98` / `f98tot`: `obs_f98_*` | Literature euphotic-zone bacteria and food-web carbon ratios. `f98` divides by core phytoplankton carbon; `f98tot` uses total phytoplankton carbon. Use one, not both; the observations are from an earlier period. |
| `offcomp`, `cyanochl`, `z5floor` | Offshore microscopy group shares, absolute cyanobacterial chlorophyll and a soft winter Z5 floor, respectively. Their presence depends on the configured targets and station files. |
| `poc`, `cdom` (optional) | POC/POC:chlorophyll, or a CDOM proxy with fitted scale factor. See `targets.py` for necessary model outputs and CDOM circularity cautions. |

Avoid simultaneously using `comp` and the optional `groups` absolute group
chlorophyll targets from the same samples unless double-counting is intended.
Use absolute cyanobacterial chlorophyll alongside shares when bloom magnitude
matters; a good share alone can accompany too little total biomass.

## 4. Running a screen

> **Protect existing work and results first.** All invocations, including
> `--dry` and `--analyse-only`, prepare station folders by deleting and
> recreating `work/<variant>/<station>` (or the chosen `--work` location).
> Use a dedicated `--work` directory and never point it at folders containing
> valuable runs. Output paths are fixed by variant: a new run or dry run can
> overwrite `results/screen_<variant>/design.json`; analysis overwrites the
> CSVs, plot and selection. Existing database records can also affect later
> reanalysis. Archive the existing screen directory **and its matching
> database** before starting another run for the same variant. Do not run
> multiple screens of the same variant concurrently.

The following uses the **historical v27 target groups explicitly**, rather
than the newer current defaults:

```bash
# From the lake-erie-parsac repository root, in the configured environment:
python parsac/calibrate.py --variant v27 --test \
  --targets base,comp,light,toxin,bact,doc,f98 \
  --work work/screen_check

# Check parameter and station counts without running simulations.
# --dry still recreates work/screen_check/v27/<station> and writes design.json.
python parsac/screen.py --variant v27 --params AB --r 10 --levels 4 --seed 1 \
  --targets base,comp,light,toxin,bact,doc,f98 \
  --workers 25 --work work/screen_check --dry

# Full screen (same design/settings; choose workers for your machine).
python parsac/screen.py --variant v27 --params AB --r 10 --levels 4 --seed 1 \
  --targets base,comp,light,toxin,bact,doc,f98 \
  --workers 25 --spinup 2 --work work/screen_run
```

The preliminary `calibrate.py --test` also prepares its work folders. On
Slurm, after checking [`slurm/env_scylla.sh`](../slurm/env_scylla.sh), an
example is:

```bash
sbatch --export=ALL,VARIANT=v27,PARAMS=AB,R=10 \
  slurm/screen.sbatch
```

The batch script uses the current default targets unless overridden; it uses
the default work location unless `--work` is passed through `EXTRA`. Check the
script and cluster environment before submission. Screen both model structures
separately when comparing v27 and v27_P4mixo; their available parameters and
responses can differ.

### Reanalyse an existing database

`--analyse-only` regenerates summaries from the database, without running GOTM:

```bash
python parsac/screen.py --variant v27 --params AB --r 10 --levels 4 --seed 1 \
  --targets base,comp,light,toxin,bact,doc,f98 --spinup 2 \
  --work work/screen_reanalysis --analyse-only
```

Use the **original** variant, catalogue, parameter selection, bounds, stations,
targets, `r`, levels and seed. Consult the saved `design.json` first; it does
not capture every run setting, so also retain the command, model version,
restart/forcing versions and logs. The script checks the parameter problem
against the saved problem but does **not** fully verify the trajectory seed,
levels, count or all other settings. A changed design can produce unmatched
points or misleading results. Reanalysis matches points to database rows and
uses the latest matching row, so do not mix different experiments in one
database. It also requires the GOTM executable to exist even though it does
not run it.

## 5. Reading the results

`results/screen_<variant>/` contains:

| File | Meaning |
|---|---|
| `design.json` | Saved problem, bounds, trajectory settings, target groups and output labels; log parameters have `log10_` names here. |
| `mu_star.csv` | Per-parameter `mu*` for each `station:obs_file`, each `station:diag_*`, and `TOTAL`. |
| `sigma.csv` | Standard deviation of signed effects for the same outputs; requires at least two valid effects. |
| `summary.csv` | Aggregated scores, ranks, relative group sensitivities and failure fractions. |
| `screen.png` | Heatmap of target-type relative sensitivities and bar chart of `mu_total`; selected parameters are blue. Plot generation can be skipped if plotting fails. |
| `selected.txt` | Suggested free parameter names, with explanatory comments; accepted by `calibrate.py --params`. |

The matching `results/screen_<variant>.results.db` stores evaluations. The
heatmap's columns are **observation-file target types**, not the broader target
groups in `summary.csv`.

### Summary columns

For each station and target type, the code divides every parameter's `mu*` by
the largest parameter `mu*` for that same station-target. It then takes the
maximum across stations for each observation-file type.

| Column | Meaning and caution |
|---|---|
| `mu_total` | `mu*` of `TOTAL`, the **unweighted sum** of all included station-target log-likelihoods. Contributions can reinforce or cancel in the total. |
| `rel_total` | `mu_total` divided by the largest `mu_total` among screened parameters. |
| `rank_total` | Descending rank by `mu_total`. |
| `rel_<group>` | Largest relative sensitivity among all observation-file types in that target group, after the station maximum. For example `rel_base` covers several different targets, not just chlorophyll. |
| `rel_max` | Largest relative sensitivity across all target types and stations. |
| `top_target` | Observation-file type producing `rel_max`; it does not identify the station. |
| `eq_score` | Mean of the station-maximized relative sensitivities across observation-file types, giving each type equal weight in this calculation. It is not a mean over target groups or stations. |
| `rank_eq` | Descending rank by `eq_score`. |
| `fail_frac` | Fraction of that parameter's trajectory steps touching a failed parameter set, based on non-finite `TOTAL`. It is not the fraction of model runs that failed. |

Relative values compare parameters within the *same* station-target. A value
of 1 means strongest among the screened candidates there; it does not establish
an absolutely large effect. The station maximum can conceal a weak response at
other stations. When all effects for a column are zero or missing, the relative
calculation fills missing values with zero, so inspect `mu_star.csv` and
`sigma.csv` before concluding that a target is insensitive.

**Important weighting distinction:** `screen.py` calls `cal.build` without
class weights, and computes `TOTAL` as the plain sum of target likelihoods,
excluding the prior and diagnostics. Although `--weights` is inherited as a
CLI option, the screen does not use it to calculate this total. Calibration
normally uses class weights and a prior, so its objective and rankings may
differ. `eq_score` is a separate equal-target-type screening heuristic, not
the calibration objective. To examine class spreads used for calibration
weighting, see [`tools/class_spread.py`](../tools/class_spread.py); re-evaluate
the weights when the target set changes.

### Diagnostics: biological changes rather than fit scores

`mu_star.csv` and `sigma.csv` also include station-specific model diagnostics,
which are **not included in `TOTAL`, the relative target summary, or automatic
selection**. Their effects are in the diagnostic's own units per full parameter
range, not log-likelihood units. Definitions are in `calibrate.DIAGNOSTICS`:

| Diagnostic | Model quantity |
|---|---|
| `diag_P1_colmean`, `diag_P4_colmean` | Time mean of column-mean core P1 or P4 carbon. |
| `diag_Z5_JanMar` | Mean column-mean Z5 carbon for the first 90 model output records (intended as January–March). |
| `diag_P1_chlshare`, `diag_P4_chlshare` | Time-mean surface P1 or P4 chlorophyll / total chlorophyll. |
| `diag_B1_Aug_surf` | Mean surface bacterial carbon over records 212:243 (intended as August). |
| `diag_cyanoC_JAS_surf` | Mean surface P3+P5 core carbon over records 182:273 (intended as July–September). |

The seasonal index slices assume the expected daily 2018 output; confirm the
output frequency and period before interpreting them. A parameter can have a
large ecological effect without affecting an available observation likelihood,
or vice versa. Investigate both before excluding it.

### Example using the saved v27 summary

In the existing `results/screen_v27/summary.csv`, `Z5_CRi_p1` has
`eq_score = 0.6065` (rank 1), `mu_total = 119.4985` (rank 3), and
`fail_frac = 0`. Its `top_target` is `obs_clim_nox.dat` with `rel_max = 1`.
This says it is the strongest candidate for at least one station's NOx
climatology likelihood and is broadly influential across target types; it does
**not** say increasing it increases NOx, improves the fit, or makes it the
best-constrained parameter. Inspect the individual station columns in
`mu_star.csv` and `sigma.csv`, the actual model trajectories, and catalogue
paths before drawing ecological conclusions. These numbers are from that saved
historical screen, not universal thresholds.

## 6. Selecting and interpreting parameters

The current implementation selects the union of:

* The top `--n-eq` parameters by `eq_score` (default **25**).
* The top `--per-type` parameters for **each observation-file type** (default
  **3**), provided their relative sensitivity is greater than zero.

The union can exceed 25, and there is no fixed maximum in this implementation.
Inspect `selected.txt` and edit a copy if scientific evidence, a target's
quality, parameter redundancy or runtime cost warrants it. The older
[repository README](../README.md) also describes a threshold/max-30 rule;
that is **not** the rule in the current `screen.py`. Likewise, a historical
curated common list is not necessarily identical to the currently saved screen.

Suggested review:

1. Check overall and per-parameter failures; inspect logs and rerun after fixing
   causes. Steps touching failures are omitted, so surviving effects can be
   biased. With too few valid effects `sigma` is missing; extensive failures
   can prevent reliable ranks or analysis altogether.
2. Compare `rank_eq` with `rank_total`; use target-specific columns to identify
   whether importance is broad, station-specific or concentrated in one
   observation type. Check raw `mu*` as well as relative values.
3. Compare `sigma` with `mu*` for the *same* output and parameter. Large
   variability indicates context dependence, not automatically a bad
   parameter; `mu*` and `sigma` do not reveal the direction of change.
4. Inspect diagnostics, time series, residuals and observational limitations.
   A sensitive parameter can make fit better **or worse**, and `mu*` alone
   does not establish either direction or an optimal value.
5. Check candidate bounds, tied paths, prior evidence and correlated effects.
   Similar responses can make several parameters hard to identify jointly.
   Retain scientifically important but weakly screened parameters only with a
   clear reason, and consider fixing or regularizing redundant ones.
6. Repeat with more trajectories and/or different seeds, compare ranks and
   failures, and consider alternative defensible bounds and target sets.
   `r=10` is a screening default, not evidence that rankings are stable.

When comparing variants, screen them with comparable settings and consider a
reviewed union of selections for a fair comparison; a variant-only parameter
will still be skipped where unavailable. See the historical
[`selected_v27_common.txt`](selected_v27_common.txt) for an example, not a
universal recommendation.

After review, use the selection with the same intended calibration configuration:

```bash
python parsac/calibrate.py --variant v27 \
  --params results/screen_v27/selected.txt \
  --targets base,comp,light,toxin,bact,doc,f98 --workers 25
```

This launches an optimization and prepares the default `work/v27` folders;
review its options, work location and existing calibration results first.
The screen alone cannot confirm calibration skill, uniqueness, model
equilibration, or transferability to other years and stations.

## v30 screen: toxic / non-toxic Microcystis (2026-12-11)

Variant `v27_zph_kgl_z4g_gmph_r6s2_v29final_tox1c` (v29 best set; P3 = P5 without toxin; `allo_mode 1`;
restarts spun up with the alkalinity relaxation, `tools/add_ta_relax.py`). Run with
[`tools/run_screen_v30.sh`](../tools/run_screen_v30.sh) (`dry`, `test`, `run`, `analyse`, `progress`).

- **Catalogue** `parameters_v30.csv` (`tools/make_parameters_v30.py`): prior means = yaml (the v29 best set);
  shared Microcystis physiology moves P3 and P5 together (`Mcy_*`), so the strains differ only by the toxin
  (`P5_allo*`) and by grazer / mussel treatment (`Mcy_graze_tox`, `Mcy_graze_nontox`, `Zoo_NxH_mcy`,
  `Y3_pufood3`, `Y3_pufood7`). The P5-only rows they replace are tier X. `Mcy_Um` and `Mcy_Topt` bounds widened
  (v29 sat on the old minimum).
- **Candidates** `screen_v30_candidates.txt`: the v29 free set + 21 candidates: the most influential
  parameters of the first 1-D screening (gotm/parsac ens_*, Nov 2026) that v29 did not free (`Z4_CRi_p7`,
  `P4_Dtho`, `P4_alpha`, `Y3_pufood8`, `P2_Topt`, `P1_CR`, `Mcy_Tlow`, `Mcy_Dtho`, `Mcy_alpha`), the
  `allo_mode 1` toxin parameters and the strain-split parameters above (`tools/compare_screening_v29.py`).
- **Targets**: the v29 set (default + `poc`) + optional `satpc`: Lakes_cci phycocyanin, Jun-Oct monthly
  geometric means (WE12, WE04, 45005; `tools/make_obs_satpc.py`), against the 31-day mean of surface P3+P5 chl
  with a fitted scale factor (shape and timing of the cyano season only). It replaces the PC skill metrics of
  the first screening. The phenology and composition-change metrics of that screening (onset, peak day, Aitchison
  distance to the baseline) have no observations and stay diagnostics, not likelihood targets.
- **New diagnostic** `toxshare_JAS_surf` (P5 / (P3 + P5), surface, Jul-Sep), to compare with the gene data.
