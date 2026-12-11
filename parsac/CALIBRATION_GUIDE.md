# PARSAC calibration guide

This is a companion to the [screening guide](SCREENING_GUIDE.md). It describes
the current Lake Erie GOTM-FABM calibration code, how to run it and what to
inspect before accepting the results. Earlier calibrations may have different
targets, parameters or settings; use the configuration saved with each run.

## 1. What calibration does

Calibration adjusts a selected set of model parameters to improve agreement with
observations across the selected stations, while penalizing departures from
prior parameter distributions. It uses a population-based differential
evolution (DE) optimizer to maximize:

```text
objective = sum over station-targets (target weight × target log-likelihood)
          + sum over free parameters (log prior density)
```

Higher is better **for the same objective and configuration**. The resulting
best set is a maximum-a-posteriori-like estimate for this weighted objective in
the code's parameter coordinates. It is not a posterior sample, a guarantee
of a global optimum, or a validation against independent observations.
For log parameters the prior density is evaluated in log10 coordinates, so the
maximum need not equal a mode defined using physical-parameter density.

For each trial the same free master parameters are applied to all selected
stations. Default stations are WE12, WE04, 45005 and 45142. Each station runs
its own GOTM setup with the shared parameters; observation likelihoods are
combined across stations. By default, each evaluation uses two restart-chained
cycles of 2018 forcing and compares the last cycle. Two cycles are not proof
that the ecosystem or benthos has reached a repeatable annual state.

### Workflow at a glance

1. Prepare model code, environment, forcing, targets and variant-specific
   restarts; inspect spin-up drift.
2. Screen candidate parameters and review the free-parameter list.
3. Check one evaluation at prior means and inspect targets and weights.
4. Run DE, monitoring failures and objective evolution.
5. Re-run the best parameter set, inspect observations and diagnostics, and
   assess parameter plausibility and uncertainty.
6. Compare variants and validate against independent data, if available.

## 2. Inputs and assumptions

Run commands below from the `lake-erie-parsac` repository root. You need the
Python environment in [`environment.yml`](../environment.yml), a compatible
PARSAC installation, a built `bin/gotm`, and station setups and observation
files. See the [repository README](../README.md) for build and cluster setup.
The relevant implementation is [`calibrate.py`](calibrate.py), with target
definitions in [`targets.py`](targets.py).

### Model variant and restart

`--variant NAME` selects `setups/<station>/fabm_NAME.yaml` at each station.
[`variants.py`](variants.py) uses `restart_NAME.ncr` if present, otherwise
falls back to `restart_init.ncr`. Make sure the restart matches the model
executable, variant and forcing/relaxation; the fallback can be an older
configuration.

[`spinup.py`](spinup.py) can generate drift tables and, with `--save`, replace
the variant restart files. Inspect cycle-to-cycle behaviour before saving or
calibrating; a larger number of cycles does not itself guarantee equilibrium.
Each calibration starts from the variant restart and then runs the requested
number of cycles with the trial parameters.

### Free parameters and priors

`--params` accepts catalogue tiers (`A`, `AB`), `v26`, a comma-separated list,
or a names file such as a reviewed `selected.txt` from screening. The default
catalogue is [`parameters_v27.csv`](parameters_v27.csv); select another with
`--catalogue`. Inspect the startup output: parameters can be skipped if their
variant, required target or YAML paths are unavailable.

| Catalogue item | Calibration meaning |
|---|---|
| Bounds `min`, `max` | Permitted range for the free parameter; not an uncertainty interval. |
| `mode=value` | All listed YAML paths receive the same free value. |
| `mode=factor` | Each listed path is multiplied by its baseline value. A single factor can therefore move several parameters together. |
| `log=1` | Optimization and truncated-normal prior are in log10 space; output database column is prefixed `log10_`. |
| Prior mean | Variant YAML value for `value`, 1 for `factor`, unless the catalogue supplies a `mean`; means are clipped inside bounds. |
| `prior_sd` | Standard deviation in linear space for linear parameters; multiplicative x/÷ factor for log parameters. If blank, the bounds determine a default spread. |

[`catalogue.py`](catalogue.py) loads baseline values from the first selected
station's variant YAML, and `calibrate.py` applies them across stations for
factor parameters. Check that this shared baseline is intended if station
YAMLs differ. Tied parameters cannot be independently inferred. Priors regularize
the fit; changing their means, spreads or bounds can change the best set even
if observations are unchanged.

### Observation targets and diagnostic variables

The current code defaults to
`base,comp,light,toxin,bact,doc,f98tot,offcomp,cyanochl,z5floor`. This differs
from older v27 runs and some sections of the repository README. Supply
`--targets` explicitly when reproducing an older run. The
[screening guide's target table](SCREENING_GUIDE.md#targets-what-is-being-screened)
describes their model quantities and caveats; [`targets.py`](targets.py) is
the authoritative source of expressions, floors and target groups.

In particular:

* `base` includes total chlorophyll, nutrients and zooplankton comparisons.
  Nutrients can be influenced by relaxation toward observations.
* `comp` and `offcomp` constrain group **shares**, not necessarily absolute
  biomass. `cyanochl` adds an absolute cyanobacterial chlorophyll comparison.
* `light`, `toxin`, `bact` and `doc` add complementary constraints, but some
  bacteria values come from literature and DOC relaxation makes that target
  partly circular.
* `f98` and `f98tot` use different phytoplankton-carbon definitions for
  historical food-web ratios. Do not select both. `z5floor` is a soft
  biological constraint, not a direct observation.
* Optional `poc` needs the appropriate model outputs; optional CDOM fits a
  scale factor and can be circular with terrestrial-DOC relaxation. Avoid using
  `comp` and `groups` together without accounting for shared observations.

Only targets whose station observation file exists and has at least two
observations in the simulation period are added. Check the printed counts and
`target_weights` in the saved config: a named group does not guarantee a
comparison exists at every station. The code also records ecological
diagnostics such as P1/P4 column carbon, chlorophyll shares, summer cyanobacteria
and winter Z5; these **do not enter the objective** unless represented
separately by a target. Seasonal diagnostic indices assume daily output; see
the [diagnostics section](SCREENING_GUIDE.md#diagnostics-biological-changes-rather-than-fit-scores).

## 3. Likelihoods and weights

For each station and observation file, PARSAC compares the model expression
with observations at matching times. Most configured comparisons are on a
log10 scale, with a floor specified by the target. An observation file may
provide a log-scale standard deviation; otherwise PARSAC estimates it for
that target. Thus likelihood reflects observational uncertainty, number and
distribution of observations, floors and transformations—not just the visual
size of a model–data mismatch. CDOM can additionally fit a scale factor.
[`lnl.py`](lnl.py) documents the equivalent per-target calculation.

By default, target likelihoods are weighted by **classes**, which are distinct
from the target groups used by `--targets`. For example `base` contains phyto,
nutrient and zoo classes. The default relative class importances in
[`targets.py`](targets.py) are phyto 1, comp 1, zoo 2, toxin 1, nutrients
0.25, light 0.5, foodweb 0.5, bactdoc 0.5 and poc 0.5.

The code scales each class importance by the inverse of that class's
precomputed screening likelihood IQR, then applies a common normalization to
preserve the sum of weighted spreads. Classes without a stored spread use a
fallback based on existing spreads. The actual factors depend on the classes
present and are saved per station-target in the run's `config.json`.
Historical spreads need review when targets or model structure change; see
[`class_spread.py`](../tools/class_spread.py).

`--weights none` uses an unweighted target sum **but retains the prior**.
Overrides such as `--weights comp=2,light=0.25` change class importances
before scaling. A high aggregate score can conceal poorer individual targets,
and absolute objective values are not directly comparable across different
target sets, weights, priors, stations or likelihood definitions. The
screening guide explains why its unweighted `TOTAL` is not this objective.

## 4. Run safely

> **Protect existing work and results.** `calibrate.py` recreates
> `work/<variant>/<station>` even with `--dry` or `--test`; specify a
> dedicated `--work` location. `--test` deletes an existing test database at
> its chosen path before running, including a path explicitly given with
> `--db`. A chunked run with `--fresh` deletes its database and checkpoint.
> Config files and monitor outputs can also be overwritten. Use a new `--tag`
> and separate work directory for each experiment, and archive existing
> results before resuming or replacing them. Do not run competing jobs using
> the same database, tag or station work directories.

The example below uses the **historical v27 target set explicitly**. Replace
the selected file and variant with your reviewed choices. Commands are
illustrative; choose worker counts and run names for your machine.

```bash
# Inspect selected parameters, prior values, bounds and target groups.
# --dry still recreates work/cal_guide/v27/<station>.
python parsac/calibrate.py --variant v27 --tag guide_example \
  --params parsac/selected_v27_common.txt \
  --targets base,comp,light,toxin,bact,doc,f98 \
  --work work/cal_guide --dry

# Run one evaluation at the configured prior means, not an optimization.
# This writes/replaces the guide_example test database and its config.
python parsac/calibrate.py --variant v27 --tag guide_example \
  --params parsac/selected_v27_common.txt \
  --targets base,comp,light,toxin,bact,doc,f98 \
  --spinup 2 --work work/cal_guide --test

# Start a new calibration after checking the test and choosing a unique tag.
python parsac/calibrate.py --variant v27 --tag guide_example \
  --params parsac/selected_v27_common.txt \
  --targets base,comp,light,toxin,bact,doc,f98 \
  --spinup 2 --workers 25 --maxgen 60 --work work/cal_guide
```

The test prints per-target unweighted log-likelihoods, their multipliers,
diagnostics, and the weighted total including the prior. Check the station
counts, missing or skipped targets, non-finite values and individual fit
components. `--dry` lists configured target types before station-specific
availability is resolved; it is not a substitute for the test.

### Optimizer options and cost

DE starts with a population sampled from the priors. Candidate vectors are
formed using differences between population members, combined with existing
members and retained when their objective is no worse. The defaults are
`--popfactor 10`, `--maxgen 60`, `--reltol 0.01`, `--strategy rand` and
`--F 0.5`. `--strategy best` uses the current best as mutation base rather
than a random member; this may converge faster but can reduce exploration.

Population size is `max(int(popfactor × number of free parameters), 8)`;
approximately that many parameter sets are evaluated initially and per
generation. Each set entails one station job per selected station, each of
`--spinup` cycles. For 30 parameters, the default population is 300; with four
stations and two cycles this is about 1,200 station jobs, or 2,400 model cycles,
per population evaluation, before overhead and failures. Check actual logs and
wall time when sizing a run.

`--maxgen` is a cap, not evidence of convergence. `--reltol` controls the
population convergence criterion; a narrow population can still have converged
prematurely or to a local optimum. Repeat independent runs and compare both
scores and ecological behaviour where resources allow.

### Slurm and chunked runs

Review [`slurm/calibrate.sbatch`](../slurm/calibrate.sbatch),
[`slurm/calibrate_mpi.sbatch`](../slurm/calibrate_mpi.sbatch) and
[`slurm/env_scylla.sh`](../slurm/env_scylla.sh) for the machine in use. The
MPI script sets up distributed workers, job-specific temporary files and
optional automatic resubmission. Its defaults differ from the Python defaults
(including population factor and max generations). Check paths, MPI
compatibility, storage and job limits before submitting.

```bash
# Example only: use a unique tag and verify the resulting command in the job log.
sbatch --nodes=2 --time=01:00:00 \
  --export=ALL,VARIANT=v27,TAG=guide_example,PARAMS=parsac/selected_v27_common.txt,MAXGEN=2 \
  slurm/calibrate_mpi.sbatch
```

The example uses the **current default** targets, unlike the explicit v27
target list above. Use `EXTRA` to pass other options; the MPI script documents
`+` as a target-group separator when commas would conflict with `sbatch
--export`.

With `--chunk MIN`, the code checkpoints the population, fitness, generation
and random state after the initial population and each generation. A paused
run writes a `.paused` marker and exits with code 99; the Slurm MPI script can
resubmit it when `CHUNK` is set. The time budget is an estimate, not a hard
guarantee that a generation will fit. Resume with the same database,
checkpoint, model inputs and settings. The code checks several saved settings,
but does not comprehensively validate all code, forcing, station, bounds and
optimizer changes: preserve the command, logs and input versions. `--reopen`
can extend a completed checkpoint with a higher total `--maxgen`; use only
after understanding the prior run and settings. `--fresh`/`FRESH=1` deletes
the previous database and checkpoint, so never use it to resume.

`--init-from` instead **starts a new optimization** from the earlier
checkpoint population. Shared parameters are copied and others sampled from
the new prior; `--init-frac` controls the share taken from the old population.
This requires both the earlier database and adjacent checkpoint and does not
replace a scientific review of changed parameter definitions or targets.

## 5. Outputs and monitoring

For `--variant v27 --tag guide_example`, the default files are:

| File | Meaning |
|---|---|
| `results/calibrate_v27_guide_example.results.db` | Evaluated parameter sets, per-target results, diagnostics, objective and exceptions. |
| `results/calibrate_v27_guide_example.config.json` | Selected parameters, target groups, prior catalogue, class settings and actual target weights; not a complete provenance record. |
| `results/calibrate_v27_guide_example.de.npz` | Population, fitness, generation and RNG checkpoint for chunked runs. |
| `.paused`, `.finished` | Status markers used by the job script; completion can mean reaching max generations, not convergence. |

Record source revisions, executable/build, setup YAMLs, observation/forcing
files, restarts, actual command and logs alongside these outputs. The config
does not snapshot every input or all station choices. Store a copy of the
parameter names file and catalogue too.

To inspect a tagged run:

```bash
python parsac/monitor.py --variant v27 \
  --db results/calibrate_v27_guide_example.results.db \
  --out results/monitor_v27_guide_example
```

The monitor reads the database and produces:

| Output | How to interpret it |
|---|---|
| `convergence.png` | Best-so-far, best-in-generation and median objective; failure fraction; per-station sums. A plateau suggests limited further progress, not proof of correct fit. The station bars sum **unweighted** target likelihoods and exclude the prior, so they do not add up to the weighted objective. |
| `parameters.png` | Evaluated physical parameter values vs objective, coloured by generation; prior mean and best set marked. Factor values are multipliers. Bound-hugging or broad high-scoring regions deserve investigation. |
| `best_parameters.txt` | Best finite objective, generation and database row, plus free values and corresponding YAML values. It is one candidate, not an uncertainty interval. |

The first-run comparison is labelled as a prior/median run by the plotting
code, but verify that assumption for the particular database, especially after
a warm start or a resumed/combined run. The monitor loads the **current**
catalogue and WE12 variant YAML; changes since calibration can alter its
reported prior and factor-to-YAML conversion. Preserve original inputs and
check compatibility. `--prior-from-yaml` is ignored.

### Re-run and compare with observations

```bash
python parsac/monitor.py --variant v27 \
  --db results/calibrate_v27_guide_example.results.db \
  --out results/monitor_v27_guide_example \
  --rerun --spinup 2 --jobs 4
```

This recreates `best_runs/<variant>/<station>` under the monitor output,
applies the best set, runs GOTM and writes `stations_best.png`. It uses all
four standard stations, even if the calibration used a subset. Its default
spin-up is 2 rather than automatically reading the saved setting; specify the
original value for a like-for-like check. Inspect the console and cycle logs
for failed station runs.

Inspect seasonal magnitude, timing and composition of chlorophyll; SRP and
NOx; zooplankton; and particulate/dissolved toxin panels. Compare western and
offshore stations and look for compensating errors or unrealistic ecosystem
states. Some plotted data are diagnostic rather than calibration targets, and
not all configured targets are necessarily shown. A repeat with, for example,
`--spinup 10` is a drift/stability check, **not** an identical reproduction of
the two-cycle objective; preserve the first re-run using a different `--out`.

For individual station likelihoods, `parsac/lnl.py` evaluates a run folder
without the prior or class weights. Specify the exact target groups and other
options because its defaults are not necessarily the calibration defaults:

```bash
python parsac/lnl.py \
  results/monitor_v27_guide_example/best_runs/v27/WE12 \
  --targets base,comp,light,toxin,bact,doc,f98
```

It reports and skips model variables missing from the output; check messages
and missing targets before comparing with the original evaluation.

## 6. Interpreting fitted parameters and trade-offs

After a completed run, [`tools/analyse_calibration.py`](../tools/analyse_calibration.py)
can summarize a tagged calibration:

```bash
python tools/analyse_calibration.py --variant v27 --tag guide_example
```

It writes `results/analysis_v27_guide_example/`, including:

* `parameters.csv`: prior, bounds, best and near-best values; `shift_sd` is
  the near-best median's shift relative to the prior SD. For log parameters the
  calculation is in log10 space.
* `target_gain.csv`: unweighted per-target likelihood difference between the
  best and first valid recorded run. Positive means that particular comparison
  improved under its likelihood definition; others may deteriorate.
* `diagnostics.csv`: first-versus-best ecological diagnostics.
* `drivers_srrc.csv`: multivariate standardized rank-regression coefficients
  for diagnostics over optimizer evaluations from `--gen-min` onward, with
  `R²`. Signs show conditional associations in the explored population, not
  guaranteed causal effects or global Morris sensitivities.
* `prior_proposal.csv` and figures: candidate prior/range changes and visual
  summaries. Review scientifically; do not treat proposals as automatic updates.

By default “near-best” means objective within 60 of the best (`--dlnl 60`).
The script compares the near-best 5–95% spread with the prior SD and labels
parameters constrained/weak/unconstrained using fixed heuristic thresholds.
These are **optimizer evaluations**, not independent posterior draws or
confidence/credible intervals. Their distribution depends on the optimizer,
trajectory, objective scale and threshold. A large shift can indicate useful
information, model compensation, a strong target weight or an inappropriate
prior; a narrow set can also reflect optimizer convergence. Investigate
parameters near bounds and correlated/tied parameters before narrowing priors.

### Practical acceptance checklist

- **Run health:** enough successful evaluations, low/explained failures, and
  consistent results across independent optimizations; check generation logs.
- **Fit:** inspect individual target gains and time series, not just the
  weighted total. Look for deterioration in a station or important class.
- **Ecology:** inspect group stocks and shares, seasonal succession, nutrients,
  light, toxin, food web and longer-spin-up drift; shares alone can hide a
  collapsed bloom.
- **Parameters:** compare best and near-best values with priors, bounds and
  literature; check tied values, correlations, sensitivity and plausibility.
- **Validation:** use withheld observations, other stations or years where
  possible. A target partly used in forcing/relaxation is not independent
  validation.
- **Comparisons:** variants must use comparable observations, objective,
  weights, prior definitions and spin-up. A larger score across different
  objectives is not by itself evidence that one model is better.

The [screening guide](SCREENING_GUIDE.md) covers the earlier choice of
parameters and detailed diagnostic definitions; the
[repository README](../README.md) records variant-specific history and cluster
usage.
