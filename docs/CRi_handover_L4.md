# CRi and grazing parameters: handover from Lake Erie to L4/E1

Written 17 December 2026, from the `lake-erie-parsac` repository at calibration round v32b.
Purpose: carry the zooplankton capture-rate (CRi) work and the PARSAC machinery around it across to the
Plymouth L4/E1 setup without repeating the mistakes.

**The one-line summary.** The Lake Erie CRi *values* are not transferable — they encode Lake Erie prey sizes
and a Lake Erie food web, and the calibration could not constrain them anyway. What transfers is the method:
how CRi is derived, how it is parameterised for PARSAC, how to tie clone groups, and the finding that these
parameters are weakly identifiable, which should change how many of them you let free at L4.

---

## 1. What CRi actually is

`CRi` is the **capture rate index**: one value per predator–prey couple, in ZooDRAMA_S.

- Units: `([prey-C]/[pred-C]/d)/(mg prey biomass m-3)` — a slope, not a rate. It defines the relationship
  between prey availability and capture potential (Flynn & Mitra 2016, eq. 3).
- It is a **maximum** capture rate. The realised rate is modulated down by two other things: the prey's
  chemical state or "taste" (`NxCap`, from `NxH_p*`/`NxRS_p*`) and the predator's satiation (`PredCon`, from
  `PreduK_p*`/`PreduH_p*`).
- In the FABM code it enters as `PCRiI_p = CRi_p * C_p` (`DRAMA_zooplankton.F90`, ~line 1214), i.e. capture
  potential is linear in prey carbon before the feedbacks bite.

**CRi is derived, not invented.** It comes out of the *Prey capture* sheet of `ZooDRAMA_S_config_v4.xlsx`
(the Lake Erie copy is `ZooDRAMA_S_config_v4_lakeErie.xlsx`, both in the project files) from:

- prey ESD, and the `a`/`b` coefficients for the ESD → C-biomass transform;
- predator ESD (Lake Erie: `ESD_Z` 284 µm for Z4 mesozooplankton, 124 µm for Z5 microzooplankton);
- motility flags for predator and prey;
- turbulence (0–0.003 m/s), set in the sheet's cyan cell;
- `OptCR`, the proportion of *encountered* prey actually captured and ingested by a non-satiated predator —
  typically < 0.1.

The sheet already applies the ESD→C transform, so the CRi values it emits are in C-biomass units and can be
pasted straight into the yaml. Flynn's own warning is worth repeating: **check the relative values of CRi
within and between zooplankton types against expectations**, and re-check them at different turbulence,
because turbulence is fixed at run time in ZooDRAMA_S.

> For L4 this means: open the config spreadsheet, put in L4 prey ESDs and a plausible L4 turbulence, and let
> it generate your CRi. Do not copy the Lake Erie numbers. They are reported in §3 only as a magnitude check.

---

## 2. The prey-index trap — read this before touching any `*_p<N>` parameter

Every grazing parameter is indexed by **prey slot number**, not by prey name: `CRi_p3`, `NxH_p4`,
`PreduK_p2`. The slot numbering is per predator instance and is defined **only** by the `coupling:` block in
`fabm.yaml`. It is not documented anywhere else and it is not consistent between predators.

Lake Erie v32b, verified from the yaml couplings:

| slot | Z4 (mesozooplankton) | Z5 (microzooplankton) |
|---|---|---|
| p1 | Z5 microzooplankton | P1 diatoms |
| p2 | P1 diatoms | P2 greens |
| p3 | P2 greens | P5 toxic *Microcystis* |
| p4 | P5 toxic *Microcystis* | P3 non-toxic *Microcystis* |
| p5 | P3 non-toxic *Microcystis* | B1 bacteria |
| p6 | B1 bacteria | P4 cryptophytes |
| p7 | P4 cryptophytes | — |

Note that p3–p6 mean different prey for Z4 and Z5. We mislabelled `Z5_CRi_p6` as "detritus" in a parameter
catalogue note and in a document sent out for review; it is cryptophytes. Z4 and Z5 were also swapped in one
glossary. **Always re-derive this table from the yaml couplings at the start of the work, and put it at the
top of whatever catalogue you build.** Mussels (`Y3`) have their own separate `pufood<N>` indexing — at Lake
Erie: 1 diatoms, 2 greens, 3 toxic P5, 7 non-toxic P3, 8 cryptophytes.

---

## 3. Lake Erie v32b values, for magnitude comparison only

| Z4 prey | CRi | Z5 prey | CRi |
|---|---|---|---|
| Z5 micro (p1) | 1.471e-3 | P1 diatoms (p1) | 1.068e-2 |
| P1 diatoms (p2) | 4.583e-4 | P2 greens (p2) | 6.300e-3 |
| P2 greens (p3) | 3.667e-4 | P5 toxic Mcy (p3) | 7.134e-3 |
| P5 toxic Mcy (p4) | 8.906e-4 | P3 non-tox Mcy (p4) | 5.696e-3 |
| P3 non-tox Mcy (p5) | 7.111e-4 | B1 bacteria (p5) | 5.265e-3 |
| B1 bacteria (p6) | 6.868e-4 | P4 crypto (p6) | 1.268e-2 |
| P4 crypto (p7) | 8.700e-4 | | |
| cannibalism | 4.867e-2 | cannibalism | 1.114e-1 |

The ~10× difference between Z5 and Z4 is the expected allometric result (smaller predator, higher
biomass-specific encounter), and cannibalism is an order above the cross-couples in both. If your L4
spreadsheet output does not show that same qualitative structure, suspect the ESD or turbulence inputs before
you suspect the model.

---

## 4. How CRi entered PARSAC, and what it learnt

### Catalogue schema

Parameters live in `parsac/parameters_v<NN>.csv`, generated by `tools/make_parameters_v<NN>.py` (never edited
by hand — the generator is the source of truth, and each version starts from the previous one). Columns:

`name, tier, group, mode, paths, min, max, log, prior_mean, prior_sd, variants, in_v26, note`

- `mode: value` writes the number straight to each path; `mode: factor` multiplies the yaml value.
- `paths` is `;`-separated, so **one catalogue row can drive several yaml parameters at once**. This is the
  mechanism for tying things together, and it is the most useful trick to carry over.
- `log: 1` samples the parameter logarithmically — right for CRi, which spans orders of magnitude.

Three tying patterns we used, all worth reusing:

```
Z4_CRi_dg,A,Z4,factor,Z4/CRi_p2;Z4/CRi_p3,0.5,2,1,...   # scale diatom + green capture together,
                                                        # preserving the ratio the spreadsheet derived
Mcy_graze_tox,A,Z4,factor,Z4/CRi_p4;Z5/CRi_p3,0.25,4,1,...   # one factor for both predators' capture
Mcy_graze_nontox,A,Z4,factor,Z4/CRi_p5;Z5/CRi_p4,0.25,4,1,...  # of the toxic / non-toxic clone pair
```

The `_dg` pattern is the important one: it keeps the *relative* prey preference that the config spreadsheet
derived from first principles, and lets PARSAC adjust only the overall level. That is the right division of
labour — the spreadsheet knows about sizes and encounter physics, the calibration does not.

A row retired from fitting keeps its line with `tier: X` and a note saying what replaced it, rather than being
deleted (e.g. `Z4_CRi_p5` → replaced by the linked `Mcy_*` rows). Keeps the history readable.

### What the calibration could and could not constrain

`tools/param_identifiability.py` compares the 5–95 % spread of near-best parameter sets against the allowed
range, across two independent calibrations (v31 and v32b), and classifies each parameter. Results for the
grazing block:

| parameter | v32b best | spread (share of range) | class |
|---|---|---|---|
| `Z4_CRi_dg` | 0.512 | 0.857 | **bound** (sits at its minimum) |
| `Z5_CRi_p1` (diatoms) | 1.07e-2 | 0.766 | weak |
| `Z5_CRi_p6` (crypto) | 1.27e-2 | 0.761 | weak |
| `Mcy_graze_tox` | 1.253 | 0.578 | weak |
| `Zoo_NxH_mcy` | 1.536 | 0.844 | weak |
| `Y3_pufood8` (mussel, crypto) | 0.141 | 0.854 | weak |
| `Y3_pufood1` (mussel, diatoms) | 0.320 | 0.560 | weak |

**Every grazing parameter we fitted is weakly identifiable** — the near-best sets span 56–86 % of the allowed
range, so the "best" value is close to arbitrary within that range. Overall, 34 of 40 fitted parameters came
out weak, and several that Morris screening ranked top (the bacteria parameters) were among them: **high
sensitivity does not imply identifiability**, and screening alone will mislead you about what is worth
fitting.

There are also real trade-offs between pairs, which `param_identifiability.py` reports as correlations among
near-best sets. The grazing one: `Z5_CRi_p1` vs `Z5_CRi_p6` at +0.50 — Z5's capture of diatoms and of
cryptophytes move together, i.e. the data constrain their sum far better than either alone.

> **Recommendation for L4.** Do not let individual CRi values free. Derive them in the spreadsheet, then fit
> at most one scaling factor per predator (the `_dg` pattern generalised), and only if a target actually
> responds to it. Spend the freed parameter budget on things the observations can see.

---

## 5. The satiation switch: `PreduK` / `PreduH`

These set `PredCon`, the satiation feedback that makes emergent prey preference — whether a grazer eats one
prey down to near-extinction before switching, or substitutes early.

- `PreduK_p<N>`: the satiation level (`RelMC`) at which that prey's preference curve falls away. Default 0.4.
- `PreduH_p<N>`: the sharpness of the fall. Default 8.

At Lake Erie these were **never fitted and never screened** through v32b, sitting at hand-set yaml values
(`PreduK` 0.2–0.6, `PreduH` 6–20 depending on prey). They were added to the v33 catalogue as group
`prey_switch` — 26 rows, `PreduK` 0.1–0.9 linear, `PreduH` 2–20 log — precisely because an unexamined
parameter that controls prey switching is exactly where a food-web model can hide a wrong answer.

This is a general lesson worth acting on at L4 from the start: **list every parameter that has never been
screened, before you trust the calibration.** We found the same problem independently with `pHCuH`, an
uncalibrated yaml default that turned out to govern an entire model behaviour we had been interpreting
biologically for weeks.

`NxH_p<N>` (and `NxRS_p<N>`) are the other CRi modulator — prey "noxiousness". Only relevant at L4 if you have
a toxin-producing group. Set `NxRS = 0` to switch the function off for a couple.

---

## 6. The scripts, in the order you would use them

All paths relative to the repository root.

| script | what it does |
|---|---|
| `tools/make_parameters_v<NN>.py` | builds `parsac/parameters_v<NN>.csv` from the previous version plus the round's changes. Source of truth — edit this, not the CSV. |
| `tools/apply_param_csv.py` | writes a parameter CSV into a `fabm.yaml` (used for scenario runs and variant builds) |
| `tools/run_screen_v<NN>.sh` | Morris screening over the candidate list; cost is `(n+1) x R` sets (v33: 66 parameters, R=8 → 536 sets) |
| `parsac/calibrate.py` | the DE calibration. `--targets`, `--init-from`, `--test` for a dry run |
| `parsac/targets.py` | target definitions: one entry per obs file with the model expression, plus `CLASS` / `CLASS_WEIGHTS` / `CLASS_SPREAD` |
| `tools/param_identifiability.py` | the 5–95 % spread analysis above; cross-run overlap, at-bound flags, pairwise trade-offs |
| `tools/seasonal_groups.py` | monthly surface chl by group, bloom start/end, from a `best_runs` folder |
| `tools/check_pools.py` | sanity check on carbon pool shares per group — catches formulation artefacts |
| `tools/pack_variant.sh`, `tools/sync_variant_to_cluster.sh` | bundle a variant for transfer to the cluster |

Zooplankton targets at Lake Erie, for reference (`targets.py`): `obs_zoo.dat` and `obs_clim_zoo.dat`
(column-mean Z carbon), `obs_z5_floor.dat` (a soft winter floor on Z5), and `obs_f98_z4p.dat` /
`obs_f98_z5p.dat` (zooplankton-to-phytoplankton carbon ratios). **Compare only Z4 against net-haul
observations** — Z5 is below the net mesh, so a Z4+Z5 comparison is wrong. That decision applies at L4 too if
the L4 zooplankton data are net hauls.

---

## 7. Suggested sequence at L4

1. Build the prey-slot table from the L4 `fabm.yaml` couplings. Put it at the top of the catalogue file.
2. Derive CRi in `ZooDRAMA_S_config_v4.xlsx` with L4 prey ESDs, motilities and a defensible turbulence;
   sanity-check the relative values and re-check at a second turbulence value.
3. Write `make_parameters_L4_v1.py` generating the catalogue. Start with one `_dg`-style scaling factor per
   predator rather than per-prey CRi rows.
4. Morris screen everything, **including** `PreduK`/`PreduH` and anything else that has never been examined.
5. Calibrate; then run `param_identifiability.py` over two independent runs before believing any value.
6. Re-derive, don't re-fit, anything the identifiability analysis puts in the "weak" or "bound" class.

---

## 8. Pitfalls that cost us time

- **`sbatch --export` splits on commas.** `EXTRA="--targets base,comp,light"` arrives as `--targets base`, and
  everything after the first comma is silently lost — including a following `--init-from`. We lost a whole
  calibration round to this. Pass lists with another separator (`TARGETS=a+b+c`) and have the submit script
  warn if it sees a comma.
- **Observation files must exist on the cluster, not just locally.** A missing `.dat` means that target is
  silently absent from the score, and the run looks fine.
- **Warm starts need a bounds check.** If you narrow a parameter's range between rounds, out-of-range values
  carried in from the previous population must be replaced by prior samples or the start is invalid.
- **Record which yaml produced which output folder.** A bare run can fall back to a default parameter set and
  overwrite a results folder with plausible-looking numbers from the wrong set. We now write a
  `source_yaml.txt` into every output folder.
- **Initial conditions can decide a result.** Two otherwise identical phytoplankton instances, differing only
  in the pools they inherited from a restart file, settled into two different stable states and stayed there,
  because the dilution scheme preserved the starting ratio. We spent a day attributing that to toxin. If a
  comparison between two groups matters, start them from the same pools and verify it.
- **Diagnostic whitelists drop things silently.** The 0-D lab helper kept only a fixed list of diagnostics and
  discarded the rest without a warning, producing empty columns that looked like model behaviour.

---

## 9. Files to carry over

From the project: `ZooDRAMA_S_config_v4.xlsx` (the generic config spreadsheet — use this, not the
`_lakeErie` copy), `Configuring ZooDRAMA_S_v2a.pdf` (Flynn's manual, the authority for everything in §1 and
§5), `148 Flynn Mitra 2016 Frontiers.pdf` (the CRi derivation itself, eq. 3 and figs 8–9).

From the repo: `tools/make_parameters_v33.py` as the catalogue-generator template,
`tools/param_identifiability.py` as-is, `parsac/targets.py` as a structural template.
