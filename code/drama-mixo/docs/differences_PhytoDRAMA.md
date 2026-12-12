# Differences between `mixoplankton.F90` and `DRAMA_primary_producer.F90`

This log compares `drama_mixo/mixoplankton` (this repository) with the
PhytoDRAMA implementation in the Lake Erie ERSEM code
(`git_phase4/src/DRAMA_primary_producer.F90`, version of 2026-11-17 with the
2026-11-30 bug fixes for high-T mortality and salinity regulation).
**Update it in the same commit as any change to either file that adds,
removes or alters a difference**, and add an entry to the change history at
the bottom.

Status key: **missing** = in PhytoDRAMA but not here; **different** = in both,
but formulated or routed differently; **extra** = here only; **aligned** = was
different, now the same.

## 1. Processes missing from mixoplankton

| Process | PhytoDRAMA switch / variables | Notes |
|---|---|---|
| Dissolved free amino acids (DFAA) | `use_DFAA`; `AAuK`, `KtAA`, `AANC`, … | Uptake and leakage of DFAA. Osmotrophy here is R1 only. |
| N₂ fixation | `use_N2fix`, `use_internal_N2up`; state `X` | Nitrogenase, O₂ inhibition, `redcoN2f` respiration cost. |
| Allelopath production | `use_allelop`; state `alloc`; `Xalloc` | Synthesis (driven by N/P stress), leakage, and the `total_alloc_in_pp` aggregate. The mixoplankton only *reads* prey allelopath content, to avoid noxious prey. |
| ERSEM-type P–E curve | `PS_type = 1` | Only the DRAMA PS_z_avg response (`PS_type = 2`) is coded. |
| CO₂ enhancement of photosynthesis | `cenh`; atmospheric pCO₂ | |
| Daily-mean PAR | `temporal_mean` dependency, `PSpot`, `PAR_dmean` | It doesn't affect growth in PhytoDRAMA either (GCu uses `GCu_f = UmOp`). |
| Temperature-dependent P quota | `PCoptT`, `KQPT` | Fixed `PCopt`, `KQP` are used everywhere. This avoids the P-conservation problem in code review item 1.4. |
| Iron placeholder | constituent `f` | It does nothing in PhytoDRAMA unless iron is enabled. |
| Diagnostics | `fPI…` budget fluxes, `NH4Qv`, `AfNH4`, `APNH4`, `PQv`, `test1-6`, `Cu`, … | Only a smaller set is output here. |

## 2. Processes formulated or routed differently

| Item | PhytoDRAMA | mixoplankton | Reason |
|---|---|---|---|
| Release of N above `NCm` | to R1n (DON), rate `/onedayX` | to NH₄, rate `rreg` (default 1 d⁻¹) | DRAMA v4 Fig. 4.1 has regeneration to DIN and DIP. The rate is a parameter. |
| Release of P above `PCm` | to R1p (DOP) | to PO₄ (rate `rreg`) | as above |
| C voided when quotas are too low | only when N:C < NCo | when N:C < NCo **or** P:C < PCo, taken from CC and MC in proportion | PhytoDRAMA notes "Does P not matter?" |
| DOC uptake (osmotrophy) | C only (R1n, R1p not taken up) | C plus N and P at the R1 N:C and P:C (`DOMupNP: true`, default); C only with `DOMupNP: false` | Mass conservation, and the code comment "NEEDS CONSIDERING R1n and R1p". **Caution (2026-12-01):** DOC affinity rises with N:C above NCopt, so N-rich DOM gives a positive feedback (N:C to 0.49 > NCm 0.30 in 0-D; P4 3.4× PhytoDRAMA at WE12). Use `DOMupNP: false` for phototrophs until the uptake is regulated (testcases/lake_erie_P4/README.md) |
| DOC uptake potential | `UmT·RelUmDOC·(1 + CR + AR·NCopt)` | `UmT·RelUmDOC·(1 + CR)` | ZooDRAMA form. About 25 % lower potential here with v26 P4 values (AR 1.5, NCopt 0.23); small effect in the 0-D WE12 tests |
| Basal respiration from core C | `CatRCC` only when MC ≤ MCo | split smoothly: from MC by `MCcon`, from CC by `1 − MCcon` | Avoids a switch |
| Gross C fixation needed for phototrophic growth, `GPSm` | `RelPSm·(UmT·RelUmPS·(1 + NCopt·(redco + redcoN2f + AR)) + BR)`. `redcoN2f` is only read when `use_N2fix`, so it is uninitialised otherwise. | same, without `redcoN2f` | No N₂ fixation here. This is a latent bug in PhytoDRAMA. |
| Si uptake saturation term | `(1 − SiC/SiCm)^HSi` (NaN if SiC > SiCm) | `max(0, 1 − SiC/SiCm)^HSi` | Robustness |
| Name of the particulate fraction of mortality | `diss_frac` (but it is the particulate fraction) | `part_frac` | Clearer name; same meaning and default (0.5) |
| DOC affinity quotient `DOCQt` at exactly NC = NCopt | `DOCQt = 0` (falls to the `else` branch) | `DOCQt = 1` | Edge case only. PhytoDRAMA has a discontinuity there. |
| CC→MC transfers when `c` < 0 | `C_syn = c·GCu` (with background), `Crecy = UmT·cP·(1−MCcon)` | both use `max(c, 0)` | With `c` slightly negative after an overshoot, the two fluxes grow without bound in opposite directions (seen in the Tilman testcase) |
| `betaSi` default | 2 (Fortran) | 0.4, as in the PhytoDRAMA spreadsheet | With 2, P-limited diatoms take up too little Si and fall to Si:C = SiCo (Tilman testcase). Lake Erie yaml already sets 0.4. |
| Vertical-movement defaults | `ASm` 10, `ASH` 0, `ASK` 5 (a constant 10 m d⁻¹ if not set) | `use_vertical_movement` off; `ASm` 0, `ASH` 5, `ASK` 0.5 | Same formula; safer defaults. Set `use_vertical_movement: true` and the PhytoDRAMA values to reproduce it |
| Default parameter values | microcystis-type, e.g. `Um=0.35`, `Topt=32`, `Tlow=20`, `Ea=0.5`, `EH=5`, `EL=-5`, `pHopt=8`, `pHmin=6`, `pHmax=10`, `pHK=0.1`, `PCopt=0.004`, `DthCCu=0.05`, `DthpH=0.05` | protist/ZooDRAMA-type, e.g. `Um=1.0`, `Topt=20`, `Tlow=12`, `Ea=0.7`, `EH=10`, `EL=-10`, `pHopt=8.4`, `pHmin=6.6`, `pHmax=11`, `pHK=0.5`, `PCopt=0.02`, `DthCCu=0.1`, `DthpH=2` | Set them explicitly in fabm.yaml for each group |

## 3. Processes only in mixoplankton

| Process | Notes |
|---|---|
| Phagotrophy | Capture-rate indices `CRi_p`, satiation control `PreduK_p`/`PreduH_p`, noxious-prey inhibition, assimilation efficiency controlled by satiation and food stoichiometry, voiding to RP, SDA losses (from `drama_metazoa`, with variable C:N:P). |
| Internal reuse of SDA-regenerated NH₄ and PO₄ | Used before external uptake, up to the uptake potential (DRAMA v4 Fig. 4.1). |
| Light-dependent phagotrophy (optional) | `phagoE_dep`, `phagoE_K`, `phagoE_H`: feeding scaled by a Hill function of the 1-day mean PAR (FABM `temporal_mean`, as `PAR_dmean` in PhytoDRAMA). Not in DRAMA; off by default. |
| N/P-triggered feeding (optional) | `predNP`: the satiation signal for predation becomes `min(RelMC, 1 − predNP·(1 − min(RelN, RelP)))`, so N or P stress de-represses feeding. Off by default (C status only, as in DRAMA). |
| Trophic-type switch | `trophic_type` (Mitra et al. 2016). Without phototrophy (type 0) there are no `psapp`/`chl` states and no DIN/DIP uptake. |

## 4. Aligned (previously different)

| Item | Since |
|---|---|
| Mortality routing: dead CC+MC C split `part_frac` to RPc / rest to R2c; dead photosystem C to R2c; dead N and P split `part_frac` to RP / rest to R1; dead Si to RPs | 5745a11 |
| High-temperature mortality clamped: `max(0, 1 − Treg)**DthTH`. PhytoDRAMA already set `TK`/`TKopt`; the clamp prevents a NaN when Treg slightly exceeds 1 just above Topt (seen at Topt + 0.001 °C). | PhytoDRAMA fix 2026-11-30 |
| Salinity regulation uses salinity (`Sal`); PhytoDRAMA passed cellular Si `S` (code review 1.2) | PhytoDRAMA fix 2026-11-30 |
| Si status: `SiCu = min(1, VSi/(UmT·SiCo))` as in the PhytoDRAMA spreadsheet; the Fortran condition `SiCu = 0` when Si:C ≤ SiCo removed from PhytoDRAMA (it made DthSiCu mortality jump on and off) | PhytoDRAMA fix 2026-11-30 |
| `VSi = 0` without silicate (PhytoDRAMA used its maximum, so SiCu = 1 with no silicate) | PhytoDRAMA fix 2026-11-30 |
| Health index for pH and salinity tolerance (phototrophic types): `Hlth = min(NCu, PCu, SiCu, max(CCu, Chlth))` (was `CCu` only, which shut down C fixation at night in the Fig. 7.4 testcase) | PhytoDRAMA form adopted 2026-11-30 |
| N- and P-status mortality: `DthNCu·(1−NCu)^DthNCuH`, `DthPCu·(1−PCu)^DthPCuH` in the max (default 0.05 d⁻¹ for phototrophic types; 0 for protozooplankton, as DRAMA_zooplankton) | 2026-11-30 |
| Vertical movement: N-status buoyancy `ASm·2·(sig_up(NCu,ASK,ASH) − 0.5)`, threshold total C > 1.1, sinking only with Si; deposition through ERSEM pelagic_base (`use_vertical_movement`) | 2026-11-30 (identical velocities to PhytoDRAMA checked for N:C 0.03–0.30) |
| Basal mortality `Dtho + max(enhanced terms)`; PhytoDRAMA had `Dtho` also inside the max (applied twice) | PhytoDRAMA fix 2026-11-30 |
| Silicate dynamics (`use_Si`): VSi, SiCu, upSiCon, Si uptake, SiCu-linked mortality, NPSiCu/NSiCu in growth, photosystem, Chl and DOC leak | 5745a11 (`betaSi` default and SiCm clipping still differ, section 2) |

## Change history

| Date | Commit | Change |
|---|---|---|
| 2026-11-30 | 6648d7a | Protozooplankton only: no phototrophy, Si, DFAA, N₂ fixation or allelopath production. Excess N/P to NH₄/PO₄; C voiding on N or P; DOC uptake with N, P; dead material to RP/R1. |
| 2026-11-30 | 7b235c6 | Constitutive mixoplankton: phototrophy aligned with PhytoDRAMA (PMC, Chl, PS_z_avg, DIN/DIP uptake, anabolic respiration, C-fixation DOC leak). Differences: no `redcoN2f` in GPSm, SDA-nutrient reuse, fixed PCopt. |
| 2026-11-30 | 5745a11 | Added `use_Si` (aligned, plus the VSi = 0 and clipping differences). Mortality routing aligned with PhytoDRAMA (`part_frac` default 0.5, R2c coupling). |
| 2026-11-30 | be97e5b | Created this log. |
| 2026-11-30 | 0a1f00e | Fixed in PhytoDRAMA (`git_phase4`): Sreg now uses `Sal`, and high-T mortality is clamped. Both rows moved to "aligned". |
| 2026-11-30 | 36ebe29 | Added optional light-dependent phagotrophy (section 3; no change to the PhytoDRAMA comparison). |
| 2026-11-30 | 5488b50 | Added optional N/P-triggered feeding `predNP` (section 3; no change to the PhytoDRAMA comparison). |
| 2026-11-30 | 114738e | Clipped `C_syn` and `Crecy` at `c` ≥ 0 (section 2). Tilman 1977 testcase found the PhytoDRAMA Si-quota issue (README of that testcase); not changed yet. |
| 2026-11-30 | bec0a16 | `betaSi` default 2 → 0.4 (spreadsheet); optional `SiQ_control` (section 2). |
| 2026-11-30 | 8702d09 | `SiQ_control` reduced to `SiCu_nostep` (spreadsheet Si status only); quota-driven Si uptake (`KiSi`, `HiSi`) and C voiding below SiCo removed. |
| 2026-11-30 | bf5239a | Fixed in PhytoDRAMA (`git_phase4`): Si status without the step at SiCo, VSi = 0 without silicate (spreadsheet form). Mixoplankton uses the same form; `SiCu_nostep` option removed. Both rows moved to "aligned". |
| 2026-11-30 | 5da91e8 | Health index of PhytoDRAMA adopted for phototrophic types (moved from "missing" to "aligned"). DRAMA v4 Fig. 7.4 testcase. |
| 2026-11-30 | 6bc5544 | Added N/P-status mortality and optional vertical movement (both rows to "aligned"); basal-mortality and vertical-movement-default differences added to section 2. |
| 2026-11-30 | 8a583aa | Fixed in PhytoDRAMA (`git_phase4`): `Dtho` no longer inside the max (basal mortality was applied twice). Row moved to "aligned". |
| 2026-12-01 | 848e6b2 | Optional `DOMupNP` (default true: unchanged). DOC-uptake rows updated (positive feedback with N-rich DOM; AR term in the uptake potential). WE12 seasonal and DOM-pulse testcase `lake_erie_P4/run_P4_seasons.py`. |
| 2026-12-12 | (l4-e1-parsac) | Non-constitutive types (trophic_type 2, 3): kleptoplast retention, `k_syn`, `kDth`, `kk` capacity, `ncm_nut`. Health index for NCM = max(CCu, phototroph index); N/P-status mortality default 0 for NCM. No change for trophic_type 0 and 1. |
