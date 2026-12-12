# ersem-drama-mixoplankton

DRAMA protist plankton (mixoplankton) for FABM, built as a separate FABM
institute (`drama_mixo`) on top of the Lake Erie ERSEM/DRAMA code. The ERSEM
repository itself is not modified.

The model follows the DRAMA concept (Flynn & Mitra, DRAMA v4,
doi:10.5281/zenodo.7848329) and the protist functional types of
Mitra et al. (2016, Protist 167:106-120). One model, `drama_mixo/mixoplankton`,
has a `trophic_type` switch:

| trophic_type | functional type | trophic modes | status |
|---|---|---|---|
| 0 | protozooplankton | osmotrophy + phagotrophy | **implemented** |
| 1 | constitutive mixoplankton (CM) | + innate phototrophy | **implemented** |
| 2 | generalist NCM (GNCM) | + acquired phototrophy (kleptoplasts from any prey) | **implemented** (2026-12-12, testing) |
| 3 | plastidic specialist NCM (pSNCM) | + acquired phototrophy (special prey, plastid maintenance) | **implemented** (2026-12-12, testing) |
| 4 | endosymbiotic specialist NCM (eSNCM) | | stops with an error |

Differences from `DRAMA_primary_producer` (PhytoDRAMA) are logged in
[`docs/differences_PhytoDRAMA.md`](docs/differences_PhytoDRAMA.md). Update that
log in the same commit as any change that adds, removes or alters a difference.

## Build

Use it alongside ERSEM (the DRAMA branch, which provides `ersem_shared`,
`ersem_pelagic_base` and `ersem_drama_utils`):

```
cmake <fabm or host>/... \
  -DFABM_INSTITUTES="ersem;drama_mixo" \
  -DFABM_ERSEM_BASE=<path to ERSEM (git_phase4)> \
  -DFABM_DRAMA_MIXO_BASE=<path to this repository>
```

In `fabm.yaml`: `model: drama_mixo/mixoplankton`. See
`testcases/fabm_protozoo_0d.yaml` for a full instance with every coupling.
All types need `R2c` (semi-labile DOC, the destination of dead C). Phototrophic
types also need `N3n`, and `use_Si: true` needs `N5s`.

## Protozooplankton (trophic_type 0)

State variables: `c` (core C, CC) and `metc` (metabolite C, MC) in mg C/m3;
`n` and `p` (organism N, P) in mmol/m3. C:N:P varies, which the
phototrophic types will need.

- **C status:** RelMC = (MC:C − MCo)/(MCopt − MCo), clipped to 0–1. It sets
  the satiation controls on predation (`predCon_p`), osmotrophy and assimilation
  efficiency, and the C status `CCu` for growth.
- **Growth:** C moves from MC to CC at `UmT·min(pHreg,Sreg)·CCu·min(NCu,PCu)`.
  NCu and PCu use the normalised quota curves (NCo/NCopt, PCo/PCopt).
- **Phagotrophy:** capture-rate indices `CRi_p` (as `swCI=0` in
  `drama_metazoa`), repressed by satiation and by noxious (allelopath-rich)
  prey. Assimilation efficiency falls with satiation and with prey N:C or P:C
  below the optimum. Voided material goes to RP. A fraction `SDA` of the
  digested C, N and P is lost as CO2, NH4 and PO4, and the rest enters MC, n
  and p. Prey Si goes to RPs.
- **N/P-triggered feeding (optional, `predNP`):** by default only C status
  (RelMC) represses feeding, as in DRAMA. With `predNP` > 0 the satiation signal
  is `Sfeed = min(RelMC, 1 − predNP·(1 − min(RelN, RelP)))`, where
  RelN = (N:C − NCo)/(NCopt − NCo) and RelP likewise, clipped to 0–1. A
  C-replete but N- or P-limited cell then keeps feeding to obtain prey N and P.
  `predNP = 1` lets the most limiting of C, N and P set feeding. Diagnostic:
  `Sfeed`. Default 0 (off).
- **Osmotrophy:** uptake of R1 uses the DOC equations of
  `DRAMA_primary_producer`. N and P are taken up with the R1 N:C and P:C.
- **Respiration:** basal respiration `CR·UmT` comes from MC while MC is
  available (`MCcon`), otherwise from CC. CC is recycled into MC as MC runs out.
- **Stoichiometric regulation:** N above NCm and P above PCm are regenerated
  as NH4 and PO4 (relaxation rate `rreg`). C that N or P cannot support
  (N:C<NCo or P:C<PCo) is voided to R1c, and MC above MCopt leaks to R1c.
- **Health index** (narrows the pH and salinity tolerance curves): `CCu` for
  protozooplankton, as `DRAMA_zooplankton`; `min(NCu, PCu, SiCu, max(CCu,
  Chlth))` for phototrophic types, as `DRAMA_primary_producer` (diagnostic
  `Hlth`).
- **Mortality:** background rate plus the largest of the C-status, N-status,
  P-status, pH, salinity, high-temperature and (with `use_Si`) Si-status terms.
  The N- and P-status terms (`DthNCu`, `DthPCu`, as `DRAMA_primary_producer`)
  default to 0.05 d⁻¹ for phototrophic types and 0 for protozooplankton
  (`DRAMA_zooplankton` has none). Dead
  material is routed as in `DRAMA_primary_producer`:
  - CC and MC carbon: fraction `part_frac` (`diss_frac` in PhytoDRAMA,
    default 0.5) to RPc, the rest to R2c (semi-labile DOC).
  - Photosystem carbon: all to R2c.
  - N and P: `part_frac` to RP, the rest to R1.
  - Si: to RPs.

## Vertical movement (`use_vertical_movement`, all types)

Off by default (no sinking, no deposition). When on, the organism rises or
sinks with N status as in `DRAMA_primary_producer`:
`w = ASm·2·(sig_up(NCu, ASK, ASH) − 0.5)` m d⁻¹ (positive = sinking) for total
C above 1.1 mg C m⁻³; with `use_Si` only sinking is allowed. `ASH` is the
exponent and `ASK` the NCu of neutral buoyancy, as in the PhytoDRAMA code.
Deposition to the benthos is configured as for other ERSEM particles
(`ndeposition`, `qx*`, `deposition_target*`). Diagnostic `AS` (positive
upwards). The defaults (`ASm` 0, `ASH` 5, `ASK` 0.5) differ from PhytoDRAMA's
(10, 0, 5), which give a constant 10 m d⁻¹.

## Constitutive mixoplankton (trophic_type 1)

The CM adds the phototrophy of `DRAMA_primary_producer` to the protozooplankton
code. It needs two extra state variables: `psapp` (photosystem/RuBisCO C, PMC,
in mg C/m3, counted in total C) and `chl` (mg Chl/m3). It also needs couplings
for `N3n` and PAR.

- **Photosystems:** PMC sets Pmax. Its synthesis is repressed as RelMC rises
  (`RubuK`, `RubuH`), and it is degraded under N stress.
- **Photosynthesis:** DRAMA PS_z_avg light response with photoinhibition and
  DIC limitation. Chl:C photoacclimates between `ChlCo` and `ChlCm`.
- **Nutrient uptake:** NH4, NO3 and DIP use the DRAMA (de)repression
  controls (`get_uptakeNut`; NO3 is used only at lower N:C). There is an
  anabolic respiration cost for NO3 reduction and N assimilation.
- **Internal recycling:** NH4 and PO4 regenerated through SDA during
  digestion are re-used internally first, up to the uptake potential. Only
  the balance is released (DRAMA v4 Fig. 4.1).
- **DOC leak:** a fraction of C fixation leaks as DOC (`DOClko`–`DOClkm`),
  larger at poor N and P status.
- **Phototrophy vs phagotrophy:** both are repressed by RelMC.
  `RubuK`/`RubuH` controls photosystem synthesis and `PreduK_p`/`PreduH_p`
  controls predation. Equal K (0.4) gives them the same priority. A larger K
  for one mode (e.g. 0.8) means that mode is used only when C status is lower,
  e.g. feeding as a back-up to phototrophy (DRAMA v4 Fig. 4.7).
- **Optional light-dependent feeding** (`phagoE_dep`, `phagoE_K`, `phagoE_H`;
  off by default). This is not part of DRAMA. Feeding is also scaled by
  `1 − phagoE_dep + phagoE_dep·PARm^H/(PARm^H + K^H)`, where PARm is the
  1-day running mean PAR (FABM `temporal_mean`). An obligately phototrophic
  mixotroph then keeps feeding at night but stops after about a day of
  darkness (e.g. *Dinobryon cylindricum*, Caron et al. 1993). The host must
  supply time (pyfabm: `getRates(t=...)`).

Example: `testcases/fabm_cm_0d.yaml`.

## Non-constitutive mixoplankton (trophic_type 2 GNCM, 3 pSNCM)

Kleptoplasty in DRAMA terms, translated from Leles et al. (2018, J Plankton Res; `su_mixo`, which kept stolen
chlorophyll in the food vacuole with a fixed photosynthetic rate). NCM types use the CM state variables `psapp`
and `chl`, but these hold plastids taken from prey:

- **Retention:** for each prey with `kret_p<i>` > 0 a fraction `kret_p<i>` of the ingested prey photosystem C
  (`psapp`) and Chl is kept, times `max(0, 1 - Chl:C/ChlCm)` so that retention stops when the cell is full.
  The prey must be a `drama_primary_producer` or a phototrophic `drama_mixo` instance (coupled to its `psapp`
  and `Chl`). Retained photosystem C bypasses digestion; prey N and P are digested in full. Diagnostics
  `retPS`, `retChl`, `retPSspec`.
- **Synthesis:** the CM synthesis of PMC and Chl times `k_syn` (default 0 for GNCM, 0.2 for pSNCM). With
  `syn_mem` > 0 (pSNCM default 10 d) synthesis also needs a capacity acquired with prey (the kleptokaryon of
  *Mesodinium*): state variable `kk` (mg C m-3, an index outside the C budget) gains the retained photosystem C,
  is lost at `1/syn_mem` and diluted by growth; `k_syn` is scaled by `f_syn = (kk:C)/(kk:C + synK)`.
- **Loss:** kleptoplast PMC and Chl are lost at `kDth` d-1 (times the RuBisCO Q10 factor; default 0.5 GNCM,
  0.05 pSNCM). Lost PMC goes to MC (fraction `f_rec`, default 0.5) and R2c. Diagnostic `klossPS`.
- **Photosynthesis:** as the CM (PMC sets PSmax, Chl:C the light response). A GNCM without plastids is a
  protozooplankter.
- **Inorganic nutrients:** `ncm_nut` 0 none (GNCM default), 1 NH4 and DIP, 2 also NO3 (pSNCM default), scaled
  by the plastid status `PlastCon = min(1, PMC/PMCopt)`.
- **Health index:** the larger of CCu (protozooplankton) and the phototroph index; N- and P-status mortality
  default to 0 as for protozooplankton.

Testbeds: `testcases/ncm/` (`fabm_gncm_0d.yaml`, `fabm_gncm_noklepto_0d.yaml`, `fabm_psncm_0d.yaml`,
`run_ncm.py`: light, dark and prey-removal scenarios with C, N, P conservation). See `testcases/ncm/README.md`.

## Silicate option (`use_Si`, e.g. mixotrophic diatoms)

`use_Si: true` adds the state variable `s` (organism Si, mmol Si/m3) and a
coupling to `N5s`. It works with any trophic type and follows
`DRAMA_primary_producer`:

- **Si status (SiCu):** `min(1, VSi/(UmT·SiCo))`, set by the potential Si
  transport rate `VSi` (limited by silicate with half-saturation `KtSi`; 0
  without silicate), as in the PhytoDRAMA spreadsheet. There is no step at
  Si:C = `SiCo` (removed from `DRAMA_primary_producer` on 2026-11-30).
- **Effect on growth:** SiCu joins N and P status
  (`NPSiCu = min(NCu, PCu, SiCu)`). That combined limit controls growth,
  photosystem and Chl synthesis, and the C-fixation DOC leak. Photosystem and
  Chl degradation use `min(NCu, SiCu)`.
- **Uptake:** when Si is not the limiting nutrient, uptake follows relative
  growth (`(GCu/UmT)^betaSi`). Uptake is repressed as Si:C approaches `SiCm`.
- **Mortality and recycling:** Si-status mortality (`DthSiCu`, `DthSiCuH`).
  Dead Si goes to RPs, and Si in ingested prey goes straight to RPs.

- **Defaults:** `betaSi` is 0.4, as in the PhytoDRAMA spreadsheet (the
  PhytoDRAMA Fortran default is 2, which makes Si uptake too small for
  P- or N-limited cells; see `testcases/tilman1977/README.md`).

One small difference from PhytoDRAMA:

- The `(1 − SiC/SiCm)` term is clipped at 0 to avoid NaN if Si:C exceeds
  `SiCm`.

Example: `testcases/fabm_cm_diatom_0d.yaml`.

Not included yet: DFAA uptake/leak, N2 fixation, allelopath production and
the temperature-dependent P quota (PCoptT) of PhytoDRAMA; eSNCM
(endosymbionts), encounter-based capture (swCI=2), cannibalism,
motility-based encounter, and cell size/division.

## Testing

`testcases/run_0d.py` runs the 0-D testbeds with pyfabm (built with the same
institutes) and reports total C, N and P. Examples:

```
python run_0d.py fabm_protozoo_0d.yaml 30 20
python run_0d.py fabm_cm_0d.yaml 30 20 --par 60                 # constant light
python run_0d.py fabm_cm_0d.yaml 15 20 --par 60 --daylength 12  # 12:12 L:D
python run_0d.py fabm_cm_0d.yaml 15 20 --par 60 --prey-off      # no prey
python run_0d.py fabm_cm_0d.yaml 15 20 --par 0                  # dark: heterotrophy only
python run_0d.py fabm_cm_diatom_0d.yaml 20 20 --par 60          # mixotrophic diatom
```

Literature testcases (qualitative behaviour):

- `testcases/rothhaupt1997/`: nutrient release and uptake by a mixotrophic
  (*Ochromonas*) vs a heterotrophic (*Spumella*) flagellate in light and dark,
  and stimulation of P-limited *Scenedesmus* (Rothhaupt 1997). 6 of 7
  criteria pass. See its README for the SRP criterion and its sensitivity to
  bacterial P:C.
  Experiment 3 (*Cryptomonas* in P-limited chemostats with growing ERSEM
  bacteria, Lake Erie P4 parameters) is in `run_rothhaupt1997_exp3.py`: 4 of 4
  criteria pass (control declines, both grazers help *Cryptomonas*, *Spumella*
  most), with assumptions on the bacterial N and C supply listed there.
- `testcases/dinobryon/`: Bird & Kalff (1987) vs Caron et al. (1993). The
  phago-dominant parameterisation reproduces Bird & Kalff (3/3). With the
  light-dependent feeding option, Caron's obligately phototrophic
  *D. cylindricum* is reproduced for 4 of 6 criteria (1 of 6 without it).
  See the README for the remaining low-light and nutrient-driven feeding
  issues.
- `testcases/tilman1977/`: Si:P competition between *Asterionella* and
  *Cyclotella* in a chemostat (Tilman 1977), with `use_Si` diatoms. 5 of 5
  criteria pass: *Asterionella* wins at high Si:P, *Cyclotella* at low Si:P,
  and they coexist in between (a narrower range than Tilman's). The README
  explains why `betaSi` now defaults to 0.4 (PhytoDRAMA spreadsheet). The testbed supports
  chemostat dilution (`run(..., dilution=, inflow=)`).
- `testcases/drama_fig74/`: constitutive mixoplankton batch culture after
  DRAMA v4 Fig. 7.4 (low prey, light:dark cycle, self-shading). 7 of 7
  criteria pass: prey eaten first, NH₄ before NO₃, Chl:C and RuBisCO rise
  with self-shading and fall after DIN exhaustion, near-linear growth, DOC
  release. The testbed supports self-shading (`run(..., shading=)`).
- `testcases/np_feeding/`: check of `predNP`. A P-limited CM with P-rich
  bacteria feeds ~8x more, grows faster (0.23 → 0.34 d-1) and keeps a higher
  P:C with `predNP = 1`; in P-replete medium `predNP` has no effect (3/3).
  This is the "low bacterivory supports phototrophy" behaviour of Mitra &
  Flynn (2023). `predNP` does not change the Rothhaupt or Dinobryon results,
  because the cells there are C-limited rather than N/P-limited when prey is
  available.

Lake Erie application:

- `testcases/lake_erie_P4/`: Lake Erie cryptophytes (P4 of
  `fabm_ersem3_lakeerie_base_v26.yaml`) as PhytoDRAMA vs as a bacterivorous
  constitutive mixoplankton. With no prey the two match within 0.01 d⁻¹; with
  bacteria in a P-limited chemostat the mixoplankton P4 gains ~50 % biomass.
  The full Lake Erie configuration with this P4 is kept outside this
  repository (`phaseIV/claude/P4_mixo/`).

Shared helpers for these testcases are in `testcases/lib/drama0d.py`.

In every run, total C, N, P and Si stay constant to machine precision (relative
change ~1e-14 or smaller). This includes a `drama_metazoa` grazer feeding on
the protozooplankton.

What the CM testbed shows:

- With light, the CM blooms until DIP runs out. Its P:C then falls to `PCo`,
  photosynthesis and Chl:C decline, and the C it can't use leaks as DOC.
- With prey present, early growth is faster than with prey removed, and feeding
  becomes the main C source again as C status drops late in the run.
- In the dark it survives on prey and DOC until the prey run out.
- The bloom drives the pH to about 9.8 (DIC drawdown at low salinity). With
  the default `pHopt=8.4` and `DthpH=2`, pH-linked mortality then causes the
  decline. This is the bloom–pH feedback studied by Flynn & Mitra (2023).
  Set `pHopt`/`pHmax`/`DthpH` for Lake Erie groups.

With the default 5 mmol Si m⁻³ the diatom is P-limited, as the CM is. With
0.5 mmol Si m⁻³, silicate runs out around day 5. SiCu then drops to about
0.06, and the PhytoDRAMA default `DthSiCu = 4 d⁻¹` crashes the population
within about 2 days. Feeding can't make up for a lack of Si.

The test script integrates with RK45. LSODA was very slow once nutrients were
exhausted.

Note: with the DRAMA temperature curve, `Topt` is close to the upper thermal
limit. With Topt=20 and the default EH, 25 °C is lethal. Set `Topt` and
`Tlow` for the group being modelled.
