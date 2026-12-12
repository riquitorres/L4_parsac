# Non-constitutive mixoplankton: 0-D tests (2026-12-12)

`run_ncm.py <yaml>` runs three scenarios per testbed at 18 °C, 15 days, 12:12 light:dark with daytime PAR 80 W m⁻²:
`light` (prey present), `dark` (prey present, no light) and `prey_off` (light, all prey removed on day 4). It checks
conservation of total C, N and P and prints daily predator C, PMC (photosystem C : C), Chl:C, the phototrophic share
of C acquisition (`fphot`), retained prey photosystem C (`retPS`), gross C fixation and `f_syn`. A fresh model is made
per scenario. Closed 0-D boxes: prey and nutrients run out, so late declines are starvation, not a model fault.

| Testbed | Predator | Prey |
| --- | --- | --- |
| `fabm_gncm_0d.yaml` | GNCM (*Strombidium*-like): `kret_p2` 0.3, `k_syn` 0, `kDth` 0.5 d⁻¹, `ncm_nut` 0 | static bacteria-like B1 (no plastids), growing alga P2 |
| `fabm_gncm_noklepto_0d.yaml` | the same with `kret_p2` 0 (control) | as above |
| `fabm_psncm_0d.yaml` | pSNCM (*Mesodinium rubrum*-like): `kret_p1` 0.8, `k_syn` 0.2, `syn_mem` 10 d, `kDth` 0.05 d⁻¹, `ncm_nut` 2 | growing cryptophyte P3 |

Prey algae are `drama_mixo` trophic_type 1 instances without prey or osmotrophy (they have `psapp` and `Chl`).

## Results (first build)

Conservation: relative change of total C, N and P below 2×10⁻¹⁴ in all scenarios.

| Scenario | GNCM | GNCM, no kleptoplasty | pSNCM |
| --- | --- | --- | --- |
| light: predator C on day 5 (start 19.7) | 91.9 | 71.3 | 136.9 |
| light: peak predator C (day) | 122.3 (8) | 113.1 (10) | 681.8 (15, still growing slowly) |
| light: phototrophic share of C acquisition, day 5 | 0.53 | 0.00 | 0.94 |
| light: predator C on day 15 | 87.8 | 1.4 | 681.8 |
| dark: peak predator C | 63.8 (day 7), then starvation | | 21.1 (day 2), then dies by day 4 |
| prey_off: predator C on days 4 → 15 | 66.5 → 52.0 | 51.7 → 0.04 | 84.3 → 278.5 |
| prey_off: PMC day 4 → 8 | 0.029 → 0.004 | | 0.106 → 0.083 |
| prey_off: kleptoplast loss rate, days 4-6 | 0.55 d⁻¹ (`kDth`·Q10 = 0.44) | | net gain from synthesis (`f_syn` 0.78 on day 4, 0.51 on day 8) |

Kleptoplasty speeds GNCM growth and keeps it alive about a week longer once prey are gone; its plastids are lost
within about 4 days. The pSNCM is light-dependent (it dies in the dark), and after prey removal it keeps
photosynthesising and growing while its acquired synthesis capacity (`kk`) is diluted, with growth slowing from
0.20 to 0.07 d⁻¹ over 11 days. Parameter values are placeholders; literature retention times and growth without
prey are still to be collected for the comparison.

Build history while testing: the CM health index (min(NCu, PCu, max(CCu, Chlth))) made a plastid-poor cell feeding on
N-rich prey lose all pH tolerance; CCu alone stopped C fixation after a night-time drop in C status. NCM types now use
the larger of the two. A FABM temporal mean for the synthesis memory returned its missing value for the first
`syn_mem` days and did not update in pyfabm, so the memory is the state variable `kk`.
