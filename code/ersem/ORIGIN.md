# ERSEM source (Lake Erie phase IV)

Copy of `src/` from `git@github.com:PlymouthMarineLaboratory/ersem_lake_erie.git`, branch `phase4`
(Ricardo's working copy `LakeErie/git_phase4`, 2026-12-01), **including uncommitted changes**:

- `DRAMA_primary_producer.F90`: salinity regulation uses salinity; high-T mortality clamped; Si status without
  the step at SiCo and VSi = 0 without silicate; basal mortality `Dtho` applied once
  (patches in `phaseIV/claude/DRAMA_primary_producer_*.patch`).
- `DRAMA_zooplankton.F90`, `benthic_column_dissolved_matter.F90`: local edits of 2026-11-30.

Commit these to the PML repository and replace this folder with a submodule when that is done.
