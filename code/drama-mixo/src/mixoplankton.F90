#include "fabm_driver.h"

! DRAMA protist plankton (mixoplankton framework) for FABM/ERSEM.
!
! Follows the DRAMA concept of Flynn & Mitra (DRAMA v4, sections 4-7,
! https://doi.org/10.5281/zenodo.7848329) and the protist functional-type
! classification of Mitra et al. (2016, Protist 167:106-120):
!
!   trophic_type = 0  protozooplankton (osmotrophy + phagotrophy)   <- implemented
!   trophic_type = 1  constitutive mixoplankton (CM)                 <- implemented
!                     (osmotrophy + phagotrophy + innate phototrophy)
!   trophic_type = 2  generalist non-constitutive (GNCM)             <- implemented
!   trophic_type = 3  plastidic specialist non-constitutive (pSNCM)  <- implemented
!                     (osmotrophy + phagotrophy + acquired phototrophy)
!   trophic_type = 4  endosymbiotic specialist non-constitutive      <- not yet
!
! State variables (variable C:N:P, as needed later for the mixotroph types):
!   c    core (structural) carbon, CC           mg C/m^3
!   metc metabolite carbon, MC                   mg C/m^3
!   n    organism nitrogen                       mmol N/m^3
!   p    organism phosphorus                     mmol P/m^3
! and, for phototrophic types (trophic_type 1, 2, 3):
!   psapp photosystem (RuBisCO etc.) carbon, PMC mg C/m^3  (sets Pmax)
!   chl   chlorophyll a                          mg Chl/m^3
! Total protist C = c + metc + psapp.
! Optional (use_Si, any trophic type, e.g. mixotrophic diatoms):
!   s     organism silicate                      mmol Si/m^3
! Si uptake and the Si status (SiCu) follow DRAMA_primary_producer; SiCu joins
! NCu and PCu in limiting growth, photosystem and Chl synthesis.
!
! Mortality routing follows DRAMA_primary_producer: dead C (CC, MC) goes to RP
! (fraction part_frac) and semi-labile DOC R2c (rest); dead photosystem C goes
! to R2c; dead N and P go to RP (part_frac) and R1 (rest); dead Si to RPs.
!
! Phototrophy (CM) follows DRAMA_primary_producer: PMC synthesis/degradation
! controlled by RelMC (RubuK, RubuH) and N status, Chl:C photoacclimation,
! DRAMA PS_z_avg light response, DIC limitation, and NH4, NO3, DIP uptake with
! the DRAMA (de)repression controls. SDA-regenerated NH4 and PO4 are re-used
! internally first (DRAMA v4 Fig. 4.1); only the balance goes to the water.
! The balance between phototrophy and phagotrophy is set by the RelMC
! repression curves: RubuK/RubuH for photosystem synthesis and
! PreduK_p/PreduH_p for predation (DRAMA v4 Fig. 4.7; K=0.4 similar priority,
! larger K = more repressed, i.e. only used when C status is lower).
! Non-constitutive mixoplankton (trophic_type 2, 3; kleptoplasty): psapp and chl hold
! plastids retained from prey instead of synthesised ones. A fraction kret_p<i> of the
! photosystem C and Chl of each ingested prey is retained (stopping as Chl:C -> ChlCm);
! retained photosystem C bypasses digestion (prey N and P are digested in full).
! Synthesis of PMC and Chl is the CM term times k_syn (0: GNCM; > 0: a pSNCM that
! maintains its plastids). Kleptoplasts are lost at kDth (d-1, times the RuBisCO Q10
! factor); lost PMC goes to MC (fraction f_rec) or R2c. Photosynthesis is as the CM.
! Inorganic nutrient uptake (ncm_nut: 0 none, 1 NH4 and DIP, 2 also NO3) is scaled by
! plastid status min(1, PMC/PMCopt). Mechanism from Leles et al. (2018, J Plankton Res,
! su_mixo code: steal, mFChl, DChl), recast in DRAMA terms.
! Optional light-dependent phagotrophy (phagoE_dep > 0, phototrophic types):
! predation is additionally scaled by a Hill function of the 1-day running
! mean PAR, so that an obligately phototrophic mixotroph keeps feeding at night
! but stops after ~1 d of darkness (e.g. Dinobryon cylindricum, Caron et al.
! 1993). phagoE_dep = 0 (default) keeps the DRAMA behaviour.
! Optional nutrient-triggered feeding (predNP > 0, all types): the satiation
! signal that represses predation becomes min(RelMC, 1 - predNP*(1 - RelNP)),
! where RelNP = min(RelN, RelP) are the N:C and P:C quotas normalised between
! minimum (0) and optimum (1). An N- or P-stressed cell then feeds even when
! C-replete (DRAMA v4: capture = f{C-, N-, P-status, ...}); surplus C leaks
! as DOC. predNP = 0 (default) keeps feeding controlled by C status only.
!
! Photosystem (psapp) bounds, constitutive type only (trophic_type 1), ported from the
! DRAMA_primary_producer patch of the Lake Erie project (2026-12):
!   PSfmax (gC gC-1, default 1 = off): psapp synthesis stops while psapp > PSfmax*(c+metc+psapp).
!     Needed when the DRAMA stop PSmax >= GPSm cannot bind, i.e. when
!     f_stop = 20*GPSm/(RubT*TCenz) > 1 (psapp could then take over the cell).
!   PScdeg (-, default 0 = off): under C stress psapp is also catabolised, at
!     PScdeg*UmT*(1-MCcon) d-1 when PSmax > PSo, with its C returned to MC (metc), as core C is
!     recycled. Without it psapp is degraded only under nutrient stress (UmOp*(1-NSiCu)), so in a
!     starving but nutrient-replete cell (e.g. a declining bloom in winter) c and metc are used up
!     while psapp is kept and the psapp share climbs.
! Neither applies to the non-constitutive types (2, 3): their psapp is mostly retained prey
! plastids. Retention already stops as Chl:C -> ChlCm (retCon), own synthesis is only the
! k_syn fraction, so a synthesis cap would not bound the plastid share; and kleptoplast
! turnover is kDth, which a C-stress term would duplicate. Both are fixed off (not read) there.
!
! The normalised MC:C quota (RelMC) controls feeding, osmotrophy, assimilation
! efficiency and C transfer from MC to CC. N:C and P:C quotas (NCu, PCu) limit
! growth; N and P in excess of NCm/PCm are regenerated as NH4/PO4, and C in
! excess of what N/P can support (N:C<NCo or P:C<PCo) is voided as DOC.
!
! Prey capture uses capture-rate indices (CRi_p, as swCI=0 in drama_metazoa).
! DRAMA internal rates are in mg X m-3 d-1 (ERSEM per-day time unit);
! conversion to mmol N/P is done when setting the ODEs.
module drama_mixo_mixoplankton

   use fabm_types
   use fabm_particle
   use fabm_expressions

   use ersem_shared
   use ersem_pelagic_base
   use ersem_drama_utils

   implicit none

   private

   integer, parameter, public :: protozooplankton = 0
   integer, parameter, public :: constitutive_mixo = 1
   integer, parameter, public :: generalist_ncm = 2
   integer, parameter, public :: plastidic_sncm = 3
   integer, parameter, public :: endosymbiotic_sncm = 4

   type, extends(type_ersem_pelagic_base), public :: type_drama_mixo_mixoplankton
      ! Prey coupling
      type (type_model_id),      allocatable, dimension(:) :: id_prey
      type (type_dependency_id), allocatable, dimension(:) :: id_preyc, id_preyn, id_preyp, id_preys, id_preyalloc
      type (type_dependency_id), allocatable, dimension(:) :: id_preypsapp, id_preychl   ! kleptoplasty (NCM)

      ! External pools
      type (type_state_variable_id) :: id_O3c, id_O2o, id_TA
      type (type_state_variable_id) :: id_N1p, id_N4n, id_N3n
      type (type_state_variable_id) :: id_R1c, id_R1n, id_R1p, id_R2c, id_N5s
      type (type_state_variable_id) :: id_RPc, id_RPn, id_RPp, id_RPs

      ! Environment
      type (type_dependency_id) :: id_ETW, id_phx, id_X1X, id_parEIR, id_parmean

      ! Diagnostics
      type (type_diagnostic_variable_id) :: id_Ctot, id_NC, id_PC, id_RelMC, id_MCcon, id_CCu, id_NCu, id_PCu, id_Hlth
      type (type_diagnostic_variable_id) :: id_Treg, id_pHreg, id_Sreg, id_UmT, id_GCu, id_BR, id_Dth, id_AS
      type (type_diagnostic_variable_id) :: id_ingC, id_digC, id_voidC, id_SDAC, id_DOCup, id_DOClk, id_Cvoid
      type (type_diagnostic_variable_id) :: id_C_syn, id_Crecy, id_CatCO2, id_CatRCC, id_resp
      type (type_diagnostic_variable_id) :: id_NH4reg, id_PO4reg, id_AE_C, id_GGE_C
      type (type_diagnostic_variable_id), allocatable, dimension(:) :: id_IC_p, id_predCon_p, id_opAE_p, id_NxCap_p
      type (type_diagnostic_variable_id) :: id_Sfeed
      type (type_diagnostic_variable_id), allocatable, dimension(:) :: id_fpreyc
      ! Phototrophy diagnostics
      type (type_diagnostic_variable_id) :: id_ChlC, id_PMC, id_PSmax, id_Cfix, id_Pinh, id_PSappCon
      type (type_diagnostic_variable_id) :: id_upDOP
      type (type_diagnostic_variable_id) :: id_upNH4, id_upNO3, id_upP, id_recN, id_recP, id_AnaCO2, id_frac_phot
      type (type_diagnostic_variable_id) :: id_PARdmean_diag, id_phagoEcon
      ! Kleptoplasty diagnostics (NCM)
      type (type_diagnostic_variable_id) :: id_retPS, id_retChl, id_klossPS, id_PlastCon, id_retPSspec, id_fsyn
      type (type_state_variable_id)      :: id_kk   ! plastid-maintenance capacity acquired with prey (pSNCM)
      ! Silicate diagnostics
      type (type_diagnostic_variable_id) :: id_SiC, id_SiCu, id_upSi, id_upSiCon

      ! Configuration
      integer  :: trophic_type
      logical  :: use_osmotrophy, use_salinity, phototrophic, is_ncm, use_Si, DOMupNP
      integer  :: nprey

      ! Growth, quotas and respiration
      real(rk) :: Um, CR, SDA
      real(rk) :: MCo, MCopt, MCm, MCconK, MCconH, CCuK, CCuH
      real(rk) :: NCo, NCopt, NCm, KQN
      real(rk) :: PCo, PCopt, PCm, KQP
      real(rk) :: rreg

      ! Environmental controls
      real(rk) :: Topt, Tlow, Ea, EH, EL, Q10up
      real(rk) :: pHopt, pHmin, pHmax, pHH, pHK, pHCuH
      real(rk) :: Sopt, Smin, Smax, SH, SK, SCuH

      ! Phagotrophy
      real(rk), allocatable :: CRi_p(:), PreduK_p(:), PreduH_p(:), AEm_p(:), AEo_p(:), alloCCm_p(:), NxH_p(:)
      real(rk) :: FqnK, FqnH, FqlH
      real(rk) :: predNP

      ! Osmotrophy (as DRAMA_primary_producer)
      real(rk) :: KtDOC, KtDOCo, KiDOC, HiDOC, KdDOC, HdDOC, RelUmDOC, DOCuK, DOCuH

      ! DOC leakage
      real(rk) :: DOClkK, DOClkH

      ! Mortality
      real(rk) :: Dtho, DthCCu, DthCCuH, DthT, DthTH, DthpH, DthpHH, DthS, DthSH, part_frac

      real(rk) :: urB1_O2

      ! Phototrophy (trophic_type 1); names and defaults as DRAMA_primary_producer
      real(rk) :: RubT, RubuK, RubuH, RelPSm, RelUmPS, PSo, redco, AR
      real(rk) :: ChlCm, ChlCo, Mchl, Pii, PinhH, PinhK, alpha, KgDIC, Q10alpha, Q10enz
      real(rk) :: DOClko, DOClkm, uB1c_O2
      real(rk) :: phagoE_dep, phagoE_K, phagoE_H
      real(rk) :: RelUmNO3, NO3Copt, NO3Cm, PCoNCopt, PCoNCm, KiN, HiN, KdN, HdN
      real(rk) :: KtNO3, KtNO3o, RelUmNH4, KtNH4, KtNH4o
      real(rk) :: KdP, HdP, KiP, HiP, KtP, KtPo
      real(rk) :: PSfmax, PScdeg   ! photosystem share cap and C-stress catabolism (CM only; see header)
      logical  :: use_APase
      real(rk) :: relDOP

      ! Kleptoplasty (trophic_type 2, 3)
      real(rk), allocatable :: kret_p(:)
      real(rk) :: k_syn, kDth, f_rec, PMCopt, syn_mem, synK
      integer  :: ncm_nut

      ! Silicate (use_Si); names and defaults as DRAMA_primary_producer
      real(rk) :: SiCopt, SiCm, SiCo, KtSi, KSi, HSi, betaSi, DthSiCu, DthSiCuH
      real(rk) :: DthNCu, DthNCuH, DthPCu, DthPCuH
      logical  :: use_vertical_movement
      real(rk) :: ASm, ASH, ASK
   contains
      procedure :: initialize
      procedure :: do
      procedure :: get_sinking_rate
      procedure :: get_vertical_movement
   end type

contains

   subroutine initialize(self, configunit)
      class (type_drama_mixo_mixoplankton), intent(inout), target :: self
      integer,                              intent(in)            :: configunit

      integer           :: iprey
      character(len=16) :: index
      real(rk)          :: c0, MC0, PMC0, EPS, iopABS, iopBBS

      call self%get_parameter(self%trophic_type, 'trophic_type', '', &
         'protist functional type (0: protozooplankton, 1: CM, 2: GNCM, 3: pSNCM, 4: eSNCM)', default=protozooplankton, minimum=0, maximum=4)
      if (self%trophic_type == endosymbiotic_sncm) call self%fatal_error('initialize', &
         'trophic_type=4 (endosymbiotic specialist NCM) is not implemented yet.')
      self%phototrophic = self%trophic_type >= constitutive_mixo
      self%is_ncm = self%trophic_type == generalist_ncm .or. self%trophic_type == plastidic_sncm
      ! kleptoplasty defaults for types without it (read below for trophic_type 2, 3)
      self%k_syn = 1._rk; self%kDth = 0._rk; self%f_rec = 0._rk; self%ncm_nut = 2; self%PMCopt = 0._rk
      self%syn_mem = 0._rk; self%synK = 0._rk

      call self%get_parameter(self%use_osmotrophy, 'use_osmotrophy', '', 'enable uptake of labile DOM (osmotrophy)', default=.true.)
      call self%get_parameter(self%use_salinity,   'use_salinity',   '', 'use salinity regulation of growth', default=.false.)
      call self%get_parameter(self%use_Si,         'use_Si',         '', 'use silicate (diatom) dynamics', default=.false.)
      if (self%use_Si) then
         call self%get_parameter(self%SiCopt,   'SiCopt',   'gSi gC-1', 'optimal Si:C for growth', default=0.1_rk)
         call self%get_parameter(self%SiCm,     'SiCm',     'gSi gC-1', 'maximum Si:C', default=0.2_rk)
         call self%get_parameter(self%SiCo,     'SiCo',     'gSi gC-1', 'minimum Si:C', default=0.02_rk)
         call self%get_parameter(self%KtSi,     'KtSi',     'mgSi m-3', 'Kt for silicate transport', default=14._rk)
         call self%get_parameter(self%KSi,      'KSi',      '-', 'control constant for Si uptake as Si:C approaches SiCm', default=0.001_rk)
         call self%get_parameter(self%HSi,      'HSi',      '-', 'H for Si uptake as Si:C approaches SiCm', default=2._rk)
         call self%get_parameter(self%betaSi,   'betaSi',   '-', 'power linking Si uptake to relative growth rate when Si is not limiting (PhytoDRAMA spreadsheet 0.4)', default=0.4_rk)
         call self%get_parameter(self%DthSiCu,  'DthSiCu',  'd-1', 'mortality when SiCu = 0', default=4._rk)
         call self%get_parameter(self%DthSiCuH, 'DthSiCuH', '-',   'shape of SiCu-linked mortality', default=10._rk)
         if (.not. (self%SiCo < self%SiCopt .and. self%SiCopt < self%SiCm)) call self%fatal_error('initialize','require SiCo < SiCopt < SiCm')
      end if

      ! Growth and respiration
      call self%get_parameter(self%Um,   'Um',   'd-1', 'maximum growth rate at Topt', default=1.0_rk)
      call self%get_parameter(self%CR,   'CR',   '-',   'basal (catabolic) respiration as a fraction of UmT', default=0.05_rk)
      call self%get_parameter(self%SDA,  'SDA',  '-',   'specific dynamic action: fraction of digested prey C, N, P lost as CO2, NH4, PO4', default=0.3_rk, minimum=0._rk, maximum=1._rk)

      ! Metabolite pool
      call self%get_parameter(self%MCo,    'MCo',    'gC gC-1', 'minimum metabolite pool (MC:C)', default=0.01_rk)
      call self%get_parameter(self%MCopt,  'MCopt',  'gC gC-1', 'optimum metabolite pool (MC:C)', default=0.2_rk)
      call self%get_parameter(self%MCm,    'MCm',    'gC gC-1', 'maximum metabolite pool (MC:C)', default=0.3_rk)
      call self%get_parameter(self%MCconK, 'MCconK', '-', 'K for MCcon (control of C use from MC)', default=0.02_rk)
      call self%get_parameter(self%MCconH, 'MCconH', '-', 'H for MCcon', default=2._rk)
      call self%get_parameter(self%CCuK,   'CCuK',   '-', 'K for C-status (CCu) control of growth', default=0.2_rk)
      call self%get_parameter(self%CCuH,   'CCuH',   '-', 'H for C-status (CCu) control of growth', default=4._rk)

      ! Stoichiometry
      call self%get_parameter(self%NCo,   'NCo',   'gN gC-1', 'minimum N:C', default=0.05_rk)
      call self%get_parameter(self%NCopt, 'NCopt', 'gN gC-1', 'optimum N:C', default=0.15_rk)
      call self%get_parameter(self%NCm,   'NCm',   'gN gC-1', 'maximum N:C (excess regenerated as NH4)', default=0.2_rk)
      call self%get_parameter(self%KQN,   'KQN',   '-',       'curve shape of N:C quota function', default=10._rk)
      call self%get_parameter(self%PCo,   'PCo',   'gP gC-1', 'minimum P:C', default=0.005_rk)
      call self%get_parameter(self%PCopt, 'PCopt', 'gP gC-1', 'optimum P:C', default=0.02_rk)
      call self%get_parameter(self%PCm,   'PCm',   'gP gC-1', 'maximum P:C (excess regenerated as PO4)', default=0.03_rk)
      call self%get_parameter(self%KQP,   'KQP',   '-',       'curve shape of P:C quota function', default=0.1_rk)
      call self%get_parameter(self%rreg,  'rreg',  'd-1',     'relaxation rate for regeneration of N, P above max quota and voiding of C below min quota', default=1._rk)
      if (.not. (self%NCo < self%NCopt .and. self%NCopt < self%NCm)) call self%fatal_error('initialize','require NCo < NCopt < NCm')
      if (.not. (self%PCo < self%PCopt .and. self%PCopt < self%PCm)) call self%fatal_error('initialize','require PCo < PCopt < PCm')
      if (.not. (self%MCo < self%MCopt .and. self%MCopt < self%MCm)) call self%fatal_error('initialize','require MCo < MCopt < MCm')

      ! Temperature
      call self%get_parameter(self%Topt,  'Topt',  'degrees_Celsius', 'optimum temperature for growth', default=20._rk)
      call self%get_parameter(self%Tlow,  'Tlow',  'degrees_Celsius', 'lowest temperature of the T-u curve before it tails off', default=12._rk)
      call self%get_parameter(self%Ea,    'Ea',    'eV', 'activation energy for T-growth relationship', default=0.7_rk)
      call self%get_parameter(self%EH,    'EH',    '-',  'adjustment for high-T tailing', default=10._rk)
      call self%get_parameter(self%EL,    'EL',    '-',  'adjustment for low-T tailing', default=-10._rk)
      call self%get_parameter(self%Q10up, 'Q10up', '-',  'Q10 for viscosity-limited DOC uptake affinity', default=1.3_rk)

      ! pH
      call self%get_parameter(self%pHopt, 'pHopt', '-', 'optimum pH', default=8.4_rk)
      call self%get_parameter(self%pHmin, 'pHmin', '-', 'minimum pH for growth', default=6.6_rk)
      call self%get_parameter(self%pHmax, 'pHmax', '-', 'maximum pH for growth', default=11._rk)
      call self%get_parameter(self%pHH,   'pHH',   '-', 'shape of pH-growth curve', default=5._rk)
      call self%get_parameter(self%pHK,   'pHK',   '-', 'shape of pH-growth curve', default=0.5_rk)
      call self%get_parameter(self%pHCuH, 'pHCuH', '-', 'control of pH-growth curve by health', default=0.5_rk)

      ! Salinity
      if (self%use_salinity) then
         call self%get_parameter(self%Sopt, 'Sopt', 'PSU', 'optimum salinity', default=35._rk)
         call self%get_parameter(self%Smin, 'Smin', 'PSU', 'minimum salinity', default=1._rk)
         call self%get_parameter(self%Smax, 'Smax', 'PSU', 'maximum salinity', default=38._rk)
         call self%get_parameter(self%SH,   'SH',   '-',   'shape of S-growth curve', default=4._rk)
         call self%get_parameter(self%SK,   'SK',   '-',   'shape of S-growth curve', default=0.4_rk)
         call self%get_parameter(self%SCuH, 'SCuH', '-',   'control of S-growth curve by health', default=0.5_rk)
      end if

      ! Phagotrophy: food quality and satiation controls on assimilation efficiency
      call self%get_parameter(self%FqnK, 'FqnK', '-', 'K for satiation control of AE (AEqnCon)', default=0.2_rk)
      call self%get_parameter(self%FqnH, 'FqnH', '-', 'H for satiation control of AE (AEqnCon)', default=6._rk)
      call self%get_parameter(self%FqlH, 'FqlH', '-', 'power for decline of AE with poor food stoichiometry (>=1)', default=1.2_rk, minimum=1._rk)
      call self%get_parameter(self%predNP, 'predNP', '-', &
         'weight of N/P stress in de-repressing predation (0: C status only, DRAMA default; 1: feeding triggered by the lowest of C, N, P status)', &
         default=0._rk, minimum=0._rk, maximum=1._rk)

      ! Osmotrophy
      if (self%use_osmotrophy) then
         call self%get_parameter(self%KtDOC,    'KtDOC',    'mgC m-3', 'Kt for DOC transport', default=72._rk)
         call self%get_parameter(self%KtDOCo,   'KtDOCo',   'mgC m-3', 'minimum Kt for DOC under full de-repression', default=3._rk)
         call self%get_parameter(self%KiDOC,    'KiDOC',    '-', 'K for increase in DOC affinity', default=0.2_rk)
         call self%get_parameter(self%HiDOC,    'HiDOC',    '-', 'H for increase in DOC affinity', default=2._rk)
         call self%get_parameter(self%KdDOC,    'KdDOC',    '-', 'K for decrease in DOC transport potential at low N:C', default=0.1_rk)
         call self%get_parameter(self%HdDOC,    'HdDOC',    '-', 'H for decrease in DOC transport potential at low N:C', default=2._rk)
         call self%get_parameter(self%RelUmDOC, 'RelUmDOC', '-', 'maximum growth rate supported by DOC relative to Um', default=0.3_rk)
         call self%get_parameter(self%DOCuK,    'DOCuK',    '-', 'K for satiation (RelMC) control of DOC uptake', default=0.1_rk)
         call self%get_parameter(self%DOCuH,    'DOCuH',    '-', 'H for satiation (RelMC) control of DOC uptake', default=4._rk)
         call self%get_parameter(self%DOMupNP,  'DOMupNP',  '', 'take up R1 N and P with the DOC (false: C only, as DRAMA_primary_producer)', default=.true.)
      end if

      ! DOC leakage when MC exceeds MCopt
      call self%get_parameter(self%DOClkK, 'DOClkK', '-', 'K for control of DOC leakage', default=0.1_rk)
      call self%get_parameter(self%DOClkH, 'DOClkH', '-', 'H for control of DOC leakage', default=2._rk)

      ! Mortality
      call self%get_parameter(self%Dtho,    'Dtho',    'd-1', 'background mortality', default=0.01_rk)
      call self%get_parameter(self%DthCCu,  'DthCCu',  'd-1', 'mortality when CCu = 0', default=0.1_rk)
      call self%get_parameter(self%DthCCuH, 'DthCCuH', '-',   'shape of CCu-linked mortality', default=10._rk)
      ! N- and P-status mortality as DRAMA_primary_producer (default 0.05 d-1 for constitutive phototrophs);
      ! DRAMA_zooplankton has none, so the default is 0 for protozooplankton
      call self%get_parameter(self%DthNCu,  'DthNCu',  'd-1', 'mortality when NCu = 0', default=merge(0.05_rk, 0._rk, self%phototrophic .and. .not. self%is_ncm))
      call self%get_parameter(self%DthNCuH, 'DthNCuH', '-',   'shape of NCu-linked mortality', default=10._rk)
      call self%get_parameter(self%DthPCu,  'DthPCu',  'd-1', 'mortality when PCu = 0', default=merge(0.05_rk, 0._rk, self%phototrophic .and. .not. self%is_ncm))
      call self%get_parameter(self%DthPCuH, 'DthPCuH', '-',   'shape of PCu-linked mortality', default=10._rk)
      call self%get_parameter(self%DthT,    'DthT',    'd-1', 'mortality at high temperature when Treg = 0', default=5._rk)
      call self%get_parameter(self%DthTH,   'DthTH',   '-',   'shape of high-T mortality', default=5._rk)
      call self%get_parameter(self%DthpH,   'DthpH',   'd-1', 'mortality at extreme pH', default=2._rk)
      call self%get_parameter(self%DthpHH,  'DthpHH',  '-',   'shape of pH-linked mortality', default=6._rk)
      if (self%use_salinity) then
         call self%get_parameter(self%DthS,  'DthS',  'd-1', 'mortality at extreme salinity', default=0.1_rk)
         call self%get_parameter(self%DthSH, 'DthSH', '-',   'shape of S-linked mortality', default=10._rk)
      end if
      call self%get_parameter(self%part_frac, 'part_frac', '-', &
         'fraction of dead C, N, P going to particulate organic matter (rest: C to R2, N and P to R1); diss_frac in DRAMA_primary_producer', &
         default=0.5_rk, minimum=0._rk, maximum=1._rk)

      call self%get_parameter(self%urB1_O2, 'urB1_O2', 'mmol O_2/mg C', 'oxygen consumed per unit of carbon respired', default=0.1_rk)

      if (self%phototrophic) then
         ! Photosystems (PMC, RuBisCO) and photosynthesis
         call self%get_parameter(self%RubT,    'RubT',    'gC gC-1 d-1', 'reference RuBisCO (PMC) activity', default=320._rk)
         call self%get_parameter(self%RubuK,   'RubuK',   '-', 'K for satiation (RelMC) repression of PMC synthesis; larger = phototrophy used only at lower C status', default=0.4_rk)
         call self%get_parameter(self%RubuH,   'RubuH',   '-', 'H for satiation (RelMC) repression of PMC synthesis', default=8._rk)
         call self%get_parameter(self%RelPSm,  'RelPSm',  '-', 'maximum PMC-supported C fixation relative to that needed for RelUmPS*Um', default=3._rk)
         call self%get_parameter(self%RelUmPS, 'RelUmPS', '-', 'maximum growth rate supported by phototrophy relative to Um (<1: Um only reached mixotrophically)', default=1._rk)
         call self%get_parameter(self%PSo,     'PSo',     'gC gC-1 d-1', 'minimum PMC-supported C fixation', default=0.2_rk)
         call self%get_parameter(self%redco,   'redco',   'gC gN-1', 'C respired for NO3 reduction to NH4', default=1.71_rk)
         call self%get_parameter(self%AR,      'AR',      'gC gN-1', 'anabolic respiration cost of assimilating NH4 into biomass', default=1.5_rk)
         call self%get_parameter(self%ChlCm,   'ChlCm',   'gChl gC-1', 'maximum Chl:C', default=0.03_rk)
         call self%get_parameter(self%ChlCo,   'ChlCo',   'gChl gC-1', 'minimum Chl:C', default=0.001_rk)
         call self%get_parameter(self%Mchl,    'M',       '-', 'scalar for photoacclimation (Chl degradation) rate', default=1._rk)
         call self%get_parameter(self%Pii,     'Pii',     '-', 'photoinhibition curve offset', default=0.7_rk)
         call self%get_parameter(self%PinhH,   'PinhH',   '-', 'photoinhibition curve shape', default=0.7_rk)
         call self%get_parameter(self%PinhK,   'PinhK',   'umol photon m-2 s-1', 'photoinhibition half-saturation', default=500._rk)
         call self%get_parameter(self%alpha,   'alpha',   '(m2 gChl-1)(gC umol-1 photon)', 'initial slope of the P-E curve', default=5.e-6_rk)
         call self%get_parameter(self%KgDIC,   'KgDIC',   'mgC m-3', 'half-saturation of C fixation for DIC', default=100._rk*CMass)
         call self%get_parameter(self%Q10alpha,'Q10alpha','-', 'Q10 for alpha', default=1.3_rk)
         call self%get_parameter(self%Q10enz,  'Q10enz',  '-', 'Q10 for RuBisCO activity', default=1.8_rk)
         ! Photosystem bounds (constitutive type only; see header). Off (1, 0) for the NCM types.
         self%PSfmax = 1._rk; self%PScdeg = 0._rk
         if (self%trophic_type == constitutive_mixo) then
            call self%get_parameter(self%PSfmax, 'PSfmax', 'gC gC-1', &
               'maximum photosystem (psapp) share of total C (c + metc + psapp): psapp synthesis stops above it. '// &
               'The GPSm stop alone does not bind when 20*GPSm/(RubT*TCenz) > 1 (1 = off)', &
               default=1._rk, minimum=0._rk, maximum=1._rk)
            call self%get_parameter(self%PScdeg, 'PScdeg', '-', &
               'photosystem (psapp) catabolism under C stress, relative to the core recycling rate: psapp is degraded at '// &
               'PScdeg*UmT*(1-MCcon) when PSmax > PSo and its C returns to metc (0 = off: psapp only degraded under nutrient stress)', &
               default=0._rk, minimum=0._rk)
         end if
         call self%get_parameter(self%DOClko,  'DOClko',  '-', 'minimum fraction of C fixation leaked as DOC', default=0.03_rk)
         call self%get_parameter(self%DOClkm,  'DOClkm',  '-', 'maximum fraction of C fixation leaked as DOC (at poor N, P status)', default=0.2_rk)
         call self%get_parameter(self%uB1c_O2, 'uB1c_O2', 'mmol O_2/mg C', 'oxygen produced per unit of carbon fixed', default=0.1_rk)
         ! Light-dependent phagotrophy (0 = DRAMA default: feeding independent of light)
         call self%get_parameter(self%phagoE_dep, 'phagoE_dep', '-', &
            'dependence of phagotrophy on 1-day mean PAR (0: none; 1: no feeding after prolonged darkness)', default=0._rk, minimum=0._rk, maximum=1._rk)
         if (self%phagoE_dep > 0._rk) then
            call self%get_parameter(self%phagoE_K, 'phagoE_K', 'W m-2', 'half-saturation 1-day mean PAR for light-dependent phagotrophy', default=5._rk, minimum=0._rk)
            call self%get_parameter(self%phagoE_H, 'phagoE_H', '-',     'Hill exponent for light-dependent phagotrophy', default=2._rk, minimum=0._rk)
         end if
         ! Dissolved inorganic N and P uptake
         call self%get_parameter(self%RelUmNH4, 'RelUmNH4', '-', 'maximum growth rate supported by NH4 relative to Um', default=1._rk)
         call self%get_parameter(self%KtNH4,    'KtNH4',    'mgN m-3', 'Kt for NH4 transport', default=7._rk)
         call self%get_parameter(self%KtNH4o,   'KtNH4o',   'mgN m-3', 'minimum Kt for NH4 under full de-repression', default=1.4_rk)
         call self%get_parameter(self%RelUmNO3, 'RelUmNO3', '-', 'maximum growth rate supported by NO3 relative to Um', default=0.9_rk)
         call self%get_parameter(self%NO3Copt,  'NO3Copt',  'gN gC-1', 'N:C for growth on NO3 under optimal conditions', default=0.14_rk)
         call self%get_parameter(self%NO3Cm,    'NO3Cm',    'gN gC-1', 'N:C that totally represses NO3 transport', default=0.16_rk)
         call self%get_parameter(self%KtNO3,    'KtNO3',    'mgN m-3', 'Kt for NO3 transport', default=7._rk)
         call self%get_parameter(self%KtNO3o,   'KtNO3o',   'mgN m-3', 'minimum Kt for NO3 under full de-repression', default=3.5_rk)
         call self%get_parameter(self%PCoNCopt, 'PCoNCopt', 'gN gC-1', 'optimum N:C when PCu = 0', default=0.1_rk)
         call self%get_parameter(self%PCoNCm,   'PCoNCm',   'gN gC-1', 'maximum N:C when PCu = 0', default=0.12_rk)
         call self%get_parameter(self%KiN,      'KiN',      '-', 'K for increase in DIN affinity', default=0.5_rk)
         call self%get_parameter(self%HiN,      'HiN',      '-', 'H for increase in DIN affinity', default=4._rk)
         call self%get_parameter(self%KdN,      'KdN',      '-', 'K for decrease in DIN transport potential', default=0.5_rk)
         call self%get_parameter(self%HdN,      'HdN',      '-', 'H for decrease in DIN transport potential', default=4._rk)
         call self%get_parameter(self%KtP,      'KtP',      'mgP m-3', 'Kt for DIP transport', default=PMass)
         call self%get_parameter(self%KtPo,     'KtPo',     'mgP m-3', 'minimum Kt for DIP under full de-repression', default=3.1_rk)
         call self%get_parameter(self%KiP,      'KiP',      '-', 'K for increase in DIP affinity', default=0.25_rk)
         call self%get_parameter(self%use_APase, 'use_APase', '', &
            'hydrolyse labile DOP (R1p) by alkaline phosphatase, induced by P stress, as a second P source', default=.false.)
         call self%get_parameter(self%relDOP,   'relDOP',   '-', &
            'affinity for R1p relative to DIP at full induction (APase is induced linearly as P:C falls from PCopt to PCo)', &
            default=1._rk, minimum=0._rk)
         call self%get_parameter(self%HiP,      'HiP',      '-', 'H for increase in DIP affinity', default=4._rk)
         call self%get_parameter(self%KdP,      'KdP',      '-', 'K for decrease in DIP transport potential', default=1._rk)
         call self%get_parameter(self%HdP,      'HdP',      '-', 'H for decrease in DIP transport potential', default=4._rk)
         ! Kleptoplasty (non-constitutive types)
         if (self%is_ncm) then
            call self%get_parameter(self%k_syn,  'k_syn',  '-',   'fraction of CM synthesis of PMC and Chl kept (0: GNCM, no own synthesis)', &
               default=merge(0._rk, 0.2_rk, self%trophic_type == generalist_ncm), minimum=0._rk, maximum=1._rk)
            call self%get_parameter(self%kDth,   'kDth',   'd-1', 'kleptoplast (PMC and Chl) loss rate at Topt', &
               default=merge(0.5_rk, 0.05_rk, self%trophic_type == generalist_ncm), minimum=0._rk)
            call self%get_parameter(self%f_rec,  'f_rec',  '-',   'fraction of lost kleptoplast C recycled to MC (rest to R2c)', default=0.5_rk, minimum=0._rk, maximum=1._rk)
            call self%get_parameter(self%ncm_nut,'ncm_nut','-',   'inorganic nutrient uptake (0: none, 1: NH4 and DIP, 2: also NO3)', &
               default=merge(0, 2, self%trophic_type == generalist_ncm), minimum=0, maximum=2)
            call self%get_parameter(self%PMCopt, 'PMCopt', 'gC gC-1', 'PMC:C giving full inorganic nutrient uptake capacity', default=0.05_rk, minimum=0._rk)
            if (self%k_syn > 0._rk) then
               ! Plastid synthesis needs prey material that the cell cannot make (e.g. the kleptokaryon of
               ! Mesodinium). With syn_mem > 0 a capacity pool kk (mg C m-3, not part of the C budget) is filled
               ! by retained prey photosystem C, lost at 1/syn_mem and diluted by growth (kk:C); k_syn is
               ! scaled by f_syn = (kk:C)/(kk:C + synK). syn_mem = 0: constant k_syn (no prey needed).
               call self%get_parameter(self%syn_mem, 'syn_mem', 'd', 'lifetime of the plastid-maintenance capacity acquired with prey (0: constant k_syn)', &
                  default=10._rk, minimum=0._rk)
               if (self%syn_mem > 0._rk) call self%get_parameter(self%synK, 'synK', 'gC gC-1', &
                  'capacity kk:C giving half of k_syn', default=0.02_rk, minimum=0._rk)
            end if
         end if
         ! Optics
         call self%get_parameter(EPS,    'EPS',    'm^2/mg C',   'specific shortwave attenuation', default=4.e-4_rk)
         call self%get_parameter(iopABS, 'iopABS', 'm^2/mg Chl', 'specific shortwave absorption', default=8.e-3_rk)
         call self%get_parameter(iopBBS, 'iopBBS', 'm^2/mg Chl', 'specific shortwave backscatter', default=3.e-3_rk)
      end if

      ! Vertical movement (optional): buoyancy linked to N status, as DRAMA_primary_producer.
      ! Rate (m d-1, positive = sinking) = ASm*2*(sig_up(NCu, ASK, ASH) - 0.5) for total C > 1.1 mg C m-3;
      ! ASH is the exponent and ASK the half-point of the sigmoid, as in the PhytoDRAMA code.
      ! With use_Si only sinking is allowed. When on, deposition is configured by ERSEM
      ! (ndeposition, qx*, deposition_target*), as for DRAMA_primary_producer.
      call self%get_parameter(self%use_vertical_movement, 'use_vertical_movement', '', &
         'buoyancy/sinking linked to N status (DRAMA_primary_producer ASm, ASH, ASK)', default=.false.)
      if (self%use_vertical_movement) then
         call self%get_parameter(self%ASm, 'ASm', 'm d-1', 'maximum rate; NCu = 1 gives -ASm (rise if ASm > 0), NCu = 0 gives +ASm', default=0._rk)
         call self%get_parameter(self%ASH, 'ASH', '-', 'exponent of the NCu sigmoid for vertical movement', default=5._rk)
         call self%get_parameter(self%ASK, 'ASK', '-', 'NCu of neutral buoyancy (sigmoid half-point)', default=0.5_rk)
      end if

      ! State variables (time unit per day); sinking and deposition only with use_vertical_movement
      call self%initialize_ersem_base(sedimentation=self%use_vertical_movement)
      call self%get_parameter(c0, 'c0', 'mg C/m^3', 'background carbon concentration (total protist C)', default=0.0_rk)
      MC0 = self%MCopt
      PMC0 = 0._rk
      if (self%phototrophic) PMC0 = 0.05_rk
      if (self%is_ncm) PMC0 = 0.01_rk
      call self%add_constituent('c',    10._rk*(1._rk-MC0-PMC0), c0*(1._rk-MC0-PMC0))
      call self%add_constituent('metc', 10._rk*MC0,              c0*MC0)
      call self%add_constituent('n',    10._rk*self%NCopt/NMass, c0*self%NCopt/NMass)
      call self%add_constituent('p',    10._rk*self%PCopt/PMass, c0*self%PCopt/PMass)
      if (self%use_Si) call self%add_constituent('s', 10._rk*self%SiCopt/SiMass, c0*self%SiCopt/SiMass)
      if (self%phototrophic) then
         call self%add_constituent('psapp', 10._rk*PMC0,               c0*PMC0)
         if (self%is_ncm) then
            if (self%syn_mem > 0._rk) call self%register_state_variable(self%id_kk, 'kk', 'mg C/m^3', &
               'plastid-maintenance capacity acquired with prey (index, not in the C budget)', initial_value=0._rk, minimum=0._rk)
            call self%add_constituent('chl', 10._rk*0.1_rk*self%ChlCm, c0*0.1_rk*self%ChlCm)
         else
            call self%add_constituent('chl', 10._rk*0.5_rk*self%ChlCm, c0*0.5_rk*self%ChlCm)
         end if
         call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
            self%id_c, scale_factor=EPS, include_background=.true.)
         call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
            self%id_metc, scale_factor=EPS, include_background=.true.)
         call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
            self%id_psapp, scale_factor=EPS, include_background=.true.)
         call self%add_to_aggregate_variable(particulate_organic_absorption_coefficient, self%id_chl, scale_factor=iopABS, include_background=.true.)
         call self%add_to_aggregate_variable(particulate_organic_backscatter_coefficient, self%id_chl, scale_factor=iopBBS, include_background=.true.)
      end if

      ! Prey
      call self%get_parameter(self%nprey, 'nprey', '', 'number of prey types', default=0, minimum=0)
      allocate(self%CRi_p(self%nprey), self%PreduK_p(self%nprey), self%PreduH_p(self%nprey))
      allocate(self%AEm_p(self%nprey), self%AEo_p(self%nprey), self%alloCCm_p(self%nprey), self%NxH_p(self%nprey))
      allocate(self%id_prey(self%nprey), self%id_preyc(self%nprey), self%id_preyn(self%nprey), self%id_preyp(self%nprey))
      allocate(self%id_preys(self%nprey), self%id_preyalloc(self%nprey))
      allocate(self%id_IC_p(self%nprey), self%id_predCon_p(self%nprey), self%id_opAE_p(self%nprey), self%id_NxCap_p(self%nprey))
      allocate(self%id_fpreyc(self%nprey))
      allocate(self%kret_p(self%nprey), self%id_preypsapp(self%nprey), self%id_preychl(self%nprey))
      self%kret_p = 0._rk
      do iprey = 1, self%nprey
         write (index,'(i0)') iprey
         call self%get_parameter(self%CRi_p(iprey),    'CRi_p'//trim(index),    '(gC gC-1 d-1)/(mgC m-3)', &
            'capture rate index for prey '//trim(index), default=0.001_rk, minimum=0._rk)
         call self%get_parameter(self%PreduK_p(iprey), 'PreduK_p'//trim(index), '-', 'K for satiation (RelMC) control of predation on prey '//trim(index), default=0.4_rk)
         call self%get_parameter(self%PreduH_p(iprey), 'PreduH_p'//trim(index), '-', 'H for satiation (RelMC) control of predation on prey '//trim(index), default=8._rk)
         call self%get_parameter(self%AEm_p(iprey),    'AEm_p'//trim(index),    '-', 'maximum assimilation efficiency for prey '//trim(index), default=0.8_rk, minimum=0._rk, maximum=1._rk)
         call self%get_parameter(self%AEo_p(iprey),    'AEo_p'//trim(index),    '-', 'minimum assimilation efficiency for prey '//trim(index), default=0.5_rk, minimum=0._rk, maximum=1._rk)
         call self%get_parameter(self%alloCCm_p(iprey),'alloCCm_p'//trim(index),'gC gC-1', 'allelopath C:prey C at which prey '//trim(index)//' becomes fully noxious', default=0.01_rk)
         call self%get_parameter(self%NxH_p(iprey),    'NxH_p'//trim(index),    '-', 'shape of noxiousness effect on capture of prey '//trim(index), default=0.5_rk)

         call self%register_dependency(self%id_preyc(iprey),     'prey'//trim(index)//'c',     'mmol C/m^3', 'prey '//trim(index)//' carbon')
         call self%register_dependency(self%id_preyn(iprey),     'prey'//trim(index)//'n',     'mmol N/m^3', 'prey '//trim(index)//' nitrogen')
         call self%register_dependency(self%id_preyp(iprey),     'prey'//trim(index)//'p',     'mmol P/m^3', 'prey '//trim(index)//' phosphorus')
         call self%register_dependency(self%id_preys(iprey),     'prey'//trim(index)//'s',     'mmol Si/m^3','prey '//trim(index)//' silicate')
         call self%register_dependency(self%id_preyalloc(iprey), 'prey'//trim(index)//'alloc', 'mg C/m^3',   'prey '//trim(index)//' allelopath carbon')
         call self%register_model_dependency(self%id_prey(iprey), 'prey'//trim(index))
         call self%request_coupling_to_model(self%id_preyc(iprey),     self%id_prey(iprey), standard_variables%total_carbon)
         call self%request_coupling_to_model(self%id_preyn(iprey),     self%id_prey(iprey), standard_variables%total_nitrogen)
         call self%request_coupling_to_model(self%id_preyp(iprey),     self%id_prey(iprey), standard_variables%total_phosphorus)
         call self%request_coupling_to_model(self%id_preys(iprey),     self%id_prey(iprey), standard_variables%total_silicate)
         call self%request_coupling_to_model(self%id_preyalloc(iprey), self%id_prey(iprey), total_alloc_in_pp)

         if (self%is_ncm) then
            call self%get_parameter(self%kret_p(iprey), 'kret_p'//trim(index), '-', &
               'fraction of the photosystem C and Chl of ingested prey '//trim(index)//' retained as kleptoplasts', default=0._rk, minimum=0._rk, maximum=1._rk)
            if (self%kret_p(iprey) > 0._rk) then
               ! prey must have DRAMA photosystem C and Chl (drama_primary_producer or a phototrophic drama_mixo type)
               call self%register_dependency(self%id_preypsapp(iprey), 'prey'//trim(index)//'psapp', 'mg C/m^3',   'prey '//trim(index)//' photosystem carbon')
               call self%register_dependency(self%id_preychl(iprey),   'prey'//trim(index)//'chl',   'mg Chl/m^3', 'prey '//trim(index)//' chlorophyll')
               call self%request_coupling_to_model(self%id_preypsapp(iprey), self%id_prey(iprey), 'psapp')
               call self%request_coupling_to_model(self%id_preychl(iprey),   self%id_prey(iprey), 'Chl')   ! ERSEM registers chl as 'Chl'
            end if
         end if
         call self%register_diagnostic_variable(self%id_IC_p(iprey),      'IC_p'//trim(index),      'gC gC-1 d-1', 'C-specific ingestion of prey '//trim(index))
         call self%register_diagnostic_variable(self%id_predCon_p(iprey), 'predCon_p'//trim(index), '-', 'satiation control of predation on prey '//trim(index))
         call self%register_diagnostic_variable(self%id_opAE_p(iprey),    'opAE_p'//trim(index),    '-', 'operational assimilation efficiency for prey '//trim(index))
         call self%register_diagnostic_variable(self%id_NxCap_p(iprey),   'NxCap_p'//trim(index),   '-', 'capture inhibition by noxious prey '//trim(index))
         call self%register_diagnostic_variable(self%id_fpreyc(iprey),    'fprey'//trim(index)//'c','mg C/m^3/d', 'ingestion of prey '//trim(index)//' carbon')
      end do

      ! External pools
      call self%register_state_dependency(self%id_N1p, 'N1p', 'mmol P/m^3', 'phosphate')
      call self%register_state_dependency(self%id_N4n, 'N4n', 'mmol N/m^3', 'ammonium')
      call self%register_state_dependency(self%id_R1c, 'R1c', 'mg C/m^3',   'labile dissolved organic carbon')
      call self%register_state_dependency(self%id_R1n, 'R1n', 'mmol N/m^3', 'labile dissolved organic nitrogen')
      call self%register_state_dependency(self%id_R1p, 'R1p', 'mmol P/m^3', 'labile dissolved organic phosphorus')
      call self%register_state_dependency(self%id_R2c, 'R2c', 'mg C/m^3',   'semi-labile dissolved organic carbon')
      if (self%use_Si) call self%register_state_dependency(self%id_N5s, 'N5s', 'mmol Si/m^3', 'silicate')
      call self%register_state_dependency(self%id_RPc, 'RPc', 'mg C/m^3',   'particulate organic carbon')
      call self%register_state_dependency(self%id_RPn, 'RPn', 'mmol N/m^3', 'particulate organic nitrogen')
      call self%register_state_dependency(self%id_RPp, 'RPp', 'mmol P/m^3', 'particulate organic phosphorus')
      call self%register_state_dependency(self%id_RPs, 'RPs', 'mmol Si/m^3','particulate organic silicate')
      call self%request_coupling_to_model(self%id_RPc, 'RP', 'c')
      call self%request_coupling_to_model(self%id_RPn, 'RP', 'n')
      call self%request_coupling_to_model(self%id_RPp, 'RP', 'p')
      call self%request_coupling_to_model(self%id_RPs, 'RP', 's')
      call self%register_state_dependency(self%id_O2o, 'O2o', 'mmol O_2/m^3', 'oxygen')
      call self%register_state_dependency(self%id_O3c, 'O3c', 'mmol C/m^3',   'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_TA, standard_variables%alkalinity_expressed_as_mole_equivalent)

      ! Environment
      call self%register_dependency(self%id_ETW, standard_variables%temperature)
      if (self%phototrophic) then
         call self%register_dependency(self%id_parEIR, standard_variables%downwelling_photosynthetic_radiative_flux)
         if (self%phagoE_dep > 0._rk) then
            ! 1-day running mean PAR (FABM temporal_mean; as PAR_dmean in DRAMA_primary_producer)
            call self%register_dependency(self%id_parmean, temporal_mean(self%id_parEIR, period=86400._rk, resolution=3600._rk))
            call self%register_diagnostic_variable(self%id_PARdmean_diag, 'PAR_dmean', 'W m-2', '1-day running mean PAR')
            call self%register_diagnostic_variable(self%id_phagoEcon, 'phagoEcon', '-', 'light (1-day mean PAR) control of phagotrophy')
         end if
         call self%register_state_dependency(self%id_N3n, 'N3n', 'mmol N/m^3', 'nitrate')
      end if
      call self%register_dependency(self%id_phx, standard_variables%ph_reported_on_total_scale)
      if (self%use_salinity) call self%register_dependency(self%id_X1X, standard_variables%practical_salinity)

      ! Diagnostics
      call self%register_diagnostic_variable(self%id_Ctot,   'Ctot',   'mg C/m^3', 'total protist carbon (core + metabolite)')
      call self%register_diagnostic_variable(self%id_NC,     'NC',     'gN gC-1',  'N:C quota')
      call self%register_diagnostic_variable(self%id_PC,     'PC',     'gP gC-1',  'P:C quota')
      call self%register_diagnostic_variable(self%id_RelMC,  'RelMC',  '-', 'normalised metabolite pool (0 at MCo, 1 at MCopt)')
      call self%register_diagnostic_variable(self%id_Sfeed,  'Sfeed',  '-', 'satiation signal repressing predation (RelMC, or lower with N/P stress if predNP > 0)')
      call self%register_diagnostic_variable(self%id_MCcon,  'MCcon',  '-', 'availability of MC for respiration and synthesis')
      call self%register_diagnostic_variable(self%id_CCu,    'CCu',    '-', 'C status (1 replete)')
      call self%register_diagnostic_variable(self%id_Hlth,   'Hlth',   '-', 'health index for pH and salinity tolerance')
      call self%register_diagnostic_variable(self%id_NCu,    'NCu',    '-', 'N status (1 replete)')
      call self%register_diagnostic_variable(self%id_PCu,    'PCu',    '-', 'P status (1 replete)')
      call self%register_diagnostic_variable(self%id_Treg,   'Treg',   '-', 'temperature regulation of growth')
      call self%register_diagnostic_variable(self%id_pHreg,  'pHreg',  '-', 'pH regulation of growth')
      if (self%use_salinity) call self%register_diagnostic_variable(self%id_Sreg, 'Sreg', '-', 'salinity regulation of growth')
      call self%register_diagnostic_variable(self%id_UmT,    'UmT',    'd-1', 'maximum growth rate at current temperature')
      call self%register_diagnostic_variable(self%id_GCu,    'GCu',    'd-1', 'C-specific transfer rate MC -> CC (growth)')
      call self%register_diagnostic_variable(self%id_BR,     'BR',     'd-1', 'basal respiration rate')
      call self%register_diagnostic_variable(self%id_Dth,    'Dth',    'd-1', 'mortality rate')
      if (self%use_vertical_movement) call self%register_diagnostic_variable(self%id_AS, 'AS', 'm d-1', &
         'vertical velocity from buoyancy (positive upwards)', source=source_get_vertical_movement)
      call self%register_diagnostic_variable(self%id_ingC,   'ingC',   'mg C/m^3/d', 'total ingestion of prey C')
      call self%register_diagnostic_variable(self%id_digC,   'digC',   'mg C/m^3/d', 'digested (retained) prey C')
      call self%register_diagnostic_variable(self%id_voidC,  'voidC',  'mg C/m^3/d', 'voided prey C (to POM)')
      call self%register_diagnostic_variable(self%id_SDAC,   'SDAC',   'mg C/m^3/d', 'C respired through specific dynamic action')
      call self%register_diagnostic_variable(self%id_DOCup,  'DOCup',  'mg C/m^3/d', 'DOC uptake by osmotrophy')
      call self%register_diagnostic_variable(self%id_DOClk,  'DOClk',  'mg C/m^3/d', 'DOC leakage from overfull MC')
      call self%register_diagnostic_variable(self%id_Cvoid,  'Cvoid',  'mg C/m^3/d', 'C voided as DOC when N:C<NCo or P:C<PCo')
      call self%register_diagnostic_variable(self%id_C_syn,  'C_syn',  'mg C/m^3/d', 'C transfer from MC to CC')
      call self%register_diagnostic_variable(self%id_Crecy,  'Crecy',  'mg C/m^3/d', 'C recycling from CC to MC when MC is depleted')
      call self%register_diagnostic_variable(self%id_CatCO2, 'CatCO2', 'mg C/m^3/d', 'basal respiration from MC')
      call self%register_diagnostic_variable(self%id_CatRCC, 'CatRCC', 'mg C/m^3/d', 'basal respiration from CC (starvation)')
      call self%register_diagnostic_variable(self%id_resp,   'resp',   'mg C/m^3/d', 'total respiration')
      call self%register_diagnostic_variable(self%id_NH4reg, 'NH4reg', 'mmol N/m^3/d', 'total NH4 regeneration')
      call self%register_diagnostic_variable(self%id_PO4reg, 'PO4reg', 'mmol P/m^3/d', 'total PO4 regeneration')
      call self%register_diagnostic_variable(self%id_AE_C,   'AE_C',   '-', 'emergent C assimilation efficiency (digC/ingC)')
      call self%register_diagnostic_variable(self%id_GGE_C,  'GGE_C',  '-', 'C_syn relative to prey C ingestion')
      if (self%use_Si) then
         call self%register_diagnostic_variable(self%id_SiC,     'SiC',     'gSi gC-1', 'Si:C quota')
         call self%register_diagnostic_variable(self%id_SiCu,    'SiCu',    '-', 'Si status (1 replete)')
         call self%register_diagnostic_variable(self%id_upSi,    'upSi',    'mmol Si/m^3/d', 'silicate uptake')
         call self%register_diagnostic_variable(self%id_upSiCon, 'upSiCon', '-', 'control of Si uptake by growth when Si is not limiting')
      end if
      if (self%phototrophic) then
         call self%register_diagnostic_variable(self%id_ChlC,    'ChlC',    'gChl gC-1',   'Chl:C')
         call self%register_diagnostic_variable(self%id_PMC,     'PMC',     'gC gC-1',     'photosystem C : total C')
         call self%register_diagnostic_variable(self%id_PSmax,   'PSmax',   'gC gC-1 d-1', 'maximum C fixation set by PMC')
         call self%register_diagnostic_variable(self%id_Cfix,    'Cfix',    'gC gC-1 d-1', 'gross C fixation')
         call self%register_diagnostic_variable(self%id_Pinh,    'Pinh',    '-', 'photoinhibition quotient')
         call self%register_diagnostic_variable(self%id_PSappCon,'PSappCon','-', 'satiation (RelMC) control of PMC synthesis')
         call self%register_diagnostic_variable(self%id_upNH4,   'upNH4',   'mmol N/m^3/d', 'uptake of external NH4')
         call self%register_diagnostic_variable(self%id_upNO3,   'upNO3',   'mmol N/m^3/d', 'uptake of external NO3')
         call self%register_diagnostic_variable(self%id_upP,     'upP',     'mmol P/m^3/d', 'uptake of external PO4')
         call self%register_diagnostic_variable(self%id_upDOP,   'upDOP',   'mmol P/m^3/d', 'P from APase hydrolysis of labile DOP (R1p)')
         call self%register_diagnostic_variable(self%id_recN,    'recN',    'mmol N/m^3/d', 'SDA-regenerated N re-used internally')
         call self%register_diagnostic_variable(self%id_recP,    'recP',    'mmol P/m^3/d', 'SDA-regenerated P re-used internally')
         call self%register_diagnostic_variable(self%id_AnaCO2,  'AnaCO2',  'mg C/m^3/d',   'anabolic respiration for DIN assimilation')
         call self%register_diagnostic_variable(self%id_frac_phot,'frac_phot','-', 'phototrophic fraction of C acquisition (Cfix/(Cfix+digC+DOCup))')
         if (self%is_ncm) then
            call self%register_diagnostic_variable(self%id_retPS,   'retPS',   'mg C/m^3/d',   'prey photosystem C retained as kleptoplasts')
            call self%register_diagnostic_variable(self%id_retChl,  'retChl',  'mg Chl/m^3/d', 'prey Chl retained as kleptoplasts')
            call self%register_diagnostic_variable(self%id_klossPS, 'klossPS', 'mg C/m^3/d',   'kleptoplast photosystem C lost (kDth)')
            call self%register_diagnostic_variable(self%id_PlastCon,'PlastCon','-',            'plastid status scaling inorganic nutrient uptake, min(1, PMC/PMCopt)')
            call self%register_diagnostic_variable(self%id_retPSspec,'retPSspec','d-1',         'retained prey photosystem C per unit protist C')
            if (self%syn_mem > 0._rk) call self%register_diagnostic_variable(self%id_fsyn, 'f_syn', '-', 'capacity (kk:C) control of plastid synthesis')
         end if
      end if
   end subroutine initialize

   ! Normalised quota function (Flynn 2008); 0 at Qo, 1 at and above Qopt.
   pure function quota_status(Q, Qo, Qopt, KQ) result(Qu)
      real(rk), intent(in) :: Q, Qo, Qopt, KQ
      real(rk) :: Qu
      if (Q >= Qopt) then
         Qu = 1._rk
      elseif (Q > Qo) then
         Qu = (1._rk+KQ)*(Q-Qo)/((Q-Qo)+KQ*(Qopt-Qo))
      else
         Qu = 0._rk
      end if
   end function

   ! Increasing sigmoid (DRAMA eq. 2.4) and decreasing (repression) sigmoid (eq. 2.3) of a quotient S in [0,1]
   pure function sig_up(S, K, H) result(r)
      real(rk), intent(in) :: S, K, H
      real(rk) :: r
      r = (1._rk+K**H)*S**H/(S**H+K**H)
   end function

   pure function sig_down(S, K, H) result(r)
      real(rk), intent(in) :: S, K, H
      real(rk) :: r
      r = (1._rk+K**H)*(1._rk-S)**H/((1._rk-S)**H+K**H)
   end function

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_drama_mixo_mixoplankton), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer  :: iprey, istate
      real(rk) :: ETW, pHx, Sal, TK
      real(rk) :: cB, cP, metcB, metcP, protN, protNP, protP, protPP
      real(rk) :: CtotB, CtotP, NC, PC, MCC, RelMC, MCcon, CCu, NCu, PCu, NPCu
      real(rk) :: Hlth, Chlth, NCuDth, PCuDth
      real(rk) :: sB, sP, N5s, SiC, SiCu, NSiCu, NPSiCu, VSi, upSiCon, upSi, Siup, DthSi, SiCuDth
      real(rk) :: Treg, pHreg, Sreg, UmT, UmOp, BR, GCu, Dth, TDth, pHDth, SDth, CCuDth
      real(rk), dimension(self%nprey) :: preyc, preyn, preyp, preys, preyalloc
      real(rk), dimension(self%nprey) :: predCon_p, NxCap_p, IC_p, stoichCon_p, opAE_p, sprey
      real(rk) :: AEqnCon, ingC, ingN, ingP, ingSi, digC, digN, digP, voidC, voidN, voidP
      real(rk) :: PARm, phagoEcon, RelN, RelP, Sfeed
      real(rk) :: R1c, R1n, R1p, TCup, DOCQt, DOCQv, AfTDOC, APDOC, upDOC, DOCup, DOCupN, DOCupP
      real(rk) :: leakCon, DOClk, Cvoid, Cvoid_c, Cvoid_m
      real(rk) :: C_syn, Crecy, CatCO2, CatRCC, SDAC, SDAN, SDAP
      real(rk) :: NH4reg, PO4reg, NCmax_ex, PCmax_ex
      real(rk) :: DthCC, DthMC, DthN, DthP, prey_state
      ! Phototrophy
      real(rk) :: psappB, psappP, chlB, chlP, ChlC, PAR, DIC, N3nX, N4nX, N1pX
      real(rk) :: TCalpha, TCenz, PSmax, PSappCon, GPSm, PSapp_syn, PSapp_deg, dPSapp, Pinh, alphaT, aI, PS, Cfix, CO2fix
      real(rk) :: Chl_syn, Chl_deg, ChlCmOp, dChl, DthPS, DthChl
      real(rk) :: AfNO3, AfTNO3, APNO3, NO3Qt, NO3Qv, AfNH4, AfTNH4, APNH4, NH4Qt, NH4Qv
      real(rk) :: APP, PQv, PQt, AfTP, upNO3, upNH4, upP, NO3up, NH4up, DIPup, recN, recP, AnaCO2, Cacq
      real(rk) :: R1pX, DOPup
      ! Kleptoplasty
      real(rk), dimension(self%nprey) :: preypsapp, preychl
      real(rk) :: retCon, retPS, retChl, retPS_i, klossPS, klossChl, PlastCon, kkP, fsyn
      real(rk), parameter :: eps = 1.e-12_rk

      _LOOP_BEGIN_

         ! ---------------------------------------------------------------
         ! Environment and state
         ! ---------------------------------------------------------------
         _GET_(self%id_ETW, ETW)
         _GET_(self%id_phx, pHx)
         if (self%use_salinity) _GET_(self%id_X1X, Sal)

         ! *B: with background (used for quotas and source terms); *P: without (used for sink terms)
         _GET_WITH_BACKGROUND_(self%id_c,    cB)
         _GET_WITH_BACKGROUND_(self%id_metc, metcB)
         _GET_WITH_BACKGROUND_(self%id_n,    protN)
         _GET_WITH_BACKGROUND_(self%id_p,    protP)
         _GET_(self%id_c,    cP)
         _GET_(self%id_metc, metcP)
         _GET_(self%id_n,    protNP)
         _GET_(self%id_p,    protPP)
         psappB = 0._rk; psappP = 0._rk; chlB = 0._rk; chlP = 0._rk
         if (self%phototrophic) then
            _GET_WITH_BACKGROUND_(self%id_psapp, psappB)
            _GET_WITH_BACKGROUND_(self%id_chl,   chlB)
            _GET_(self%id_psapp, psappP)
            _GET_(self%id_chl,   chlP)
         end if
         sB = 0._rk; sP = 0._rk
         if (self%use_Si) then
            _GET_WITH_BACKGROUND_(self%id_s, sB)
            _GET_(self%id_s, sP)
         end if
         CtotB = cB + metcB + psappB
         CtotP = cP + metcP + psappP

         ! Quotas (mass ratios; n, p are stored in mmol)
         if (CtotB > eps) then
            MCC = max(metcB, 0._rk)/CtotB
            NC  = protN*NMass/CtotB
            PC  = protP*PMass/CtotB
         else
            MCC = 0._rk
            NC  = self%NCopt
            PC  = self%PCopt
         end if

         ! Chl:C (phototrophic types); needed before predation for the kleptoplast retention cap
         ChlC = 0._rk
         if (self%phototrophic .and. CtotB > eps) ChlC = max(0._rk, chlB/CtotB)

         ! Normalised metabolite pool and C status
         RelMC = min(1._rk, max(0._rk, (MCC-self%MCo)/(self%MCopt-self%MCo)))
         MCcon = sig_up(RelMC, self%MCconK, self%MCconH)
         CCu   = sig_up(RelMC, self%CCuK,   self%CCuH)
         NCu   = quota_status(NC, self%NCo, self%NCopt, self%KQN)
         PCu   = quota_status(PC, self%PCo, self%PCopt, self%KQP)
         NPCu  = min(NCu, PCu)

         ! Environmental regulation
         TK    = ETW + 273.15_rk
         Treg  = get_treg(TK, self%Tlow, self%Topt+273.15_rk, self%Ea, self%EH, self%EL, Bk)
         UmT  = self%Um*Treg
         ! T correction for viscosity-limited uptake (multiplier for half-saturation)
         TCup = self%Q10up**((self%Topt-ETW)/10._rk)

         ! Si status (diatoms): set by the potential Si transport rate (DRAMA_primary_producer)
         SiCu = 1._rk; VSi = 0._rk; SiC = 0._rk; N5s = 0._rk
         if (self%use_Si) then
            _GET_(self%id_N5s, N5s)
            N5s = max(N5s, 0._rk)*SiMass
            if (CtotB > eps) SiC = sB*SiMass/CtotB
            ! VSi = 0 without silicate (spreadsheet; DRAMA_primary_producer since 2026-11-30)
            if (N5s > 0._rk) VSi = min(UmT*self%SiCopt, UmT*self%SiCopt*N5s/(2._rk*self%KtSi*TCup))
            ! As in the PhytoDRAMA spreadsheet (and DRAMA_primary_producer since 2026-11-30): no step at Si:C = SiCo
            SiCu = 0._rk
            if (UmT > eps) SiCu = min(1._rk, VSi/(UmT*self%SiCo))
         end if

         ! Health index for the pH and salinity tolerance curves.
         ! Protozooplankton: C status, as DRAMA_zooplankton (Hlth = CCu).
         ! Phototrophic types: as DRAMA_primary_producer, Hlth = min(NCu, PCu, SiCu, max(CCu, Chlth)),
         ! where Chlth (C store relative to N) stays 1 while N:C <= NCopt. With CCu alone the
         ! night-time drop in C status narrows the pH tolerance until C fixation stops.
         ! Non-constitutive types: the larger of the two indices. The phototroph index alone would remove all
         ! pH tolerance from a plastid-poor cell feeding on N-rich prey (N:C > NCm); CCu alone stops C
         ! fixation after a night-time drop in C status (see above).
         Hlth = CCu
         if (self%phototrophic) then
            Chlth = 1._rk
            if (NC >= self%NCm) then
               Chlth = 0._rk
            elseif (NC >= self%NCopt) then
               Chlth = (1._rk+0.05_rk)*(1._rk-(NC-self%NCopt)/(self%NCm-self%NCopt)) &
                       /((1._rk-(NC-self%NCopt)/(self%NCm-self%NCopt))+0.05_rk)
            end if
            Hlth = min(NCu, PCu, SiCu, max(CCu, Chlth))
            if (self%is_ncm) Hlth = max(CCu, Hlth)
         end if
         pHreg = get_sigmoidal(pHx, Hlth, self%pHopt, self%pHCuH, self%pHmin, self%pHmax, self%pHH, self%pHK)
         if (self%use_salinity) then
            Sreg = get_sigmoidal(Sal, Hlth, self%Sopt, self%SCuH, self%Smin, self%Smax, self%SH, self%SK)
         else
            Sreg = 1._rk
         end if
         UmOp = UmT*min(pHreg, Sreg)
         BR   = self%CR*UmT

         ! Growth: C transfer from MC to CC, limited by C, N, P (and Si) status
         NSiCu  = min(NCu, SiCu)
         NPSiCu = min(NPCu, SiCu)

         GCu   = UmOp*CCu*NPSiCu
         ! (clipped at 0: with c < 0 after an overshoot, C_syn and Crecy would otherwise
         !  move C between CC and MC with growing opposite signs)
         C_syn = max(cP, 0._rk)*GCu
         ! Remobilisation of CC into MC as MC approaches its minimum
         Crecy = UmT*(1._rk-MCcon)*max(cP, 0._rk)

         ! Si uptake: when Si is not the limiting status it follows growth; repressed as Si:C -> SiCm
         upSi = 0._rk; upSiCon = 0._rk
         if (self%use_Si) then
            upSiCon = 1._rk
            if (SiCu > NPSiCu .or. SiCu == 1._rk) then
               upSiCon = 0._rk
               if (GCu > 0._rk .and. SiC < self%SiCm-0.01_rk .and. UmT > eps) upSiCon = (GCu/UmT)**self%betaSi
            end if
            if (N5s > 0._rk) upSi = upSiCon*VSi*max(0._rk, 1._rk-SiC/self%SiCm)**self%HSi &
                                    /(max(0._rk, 1._rk-SiC/self%SiCm)**self%HSi + self%KSi)
         end if
         Siup = CtotB*upSi

         ! Basal respiration: from MC while available, otherwise from CC
         CatCO2 = CtotP*BR*MCcon
         CatRCC = CtotP*BR*(1._rk-MCcon)

         ! ---------------------------------------------------------------
         ! Phagotrophy
         ! ---------------------------------------------------------------
         ingC = 0._rk; ingN = 0._rk; ingP = 0._rk; ingSi = 0._rk
         digC = 0._rk; digN = 0._rk; digP = 0._rk
         AEqnCon = sig_down(RelMC, self%FqnK, self%FqnH)
         do iprey = 1, self%nprey
            _GET_(self%id_preyc(iprey),     preyc(iprey))
            _GET_(self%id_preyn(iprey),     preyn(iprey))
            _GET_(self%id_preyp(iprey),     preyp(iprey))
            _GET_(self%id_preys(iprey),     preys(iprey))
            _GET_(self%id_preyalloc(iprey), preyalloc(iprey))
            preypsapp(iprey) = 0._rk; preychl(iprey) = 0._rk
            if (self%is_ncm) then
               if (self%kret_p(iprey) > 0._rk) then
                  _GET_(self%id_preypsapp(iprey), preypsapp(iprey))
                  _GET_(self%id_preychl(iprey),   preychl(iprey))
               end if
            end if
         end do
         preypsapp = max(preypsapp, 0._rk)
         preychl   = max(preychl,   0._rk)
         ! Kleptoplast retention stops as Chl:C approaches ChlCm
         retCon = 0._rk
         if (self%is_ncm) retCon = max(0._rk, 1._rk - ChlC/self%ChlCm)
         retPS = 0._rk; retChl = 0._rk
         ! Convert prey to mg (total_carbon is in mmol C)
         preyc = max(preyc, 0._rk)*CMass
         preyn = max(preyn, 0._rk)*NMass
         preyp = max(preyp, 0._rk)*PMass
         preys = max(preys, 0._rk)*SiMass

         ! Optional light dependence of phagotrophy (1-day mean PAR)
         phagoEcon = 1._rk
         PARm = 0._rk
         if (self%phototrophic) then
            if (self%phagoE_dep > 0._rk) then
               _GET_(self%id_parmean, PARm)
               PARm = max(PARm, 0._rk)
               phagoEcon = 1._rk - self%phagoE_dep
               if (PARm > 0._rk) phagoEcon = phagoEcon + self%phagoE_dep*PARm**self%phagoE_H/(PARm**self%phagoE_H + self%phagoE_K**self%phagoE_H)
            end if
         end if
         ! Satiation signal for predation: C status, optionally lowered by N/P stress
         Sfeed = RelMC
         if (self%predNP > 0._rk) then
            RelN = min(1._rk, max(0._rk, (NC-self%NCo)/(self%NCopt-self%NCo)))
            RelP = min(1._rk, max(0._rk, (PC-self%PCo)/(self%PCopt-self%PCo)))
            Sfeed = min(RelMC, 1._rk - self%predNP*(1._rk - min(RelN, RelP)))
         end if
         do iprey = 1, self%nprey
            ! Satiation control of predation (repressed as Sfeed -> 1), times optional light control
            predCon_p(iprey) = sig_down(Sfeed, self%PreduK_p(iprey), self%PreduH_p(iprey))*phagoEcon
            ! Noxious prey (allelopath content) inhibit capture
            NxCap_p(iprey) = 0._rk
            if (preyc(iprey) > eps) NxCap_p(iprey) = min(1._rk, max(preyalloc(iprey), 0._rk)/(self%alloCCm_p(iprey)*preyc(iprey)))**self%NxH_p(iprey)
            ! C-specific ingestion (gC gC-1 d-1)
            IC_p(iprey) = predCon_p(iprey)*(1._rk-NxCap_p(iprey))*self%CRi_p(iprey)*preyc(iprey)
            ! Food-quality (stoichiometry) and satiation controls on assimilation efficiency
            stoichCon_p(iprey) = 0._rk
            if (preyc(iprey) > eps) stoichCon_p(iprey) = min(1._rk, preyn(iprey)/preyc(iprey)/self%NCopt, preyp(iprey)/preyc(iprey)/self%PCopt)
            opAE_p(iprey) = (self%AEo_p(iprey) + (self%AEm_p(iprey)-self%AEo_p(iprey))*AEqnCon)*stoichCon_p(iprey)**self%FqlH
            ! Specific loss rate of prey (d-1), applied to all prey state variables
            sprey(iprey) = 0._rk
            if (preyc(iprey) > eps) sprey(iprey) = IC_p(iprey)*CtotP/preyc(iprey)
            ingC  = ingC  + sprey(iprey)*preyc(iprey)
            ingN  = ingN  + sprey(iprey)*preyn(iprey)
            ingP  = ingP  + sprey(iprey)*preyp(iprey)
            ingSi = ingSi + sprey(iprey)*preys(iprey)
            ! Retained prey photosystem C (kleptoplasts) bypasses digestion
            retPS_i = retCon*self%kret_p(iprey)*sprey(iprey)*min(preypsapp(iprey), preyc(iprey))
            retPS   = retPS  + retPS_i
            retChl  = retChl + retCon*self%kret_p(iprey)*sprey(iprey)*preychl(iprey)
            digC  = digC  + opAE_p(iprey)*(sprey(iprey)*preyc(iprey) - retPS_i)
            digN  = digN  + opAE_p(iprey)*sprey(iprey)*preyn(iprey)
            digP  = digP  + opAE_p(iprey)*sprey(iprey)*preyp(iprey)
         end do
         ! Voided (egested) material goes to POM
         voidC = ingC - digC - retPS
         voidN = ingN - digN
         voidP = ingP - digP
         ! Specific dynamic action: part of digested C, N, P is lost as CO2, NH4, PO4
         SDAC = self%SDA*digC
         SDAN = self%SDA*digN
         SDAP = self%SDA*digP

         ! ---------------------------------------------------------------
         ! Osmotrophy (labile DOM; N and P taken up with R1 stoichiometry)
         ! ---------------------------------------------------------------
         DOCup = 0._rk; DOCupN = 0._rk; DOCupP = 0._rk
         if (self%use_osmotrophy) then
            _GET_(self%id_R1c, R1c)
            _GET_(self%id_R1n, R1n)
            _GET_(self%id_R1p, R1p)
            if (R1c > eps) then
               ! Affinity is repressed when N:C is high (C-replete relative to N)
               if (NC >= self%NCm) then
                  DOCQt = 0._rk
               elseif (NC > self%NCopt) then
                  DOCQt = (self%NCm-NC)/(self%NCm-self%NCopt)
               else
                  DOCQt = 1._rk
               end if
               AfTDOC = (sig_up(DOCQt, self%KiDOC, self%HiDOC)*(self%KtDOC-self%KtDOCo)+self%KtDOCo)*TCup
               ! Transport potential is decreased at low N:C, and repressed by C satiation
               DOCQv = 0._rk
               if (NC < self%NCopt) DOCQv = min(1._rk, (self%NCopt-NC)/(self%NCopt-self%NCo))
               APDOC = (1._rk-sig_up(DOCQv, self%KdDOC, self%HdDOC))*UmT*self%RelUmDOC*(1._rk+self%CR) &
                       *sig_down(RelMC, self%DOCuK, self%DOCuH)
               upDOC  = min(APDOC, APDOC*R1c/(2._rk*AfTDOC))
               DOCup  = CtotP*upDOC
               if (self%DOMupNP) then
                  DOCupN = DOCup*max(R1n, 0._rk)*NMass/R1c
                  DOCupP = DOCup*max(R1p, 0._rk)*PMass/R1c
               end if
            end if
         end if

         ! ---------------------------------------------------------------
         ! Phototrophy and inorganic nutrient uptake (constitutive mixoplankton)
         ! ---------------------------------------------------------------
         Cfix = 0._rk; CO2fix = 0._rk; dPSapp = 0._rk; dChl = 0._rk
         klossPS = 0._rk; klossChl = 0._rk; PlastCon = 1._rk; kkP = 0._rk; fsyn = 1._rk
         PSmax = 0._rk; Pinh = 1._rk; PSappCon = 0._rk
         NO3up = 0._rk; NH4up = 0._rk; DIPup = 0._rk; upNO3 = 0._rk; upNH4 = 0._rk; upP = 0._rk; DOPup = 0._rk
         recN = 0._rk; recP = 0._rk; AnaCO2 = 0._rk
         if (self%phototrophic) then
            _GET_(self%id_parEIR, PAR)
            _GET_(self%id_O3c, DIC)
            _GET_(self%id_N3n, N3nX)
            _GET_(self%id_N4n, N4nX)
            _GET_(self%id_N1p, N1pX)
            PAR  = max(PAR, 0._rk)
            DIC  = max(DIC, 0._rk)*CMass
            N3nX = max(N3nX, 0._rk)*NMass
            N4nX = max(N4nX, 0._rk)*NMass
            N1pX = max(N1pX, 0._rk)*PMass
            TCalpha = self%Q10alpha**((ETW-self%Topt)/10._rk)
            TCenz   = self%Q10enz**((ETW-self%Topt)/10._rk)

            ! Photosystems (PMC): maximum C fixation from RuBisCO content
            if (CtotB > eps) PSmax = psappB/20._rk*self%RubT*TCenz/CtotB
            ! Satiation (RelMC) repression of PMC synthesis: sets priority of phototrophy vs phagotrophy
            PSappCon = sig_down(RelMC, self%RubuK, self%RubuH)
            ! Gross C fixation needed to support phototrophic growth
            GPSm = self%RelPSm*(UmT*self%RelUmPS*(1._rk+self%NCopt*(self%redco+self%AR)) + BR)
            PSapp_syn = 0._rk
            if (PSmax < GPSm)     PSapp_syn = PSappCon*MCcon*NPSiCu*self%RelPSm*UmOp
            if (PSmax < self%PSo) PSapp_syn = PSapp_syn + NPSiCu*self%RelPSm*UmOp*MCcon
            ! Hard cap on the photosystem share of total C (CM only; PSfmax = 1: DRAMA behaviour)
            if (psappP > self%PSfmax*CtotP) PSapp_syn = 0._rk
            PSapp_deg = 0._rk
            if (PSmax > self%PSo) PSapp_deg = UmOp*(1._rk-NSiCu)
            ! C stress: photosystems catabolised like the core, C to metc via dPSapp (CM only; PScdeg = 0: DRAMA behaviour)
            if (PSmax > self%PSo) PSapp_deg = PSapp_deg + self%PScdeg*UmT*(1._rk-MCcon)
            ! Non-constitutive types: own synthesis reduced to k_syn (0 = none); kleptoplast loss kDth
            fsyn = 1._rk
            if (self%is_ncm) then
               if (self%syn_mem > 0._rk) then
                  _GET_(self%id_kk, kkP)
                  kkP = max(kkP, 0._rk)
                  fsyn = 0._rk
                  if (CtotB > eps .and. kkP > 0._rk) fsyn = (kkP/CtotB)/(kkP/CtotB + self%synK)
               end if
               PSapp_syn = self%k_syn*fsyn*PSapp_syn
               klossPS = self%kDth*TCenz*psappP
            end if
            dPSapp = psappB*PSapp_syn - psappP*PSapp_deg

            ! Light response (DRAMA PS_z_avg), photoinhibition, DIC limitation
            Pinh   = (1._rk-((PAR*4.57_rk)**self%PinhH)/((PAR*4.57_rk)**self%PinhH+self%PinhK**self%PinhH))**self%Pii
            alphaT = self%alpha*TCalpha*Pinh
            aI     = alphaT*ChlC*PAR*4.57_rk*86400._rk
            PS = 0._rk
            if (PSmax > eps .and. aI > 0._rk) PS = PSmax*aI/sqrt(PSmax**2+aI**2)
            Cfix   = PS*DIC/(DIC+self%KgDIC*TCup)*min(pHreg, Sreg)
            CO2fix = CtotB*Cfix

            ! Chl:C photoacclimation 
            Chl_deg = 0._rk
            if (ChlC > self%ChlCo) then
               Chl_deg = ChlC*UmT*self%Mchl*(1._rk-NSiCu**3)
               if (ChlC > self%ChlCm) Chl_deg = Chl_deg + UmT*ChlC
            end if
            ChlCmOp = self%ChlCm*Pinh
            Chl_syn = 0._rk
            if (ChlC < ChlCmOp .and. PSmax > eps) Chl_syn = self%ChlCm*UmT*NPSiCu*(1._rk-Cfix/PSmax) &
               *(1._rk-ChlC/ChlCmOp)/(1._rk-ChlC/ChlCmOp+0.05_rk)
            if (self%is_ncm) then
               Chl_syn  = self%k_syn*fsyn*Chl_syn
               klossChl = self%kDth*TCenz*chlP
            end if
            dChl = CtotB*Chl_syn - CtotP*Chl_deg

            ! DIN uptake potential (NO3 de-repressed at lower N:C than NH4; both modulated by P status)
            call get_uptakeNut(UmT, self%RelUmNO3, self%NO3Copt, self%NCo, self%PCoNCopt, NC, PCu, NCu, self%KiN, self%HiN, &
               self%KtNO3, self%KtNO3o, TCup, self%PCoNCm, self%NO3Cm, self%KdN, self%HdN, MCcon, AfNO3, AfTNO3, APNO3, NO3Qt, NO3Qv)
            call get_uptakeNut(UmT, self%RelUmNH4, self%NCopt, self%NCo, self%PCoNCopt, NC, PCu, NCu, self%KiN, self%HiN, &
               self%KtNH4, self%KtNH4o, TCup, self%PCoNCm, self%NCm, self%KdN, self%HdN, MCcon, AfNH4, AfTNH4, APNH4, NH4Qt, NH4Qv)
            ! DIP uptake potential
            PQv = 1._rk
            if (PC > self%PCopt) PQv = max(0._rk, (self%PCm-PC)/(self%PCm-self%PCopt))
            APP = sig_up(PQv, self%KdP, self%HdP)*UmT*self%PCopt
            PQt = 0._rk
            if (PC < self%PCopt) PQt = min(1._rk, (self%PCopt-PC)/(self%PCopt-self%PCo))
            AfTP = ((1._rk-sig_up(PQt, self%KiP, self%HiP))*(self%KtP-self%KtPo)+self%KtPo)*TCup

            ! Non-constitutive types: inorganic uptake capacity comes with the plastids
            if (self%is_ncm) then
               PlastCon = 0._rk
               if (CtotB > eps .and. self%PMCopt > 0._rk) PlastCon = min(1._rk, psappB/CtotB/self%PMCopt)
               if (self%ncm_nut == 0) then
                  APNH4 = 0._rk; APP = 0._rk
               else
                  APNH4 = APNH4*PlastCon; APP = APP*PlastCon
               end if
               if (self%ncm_nut < 2) then
                  APNO3 = 0._rk
               else
                  APNO3 = APNO3*PlastCon
               end if
            end if
            ! SDA-regenerated NH4 and PO4 are re-used first, up to the uptake potential
            recN = min(SDAN, CtotB*APNH4)
            recP = min(SDAP, CtotB*APP)
            if (CtotB > eps) then
               APNH4 = max(0._rk, APNH4 - recN/CtotB)
               APP   = max(0._rk, APP   - recP/CtotB)
            end if
            upNH4 = min(APNH4, APNH4*N4nX/(2._rk*AfTNH4))
            upNO3 = min(APNO3, APNO3*N3nX/(2._rk*AfTNO3))
            ! APase: labile DOP adds to the P substrate, weighted by relDOP and by P stress (PQt); the P taken up is
            ! split between DIP and DOP in proportion to their weighted concentrations
            R1pX = 0._rk
            if (self%use_APase) then
               _GET_(self%id_R1p, R1pX)
               R1pX = max(R1pX, 0._rk)*PMass*self%relDOP*PQt
            end if
            upP   = min(APP,   APP*(N1pX+R1pX)/(2._rk*AfTP))
            NH4up = CtotB*upNH4
            NO3up = CtotB*upNO3
            DIPup = CtotB*upP
            if (R1pX > 0._rk) then
               DOPup = DIPup*R1pX/(N1pX+R1pX)
               DIPup = DIPup - DOPup
            end if
            ! Anabolic respiration for NO3 reduction and N assimilation
            AnaCO2 = CtotP*(self%redco*upNO3 + self%AR*(upNH4+upNO3))
         end if

         ! ---------------------------------------------------------------
         ! Leakage, stoichiometric regulation and voiding
         ! ---------------------------------------------------------------
         ! DOC leak from MC once MC:C exceeds MCopt
         leakCon = min(1._rk, max(0._rk, (MCC-self%MCopt)/(self%MCm-self%MCopt)))
         DOClk = CtotP*UmT*MCcon*(1._rk-sig_down(leakCon, self%DOClkK, self%DOClkH))
         ! plus a fraction of C fixation, larger at poor N, P status
         if (self%phototrophic) DOClk = DOClk + CO2fix*(self%DOClko+(self%DOClkm-self%DOClko)*(1._rk-NPSiCu))
         ! N and P above maximum quotas are regenerated as NH4 and PO4
         NCmax_ex = max(0._rk, protNP*NMass - CtotB*self%NCm)
         PCmax_ex = max(0._rk, protPP*PMass - CtotB*self%PCm)
         ! C that cannot be supported by N or P (N:C<NCo or P:C<PCo) is voided as DOC
         Cvoid = 0._rk
         Cvoid = max(0._rk, CtotP - protNP*NMass/self%NCo, CtotP - protPP*PMass/self%PCo)
         Cvoid   = Cvoid*self%rreg
         Cvoid_c = 0._rk; Cvoid_m = 0._rk
         if (cP+metcP > eps) then
            Cvoid_c = Cvoid*cP/(cP+metcP)
            Cvoid_m = Cvoid*metcP/(cP+metcP)
         end if
         NH4reg = SDAN - recN + self%rreg*NCmax_ex
         PO4reg = SDAP - recP + self%rreg*PCmax_ex

         ! ---------------------------------------------------------------
         ! Mortality
         ! ---------------------------------------------------------------
         TDth = 0._rk
         if (ETW > self%Topt) TDth = self%DthT*max(0._rk, 1._rk-Treg)**self%DthTH
         pHDth  = self%DthpH*max(0._rk, 1._rk-pHreg)**self%DthpHH
         SDth = 0._rk
         if (self%use_salinity) SDth = self%DthS*max(0._rk, 1._rk-Sreg)**self%DthSH
         CCuDth = self%DthCCu*(1._rk-CCu)**self%DthCCuH
         SiCuDth = 0._rk
         if (self%use_Si) SiCuDth = self%DthSiCu*(1._rk-SiCu)**self%DthSiCuH
         NCuDth = self%DthNCu*(1._rk-NCu)**self%DthNCuH
         PCuDth = self%DthPCu*(1._rk-PCu)**self%DthPCuH
         Dth   = self%Dtho + max(CCuDth, NCuDth, PCuDth, pHDth, SDth, TDth, SiCuDth)
         DthCC = cP*Dth
         DthMC = metcP*Dth
         DthN  = protNP*NMass*Dth
         DthP  = protPP*PMass*Dth
         DthPS = psappP*Dth
         DthSi = sP*SiMass*Dth
         DthChl = chlP*Dth

         ! ---------------------------------------------------------------
         ! ODEs (C in mg; N, P converted to mmol)
         ! ---------------------------------------------------------------
         do iprey = 1, self%nprey
            do istate = 1, size(self%id_prey(iprey)%state)
               _GET_(self%id_prey(iprey)%state(istate), prey_state)
               _SET_ODE_(self%id_prey(iprey)%state(istate), -sprey(iprey)*prey_state)
            end do
         end do

         _SET_ODE_(self%id_c,    C_syn - Crecy - CatRCC - Cvoid_c - DthCC)
         _SET_ODE_(self%id_metc, digC - SDAC + DOCup + CO2fix + Crecy - C_syn - CatCO2 - AnaCO2 - dPSapp - DOClk - Cvoid_m - DthMC + self%f_rec*klossPS)
         _SET_ODE_(self%id_n,    (digN - NH4reg + DOCupN + NH4up + NO3up - DthN)/NMass)
         _SET_ODE_(self%id_p,    (digP - PO4reg + DOCupP + DIPup + DOPup - DthP)/PMass)
         if (self%phototrophic) then
            _SET_ODE_(self%id_psapp, dPSapp - DthPS + retPS - klossPS)
            if (self%syn_mem > 0._rk) then
               _SET_ODE_(self%id_kk, retPS - kkP/self%syn_mem - kkP*Dth)
            end if
            _SET_ODE_(self%id_chl,   dChl - DthChl + retChl - klossChl)
            _SET_ODE_(self%id_N3n,   -NO3up/NMass)
         end if

         _SET_ODE_(self%id_O3c, (SDAC + CatCO2 + CatRCC + AnaCO2 - CO2fix)/CMass)
         _SET_ODE_(self%id_O2o, CO2fix*self%uB1c_O2*merge(1._rk, 0._rk, self%phototrophic) - (SDAC + CatCO2 + CatRCC + AnaCO2)*self%urB1_O2)
         _SET_ODE_(self%id_N4n, (NH4reg - NH4up)/NMass)
         _SET_ODE_(self%id_N1p, (PO4reg - DIPup)/PMass)
         ! Alkalinity: +1 per NH4 released or NO3 taken up, -1 per NH4 taken up; -1 per PO4 released, +1 per PO4 taken up
         _SET_ODE_(self%id_TA,  (NH4reg - NH4up + NO3up)/NMass - (PO4reg - DIPup)/PMass)

         _SET_ODE_(self%id_R1c, DOClk + Cvoid - DOCup)
         _SET_ODE_(self%id_R2c, (1._rk-self%part_frac)*(DthCC+DthMC) + DthPS + (1._rk-self%f_rec)*klossPS)
         _SET_ODE_(self%id_R1n, ((1._rk-self%part_frac)*DthN - DOCupN)/NMass)
         _SET_ODE_(self%id_R1p, ((1._rk-self%part_frac)*DthP - DOCupP - DOPup)/PMass)
         _SET_ODE_(self%id_RPc, voidC + self%part_frac*(DthCC+DthMC))
         _SET_ODE_(self%id_RPn, (voidN + self%part_frac*DthN)/NMass)
         _SET_ODE_(self%id_RPp, (voidP + self%part_frac*DthP)/PMass)
         _SET_ODE_(self%id_RPs, (ingSi + DthSi)/SiMass)
         if (self%use_Si) then
            _SET_ODE_(self%id_s,   (Siup - DthSi)/SiMass)
            _SET_ODE_(self%id_N5s, -Siup/SiMass)
         end if

         ! ---------------------------------------------------------------
         ! Diagnostics
         ! ---------------------------------------------------------------
         _SET_DIAGNOSTIC_(self%id_Ctot,   CtotP)
         _SET_DIAGNOSTIC_(self%id_NC,     NC)
         _SET_DIAGNOSTIC_(self%id_PC,     PC)
         _SET_DIAGNOSTIC_(self%id_RelMC,  RelMC)
         _SET_DIAGNOSTIC_(self%id_Sfeed,  Sfeed)
         _SET_DIAGNOSTIC_(self%id_MCcon,  MCcon)
         _SET_DIAGNOSTIC_(self%id_CCu,    CCu)
         _SET_DIAGNOSTIC_(self%id_Hlth,   Hlth)
         _SET_DIAGNOSTIC_(self%id_NCu,    NCu)
         _SET_DIAGNOSTIC_(self%id_PCu,    PCu)
         _SET_DIAGNOSTIC_(self%id_Treg,   Treg)
         _SET_DIAGNOSTIC_(self%id_pHreg,  pHreg)
         if (self%use_salinity) _SET_DIAGNOSTIC_(self%id_Sreg, Sreg)
         _SET_DIAGNOSTIC_(self%id_UmT,    UmT)
         _SET_DIAGNOSTIC_(self%id_GCu,    GCu)
         _SET_DIAGNOSTIC_(self%id_BR,     BR)
         _SET_DIAGNOSTIC_(self%id_Dth,    Dth)
         _SET_DIAGNOSTIC_(self%id_ingC,   ingC)
         _SET_DIAGNOSTIC_(self%id_digC,   digC)
         _SET_DIAGNOSTIC_(self%id_voidC,  voidC)
         _SET_DIAGNOSTIC_(self%id_SDAC,   SDAC)
         _SET_DIAGNOSTIC_(self%id_DOCup,  DOCup)
         _SET_DIAGNOSTIC_(self%id_DOClk,  DOClk)
         _SET_DIAGNOSTIC_(self%id_Cvoid,  Cvoid)
         _SET_DIAGNOSTIC_(self%id_C_syn,  C_syn)
         _SET_DIAGNOSTIC_(self%id_Crecy,  Crecy)
         _SET_DIAGNOSTIC_(self%id_CatCO2, CatCO2)
         _SET_DIAGNOSTIC_(self%id_CatRCC, CatRCC)
         _SET_DIAGNOSTIC_(self%id_resp,   SDAC + CatCO2 + CatRCC + AnaCO2)
         if (self%use_Si) then
            _SET_DIAGNOSTIC_(self%id_SiC,     SiC)
            _SET_DIAGNOSTIC_(self%id_SiCu,    SiCu)
            _SET_DIAGNOSTIC_(self%id_upSi,    Siup/SiMass)
            _SET_DIAGNOSTIC_(self%id_upSiCon, upSiCon)
         end if
         if (self%phototrophic) then
            _SET_DIAGNOSTIC_(self%id_ChlC,     ChlC)
            _SET_DIAGNOSTIC_(self%id_PMC,      psappB/max(CtotB, eps))
            _SET_DIAGNOSTIC_(self%id_PSmax,    PSmax)
            _SET_DIAGNOSTIC_(self%id_Cfix,     Cfix)
            _SET_DIAGNOSTIC_(self%id_Pinh,     Pinh)
            _SET_DIAGNOSTIC_(self%id_PSappCon, PSappCon)
            if (self%phagoE_dep > 0._rk) then
               _SET_DIAGNOSTIC_(self%id_PARdmean_diag, PARm)
               _SET_DIAGNOSTIC_(self%id_phagoEcon, phagoEcon)
            end if
            _SET_DIAGNOSTIC_(self%id_upNH4,    NH4up/NMass)
            _SET_DIAGNOSTIC_(self%id_upNO3,    NO3up/NMass)
            _SET_DIAGNOSTIC_(self%id_upP,      DIPup/PMass)
            _SET_DIAGNOSTIC_(self%id_upDOP,    DOPup/PMass)
            _SET_DIAGNOSTIC_(self%id_recN,     recN/NMass)
            _SET_DIAGNOSTIC_(self%id_recP,     recP/PMass)
            _SET_DIAGNOSTIC_(self%id_AnaCO2,   AnaCO2)
            if (self%is_ncm) then
               _SET_DIAGNOSTIC_(self%id_retPS,    retPS)
               _SET_DIAGNOSTIC_(self%id_retChl,   retChl)
               _SET_DIAGNOSTIC_(self%id_klossPS,  klossPS)
               _SET_DIAGNOSTIC_(self%id_PlastCon, PlastCon)
               _SET_DIAGNOSTIC_(self%id_retPSspec, retPS/max(CtotB, eps))
               if (self%syn_mem > 0._rk) _SET_DIAGNOSTIC_(self%id_fsyn, fsyn)
            end if
            Cacq = CO2fix + (digC-SDAC) + DOCup
            if (Cacq > eps) then
               _SET_DIAGNOSTIC_(self%id_frac_phot, CO2fix/Cacq)
            else
               _SET_DIAGNOSTIC_(self%id_frac_phot, 0._rk)
            end if
         end if
         _SET_DIAGNOSTIC_(self%id_NH4reg, NH4reg/NMass)
         _SET_DIAGNOSTIC_(self%id_PO4reg, PO4reg/PMass)
         if (ingC > eps) then
            _SET_DIAGNOSTIC_(self%id_AE_C,  digC/ingC)
            _SET_DIAGNOSTIC_(self%id_GGE_C, C_syn/ingC)
         else
            _SET_DIAGNOSTIC_(self%id_AE_C,  0._rk)
            _SET_DIAGNOSTIC_(self%id_GGE_C, 0._rk)
         end if
         do iprey = 1, self%nprey
            _SET_DIAGNOSTIC_(self%id_IC_p(iprey),      IC_p(iprey))
            _SET_DIAGNOSTIC_(self%id_predCon_p(iprey), predCon_p(iprey))
            _SET_DIAGNOSTIC_(self%id_opAE_p(iprey),    opAE_p(iprey))
            _SET_DIAGNOSTIC_(self%id_NxCap_p(iprey),   NxCap_p(iprey))
            _SET_DIAGNOSTIC_(self%id_fpreyc(iprey),    sprey(iprey)*preyc(iprey))
         end do

      _LOOP_END_
   end subroutine do

   function get_sinking_rate(self, _ARGUMENTS_LOCAL_) result(SD)
      ! Sinking rate (m d-1, positive downwards), as DRAMA_primary_producer
      class (type_drama_mixo_mixoplankton), intent(in) :: self
      _DECLARE_ARGUMENTS_LOCAL_
      real(rk) :: SD
      real(rk) :: cB, metcB, psappB, nB, Ctot, NC, NCu

      SD = 0._rk
      if (.not. self%use_vertical_movement) return
      _GET_WITH_BACKGROUND_(self%id_c,    cB)
      _GET_WITH_BACKGROUND_(self%id_metc, metcB)
      _GET_WITH_BACKGROUND_(self%id_n,    nB)
      psappB = 0._rk
      if (self%phototrophic) then
         _GET_WITH_BACKGROUND_(self%id_psapp, psappB)
      end if
      Ctot = cB + metcB + psappB
      if (Ctot > 1.1_rk) then
         NC  = nB*NMass/Ctot
         NCu = quota_status(NC, self%NCo, self%NCopt, self%KQN)
         SD  = self%ASm*2._rk*(sig_up(NCu, self%ASK, self%ASH) - 0.5_rk)
      end if
      if (self%use_Si) SD = max(SD, 0._rk)     ! diatoms sink but do not float
   end function get_sinking_rate

   subroutine get_vertical_movement(self, _ARGUMENTS_GET_VERTICAL_MOVEMENT_)
      class (type_drama_mixo_mixoplankton), intent(in) :: self
      _DECLARE_ARGUMENTS_GET_VERTICAL_MOVEMENT_
      real(rk) :: w

      if (.not. self%use_vertical_movement) return
      _LOOP_BEGIN_
         w = -self%get_sinking_rate(_ARGUMENTS_LOCAL_)    ! FABM: positive upwards
         _SET_DIAGNOSTIC_(self%id_AS, w)
         _SET_VERTICAL_MOVEMENT_(self%id_c,    w)
         _SET_VERTICAL_MOVEMENT_(self%id_metc, w)
         _SET_VERTICAL_MOVEMENT_(self%id_n,    w)
         _SET_VERTICAL_MOVEMENT_(self%id_p,    w)
         if (self%phototrophic) then
            _SET_VERTICAL_MOVEMENT_(self%id_psapp, w)
            _SET_VERTICAL_MOVEMENT_(self%id_chl,   w)
            if (self%syn_mem > 0._rk) _SET_VERTICAL_MOVEMENT_(self%id_kk, w)
         end if
         if (self%use_Si) _SET_VERTICAL_MOVEMENT_(self%id_s, w)
      _LOOP_END_
   end subroutine get_vertical_movement

end module drama_mixo_mixoplankton
