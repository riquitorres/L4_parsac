#include "fabm_driver.h"

! FABM/ERSEM implementation of a DRAMA primary producer, originally
! configured for Microcystis. See Flynn and Mitra, DRAMA v4, sections 3-5:
! https://zenodo.org/records/13354425/files/DRAMAzen4.pdf
!
! The core C (c) and metabolite C (metc) pools represent structural biomass
! and an available-resource pool. Their ratio to total cell C influences
! growth and resource acquisition; psapp adds photosystem-associated C.
! Cell N, P and chlorophyll are separate constituents. Cell Si is optional
! (use_Si), as is intracellular allelopathic C (use_allelop).
!
! Rates are per day. Carbon and chlorophyll are in mg/m3; FABM N, P and Si
! constituents are in mmol/m3 and are converted to mg/m3 for DRAMA quotas.
! Quotas use concentrations including FABM background values; most loss
! terms use the corresponding concentrations without background.
! The optional use_DFAA pathway is incomplete; see the review report.
!!-----------------------------------------------------------------------------
!There are currently 7 state variables in this module:
!      c: core carbon 
!      n: cell nitrogen
!      p: cell phosphorus
!      s: cell silicon (optional)
!      chl: cell chlorophyll
!      metc: metabolite carbon (additional for DRAMA)
!      psapp: rubisco carbon (additional for DRAMA)
!      alloc: toxin compound (additional for DRAMA)
!      
! -----------------------------------------------------------------------------
!OPTIONS
!----------------------------------------------------------------------------- 
!Silicate use (P1) is optional - it is activated by setting the "use_Si" flag
! in the run-time configuration.
!use_DFAA - code is present for DFAA but we are not currently using it. turned on through 'use_DFAA' flag
!cenh - used in ERSEM
! -----------------------------------------------------------------------------
! Old features in ERSEM primary producer not currently coded in:
!      Calcite
!      Iron
!      .....
!-----------------------------------------------------------------------

module ersem_drama_primary_producer

   use fabm_types
   use fabm_particle
   use fabm_expressions
   use ersem_shared
   use ersem_pelagic_base
   use ersem_DRAMA_utils
   implicit none

   private

   type,extends(type_ersem_pelagic_base),public :: type_ersem_drama_primary_producer
      ! NB: own state variables (c,n,p,s,chl,metc,psapp,alloc) are added implicitly by deriving from type_ersem_pelagic_base!

      ! Identifiers for state variables of other models
      type (type_state_variable_id) :: id_O3c,id_O2o,id_TA                  ! dissolved inorganic carbon, oxygen, total alkalinity
      type (type_state_variable_id) :: id_N1p,id_N3n,id_N4n,id_N5s,id_N7f   ! nutrients: phosphate, nitrate, ammonium, silicate, iron
      type (type_state_variable_id) :: id_R1c,id_R1p,id_R1n,id_R2c          ! dissolved organic carbon (R1: labile, R2: semi-labile)
      type (type_state_variable_id) :: id_RPc,id_RPp,id_RPn,id_RPs,id_RPf   ! particulate organic carbon
      type (type_state_variable_id) :: id_L2c                               ! Free calcite (liths) - used by calcifiers only
      type (type_state_variable_id) :: id_Xalloc                               ! Environmental allelopatic compound
    !   type (type_state_variable_id) :: id_DFAA                               ! External DFAA concentration
      ! Environmental dependencies
      type (type_dependency_id)            :: id_parEIR,id_ETW   ! PAR and temperature
      type (type_dependency_id)            :: id_RainR           ! Rain ratio - used by calcifiers only
      type (type_horizontal_dependency_id) :: id_pco2a3          ! Atmospheric pCO2 - used only if cenh is active

      ! DRAMA extra dependencies
      type (type_dependency_id)            :: id_phx, id_X1X   ! pH and salinity      
      type (type_dependency_id)            :: id_parEIR_mean   !averaged light
      type (type_dependency_id)            :: id_AlleloPC, id_AlleloNC   !P:C and N:C ratios of allelopath
      
      ! Identifiers for diagnostic variables
      type (type_diagnostic_variable_id) :: id_fPIRPc,id_fPIRPn,id_fPIRPp    ! Total loss to Particulate detritus (c,n and p respectively)
      type (type_diagnostic_variable_id) :: id_fPIR1c,id_fPIR1n,id_fPIR1p    ! Total loss to labile dissovled detritus (c,n and p respectively)
      type (type_diagnostic_variable_id) :: id_fPIR2c  			     ! Total loss to non-labile dissovled detritus
      type (type_diagnostic_variable_id) :: id_fdPSappR2, id_fPIdPSapp       !Loss and gains of rubisco
      type (type_diagnostic_variable_id) :: id_fR1PIc                        !Uptake of labile DOC 
      type (type_diagnostic_variable_id) :: id_fO3PIc, id_fPIO3c             !GPP + resp
      type (type_diagnostic_variable_id) :: id_fN1PIp, id_fN3PIn, id_fN4PIn  ! Uptake inorganic nutrients
    
     !===============================================================
      !DRAMA diagnostic variables 
      ! Need to add description of each variable 
      type (type_diagnostic_variable_id) :: id_Sreg, id_Treg, id_pHreg, id_Hlth, id_MCcon                                     ! Salinity,Temperature and pH regulation
      type (type_diagnostic_variable_id) :: id_C_syn, id_PSmax, id_Cfix                                     !Carbon related
      type (type_diagnostic_variable_id) :: id_DthCC, id_DthPS,id_DthmC, id_Dth                             !Death 
      type (type_diagnostic_variable_id) :: id_CatRCC,id_CatCO2, id_AnaCO2                      !Respiration and leakage
      type (type_diagnostic_variable_id) :: id_DIPup, id_Preg, id_DthP                                      !P related (uptake, P regulation control, death)   
      type (type_diagnostic_variable_id) :: id_DthN, id_Nreg                                                ! N related (death, N regulation control)
      type (type_diagnostic_variable_id) :: id_test1, id_test2, id_test3, id_test4, id_test5, id_test6      ! For debugging
      type (type_diagnostic_variable_id) :: id_parEIR_mean_diag                                             !mean light condition
      type (type_diagnostic_variable_id) :: id_protCTot, id_SiC, id_AS
      type (type_diagnostic_variable_id) :: id_PC, id_PCu, id_NC, id_NCu,id_SiCu, id_MC, id_CCu, id_ChlC, id_Chlth            ! Cell ratios and health status of cell 
      type (type_diagnostic_variable_id) :: id_upP, id_upNO3, id_upNH4                                      ! Specific uptake rates
      type (type_diagnostic_variable_id) :: id_RelMC, id_UmT, id_VSi
      type (type_diagnostic_variable_id) :: id_Cu, id_alphaT, id_PS, id_Pinh                                                           ! carbon specific growth rate
      type (type_diagnostic_variable_id) :: id_NH4Qv, id_NH4Qt, id_AfNH4, id_APNH4                           ! NH4 uptake 
      type (type_diagnostic_variable_id) :: id_NO3Qv, id_NO3Qt, id_AfNO3, id_APNO3                          !NO3 uptake
      type (type_diagnostic_variable_id) :: id_PQv, id_PQt, id_AfP, id_APP                                  !Phosphorus uptake
      !=============================================================
      !DRAMA diatoms diagnostic variables 
      type (type_diagnostic_variable_id) :: id_fN5PIs   ! Uptake inorganic nutrients
      type (type_diagnostic_variable_id) :: id_DthSi ! loss of Si through death
      type (type_diagnostic_variable_id) :: id_fPIRPs ! Si loss to particulate detritus
      type (type_diagnostic_variable_id) :: id_upSiCon ! Si loss to particulate detritus
      type (type_diagnostic_variable_id) ::  id_alloClk, id_alloSyn, id_alloCon, id_alloCC  !!, id_alloCon, id_alloNlk, id_alloPlk, diagnostics related to allelopathy
      !=============================================================
      !DRAMA N2 fixation diagnostic variables
        type (type_diagnostic_variable_id) :: id_N2fix, id_act_N2fix
        type (type_diagnostic_variable_id) :: id_NTRks, id_NTRms, id_NTRmax
        type (type_diagnostic_variable_id) :: id_NTR_d, id_NTRrd, id_NTRred
        type (type_diagnostic_variable_id) :: id_NTR_syn, id_Cresv,  id_NTRdr, id_NTR_c   
        type (type_diagnostic_variable_id) :: id_AfN2, id_APN2, id_N2Qv, id_N2Qt, id_O2inhib_N2,id_Cu_noN2

      
      ! Parameters (described in subroutine initialize, below)
     ! real(rk) :: esni, resm                !related to sinking
      real(rk) :: uB1c_O2,urB1_O2           ! oxygen parameters

           
      !DRAMA parameters
      ! DRAMA Parameters associated with Temperature, Salinity and pH regulation
      real(rk) :: Q10alpha,Q10enz,Q10mot,Q10up, Tlow, Topt, Ea, EH, EL  !Temperature
      real(rk) :: SCuH,SK, SH,Smax,Smin,Sopt                            !Salinity
      real(rk) :: pHCuH,pHK,pHH,pHmax,pHmin,pHopt                       !pH

      ! DRAMA quotas for carbon constituents
      real(rk) :: KQN,NCo,NCopt,CCuH,CCuK
      real(rk) :: MCo,MCopt,MCm, MCconK, MCconH                                        !Metobolite pool size
      real(rk) :: RubT, RubuK, RubuH, PSo                                              !Rubisco
      real(rk) :: ChlCm, ChlCo, M, Pii, PinhH, PinhK                                   !Chlorophyll
      real(rk) :: CR, redco, AR                                                        !Respiration
      real(rk) :: Um, RelPSm, RelUmOS, RelCPSo,RelUmPS                                 !Related to Umax
      real(rk) :: PScdeg                                                               !photosystem catabolism under C stress (relative to core recycling)
      real(rk) :: PSfmax                                                               !maximum photosystem share of total C
      real(rk) :: alpha, kgDIC                                                         !Cfix
!      real(rk) :: CCuK, CCuH                                                          !Used in net growth rates
      real(rk) :: DOClkK, DOClkH, DOClko, DOClkm                                       !DOC leakage
      real(rk) :: AAuK, AAuH, RelUmAA, AAlkK, AAlkH,KiAA, KtAA,HiAA,KtAAo, AANC, AAlkm !DFAA uptake
      
      ! DRAMA quotas for nutrient constituents      
      real(rk) ::  PCm,PCopt, KdP, HdP, PCo, KiP, HiP, KtP, KtPo             !phosphorus uptake
      real(rk) :: KQP, Dtho                                                  ! P loss terms
      real(rk) :: Ncm , NO3Copt, PCONCopt, KiN, HiN, KtNO3, KTNO3o, RelUmNO3 !Nitrogen
      real (rk) :: PCoNCm, NO3Cm, KdN, HdN, KtNH4o, KtNH4, RelUmNH4             !Nitrogen
      real (rk) :: KtN2o, KtN2, RelUmN2, N2Cm
      
      ! Other processes
      real(rk) :: DthPCu, DthPCuH, DthCCu,  DthCCuH, DthNCu, DthNCuH, DthpH, DthpHH,DthT ,  DthTH, DthS, DthSH       !Death
      real(rk) :: ASm, ASH, ASK                                                                                       ! Buoyancy 
      real(rk) :: HdDOC, HiDOC, KdDOC, KiDOC, KtDOC, KtDOCo, RelUmDOC, DOCuH, DOCuK                                   ! DOC uptake 
      real(rk) :: SiCopt, SiCm, SiCo, KtSi, KSi, HSi, betaSi,  DthSiCu, DthSiCuH                                      ! Silicon uptake
      real(rk) :: part_frac
      integer :: PS_type
      logical :: use_Salinity, use_Si,  cenh, use_DFAA, use_allelop, use_N2fix,use_internal_N2up !calcify, docdyn
      real(rk) :: alloCCm, alloCo, alloLkH, alloNC, alloPC, alloSynmpc, NalloH, PalloH
      integer  :: allo_mode                    ! 0: DRAMA stress-induced synthesis (default); 1: growth- and N-linked synthesis
      real(rk) :: alloPk, alloResp             ! allo_mode 1 P-stress factor; respiration per unit allelopath C synthesised
      logical  :: allo_lockNP                  ! N and P bound in the allelopath do not count towards the cell's N and P status
      real(rk) :: redcoN2f, Nitks,  Cres1, Cres2, Nitdr, Nitm, Nitms, O2inhib, nit_fac,N2Copt
      real (rk) :: kdN2, HdN2,  kdN2o, HdN2o, O2_fac !N2 fixation
           

   contains

      ! Model procedures
      procedure :: initialize
      procedure :: do
      procedure :: get_vertical_movement
      procedure :: get_sinking_rate

   end type type_ersem_drama_primary_producer

   ! Constants
   real(rk),parameter :: ChlCmin = 0.002_rk

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_drama_primary_producer),intent(inout),target :: self
      integer,                            intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
      real(rk) :: c0,EPS,iopABS,iopBBS
!EOP
!-----------------------------------------------------------------------
!BOC
      ! Obtain the values of all model parameters from FABM.
      ! Specify the long name and units of the parameters, which could be used by FABM (or its host)
      ! to present parameters to the user for configuration (e.g., through a GUI)
      call self%get_parameter(self%alpha, 'alpha','(m2g-1 chl.a)*( gC umol-1 photon)', 'initial slope of PI-curve')
      call self%get_parameter(self%uB1c_O2,'uB1c_O2','mmol O_2/mg C','oxygen produced per unit of carbon fixed')
      call self%get_parameter(self%urB1_O2,'urB1_O2','mmol O_2/mg C','oxygen consumed per unit of carbon respired')
      call self%get_parameter(EPS,     'EPS',    'm^2/mg C','specific shortwave attenuation', default=4.E-4_rk)
      call self%get_parameter(iopABS,  'iopABS', 'm^2/mg Chl','specific shortwave absorption', default=8.E-3_rk)
      call self%get_parameter(iopBBS,  'iopBBS', 'm^2/mg Chl','specific shortwave backscatter', default=3.E-3_rk)
      call self%get_parameter(c0,          'c0',     'mg C/m^3','background carbon concentration', default=0.0_rk)
      call self%get_parameter(self%cenh,   'cenh',   '',        'enable atmospheric CO2 influence on photosynthesis', default=.false.)
    !   call self%get_parameter(self%phim,  'phim', 'mg Chl/mg C','maximum effective chlorophyll to carbon photosynthesis ratio')
      call self%get_parameter(self%use_Si,'use_Si','',          'use silicate',default=.false.)
      call self%get_parameter(self%use_N2fix,'use_N2fix','',          'use N2 fixation',default=.false.)
      call self%get_parameter(self%use_Salinity,'use_Salinity','',          'use Salinity regulation of growth',default=.false.)
!===========================================================================================     
       ! DRAMA Variables  

      ! Parameters for Temperature regulations
      call  self%get_parameter(self%Q10alpha,   'Q10alpha',  'dl',  'Q10 for photosynthesis alpha; assumes this is affected by viscocity-limited processes',  default=1.3_rk)
      call  self%get_parameter(self%Q10enz,   'Q10enz',  'dl',  'Q10 for enzymes',  default=1.8_rk)
!      call  self%get_parameter(self%Q10mot,   'Q10mot',  'dl',  'Q10 for predation acting via increased swimming speeds with lower water viscosity',  default=1.3_rk)
      call  self%get_parameter(self%Q10up,   'Q10up',  'dl',  'Q10 for uptake kinetics',  default=1.3_rk)
      call  self%get_parameter(self%Tlow,   'Tlow',  'C',  'lowest temperature of the T-u curve before it tails off',  default=20._rk)
      call  self%get_parameter(self%Topt,   'Topt',  'deg C',  'optimal T for growth; reference temperature for UmRT',  default=32._rk)
      call  self%get_parameter(self%Ea,   'Ea',  'eV',  'activation energy for T-growth relationship',  default=0.5_rk)
      call  self%get_parameter(self%EH,   'EH',  'dl',  'adjustment for high-T tailing; larger value tails quicker',  default=5._rk)
      call  self%get_parameter(self%EL,   'EL',  'dl',  'adjustment for low-T tailing; more negative value tails quicker',  default=-5._rk)
            
      ! Parameters for Salinity regulations
      call  self%get_parameter(self%SCuH,   'SCuH',  'dl',  'output S-u curve control linked to cell health status; smaller numbers lessen impact of health',  default=0.5_rk)
      call  self%get_parameter(self%SH,   'SH',  'dl',  'output S-u curve control',  default=4._rk)
      call  self%get_parameter(self%SK,   'SK',  'dl',  'output S-u curve control',  default=0.4_rk)
      call  self%get_parameter(self%Smax,   'Smax',  '%o',  'max S at NPCu=1',  default=3._rk)
      call  self%get_parameter(self%Smin,   'Smin',  '%o',  'min S at NPCu=1',  default=1e-20_rk)
      call  self%get_parameter(self%Sopt,   'Sopt',  '%o',  'optimum S at NPCu=1',  default=1._rk)
     
       ! Parameters for pH regulations
      call  self%get_parameter(self%pHCuH,   'pHCuH',  'dl',  'H for control of pH-growth curve by cell health status',default=0.5_rk)
      call  self%get_parameter(self%pHH,   'pHH',  'dl',  'output shape control for pH-growth',  default=5._rk)
      call  self%get_parameter(self%pHK,   'pHK',  'dl',  'output shape control for pH-growth',  default=0.1_rk)
      call  self%get_parameter(self%pHmax,   'pHmax',  'pH',  'maximum pH for growth',  default=10._rk)
      call  self%get_parameter(self%pHmin,   'pHmin',  'pH',  'minimum pH for growth',  default=6._rk)
      call  self%get_parameter(self%pHopt,   'pHopt',  'pH',  'optimum pH for growth',  default=8._rk)
      
      ! Parameters for Protist quotas
      call  self%get_parameter(self%KQN,   'KQN',  'dl',  'control constant of quota curve for N:C',  default=10._rk)
      call  self%get_parameter(self%NCo,   'NCo',  'gN gC-1',  'protist minimum N-quota',  default=0.05_rk)
      call  self%get_parameter(self%NCopt,   'NCopt',  'gN gC-1',  'protist N:C for growth under optimal conditions',  default=0.15_rk)
      call  self%get_parameter(self%CCuH,   'CCuH',  'dl',  'H for control of CCu on growth rate',  default=4._rk)
      call  self%get_parameter(self%CCuK,   'CCuK',  'dl',  'K for control of CCu on growth rate',  default=0.2_rk)
      call  self%get_parameter(self%MCo,   'MCo',  'gC gC-1',  'minimum effective metabolite pool (there always being a residual level; this value also acts as a buffer against it going negative!)',  default=0.01_rk)
      call  self%get_parameter(self%MCopt,   'MCopt',  'gC gC-1',  'optimum metabolite pool',  default=0.2_rk)
      call  self%get_parameter(self%MCm,   'MCm',  'gC gC-1',  'maximum metabolite pool',  default=0.3_rk)
      call  self%get_parameter(self%MCconH,   'MCconH',  'dl',  'H for control of MC on growth rate',  default=2._rk) ! to protect against negative values of MC
      call  self%get_parameter(self%MCconK,   'MCconK',  'dl',  'K for control of MC on growth rate',  default=0.02_rk)

      call self%get_parameter(self%use_DFAA,'use_DFAA','',          'use DFAA',default=.false.)
      call self%get_parameter(self%use_allelop,'use_allelop','',          'use Allelopathy code',default=.false.)
      call self%get_parameter(self%PS_type,'PS_type','',          'C fixation/photsynthesis formulation 1: use ERSEM like equation; 2: use PS_z_avg from DRAMA equation',default=2)
      if (self%PS_type<1.or.self%PS_type>2) call self%fatal_error('initialize','PS_type only takes values  1 and 2')
      
      call  self%get_parameter(self%Um,   'Um',  'd-1',  'maximum growth rate at T=RT',  default=0.35_rk)
     
 
      !Rubisco parameters
      call  self%get_parameter(self%RubT,   'RubT',  'gC/gC/d',  'reference RuBisCO activity',  default=320._rk)
      call  self%get_parameter(self%RubuK,   'RubuK',  'dl',  'K for control of Rubisco synthesis linked to MC',  default=0.4_rk)
      call  self%get_parameter(self%RubuH,   'RubuH',  'dl',  'H for control of Rubisco synthesis linked to MC',  default=8._rk)
      call  self%get_parameter(self%CR,   'CR',  'dl',  'catabolic (basal) respiration quotient; the actual value is related to Umax on the argument that organisms with a higher umax also "live faster" and have a higher basal level of activity',  default=0.05_rk)
      call  self%get_parameter(self%RelPSm,   'RelPSm',  'dl',  'relative PSmax value to the value required to support Umax on phototrophy; RelPSm*RelUmPS*Umax gives the maximum net PE curve plateau value (note that Pqm is the gross PE curve plateau). NOTE, this value could be less than Umax (i.e. <1) if Umax can only be attained by mixotrophy',  default=3._rk)
      call  self%get_parameter(self%PScdeg,   'PScdeg',  'dl',  'photosystem (psapp) catabolism under C stress, relative to the core recycling rate: psapp is degraded at PScdeg*UmT*(1-MCcon) when PSmax > PSo and its C returns to the metabolite pool (0 = off: psapp only degraded under nutrient stress)',  default=0._rk)
      call  self%get_parameter(self%PSfmax,   'PSfmax',  'gC gC-1',  'maximum photosystem (psapp) share of total C (c + metc + psapp): psapp synthesis stops above it. The GPSm stop alone does not bind when 20*GPSm/(RubT*TCenz) > 1, e.g. diatoms with RelPSm > ~2.7 (1 = off)',  default=1._rk)
      call  self%get_parameter(self%RelUmPS,   'RelUmPS',  'dl',  'maximum growth rate supported by PS relative to Umax (if <1, the Umax can only be attained by mixotrophy) ;describes the value of RuBisCo activity',  default=1._rk)
      call  self%get_parameter(self%redco,   'redco',  'gC gN-1',  'C respired to support nitrate reduction through to intracellular ammonium',  default=1.71_rk)
      call  self%get_parameter(self%AR,   'AR',  'gC gN-1 d-1', 'anabolic respiration cost in terms of C for assimilation of internal NH4 (excluding that via NO3 reduction) into amino and nucleic acids.',  default=1.5_rk)
      call  self%get_parameter(self%PSo,   'PSo',  'gC gC-1 d-1', 'minimum Rubisco activity',    default=0.2_rk)
      
      !Chlorophyll parameters
      call  self%get_parameter(self%ChlCm,   'ChlCm',  'gChl gC-1',  'maximum cellular Chl:C ratio',  default=0.03_rk)
      call  self%get_parameter(self%ChlCo,   'ChlCo',  'gChl gC-1',  'minimum Chl:C',  default=0.001_rk)
      call  self%get_parameter(self%M,   'M',  'dl',  'scalar for controlling photoacclimation rate',  default=1.0_rk)
      call  self%get_parameter(self%Pii, 'Pii', 'dl', '?',default = 0.7_rk)
      call  self%get_parameter(self%PinhH, 'PinhH', 'dl', 'photoinhibition/damage curve shape factor',default = 0.7_rk)
      call  self%get_parameter(self%PinhK, 'PinhK', 'umol photon/m2/s', 'photoinhibition/damage curve factor; the lower the value the earlier inhibition develops',default = 500._rk)

      !Photosynthesis parameters 
      call  self%get_parameter(self%alpha,   'alpha',  '(m2g-1 chl.a)*( gC umol-1 photon)',  'alpha for photosynthesis in protist',  default=5e-06_rk)   
      call  self%get_parameter(self%KgDIC,   'KgDIC',  'mgC m-3',  'Kg for DIC use in Cfixation',  default=100._rk*CMass)
      
      !DOC leakage
      call  self%get_parameter(self%DOClkK,   'DOClkK',  'dl',  'K for control of DOC leakage',  default=0.1_rk)
      call  self%get_parameter(self%DOClkH,   'DOClkH',  'dl',  'H for control of DOC leakage',  default=2._rk)
      call  self%get_parameter(self%DOClko,   'DOClko',  'dl',  'minimum proportion of incoming C-fix that is leaked as DOC; actual % is affected by nutrient status',  default=0.03_rk)
      call  self%get_parameter(self%DOClkm,   'DOClkm',  'dl',  'maximum proportion of incoming C-fix that is leaked as DOC; actual % is affected by nutrient status',  default=0.2_rk)
      
      !DFAA
      if (self%use_DFAA) then
          call  self%get_parameter(self%AAuK,   'AAuK',  'dl',  'K for for controlling DFAA uptake',  default=0.05_rk)
          call  self%get_parameter(self%AAuH,   'AAuH',  'dl',  'Hill number for controlling DFAA uptake',  default=2._rk)
          call  self%get_parameter(self%RelUmAA,   'RelUmAA',  'dl',  'maximum growth rate supported by DFAA relative to Umax',  default=0.2_rk)
          call  self%get_parameter(self%AAlkK,   'AAlkK',  'dl',  'K value to control DFAA leakage',  default=2._rk)
          call  self%get_parameter(self%AAlkH,   'AAlkH',  'dl',  'Hill number to control DFAA leakage',  default=4._rk)
          call  self%get_parameter(self%KtAA,   'KtAA',  'mgC m-3',  'Kt for transport of DFAA',  default=(12*6)*1._rk)
          call  self%get_parameter(self%KiAA,   'KiAA',  'dl',  'K for increase (upturn) in DFAA transport potential',  default=0.2_rk)
          call  self%get_parameter(self%HiAA,   'HiAA',  'dl',  'H for increase (upturn) in DFAA transport potential',  default=2._rk)
          call  self%get_parameter(self%KtAAo,   'KtAAo',  'mgC m-3',  'AA maximum substrate affinity (minimum Kt) under full de-repression',  default=7.2_rk)
          call  self%get_parameter(self%AANC,   'AANC',  'gN gC-1',  'N:C of DFAA',  default=(1._rk*Nmass)/(6._rk*CMass))
          call  self%get_parameter(self%AAlkm,   'AAlkm',  'dl',  'maximum proportion of incoming N that is leaked as DFAA. This is affected by the value of NCu via an exponential function.',  default=0.2_rk)
      end if
      
      !C synthesis
      call  self%get_parameter(self%RelCPSo,   'RelCPSo',  'dl',  'minimum proportion of Umax to come via PS',  default=0.1_rk)
          
!     !Parameters for Allelopathy
      if (self%use_allelop) then 
        call  self%get_parameter(self%alloCCm,   'alloCCm',  'gC gC-1',  'maximum C in allelopath relative to total cell-C',  default=0.01_rk)
        call  self%get_parameter(self%alloCo,   'alloCo',  'gC gC-1',  'minimum proportion of total C as allelopath C',  default=0.0001_rk)
        call  self%get_parameter(self%alloLkH,   'alloLkH',  'dl',  'H for controlling leak as a function of relative alloCC and alloSyn',  default=5._rk)

        call  self%get_parameter(self%alloSynmpc,   'alloSynmpc',  'dl',  'maximum proportion of C-fixation flowing to allelopath-C',  default=0.001_rk)
        call  self%get_parameter(self%NalloH,   'NalloH',  'dl',  'H for controlling allelopath linked to NCu (lower the value that higher the rate for a given stress; 100 de facto switches the link off)',  default=6._rk)
        call  self%get_parameter(self%PalloH,   'PalloH',  'DL',  'H for controlling allelopath linked to PCu (lower the value that higher the rate for a given stress; 100 de facto switches the link off)',  default=2._rk)
        ! 2026-12-11 (Lake Erie Microcystis): options for N-rich toxins whose synthesis follows growth and N status
        ! (Orr & Jones 1998; Long et al. 2001; Van de Waal et al. 2009), with an explicit synthesis cost (as N2 fixation's
        ! redcoN2f). Defaults reproduce the original DRAMA formulation.
        call  self%get_parameter(self%allo_mode, 'allo_mode', '', 'allelopath synthesis: 0 = Cfix*C*(alloCo + alloSynmpc*max((1-NCu)^NalloH,(1-PCu)^PalloH)) (DRAMA, stress-induced); 1 = C_syn*(alloCo + alloSynmpc*NCu^NalloH*(1 + alloPk*(1-PCu)^PalloH)) (growth- and N-linked)', default=0)
        if (self%allo_mode<0 .or. self%allo_mode>1) call self%fatal_error('initialize','allo_mode only takes values 0 and 1')
        call  self%get_parameter(self%alloPk,   'alloPk',  'dl',  'allo_mode 1: maximum relative increase of synthesis under P stress (factor 1 + alloPk*(1-PCu)^PalloH)',  default=0._rk)
        call  self%get_parameter(self%alloResp, 'alloResp', 'gC gC-1', 'C respired per C of allelopath synthesised (added to anabolic respiration)',  default=0._rk)
        call  self%get_parameter(self%allo_lockNP, 'allo_lockNP', '', 'N and P bound in the cell allelopath (AlleloNC, AlleloPC of the allelopath module) are excluded from the N:C and P:C used for nutrient status', default=.false.)
        
        call self%register_dependency(self%id_AlleloPC,   'AlleloPC',  'gP gC-1',  'P:C of allelopath') !Taken from external allelopath module
        call self%register_dependency(self%id_AlleloNC,   'AlleloNC',  'gN gC-1',  'N:C of allelopath') !Taken from external allelopath module
        ! call  self%get_parameter(self%XalloC_decR,   'XalloC_decR',  'd-1',  'decay rate of external allelopath',  default=0.01_rk)

    end if
      
      !Nitrogen related
      call  self%get_parameter(self%NCm,   'NCm',  'gN gC-1',  'N:C that totally represses NH4 transport',  default=0.2_rk)
      
      ! DRAMA Variables - those need for phosphorus uptake

      call  self%get_parameter(self%PCopt,   'PCopt',  'gP gC-1',  'optimal P:C at T=RT',  default=0.004_rk)
      call  self%get_parameter(self%PCm,   'PCm',  'gP gC-1',  'P:C maximum quota',  default=0.05_rk)
      call  self%get_parameter(self%KdP,   'KdP',  'dl',  'K for decrease (downturn) in DIP transport potential',  default=1._rk)
      call  self%get_parameter(self%HdP,   'HdP',  'dl',  'H for decrease (downturn) in DIP transport potential',  default=4._rk)
      call  self%get_parameter(self%PCo,   'PCo',  'gP gC-1',  'P:C minimum quota',  default=0.005_rk)
      call  self%get_parameter(self%KiP,   'KiP',  'dl',  'K for increase (upturn) in DIP transport potential',  default=0.25_rk)
      call  self%get_parameter(self%HiP,   'HiP',  'dl',  'H for increase (upturn) in DIP transport potential',  default=4._rk)
      call  self%get_parameter(self%KtP,   'KtP',  'mgP m-3',  'Kt for DIP transport',  default=PMass)
      call  self%get_parameter(self%KtPo,   'KtPo',  'mgP m-3',  'DIP maximum substrate affinity (minimum Kt) under full de-repression',  default=3.1_rk)
      
      !Parameters needed for P loss processes      
      call  self%get_parameter(self%PCo,   'PCo',  'gP gC-1',  'P:C minimum quota',  default=0.005_rk)
      call  self%get_parameter(self%KQP,   'KQP',  'dl',  'control constant of quota curve for P:C',  default=0.1_rk)

      ! DOC uptake parameters
      call  self%get_parameter(self%HdDOC,   'HdDOC',  'dl',  'H for decrease (downturn) in C transport potential',  default=2._rk)
      call  self%get_parameter(self%HiDOC,   'HiDOC',  'dl',  'H for increase (upturn) in C transport potential',  default=2._rk)
      call  self%get_parameter(self%KdDOC,   'KdDOC',  'dl',  'K for decrease (downturn) in C transport potential',  default=0.1_rk)
      call  self%get_parameter(self%KiDOC,   'KiDOC',  'dl',  'K for increase (upturn) in C transport potential',  default=0.2_rk)
      call  self%get_parameter(self%KtDOC,   'KtDOC',  'mgC m-3',  'Kt for transport of DOC',  default=72._rk)
      call  self%get_parameter(self%KtDOCo,   'KtDOCo',  'mgC m-3',  'DOC maximum substrate affinity (minimum Kt) under full de-repression',  default=3._rk)
      call  self%get_parameter(self%RelUmDOC,   'RelUmDOC',  'dl',  'maximum growth rate supported by DOC relative to Umax',  default=0.9_rk)
      call  self%get_parameter(self%DOCuH,   'DOCuH',  'dl',  'H for control of DOC uptake',  default=4._rk)
      call  self%get_parameter(self%DOCuK,   'DOCuK',  'dl',  'K for control of DOC uptake',  default=0.1_rk)
      
      !N uptake parameters
      call  self%get_parameter(self%RelUmNO3,   'RelUmNO3',  'dl',  'maximum growth rate supported by NO3-N relative to Umax',  default=0.9_rk)
      call  self%get_parameter(self%NO3Copt,   'NO3Copt',  'gN gC-1',  'N:C for growth on NO3 under optimal conditions',  default=0.14_rk)
      call  self%get_parameter(self%PCoNCopt,   'PCoNCopt',  'gN gC-1',  'optimum N:C when P:C is minimum (PCu = 0)',  default=0.1_rk)
      call  self%get_parameter(self%KiN,   'KiN',  'dl',  'K for increase (upturn) in DIN transport potential',  default=0.5_rk)
      call  self%get_parameter(self%HiN,   'HiN',  'dl',  'H for increase (upturn) in DIN transport potential',  default=4._rk)
      call  self%get_parameter(self%KtNO3,   'KtNO3',  'mgN m-3',  'Kt for NO3 transport',  default=7._rk)
      call  self%get_parameter(self%KtNO3o,   'KtNO3o',  'mgN m-3',  'NO3 maximum substrate affinity (minimum Kt) under full de-repression',  default=3.5_rk)
      call  self%get_parameter(self%PCoNCm,   'PCoNCm',  'gN gC-1',  'maximum N:C when P:C is minimum (i.e. when PCu = 0)',  default=0.12_rk)
      call  self%get_parameter(self%NO3Cm,   'NO3Cm',  'gN gC-1',  'N:C that totally represses NO3 transport',  default=0.16_rk)
      call  self%get_parameter(self%KdN,   'KdN',  'dl',  'K for decrease (downturn) in DIN transport potential',  default=0.5_rk)
      call  self%get_parameter(self%HdN,   'HdN',  'dl',  'H for decrease (downturn) in DIN transport potential',  default=4._rk)
      
      call  self%get_parameter(self%RelUmNH4,   'RelUmNH4',  'dl',  'maximum growth rate supported by NH4-N relative to Umax',  default=1._rk)
      call  self%get_parameter(self%KtNH4,   'KtNH4',  'mgN m-3',  'Kt for NH4 transport',  default=7._rk)
      call  self%get_parameter(self%KtNH4o,   'KtNH4o',  'mgN m-3',  'NH4 maximum substrate affinity (minimum Kt) under full de-repression',  default=1.4_rk)
      
      if (self%use_Si) then
        ! DRAMA Variables - those need for silicate uptake
        call  self%get_parameter(self%SiCopt,   'SiCopt',  'gSi gC-1',  'optimal Si:C at T=RT for diatom growth',  default=0.1_rk)
        call  self%get_parameter(self%SiCm,   'SiCm',  'gSi gC-1',  'absolute Si:C maximum quota for diatom',  default=0.2_rk)
        call  self%get_parameter(self%SiCo,   'SiCo',  'gSi gC-1',  'Si:C minimum quota (diatoms) ',  default=0.02_rk)
        call  self%get_parameter(self%KtSi,   'KtSi',  'mgSi m-3',  'Kt for Si (diatoms) transport',  default=14._rk) ! 0.5*28 Don't know what the values come from but they were in DRAMA excel
        call  self%get_parameter(self%KSi,   'KSi',  'dl',  'control for Si (diatoms) uptake',  default=0.001_rk) ! 
        call  self%get_parameter(self%HSi,   'HSi',  'dl',  'H for Si (diatoms) uptake',  default=2._rk)
        call  self%get_parameter(self%betaSi,   'betaSi',  'dl',  'control for Si (diatoms) uptake',  default=2._rk)
        
      !Death related parameters
        call  self%get_parameter(self%DthSiCu,   'DthSiCu',  'd-1',  'death rate when SiCu =0',  default=4._rk)
        call  self%get_parameter(self%DthSiCuH,   'DthSiCuH',  'dl',  'shape factor for death related to SiCu',  default=10._rk)
      end if

      if (self%use_N2fix) then
        call  self%get_parameter(self%use_internal_N2up,   'use_internal_N2up',  'dl',  'flag for using internal N2 uptake',  default=.false.)
        call  self%get_parameter(self%Nitdr,   'Nitdr',  'dl',  'decay rate of nitrogenase activity, scaled to Um',  default=1.2_rk)
        call  self%get_parameter(self%Nitm,   'Nitm',  'dl',  'Maximum activity of nitrogenase, scaled to Um and NCm',  default=4.0_rk)
        call  self%get_parameter(self%Nitms,   'Nitms',  'd-1',  'Maximum rate of increase of nitrogenase activity',  default=1.2_rk)
        call  self%get_parameter(self%Nitks,   'Nitks',  'gN gC-1 d-1',  'Rate of nitrogenase synthesis compared to max possible',  default=0.01_rk)
        call  self%get_parameter(self%O2inhib,   'O2inhib',  'd-1',  'oxygen inhibition factor for nitrogenase activity',  default=100._rk)

        !call  self%get_parameter(self%O2inhib,   'O2inhib',  'd-1',  'oxygen inhibition factor for nitrogenase activity ',  default=100_rk)
        call  self%get_parameter(self%redcoN2f,   'redcoN2f',  'gC gN-1',  'C respired in order to support the reduction of N2 to intracellular ammonium',  default=6.17_rk)
        call  self%get_parameter(self%Cres1,   'Cres1',  'gN gC-1',  'Value of N:C when there are no C reserves',  default=0.2_rk)
        call  self%get_parameter(self%Cres2,   'Cres2',  'dl',  'Constant for computing C reserves',  default=0.001_rk)
        call  self%get_parameter(self%nit_fac,   'nit_fac',  'dl',  'factor for initiation of N2 fixation relative to the minimum NC quota', default=1.1_rk)
        call  self%get_parameter(self%RelUmN2,   'RelUmN2',  'dl',  'maximum growth rate supported by N2 relative to Umax',  default=0.6_rk)
        call  self%get_parameter(self%KtN2,   'KtN2',  'mgN m-3',  'Kt for N2 transport',  default=7._rk)
        call  self%get_parameter(self%KtN2o,   'KtNN2o',  'mgN m-3',  'N2 maximum substrate affinity (minimum Kt) under full de-repression',  default=3.5_rk)
        call  self%get_parameter(self%N2Copt,   'N2Copt',  'gN gC-1',  'N:C for growth on N2 under optimal conditions',  default=0.13_rk, minimum=self%NCo)
        call  self%get_parameter(self%N2Cm,   'N2Cm',  'gN gC-1',  'N:C that totally represses N2 transport',   minimum=self%N2Copt) !default=0.10_rk,
        call  self%get_parameter(self%KdN2,   'KdN2',  'dl',  'K for decrease (downturn) in N2 transport potential ',  default=0.7_rk)
        call  self%get_parameter(self%HdN2,   'HdN2',  'dl',  'H for decrease (downturn) in N2 transport potential ',  default=5._rk)
        call  self%get_parameter(self%KdN2o,   'KdN2o',  'dl',  'K for decrease (downturn) in N2 transport potential due to oxygen',  default=0.2_rk)
        call  self%get_parameter(self%HdN2o,   'HdN2o',  'dl',  'H for decrease (downturn) in N2 transport potential due to oxygen',  default=7._rk)
        call  self%get_parameter(self%O2_fac,   'O2_fac',  'dl',  'fill',  default=0.5_rk)
  

      end if
      
      !Death related parameters
      call  self%get_parameter(self%Dtho,   'Dtho',  'd-1',  'minimum (default) death rate',  default=0.01_rk)
      call  self%get_parameter(self%DthPCu,   'DthPCu',  'd-1',  'death rate when PCu =0',  default=0.05_rk)
      call  self%get_parameter(self%DthPCuH,   'DthPCuH',  'dl',  'shape factor for death related to PCu',  default=10._rk)
      call  self%get_parameter(self%DthCCu,   'DthCCu',  'd-1',  'death rate when CCu =0',  default=0.05_rk)
      call  self%get_parameter(self%DthCCuH,   'DthCCuH',  'dl',  'shape factor for death related to CCu',  default=10._rk)
      call  self%get_parameter(self%DthNCu,   'DthNCu',  'd-1',  'death rate when NCu =0',  default=0.05_rk)
      call  self%get_parameter(self%DthNCuH,   'DthNCuH',  'dl',  'shape factor for death related to NCu',  default=10._rk)
      call  self%get_parameter(self%DthpH,   'DthpH',  'dl',  'scalar for death impact of high pH',  default=0.05_rk)
      call  self%get_parameter(self%DthpHH,   'DthpHH',  'dl',  'curve former for death link to pH; 1 is linear; high values become increasing curvilinear',  default=6._rk)
      call  self%get_parameter(self%DthT,   'DthT',  'd-1',  'death rate when Treg =0 and TK>TKopt',  default=5._rk)
      call  self%get_parameter(self%DthTH,   'DthTH',  'dl',  'shape factor for death related to high T',  default=5._rk)
      call  self%get_parameter(self%DthS,   'DthS',  'd-1',  'death rate when Sreg =0 ',  default=0.1_rk)
      call  self%get_parameter(self%DthSH,   'DthSH',  'dl',  'shape factor for death related to salinity',  default=4._rk)
      
      ! Buoyancy related parameters
      call  self%get_parameter(self%ASH, 'ASH', 'dl', 'relative nutrient status (e.g. NCu) associated with neutral buoyancy', default=0._rk) 
      call  self%get_parameter(self%ASK, 'ASK','dl', 'curve shape for ascent vs nutrient status', default=5._rk) 
      call  self%get_parameter(self%ASm, 'ASm', 'm d-1', 'maximum ascent rate with buoyancy', default=10._rk) 
      
      !particulate vs dissolved fraction of release
      call  self%get_parameter(self%part_frac, 'diss_frac', 'dl', 'fraction of mortality that is particulate', default=0.5_rk) 


!==========================================================================================
      ! Register state variables (defined in type_ersem_pelagic_base)
      call self%initialize_ersem_base(sedimentation=.true.)
      call self%add_constituent('c',1.e-4_rk,   c0)
      
      ! DRAMA carbon constituents - ratios from microcystis setup
      call self%add_constituent('metc',1.e-4_rk*qmetCRPIcX_drama,   c0*qmetCRPIcX_drama)
      ! call self%add_constituent('alloc',1.e-6_rk*qallocRPIcX_drama,   c0*qallocRPIcX_drama)
      call self%add_constituent('psapp',1.e-4_rk*qPSappRPIcX_drama,   c0*qPSappRPIcX_drama)
      call self%add_constituent('n',1.26e-6_rk, c0*self%NCopt/NMass) !  *qnrpicX for redfield initial values
      call self%add_constituent('p',4.288e-8_rk,c0*self%PCopt/PMass)   ! *qprpicX for redfield initial values
      call self%add_constituent('f',5.e-6_rk,   0.0_rk)  ! NB this does nothing if iron support is disabled.
      call self%add_constituent('chl',3.e-6_rk, c0*self%ChlCm*0.8)
      
      if (self%use_Si) call self%add_constituent('s',1.e-6_rk,c0*self%SiCopt/SiMass)
     ! if (self%use_allelop) call self%add_constituent('alloc',1.e-6_rk, c0*self%alloCo*2, qn = 0.001/NMass, qp = 0.002/PMass) ! make it minimum value
      if (self%use_allelop) call self%add_constituent('alloc',1.e-6_rk, c0*self%alloCo*2) !, qn = self%alloNC/NMass, qp = self%alloPC/PMass) ! make it minimum value
      ! Register links to external nutrient pools.
      if (self%use_N2fix)then 
        if (self%use_internal_N2up .eqv. .false.) then
            call self%add_constituent('X',1.e-6_rk,c0*self%NCopt/NMass)
        end if
      end if
      call self%register_state_dependency(self%id_N1p,'N1p','mmol P/m^3','phosphate')
      call self%register_state_dependency(self%id_N3n,'N3n','mmol N/m^3','nitrate')
      call self%register_state_dependency(self%id_N4n,'N4n','mmol N/m^3','ammonium')
      if (self%use_Si) call self%register_state_dependency(self%id_N5s,'N5s','mmol Si/m^3','silicate')
!      if (use_iron)    call self%register_state_dependency(self%id_N7f,'N7f','umol Fe/m^3','inorganic iron')
      if (self%use_allelop) call self%register_state_dependency(self%id_Xalloc,'Xalloc','mg C/m^3','environmental allelopathic carbon compound')
      ! Register links to external labile dissolved organic matter pools (sink for excretion and lysis).
      call self%register_state_dependency(self%id_R1c,'R1c','mg C/m^3',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_R1p,'R1p','mmol P/m^3','dissolved organic phosphorus')
      call self%register_state_dependency(self%id_R1n,'R1n','mmol N/m^3','dissolved organic nitrogen')

      ! Register links to external semi-labile dissolved organic matter pool (sink for excretion and lysis).
      call self%register_state_dependency(self%id_R2c,'R2c','mg C/m^3','semi-labile dissolved organic carbon')

      ! Register links to external particulate organic matter pools (sink for dead phytoplankton).
      ! At run-time, these can be coupled to any available pools (e.g., R4, R6, R8 in ERSEM)
      call self%register_state_dependency(self%id_RPc,'RPc','mg C/m^3',   'particulate organic carbon')
      call self%register_state_dependency(self%id_RPp,'RPp','mmol P/m^3', 'particulate organic phosphorus')
      call self%register_state_dependency(self%id_RPn,'RPn','mmol N/m^3', 'particulate organic nitrogen')
      if (self%use_Si) call self%register_state_dependency(self%id_RPs,'RPs','mmol Si/m^3','particulate organic silicate')
!      if (use_iron)    call self%register_state_dependency(self%id_RPf,'RPf','umol Fe/m^3','particulate organic iron')

      ! Automatically hook up all components of external particulate organic matter,
      ! by obtaining them from a single named model "RP". This takes away the need to couple each RP?
      ! constituent individually.
      call self%request_coupling_to_model(self%id_RPc,'RP','c')
      call self%request_coupling_to_model(self%id_RPn,'RP','n')
      call self%request_coupling_to_model(self%id_RPp,'RP','p')
      if (_VARIABLE_REGISTERED_(self%id_RPs)) call self%request_coupling_to_model(self%id_RPs,'RP','s')
      if (_VARIABLE_REGISTERED_(self%id_RPf)) call self%request_coupling_to_model(self%id_RPf,'RP','f')

      ! Register links to external total dissolved inorganic carbon, dissolved oxygen pools
      call self%register_state_dependency(self%id_O2o,'O2o','mmol O_2/m^3','oxygen')
      call self%register_state_dependency(self%id_O3c,'O3c','mmol C/m^3','carbon dioxide')
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)

     
      !=========================================================
      !DRAMA diagnostics
      call self%register_diagnostic_variable(self%id_Cu,   'Cu',  'gC/gC/d', 'carbon specific growth rate')
      call self%register_diagnostic_variable(self%id_UmT,   'UmT',  'd-1', 'maximum growth rate corrected for T')
      !Metabolite C and Core C
      call self%register_diagnostic_variable(self%id_CatCO2,   'CatCO2',  'mgC m-3 d-1', 'catabolic respration from metabolic pool')
      call self%register_diagnostic_variable(self%id_CatRCC,   'CatRCC',  'mgC m-3 d-1', ' catabolic respiration from core biomass (starvation response)')
      call self%register_diagnostic_variable(self%id_AnaCO2,   'AnaCO2',  'mgC m-3 d-1',  'anabolic CO2 production')
      call self%register_diagnostic_variable(self%id_DthCC,   'DthCC',  'mgC m-3 d-1',  'loss of C from CC through death')
      call self%register_diagnostic_variable(self%id_DthmC,   'DthmC',  'mgC m-3 d-1',  'loss of C from mC through death')
      call self%register_diagnostic_variable(self%id_C_syn,   'C_syn',  'mgC m-3 d-1', ' net growth of population C-biomass using C from the MC pool')
      
      ! Rubisco
      call self%register_diagnostic_variable(self%id_PSmax,   'PSmax',  'gC gC-1 d-1', 'maximum Cfixation from Rubisco content [mgC/m3/d / mgC/m3 = gC/gC/d]')
      call self%register_diagnostic_variable(self%id_PS,   'PS',  'gC gC-1 d-1', 'Photosynthesis rate')
      !DFAA
      call self%register_diagnostic_variable(self%id_DthPS,   'DthPS',  'mgC m-3 d-1', 'loss of Rubisco in the protist population by death')
 
      !In phosphorus ODE
      call self%register_diagnostic_variable(self%id_Preg,   'Preg',  'mmolP d-1',  'if P:C exceeds PCmax then this excess is voided')
      call self%register_diagnostic_variable(self%id_DthP,   'DthP',  'mmolP m-3 d-1',  'loss of P through death')
      
      !In Nitrogen ODE
      call self%register_diagnostic_variable(self%id_DthN,   'DthN',  'mmolN m-3 d-1',  'loss of N through death')
      call self%register_diagnostic_variable(self%id_Nreg,   'Nreg',  'mmolN m-3 d-1',  'NH4 release by regeneration')
      ! Silica ODE
      if (self%use_Si) then
        call self%register_diagnostic_variable(self%id_DthSi,   'DthSi',  'mmolSi m-3 d-1',  'loss of Si through death')
      end if

      ! allelopathy diagnostics
      if (self%use_allelop) then
      call self%register_diagnostic_variable(self%id_alloCC,   'alloCC',  'gC gC-1',  'proportion of cell-C as internal allelopath-C')
        ! call self%register_diagnostic_variable(self%id_alloCell,   'alloCell',  'pgC cell-1',  'allelopath content per cell')
        call self%register_diagnostic_variable(self%id_alloClk,   'alloClk',  'mgC m-3 d-1',  'leakage of alloC, inpart with cell death, and otherwise to balance synthesis and production with a maximum content')
        call self%register_diagnostic_variable(self%id_alloCon,   'alloCon',  'dl',  'control of allelopath synthesis by NCu and/or PCu')
        ! call self%register_diagnostic_variable(self%id_alloNlk,   'alloNlk',  'mgN m-3 d-1',  'leak of N with allelopath')
        ! call self%register_diagnostic_variable(self%id_alloPlk,   'alloPlk',  'mgP m-3 d-1',  'leak of P with allelopath')
        call self%register_diagnostic_variable(self%id_alloSyn,   'alloSyn',  'mgC m-3 d-1',  'synthesis of allelopath')
      end if
      ! Environmental regulations
      call self%register_diagnostic_variable(self%id_Sreg,   'Sreg',  'dl',  'quotient for the impact of S upon growth')
      call self%register_diagnostic_variable(self%id_Treg,   'Treg',  'dl',  'quotient for the impact of Temp upon growth')
      call self%register_diagnostic_variable(self%id_pHreg,   'pHreg',  'dl',  'quotient for the impact of pH upon growth')
      call self%register_diagnostic_variable(self%id_Hlth,   'Hlth',  'dl',  'quotient for the impact of metabolic state upon growth')
      !Useful diagnostics
      call self%register_diagnostic_variable(self%id_PC,   'PC',  'gP gC-1',  'protist P:C')
      call self%register_diagnostic_variable(self%id_PCu,   'PCu',  'dl',  'P:C status of cell; 1 is maximum (good)')
      call self%register_diagnostic_variable(self%id_NC,   'NC',  'gN gC-1',  'protist N:C')
      if (self%use_Si) call self%register_diagnostic_variable(self%id_SiC,   'SiC',  'gSi gC-1',  'protist Si:C')
      call self%register_diagnostic_variable(self%id_NCu,   'NCu',  'dl',  'N:C status of cell; 1 is maximum (good)')
      call self%register_diagnostic_variable(self%id_SiCu,   'SiCu',  'dl',  'Si:C status of cell; 1 is maximum (good)')
      call self%register_diagnostic_variable(self%id_CCu,   'CCu',  'dl',  'C-status related to the size of the MC pool (1 is a high status, 0 is poor status; Cf NCu, PCu SiCu)')
      call self%register_diagnostic_variable(self%id_Chlth,   'Chlth',  'dl',  'C-status related to the size of the carbon pool (1 is a high status, 0 is poor status; Cf NCu, PCu SiCu)')
      call self%register_diagnostic_variable(self%id_ChlC,   'ChlC',  'gChl gC-1',  'protist cellular Chl:C ratio')
      call self%register_diagnostic_variable(self%id_alphaT,   'alphaT',  'm2 gChl-1 gC umol-1 photon',  'alpha corrected for T')
      call self%register_diagnostic_variable(self%id_Pinh,   'Pinh',  'dl',  'quotient for thecontrol of photodamage/photoinhibition')
      call self%register_diagnostic_variable(self%id_Dth,   'Dth',  'd-1',  'death rate')
      call self%register_diagnostic_variable(self%id_protCTot,   'protCTot',  'mgC m-3',  '(total) protist C-biomass')
      call self%register_diagnostic_variable(self%id_Cfix,   'Cfix',  'gC gC-1 d-1',  'gross photosynthesis rate')
      call self%register_diagnostic_variable(self%id_upP,   'upP',  'gP gC-1 d-1',  'carbon specific DIP uptake rate')
      call self%register_diagnostic_variable(self%id_upNO3,   'upNO3',  'gN gC-1 d-1',  'carbon specific NO3 uptake rate')
      call self%register_diagnostic_variable(self%id_upNH4,   'upNH4',  'gN gC-1 d-1',  'carbon specific NH4 uptake rate')
      call self%register_diagnostic_variable(self%id_MC,   'MC',  'gC gC-1',  'metabolite C within Protists')
      call self%register_diagnostic_variable(self%id_RelMC,   'RelMC',  'dl',  'Relative metabolite C within Protists')
      call self%register_diagnostic_variable(self%id_NH4Qv, 'NH4Qv','dl','relative value of quota between optimum and maximum for NH4; used to control (de)repression of uptake (i.e. modulated port) between 0 and maximum (dl)')
      call self%register_diagnostic_variable(self%id_NH4Qt,  'NH4Qt','dl','relative value of quota between optimum and minimumfor NH4; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt)')
      call self%register_diagnostic_variable(self%id_AfNH4, 'AfNH4','mgN m-3 ','NH4 affinity')
      call self%register_diagnostic_variable(self%id_APNH4, 'APNH4' ,'gN gC-1 d-1','acqusiton potential for NH4')                         
      call self%register_diagnostic_variable(self%id_NO3Qv, 'NO3Qv','dl','relative value of quota between optimum and maximum for NO3; used to control (de)repression of uptake (i.e. modulated transport) between 0 and maximum (dl)')
      call self%register_diagnostic_variable(self%id_NO3Qt, 'NO3Qt','dl','relative value of quota between optimum and minimumfor NO3; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt)')
      call self%register_diagnostic_variable(self%id_AfNO3, 'AfNO3','mgN m-3 ','NO3 affinity')
      call self%register_diagnostic_variable(self%id_APNO3,  'APNO3'  ,'gN gC-1 d-1','cqusiton potential for NO3')                     
      call self%register_diagnostic_variable(self%id_PQv, 'PQv','dl','relative value of quota between optimum and maximum; used to control (de)repression of uptake (i.e. modulated transport) between 0 and maximum (dl)')
      call self%register_diagnostic_variable(self%id_PQt, 'PQt','dl','relative value of quota between optimum and minimum; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt)')
      call self%register_diagnostic_variable(self%id_AfP, 'AfP','mgP m-3 ','DIP affinity, increases as Q decreases below Qopt ')
      call self%register_diagnostic_variable(self%id_APP, 'APP','gP gC-1 d-1','acqusiton potential for DIP')
      call self%register_diagnostic_variable(self%id_MCcon, 'MCcon','dl','availability of metabolites for support of leakage and synthesis')
      if (self%use_Si) call self%register_diagnostic_variable(self%id_VSi,'VSi','gSi gC-1 d-1','potential transport rate of Si to compute SCu')
      if (self%use_Si) call self%register_diagnostic_variable(self%id_upSiCon,'upSiCon','temp','temp variable for Si uptake')
      call self%register_diagnostic_variable(self%id_AS, 'AS',  'm d-1',     'ascent rate with buoyancy linked to nutrient status. At the value of NCu=ASH, this value is zero (neutral buoyancy', source=source_get_vertical_movement)    

      if (self%use_N2fix) then
        if (self%use_internal_N2up) then
            call self%register_diagnostic_variable(self%id_AfN2,   'AfN2',  'gN gC-1 d-1',  'N2 affinity')
            call self%register_diagnostic_variable(self%id_APN2,   'APN2',  'gN gC-1 d-1',  'acqusiton potential for N2')
            call self%register_diagnostic_variable(self%id_N2Qv, 'N2Qv','dl','relative value of quota between optimum and maximum for N2; used to control (de)repression of uptake (i.e. modulated transport) between 0 and maximum (dl)')
            call self%register_diagnostic_variable(self%id_N2Qt, 'N2Qt','dl','relative value of quota between optimum and minimumfor N2; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt)')
            call self%register_diagnostic_variable(self%id_O2inhib_N2, 'O2inhib_N2','dl','relative value of O2 inhibition for N2; used to control (de)repression of N2 fixation')
            call self%register_diagnostic_variable(self%id_Cu_noN2, 'Cu_noN2','dl','value of Cu to control  O2 inhibition')

      else
            call self%register_diagnostic_variable(self%id_Cresv,   'Cresv',  'dl',  'Availability of C for metabolism')
            call self%register_diagnostic_variable(self%id_NTR_syn,   'NTR_syn',  'gN gC-1 d-2',  'Nitrogenase synthesis rate')
            call self%register_diagnostic_variable(self%id_NTR_d,   'NTR_d',  'gN gC-1 d-2',  'Nitrogenase decay rate')
            call self%register_diagnostic_variable(self%id_NTRmax,   'NTRmax',  'gN gC-1 d-1',  'Maximum Nitrogenase content')
            call self%register_diagnostic_variable(self%id_NTR_c,   'NTR_c',  'gN gC-1 d-1',  'Nitrogenas normalised to carbon content')
      end if
            call self%register_diagnostic_variable(self%id_N2fix,   'N2fix',  'gN gC-1 d-1',  'N2 fixation')
            call self%register_diagnostic_variable(self%id_act_N2fix,   'act_N2fix',  'mgN m-3 d-1',  'N2 fixation')
    endif        

      
      !Register diagnostics similar to ERSEM standard output and to create budgets
      call self%register_diagnostic_variable(self%id_fPIdPSapp,'fPIdPSapp', 'mgC m-3 d-1',  'Loss of carbon from metabolite C tp rubisco via degradation and synthesis')
      call self%register_diagnostic_variable(self%id_fdPSappR2, 'fdPSappR2','mg C m-3 d-1', 'Loss of carbon from Rubisco to semi-labile DOC due to death')
      call self%register_diagnostic_variable(self%id_fR1PIc, 'fR1PIc','mg C m-3 d-1',   'Uptake of DOC by osmotrophy ')
      call self%register_diagnostic_variable(self%id_fO3PIc,   'fO3PIc',  'mgC m-3 d-1', 'flows in of inorganic C into the population MC')     
      call self%register_diagnostic_variable(self%id_fPIO3c, 'fPIO3c',  'mgC m-3 d-1',     'loss to DIC through respiration ')
      call self%register_diagnostic_variable(self%id_fN1PIp,   'fN1PIp',  'mmolP m-3 d-1',  'uptake of dissolved phosphate')
      call self%register_diagnostic_variable(self%id_fN3PIn,   'fN3PIn',  'mmolN m-3 d-1',  'uptake of NO3 into protist biomass')
      call self%register_diagnostic_variable(self%id_fN4PIn,   'fN4PIn',  'mmolN m-3 d-1',  'uptake of NH4 into biomass')
      if (self%use_Si) call self%register_diagnostic_variable(self%id_fN5PIs,'fN5PIs','mmol Si/m^3/d','uptake of Si')
      call self%register_diagnostic_variable(self%id_fPIR1c,   'fPIR1c',  'mg C m-3 d-1',  'release of labile DOC')
      call self%register_diagnostic_variable(self%id_fPIR2c,'fPIR2c','mg C/m^3/d','loss to semi-labile DOC')
      call self%register_diagnostic_variable(self%id_fPIR1n,   'fPIR1n',  'mmolN m-3 d-1',  'release of labile DON')
      call self%register_diagnostic_variable(self%id_fPIR1p,   'fPIR1p',  'mmolP m-3 d-1',  'release of labile DOP')
      call self%register_diagnostic_variable(self%id_fPIRPc,   'fPIRPc',  'mg C m-3 d-1',  'release of POC')
      call self%register_diagnostic_variable(self%id_fPIRPn,   'fPIRPn',  'mmolN m-3 d-1',  'release of PON')
      call self%register_diagnostic_variable(self%id_fPIRPp,   'fPIRPp',  'mmolP m-3 d-1',  'release of POP')
      if (self%use_Si) call self%register_diagnostic_variable(self%id_fPIRPs,'fPIRPs','mmol Si/m^3/d','loss to POSi')
      



      !test diagnostics useful for easier debugging
      call self%register_diagnostic_variable(self%id_test1,   'test1',  'dl',  'test1')
      call self%register_diagnostic_variable(self%id_test2,   'test2',  'dl',  'test2')
      call self%register_diagnostic_variable(self%id_test3,   'test3',  'dl',  'test3')
      call self%register_diagnostic_variable(self%id_test4,   'test4',  'dl',  'test4')
      call self%register_diagnostic_variable(self%id_test5,   'test5',  'dl',  'test5')
      call self%register_diagnostic_variable(self%id_test6,   'test6',  'dl',  'test6')
      
      !===========================================================
      ! Register environmental dependencies (temperature, shortwave radiation)
      call self%register_dependency(self%id_parEIR,standard_variables%downwelling_photosynthetic_radiative_flux)
      call self%register_dependency(self%id_ETW,standard_variables%temperature) 

      ! DRAMA salinity dependency
      call self%register_dependency(self%id_X1X,standard_variables%practical_salinity)

      ! DRAMA pH dependencies 
      call self%register_dependency(self%id_phx,standard_variables%ph_reported_on_total_scale)

      ! Link to atmospheric CO2 (only if using CO2-enhanced primary production).
      if (self%cenh) call self%register_dependency(self%id_pco2a3,standard_variables%mole_fraction_of_carbon_dioxide_in_air)


         
      ! DRAMA daily rolling mean  PAR
      call self%register_dependency(self%id_parEIR_mean, temporal_mean(self%id_parEIR, period=86400._rk, resolution=3600._rk,missing_value=0.0_rk))
      call self%register_diagnostic_variable(self%id_parEIR_mean_diag, 'PAR_dmean',  'W/m2', '1-day running mean of downwelling_photosynthetic_radiative_flux')
      
      ! DRAMA carbon constituents for light extinction
      call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
         self%id_c,scale_factor=EPS,include_background=.true.)
      call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
         self%id_metc,scale_factor=EPS,include_background=.true.)
      if (self%use_allelop) call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
          self%id_alloc,scale_factor=EPS,include_background=.true.)
      call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
          self%id_PSapp,scale_factor=EPS,include_background=.true.)

      call self%add_to_aggregate_variable(particulate_organic_absorption_coefficient, &
         self%id_chl,scale_factor=iopABS,include_background=.true.)
      call self%add_to_aggregate_variable(particulate_organic_backscatter_coefficient, &
         self%id_chl,scale_factor=iopBBS,include_background=.true.)
         
       ! Link so that can get concentration on allelopath in prey for zooplankton module  
      if (self%use_allelop) call self%add_to_aggregate_variable(total_alloc_in_pp,self%id_alloc)

   end subroutine

   subroutine do(self,_ARGUMENTS_DO_)

      class (type_ersem_drama_primary_producer),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

   ! !LOCAL VARIABLES:
      real(rk) :: ETW,parEIR         ! Water temperaure and light
      real(rk) :: c, p, n, s, Chl    ! Concentrations including background (used in source terms)
      real(rk) :: cP,pP,nP,sP, ChlP  ! Concentrations excluding background (used in sink terms)
      real(rk) :: N5s,N1pP,N3nP,N4nP ! Ambient nutrient concentrations
      real(rk) :: Sal, pHx           ! DRAMA salinity and pH
      real(rk) :: pco2a3,cenh        ! enhancement of atmospheric CO2 on photosynthesis
      !real(rk) :: pe_RP             ! Used in ERSEM - kept here for now


      !DRAMA variables
      real (rk) ::  metc, metcP, R1c, R2c, O3c,  PSapp, PSappP, X !R1n, R1p,
      real (rk) :: protCTot, protCTotP, PC, NC, ChlC, MC                                           !Initial values/ratios
      real (rk) :: KQPT, PCu, CCu,NCu
      real (rk) :: NPCu
      real (rk) :: RelMC, MCcon ! for MC negative values
      real (rk) :: UmT, UmOp,PSmax, alphaT, PS, AfTDIC, Cfix, CO2_fix, Cu              !Cfix
      real (rk) :: RubAc, PSappCon, GPSm, PSapp_s, PSapp_deg, PSapp_syn,dPSapp         !Rubisco related
      real (rk) :: DthPS, PCuDth, Dth, DthP, DthmC, CCuDth, NCuDth, pHDth, TDth, SDth  !Death
      real (rk) :: leakC, leakCon, DOC_lk, DOCvoid, DOMClk, DOClk                      !DOC leakage
      real (rk) :: AALQt, AfAAL, AfTAAL, AAHQt, AfAAH, AfTAAH, AAuCon, APoptAA     !DFAA related
      real (rk) :: APAA, upAA_C, upAA_N, acNtot, AAN_o,AAN_out, AAC_out, DFAA_Clk  !DFAA related
      real (rk) :: C_syn
      real (rk) :: BR, anaR, AnaCO2, CO2reg, CatCO2, CatRCC                        !Respiration
      real (rk) :: PCoptT, APoptP, PQV,APP_pot, APP, PQt, AfP, AfTP, upP, DIPup    !P uptake
      real (rk) ::  Preg                                                           !P loss
      real (rk) :: TCup, TK, TKL, TKopt, Treg, ATK, TCalpha, TCenz                 !temperature related
      real (rk) :: DthCC, GCu, GCu_f
      real (rk) :: PSpot
      real (rk) :: upNO3, upNH4, upN2 !, DOCnup, DOCpup
      real (rk) :: APoptNO3, trans, NO3CPopt, NO3Qt, AfNO3, AfTNO3, NO3CPm, NO3Qv, APNO3_p, APNO3
      real (rk) :: APoptNH4, NH4CPopt, NH4Qt, AfNH4, AfTNH4, NH4CPm, NH4Qv, APNH4_p, APNH4
      real (rk) :: APoptN2, N2CPopt, N2Qt, AfN2, AfTN2, N2CPm, N2Qv, APN2_p, APN2
      real (rk) :: NO3up, NH4up, N2up, NH4_reg, DthN 
      real (rk) :: ChlCmOp, Pinh, Chl_syndeg,dChl, DthChl, Chl_syn, Chl_deg
      real (rk) :: test1, test2, test3, test4
      real (rk) :: upDOC, APoptDOC, DOCQt, AfDOC, AfTDOC, DOCCPm, DOCQv, APDOC, DOCuCon, DOCgro,APDOC_c  ! DRAMA DOC uptake 
      real(rk) :: NTRks, NTRms, NTRmax, NTR_d, NTRrd, NTRred, NTR_syn, O2_in, N2fix, act_N2fix, Cresv, N2_res, NTRdr, NTR_Dth, O2lim, O2inhib_N2,anaR_noN2, Cu_noN2,ana_no_n2, norm
      

     ! DRAMA local variables
    ! Salinity regulation
      real(rk) :: rSmin,cSmin, Sreg, Smaxop, Sminop
      real(rk) :: rSmax,cSmax
    ! pH regulation
      real(rk) :: rpHmin,cpHmin, pHreg, pHmaxop, pHminop
      real(rk) :: rpHmax,cpHmax
      real(rk) :: Hlth, Chlth ! New health modifyers
      real(rk) :: parEIRmean ! Daily running mean of PAR
      real(rk) :: Crecy
     ! DRAMA Diatoms Si component 
      real(rk) :: SiC, SiCu,NSiCu, NPSiCu, PSiCu
      real(rk) :: APoptSi, AftSi
      real(rk) :: SiCuDth=0._rk,Siup=0._rk,upSi=0._rk
      real(rk) :: DthSi,upSiCon ,VSi 
      real(rk) :: alloSyn, alloCC,alloCCp, alloCell, alloClk, alloCon, alloNlk, alloPlk, alloC, alloCP,AlleloNC,AlleloPC
      real(rk) :: ox
      real(rk),parameter :: onedayX = 1.0_rk

      ! Enter spatial loops (if any)
      _LOOP_BEGIN_

         ! Retrieve local biomass (carbon, phosphorus, nitrogen, chlorophyll concentrations).

         ! Concentrations including background (used in source terms)

         _GET_WITH_BACKGROUND_(self%id_c,c)
         _GET_WITH_BACKGROUND_(self%id_metc,metc)
         _GET_WITH_BACKGROUND_(self%id_psapp,PSapp)
         _GET_WITH_BACKGROUND_(self%id_p,p)
         _GET_WITH_BACKGROUND_(self%id_n,n)
         _GET_WITH_BACKGROUND_(self%id_chl,Chl)
         
         
         ! Convert from FABM units (mmol m-3) to DRAMA units (components are in mg m-3) 
         p=p*PMass
         n=n*NMass

         ! Concentrations excluding background (used in sink terms)
         _GET_(self%id_metc,metcP)
         _GET_(self%id_c,cP)
         _GET_(self%id_p,pP)
         _GET_(self%id_n,nP)
         _GET_(self%id_chl,ChlP)
         _GET_(self%id_PSapp,PSappP)
     
        ! Convert from FABM units (mmol m-3) to DRAMA units (components are in mg m-3) 
         pP  = pP*PMass
         nP = nP*NMass
 

         ! Retrieve ambient nutrient concentrations and convert to  from mmol m-3 to mg m-3
         _GET_(self%id_N1p,N1pP)       !Phosphate
         _GET_(self%id_N3n,N3nP)       !Nitrate  
         _GET_(self%id_N4n,N4nP)       !Ammonium

         N4nP = N4nP*NMass
         N3nP = N3nP*NMass
         N1pP = N1pP*PMass

         if (self%use_allelop) then 
             ! retrieve ambient Allelopath concentrations
            !  _GET_(self%id_XalloC,XalloC)
             _GET_(self%id_alloC,alloCP)
             _GET_WITH_BACKGROUND_(self%id_alloC,alloC)
        !     alloCC = alloC/protCTot
        !     alloCCp = alloCP/protCTotP
         end if
            ! Lump silicate together for ease: Retrieve ambient nutrient concentrations
         
         if (self%use_Si) then
            _GET_(self%id_s,sP)                 !cellular silicate excluding background
            _GET_WITH_BACKGROUND_(self%id_s,s)   !cellular silicate including background
            _GET_(self%id_N5s,N5s)               !Ambient silicate (DSi)
            
            ! DRAMA components are in mg m-3 (FABM in mmol m-3)
            s = s*SiMass
            sP = sP*SiMass
            N5s = N5s*SiMass
         end if
         
         _GET_(self%id_R2c,R2c)      !Semi-labile DOC
         _GET_(self%id_R1c,R1c)      !Labile DOC
        !  _GET_(self%id_R1n,R1n)    !Used for uptake of DON
        !  _GET_(self%id_R1p,R1p)    !Used for uptake of DOP
         _GET_(self%id_O3c,O3c)      !DIC mmol DIC m-3

         !Convert DIC to mg m-3 from mmol m-3
         O3c = O3c*CMass

         ! Retrieve environmental dependencies (water temperature, photosynthetically active radation)
         _GET_(self%id_ETW,ETW)                 !Water Temperarure
         _GET_(self%id_parEIR,parEIR)           !PAR
         _GET_(self%id_X1X,Sal)                 !Salinity
         _GET_(self%id_phx,pHx)                 !pH
         _GET_(self%id_parEIR_mean, parEIRmean) !Daily rolling mean of PAR
        !  parEIRmean = parEIR
         _SET_DIAGNOSTIC_(self%id_parEIR_mean_diag ,parEIRmean) ! can be removed if not needed

!=======================================
!DRAMA
         !(total) protist C-biomass  (mgC m-3)
         protCTot = c + metc + PSapp! !+alloC Using background values to avoid division by 0 (but does this accumulate?)
         if (self%use_allelop) then
            protCTot = protCTot + alloC
         end if
         !!(total) protist C-biomass  (mgC m-3) excluding background
         protCTotP = cP + metcP + PSappP
         
        if (self%use_allelop) then
            protCTotP = protCTotP + alloCP
        end if

         !protist P:C (gP gC-1  )
          PC = p/protCTot  
          
         !protist N:C (gN gC-1)
         NC= n/protCTot

         ! N and P bound in the allelopath are not available to the cell (allo_lockNP): status from the rest
         if (self%use_allelop) then
            if (self%allo_lockNP) then
               _GET_(self%id_AlleloPC, AlleloPC)
               _GET_(self%id_AlleloNC, AlleloNC)
               NC = MAX(0._rk, n - alloC*AlleloNC)/protCTot
               PC = MAX(0._rk, p - alloC*AlleloPC)/protCTot
            end if
         end if
         
         ! protist Si:C (gSi gC-1)
         if (self%use_Si) SiC = s/protCTot
         
         if (self%use_allelop) then
              !  proportion of cell-C as internal allelopath-C (gC gC-1) with background
              alloCC = alloC/protCTot

              !  proportion of cell-C as internal allelopath-C (gC gC-1) with excluding background
              alloCCp = alloCP/protCTotP
         end if

         !protist cellular Chl:C ratio (gChl gC-1)
          ChlC= MAX(0._rk,Chl/protCTot)

         !metabolite C within Protists  (gC gC-1)
         MC=0._rk
         IF(metC>0._rk) MC = metC/ protCTot  ! Need to make sure protect from zero
           !write(*,*) 'MC', MC
           
        ! Normalize MC between MCo and MCopt. RelMC drives the C-status and
        ! resource-acquisition feedbacks described in DRAMA v4, section 3.1.
         IF(MC>self%MCopt) then
               RelMC= 1._rk
         elseif(MC>self%MCo) then
               RelMC = (MC-self%MCo)/(self%MCopt-self%MCo)
         else
               RelMC=0._rk
         endif
         
         ! C-status related to the size of the MC pool (1 is a high status, 0 is poor status; for MC controls) (dl)
         ! this describes a quotient related to RelMC that is hyperbolic in form, terminating functions that consume metC as RelMC declines to zero
         MCcon = (1._rk+self%MCconK**self%MCconH)*RelMC**self%MCconH/(RelMC**self%MCconH+self%MCconK**self%MCconH)

        ! C-status related to the size of the MC pool (1 is a high status, 0 is poor status; Cf NCu, PCu SiCu) (dl)
        CCu = (1._rk+self%CCuK**self%CCuH)*RelMC**self%CCuH/(RelMC**self%CCuH+self%CCuK**self%CCuH)
   
        !N:C status of cell; 1 is maximum (good) (dl)
        IF (NC<=self%NCopt .AND. NC>=self%NCo) then
            NCu = (1._rk+self%KQN)*(NC-self%NCo)/((NC-self%NCo)+self%KQN*(self%NCopt-self%NCo))
        ELSEIF(NC>self%NCopt) then
            NCu = 1._rk
        ELSE
            NCu = 0._rk
        ENDIF
        
       !write(*,*) 'NCu, CCu', NCu, CCu
          
       !carbon store value, used to help define the C=health status (dl)   
        Chlth = 1._rk
        IF (NC >= self%NCopt .AND. NC<self%NCm) then
            Chlth = (1+0.05)*(1-(NC-self%NCopt)/(self%NCm-self%NCopt))/((1-(NC-self%NCopt)/(self%NCm-self%NCopt))+0.05)
        ELSE 
            IF (NC < self%NCopt) THEN
                Chlth = 1._rk
            ELSE
                Chlth = 0._rk
            ENDIF
        ENDIF
    !-------------------------------------------------------------------------------        
      ! DRAMA temperature regulation
      !--------------------------------------------------------------------------------------
        TK= ETW+273.15_rk
        Tkopt = self%Topt + 273.15_rk
        Treg = get_treg(TK, self%Tlow, TKopt, self%Ea, self%EH, self%EL, Bk)            
               
      ! Treg=1._rk  !Used for testing
      
       ! T correction for viscocity-limited uptake; multiplier for affinity half saturation (dl)
       TCup = self%Q10up**((self%Topt-ETW)/10._rk)  !  
   
       ! Q10 multiplier for T affect on alpha; assumes T increase enhances viscity limited Z-scheme processes
       TCalpha = self%Q10alpha**((ETW-self%Topt)/10._rk)   
     
       ! Q10 multiplier for T affect on enzymes; assumes T increase enhances viscity limited Z-scheme processes
       TCenz = self%Q10enz**((ETW-self%Topt)/10._rk)  
       
        ! Temperature response
       !maximum growth rate (Um) at the current T (d-1)
       UmT = self%Um * Treg 

       !  Temperature corrected KQP  (control constant of quota curve for P:C ) (dl)
       KQPT = self%KQP*(1.5_rk/(self%Um/UmT+0.5_rk)) ! 1.5 is the maximum value of Um/UmT 

       !optimal P:C (PC) at T (gP gC-1)
       PCoptT = MAX(2._rk*self%PCo,self%PCopt*UmT/self%Um)
   !-------------------------------------------------------------------------------          
      ! Note this section of code is here as Hlth is needed for Sreg and pHreg
      !P:C status of cell; 1 is maximum (good) (dl)  
       IF(PC>=self%PCo) then  
            IF (PC <=PCoptT ) then 
                PCu=(1._rk+KQPT)*(PC-self%PCo)/((PC-self%PCo)+KQPT*(PCoptT-self%PCo))   
            else
                PCu= 1._rk 
            endif
        else
            PCu= 0._rk
        endif
        
       ! Diatoms Si component
        if (self%use_Si) then 
            APoptSi = UmT*self%SiCopt !maximum transport rate of Si to provide the optiumal Si:C (gSi gC-1 d-1)    
            AftSi = self%KtSi*TCup   ! temperature corrected affinity (mg Si m-3)
            ! VSi = 0 without silicate, as in the PhytoDRAMA spreadsheet (was APoptSi, which gave SiCu = 1 with no Si)
            VSi = 0._rk  !(gSi gC-1 d-1)  
            IF (N5s > 0._rk) VSi = MIN(APoptSi,APoptSi*N5s/(2._rk*AftSi))  !potential transport rate of Si to compute SCu  (gSi gC-1 d-1)
            
           ! Si:C status of the (diatom) cell; 1 is maximum (good) (dl)
            ! As in the PhytoDRAMA spreadsheet:
            ! SiCu = IF(swDiat=1,(IF(VSi<(UmT*SiCo),VSi/(UmT*SiCo))+(IF(VSi>=(UmT*SiCo),1))),1)
            ! The former extra condition (SiCu = 0 when SiC <= SiCo) made SiCu, and hence
            ! DthSiCu mortality, jump on and off within single time steps (2026-11-30).
            SiCu = 1._rk
            IF (VSi < UmT*self%SiCo) SiCu = VSi/(UmT*self%SiCo)
        else ! if not using Si
            SiCu = 1._rk
        endif         
        !     IF(SiC>self%SiCo) then
        !         IF(VSi>=UmT*self%SiCo) then
        !             SiCu = 1._rk
        !         else
        !             SiCu = VSi/(UmT*self%SiCo)
        !         endif
        !     else
        !         SiCu = 0._rk
        !     endif
        ! else ! if not using Si
        !     SiCu = 1._rk
        ! endif         
        
        ! New compounded Health status - 1 is good, 0 is bad
        Hlth = MIN(NCu, PCu, SiCu, MAX(CCu, Chlth))
        ! Hlth = 1._rk
    !-------------------------------------------------------------------------------------------
        ! Salinity regulation 
        
         ! Salinity regulation 
        if (self%use_Salinity) then
            Sreg = get_sigmoidal(Sal, Hlth, self%Sopt,self%SCuH, self%Smin, self%Smax, self%SH, self%SK)   ! was S (= cellular Si, Fortran is case-insensitive); code review 1.2
         else
            Sreg = 1._rk
         end if
    !     !write(*,*) 'Sal,Sreg, Sminop, rSmin,cSmin,Smaxop,rSmax,cSmax',Sal,Sreg, Sminop, rSmin,cSmin,Smaxop,rSmax,cSmax
        
    !--------------------------------------------------------------------------------------
        ! pH regulation 
      !--------------------------------------------------------------------------------------
      ! pH regulation 
         
         pHreg = get_sigmoidal(pHx, Hlth, self%pHopt,self%pHCuH, self%pHmin, self%pHmax, self%pHH, self%pHK)    
         

        _SET_DIAGNOSTIC_(self%id_pHreg, pHreg)
        _SET_DIAGNOSTIC_(self%id_Treg, Treg)
        _SET_DIAGNOSTIC_(self%id_Sreg, Sreg)
       
     !-----------------------------------------------------------------  
        ! Calculate nutrient ratios   
        !nutrient status (assumes Liebig-like selection) (dl)
        NPCu = MIN(NCu,PCu)
        
       ! Liebig minimum nutrient status between N and Si (dl) 
        IF (_AVAILABLE_(self%id_s)) then
            NSiCu = MIN(NCu,SiCu)
            !Liebig minimum nutrient status between P and Si (dl)
            PSiCu = MIN(PCu,SiCu) ! also includes silica if using
        !minimum of N-P-Si limitation; Liebig-style limitation of growth (dl)
            NPSiCu = MIN(NPCu,SiCu)  ! also includes silica if using
        ELSE
            NSiCu = NCu
            NPSiCu = NPCu
            PSiCu = PCu
        ENDIF
      !===============================
        !Nitrogen Uptake
     !================================
        CALL  get_uptakeNut(UmT, self%RelUmNO3, self%NO3Copt,self%NCo,self%PCoNCopt,NC, PCu, NCu, self%KiN, self%HiN, & 
            self%KtNO3,self%KtNO3o, TCup, self%PCoNCm, self%NO3Cm, self%KdN,self%HdN, MCcon, AfNO3,AfTNO3,APNO3,NO3Qt, NO3Qv ) 

        !NO3 uptake rate  (gN gC-1 d-1 )
        upNO3=0._rk
        IF(N3nP>0._rk) then         
              upNO3 =  MIN(APNO3,APNO3*N3nP/(2._rk*AfTNO3))
        endif
          
         ! NH4 uptake  
        CALL  get_uptakeNut(UmT, self%RelUmNH4, self%NCopt,self%NCo,self%PCoNCopt,NC, PCu, NCu, self%KiN, self%HiN, & 
            self%KtNH4,self%KtNH4o, TCup, self%PCoNCm, self%NCm, self%KdN,self%HdN, MCcon,  AfNH4,AfTNH4,APNH4,NH4Qt, NH4Qv ) 

        
          ! NH4 uptake rate (gN gC-1 d-1 )
         IF(N4nP>0._rk) then
             upNH4 = MIN(APNH4,APNH4*N4nP/(2._rk*AfTNH4))
         else
            upNH4=0._rk
         endif
        !  write(*,*) 'Hlth, Chlth, NC, NCu, NH4CPopt,NH4Qt,  NH4CPm, NH4Qv,  APNH4, AfNH4, APoptNH4', Hlth, Chlth, NC, NCu, NH4CPopt,NH4Qt, NH4CPm, NH4Qv,  APNH4, AfNH4, APoptNH4


        !N2 fixation:
        CALL  get_uptakeNut(UmT, self%RelUmN2, self%N2Copt,self%NCo,self%PCoNCopt,NC, PCu, NCu, self%KiN, self%HiN, & 
            self%KtN2,self%KtN2o, TCup, self%PCoNCm, self%N2Cm, self%KdN2,self%HdN2, MCcon,  AfN2,AfTN2,APN2,N2Qt, N2Qv )
        upN2=APN2

       !=========================================        

!Death equations
         
         ! PCu-linked death term (dl)
         PCuDth = self%DthPCu * (1._rk-PCu)**self%DthPCuH 
         
         CCuDth = self%DthCCu*(1._rk-CCu)**self%DthCCuH 
         
         NCuDth = self%DthNCu*(1._rk-NCu)**self%DthNCuH 
         
         pHDth = self%DthpH*(1._rk-pHreg)**self%DthpHH 

         SDth = self%DthS*(1._rk-Sreg)**self%DthSH

        if (self%use_Si)  SiCuDth = self%DthSiCu*(1._rk-SiCu)**self%DthSiCuH  
        ! SiCuDth = 0._rk        ! Temp RJT 2025-01-21
         IF(TK>TKopt) then
             ! clamp: (negative)**real gives NaN if round-off makes Treg slightly > 1 just above Topt (code review 1.1)
             TDth = self%DthT*max(0._rk,1._rk-Treg)**self%DthTH 
         else
             TDth = 0._rk
         endif
         
         !Death rate (d-1)
         ! Basal rate plus the largest enhanced term (Configuring PhytoDRAMA). Dtho was also inside the MAX,
         ! which applied it twice when no stress term exceeded it (fixed 2026-11-30)
         Dth = self%Dtho+MAX(CCuDth,NCuDth,PCuDth,pHDth,TDth, SDth, SiCuDth) !Full DRAMA SiCuDth

         !================================================
   
      !=====================================================
      !Rubsico equations (needed to get PSmax)
      !========================================
         !Umax at T; this is the maximum possible growth rate which may only be achieved growing mixotrophically (gC gC-1 d-1  )
         UmOp = UmT*MIN(pHreg,Sreg)   !NEED to change once have salinity and pH regulation
         
         !community RuBisCO activity  (mgC m-3 d-1)
         RubAc =  PSapp/20._rk*self%RubT*TCenz

         !maximum Cfixation from Rubisco content [mgC/m3/d / mgC/m3 = gC/gC/d] 
         PSmax= RubAc/protCTot+1e-200_rk         

          !control of Rubisco synthesis related to RC (dl)
          PSappCon= (1._rk+self%RubuK**self%RubuH)*(1-RelMC)**self%RubuH/((1._rk-RelMC)**self%RubuH+self%RubuK**self%RubuH)
          
          !basal respiration rate (gC gC-1 d-1 )
          BR=UmT*self%CR   !No idea what CR is
          
          ! gross maximum PS rate required to support phototrophic growth (gC gC-1 d-1 )
          GPSm = self%RelPSm*((UmT*self%RelUmPS)*(1._rk+self%NCopt*(self%redco+self%redcoN2f+self%AR))+BR)   !HP Why only N:C and not P:C???
                   
          !rate of photosystem enzyme synthesis, described in terms of Kcat (gC/gC/d)
          ! IF(swPFT>2 AND PSmax<GPSm, PSappCon*NPSiCu*RelPSm*UmOp)+ IF(swPFT>3 AND PSmax<PSo,NPSiCu*RelPSm*UmOp) != PSapp_syn       !NEEED to check with Kevin on intepretation
       
         If (PSmax<self%PSo) then
            PSapp_s=NPSiCu*self%RelPSm*UmOp*MCcon
         else
            PSapp_s=0._rk
         endif
        
         If(PSmax<GPSm) then
             PSapp_syn= (PSappCon*MCcon*NPSiCu*self%RelPSm*UmOp) 
         else
             PSapp_syn = 0._rk
         endif 
         
         PSapp_syn= PSapp_syn + PSapp_s
         ! hard cap on the photosystem share of total C (PSfmax = 1: original behaviour)
         IF(PSappP > self%PSfmax*protCTotP) PSapp_syn = 0._rk
         
         !degradation of Rubisco gC gC-1 d1
         IF(PSmax>self%PSo) then
             PSapp_deg =UmOp*(1._rk-NSiCu)
         else
             PSapp_deg = 0._rk
         endif   
         ! C stress: photosystems are catabolised like the core (Crecy = UmT*c*(1-MCcon)), so the metabolite pool
         ! is refilled from psapp as well as from core C (PScdeg = 0: original behaviour)
         IF(PSmax>self%PSo) PSapp_deg = PSapp_deg + self%PScdeg*UmT*(1._rk-MCcon)
         
         
         !Rubisco synthesis and degradation in the protist population ((gC/gC/d)*(mgC/m3) d-1)
        ! IF(swPFT>2 AND PSapp>0, PSapp*(PSapp_syn- PSapp_deg),0)
         If (PSapp>0._rk) then !Do we need this using the ERSEM method with background concentrations
             dPSapp=PSapp*PSapp_syn- PSapp_deg*PSappP
         else
             dPSapp= 0._rk
         endif
          
          ! loss of Rubisco in the protist population by death (mgC m-3 d-1)
          DthPS= PSappP*Dth
         

         _SET_ODE_(self%id_psapp,dPSapp-dthPS)
         _SET_ODE_(self%id_R2c, dthPS)
         _SET_DIAGNOSTIC_(self%id_PSmax, PSmax)
         _SET_DIAGNOSTIC_(self%id_fdPSappR2, dthPS )

      !====================================================================
      !Photosynthesis 
      !==========================================================================        
          !photodamage/inhibition control. This is a sigmoidal curve; alter the half saturation using K, the form with K, and Pii shifts this curve in the y-axis plane to prevent total inhibition at plausible PFD. This works using the day-average PFD, altering the operational value of ChlC and the operational alpha. (dl)       
        !  Pinh = (1._rk-(parEIRmean*4.57_rk**self%PinhH)/(parEIRmean*4.57_rk**self%PinhH+(self%PinhK)**self%PinhH))**self%Pii        
         Pinh = (1._rk-((PAREIR*4.57_rk)**self%PinhH)/((PAREIR*4.57_rk)**self%PinhH+(self%PinhK)**self%PinhH))**self%Pii        
         
          !alpha corrected for T (m2g-1 chl.a)*( gC umol-1 photon)  
          alphaT = self%alpha*TCalpha*Pinh

!LEFT IN AS ERSEM EXAMPLE.  NEED TO DECIDE 
!         if (parEIR>zeroX) then
!            sum = sum * (1._rk-exp(-self%alpha*parEIR*ChlCpp/sum)) * exp(-self%beta*parEIR*ChlCpp/sum)
!            rho = (self%phim - ChlCmin) * (sum/(self%alpha*parEIR*ChlCpp)) + ChlCmin
!         else
!            sum = 0._rk
!            rho = ChlCmin
!         end if


         !Suzana's Perfect beast code
         !mPS = mPqm * (1._rk - exp(-self%malpha * mChlC * PAR * 4.57_rk *24._rk*60._rk*60._rk/mPqm))
         
         ! ERSEM equation
         !sum = sum * (1._rk-exp(-self%alpha*parEIR*ChlCpp/sum)) * exp(-self%beta*parEIR*ChlCpp/sum)
         
         
         !DRAMA PS_z_avg
         ! PS_zavg=PSmax*alphaT*ChlC*Eavg*24*60*60/(PSmax^2 +(alphaT*ChlC*Eavg*24*60*60)^2)^0.5   
            
         !DRAMA PS_z_int
         !PS_zint=PSmax*(LN(Pyt+SQRT(1+Pyt^2))-LN(Pyt*exat+SQRT(1+(Pyt*exat)^2)))/atten            
         
         !Photosynthesis rate following ERSEM convention but correcting for DRAMA's alpha units (gC/gC/day)
         ! PAR (W/m2) is multiplied by 4.57 to convert it to PFD (photon flux density: umolphoton/m2/s)
         ! PFD is then multiplied by 24*60*60 to get it in units of per day   

         if (self%PS_type==1._rk) then
             if  (parEIR>zeroX) then
                 PS= PSmax   * (1._rk - exp(-alphaT * ChlC * PAREIR * 4.57_rk *24._rk*60._rk*60._rk/PSmax))
             else
                 PS=0._rk   
             end if        
         else if (self%PS_type==2._rk) then
             !DRAMA PS_z_avg
             PS=PSmax*alphaT*ChlC*PAREIR*4.57_rk*24._rk*60._rk*60._rk/(PSmax**2._rk +(alphaT*ChlC*PAREIR*4.57_rk*24._rk*60._rk*60._rk)**2._rk)**0.5_rk      
         endif
         
         !T corrected affinity for DIC (mgC m-3)   
         AfTDIC = self%KgDIC*TCup
         
                
         !Enhancement of photosynthesis due to atmospheric CO2 from original ERSEM code (primary producer.F90)
         if (self%cenh) then
            ! Retrieve atmospheric pCO2 if using CO2-enhanced primary production.
            _GET_HORIZONTAL_(self%id_pco2a3,pco2a3)

            ! Enhancement factor (from MEECE D1.5) 379.48 = pco2a @ 2005
            cenh=1.0_rk+(pco2a3-379.48_rk)*0.0005_rk
         else
            ! No influence of atmospheric CO2 on photosynthesis
            cenh = 1.0_rk
         end if
           
         !gross photosynthesis rate ( gC gC-1 d-1 )
         Cfix= PS*O3c/(O3c+AfTDIC)*MIN(pHreg, Sreg) !*pHreg * cenh   !In DRAMA there is an if else statement using either PS_Zavg or PS_zint !HP added enhancement factor (cenh) for pCO2 following ERSEM - it's not in DRAMA

         !flows in of C into the population MC (mgC m-3 d-1)
         CO2_fix=protCTot*Cfix
         
         !==============================================
         !Change in chlorophyll
         !================================================
         ! Calculate rate of change in Chl:C (synthesis and degradation)
! HP Changed the IF statement so that degradation and synthesis are split and changed limits so that if ChlC<minimum synthesis occurs but not degradation and vice versa for above the maximum
         IF(ChlC>self%ChlCo) THEN ! excess chlorophyll is degraded
            Chl_deg = ChlC*UmT*self%M*(1._rk-NSiCu**3._rk)
            IF (ChlC > self%ChlCm) Chl_deg = Chl_deg + UmT*ChlC ! Excess Chl is exuded Kevin fix 20/03/2024 RT
        ELSE
            Chl_deg = 0._rk
         ENDIF
         
         ChlCmOp = self%ChlCm*Pinh
         Chl_syn= 0._rk
         IF (ChlC<ChlCmOp) Chl_syn = self%ChlCm*UmT*NPSiCu*(1._rk-Cfix/PSmax)*(1._rk-ChlC/ChlCmOp)/(1._rk-ChlC/ChlCmOp+0.05_rk)
         Chl_syndeg = Chl_syn-Chl_deg
         
         
         !population Chl rate of change  (mgChl m-3 d-1)
         dChl = protCTot*Chl_syn - Chl_deg*protCTotP
         
         ! loss of Chl-biomass by death (mgChl m-3 d-1)
         DthChl = ChlP*Dth
         _SET_ODE_(self%id_chl,dChl-DthChl)
         
         
      !=========================================
      !Death in metabolite C
      !=========================================
        !loss of C from mC through death
        DthmC = metcP*Dth   !mcP as sink term 
        IF (metcP<0._rk)  DthmC = 0._rk ! RT: for avoiding negative mC
        
     !==========================      
     !DOM leakage
     !==========================
         ! DOC leak control (dl)
         !leakCon = MIN(IF(MC>MCopt,(MC-MCopt)/(MCm-MCopt),0),1) - original DRAMA
         IF(MC>self%MCopt) then
             leakC=(MC-self%MCopt)/(self%MCm-self%MCopt)
         else
            leakC=0._rk
         endif

         leakCon = min (leakC,1._rk)

         !leakage of DOC; part of this is to prevent an overflow of mC, while the remainder is linked to C-fixation and nutrient status. (gC gC-1 d-1 )
         DOC_lk =  UmT*MCcon*(1._rk-((1._rk+self%DOClkK**self%DOClkH)*((1._rk-leakCon)**self%DOClkH)/((1._rk-leakCon)**self%DOClkH+self%DOClkK**self%DOClkH))) + &
          Cfix*(self%DOClko+(self%DOClkm-self%DOClko)*(1-NPSiCu))      
          
         !release of DOC (mgC m-3 d-1)
         DOClk = protCTotP*DOC_lk  
          
         !voiding of C as DOC if NC falls below NCo (mgC m-3 d-1)  
         
        !DOCvoid = IF(NC<NCo,(protCTot-protN/NCo)/TIMESTEP,0) - originial DRAMA
     
        IF(NC<self%NCo) then
            DOCvoid = (protCTot-n/self%NCo)/onedayX   !Removed timestep to follow what is in ERSEM for silicate !HP: Does P not matter?
        else
            DOCvoid = 0._rk    
        endif 
        
        !DFAA leakage and uptake
        if (self%use_DFAA) then 
       
         !relative value of quota between optimum and minimum; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt) (dl)
            IF(NC<self%NCopt)then
                AALQt=(self%NCopt-NC)/(self%NCopt-self%NCo)
            else
                AALQt=0._rk
            endif
        
             !increase in DFAA substrate affinity as NC decreases below NCopt (dl)
            IF(NC<self%NCopt) then
                AfAAL = (1._rk-(1._rk+self%KiAA**self%HiAA)*AALQt**self%HiAA/(AALQt**self%HiAA+self%KiAA**self%HiAA))*(self%KtAA-self%KtAAo)+self%KtAAo  !HP Maybe could see if can consolifate with AfAAH?
            else
                AfAAL = self%KtAA
            endif
        ! THE TWO ABOVE CAN BE MERGED INTO A SINGLE IF STATEMENT
            !T-corrected substrate affinity (mg C m-3)
            AfTAAL = AfAAL*TCup
        
             !relative value of quota between optimum and minimum; used to control (de)repression of affinity between the default Kt value
             ! and maximum (i.e. minimum operational Kt) (dl)
            IF(NC>self%NCopt .AND. NC < self%NCm) then
                AAHQt=(self%NCm-NC)/(self%NCm-self%NCopt)
            ELSEIF(NC>self%NCm) then
                AAHQt=0._rk
            else
                AAHQt= 1._rk
            endif
        
             !increase in DFAA substrate affinity as NC increases above NCopt (dl)
             IF(NC>self%NCopt)then
                 AfAAH = ((1+self%KiAA**self%HiAA)*AAHQt**self%HiAA/(AAHQt**self%HiAA+self%KiAA**self%HiAA))*(self%KtAA-self%KtAAo)+self%KtAAo
             else
                 AfAAH = self%KtAA
            endif
        
             !T-corrected substrate affinity (mgC m-3)
            AfTAAH = AfAAH*TCup
        
             !transinhibition control of DFAA uptake (saturation control). This is especially important when growth is limited other than by N or C, i.e. by P or Si  (dl)
            AAuCon = (1._rk+self%AAuK**self%AAuH)*(PSiCu)**self%AAuH/((PSiCu)**self%AAuH+self%AAuK**self%AAuH)
        
            !uptake rate of DFAA  to support the stated growth rate.
            APoptAA = UmT*self%RelUmAA*(1._rk+self%CR+self%AR*self%NCopt)
        
            !potential acqusition rate for DFAA in terms of C (noting that DFAA is C,N) (gC gC d-1 )
            APAA = APoptAA*AAuCon
         
            ! DFAA uptake in terms of C (C-specific)   ! Need to check else part - Kevin  Assume AA_C ==R2???
            IF(R2c>0._rk) then
           !     upAA_C = MIN(APAA,APAA*AA_C/(2*MIN(AfTAAH,AfTAAL))))
                 upAA_C = MIN(APAA,APAA*R2c/(2._rk*MIN(AfTAAH,AfTAAL)))
            else
                upAA_C= 0._rk
            endif
        
            !DFAA uptake in terms of N (C-specific) (gN gC-1 d-1  )
            upAA_N= upAA_C*self%AANC
        
            !total incoming N which would then pass through internal amino acid pools and thus be possibly leaked (gN gC-1 d-1)
            !acNtot = upAA_N+upNH4+upNO3
            acNtot = upAA_N+upNH4+upNO3
        
            !DFAA leakage equations
             !C-specific DFAA leakage (gN gC-1 d-1 )
           ! AAN_out = acNtot*AAlkm*IF(NCu<=1,(1+AAlkK^AAlkH)*NCu^AAlkH/(NCu^AAlkH+AAlkK^AAlkH),1)
            IF(NCu<=1._rk) then
                AAN_o= (1._rk+self%AAlkK**self%AAlkH)*NCu**self%AAlkH/(NCu**self%AAlkH+self%AAlkK**self%AAlkH)
            else
                AAN_o = 1._rk
            endif
               
            AAN_out = acNtot*self%AAlkm*AAN_o
        
            !specific leakage of DFAA-C (gC gC-1 d-1 )       
            AAC_out = AAN_out/self%AANC
        
            !    leakage of C as DFAA (mgC m-3 d-1 )
            DFAA_Clk = protCTotP*AAC_out
       else 
            DFAA_Clk = 0._rk
      ! end of DFAA leakage
      endif
         
        !total leak of dissolved organic C forms (mgC m-3 d-1)
        DOMClk =  DFAA_Clk+DOClk+DOCvoid
      !================================================
      ! DOC uptake 
      !================================================

      !relative value of quota between optimum and minimum; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt) (dl)
        DOCQt = 1._rk
        IF(NC<self%NCm .AND. NC > self%NCopt)then
            DOCQt=(self%NCm-NC)/(self%NCm-self%NCopt)
        ELSEIF(NC<self%NCopt) then
            DOCQt=1._rk
        else
            DOCQt=0._rk
        endif
        
        !increase in DOC substrate affinity as NC increases above NCopt (dl)
        AfDOC = ((1._rk+self%KiDOC**self%HiDOC)*DOCQt**self%HiDOC/(DOCQt**self%HiDOC+self%KiDOC**self%HiDOC))*(self%KtDOC-self%KtDOCo)+self%KtDOCo  !HP Maybe could see if can consolifate with AfAAH?
        
        !T-corrected substrate affinity (mg C m-3)
        AfTDOC = AfDOC*TCup
    
        !relative value of quota between optimum and minimum; used to control (de)repression of affinity between the default Kt value
        ! and maximum (i.e. minimum operational Kt) (dl)
        IF(NC<self%NCopt) then
            DOCQv=(self%NCopt-NC)/(self%NCopt-self%NCo)
        else
            DOCQv= 0._rk
        endif
        DOCQv= MIN(DOCQv ,1._rk)
        
        !transinhibition control of DOC uptake (saturation control). This is especially important when growth is limited other than by N or C, i.e. by P or Si  (dl)
        DOCuCon = (1._rk+self%DOCuK**self%DOCuH)*(1._rk - RelMC)**self%DOCuH/((1._rk-RelMC)**self%DOCuH+self%DOCuK**self%DOCuH)
    
        !acquisition potential for DOC at NC=NH4Copt to match Umax against respratory costs (gC gC-1 d-1  )
        APoptDOC = UmT*self%RelUmDOC*(1._rk+self%CR+self%AR*self%NCopt)
    
        !acqusition potential for DOC. This is expected to be high except when N:C is low or when RelMC is very high. A high N:C and a high RelMC can occur when a non-N nutrient is limiting. (gC gC d-1 )
        !APDOC = APoptDOC*DOCuCon
        IF(NC<self%NCopt) then 
            APDOC_c=(1._rk-(1._rk+self%KdDOC**self%HdDOC)*(DOCQv)**self%HdDOC/((DOCQv)**self%HdDOC+self%KdDOC**self%HdDOC))
        ELSE
            APDOC_c= 1._rk
        ENDIF
        
        APDOC = APDOC_c*APoptDOC*DOCuCon
    
        ! DOC uptake rate; if C-supply is fully satiated (satCon) then shut down this function. Note though that upDOC also interacts with PS, so if sufficient DOC is coming in then decrease the PS rate. (gC gC-1 d-1   ) ! Need to check else part - Kevin  Assume AA_C ==R2???
        IF(R1c>0._rk) then
            upDOC = MIN(APDOC,APDOC*R1c/(2._rk*AfTDOC))
        else
            upDOC= 0._rk
        endif
        
        !uptake of DOC (mgC m-3 d-1)    
        DOCgro = protCTot*upDOC
        
        ! Uptake Nitrogen and phosphorus directly in ODEs
        ! DOCnup = upDOC*(R1n/R1c)
        ! DOCpup = upDOC*(R1p/R1c)

       !!!!! NEEDS CONSIDERING R1n and R1p

         
      !================================
      !C synthesis - synthesis of carbon from metabolite pool
      !================================
          
      
          !average maximum possible net C-fixation rate (gC gC-1 d-1)    
          !PSpot = PSmax*(1._rk-EXP(-alphaT*ChlC*(DavgE*24*60*60)/PSmax))
          PSpot = PSmax*(1._rk-EXP(-alphaT*ChlC*(parEIRmean*4.57_rk*24._rk*60._rk*60._rk)/PSmax))
                   
          !net C specific growth of protist C biomass  (gC gC-1 d-1 )
          !GCu = MIN(UmOp,IF(RelCPSo>0 AND swPFT<5,PSpot/(RelCPSo+1e-200),UmOp))*NPSiCu*FeCon*CCu
          !IF(self%RelCPSo>0._rk) then
          !    GCu_f = PSpot/(self%RelCPSo+1e-200_rk) !Why do you need for 1e-200 as should already be protected by divide by 0
          !else
              GCu_f = UmOp
         ! endif

          GCu = MIN(UmOp,GCu_f)*NPSiCu*CCu    !Have not included FeCon
      
         !net growth of population C-biomass using C from the MC pool (mgC m-3 d-1)
         C_syn = c*GCu ! growth should use biomass with background values
         
 !SiO4 uptake
         if (self%use_Si) then
            ! upSiCon suppresses uptake when Si status is not the limiting
            ! status, according to the growth rate and the Si:C quota.
            ! VSi already includes ambient-silicate limitation.
            ! Si uptake rate: gSi gC-1 d-1.
            !upSiCon = IF(SiCu>NPSiCu OR SiCu=1,IF(GCu>0 AND SiC<SiCm-0.01,(GCu/UmT)^betaSi, 0), 1)
            upSiCon=1._rk
            IF(SiCu>NPSiCu .OR. SiCu == 1._rk) then     
                IF (GCu>0._rk .AND. SiC<self%SiCm-0.01_rk) then
                    upSiCon =  (GCu/UmT)**self%betaSi
                else
                    upSiCon=0._rk
                endif
            endif
            upSi = 0._rk
            if (N5s>0._rk) then
                upSi = upSiCon*VSi*(1._rk - SiC/self%SiCm)**self%HSi/((1._rk - SiC/self%SiCm)**self%HSi+self%KSi)
            endif
         !increase rate in C-biomass (mgC m-3 d-1)??? HP: uptake accounting for all biomass (mgC m-3 * gp gC-1 d-1)
            Siup = protCTot*upSi
            
            !Loss of Si through death (gSi m-3 d-1)
            DthSi= sP*Dth

            ! Source equations
            _SET_ODE_(self%id_s,(Siup  - DthSi )/SiMass) 
            _SET_ODE_(self%id_N5s, -Siup/SiMass)
            _SET_ODE_(self%id_RPs,DthSi/SiMass)  ! HP Took pe_RP from ERSEM - may need to rethink
            ! Set Diagnostics
            _SET_DIAGNOSTIC_(self%id_DthSi, DthSi/SiMass)
            
            !Diagnostics from flux diagram and to match ERSEM terminology
            _SET_DIAGNOSTIC_(self%id_upSiCon,upSiCon)
            _SET_DIAGNOSTIC_(self%id_fN5PIs,Siup/SiMass)
            _SET_DIAGNOSTIC_(self%id_fPIRPs,  DthSi/SiMass)
   
        endif
      !==================================
       ! Core C equations 
         
         DthCC= cP*Dth !sink so using cP
         
         !flow from coreC to metC which operates as RelMC approaches zero (that should stop any/all instances where metC might go negative); that would be akin to internal nutrient recycling. That would also simplify the handling of CatCO2.
         Crecy = UmT*cP*(1-MCcon)
     !===================================
     !===================================
!==============DRAMA ALLELOPATHY=======================
!==================================================
         if (self%use_allelop) then
         
            if (self%allo_mode == 1) then
               ! synthesis follows growth (C_syn) and rises with N status; P stress raises it by up to (1 + alloPk)
               alloCon = NCu**self%NalloH*(1._rk + self%alloPk*(1._rk - PCu)**self%PalloH)
               alloSyn = MAX(0._rk, C_syn)*(self%alloCo + self%alloSynmpc*alloCon)
            else
            !modulation of synthesis of allelochemicals as a function of NCu and PCu status
            alloCon = MAX((1.0_rk - NCu)**self%NalloH,(1._rk- PCu)**self%PalloH)
            ! sysnthesis is a basal proportion of the total C-fixation rate as defined by alloCo and N/P stress
            alloSyn = Cfix*protCTotP*(self%alloCo + self%alloSynmpc*alloCon)
            end if
            ! there is no recycling of alloC back into the internal C-pool
            !leakage of allelochemicals (gC m-3 d-1)

            alloClk = alloSyn*(MIN(1.1_rk,alloCC/self%alloCCm))**self%alloLkH + alloCP*Dth
            ! leakage of associated N and P internal resources
            ! alloNClk = alloClk*self%alloNC
            ! alloPClk = alloClk*self%alloPC
         else
            alloSyn = 0._rk
            alloClk = 0._rk
            ! alloNClk = 0._rk
            ! alloPClk = 0._rk
         end if 

        !=============================
         !CO2 production - respiration
        !=============================
        ! Respiration is the sum of catabolic and anabolic respiration
                
         !total respiration rate (mgC m-3 d-1)  
!         IF(swDiat=1 AND SiCu>0.99) then !removed as for now microcystis only
!             CO2reg = 0_.rk
!         else
             CO2reg = protCTotP*BR
!         endif
        
         
         !catabolic respration from metabolic pool  (mgC m-3 d-1 )
         CatCO2 = 0._rk
        ! IF (RelMC > 0.01_rk) then # Checking what is responsible for metC going negative
             IF(MC>self%MCo) CatCO2 =  CO2reg*MCcon
        ! endif
        
        
        ! catabolic respiration from core biomass (starvation response) (mgC m-3 d-1) 
         IF(MC<=self%MCo) then
            CatRCC = CO2reg*(1._rk - MCcon)
         else
             CatRCC=0._rk
         endif

     !================================================  
     !N2 fixation part 1 - From Stephens et al. 2003 if use nitrogenase, otherwise internal model mechanics
     !========================================================
        !Need to calculate N2 fixation here to be able to calculate respiration 
         if (self%use_N2fix) then
            if (self%use_internal_N2up) then
                N2fix=upN2

                !Calculate Cu (without N2 fixation impact) for impact of O2 inhibition on N2 fixation
                if (self%use_DFAA) then 
                   anaR_noN2= (self%redco*upNO3)+self%AR*(upAA_N/2._rk+upNH4+upNO3) 
                else
                   anaR_noN2 = (self%redco*upNO3)+self%AR*(upNH4+upNO3)!HP Remove uptake of DFAA as not including this for now
                end if

                ana_no_n2 =  protCTotP*anaR_noN2
                Cu_noN2 = (CO2_fix + DOCgro -CatCO2 - ana_no_n2 -DOMClk)/protCTot              

                ! Control of Cu on O2 limitation - add in quotient in from function ii in documentation
                
                if (Cu_noN2>0._rk) then
                    norm = MAX(0._rk,(self%O2_fac-Cu_noN2)/self%O2_fac)
                    !O2inhib_N2 = 1._rk-(((1._rk+self%KdN2**self%HdN2)*norm**self%HdN2)/(norm**self%HdN2+self%KdN2**self%HdN2))
                     O2inhib_N2 = 1._rk-(((1._rk+self%KdN2**self%HdN2)*(1._rk-norm)**self%HdN2)/((1._rk-norm)**self%HdN2+self%KdN2**self%HdN2))
                else
                    O2inhib_N2 = 1._rk
                    norm= 1._rk
                end if
                _SET_DIAGNOSTIC_(self%id_O2inhib_N2, O2inhib_N2)
                _SET_DIAGNOSTIC_(self%id_Cu_noN2, Cu_noN2)
              !  _SET_DIAGNOSTIC_(self%id_norm, norm)
                N2fix = N2fix*O2inhib_N2  
            else 
                _GET_(self%id_X, X)  !N2 fixation activity (gN gC-1 d-1)
             
                 ! Availability of C for metabolism (dl)
                 !HP: C resv should be replaced, potentially by McCon or another quotient to bring in line with this model.
                 !Using original formula for testing purposes aswell
                 if (NC>self%Cres1) then
                    Cresv = 0._rk
                else
                    Cresv = ((1._rk-NC/self%Cres1)**4._rk)/((1._rk-NC/self%Cres1)**4._rk + self%Cres2)
                end if
                
                !Quotient for availability of C for N fixation
                NTRred = MCcon !McCon !Cresv
                N2fix = 0._rk
                !Rate of N2 fixation as a function of availability of nitrogenase activity and reductant (gN gC-1 d-1)
                if (X>0._rk) N2fix=X*NTRred
                
            end if
            N2_res= self%redcoN2f*N2fix
            !N assimilated through N2 fixation (mg N m-3 d-1) !Note in Stephens et al. 2003 units are in ug N l-1 (no time unit????)
             act_N2fix= N2fix*protCTot
            _SET_ODE_(self%id_n, act_N2fix/NMass)
        else
            N2_res=0._rk
         end if
         

        !=======================================================================
        !Anabolic respiration
        !==========================================================================
        !N2 fixation impact respiration
         !C-specific total non-Basal respiration (anabolic) respiration rate (gC gC-1 d-1 )
         if (self%use_DFAA) then 
              anaR = (self%redco*upNO3)+self%AR*(upAA_N/2._rk+upNH4+upNO3) + N2_res
          else
              anaR = (self%redco*upNO3)+self%AR*(upNH4+upNO3)+ N2_res   !HP Remove uptake of DFAA as not including this for now
          end if
         !anabolic CO2 production (mgC m-3 d-1)
         !catabolic respration from metabolic pool  (mgC m-3 d-1 )
        !   AnaCO2 = 0._rk
        !   IF (RelMC > 0.01_rk)  AnaCO2 = protCTot*anaR
          AnaCO2 = protCTotP*anaR
          ! cost of allelopath synthesis (cf. N2_res for N2 fixation): C respired per C of allelopath made (mgC m-3 d-1)
          if (self%use_allelop) AnaCO2 = AnaCO2 + self%alloResp*alloSyn

        !==============================================
        !Net growth
        !===============================================
         ! Calculate carbon specific growth rate  (gC gC-1 d-1)
         Cu = (CO2_fix + DOCgro -CatCO2 - AnaCO2 -DOMClk)/protCTot
         _SET_DIAGNOSTIC_(self%id_Cu, Cu)

        !===============================================
        !2nd half of N2 fixation synthesis and decay of nitrogenase. Needs Cu so can't go with section before
        !=====================================================
         if (self%use_N2fix) then
            if (self%use_internal_N2up .eqv. .false.) then           
                !Hp To figure out units, use eq6.3 part 1 from Flynn et al. 1997
                !Constant for rate of syntehsis of nitrogenase relevant to the maximum possible
                NTRks = self%Nitks !0.01 !gN gC-1 d-1 or dl
           
                !Maximum rate of increase of nitrogenase activity related to maximum growth rate (gN gC-1 d-1 d-1)
                NTRms = UmT*self%Nitms * self%NCm !1.2_rk !Add NCm following Flynn et al., 1997 to get units of gN gC d-1
            
                !Assume NTRmax=NTRm in table in Stephens et al. 2003:(gC gN-1 d-1)
                !Maximum activiy of nitrogenase scaled to maximum growth rate Um and maximum N quota Ncm
                NTRmax= UmT*self%NCm*self%Nitm !4._rk

                !Rate of nitrogenase synthesis as a function of carbn reserve avaiability (NC), current value of NTR, and the synthesis of
                ! nitrogenase (measured by nitrgenase activity) (gN gC-1 d-1 d-1)
                if ((NC<self%nit_fac*self%NCo) .OR. (N2fix>0.005)) then
                    NTR_syn = ((NTRmax - X)/(NTRmax-X + NTRks))*NTRms
                end if
             
                !Rate of decay of nitroganse activity scales to Um (gN gC d-1)
                !NTRdr=0._rk
                O2_in=0._rk
                NTRdr=self%Nitdr*UmT ! gC gC d-1 (following Flynn, 1997, not gN gC d-1 as reported in Stephens 2003 )
                if (Cu>0._rk) then
                    !But this is in gC? or !. Needs to be in units of d-1
                    O2_in = self%O2inhib*Cu ! Could replace this with a term directly related to O2 conc
                end if

                !Rate of loss of nitrogenase activit(NR) is a funcation of protein decay and inhibition by oxygen (gN gC d-1 d-1)
                NTR_d= 0._rk
                ox=0._rk
                if (X>0._rk) then
                    if (Cu>0._rk) ox=Cu+O2_in    
                    NTR_d=X*(NTRdr+(ox)) 
                end if!*O2inhib !HP added in Cu limitation
          
                NTR_Dth = Dth*X       
                _SET_ODE_(self%id_X, NTR_syn-NTR_d-NTR_Dth)    
            end if
         end if


            
     ! ODEs
         !!!!! NEEDS CONSIDERING R1n and R1p for DOCgro
          _SET_ODE_(self%id_metC, CO2_fix + DOCgro - dPSapp - CatCO2 - AnaCO2 - C_syn - DthmC-DOMClk + Crecy - alloSyn)  ! Currently missing  metCex,osmogrowth
          _SET_ODE_(self%id_c, C_syn - CatRCC - DthCC -Crecy)  !Missing coreCex
          _SET_ODE_(self%id_O3c, (CatCO2 + AnaCO2 + CatRCC - CO2_fix)/CMass)
          _SET_ODE_(self%id_O2o, CO2_fix*self%uB1c_O2 - (CatCO2 + AnaCO2 + CatRCC)*self%urB1_O2)
          _SET_ODE_(self%id_R1c,   DOMClk - DOCgro)  ! NEED TO THINK ABOUT THESE BETTER - speak to Kevin/do something similar to ERSEM

         if (self%use_allelop) then
             !GET nutrient:carbon ratios from module dealing with dissolved allelopath
             _GET_(self%id_AlleloPC, AlleloPC)
             _GET_(self%id_AlleloNC, AlleloNC)
              
            _SET_ODE_(self%id_alloC, alloSyn - alloClk)
            _SET_ODE_(self%id_XalloC, alloClk)
            _SET_ODE_(self%id_n, -alloClk*AlleloNC/NMass)
            _SET_ODE_(self%id_p, -alloClk*AlleloPC/PMass)
            _SET_DIAGNOSTIC_(self%id_alloSyn, alloSyn)
            _SET_DIAGNOSTIC_(self%id_alloClk, alloClk)
            _SET_DIAGNOSTIC_(self%id_alloCon, alloCon)
             _SET_DIAGNOSTIC_(self%id_alloCC, alloCC)
           endif
          _SET_ODE_(self%id_R2c, (DthCC+DthmC)*(1._rk-self%part_frac) )      ! NEED TO THINK ABOUT THESE BETTER - speak to Kevin/do something similar to ERSEM could maybe be broken down into different constitutents of DOMClk?
          _SET_ODE_(self%id_RPc, (DthCC+DthmC)*self%part_frac)
          

          

          _SET_DIAGNOSTIC_(self%id_dthPS, dthPS)
          _SET_DIAGNOSTIC_(self%id_CatCO2, CatCO2)
          _SET_DIAGNOSTIC_(self%id_AnaCO2, AnaCO2)
          _SET_DIAGNOSTIC_(self%id_C_syn, C_syn)
          _SET_DIAGNOSTIC_(self%id_DthmC, DthmC)
          _SET_DIAGNOSTIC_(self%id_CatRCC, CatRCC)
          _SET_DIAGNOSTIC_(self%id_DthCC, DthCC)
          

          
          !Fluxes for flux diagram and matching ERSEM terminology   
          _SET_DIAGNOSTIC_(self%id_fPIR1c, DOMClk)
          _SET_DIAGNOSTIC_(self%id_fR1PIc, DOCgro)
          _SET_DIAGNOSTIC_(self%id_fO3PIc, CO2_fix)    
             
          _SET_DIAGNOSTIC_(self%id_fPIR2c,  (DthCC+DthmC)*(1._rk-self%part_frac))
          _SET_DIAGNOSTIC_(self%id_fPIRPc,  (DthCC+DthmC)*self%part_frac)
          _SET_DIAGNOSTIC_(self%id_fPIO3c, (CatCO2 + AnaCO2 + CatRCC)/CMass)
          _SET_DIAGNOSTIC_(self%id_fPIdPSapp, dPSapp)
           
!===================================================================
         ! Phosphorus submodel...........................................
!======================================================================
         !acquisition potential for P at PC=PCopt  to match Umax (gP gC-1 d-1)
         APoptP = UmT*PCoptT        
       
         ! relative value of quota between optimum and maximum; used to control (de)repression of uptake (i.e. modulated transport) between 0 and maximum (dl)
         PQv = 1._rk
        IF(PC .gt. PCoptT .AND. PC .lt. self%PCm) then
          PQv = (self%PCm-PC)/(self%PCm-PCoptT)
        ELSEIF (PC .gt. self%PCm) then
            PQv =  0._rk
        ELSE
          PQv = 1._rk
         endif
         PQv = MAX(PQv,0._rk)
         
         
         !acqusiton potential for DIP (gP gC-1 d-1)
      
    !       IF(PC .gt. PCoptT) then
    !         APP_pot=(1._rk+self%KdP**self%HdP)*PQv**self%HdP/(PQv**self%HdP+self%KdP**self%HdP)
    !    ELSE
    !        APP_pot=1._rk
    !     endif
                     
    !     !(gP gC-1 d-1)
    !     APP=APP_pot*APoptP
    
         
         APP=(1._rk+self%KdP**self%HdP)*PQv**self%HdP/(PQv**self%HdP+self%KdP**self%HdP)*APoptP
         
         ! relative value of quota between optimum and minimum; used to control (de)repression of affinity between the default Kt value and maximum (i.e. minimum operational Kt) (dl)
         PQt =0._rk
         if(PC .lt. PCoptT) then
            PQt=(PCoptT-PC)/(PCoptT-self%PCo) 
        !   else
        !     PQt =0._rk
         endif
         PQt = MIN(PQt,1._rk)
         !substrate affinity, increases as Q decreases below Qopt (mgP m-3)
         if(PC .lt. PCoptT) then 
            AfP = (1._rk-(1._rk+self%KiP**self%HiP)*PQt**self%HiP/(PQt**self%HiP+self%KiP**self%HiP))*(self%KtP-self%KtPo)+self%KtPo
         else
            AfP =self%KtP
         endif

         !T-corrected substrate affinity (mgP m-3)
         AfTP = AfP*TCup

         !DIP uptake rate    (gP gC-1 d-1)    
         IF(N1pP > 0._rk) then 
             upP = MIN(APP,APP*N1pP/(2._rk*AfTP))  !HP need to check with Kevin
         ELSE
            upP= 0._rk
         endif
                  
         !increase rate in P-biomass (mgP m-3 d-1)??? HP: uptake accounting for all biomass (mgC m-3 * gp gC-1 d-1)
         DIPup = protCTot*upP
            
         ! if P:C exceeds PCmax then this excess is voided    (gP d-1) HP Using background values as sink
         IF(PC>self%PCm) then
             Preg=(p-protCTot*self%PCm)/onedayX !TIMESTEP  !HP I'm pretty sure that fabm doesn't have a timestep? Here I have used onedayX following that of ersem loss of excess silicate which looks like a similar equation
         else
             Preg= 0._rk
         endif  
                   
         !Loss of P through death (gP m-3 d-1)
         DthP= pP*Dth
          
          
         ! Fraction of lysis flux that is particulate (remainder is dissolved)  - ERSEM equation
         !pe_RP = MIN(self%qplc/(qpc+ZeroX), self%qnlc/(qnc+ZeroX), 1.0_rk)

          
         ! Source equations
         _SET_ODE_(self%id_p,(DIPup  -Preg - DthP )/PMass) ! Consider DOCp + DOCpup
         _SET_ODE_(self%id_N1p, -DIPup/PMass)
         _SET_ODE_(self%id_TA,  DIPup/PMass) ! Alkalinity contributions: -1 for PO4         
         _SET_ODE_(self%id_RPp,DthP*self%part_frac/PMass)  ! HP Took pe_RP from ERSEM - may need to rethink
         _SET_ODE_(self%id_R1p,(DthP*(1._rk-self%part_frac) + Preg)/PMass) ! HPTook pe_RP from ERSEM - may need to rethink

         ! Set Diagnostic
         _SET_DIAGNOSTIC_(self%id_Preg, Preg/PMass)
         _SET_DIAGNOSTIC_(self%id_DthP, DthP/PMass)
         
         !Diagnostics fro flux diagram and to match ERSEM terminology
         _SET_DIAGNOSTIC_(self%id_fN1PIp, DIPup/PMass)
         _SET_DIAGNOSTIC_(self%id_fPIR1p,  (DthP*(1._rk-self%part_frac) + Preg)/PMass)            
         _SET_DIAGNOSTIC_(self%id_fPIRPp,  DthP*self%part_frac/PMass)
         
        !  write(*,*) 'Hlth, Chlth, PC, PCu, PCoptT,PQt, PQv,  APP, AfP, APoptP', Hlth, Chlth, PC, PCu, PCoptT,PQt, PQv,  APP, AfP, APoptP


!==============DRAMA NITROGEN=======================
!==================================================

          
         !uptake of NO3 into protist biomass (mgN m-3 d-1   )
         NO3up = protCTot*upNO3
          
          !uptake of NH4 into biomass
         NH4up = protCTot*upNH4
         
         
         ! if NC exceeds NCmax (actually the maximum that halts NH4 usage) then this excess is voided (gN gC-1 d-1) HP: usng
         ! background values as sink
         IF(NC>self%NCm) then
            ! write (*,*) 'NC','NCm' ,NC , self%NCm
             NH4_reg = (n-protCTot*self%NCm)/onedayX
             !write(*,*) 'NH4_reg', NH4_reg
         else
             NH4_reg = 0._rk
         endif 
        
       ! AA_Ngro =     uptake of DFAA with respect to N (noting that DFAA is C,N) - ignoring for now as not including DFAA in model
          
         !loss of N through death (gN m-3 d-1)
         DthN = nP*Dth
         
         ! Source equations
         _SET_ODE_(self%id_n, (NO3up +  NH4up - DthN- NH4_reg)/NMass) ! DOCnup consider if DOCn uptake should be here
         _SET_ODE_(self%id_N3n, -NO3up/NMass)
         _SET_ODE_(self%id_N4n, -NH4up/NMass)
         _SET_ODE_(self%id_TA, (NO3up-NH4up)/NMass)
         _SET_ODE_(self%id_RPn, (DthN*self%part_frac)/NMass) 
         _SET_ODE_(self%id_R1n, (DthN*(1._rk-self%part_frac) + NH4_reg)/NMass)
          
         ! Set Diagnostic
         _SET_DIAGNOSTIC_(self%id_DthN, DthN/NMass)
         _SET_DIAGNOSTIC_(self%id_Nreg, NH4_reg/NMass)
         _SET_DIAGNOSTIC_(self%id_upP, upP)
         _SET_DIAGNOSTIC_(self%id_upNO3, upNO3)
         _SET_DIAGNOSTIC_(self%id_upNH4, upNH4)

!==============DRAMA ALLELOPATHY=======================
!==================================================
 !        if (self%use_allelop) then
 !           !modulation of synthesis of allelochemicals as a function of NCu and PCu status
 !           alloCon = MAX((1.0_rk - NCu)**self%NalloH,(1._rk- PCu)**self%PalloH)
  !          ! sysnthesis is a basal proportion of the total C-fixation rate as defined by alloCo and N/P stress
  !          alloSyn = Cfix*protCTot*(self%alloCo + self%alloSynmpc*alloCon)
  !          ! there is no recycling of alloC back into the internal C-pool
  !          !leakage of allelochemicals (gC m-3 d-1)
  !          alloClk = alloSyn*(alloCC/self%alloCCm)**self%alloLkH + alloC*Dth
  !       else
  !          alloSyn = 0._rk
  !          alloClk = 0._rk
  !       end if 

        _SET_DIAGNOSTIC_(self%id_PC, PC)
        _SET_DIAGNOSTIC_(self%id_PCu,  PCu)
        _SET_DIAGNOSTIC_(self%id_NC,   NC)
        if (self%use_Si) _SET_DIAGNOSTIC_(self%id_SiC,   SiC)
        _SET_DIAGNOSTIC_(self%id_NCu,   NCu)
        _SET_DIAGNOSTIC_(self%id_SiCu,   SiCu)
        _SET_DIAGNOSTIC_(self%id_CCu,   CCu)
        _SET_DIAGNOSTIC_(self%id_Hlth,   Hlth)
        _SET_DIAGNOSTIC_(self%id_Chlth,   Chlth)
        _SET_DIAGNOSTIC_(self%id_ChlC,  ChlC)
        _SET_DIAGNOSTIC_(self%id_Dth,   Dth)
        _SET_DIAGNOSTIC_(self%id_protCTot,   protCTot)
        _SET_DIAGNOSTIC_(self%id_Cfix,   Cfix)
        _SET_DIAGNOSTIC_(self%id_MC,   MC)
        _SET_DIAGNOSTIC_(self%id_RelMC,   RelMC)
        _SET_DIAGNOSTIC_(self%id_MCcon,   MCcon)
        if (self%use_N2fix) then
            if (self%use_internal_N2up) then
                 _SET_DIAGNOSTIC_(self%id_AfN2,   AfN2)
                _SET_DIAGNOSTIC_(self%id_APN2,   APN2)
                _SET_DIAGNOSTIC_(self%id_N2Qv,   N2Qv)
                _SET_DIAGNOSTIC_(self%id_N2Qt,   N2Qt)
            else
                _SET_DIAGNOSTIC_(self%id_Cresv,   Cresv)
                _SET_DIAGNOSTIC_(self%id_NTR_d,   NTR_d)
                _SET_DIAGNOSTIC_(self%id_NTR_syn,   NTR_syn)
                _SET_DIAGNOSTIC_(self%id_NTRmax,   NTRmax)
                _SET_DIAGNOSTIC_(self%id_NTR_c,   X/protCTot)
            end if 
            _SET_DIAGNOSTIC_(self%id_N2fix,   N2fix)
            _SET_DIAGNOSTIC_(self%id_act_N2fix,   act_N2fix)    
        end if
        
        !Diagnostics for flux diagram and to match ERSEM terminology
         _SET_DIAGNOSTIC_(self%id_fN3PIn, NO3up/NMass)
         _SET_DIAGNOSTIC_(self%id_fN4PIn,  NH4up/NMass)
         _SET_DIAGNOSTIC_(self%id_fPIR1n, (DthN*(1._rk-self%part_frac) + NH4_reg)/NMass)
         _SET_DIAGNOSTIC_(self%id_fPIRPn, (DthN*self%part_frac)/NMass)


    
      _SET_DIAGNOSTIC_(self%id_NH4Qv, NH4Qv)
      _SET_DIAGNOSTIC_(self%id_NH4Qt,  NH4Qt)
      _SET_DIAGNOSTIC_(self%id_AfNH4, AfNH4)
      _SET_DIAGNOSTIC_(self%id_APNH4, APNH4)                          ! NH4 uptake 
      _SET_DIAGNOSTIC_(self%id_NO3Qv, NO3Qv)
      _SET_DIAGNOSTIC_(self%id_NO3Qt, NO3Qt)
      _SET_DIAGNOSTIC_(self%id_AfNO3, AfNO3)
      _SET_DIAGNOSTIC_(self%id_APNO3,  APNO3)                      !NO3 uptake
      _SET_DIAGNOSTIC_(self%id_PQv, PQv)
      _SET_DIAGNOSTIC_(self%id_PQt, PQt)
      _SET_DIAGNOSTIC_(self%id_AfP, AfP)
      _SET_DIAGNOSTIC_(self%id_APP, APP)
      if (self%use_Si) _SET_DIAGNOSTIC_(self%id_VSi, VSi)
! set diagnostitcs for debugging
           _SET_DIAGNOSTIC_(self%id_test1, UmOp)
        !   _SET_DIAGNOSTIC_(self%id_test2, AfP)
        !   _SET_DIAGNOSTIC_(self%id_test3, APP)
        !   _SET_DIAGNOSTIC_(self%id_test4, PC)
        !   _SET_DIAGNOSTIC_(self%id_test5, UmOp)
        !   _SET_DIAGNOSTIC_(self%id_test6, Hlth)
        !   _SET_DIAGNOSTIC_(self%id_test1, NCu)
           _SET_DIAGNOSTIC_(self%id_test2, upDOC)
           _SET_DIAGNOSTIC_(self%id_test3, norm)
        !   _SET_DIAGNOSTIC_(self%id_test4, NC)
        !   _SET_DIAGNOSTIC_(self%id_test5, UmT)
        !   _SET_DIAGNOSTIC_(self%id_test6, PCu)
        !   _SET_DIAGNOSTIC_(self%id_test1, NCu)
           _SET_DIAGNOSTIC_(self%id_test4, AfNH4)
           _SET_DIAGNOSTIC_(self%id_test5, APNH4)
        !   _SET_DIAGNOSTIC_(self%id_test4, NC)
        !   _SET_DIAGNOSTIC_(self%id_test5, UmOp)
        !   _SET_DIAGNOSTIC_(self%id_test6, PCu)
          _SET_DIAGNOSTIC_(self%id_UmT, UmT)
          _SET_DIAGNOSTIC_(self%id_PS, PS)
          _SET_DIAGNOSTIC_(self%id_alphaT, alphaT)
          _SET_DIAGNOSTIC_(self%id_Pinh, Pinh)
        !  _SET_DIAGNOSTIC_(self%id_test5, ChlC)
          _SET_DIAGNOSTIC_(self%id_test6, Hlth)

          ! Leave spatial loops (if any)
      ! setup diagnostics to calculate gross and primary production as well as respiration
      _LOOP_END_

   end subroutine do

   function get_sinking_rate(self,_ARGUMENTS_LOCAL_) result(SD)
      class (type_ersem_drama_primary_producer),intent(in) :: self
      _DECLARE_ARGUMENTS_LOCAL_

      real(rk) :: c,metc,PSapp,n
      real(rk) :: SD
      real(rk) :: protCTot,NC,NCu

    !   _GET_(self%id_c,c)
    !   _GET_(self%id_metc,metc)
    !   _GET_(self%id_psapp,PSapp)
    !   _GET_(self%id_n,n)
         _GET_WITH_BACKGROUND_(self%id_c,c)
         _GET_WITH_BACKGROUND_(self%id_metc,metc)
         _GET_WITH_BACKGROUND_(self%id_psapp,PSapp)
         _GET_WITH_BACKGROUND_(self%id_n,n)
            
         n=n*NMass
         protCTot = c + metc + PSapp! +alloC.  Using background values to avoid division by 0 (but does this accumulate?)
         
         !protist N:C (gN gC-1)
         NC= n/protCTot
         IF (NC<=self%NCopt .AND. NC>=self%NCo) then
            NCu = (1._rk+self%KQN)*(NC-self%NCo)/((NC-self%NCo)+self%KQN*(self%NCopt-self%NCo))
         ELSEIF(NC>self%NCopt) then
            NCu = 1._rk
         ELSE
            NCu = 0._rk
         ENDIF
         
   !   SD = self%resm * MAX(0._rk, self%esni - NCu) !+ self%rm 
        ! calculate sinking rate: ascent rate with buoyancy linked to nutrient status. At the value of NCu=ASH, this value is zero (neutral buoyancy) (m d-1)
         SD=0._rk
     IF (protCTot>1.1_rk) SD = self%ASm*2._rk*(((1._rk+self%ASK**self%ASH)*(NCu**self%ASH)/(NCu**self%ASH+self%ASK**self%ASH))-0.5_rk)
     !   write(*,*) 'SD', SD
     if (self%use_Si) SD = MAX(SD,0._rk) ! Positive here is sinking... in get_vertical_movement negative sinks RT Diatoms sink when nutrient stress but they don't float. 
    ! write(*,*) 'SD', SD

   end function

   subroutine get_vertical_movement(self,_ARGUMENTS_GET_VERTICAL_MOVEMENT_)
      class (type_ersem_drama_primary_producer),intent(in) :: self
      _DECLARE_ARGUMENTS_GET_VERTICAL_MOVEMENT_

      real(rk) :: SD

      _LOOP_BEGIN_

!         Retrieve local state
        SD = -get_sinking_rate(self,_ARGUMENTS_LOCAL_)
        _SET_DIAGNOSTIC_(self%id_AS, SD)
        ! Add sinking rate to all state variables
        _SET_VERTICAL_MOVEMENT_(self%id_c,SD)
        _SET_VERTICAL_MOVEMENT_(self%id_metC,SD)
        _SET_VERTICAL_MOVEMENT_(self%id_psapp,SD)
        _SET_VERTICAL_MOVEMENT_(self%id_p,SD)
        _SET_VERTICAL_MOVEMENT_(self%id_n,SD)
        if (self%use_Si) _SET_VERTICAL_MOVEMENT_(self%id_s,SD)
        _SET_VERTICAL_MOVEMENT_(self%id_chl,SD)
        if (use_iron) _SET_VERTICAL_MOVEMENT_(self%id_f,SD)

      _LOOP_END_

   end subroutine get_vertical_movement

end module
