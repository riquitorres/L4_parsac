#include "fabm_driver.h"

! DRAMA-based FABM/ERSEM zooplankton. The core C and metabolite C pools
! determine carbon status; prey capture, digestion and assimilation transfer
! resources to the metabolite pool, and C_syn transfers C to core biomass.
! See Flynn and Mitra, DRAMA v4, sections 3.1, 4.2 and 5.2.3:
! https://zenodo.org/records/13354425/files/DRAMAzen4.pdf
!
! swCI=0 uses configured capture indices; swCI=2 calculates encounters
! using prey size, motility and turbulence. swCI=1 is not implemented.
! When depth-integrated prey is below Minprey, the code uses a separate
! overwintering branch rather than the feeding equations.
! Carbon pools are in mg C/m3 and process rates use the ERSEM per-day unit.
module ersem_drama_metazoa

   use fabm_types
   use fabm_particle
   use fabm_expressions
   use fabm_builtin_models

   use ersem_shared
   use ersem_pelagic_base
   use ersem_DRAMA_utils

   implicit none

   private

   type,extends(type_ersem_pelagic_base),public :: type_ersem_drama_metazoa
      ! Variables
      type (type_model_id),         allocatable,dimension(:) :: id_prey
      type (type_dependency_id),    allocatable,dimension(:) :: id_C_p,id_preyn,id_preyp,id_preys,id_preyf,id_preyl, id_preyalloc ! id_C_p !  mgC m-3 prey C-biomass concentration in DRAMA
      ! type (type_state_variable_id),allocatable,dimension(:) :: id_preyf_target
      type (type_state_variable_id)      :: id_O3c,id_O2o,id_L2c,id_TA
      type (type_state_variable_id)      :: id_R1c,id_R1p,id_R1n
      type (type_state_variable_id)      :: id_R2c
      type (type_state_variable_id)      :: id_RPc,id_RPp,id_RPn,id_RPs
      type (type_state_variable_id)      :: id_N1p,id_N4n

    !   type (type_state_variable_id) :: id_C_p !  mgC m-3 prey C-biomass concentration
      ! type (type_state_variable_id) :: id_c !  mgC m-3 zooplankton core C-biomass
      type (type_state_variable_id) :: id_cell !  cell m-3 initial cell m-3 from 1.1* Ccello
      ! type (type_state_variable_id) :: id_metc !  mgC m-3 zooplankton core C-biomass
     

      type (type_dependency_id)          :: id_ETW,id_eO2mO2
      type (type_dependency_id)            :: id_phx, id_X1X
      type (type_dependency_id)          :: id_totprey
      type (type_horizontal_dependency_id) :: id_intprey
      type (type_dependency_id)          :: id_eps
      type (type_diagnostic_variable_id) :: id_fZIO3c,id_calc
      type (type_diagnostic_variable_id) :: id_fZIRDc,id_fZIRPc
      type (type_diagnostic_variable_id) :: id_fZIRDn,id_fZIRPn,id_fZINIn
      type (type_diagnostic_variable_id) :: id_fZIRDp,id_fZIRPp,id_fZINIp
      type (type_diagnostic_variable_id), allocatable,dimension(:) :: id_fpreyc,id_fpreyn,id_fpreyp,id_fpreys

      ! type (type_diagnostic_variable_id) ::   id_AE_C 
      ! type (type_diagnostic_variable_id) ::   id_AE_Fe 
      ! type (type_diagnostic_variable_id) ::   id_AE_N 
      ! type (type_diagnostic_variable_id) ::   id_AE_P 
      type (type_diagnostic_variable_id), allocatable,dimension(:) ::   id_AEqlCon_p 
      type (type_diagnostic_variable_id), allocatable,dimension(:) ::   id_TotpreyC_p 
      type (type_diagnostic_variable_id) ::   id_AEqnCon 
      type (type_diagnostic_variable_id) ::   id_assC 
      ! type (type_diagnostic_variable_id) ::   id_assFe 
      type (type_diagnostic_variable_id) ::   id_assN 
      type (type_diagnostic_variable_id) ::   id_assP 
      ! type (type_diagnostic_variable_id) ::   id_ATK 
      type (type_diagnostic_variable_id) ::   id_balCat 
      type (type_diagnostic_variable_id) ::   id_BR 
      type (type_diagnostic_variable_id) ::   id_C_syn 
      ! type (type_diagnostic_variable_id) ::   id_CannCC 
      type (type_diagnostic_variable_id) ::   id_CannCon 
      type (type_diagnostic_variable_id) ::   id_CannCvd 
      ! type (type_diagnostic_variable_id) ::   id_CannMC 
      type (type_diagnostic_variable_id) ::   id_Cass 
      type (type_diagnostic_variable_id) ::   id_CatCO2 
      type (type_diagnostic_variable_id) ::   id_CatRCC 
      ! type (type_diagnostic_variable_id) ::   id_Ccell 
      ! type (type_diagnostic_variable_id) ::   id_Ccell_p 
      ! type (type_diagnostic_variable_id) ::   id_Ccell_zoo 
      ! type (type_diagnostic_variable_id) ::   id_CcellaT 
      ! type (type_diagnostic_variable_id) ::   id_CcelloT 
      ! type (type_diagnostic_variable_id) ::   id_CcelloTs 
      ! type (type_diagnostic_variable_id) ::   id_CCex 
      ! type (type_diagnostic_variable_id) ::   id_ccsm 
      ! type (type_diagnostic_variable_id) ::   id_ccso 
      type (type_diagnostic_variable_id) ::   id_CCu 
      ! type (type_diagnostic_variable_id) ::   id_CCuDth 
      ! type (type_diagnostic_variable_id) ::   id_cell_gro 
      ! type (type_diagnostic_variable_id) ::   id_cellex 
      ! type (type_diagnostic_variable_id) ::   id_cellU 
      ! type (type_diagnostic_variable_id) ::   id_cellUm 
      type (type_diagnostic_variable_id), allocatable,dimension(:) ::   id_CI_pOP 
      ! type (type_diagnostic_variable_id) ::   id_cpHmax 
      ! type (type_diagnostic_variable_id) ::   id_cpHmin 
      type (type_diagnostic_variable_id) ::   id_Crecy 
      type (type_diagnostic_variable_id) ::   id_csm 
      ! type (type_diagnostic_variable_id) ::   id_cSmax 
      ! type (type_diagnostic_variable_id) ::   id_cSmin 
      type (type_diagnostic_variable_id) ::   id_csmOp 
      type (type_diagnostic_variable_id) ::   id_cso 
      type (type_diagnostic_variable_id) ::   id_csoOp 
      type (type_diagnostic_variable_id) ::   id_csopt 
      type (type_diagnostic_variable_id) ::   id_Cvd 
      type (type_diagnostic_variable_id) ::   id_Cxs 
      type (type_diagnostic_variable_id) ::   id_Czoo 
      type (type_diagnostic_variable_id) ::   id_digC 
      type (type_diagnostic_variable_id) ::   id_digCannC 
      type (type_diagnostic_variable_id) ::   id_digFe 
      type (type_diagnostic_variable_id) ::   id_digN 
      type (type_diagnostic_variable_id) ::   id_digP 
      type (type_diagnostic_variable_id), allocatable,dimension(:) ::   id_digP_p,id_digN_p, id_digC_p,id_digFe_p
      type (type_diagnostic_variable_id) ::   id_DOCvoid 
      type (type_diagnostic_variable_id) ::   id_Dth 
      ! type (type_diagnostic_variable_id) ::   id_DthCC 
      ! type (type_diagnostic_variable_id) ::   id_DthCell 
      ! type (type_diagnostic_variable_id) ::   id_DthMC 
      ! type (type_diagnostic_variable_id) ::   id_Enc_p 
      ! type (type_diagnostic_variable_id) ::   id_Enc_self 
      ! type (type_diagnostic_variable_id) ::   id_ESD_Z 
      ! type (type_diagnostic_variable_id) ::   id_Fe_reg 
      ! type (type_diagnostic_variable_id) ::   id_FeC_p 
      ! type (type_diagnostic_variable_id) ::   id_FeCdig 
      ! type (type_diagnostic_variable_id) ::   id_Fevd 
      type (type_diagnostic_variable_id) ::   id_GCu 
      ! type (type_diagnostic_variable_id) ::   id_GGE_C 
      ! type (type_diagnostic_variable_id) ::   id_GGE_Fe 
      ! type (type_diagnostic_variable_id) ::   id_GGE_N 
      ! type (type_diagnostic_variable_id) ::   id_GGE_P 
      type (type_diagnostic_variable_id) ::   id_Hlth 
      type (type_diagnostic_variable_id) ::   id_IC_cann 
      type (type_diagnostic_variable_id), allocatable,dimension(:)  ::   id_IC_p, id_Enc_p, id_PR_pALT ! Not ignoring Dynamic prey encounter calculation
      type (type_diagnostic_variable_id), allocatable,dimension(:)  :: id_Nx_p, id_NxCap_p, id_colCap_p
      ! type (type_diagnostic_variable_id) ::   id_IFe_p 
      ! type (type_diagnostic_variable_id) ::   id_IN_p 
      type (type_diagnostic_variable_id) ::   id_incC 
      type (type_diagnostic_variable_id) ::   id_incFe 
      type (type_diagnostic_variable_id) ::   id_incN 
      type (type_diagnostic_variable_id) ::   id_incP 
      type (type_diagnostic_variable_id) ::   id_ingC_zoo 
      ! type (type_diagnostic_variable_id) ::   id_ingFe_zoo 
      type (type_diagnostic_variable_id) ::   id_ingN_zoo 
      type (type_diagnostic_variable_id) ::   id_ingP_zoo 
      type (type_diagnostic_variable_id) ::   id_ingSi_zoo 
      ! type (type_diagnostic_variable_id) ::   id_IP_p 
      ! type (type_diagnostic_variable_id) ::   id_ISi_p 
      ! type (type_diagnostic_variable_id) ::   id_KQPT 
      ! type (type_diagnostic_variable_id) ::   id_lkCon 
      ! type (type_diagnostic_variable_id) ::   id_MCC 
      type (type_diagnostic_variable_id) ::   id_MCcon 
      ! type (type_diagnostic_variable_id) ::   id_MCex 
      type (type_diagnostic_variable_id) ::   id_minRat 
      type (type_diagnostic_variable_id) ::   id_N_reg 
      ! type (type_diagnostic_variable_id) ::   id_NC_p 
      ! type (type_diagnostic_variable_id) ::   id_NCdig 
      ! type (type_diagnostic_variable_id) ::   id_nos_p 
      type (type_diagnostic_variable_id) ::   id_nos_Zoo 
      type (type_diagnostic_variable_id) ::   id_Nvd 
      type (type_diagnostic_variable_id) ::   id_P_reg 
      ! type (type_diagnostic_variable_id) ::   id_PC_p 
      ! type (type_diagnostic_variable_id) ::   id_PCC_cann 
      ! type (type_diagnostic_variable_id) ::   id_PCC_p 
      ! type (type_diagnostic_variable_id) ::   id_PCdig 
      type (type_diagnostic_variable_id) ::   id_PCoptT 
      ! type (type_diagnostic_variable_id) ::   id_PCR_p 
      ! type (type_diagnostic_variable_id) ::   id_PCRiI_cann 
      ! type (type_diagnostic_variable_id) ::   id_PCRiI_p 
      ! type (type_diagnostic_variable_id) ::   id_pHDth 
      ! type (type_diagnostic_variable_id) ::   id_pHmaxop 
      ! type (type_diagnostic_variable_id) ::   id_pHminop 
      type (type_diagnostic_variable_id) ::   id_pHreg 
      ! type (type_diagnostic_variable_id) ::   id_PR_p 
      ! type (type_diagnostic_variable_id) ::   id_PR_pALT 
      ! type (type_diagnostic_variable_id) ::   id_PR_self 
      type (type_diagnostic_variable_id), allocatable,dimension(:) ::   id_predCon_p, id_PCRiI_p 
      type (type_diagnostic_variable_id) ::   id_Pvd 
      type (type_diagnostic_variable_id), allocatable,dimension(:)  ::    id_qnAE_p, id_opAE_p
      ! type (type_diagnostic_variable_id) ::   id_r_p 
      ! type (type_diagnostic_variable_id) ::   id_r_Z 
      ! type (type_diagnostic_variable_id) ::   id_RatFeC 
      type (type_diagnostic_variable_id) ::   id_RatNC 
      type (type_diagnostic_variable_id) ::   id_RatPC 
      ! type (type_diagnostic_variable_id) ::   id_rcs 
      type (type_diagnostic_variable_id) ::   id_rcsm 
      type (type_diagnostic_variable_id) ::   id_rcso 
      type (type_diagnostic_variable_id) ::   id_regC 
      type (type_diagnostic_variable_id) ::   id_regFe 
      type (type_diagnostic_variable_id) ::   id_regN 
      type (type_diagnostic_variable_id) ::   id_regP 
      type (type_diagnostic_variable_id) ::   id_RelMC 
      ! type (type_diagnostic_variable_id) ::   id_rpHmax 
      ! type (type_diagnostic_variable_id) ::   id_rpHmin 
      ! type (type_diagnostic_variable_id) ::   id_rSmax 
      ! type (type_diagnostic_variable_id) ::   id_rSmin 
      type (type_diagnostic_variable_id) ::   id_rXSA 
      type (type_diagnostic_variable_id) ::   id_Sat 
      ! type (type_diagnostic_variable_id) ::   id_sd2 
      ! type (type_diagnostic_variable_id) ::   id_sd3 
      ! type (type_diagnostic_variable_id) ::   id_sd4 
      ! type (type_diagnostic_variable_id) ::   id_SDth 
      ! type (type_diagnostic_variable_id) ::   id_Smaxop 
      ! type (type_diagnostic_variable_id) ::   id_Sminop 
      type (type_diagnostic_variable_id) ::   id_Sreg 
      type (type_diagnostic_variable_id), allocatable,dimension(:)  ::    id_stoichCon_p 
      ! type (type_diagnostic_variable_id) ::   id_TCmot 
      ! type (type_diagnostic_variable_id) ::   id_TCup 
      ! type (type_diagnostic_variable_id) ::   id_TDth 
      ! type (type_diagnostic_variable_id) ::   id_TK 
      ! type (type_diagnostic_variable_id) ::   id_TKL 
      ! type (type_diagnostic_variable_id) ::   id_TKopt 
      type (type_diagnostic_variable_id) ::   id_Treg 
      type (type_diagnostic_variable_id) ::   id_UmOp 
      type (type_diagnostic_variable_id) ::   id_UmT 
      type (type_diagnostic_variable_id), allocatable,dimension(:)  ::   id_v_p 
      type (type_diagnostic_variable_id) ::   id_v_Zoo 
      type (type_diagnostic_variable_id) ::   id_ZooCtot 
      type (type_diagnostic_variable_id) ::   id_ZooFe 
      type (type_diagnostic_variable_id) ::   id_ZooN 
      type (type_diagnostic_variable_id) ::   id_ZooP 
      type (type_diagnostic_variable_id) ::   id_ws  
      type (type_diagnostic_variable_id) ::   id_AE_C
      type (type_diagnostic_variable_id) ::   id_GGE_C    
! DRAMA Parameters
      ! pH, Salinity and temperature control on growth curve parameters
      real(rk) :: a 
      real(rk),allocatable :: AEm_p(:), AEo_p(:), CRi_p(:),OptCR_p(:), a_p(:), b_p(:) 
      real(rk),allocatable :: NxH_p(:), ESD_p(:), alloCCm_p(:)
      real(rk),allocatable :: colmax_p(:), colK_p(:), colH_p(:)   ! density-linked (colony) capture refuge
      integer, allocatable :: swMot_p(:)
      logical, allocatable :: ispom_p(:)          ! prey is particulate detritus (2026-12-05)
      real(rk),allocatable :: labR_p(:)           ! labile (digestible) fraction of detrital prey: caps its AE
      real(rk) :: avgCZoo , ESD_Z
      real(rk) :: b 
      real(rk) :: CannAE 
      real(rk) :: CannCR 
      real(rk) :: CannuH 
      real(rk) :: CannuK 
      real(rk) :: CcelloTopt 
      real(rk) :: CcelloZ 
      real(rk) :: CCuH 
      real(rk) :: CCuK 
   !  real(rk) :: celldH 
   !  real(rk) :: celldK 
      real(rk) :: cESDH 
      real(rk) :: cESDK 
      real(rk) :: cESDsH 
      real(rk) :: CR 
      real(rk) :: CRi_cann 
      real(rk) :: csH 
      real(rk) :: csK 
      real(rk) :: dil 
      !  real(rk) :: dived 
      !  real(rk) :: divst 
      real(rk) :: DthCCu 
      real(rk) :: DthCCuH 
      real(rk) :: Dtho 
      real(rk) :: DthpH 
      real(rk) :: DthpHH 
      real(rk) :: DthS 
      real(rk) :: DthSH 
      real(rk) :: DthT 
      real(rk) :: DthTH 
      real(rk) :: Ea 
      real(rk) :: EH 
      real(rk) :: EL 
!      real(rk) :: FeCm 
      real(rk) :: FqlH 
      real(rk) :: FqnH 
      real(rk) :: FqnK 
      real(rk) :: initZoo 
      real(rk) :: KQP 
      real(rk) :: MCconH 
      real(rk) :: MCconK 
      real(rk) :: MCm 
      real(rk) :: MCo 
      real(rk) :: MCopt 
      real(rk) :: multXSA 
      real(rk) :: NCopt 
      real(rk) :: PCo 
      real(rk) :: PCopt 
      real(rk),allocatable :: PreduH_p(:) 
      real(rk),allocatable :: PreduK_p(:) 
      real(rk) :: psOpt 
      real(rk) :: Q10mot 
      real(rk) :: Q10up, Q10enz 
      real(rk) :: RelCcells 
      real(rk) :: rs2 
      real(rk) :: rs3 
      real(rk) :: rs4 
      real(rk) :: S 
      real(rk) :: s1 
      real(rk) :: s5 
      real(rk) :: satK 
      real(rk) :: SCuH 
      real(rk) :: SDA 
      integer :: swAlloGraz 
      integer :: swCcell 
      integer :: swCI 
      integer :: swMot 
      integer :: swZoo 
      real(rk) :: Um 
      real(rk) :: urB1_O2           ! oxygen parameters
      real(rk) :: ZooMot 
! DRAMA Variables
      ! Parameters
      integer  :: nprey
      real(rk) :: qpc,qnc
      real(rk) :: q10,chro,minfood,chuc
      ! real(rk),allocatable :: suprey(:),pu_ea(:)
      real(rk) :: sum
      real(rk) :: sdo, sd, srs
      real(rk) :: pu
      real(rk) :: pe_R1
      real(rk) :: gutdiss
      real(rk) :: xR1n,xR1p
      real(rk) :: Minprey,repw,mort
      ! ERSEM global parameters
      real(rk) :: R1R2
      ! Dissolved share of voided (undigested) prey matter: sloppy feeding, excretion and leaching from faecal
      ! material (2026-12-16; see the fvdDOM parameter)
      real(rk) :: fvdDOM
      real(rk) :: pHCuH,pHH,pHK, pHmax, pHmin, pHopt 
      real(rk) :: SH, SK, Smax, Smin, Sopt 
      real(rk) :: Tlow, Topt 
      logical  :: use_Salinity, assign_turb
      real(rk) :: ASm, ASH, ASK           
      real (rk) :: epsi                                                                            ! Buoyancy 
   contains
!     Model procedures
      procedure :: initialize
      procedure :: do
      procedure :: get_vertical_movement
      procedure :: get_sinking_rate
   end type type_ersem_drama_metazoa

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_drama_metazoa),intent(inout),target :: self
      integer,                           intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
      integer           :: iprey
      character(len=16) :: index
      class (type_weighted_sum),pointer :: totprey_summation
      class (type_depth_integral),pointer :: total_prey_integrator
      real(rk)          :: pu_ea,pu_eaR
      logical           :: preyispom
      real(rk)          :: c0, initCC
!EOP
!-----------------------------------------------------------------------
!BOC 
      ! pH, S and T controls on growth curve parameters
      call  self%get_parameter(self%use_Salinity,'use_Salinity','',          'use Salinity regulation of growth',default=.false.)
      call  self%get_parameter(self%assign_turb,'assign_turb','',          'assign turbulence for prey encounters',default=.false.)
      if (self%assign_turb) call  self%get_parameter(self%epsi,'epsi','',           'turbulence for prey encounters')
      call  self%get_parameter(self%swCI,   'swCI',  'dl',  'switch between using direct input (0) values for CI, or allometric-related based on one of two options (1 vs 2)',  default=1, minimum=0, maximum=2)      
      call  self%get_parameter(self%avgCZoo,   'avgCZoo',  'pgC organism-1',  'average organism (metazoan zooplankton) size',  default=10000._rk)
      call  self%get_parameter(self%ESD_Z,   'ESD_Z',  'um',  'characteristic length scale of organism',  default=300._rk)
    !   call  self%get_parameter(self%Bk,   'Bk',  'eV K-1',  'Bolzmann constant',  default=8.62e-05_rk) ALREADY IN SHARED
      call  self%get_parameter(self%CannAE,   'CannAE',  'dl',  'AE for cannibalism',  default=1._rk)
      ! 2026-12-16: R1R2 was declared but never read, so the DOC split was undefined. fvdDOM is new; default 0 keeps
      ! the earlier behaviour (all voided prey matter to POM).
      call  self%get_parameter(self%R1R2,   'R1R2',  '-',  'labile (R1) fraction of the DOC released by zooplankton; the rest goes to semi-labile R2',  default=0.5_rk, minimum=0._rk, maximum=1._rk)
      call  self%get_parameter(self%fvdDOM, 'fvdDOM', '-',  'fraction of voided (undigested) prey C, N and P released as dissolved organic matter (sloppy feeding, excretion, leaching from faecal material); the rest goes to POM (0 = all to POM)',  default=0._rk, minimum=0._rk, maximum=1._rk)
      call  self%get_parameter(self%CannCR,   'CannCR',  'dl',  'proportion of self-encounters (cannibalism) resulting in capture',  default=0.05_rk)
      call  self%get_parameter(self%CannuH,   'CannuH',  'dl',  'H for MC feedback on cannibalism',  default=8._rk)
      call  self%get_parameter(self%CannuK,   'CannuK',  'dl',  'K for MC feedback on cannibalism',  default=0.4_rk)
!      call  self%get_parameter(self%CcelloTopt,   'CcelloTopt',  'pgC cell-1',  'minimum Ccell at T=RT',  default=500._rk)  !HP not used in current code
!      call  self%get_parameter(self%CcelloZ,   'CcelloZ',  'dl',  'proportion of decrease in cell C (size) per degree C for the minimum cell size',  default=0.05_rk)  !HP not used in current code
      call  self%get_parameter(self%CCuH,   'CCuH',  'dl',  'H for control of CCu on growth rate',  default=4._rk)
      call  self%get_parameter(self%CCuK,   'CCuK',  'dl',  'K for control of CCu on growth rate',  default=0.2_rk)
      ! call  self%get_parameter(self%celldH,   'celldH',  'dl',  'curve shaping parameter for cell division',  default=10._rk)
      ! call  self%get_parameter(self%celldK,   'celldK',  'dl',  'curve shaping parameter for cell division',  default=0.001_rk)

      call  self%get_parameter(self%CR,   'CR',  'dl',  'catabolic (basal) respiration quotient; the actual value is related to Umax on the argument that organisms with a higher umax also "live faster" and have a higher basal level of activity',  default=0.05_rk)
!      call  self%get_parameter(self%csH,   'csH',  'dl',  'response curve parameter relating stress to cell size',  default=4._rk) !HP not currently coded
!      call  self%get_parameter(self%csK,   'csK',  'dl',  'response curve parameter relating stress to cell size',  default=0.1_rk) !HP nt currently coded
      ! call  self%get_parameter(self%dived,   'dived',  'dl',  'fraction of day at which the cell division cycle ends (must be between 0 and 1, and larger than divst)',  default=0.55_rk)
      ! call  self%get_parameter(self%divst,   'divst',  'dl',  'fraction of day at which the cell division cycle starts (must be between 0 and 1, and smaller than divend)',  default=0.5_rk)
      call  self%get_parameter(self%DthCCu,   'DthCCu',  'd-1',  'death rate when CCu =0',  default=0.1_rk)
      call  self%get_parameter(self%DthCCuH,   'DthCCuH',  'dl',  'shape factor for death related to CCu',  default=10._rk)
      call  self%get_parameter(self%Dtho,   'Dtho',  'd-1',  'minimum (default) death rate',  default=0.01_rk)
      call  self%get_parameter(self%DthpH,   'DthpH',  'dl',  'scalar for death impact of high pH',  default=2._rk)
      call  self%get_parameter(self%DthpHH,   'DthpHH',  'dl',  'curve former for death link to pH; 1 is linear; high values become increasing curvilinear',  default=6._rk)
      call  self%get_parameter(self%DthS,   'DthS',  'dl',  'scalar for death impact of poor S',  default=0.1_rk)
      call  self%get_parameter(self%DthSH,   'DthSH',  'dl',  'shape factor for death related to S',  default=10._rk)
      call  self%get_parameter(self%DthT,   'DthT',  'd-1',  'death rate when Treg =0 and TK>TKopt',  default=5._rk)
      call  self%get_parameter(self%DthTH,   'DthTH',  'dl',  'shape factor for death related to high T',  default=5._rk)
      call  self%get_parameter(self%Ea,   'Ea',  'eV',  'activation energy for T-growth relationship',  default=0.7_rk)
      call  self%get_parameter(self%EH,   'EH',  'dl',  'adjustment for high-T tailing; larger value tails quicker',  default=10._rk)
      call  self%get_parameter(self%EL,   'EL',  'dl',  'adjustment for low-T tailing; more negative value tails quicker',  default=-10._rk)
      ! call  self%get_parameter(self%ESD_p,   'ESD_p',  'um',  'ESD of prey type',  default={5,8,6}._rk)
      !call  self%get_parameter(self%FeCm,   'FeCm',  'gFe gC-1',  'maximum Fe:C quota',  default=0.0005_rk)
      call  self%get_parameter(self%FqlH,   'FqlH',  'dl',  'power function that results in AE declining with poor food quality. Value must be >=1',  default=1.2_rk)
      call  self%get_parameter(self%FqnH,   'FqnH',  'dl',  'constant controlling downturn of AEqnCon; high values make a more abrupt downturn',  default=6._rk)
      call  self%get_parameter(self%FqnK,   'FqnK',  'dl',  'constant controlling downturn of AEqnCon; low values make a downturn at higher RelMC',  default=0.2_rk)
      call  self%get_parameter(self%initZoo,   'initZoo',  'mgC m-3',  'initial protist biomass',  default=50._rk)
      call  self%get_parameter(self%KQP,   'KQP',  'dl',  'control constant of quota curve for P:C',  default=0.1_rk)
      call  self%get_parameter(self%MCconH,   'MCconH',  'DL',  'H for MCcon',  default=2._rk)
      call  self%get_parameter(self%MCconK,   'MCconK',  'DL',  'K for MCcon',  default=0.02_rk)
      call  self%get_parameter(self%MCm,   'MCm',  'gC gC-1',  'maximum metabolite pool',  default=0.3_rk)
      call  self%get_parameter(self%MCo,   'MCo',  'gC gC-1',  'minimum effective metabolite pool (there always being a residual level; this value also acts as a buffer against it going negative!)',  default=0.01_rk)
      call  self%get_parameter(self%MCopt,   'MCopt',  'gC gC-1',  'optimum metabolite pool',  default=0.2_rk)
      call  self%get_parameter(self%NCopt,   'NCopt',  'gN gC-1',  'zooplankton N:C for growth under optimal conditions',  default=0.15_rk)
      call  self%get_parameter(self%PCo,   'PCo',  'gP gC-1',  'P:C minimum quota',  default=0.005_rk)
      call  self%get_parameter(self%PCopt,   'PCopt',  'gP gC-1',  'optimal P:C at T=RT',  default=0.02_rk)
      call  self%get_parameter(self%Q10enz,   'Q10enz',  'dl',  'Q10 for enzymes',  default=1.8_rk)
      call  self%get_parameter(self%Q10mot,   'Q10mot',  'dl',  'Q10 for predation acting via increased swimming speeds with lower water viscosity',  default=1.3_rk)
      call  self%get_parameter(self%Q10up,   'Q10up',  'dl',  'Q10 for uptake kinetics',  default=1.3_rk)
!      call  self%get_parameter(self%RelCcells,   'RelCcells',  'dl',  'relative cells size when stressed',  default=1.8_rk) !HP Not used in current code
!      call  self%get_parameter(self%rs2,   'rs2',  'dl',  'optimum capture likelihood at peak1',  default=1._rk) !HP Not used in current code
!      call  self%get_parameter(self%rs3,   'rs3',  'dl',  'optimum capture likelihood at peak2',  default=1._rk)  !HP Not used in current code
!      call  self%get_parameter(self%rs4,   'rs4',  'dl',  'optimum capture likelihood at peak3',  default=0.2_rk) !HP Not used in current code
      call  self%get_parameter(self%satK,   'satK',  'dl',  'constant for satiation control of motility',  default=4._rk)
      call  self%get_parameter(self%SDA,   'SDA',  'dl',  'specific dynamic action (proportion of ingested biomass that is respired, lost, during assimilation into consumer biomass)',  default=0.3_rk)
!      call  self%get_parameter(self%swCcell,   'swCcell',  '',  'switch to enable dynamic ESD for encounters (1 for fixed ESD, while 0 allows ESD to change with the division sequence)',  default=0, minimum=0, maximum=1)  !HP Not used in current code
      call  self%get_parameter(self%Um,   'Um',  'd-1',  'maximum growth rate at T=RT',  default=0.7_rk)
      call self%get_parameter(c0,'c0','mg C/m^3','background concentration')
      call  self%get_parameter(self%pHCuH,   'pHCuH',  'dl',  'H for control of pH-growth curve by cell health status; smaller numbers lessen impact of health',  default=0.5_rk)
      call  self%get_parameter(self%pHH,   'pHH',  'dl',  'output shape control for pH-growth',  default=5._rk)
      call  self%get_parameter(self%pHK,   'pHK',  'dl',  'output shape control for pH-growth',  default=0.5_rk)
      call  self%get_parameter(self%pHmax,   'pHmax',  'pH',  'maximum pH for growth',  default=11._rk)
      call  self%get_parameter(self%pHmin,   'pHmin',  'pH',  'minimum pH for growth',  default=6.6_rk)
      call  self%get_parameter(self%pHopt,   'pHopt',  'pH',  'optimum pH for growth',  default=8.4_rk)
      call  self%get_parameter(self%SCuH,   'SCuH',  'dl',  'output S-u curve control linked to cell health status; smaller numbers lessen impact of health',  default=0.5_rk)
      call  self%get_parameter(self%SH,   'SH',  'dl',  'output S-u curve control',  default=4._rk)
      call  self%get_parameter(self%SK,   'SK',  'dl',  'output S-u curve control',  default=0.4_rk)
      call  self%get_parameter(self%Smax,   'Smax',  '%o',  'max S at NPCu=1',  default=38._rk)
      call  self%get_parameter(self%Smin,   'Smin',  '%o',  'min S at NPCu=1',  default=1._rk)
      call  self%get_parameter(self%Sopt,   'Sopt',  '%o',  'optimum S at NPCu=1',  default=35._rk)
      call  self%get_parameter(self%Tlow,   'Tlow',  'C',  'lowest temperature of the T-u curve before it tails off',  default=12._rk)
      call  self%get_parameter(self%Topt,   'Topt',  'deg C',  'optimal T for growth; reference temperature for UmRT',  default=20._rk)
      call self%get_parameter(self%urB1_O2,'urB1_O2','mmol O_2/mg C','oxygen consumed per unit of carbon respired')
      ! Swimming related parameters (not check that this parameterisation works for zooplankton)
      call  self%get_parameter(self%ASH, 'ASH', 'dl', 'relative nutrient status (e.g. CCu) associated with neutral buoyancy', default=0._rk) 
      call  self%get_parameter(self%ASK, 'ASK','dl', 'curve shape for ascent vs nutrient status', default=5._rk) 
      call  self%get_parameter(self%ASm, 'ASm', 'm d-1', 'maximum ascent rate with buoyancy', default=10._rk) 
      
      !Only call parameters if needed dependng on allometric option
      if ( self%swCI .NE. 0) then
          call  self%get_parameter(self%a,   'a',  'dl',  'Parameter for derivation of C-cell content for protist of a given volume',  default=0.216_rk)
          call  self%get_parameter(self%b,   'b',  'dl',  'parameter for derivation of C-cell content for protist of a given volume',  default=0.939_rk)
          call  self%get_parameter(self%cESDH,   'cESDH',  'dl',  'output shape control for capture ESD',  default=4._rk)
          call  self%get_parameter(self%cESDK,   'cESDK',  'dl',  'output shape control for capture ESD',  default=0.5_rk)
          call  self%get_parameter(self%cESDsH,   'cESDsH',  'dl',  'control of ESD-predation curve by saturation; Values between 0-1; small values broaden the control; a value of 0 removes the effect of satiation',  default=0.5_rk)
          call  self%get_parameter(self%multXSA,   'multXSA',  'dl',  'multiplication factor for computing cross-sectional area from organism ESD; default is 1',  default=1._rk)
          call  self%get_parameter(self%psOpt,   'psOpt',  'dl OR um',  'optimum prey:pred OR optimum prey ESD',  default=5._rk)
          call  self%get_parameter(self%s1,   's1',  'dl OR um',  'minimum prey:pred OR minimum prey ESD',  default=0.05_rk)
          call  self%get_parameter(self%s5,   's5',  'dl OR um',  'minimum prey:pred OR minimum prey ESD',  default=0.5_rk)
          call  self%get_parameter(self%swAlloGraz,   'swAlloGraz',  'dl',  'switch for allometric rationed grazing (0) or absolute allometry (1)',  default=0, minimum=0, maximum=1)
          call  self%get_parameter(self%swMot,   'swMot',  'dl',  'switch for motility; 0 if non-motile, 1 if motile',    default=1, minimum=0, maximum=1)
          call  self%get_parameter(self%swZoo,   'swZoo',  'switch between protist zooplankton (0) or metazoan (1)',  '',    default=1, minimum=0, maximum=1)
          call  self%get_parameter(self%ZooMot,   'ZooMot',  'm s-1',  'zooplankton maximum motility',  default=1e-05_rk)
      else
          call  self%get_parameter(self%CRi_cann,   'CRi_cann',  '([prey-C]/[pred-C]/d)/(mg prey biomass/m3)',  'self-capture (cannibalism) rate index value',  default=0.001_rk)
      end if 
      ! Register state variables
      call self%initialize_ersem_base(sedimentation=.false.)
      ! c0
      call  self%add_constituent('c',self%initZoo/((1+(self%NCopt*0.36*0.1))*(1+self%MCo/(1-self%MCo))),c0/((1+(self%NCopt*0.36*0.1))*(1+self%MCo/(1-self%MCo))),qn=self%NCopt/NMass,qp=self%PCopt/Pmass) ! in ERSEM these are the maximum values not the optimal values 
      ! DRAMA carbon constituents - ratios from microcystis setup
      initCC = self%initZoo/((1+(self%NCopt*0.36*0.1))*(1+self%MCo/(1-self%MCo)))
      ! testing background concentration of mect = 0.5*initCC
      c0 = 0.5*c0/((1+(self%NCopt*0.36*0.1))*(1+self%MCo/(1-self%MCo)))
      call self%add_constituent('metc',initCC*((self%MCm+self%MCo)/2)/(1-(self%MCm+self%MCo)/2),c0*((self%MCm+self%MCo)/2)/(1-(self%MCm+self%MCo)/2),qn=self%NCopt/NMass,qp=self%PCopt/Pmass)

      ! Determine number of prey types.
      call self%get_parameter(self%nprey,'nprey','','number of prey types',default=0)
      call self%get_parameter(self%Minprey,'Minprey','mg C/m^2',   'food threshold for overwintering state', default=0._rk)

      ! Get prey-specific parameters.
      ! allocate(self%suprey(self%nprey))
      ! allocate(self%pu_ea(self%nprey))
      allocate(self%AEm_p(self%nprey))
      allocate(self%AEo_p(self%nprey))
      allocate(self%PreduH_p(self%nprey))
      allocate(self%PreduK_p(self%nprey))

      allocate(self%NxH_p(self%nprey))
      allocate(self%alloCCm_p(self%nprey))
      allocate(self%ispom_p(self%nprey))
      allocate(self%labR_p(self%nprey))
      allocate(self%colmax_p(self%nprey))
      allocate(self%colK_p(self%nprey))
      allocate(self%colH_p(self%nprey))


      do iprey=1,self%nprey
         write (index,'(i0)') iprey
         call  self%get_parameter(self%AEm_p(iprey),   'AEm_p'//trim(index),  'dl',  'maximum prey-type'//trim(index)//' assimilation efficiency; 1-AE is thus the proportion ingested that is voided as particulates',  default=0.5_rk)
         call  self%get_parameter(self%AEo_p(iprey),   'AEo_p'//trim(index),  'dl',  'minimum prey-type'//trim(index)//' AE',  default=0.3_rk)
         call  self%get_parameter(self%PreduH_p(iprey),   'PreduH_p'//trim(index),  'dl',  'H for MC feedback on predaton'//trim(index),  default=8._rk)
         call  self%get_parameter(self%PreduK_p(iprey),   'PreduK_p'//trim(index),  'dl',  'K for MC feedback on predaton'//trim(index),  default=0.4_rk)
         call  self%get_parameter(self%alloCCm_p(iprey), 'alloCCm_p'//trim(index), 'gC gC-1', 'maximum C in allelopath relative to total cell-C for prey'//trim(index), default=0.01_rk)
         call  self%get_parameter(self%NxH_p(iprey),   'NxH_p'//trim(index),  'dl',  'shape factor for effect of Nx_p on prey '//trim(index)//' capture',  default=0.5_rk)
         ! Detritus as prey (2026-12-05): prey<i>ispom = .true. excludes the prey from the depth-integrated food used for
         ! the overwintering test (Minprey) and caps its operational AE at labR_p<i> (labile fraction).
         call  self%get_parameter(self%ispom_p(iprey), 'prey'//trim(index)//'ispom', '', 'prey '//trim(index)//' is particulate detritus', default=.false.)
         call  self%get_parameter(self%labR_p(iprey), 'labR_p'//trim(index), 'dl', 'labile fraction of detrital prey '//trim(index)//' (maximum operational AE)', default=1.0_rk, minimum=0.0_rk, maximum=1.0_rk)
         ! Density-linked capture refuge (e.g. colony formation of Microcystis at bloom densities), independent of toxin:
         ! colCap = colmax*C^colH/(C^colH+colK^colH), capture x (1-colCap). colmax = 0 (default) switches it off.
         call  self%get_parameter(self%colmax_p(iprey), 'colmax_p'//trim(index), 'dl', 'maximum density-linked capture refuge of prey '//trim(index)//' (0 = off)', default=0._rk)
         call  self%get_parameter(self%colK_p(iprey),   'colK_p'//trim(index),   'mg C m-3', 'prey '//trim(index)//' biomass at half the maximum refuge', default=100._rk)
         call  self%get_parameter(self%colH_p(iprey),   'colH_p'//trim(index),   'dl', 'shape of the density-linked refuge of prey '//trim(index), default=2._rk)
         end do
         
      if ( self%swCI .NE. 0) then
          allocate(self%OptCR_p(self%nprey))
          allocate(self%ESD_p(self%nprey))
          allocate(self%a_p(self%nprey))
          allocate(self%b_p(self%nprey))
          allocate(self%swMot_p(self%nprey))
          do iprey=1,self%nprey
             write (index,'(i0)') iprey
             call  self%get_parameter(self%ESD_p(iprey),   'ESD_p'//trim(index),  'um',  'ESD of prey type'//trim(index),  default=50._rk)
             call  self%get_parameter(self%a_p(iprey),   'a_p'//trim(index),  'dl',  'Parameter for derivation of C-cell content for prey '//trim(index)//' of a given volume',  default=0.216_rk)
             call  self%get_parameter(self%b_p(iprey),   'b_p'//trim(index),  'dl',  'parameter for derivation of C-cell content for prey '//trim(index)//' of a given volume',  default=0.939_rk)
             call  self%get_parameter(self%OptCR_p(iprey),   'OptCR_p'//trim(index),  'dl',  'proportion of prey'//trim(index)//' of optimal characteristics captured by starved Zoo',  default=0.2_rk)
             call  self%get_parameter(self%swMot_p(iprey),   'swMot_p'//trim(index),  'motility of prey type'//trim(index)//'(1 if motile; 0 if not motile)',  default=1, minimum=0, maximum=1)
          end do
      else
          allocate(self%CRi_p(self%nprey))
          do iprey=1,self%nprey
            write (index,'(i0)') iprey
            call  self%get_parameter(self%CRi_p(iprey),   'CRi_p'//trim(index),  '([prey-C]/[pred-C]/d)/(mg prey biomass/m3)',  'prey'//trim(index)//' capture rate index values; these assume set turbulence, motilities, organism sizes and selectivities under optimal conditions',  default=0.001_rk)  
          end do
      end if   
       
      ! end if
      ! do iprey=1,self%nprey
      !    write (index,'(i0)') iprey
      !    call self%get_parameter(preyispom,'prey'//trim(index)//'ispom','','prey type '//trim(index)//' is detritus',default=.false.)
      !    if (preyispom) then
      !       self%pu_ea(iprey) = pu_eaR ! fraction of prey that is excreted as detritus
      !    else
      !       self%pu_ea(iprey) = pu_ea
      !    end if
      ! end do

      ! Get prey-specific coupling links.
      allocate(self%id_prey(self%nprey))
      allocate(self%id_C_p(self%nprey))
      allocate(self%id_preyn(self%nprey))
      allocate(self%id_preyp(self%nprey))
      allocate(self%id_preyf(self%nprey))
      allocate(self%id_preys(self%nprey))
      allocate(self%id_preyl(self%nprey))
      allocate(self%id_preyalloc(self%nprey))
      allocate(self%id_IC_p(self%nprey))
      allocate(self%id_stoichCon_p(self%nprey))

     
      ! allocate(self%id_preyf_target(self%nprey))
      allocate(self%id_Nx_p(self%nprey))
      allocate(self%id_NxCap_p(self%nprey))
      allocate(self%id_colCap_p(self%nprey))
      allocate(self%id_predCon_p(self%nprey))
      allocate(self%id_digC_p(self%nprey))
      allocate(self%id_digN_p(self%nprey))
      allocate(self%id_digP_p(self%nprey))
      allocate(self%id_qnAE_p(self%nprey))
      allocate(self%id_opAE_p(self%nprey))
      allocate(self%id_AEqlCon_p(self%nprey))
      allocate(self%id_fpreyc(self%nprey))
      allocate(self%id_fpreyn(self%nprey))
      allocate(self%id_fpreyp(self%nprey))
      allocate(self%id_fpreys(self%nprey))

      allocate(self%id_TotpreyC_p(self%nprey))
      ! allocate(self%id_digFe_p(self%nprey))
      do iprey=1,self%nprey
         write (index,'(i0)') iprey
         call self%register_dependency(self%id_C_p(iprey),'prey'//trim(index)//'c','mmol C/m^3', 'prey '//trim(index)//' carbon')
         call self%register_dependency(self%id_preyn(iprey),'prey'//trim(index)//'n','mmol N/m^3', 'prey '//trim(index)//' nitrogen')
         call self%register_dependency(self%id_preyp(iprey),'prey'//trim(index)//'p','mmol P/m^3', 'prey '//trim(index)//' phosphorus')
         call self%register_dependency(self%id_preys(iprey),'prey'//trim(index)//'s','mmol Si/m^3','prey '//trim(index)//' silicate')
         call self%register_dependency(self%id_preyl(iprey),'prey'//trim(index)//'l','mg C/m^3',   'prey '//trim(index)//' calcite')
         call self%register_dependency(self%id_preyalloc(iprey),'prey'//trim(index)//'alloc','mg C/m^3',   'prey '//trim(index)//' allelopath carbon')
         
         call self%register_model_dependency(self%id_prey(iprey),'prey'//trim(index))
         ! standard_variables%total_carbon should include all carbon source, c, metc, psapp and alloc if they are defined
         call self%request_coupling_to_model(self%id_C_p(iprey),self%id_prey(iprey),standard_variables%total_carbon) 
         call self%request_coupling_to_model(self%id_preyn(iprey),self%id_prey(iprey),standard_variables%total_nitrogen)
         call self%request_coupling_to_model(self%id_preyp(iprey),self%id_prey(iprey),standard_variables%total_phosphorus)
         call self%request_coupling_to_model(self%id_preys(iprey),self%id_prey(iprey),standard_variables%total_silicate)
         call self%request_coupling_to_model(self%id_preyl(iprey),self%id_prey(iprey),total_calcite_in_biota)
         call self%request_coupling_to_model(self%id_preyalloc(iprey),self%id_prey(iprey),total_alloc_in_pp)
         ! if (use_iron) then
         !    call self%register_dependency(self%id_preyf(iprey),'prey'//trim(index)//'f','umol Fe/m^3','prey '//trim(index)//' iron')
         !    call self%register_state_dependency(self%id_preyf_target(iprey),'prey'//trim(index)//'f_sink','umol Fe/m^3','sink for Fe of prey '//trim(index),required=.false.)
         !    call self%request_coupling_to_model(self%id_preyf(iprey),self%id_prey(iprey),standard_variables%total_iron)
         !    call self%register_diagnostic_variable(self%id_digFe_p(iprey),   'digFe_p'//trim(index),  'gFe gC-1 d-1',  'Fe-digestate production of prey'//trim(index)//' type Fe ')
         ! end if
         call self%register_diagnostic_variable(self%id_Nx_p(iprey),'Nx_p'//trim(index),'dl','quotient describing noxicity of prey '//trim(index)//', would be related to NCu, PCu, toxin or similar') 
         call self%register_diagnostic_variable(self%id_NxCap_p(iprey),   'NxCap_p'//trim(index),  'dl',  'modulator of capture referenced to noxious characteristics of prey'//trim(index)//'; 1 is so noxious that capture does not occur')
         call self%register_diagnostic_variable(self%id_colCap_p(iprey),  'colCap_p'//trim(index), 'dl',  'density-linked (colony) capture refuge of prey'//trim(index)//'; 1 = no capture')
         call self%register_diagnostic_variable(self%id_predCon_p(iprey),   'predCon_p'//trim(index),  'dl',  'prey'//trim(index)//' satiation control linked to MC')
         call self%register_diagnostic_variable(self%id_digC_p(iprey),   'digC_p'//trim(index),  'gC gC-1 d-1',  'C-digestate production of prey'//trim(index)//' type C ')
         call self%register_diagnostic_variable(self%id_digN_p(iprey),   'digN_p'//trim(index),  'gN gC-1 d-1',  'N-digestate production of prey'//trim(index)//' type N ')
         call self%register_diagnostic_variable(self%id_digP_p(iprey),   'digP_p'//trim(index),  'gP gC-1 d-1',  'P-digestate production of prey'//trim(index)//' type P ')
         call self%register_diagnostic_variable(self%id_qnAE_p(iprey),   'qnAE_p'//trim(index),  'dl',  'operational AE for prey'//trim(index)//' type C ')
         call self%register_diagnostic_variable(self%id_opAE_p(iprey),   'opAE_p'//trim(index),  'dl',  'Operational AE for prey'//trim(index)//'  C')
         call self%register_diagnostic_variable(self%id_AEqlCon_p(iprey),   'AEqlCon_p'//trim(index),  'dl',  'combined impact of stoichiometry and food quality on the control of AE for prey'//trim(index))
         call self%register_diagnostic_variable(self%id_IC_p(iprey),   'IC_p'//trim(index),  'gC gC-1 d-1','C-specific ingestion of prey'//trim(index)//' type C')
         call self%register_diagnostic_variable(self%id_stoichCon_p(iprey),   'stoichCon_p'//trim(index),  'dl',  'stoichiometric control used to regulate AE for prey'//trim(index))


         call self%register_diagnostic_variable(self%id_fpreyc(iprey),'fprey'//trim(index)//'c','mg C/m^3/d',   'ingestion of prey '//trim(index)//' carbon')
         call self%register_diagnostic_variable(self%id_fpreyn(iprey),'fprey'//trim(index)//'n','mmol N/m^3/d', 'ingestion of prey '//trim(index)//' nitrogen')
         call self%register_diagnostic_variable(self%id_fpreyp(iprey),'fprey'//trim(index)//'p','mmol P/m^3/d', 'ingestion of prey '//trim(index)//' phosphorus')
         call self%register_diagnostic_variable(self%id_fpreys(iprey),'fprey'//trim(index)//'s','mmol Si/m^3/d','ingestion of prey '//trim(index)//' silicate')
         call self%register_diagnostic_variable(self%id_TotpreyC_p(iprey),   'TotpreyC'//trim(index),  'mg C/m^3/d',  'total carbon as seen by predator of prey '//trim(index))
      ! call self%register_diagnostic_variable(self%id_ccso(iprey),   'ccso'//trim(index),  'dl',  'value in minimum-optimum window after application of curve factors of prey '//trim(index))
      end do

      if ( self%swCI == 0) then   
           allocate(self%id_PCriI_p(self%nprey))
              do iprey=1,self%nprey
                  write (index,'(i0)') iprey
                  call self%register_diagnostic_variable(self%id_PCRiI_p(iprey),   'PCRiI_p'//trim(index),  '([prey-C]/[pred-C]/d)',  'CRi-calculated capture rates taking into account encounter, allometrics and optimal capture effeciency for prey'//trim(index)) 
              end do
      end if
      
      if (self%Minprey > 0) then
         print *, 'Overwintering threshold prey biomass is ', self%Minprey
         ! Create a submodel that will compute total prey for us, and create a variable that will contain its depth integral.
         ! This quantity will be depth integrated to determine whether we should be overwintering.
         allocate(totprey_summation)
         do iprey=1,self%nprey
            write (index,'(i0)') iprey
            ! prey carbon totals are in mmol C m-3; weight by CMass so the sum
            ! (and its depth integral intprey) is in mg C, the units of Minprey
            if (.not. self%ispom_p(iprey)) call totprey_summation%add_component('prey' // trim(index) // 'c', weight=CMass)
         end do
         call self%add_child(totprey_summation, 'totprey_summation')

         allocate(total_prey_integrator)
         ! total_prey_calculator%units = 'mg C/m^3'
         ! total_prey_calculator%result_output = output_none
         call self%add_child(total_prey_integrator,'total_prey_integrator')
         ! Create a link to the total prey, and request its depth-integrated value. 
         ! Changed from ERSEM metazoa to follow the best practices from NECCTON report deliverable 3.1 Doi 10.5281/zenodo.10600260
         call total_prey_integrator%request_coupling('source','totprey_summation/result')
         call self%register_dependency(self%id_intprey, 'intprey', 'mg C m-2', 'depth-integrated prey')
         call self%request_coupling(self%id_intprey, 'total_prey_integrator/result')
         ! call self%register_dependency(self%id_totprey,'totprey','mg C/m^3','total carbon in prey')
         ! call self%request_coupling(self%id_inttotprey,'total_prey_integrator/result')
      end if

      ! Register links to external nutrient pools.
      call self%register_state_dependency(self%id_N1p,'N1p','mmol P/m^3','phosphate')
      call self%register_state_dependency(self%id_N4n,'N4n','mmol N/m^3','ammonium')

      ! Register links to external labile dissolved organic matter pools.
      call self%register_state_dependency(self%id_R1c,'R1c','mg C/m^3',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_R1p,'R1p','mmol P/m^3','dissolved organic phosphorus')
      call self%register_state_dependency(self%id_R1n,'R1n','mmol N/m^3','dissolved organic nitrogen')

      ! Register links to external semi-labile dissolved organic matter pools.
      call self%register_state_dependency(self%id_R2c,'R2c','mg C/m^3','semi-labile dissolved organic carbon')

      ! Register links to external particulate organic matter pools.
      call self%register_state_dependency(self%id_RPc,'RPc','mg C/m^3',   'particulate organic carbon')
      call self%register_state_dependency(self%id_RPp,'RPp','mmol P/m^3', 'particulate organic phosphorus')
      call self%register_state_dependency(self%id_RPn,'RPn','mmol N/m^3', 'particulate organic nitrogen')
      call self%register_state_dependency(self%id_RPs,'RPs','mmol Si/m^3','particulate organic silicate')

      ! Allow coupling of all required particulate organic matter variables to a single source model.
      call self%request_coupling_to_model(self%id_RPc,'RP','c')
      call self%request_coupling_to_model(self%id_RPn,'RP','n')
      call self%request_coupling_to_model(self%id_RPp,'RP','p')
      call self%request_coupling_to_model(self%id_RPs,'RP','s')

      ! Register links to external total dissolved inorganic carbon, dissolved oxygen pools
      call self%register_state_dependency(self%id_O2o,'O2o','mmol O_2/m^3','oxygen source')
      call self%register_state_dependency(self%id_O3c,'O3c','mmol C/m^3','carbon dioxide sink')
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)
      ! DRAMA pH dependencies 
      call self%register_dependency(self%id_phx,standard_variables%ph_reported_on_total_scale)
      ! DRAMA salinity dependency
      call self%register_dependency(self%id_X1X,standard_variables%practical_salinity)

      call self%register_state_dependency(self%id_L2c,'L2c','mg C/m^3','calcite',required=.false.)

      ! Register environmental dependencies (temperature, shortwave radiation)
      call self%register_dependency(self%id_ETW,standard_variables%temperature)
      call self%register_dependency(self%id_eO2mO2,standard_variables%fractional_saturation_of_oxygen)

      ! Turbulence dependency I AM SURE THIS WILL NEED MORE THOUGHT
      if ((self%swCI .ne. 0) .and. (self%assign_turb .eqv. .false.)) call self%register_dependency(self%id_eps, epsilon)
      

      ! Register diagnostics
      call self%register_diagnostic_variable(self%id_fZIO3c,'fZIO3c','mg C/m^3/d','respiration')
      call self%register_diagnostic_variable(self%id_fZINIn,'fZINIn','mmol N/m^3/d','release of DIN')
      call self%register_diagnostic_variable(self%id_fZINIp,'fZINIp','mmol P/m^3/d','release of DIP')
      ! call self%register_diagnostic_variable(self%id_calc,'calcification','mg C/m^3/d','contribution to total calcification')
      call self%register_diagnostic_variable(self%id_fZIRPc,'fZIRPc','mg C/m^3/d','loss to POC')
      call self%register_diagnostic_variable(self%id_fZIRPn,'fZIRPn','mmol N/m^3/d','loss to PON')
      call self%register_diagnostic_variable(self%id_fZIRPp,'fZIRPp','mmol P/m^3/d','loss to POP')
      call self%register_diagnostic_variable(self%id_fZIRDc,'fZIRDc','mg C/m^3/d','loss to DOC')
      call self%register_diagnostic_variable(self%id_fZIRDn,'fZIRDn','mmol N/m^3/d','loss to DON')
      call self%register_diagnostic_variable(self%id_fZIRDp,'fZIRDp','mmol P/m^3/d','loss to DOP')
      ! Contribute to aggregate fluxes.
      !=========================================================
      !DRAMA diagnostics

      call self%register_diagnostic_variable(self%id_AE_C,   'AE_C',  'dl',  'emergent AE for C')
      ! call self%register_diagnostic_variable(self%id_AE_Fe,   'AE_Fe',  'dl',  'emergent AE for P')
      ! call self%register_diagnostic_variable(self%id_AE_N,   'AE_N',  'dl',  'emergent AE for N')
      ! call self%register_diagnostic_variable(self%id_AE_P,   'AE_P',  'dl',  'emergent AE for P')
      call self%register_diagnostic_variable(self%id_AEqnCon,   'AEqnCon',  'dl',  'satiation-linked control of AE')
      call self%register_diagnostic_variable(self%id_assC,   'assC',  'gC gC-1 d-1',  'assimilated-C')
      ! call self%register_diagnostic_variable(self%id_assFe,   'assFe',  'gFe gC-1 d-1',  'assimilated-Fe')
      call self%register_diagnostic_variable(self%id_assN,   'assN',  'gN gC-1 d-1',  'assimilated-N')
      call self%register_diagnostic_variable(self%id_assP,   'assP',  'gP gC-1 d-1',  'assimilated-P')
      ! call self%register_diagnostic_variable(self%id_ATK,   'ATK',  'dl',  'Correction, normalistion, factor to ensure that RK return 1 when T is Topt')
      call self%register_diagnostic_variable(self%id_balCat,   'balCat',  'gC gC-1 d-1',  'the balance of BR that is not supported by DOC released during digestion/assimilation, and thus comes from mC')
      call self%register_diagnostic_variable(self%id_BR,   'BR',  'gC gC-1 d-1',  'basal respiration rate')
      call self%register_diagnostic_variable(self%id_C_syn,   'C_syn',  'mgC m-3 d-1','net growth of population C-biomass using Cfrom the MC pool')
      ! call self%register_diagnostic_variable(self%id_CannCC,   'CannCC',  'mgC m-3 d-1',  'cannibalism loss')
      call self%register_diagnostic_variable(self%id_CannCon,   'CannCon',  'dl',  'cannibalism satiation control linked to MC')
      call self%register_diagnostic_variable(self%id_CannCvd,   'CannCvd',  'gC gC-1 d-1',  'loss to POM from cannibalism')
      ! call self%register_diagnostic_variable(self%id_CannMC,   'CannMC',  'mgC m-3 d-1',  'cannibalism loss')
      call self%register_diagnostic_variable(self%id_Cass,   'Cass',  'mgC m-3 d-1', 'ingestion of prey')
      call self%register_diagnostic_variable(self%id_CatCO2,   'CatCO2',  'mgC m-3 d-1','catabolic respration from metabolic pool; this is associated with nutrient regeneration')
      call self%register_diagnostic_variable(self%id_CatRCC,   'CatRCC',  'gC m-3 d-1',  'C sourced directly from digestate that supports BR; this is not associated with nutrient regeneration')
      ! call self%register_diagnostic_variable(self%id_Ccell,   'Ccell',  'pgC/cell',  'average cell size')
      ! call self%register_diagnostic_variable(self%id_Ccell_p,   'Ccell_p',  'pgC cell-1',  'C content of prey type')
      ! call self%register_diagnostic_variable(self%id_Ccell_zoo,   'Ccell_zoo',  'pgC cell-1',  'C content of protist cell')
      ! call self%register_diagnostic_variable(self%id_CcellaT,   'CcellaT',  'pgC cell-1',  'mid point cell size')
      ! call self%register_diagnostic_variable(self%id_CcelloT,   'CcelloT',  'pgC cell-1',  'minimum Ccell at T')
      ! call self%register_diagnostic_variable(self%id_CcelloTs,   'CcelloTs',  'pgC cell-1',  'minimum cell size as affected by P-stress; cells become larger when stressed of P. NOTE: this must not be allowed to exceed CcellmRT !')
      ! call self%register_diagnostic_variable(self%id_CCex,   'CCex',  'mgC m-3 d-1',  'washout of CC')
      ! call self%register_diagnostic_variable(self%id_ccsm,   'ccsm',  'dl',  'value in optimum-maximum window after application of curve factors')
      ! call self%register_diagnostic_variable(self%id_ccso,   'ccso',  'dl',  'value in minimum-optimum window after application of curve factors')
      call self%register_diagnostic_variable(self%id_CCu,   'CCu',  'dl',  'C-status related to the size of the MC pool (1 is a high status, 0 is poor status; Cf NCu, PCu SiCu)')
      ! call self%register_diagnostic_variable(self%id_CCuDth,   'CCuDth',  'd-1',  'CCu-linked death term')
      ! call self%register_diagnostic_variable(self%id_cell_gro,   'cell_gro',  'cell m-3 d-1',  'cell death (note that this is related to cell size)')
      ! call self%register_diagnostic_variable(self%id_cellex,   'cellex',  'cell m-3 d-1',  'washout of cells')
      ! call self%register_diagnostic_variable(self%id_cellU,   'cellU',  'cell cell-1 d-1',  'cell-specific growth rate')
      ! call self%register_diagnostic_variable(self%id_cellUm,   'cellUm',  'cell cell-1 d-1',  'cell-specific maximum growth (division) rate')
      ! call self%register_diagnostic_variable(self%id_cpHmax,   'cpHmax',  'dl',  'curve shape for maximum pH-growth relationship')
      ! call self%register_diagnostic_variable(self%id_cpHmin,   'cpHmin',  'dl',  'curve shape for minimum pH-growth relationship')
      call self%register_diagnostic_variable(self%id_Crecy,   'Crecy',  'mg C m-3 d-1',  'C recycling from Cc back to Mc when MCcon is low')
      ! call self%register_diagnostic_variable(self%id_cSmax,   'cSmax',  'dl',  'curve shape for maximum S-growth relationship')
      ! call self%register_diagnostic_variable(self%id_cSmin,   'cSmin',  'dl',  'curve shape for minimum S-growth relationship')
      call self%register_diagnostic_variable(self%id_Cvd,   'Cvd',  'gC gC-1 d-1',  'C-digestate remaining after support of BR; this goes to lipid storage and/or DOC')
      call self%register_diagnostic_variable(self%id_Cxs,   'Cxs',  'gC gC-1 d-1',  'C in digestate not destined for assimilation into biomass')
      call self%register_diagnostic_variable(self%id_Czoo,   'Czoo',  'pgC organism-1',  'C-biomass size of zooplankton')
      call self%register_diagnostic_variable(self%id_digC,   'digC',  'gC gC-1 d-1',  'inflow of digestate C')
      call self%register_diagnostic_variable(self%id_digCannC,   'digCannC',  'gC gC-1 d-1',  'C flow in digestate from cannibalism')
      ! call self%register_diagnostic_variable(self%id_digFe,   'digFe',  'gFe gC-1 d-1',  'inflow of digestate Fe')
      call self%register_diagnostic_variable(self%id_digN,   'digN',  'gN gC-1 d-1',  'inflow of digestate N')
      call self%register_diagnostic_variable(self%id_digP,   'digP',  'gP gC-1 d-1',  'inflow of digestate P')
      ! call self%register_diagnostic_variable(self%id_digFe_p,   'digFe_p',  'gFe gC-1 d-1',  'Fe-digestate production of prey type Fe ')
      call self%register_diagnostic_variable(self%id_DOCvoid,   'DOCvoid',  'mgC m-3 d-1',  'voiding of C as DOC if NC falls below NCo')
      call self%register_diagnostic_variable(self%id_Dth,   'Dth',  'd-1',  'death rate')
      ! call self%register_diagnostic_variable(self%id_DthCC,   'DthCC',  'gC m-3 d-1',  'loss of C from CC through death')
      ! call self%register_diagnostic_variable(self%id_DthCell,   'DthCell',  'cell m-3 d-1',  'death of cells')
      ! call self%register_diagnostic_variable(self%id_DthMC,   'DthMC',  'gC m-3 d-1',  'loss of C from mC through death')
      ! call self%register_diagnostic_variable(self%id_Enc_self,   'Enc_self',  'predator predator-1 d-1',  'cell-specific self encounter rate')
      ! call self%register_diagnostic_variable(self%id_ESD_Z,   'ESD_Z',  'um',  'operational ESD of zooplankton')
      ! call self%register_diagnostic_variable(self%id_Fe_reg,   'Fe_reg',  'gFe m-3 d-1',  'regeneration of Fe from SDA and also catabolic biomass respiration')
      ! call self%register_diagnostic_variable(self%id_FeC_p,   'FeC_p',  'gFe gC-1',  'prey type Fe:C')
      ! call self%register_diagnostic_variable(self%id_FeCdig,   'FeCdig',  'gFe gC-1',  'Fe:C in digestate')
      ! call self%register_diagnostic_variable(self%id_Fevd,   'Fevd',  'gFe gC-1 d-1',  'voided Fe')
      call self%register_diagnostic_variable(self%id_GCu,   'GCu',  'gC gC-1 d-1',  'net C specific growth of protist C biomass')
      call self%register_diagnostic_variable(self%id_GGE_C,   'GGE_C',  'dl',  'emergent GGE for C')
      ! call self%register_diagnostic_variable(self%id_GGE_Fe,   'GGE_Fe',  'dl',  'emergent GGE for Fe')
      ! call self%register_diagnostic_variable(self%id_GGE_N,   'GGE_N',  'dl',  'emergent GGE for N')
      ! call self%register_diagnostic_variable(self%id_GGE_P,   'GGE_P',  'dl',  'emergent GGE for P')
      call self%register_diagnostic_variable(self%id_Hlth,   'Hlth',  'dl',  'health for scope for growth for pHreg and Sreg')
      call self%register_diagnostic_variable(self%id_IC_cann,   'IC_cann',  'gC gC-1 d-1', 'C-specific ingestion of self')
      call self%register_diagnostic_variable(self%id_incC,   'incC',  'gC gC-1 d-1',  'C incorporated into biomass')
      ! call self%register_diagnostic_variable(self%id_incFe,   'incFe',  'gFe gC-1 d-1',  'incorporated Fe after losses with SDA')
      call self%register_diagnostic_variable(self%id_incN,   'incN',  'gN gC-1 d-1',  'incorporated N after losses with SDA')
      call self%register_diagnostic_variable(self%id_incP,   'incP',  'gP gC-1 d-1',  'incorporated P after losses with SDA')
      call self%register_diagnostic_variable(self%id_ingC_zoo,   'ingC_zoo',  'gC gC-1 d-1',  'total ingestion rate of prey-C')
      ! call self%register_diagnostic_variable(self%id_ingFe_zoo,   'ingFe_zoo',  'gFe gC-1 d-1 total C-specific ingestion of prey-Fe',  '')
      call self%register_diagnostic_variable(self%id_ingN_zoo,   'ingN_zoo',  'gN gC-1 d-1','total C-specific ingestion of prey-N')
      call self%register_diagnostic_variable(self%id_ingP_zoo,   'ingP_zoo',  'gP gC-1 d-1', 'total C-specific ingestion of prey-P')
      call self%register_diagnostic_variable(self%id_ingSi_zoo,   'ingSi_zoo',  'gSi gC-1 d-1','total C-specific ingestion of prey-Si')
      ! call self%register_diagnostic_variable(self%id_IP_p,   'IP_p',  'gP gC-1 d-1 C-specific ingestion of prey type P',  '')
      ! call self%register_diagnostic_variable(self%id_ISi_p,   'ISi_p',  'gSi gC-1 d-1 C-specific ingestion of prey type Si',  '')
      ! call self%register_diagnostic_variable(self%id_KQPT,   'KQPT',  'dl',  'temperature corrected KQP')
      ! call self%register_diagnostic_variable(self%id_lkCon,   'lkCon',  'dl',  'DOC leak control; takes effect if MC is above the optimal value (MCopt)')
      ! call self%register_diagnostic_variable(self%id_MCC,   'MCC',  'gC gC-1',  'metabolite C within zooplankton')
      call self%register_diagnostic_variable(self%id_MCcon,   'MCcon',  'dl',  'availability of metabolites for support of leakage and synthesis')
      ! call self%register_diagnostic_variable(self%id_MCex,   'MCex',  'mgC m-3 d-1',  'washout (dilution) of metC')
      call self%register_diagnostic_variable(self%id_minRat,   'minRat',  'dl',  'minimum stoichiometric rato controlling incorporation')
      call self%register_diagnostic_variable(self%id_N_reg,   'N_reg',  'gN m-3 d-1',  'regeneration of N from SDA and also catabolic biomass respiration')
      ! call self%register_diagnostic_variable(self%id_NC_p,   'NC_p',  'gN gC-1',  'N:C of prey type')
      ! call self%register_diagnostic_variable(self%id_NCdig,   'NCdig',  'gN gC-1',  'N:C in digestate')
      ! call self%register_diagnostic_variable(self%id_nos_p,   'nos_p',  'nos m-3',  'cell abundance of prey type')
      ! call self%register_diagnostic_variable(self%id_nos_Zoo,   'nos_Zoo',  'nos m-3',  'abundance of zooplankton')
      call self%register_diagnostic_variable(self%id_Nvd,   'Nvd',  'gN gC-1 d-1',  'voided N')
      ! call self%register_diagnostic_variable(self%id_opAE_p,   'opAE_p',  'dl',  'Operational AE for C')
      call self%register_diagnostic_variable(self%id_P_reg,   'P_reg',  'mgP m-3 d-1',  'regeneration of P from SDA and also catabolic biomass respiration')
      ! call self%register_diagnostic_variable(self%id_PC_p,   'PC_p',  'gP gC-1',  'P:C of prey type')
      ! call self%register_diagnostic_variable(self%id_PCC_cann,   'PCC_cann',  'gC gC-1 d-1 Potential C-specific encounters with self (cannibalism)',  '')
      ! call self%register_diagnostic_variable(self%id_PCC_p,   'PCC_p',  'gC gC-1 d-1 Potential C-specific encounters of prey',  '')
      ! call self%register_diagnostic_variable(self%id_PCdig,   'PCdig',  'gP gC-1',  'P:C in digestate')
      call self%register_diagnostic_variable(self%id_PCoptT,   'PCoptT',  'gP gC-1',  'optimal PC at T')
      ! call self%register_diagnostic_variable(self%id_PCR_p,   'PCR_p',  'prey Prot-1 d-1 potential capture of prey taking into account all factors',  '')
      ! call self%register_diagnostic_variable(self%id_PCRiI_cann,   'PCRiI_cann',  '([prey-C]/[pred-C]/d)',  'CRi-calculated capture rates of self (cannibalism)')
      ! call self%register_diagnostic_variable(self%id_PCRiI_p,   'PCRiI_p',  '([prey-C]/[pred-C]/d)',  'CRi-calculated capture rates taking into account encounter, allometrics and optimal capture effeciency')
      ! call self%register_diagnostic_variable(self%id_pHDth,   'pHDth',  'd-1',  'growth status and pH-linked death term')
      ! call self%register_diagnostic_variable(self%id_pHmaxop,   'pHmaxop',  'pH',  'maximum operational pH corrected by nutrient status')
      ! call self%register_diagnostic_variable(self%id_pHminop,   'pHminop',  'pH',  'minimum operational pH corrected by nutrient status')
      call self%register_diagnostic_variable(self%id_pHreg,   'pHreg',  'dl',  'quotient for the impact of pH upon growth')
      ! call self%register_diagnostic_variable(self%id_PR_p,   'PR_p',  'dl',  'prey handling index for prey related to allometry of prey')
      ! call self%register_diagnostic_variable(self%id_PR_pALT,   'PR_pALT',  'dl',  'capture potential quotient')
      ! call self%register_diagnostic_variable(self%id_PR_self,   'PR_self',  'dl',  'prey handling index for self (cannibalism)')
      call self%register_diagnostic_variable(self%id_Pvd,   'Pvd',  'gP gC-1 d-1',  'voided P')
      ! call self%register_diagnostic_variable(self%id_r_p,   'r_p',  'um',  'ESD of prey type')
      ! call self%register_diagnostic_variable(self%id_r_Z,   'r_Z',  'um',  'operational ESD-radius of zooplankton')
      ! call self%register_diagnostic_variable(self%id_RatFeC,   'RatFeC',  'dl',  'ratio digestate Fe:C to predator Fe:C')
      call self%register_diagnostic_variable(self%id_RatNC,   'RatNC',  'dl',  'ratio digestate N:C to predator N:C')
      call self%register_diagnostic_variable(self%id_RatPC,   'RatPC',  'dl',  'ratio digestate P:C to predator P:C')
      ! call self%register_diagnostic_variable(self%id_rcs,   'rcs',  'dl',  'relative cell size (to maximum)')
      call self%register_diagnostic_variable(self%id_regC,   'regC',  'gC gC-1 d-1',  'C lost to regeneration with SDA')
      ! call self%register_diagnostic_variable(self%id_regFe,   'regFe',  'gFe gC-1 d-1',  'Fe lost to regeneration with SDA')
      call self%register_diagnostic_variable(self%id_regN,   'regN',  'gN gC-1 d-1',  'N lost to regeneration with SDA')
      call self%register_diagnostic_variable(self%id_regP,   'regP',  'gP gC-1 d-1',  'P lost to regeneration with SDA')
      call self%register_diagnostic_variable(self%id_RelMC,   'RelMC',  'dl',  'relative size of metabolite pool between a stated maximum and minimum size')
      ! call self%register_diagnostic_variable(self%id_rpHmax,   'rpHmax',  'dl',  'relative pH-growth at high pH')
      ! call self%register_diagnostic_variable(self%id_rpHmin,   'rpHmin',  'dl',  'relative pH-growth at low pH')
      ! call self%register_diagnostic_variable(self%id_rSmax,   'rSmax',  'dl',  'relative S-growth curve at higher S')
      ! call self%register_diagnostic_variable(self%id_rSmin,   'rSmin',  'dl',  'relative S-growth curve at lower S')

      call self%register_diagnostic_variable(self%id_Sat,   'Sat',  'dl',  'index of satiation, used to control motility')
      ! call self%register_diagnostic_variable(self%id_sd2,   'sd2',  'um',  'peak1 prey size for capture')
      ! call self%register_diagnostic_variable(self%id_sd3,   'sd3',  'um',  'peak2 prey size for capture')
      ! call self%register_diagnostic_variable(self%id_sd4,   'sd4',  'um',  'peak3 prey size for capture')
      ! call self%register_diagnostic_variable(self%id_SDth,   'SDth',  'd-1',  'growth status and S-linked death term')
      ! call self%register_diagnostic_variable(self%id_Smaxop,   'Smaxop',  '%o',  'maximum operation S affected by cell health')
      ! call self%register_diagnostic_variable(self%id_Sminop,   'Sminop',  '%o',  'minimum operation S affected by cell health')
      call self%register_diagnostic_variable(self%id_Sreg,   'Sreg',  'dl',  'quotient for the impact of S upon growth')
      ! call self%register_diagnostic_variable(self%id_TCmot,   'TCmot',  'dl',  'T correction for viscocity-limited motility; multiplier for swimming velocity')
      ! call self%register_diagnostic_variable(self%id_TCup,   'TCup',  'dl',  'T correction for viscocity-limited uptake; multiplier for affinity half saturation')
      ! call self%register_diagnostic_variable(self%id_TDth,   'TDth',  'd-1',  'high T -linked death term')
      call self%register_diagnostic_variable(self%id_Treg,   'Treg',  'dl',  'quotient for the impact of T upon growth; gives a scalar for maximum growth rate relative to the maximum achived at Topt')
      call self%register_diagnostic_variable(self%id_UmOp,   'UmOp',  'gC gC-1 d-1',  'Umax at T; this is the maximum possible growth rate which may only be achieved growing mixotrophically')
      call self%register_diagnostic_variable(self%id_UmT,   'UmT',  'd-1',  'Um at the current T')
      ! call self%register_diagnostic_variable(self%id_v_p,   'v_p',  'm s-1',  'motility speed of prey type')
      if (self%swCI .NE. 0) call self%register_diagnostic_variable(self%id_v_Zoo,   'v_Zoo',  'm s-1',  'motility speed of protist, adjusted for its relative level of satiation; a cell with a low growth rate has a higher motolity rate (as controlled via relV) Diatoms canot swim. The 1e-12 prevents this value becoming zero. NOTE: swMot is used as a multiplier upon the allometric equation.')
      call self%register_diagnostic_variable(self%id_ZooCtot,   'ZooCtot',  'mgC m-3',  '(total) zooplankton  C-biomass')
      ! call self%register_diagnostic_variable(self%id_ZooFe,   'ZooFe',  'mgFe m-3',  'zooplankton Fe-biomass')
      ! call self%register_diagnostic_variable(self%id_ZooN,   'ZooN',  'mgN m-3',  'zooplanktonN-biomass')
      ! call self%register_diagnostic_variable(self%id_ZooP,   'ZooP',  'mgP m-3',  'zooplankton P-biomass')
      call self%register_diagnostic_variable(self%id_ws,'ws', 'm/day', 'migration velocity of zooplankton protist and metazoan', source=source_get_vertical_movement)
      if ( self%swCI .NE. 0) then
         call self%register_diagnostic_variable(self%id_rXSA,   'rXSA',  'um',  'radius of cross-sectional-area associatedw ith encountering prey')
         call self%register_diagnostic_variable(self%id_csm,   'csm',  'um',  'maximum prey size for capture')
         call self%register_diagnostic_variable(self%id_csmOp,   'csmOp',  'um',  'operational maximum ESD for capture')
         call self%register_diagnostic_variable(self%id_cso,   'cso',  'um',  'minimum prey size for capture')
         call self%register_diagnostic_variable(self%id_csoOp,   'csoOp',  'um',  'operational minimum ESD for capture')
         call self%register_diagnostic_variable(self%id_csopt,   'csopt',  'um',  'optimal prey size')
         call self%register_diagnostic_variable(self%id_rcsm,   'rcsm',  'dl',  'relative ESD of prey in the optimum-maximum window')
         call self%register_diagnostic_variable(self%id_rcso,   'rcso',  'dl',  'relative ESD of prey in the minimum-optimum window ')
         allocate(self%id_CI_pOP(self%nprey))
         allocate(self%id_PR_pALT(self%nprey))
         allocate(self%id_Enc_p(self%nprey))
         do iprey=1,self%nprey 
              write (index,'(i0)') iprey
              call self%register_diagnostic_variable(self%id_CI_pOP(iprey),   'CI_pOP'//trim(index),  'dl',  'prey'//trim(index)//' capture index accounting for allometrics and likelihood of physical restraint; this can exploit 1 of 3 alternative descriptions, conytroled by swCI')
             call self%register_diagnostic_variable(self%id_PR_pALT(iprey),   'PR_pALT'//trim(index),  'dl',  'capture potential quotientof prey '//trim(index))
             call self%register_diagnostic_variable(self%id_Enc_p(iprey),   'Enc_p'//trim(index),  'prey predator-1 d-1',  'cell-specific encounter rate between protist and prey'//trim(index))
        end do
      end if
      ! For divisions we might need yday
      ! call self%register_global_dependency(self%id_yday,standard_variables%number_of_days_since_start_of_the_year)
      ! call self%register_diagnostic_variable(self%id_eps 'xeps', 'm2/s-2', 'Turbulent kinetic energy rate', standard_variable=specific_turbulent_kinetic_energy_dissipation)      
   end subroutine

   subroutine do(self,_ARGUMENTS_DO_)

      class (type_ersem_drama_metazoa),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      ! DEBUG for print/write arguments
      logical,parameter :: debug = .false.
      real(rk) :: PI=acos(-1.0_rk)
      ! !LOCAL VARIABLES:
      real(rk) :: ETW      ! Water temperaure 
      real(rk) :: c, metc, metcP    ! Concentrations including background (used in source terms)
      real(rk) :: cP  ! Concentrations excluding background (used in sink terms)
      real(rk) :: N3nP,N4nP ! Ambient nutrient concentrations
      real(rk) :: Sal, pHx           ! DRAMA salinity and pH
      


      integer  :: iprey,istate
      real(rk) :: eO2mO2
      real(rk),dimension(self%nprey) :: C_p,preypP,preynP
      real(rk),dimension(self%nprey) :: preylP,preysP, preyFeP, preyallocP
      real(rk),dimension(self%nprey) :: sprey
      real(rk) :: preyP
      real(rk) :: et,CORROX,eO2
     ! DRAMA local variables
    ! Salinity regulation
      real(rk) :: rSmin,cSmin, Sreg, Smaxop, Sminop
      real(rk) :: rSmax,cSmax
    ! pH regulation
      real(rk) :: rpHmin,cpHmin, pHreg, pHmaxop, pHminop
      real(rk) :: rpHmax,cpHmax
  
    ! Temperature regulation
      real (rk) :: TCup, TK,  TKopt, Treg, ATK, TCmot, TCenz                 !temperature related
      real (rk) :: Q10enz,Q10mot,Q10up
!      Cibernetics and growth
      real(rk) :: Hlth
      real(rk) :: intprey
      real(rk) :: ZooCtot, ZooCPtot, MCC, RelMC, MCcon 

      real (rk) :: UmT, UmOp, GCu
      real (rk) :: KQPT, PCoptT
      real (rk) :: BR, CCu, CannCon, AEqnCon, Sat
      real(rk), dimension(self%nprey) :: predCon_p 
! Predation and rate encounters etc
      real (rk) :: rXSA, v_zoo,Enc_self
      real (rk),dimension(self%nprey) :: PCRiI_p
! Cell numbers and sizes
      real (rk) :: ESD_Z, nos_Zoo, Czoo
! Alleopathy and toxicity
      real (rk), dimension(self%nprey) :: Nx_p, NxCap_p , nos_p, colCap_p
! Ingestion 
      real (rk) :: ingC_zoo, ingN_zoo, ingP_zoo, ingFe_zoo, ingSi_zoo
      real(rk),dimension(self%nprey) :: stoichCon_p, AEqlCon_p,qnAE_p, IC_p
! digestion and assimilation
      real(rk),dimension(self%nprey) :: opAE_p 
      real(rk),dimension(self%nprey) :: Enc_p, Ccell_p, CI_pOP, ESD_p, PR_pALT, PCC_p, PCR_p, v_p
      real(rk),dimension(self%nprey) :: digC_p, digN_p, digP_p, digFe_pi, ingN_zoo_a, ingP_zoo_a,ingSi_zoo_a
      real (rk) :: csm, cso, csopt, csmOp, csoOp, ccsm, ccso
      real (rk) :: rcs, rcsm, rcso
      real (rk) :: digC, digN, digP, digCannC
      real (rk) :: assC,assN,assP,assFe
      real (rk) :: incC,incN,incP,incFe
      ! real (rk) :: digFe
      real (rk) :: RatNC, RatPC!, RatFeC
      real(rk) :: minRat, Cxs, Cvd, Crecy, regC, regN, regP!, regFe
      real (rk) :: N_reg, P_reg, Fe_reg
      real(rk) :: Pvd, NCdig, PCdig
      real(rk) :: Nvd, Fevd
      real(rk) :: balCat, C_syn, CannCC, CannCvd, CannMC, IC_cann
      real(rk) :: PCC_Cann,PCRiI_Cann
      real(rk) :: CatCO2, CatRCC
      real(rk) :: Cass,  DOCvoid
      ! Death
      real (rk) :: Dth, SDth, TDth, pHDth, CCuDth, DthCC, DthMC, DthCell
      ! Turbulence related 
      real (rk) :: epsilon, w2,w,  Rct=1._rk ! Rct is Richardson constant in Visser and Stips 2002
      real(rk),parameter :: onedayX = 1.0_rk

    !   real(rk) :: rum,put_u,rug
    !   real(rk) :: sd,rd
    !   real(rk) :: ineff
    !   real(rk) :: rrs,rra
      real(rk) :: fZIO3c,fZIRDc, fZIRDp,fZIRDn,fZIRPc,fZIRPp,fZIRPn
    !   real(rk) :: ret,fZIRDc,fZIRPc
    !   real(rk) :: fZIRIp,fZIRDp,fZIRPp
    !   real(rk) :: fZIRIn,fZIRDn,fZIRPn
    !   real(rk) :: SZIc,SZIn,SZIp
    !   real(rk) :: excess_c, excess_n, excess_p
    !   real(rk) :: intprey
      real(rk) :: voidC_Prot, voidN_Prot, voidP_Prot
      real(rk) :: AnaCO2
      real(rk) :: AE_C, GGE_C

      ! Initialize intprey to 0 to handle self%minprey == 0 correctly
      intprey = 0.0_rk

      ! Enter spatial loops (if any)
      _LOOP_BEGIN_

         ! Get depth-integrated prey in mg C/m^2 (pre-multiplied with CMass, so it comes in mg C rather than mmol C)
         if (self%Minprey > 0) then
            _GET_HORIZONTAL_(self%id_intprey,intprey)
         end if
            ! Get environment (temperature, oxygen saturation)
         _GET_(self%id_ETW,ETW)
                    ! convert to Kelvin
         TK = ETW + 273.15_rk
         TKopt = self%Topt + 273.15_rk
         ! _GET_(self%id_eO2mO2,eO2mO2)
         ! eO2mO2 = min(1.0_rk,eO2mO2)
         ! Retrieve environmental dependencies (water temperature, photosynthetically active radation)
         _GET_(self%id_ETW,ETW)                 !Water Temperarure
         _GET_(self%id_X1X,Sal)                 !Salinity
         _GET_(self%id_phx,pHx)                 !pH
         ! Get own concentrations: c includes background concentration and is used in source terms,
         ! cP excludes background concentration and is used in sink terms.
         _GET_WITH_BACKGROUND_(self%id_c,c)
         _GET_(self%id_c,cP)
         _GET_WITH_BACKGROUND_(self%id_metc,metc)
         _GET_(self%id_metc,metcP)
         !(total) protist C-biomass  (mgC m-3)
         ZooCtot = c + metc ! Using background values to avoid division by 0 (but does this accumulate?)
         ZooCPtot = cP + metcP ! without background values

         !metabolite C within Protists  (gC gC-1)
         MCC=0._rk
         IF(metc>0._rk) MCC = metc/ZooCtot  ! Need to make sure protect from zero
           !write(*,*) 'MC', MC
           
        ! Normalize the metabolite C fraction between MCo and MCopt. RelMC
        ! controls growth, prey acquisition and assimilation efficiency.
         IF(MCC>self%MCopt) then
               RelMC= 1._rk
         elseif(MCC>self%MCo) then
               RelMC = (MCC-self%MCo)/(self%MCopt-self%MCo)
         else
               RelMC=0._rk
         endif
         
         ! Modulation of behaviours controlled by RelMC

         ! C-status related to the size of the MC pool (1 is a high status, 0 is poor status; for MC controls) (dl)
         ! this describes a quotient related to RelMC that is hyperbolic in form, terminating functions that consume metC as RelMC declines to zero
         ! C-cycling required to support catabolic respiration in the absence of feeding
         MCcon = (1._rk+self%MCconK**self%MCconH)*RelMC**self%MCconH/(RelMC**self%MCconH+self%MCconK**self%MCconH)
     ! C-status related to the size of the MC pool (1 is a high status, 0 is poor status) (dl)
         CCu = (1._rk+self%CCuK**self%CCuH)*RelMC**self%CCuH/(RelMC**self%CCuH+self%CCuK**self%CCuH)
         Hlth = CCu
!-------------------------------------------------------------------------------------------
     ! Salinity regulation 
         if (self%use_Salinity) then
            Sreg = get_sigmoidal(Sal, Hlth, self%Sopt,self%SCuH, self%Smin, self%Smax, self%SH, self%SK)    
         else
            Sreg = 1._rk
         end if
          
      !--------------------------------------------------------------------------------------
      ! pH regulation 
         
         pHreg = get_sigmoidal(pHx, Hlth, self%pHopt,self%pHCuH, self%pHmin, self%pHmax, self%pHH, self%pHK)    
         
!-------------------------------------------------------------------------------        
      ! DRAMA temperature regulation
         Treg = get_treg(TK, self%Tlow, TKopt, self%Ea, self%EH, self%EL, Bk)            

         ! Temperature response
            !maximum growth rate (Um) at the current T (d-1)
         UmT = self%Um * Treg 
         UmOp = UmT*MIN(pHreg,Sreg)   !
   
         !  Temperature corrected KQP  (control constant of quota curve for P:C ) (dl)
         KQPT = self%KQP*(1.5_rk/(self%Um/UmT+0.5_rk)) ! 1.5 is the maximum value of Um/UmT 
      !optimal P:C (PC) at T (gP gC-1)
         PCoptT = MAX(2._rk*self%PCo,self%PCopt*UmT/self%Um)

         ! prey satiation control linked to MC (dl)
         predCon_p = (1._rk+self%PreduK_p**self%PreduH_p)*(1._rk-RelMC)**self%PreduH_p/((1._rk-RelMC)**self%PreduH_p+self%PreduK_p**self%PreduH_p)
         
         !  cannibalism satiation control linked to MC (dl)
         CannCon = (1._rk+self%CannuK**self%CannuH)*(1._rk-MIN(RelMC,1._rk))**self%CannuH/((1._rk-MIN(RelMC,1._rk))**self%CannuH+self%CannuK**self%CannuH)
         
         ! dl     satiation-linked control of assimilation AE (dl)
         AEqnCon = (1._rk+self%FqnK**self%FqnH)*(1._rk-RelMC)**self%FqnH/((1._rk-RelMC)**self%FqnH+self%FqnK**self%FqnH)
         
         !  satiation control (dl)
         Sat = CCu**self%satK            
         
         ! catabolic or basal respiration (gC gC-1 d-1)scaled to temperature sensitive maximum growth 
         BR = self%CR*UmT
         
         ! Growth rate C transfer from metabolic C to core C (gC gC-1 d-1) maximum value
         GCu = CCu*UmOp
!-----------------------------------------------------------------------
      if (intprey >= self%Minprey) then
      ! Enough prey available - not overwintering
      
            ! Get prey concentrations
            do iprey=1,self%nprey
               _GET_(self%id_C_p(iprey), C_p(iprey))
               _GET_(self%id_preyp(iprey), preypP(iprey))
               _GET_(self%id_preyn(iprey), preynP(iprey))
               _GET_(self%id_preys(iprey), preysP(iprey))
               _GET_(self%id_preyl(iprey), preylP(iprey))
               _GET_(self%id_preyalloc(iprey), preyallocP(iprey))
               ! _GET_(self%id_preyfe(iprey), preyFeP(iprey))
            end do

            ! Prey carbon was returned in mmol (due to units of standard_variables%total_carbon); convert to mg
            C_p = C_p*CMass
            
            ! Remember DRAMA operates on mg m-3, so we need to convert the prey concentrations to mg m-3
            preypP = preypP*PMass
            preynP = preynP*NMass
            preysP = preysP*SiMass
            preylP = preylP*CMass
         !   preyallocP = preyallocP*CMass
            ! preyFeP = preyFeP*FeMass
            
       


            ! T correction for viscocity-limited uptake; multiplier for affinity half saturation (dl)
            TCup = self%Q10up**((self%Topt-ETW)/10._rk)  !  
            ! T correction for viscocity-limited  motility; multiplier for multiplier for swimming velocity (dl)
            TCmot = 1/(self%Q10mot**((self%Topt-ETW)/10._rk))  !  
         
         
         ! Q10 multiplier for T affect on enzymes; assumes T increase enhances viscity limited Z-scheme processes
         
            TCenz = self%Q10enz**((ETW-self%Topt)/10._rk)  
          
         ! ESTIMATE ZOOPLANKTON SIZE without cell division etc... 
            ! CcelloT = CcelloTopt*(1+CcelloZ)^(Topt-T)
            ! if (swCcell==0) then 
            !    Ccell_zoo = CcellaT
            ! else 
            !    Ccell_zoo = Ccell
            ! end if
            ! if (swZoo==0) then 
            !    Czoo = Ccell_zoo
            ! else 
            !    Czoo = avgCZoo
            ! end if
            
            ! C biomass size of zooplankton (pgC organism-1)       
            Czoo = self%avgCZoo
            
            !Abundance of zooplankton (nos m-3)
            if (ZooCPtot>0) then 
               nos_Zoo = 10**9_rk *ZooCPtot/Czoo
            else 
               nos_Zoo =  0._rk
            end if
            
            ! calculate the operational ESD of the zooplankton (um)
            ! ESD_Z = (((Czoo/self%a)**(1._rk/self%b))*3._rk/4_rk/PI)**(1_rk/3_rk)*2 ! this was wrong in the original code
            
           ! ESD_Z = ((Czoo/self%a)**(1._rk/(3._rk*self%b))*3._rk/2._rk/PI)
            ESD_Z = self%ESD_Z    !HP comment this appears to write over equation above? 
            
            
         !=============================================
         ! Prey encoutner and selection
         !=============================================
             
            if (self%swCI .ne. 0) then 
               if (self%assign_turb .eqv. .false.) then 
                   _GET_(self%id_eps, epsilon)              !epsilon, energy dissipation rate (m2s-3)
               else
                  epsilon=self%epsi
               end if 
               ! calculate per cell charactersitics
               do iprey=1,self%nprey
                  ! C content of prey type (pgC cell-1)
                  Ccell_p(iprey) = self%a_p(iprey)*((4.0_rk/3.0_rk)*PI*(self%ESD_p(iprey)/2._rk)**3._rk)**self%b_p(iprey)
                  
                  !cell abundance of prey type (nos m-3)
                  nos_p(iprey) = 0._rk
                  if (C_p(iprey)>0) nos_p(iprey) = 10**9_rk *C_p(iprey)/Ccell_p(iprey)
               end do
              !  Radius of cross-sectional-area associatedw ith encountering prey (um)
               rXSA = self%multXSA*ESD_Z/2._rk
            end if           


            

            
            ! describe cannibalism 
         ! Ingestion rates of self
         ! Cannibalism is similarly handled:
         !Formulation depends on whether capture rate fiven in fabm.yaml (swCI==0) or calculated online (swCI==2)
            if (self%swCI == 0) then
               ! Capture rates of self ([prey-C]/[pred-C]/d)
               PCRiI_Cann = ZooCPtot*self%CRi_cann ! should be ZooCPtot?
               
               ! Specific ingestion rate of self (gC gC-1 d-1)
               IC_Cann = CannCon*PCRiI_cann
            elseif  (self%swCI==2) then ! calculate encounter rates and consider turbulence effect
            ! convert to characteristic velocity in the sub_inertial range scale 
               ! w = Rct(epsilon*R)1/3 here R is the reactive scale of the organism and should be dependent at least on the organisms type
               ! for now set to the ESD_Z
               ! w = Rct*(shear_rate*ESD_Z)**(1._rk/3._rk) ! If using shear rate rather than epsilon 
               
               ! non-directional motility associated with food searching rather than migration
               !motility speed of protist, adjusted for its relative level of satiation; a cell with a low growth rate has a higher motolity rate (as controlled via relV) Diatoms canot swim. The 1e-12 prevents this value becoming zero. NOTE: swMot is used as a multiplier upon the allometric equation. (m s-1)
               v_Zoo = self%swMot*TCmot*(1-Sat)
               if (self%swZoo==0) then 
                  v_Zoo = v_zoo*((10**-6._rk)*(38.542_rk*(ESD_Z)**0.5424_rk))+1.e-12_rk
               else
                     v_zoo = self%ZooMot
               end if

   ! encounter rates with self
            ! not sure if we need onedayX or 24*60*60
               ! to convert espsilon to the turbulent velocity we use the approximation from Rothschild and Osborn 1988
               ! using rXSA as the reactive scale of the organism
               ! rXSA is in um (see id_rXSA and its use below, where it is divided by 1E6 for the
               ! cross-section); epsilon is in m2 s-3, so the reactive scale must be in m here too.
               ! Without the conversion w2 is (1E6)**(2/3) = 1E4 too large, i.e. w is 100x too large.
               ! Only reached when swCI /= 0, and note that swCI defaults to 1: an instance that omits
               ! swCI from its yaml enters this branch silently. 2026-12-17.
               w2 = 2.41_rk*1.5_rk*(epsilon*rXSA/1E6_rk)**(2._rk/3._rk)
               
               !cell-specific self encounter rate (prey predator-1 d-1 ??)
               Enc_self = onedayX*PI*(rXSA/1E6_rk+rXSA/1E6_rk)**2_rk*nos_Zoo*  &
                  (v_Zoo**2_rk+3_rk*v_Zoo**2_rk+4_rk*w2)*((v_Zoo**2_rk+w2)**(-0.5_rk))/3_rk   
               
               ! Potential C-specific encounters with self (cannabilism) (gC gC-1 d-1)
               PCC_Cann = Enc_self*self%CannCR
               
               !Specific ingestion of self (gc gc-1 d-1)
               IC_Cann = CannCon*PCC_cann
            ! end if
            end if 
                       
         !! Compute enounter rates for each prey type
            if (self%swCI == 0) then
            
               ! CRi-calculated capture rates taking into account encounter, allometrics and optimal capture effeciency  ([prey-C]/[pred-C]/d)
               PCRiI_p = self%CRi_p*C_p ! 
               
               !prey capture index accounting for allometrics and likelihood of physical restraint (dl)
            !   CI_pOP = self%OptCR_p ! this is different for each prey 
               ! But is not used elsewhere in the current code
            elseif (self%swCI==1) then 
               write(*,*) 'Not implemented'
               ! CI_pOP = self%OptCR_p*PR_p
               ! PCR_p = Enc_p*CI_pOP
               ! PCC_p = PCR_p*Ccell_p/Czoo
            elseif (self%swCI==2) then 
               !minimum prey size for capture (um)
               cso = self%s1
               if (self%swAlloGraz==0) cso = ESD_Z*self%s1/100._rk
               
               !optimal prey size (um)
               csOpt = self%psOpt
               if (self%swAlloGraz == 0) csOpt=ESD_Z*self%psOpt/100._rk
               
               !maximum prey size for capture (um)
               csm = self%s5
               if (self%swAlloGraz == 0) csm = ESD_Z*self%s5/100._rk
               
               !operational minimum ESD for capture (um)
               csoOp = csOpt - ((1 - sat + 0.01)**self%cESDsH)*(csOpt-cso)
               
               !operational maximum ESD for capture (um)
               csmOp = csOpt + ((1 - sat + 0.01)**self%cESDsH)*(csm-csOpt)
               
               if (debug) write(*,*) 'Continuous prey encounter spectrum, cso, csOpt, csm, csoOp, csmOp', cso, csOpt, csm, csoOp, csmOp
               ! Loop through each prey type
               do iprey=1,self%nprey
                  ! calculate encounter rates and consider turbulence effect
                  ! It depends on which organism is moving faster
                  ! v_p from Flynn & Mitra 2016)
                  
                  !motility speed of prey type (m s-1)
                  v_p(iprey) = self%swMot_p(iprey)*TCmot*(10**(-6))*38.542_rk*(self%ESD_p(iprey))**0.5424_rk+1.e-12_rk
                  
                  ! cell-specific encounter rate between protist and prey (prey predator-1 d-1 )
                  if (v_p(iprey) > v_Zoo) then
                     Enc_p(iprey) = onedayX*PI*(self%ESD_p(iprey)/2/1E6_rk+rXSA/1E6_rk)**2_rk*nos_p(iprey)*(  &
                        (v_Zoo**2_rk+3_rk*v_p(iprey)**2_rk+4_rk*w2)*((v_p(iprey)**2_rk+w2)**(-0.5_rk)))/3_rk
                  else
                     Enc_p(iprey) = onedayX*PI*(self%ESD_p(iprey)/2/1E6_rk+rXSA/1E6_rk)**2_rk*nos_p(iprey)*(  &
                     (v_p(iprey)**2_rk+3_rk*v_Zoo**2_rk+4_rk*w2)*((v_Zoo**2_rk+w2)**(-0.5_rk)))/3_rk
                  end if
                  
                  ! Calculate the relative ESD of prey in the minimum-optimum window (dl)
                  rcso = 0._rk
                  rcsm = 0._rk
                  if ((self%ESD_p(iprey) > csoOp) .and. (self%ESD_p(iprey) <= csOpt)) then
                     rcso = (self%ESD_p(iprey)-csoOp)/(csOpt-csoOp) ! do units need to be in micrometers or m?
                  else if (self%ESD_p(iprey) > csOpt ) then
                     rcso = 1._rk
                  end if
                  
                  ! Calculate the relative ESD of prey in the optimum-maximum window
                  if ((self%ESD_p(iprey) < csmOp) .and. (self%ESD_p(iprey) >= csOpt)) then
                     rcsm = (csmOp-self%ESD_p(iprey))/(csmOp-csOpt) ! do units need to be in micrometers or m?
                  else if (self%ESD_p(iprey) < csOpt ) then
                     rcsm = 1._rk
                  end if
               
               ! value in minimum-optimum window after application of curve factors (dl)
               ccso = (1 + self%cESDK**self%cESDH)*(rcso**self%cESDH)/(rcso**self%cESDH+self%cESDK**self%cESDH)
               
               !value in optimum-maximum window after application of curve factors (dl)
               ccsm = (1 + self%cESDK**self%cESDH)*(rcsm**self%cESDH)/(rcsm**self%cESDH+self%cESDK**self%cESDH)
               
               if (debug) write(*,*) 'Continuous prey encounter spectrum,ESD_p(iprey), ccso, ccsm, rcso, rcsm',self%ESD_p(iprey), ccso, ccsm, rcso, rcsm
               
               ! capture potential quotient (dl)
               PR_pALT(iprey) = ccso*ccsm
               
               !prey capture index accounting for allometrics and likelihood of physical restraint (dl)
               CI_pOP(iprey)=self%OptCR_p(iprey)*PR_pALT(iprey)
               
               !potential capture of prey taking into account all factors (prey Prot-1 d-1)
               PCR_p(iprey) = Enc_p(iprey)*CI_pOP(iprey)
               
               !Potential C-specific encounters of prey (gC gC-1 d-1)
               PCC_p(iprey) = PCR_p(iprey)*Ccell_p(iprey)/Czoo
              
               end do
            end if

            do iprey=1,self%nprey
               ! NOxius prey capture control (dl)
               Nx_p(iprey)=0._rk
             !  write(*,*) 'preyallocP', preyallocP(iprey)

               !               write (*,*) 'preyalloc', preyallocP
               if (C_p(iprey)>0._rk)   Nx_p(iprey) = min(1._rk,  preyallocP(iprey)/(self%alloCCm_p(iprey)*C_p(iprey)))!0._rk ! Hook for future implementationpreyallocP

            end do 
                       
            !modulator of capture referenced to noxious characteristics of prey; 1 is so noxious that capture does not occurc(dl)
            NxCap_p = Nx_p**self%NxH_p

            ! density-linked capture refuge (colonies at bloom densities), acts on top of the toxin term
            colCap_p = 0._rk
            do iprey=1,self%nprey
               if (self%colmax_p(iprey) > 0._rk .and. C_p(iprey) > 0._rk) &
                  colCap_p(iprey) = self%colmax_p(iprey)*C_p(iprey)**self%colH_p(iprey) / &
                                    (C_p(iprey)**self%colH_p(iprey) + self%colK_p(iprey)**self%colH_p(iprey))
            end do
            
            !=======================================
            !Ingestion to assimilation
            !=========================================
            
            if (debug) write(*,*) 'NxCap_p', NxCap_p
            ! prey ingestion C/C/d (gC gC-1 d-1)
            if (self%swCI == 0) then
               IC_p = predCon_p*(1._rk-NxCap_p)*(1._rk-colCap_p) *PCRiI_p
            else ! NOT YET IMPLEMENTED
               IC_p = predCon_p*(1._rk-NxCap_p)*(1._rk-colCap_p) *PCC_p
            end if
            C_p = C_p+1e-12
            ! Determine ingestion rates of prey (gX gC-1 d-1)
            ingC_zoo = sum(IC_p)
            ingN_zoo_a=0._rk
            ingP_zoo_a=0_rk
            ingSi_zoo_a=0._rk
            stoichCon_p = 0._rk
            do iprey=1,self%nprey
                if (C_p(iprey)>0._rk) then 
                    ingN_zoo_a(iprey) = (IC_p(iprey)*preynP(iprey)/C_p(iprey))
                    ingP_zoo_a(iprey) = (IC_p(iprey)*preypP(iprey)/C_p(iprey))
                ! ingFe_zoo = sum(IC_p*preyFeP/C_p)
                    ingSi_zoo_a(iprey) =(IC_p(iprey)*preysP(iprey)/C_p(iprey))

                    !stoichiometric control used to regulate AE (dl)
                    stoichCon_p(iprey) = MIN(preynP(iprey)/C_p(iprey)/self%NCopt,preypP(iprey)/C_p(iprey)/PCoptT,1._rk)
                end if
            end do

            ingN_zoo= sum(ingN_zoo_a)
            ingP_zoo = sum(ingP_zoo_a)
            ingSi_zoo =sum(ingSi_zoo_a)         


            !stoichiometric control used to regulate AE (dl)
            !stoichCon_p = MIN(preynP/C_p/self%NCopt,preypP/C_p/PCoptT,1._rk)
            if (debug) print *, 'stoichCon_p', stoichCon_p
            
            !combined impact of stoichiometry and food quality on the control of AE (dl)
            AEqlCon_p = stoichCon_p**self%FqlH
            
            if (debug) print *, 'AEqlCon_p', AEqlCon_p
            
           ! Modulation with respect to satiation (qnAE_p) relates to AEqnCon, and to prey-type specific minimum and maximum assimilation efficiencies AEo_p and AEm_p
         
            !  operational AE for C (dl)      
            qnAE_p = self%AEo_p+(self%AEm_p-self%AEo_p)*AEqnCon
            !     et = max(0.0_rk,self%q10**((ETW-10._rk)/10._rk) - self%q10**((ETW-32._rk)/3._rk))
            opAE_p = qnAE_p*AEqlCon_p
            ! detrital prey: only the labile fraction can be assimilated (rest voided as particulates)
            where (self%ispom_p) opAE_p = min(opAE_p, self%labR_p)
            
            ! From this the digestate production rates C, N, P and Fe (gX gC-1 d-1) from each prey type are calculated:
            digC_p = IC_p*opAE_p
            digN_p=0._rk
            digP_p=0_rk
            do iprey=1,self%nprey
                if (C_p(iprey)>0._rk) then
                    digN_p(iprey) = digC_p(iprey)*preynP(iprey)/C_p(iprey)
                    digP_p(iprey) = digC_p(iprey)*preypP(iprey)/C_p(iprey)
                 ! digFe_p = digC_p*preyFeP/C_p
                end if
            end do
         ! For cannibalism: 
            digCannC = IC_cann*self%CannAE*AEqnCon 
            
            !=======================================
            !Fate of digestate, assilation, incorporation and voiding)
            !=========================================
            
            !Total inflow of digestate (gX gC-1 d-1)
            digC = sum(digC_p)+digCannC
            if (debug) write(*,*) 'digC', digC, 'digCannC', digCannC, 'digC_p', sum(digC_p)
            digN = sum(digN_p)+digCannC*self%NCopt
            digP = sum(digP_p)+digCannC*PCoptT
            ! digFe = sum(digFe_p)+digCannC*self%FeCm
            
            !ratios of digestate
            NCdig = 0._rk
            PCdig = 0._rk
            if (digC > 0.00001) NCdig = digN/digC ! protect against division by zero
            if (digC > 0.00001) PCdig = digP/digC
            ! FeCdig = digFe/digC
            if (debug) write(*,*) 'digC', digC, 'digN', digN, 'digP', digP
            
            ! The relative ratios (dl) of the digestate ratios to those of the predator are calculated, and the minimum (i.e., limiting) ratio determined for incororation:
            RatNC = NCdig/self%NCopt 
            RatPC = PCdig/PCoptT
            ! RatFeC = FeCdig/self%FeCm
            minRat = MIN(1._rk,RatPC,RatNC)!,RatFeC)
            
            ! A portion of C from digestate (digC) is assimilated:
            assC = digC*minRat 
            
         ! The balance is: (C in digestate not destined for assimilation into biomass (gC gC-1 d-1)
            Cxs = digC-assC
            if (debug) write(*,*) 'Cxs', Cxs, 'digC', digC, 'assC', assC
            
         ! This may be used to support catabolic respiration, with the balance voided:
            Cvd = MAX(Cxs-BR,0._rk)  ! C-digestate remaining after support of BR; this goes to lipid storage and/or DOC (gC gC-1 d-1 )
            
            ! the balance of BR that is not supported by DOC released during digestion/assimilation, and thus comes from mC (gC gC-1 d-1)
            balCat = MAX(BR-Cxs,0._rk) 
            
         ! Only a portion of the C for assimilation (Cass) is incorporated into biomass (gC gC-1 d-1):
            incC = (1._rk-self%SDA)*assC
            
         ! The balance is lost via anabolic respiration with specific dynamic action (gC gC-1 d-1) :
            regC = assC-incC
         
         ! Assuming fixed C:N:P:Fe stoichiometry, we then have assimilations (as Xg gC-1 d-1) as:
            assP = assC*PCoptT
            assN = assC*self%NCopt
            ! assFe = assC*self%FeCm
         
         ! Voided components (as Xg gC-1 d-1) are:
            Pvd = digP-assP
            Nvd = digN-assN
            ! Fevd = digFe-assFe
         
         ! Voided material from cannibalism is:
            CannCvd = IC_cann-digCannC
            
         ! Incorporation after losses with SDA (as Xg gC-1 d-1):
            incP = (1._rk-self%SDA)*assP
            incN = (1._rk-self%SDA)*assN
            ! incFe = (1-self%SDA)*assFe
            
          ! Total voided material (in gC Gc -1 -d):
            voidC_Prot = ingC_zoo-sum(digC_p)+CannCvd
            voidN_Prot = ingN_zoo-sum(digN_p)+CannCvd*self%NCopt
            voidP_Prot = ingP_zoo-sum(digP_p)+CannCvd*PCoptT
            
         ! And X lost to regeneration with SDA (as Xg gC-1 d-1):
            regP = assP-incP
            regN = assN-incN
            ! regFe = assFe-incFe 
         
         !======================        
          ! Death 
         !=====================
            ! These all have the same general form, but note that TDth only considers death at elevated temperature.  
            
            !high T linked death term (d-1)          
            TDth=0._rk 
            if (TK>TKopt) then
               ! clamp: (negative)**real gives NaN if round-off makes Treg slightly > 1 just above Topt (code review 1.1)
               TDth = self%DthT*max(0._rk,1._rk-Treg)**self%DthTH   
            end if  
            
            !pH linked death (d-1)
            pHDth = self%DthpH*(1-pHreg)**self%DthpHH
            
            !Salinity linked death (d-1)
            SDth = self%DthS*(1-Sreg)**self%DthSH
            
            !CCu linked death (d-1)
            CCuDth = self%DthCCu*(1-CCu)**self%DthCCuH
            
         !The actual death rate (Dth; d-1), is then:
            Dth = self%Dtho+max(CCuDth,pHDth,SDth,TDth)
           
         !============================================   
         ! assimilation and excretion   
         !============================================   
            ! C enters MC as incorporated C from prey(Cass; mgC m-3 d-1):   
            Cass = ZooCPtot*incC
            
            !  From this, and with a maximum possible rate equating to the maximum growth rate, but as operationally defined as GCu (see Section 3.3), C flows to CC:
            C_syn = cP*GCu   !net growth of population C-biomass using C from the MC pool (mgC m-3 d-1)

            ! Any catabolic C loss not already covered by surplus C in the digestate is taken from MC:
            CatCO2 = ZooCPtot*balCat  !catabolic respration from metabolic pool; this is associated with nutrient regeneration (mgC m-3 d-1)
            
            ! CatCO2 = metcP*balCat ! checking if this solves negative values
            ! If, during insufficient feeding, the relative size of MC approaches the minimum value (i.e MCcon is low), CC can be remobilized to re-enter MC at a maximum rate defined by UmT, and modulated by MCcon (mg C m-3 d-1):
            Crecy = UmT*(1-MCcon)*cP
            
            ! CatRCC describes the C sourced directly from digestate that supports BR; this is not associated with nutrient regeneration (mg C m-3 d-1):
            CatRCC = ZooCPtot*(BR-balCat)
         
         ! There are other losses from MC for dilution (when operating the model in such an environment), cannibalism, and death. These are, respectively (all as mgC m-3 d-1):
            CannMC = metcP*IC_cann
            DthMC = 0.0
            IF (metcP>0._rk)  DthMC = metcP*Dth
         
         !Other than the aforementioned flows into and out of CC (C_syn, Crecy), the other flows of C from CC are the analogues for dilution, cannibalism and death:
            ! CCex = CC*dil
            CannCC = cP*IC_cann
            DthCC = cP*Dth
       !================================
         ! Regeneration and loss as DOC:
       !===============================
       
            !voiding of C as DOC if NC falls below NCo (mgC m-3 d-1)
            DOCvoid = Cvd*ZooCPtot
            
            ! Nutrient regenerations from SDA and also catabolic biomass respiration (mgX m-3 d-1) are:
            P_reg = ZooCPtot*(regP+Pvd)+CatCO2*PCoptT ! this total P regeneration. Part of it (Pvd) goes into R1p
            N_reg = ZooCPtot*(regN+Nvd)+CatCO2*self%NCopt
            ! Fe_reg = ZooCPtot*(regFe+Fevd)+CatCO2*self%FeCm
            
      !===========================
       !Reporting
      !===========================       
            !Emergent assimilation efficiency(AE) and gross growth efficiency (GGE) for carbon (dl)
            AE_C = 0.0_rk
            GGE_C = 0.0_rk
            IF(ingC_zoo>0)  AE_C = (digC-Cvd)/(ingC_zoo+IC_cann)
            ! AE_N = IF(ingN_zoo>0,(digN-Nvd)/(ingN_zoo+IC_cann*NCopt))
            ! AE_P = IF(ingP_zoo>0,(digP-Pvd)/(ingP_zoo+IC_cann*PCoptT))
            ! AE_Fe = IF(ingFe_zoo>0,(digFe-Fevd)/(ingFe_zoo+IC_cann*FeCm))
            IF(ingC_zoo>0)  GGE_C = (digC-Cvd-regC-BR)/(ingC_zoo+IC_cann)
            ! GGE_N = IF(ingN_zoo>0,(digN-Nvd-regN-BR*NCopt)/(ingN_zoo+IC_cann*NCopt))
            ! GGE_P = IF(ingP_zoo>0,(digP-Pvd-regP-BR*PCoptT)/(ingP_zoo+IC_cann*PCoptT))
            ! GGE_Fe = IF(ingFe_zoo>0,(digFe-Fevd-regFe-BR*FeCm)/(ingFe_zoo+IC_cann*FeCm))
            ! if (_AVAILABLE_(self%id_L2c)) then
            !    ! Send non-dissolved fraction of consumed calcite to external calcite pool.
            !    ! As the consumed calcite has not yet been taken away from the dissolved
            !    ! inorganic carbon pool (prey calcite is "virtual calcite", materializing only
            !    ! the moment the prey dies), do so now.
            !    _SET_ODE_(self%id_L2c,  (1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
            !    _SET_ODE_(self%id_O3c, -(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)
            !    _SET_ODE_(self%id_TA,-2*(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)   ! CaCO3 formation decreases alkalinity by 2 units
            !    _SET_DIAGNOSTIC_ (self%id_calc,(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
            ! else
            !    _SET_DIAGNOSTIC_ (self%id_calc,0.0_rk)
            ! end if
            
      !===============================
      !ODEs and fluxes
      !===============================
         ! Apply specific predation rates to all state variables of every prey.
         ! IC_p is the carbon specific predation rates for each prey type sprey
            do iprey=1,self%nprey
               sprey(iprey) = IC_p(iprey)*ZooCPtot/C_p(iprey)
               do istate=1,size(self%id_prey(iprey)%state)
                  _GET_(self%id_prey(iprey)%state(istate),preyP)
                  _SET_ODE_(self%id_prey(iprey)%state(istate),-sprey(iprey)*preyP)
               end do
               _SET_DIAGNOSTIC_(self%id_fpreyc(iprey),sprey(iprey)*C_p(iprey)/CMass)
               _SET_DIAGNOSTIC_(self%id_fpreyn(iprey),sprey(iprey)*PreynP(iprey)/NMass)
               _SET_DIAGNOSTIC_(self%id_fpreyp(iprey),sprey(iprey)*preypP(iprey)/PMass)
               _SET_DIAGNOSTIC_(self%id_fpreys(iprey),sprey(iprey)*PreysP(iprey)/SiMass)
            end do
            ! ! Carbon flux to labile dissolved, refractory dissolved, and particulate organic matter.
            fZIRDc = Cvd*ZooCPtot  ! CHECK THIS MAKES SENSE?
            fZIRDp = ZooCPtot*(Pvd)/PMass  ! CHECK THIS MAKES SENSE?
            fZIRDn = ZooCPtot*(Nvd)/NMass  ! CHECK THIS MAKES SENSE?
            ! fvdDOM share of the voided prey matter goes to DOM (C split R1/R2 by R1R2; N, P to R1); the rest to POM below
            fZIRDc = fZIRDc + self%fvdDOM*voidC_Prot*ZooCPtot
            fZIRDn = fZIRDn + self%fvdDOM*voidN_Prot*ZooCPtot/NMass
            fZIRDp = fZIRDp + self%fvdDOM*voidP_Prot*ZooCPtot/PMass
            _SET_ODE_(self%id_R1c, + fZIRDc * self%R1R2) ! is this in mmol??
            _SET_ODE_(self%id_R2c, + fZIRDc * (1._rk-self%R1R2))
            ! Cvd might be DOC
            fZIRPc = (1._rk-self%fvdDOM)*voidC_Prot*ZooCPtot + DthCC + DthMC ! CHECK THIS MAKES SENSE?
            _SET_ODE_(self%id_RPc, fZIRPc) ! not clear was goes into dissolved and what into particualte
            ! -------------------------------
            ! Phosphorus
            ! -------------------------------
            ! Phosphorus flux to dissolved  organic matter.
            _SET_ODE_(self%id_R1p,fZIRDp) ! should this be Pvd?
            ! Nitrogen flux to dissolved  organic matter.
            _SET_ODE_(self%id_R1n, fZIRDn) ! should this be Nvd?

            ! -------------------------------
            ! Silicate
            ! -------------------------------

            ! OLD ERSEM - Send all consumed silicate to particulate organic matter pool.
            ! Still valid here? We could have more than one prey with Si
            _SET_ODE_(self%id_RPs,sum(sprey*preysP/SiMass))
        
            ! CannCvd is equal to Ca in Kevins powersim
            fZIRPn = (1._rk-self%fvdDOM)*voidN_Prot*ZooCPtot + (DthCC + DthMC)*self%NCopt ! not 100% sure on deaths
            _SET_ODE_(self%id_RPn, fZIRPn/NMass)
            fZIRPp = (1._rk-self%fvdDOM)*voidP_Prot*ZooCPtot + (DthCC + DthMC)*PCoptT ! not 100% sure on deaths
            _SET_ODE_(self%id_RPp, fZIRPp/PMass)


            ! ! Account for CO2 production and oxygen consumption in respiration.
            AnaCO2 = regC*ZooCPtot
            fZIO3c = CatCO2 + CatRCC + AnaCO2 ! activity respiration + catabolic respiration? !!! + AnaCO2?? (regC*ZooCPtot) MJ
            if (debug) write(*,*) 'fZIO3c', fZIO3c, 'CatCO2', CatCO2, 'CatRCC', CatRCC
            _SET_ODE_(self%id_O3c, + fZIO3c/CMass)  !! CHECK UNITS
            _SET_ODE_(self%id_O2o, - fZIO3c*self%urB1_O2)  !! CHECK UNITS

            ! -------------------------------
            ! Iron
            ! -------------------------------

            ! if (use_iron) then
            !    ! Iron dynamics:
            !    ! Following Vichi et al., 2007 it is assumed that the iron fraction of the ingested phytoplankton
            !    ! is egested as particulate detritus (Luca)
            !    do iprey=1,self%nprey
            !       _GET_(self%id_preyf(iprey),preyP)
            !       if (preyP/=0.0_rk) _SET_ODE_(self%id_preyf_target(iprey),sprey(iprey)*preyP)
            !    end do
            ! end if
                                 
            _SET_ODE_(self%id_c,(C_syn-Crecy-CannCC-DthCC))
            _SET_ODE_(self%id_metc,(Crecy - C_syn + Cass - CatCO2 -CannMC-DthMC))


            ! ! Compute excess nitrogen and phosphorus fluxes, based on final carbon flux.
            ! excess_n = max(SZIn - SZIc*self%qnc,0.0_rk)
            ! excess_p = max(SZIp - SZIc*self%qpc,0.0_rk)

            ! Send excess nitrogen and phosphorus to ammonium and phosphate, respectively.
            _SET_ODE_(self%id_N4n,(+ ZooCPtot*(regN)+CatCO2*self%NCopt)/Nmass) ! this is not all N_reg as a fraction goes into R1
            _SET_ODE_(self%id_N1p,(+ ZooCPtot*(regP)+CatCO2*PCoptT)/Pmass)
            _SET_ODE_(self%id_TA,(ZooCPtot*(regN)+CatCO2*self%NCopt)/Nmass-( ZooCPtot*(regP)+CatCO2*PCoptT)/Pmass)  ! Alkalinity contributions: +1 for NH4, -1 for PO4
            ! _SET_DIAGNOSTIC_(self%id_fZIRDc,fZIRDc)
            ! _SET_DIAGNOSTIC_(self%id_fZIRDn,fZIRDn)
            ! _SET_DIAGNOSTIC_(self%id_fZIRDp,fZIRDp)

            _SET_DIAGNOSTIC_(self%id_fZINIn,(+ ZooCPtot*(regN)+CatCO2*self%NCopt)/Nmass)
            _SET_DIAGNOSTIC_(self%id_fZINIp,(+ ZooCPtot*(regP)+CatCO2*PCoptT)/Pmass)
   
         else ! Insufficient prey - overwintering
            if (debug) print *, 'Insufficient prey'
            !-------------------------------------------------------------------------------        
            ! Respiration
           ! catabolic or basal respiration (gC gC-1 d-1)scaled to temperature sensitive maximum growth 
            fZIO3c = ZooCPtot * BR 
            CatCO2 = fZIO3c
            TDth=0._rk 
            if (TK>TKopt) then
               ! clamp: (negative)**real gives NaN if round-off makes Treg slightly > 1 just above Topt (code review 1.1)
               TDth = self%DthT*max(0._rk,1._rk-Treg)**self%DthTH
            end if   
            pHDth = self%DthpH*(1-pHreg)**self%DthpHH
            SDth = self%DthS*(1-Sreg)**self%DthSH
         !The actual death rate (Dth; gC gC-1 d-1), is then:
            Dth = self%Dtho!+max(pHDth,SDth,TDth)
           ! Mortality
            DthMC = 0.0_rk
            IF (metcP>0._rk)  DthMC = metcP*Dth
            DthCC = cP*Dth
            fZIRPc = DthCC + DthMC 
            fZIRPn =  fZIRPc*self%NCopt ! not 100% sure on deaths
            fZIRPp =  fZIRPc*PCoptT ! not 100% sure on deaths
            _SET_ODE_(self%id_RPc, fZIRPc) ! not clear was goes into dissolved and what into particualte
            _SET_ODE_(self%id_RPn, fZIRPn/NMass)
            _SET_ODE_(self%id_RPp, fZIRPp/PMass)


            _SET_ODE_(self%id_O3c,fZIO3c/CMass)
            _SET_ODE_(self%id_O2o, - fZIO3c*self%urB1_O2)  !! CHECK UNITS
            _SET_ODE_(self%id_N4n,fZIO3c*self%NCopt/Nmass)
            _SET_ODE_(self%id_N1p,fZIO3c*PCoptT/Pmass)
            _SET_ODE_(self%id_TA, fZIO3c*(self%NCopt/Nmass-PCoptT/Pmass))  ! Alkalinity contributions: +1 for NH4, -1 for PO4

            _SET_ODE_(self%id_c,-DthCC)
            _SET_ODE_(self%id_metc,(- CatCO2 -DthMC))

            _SET_DIAGNOSTIC_(self%id_fZINIn,fZIO3c*self%NCopt/Nmass)
            _SET_DIAGNOSTIC_(self%id_fZINIp,fZIO3c*PCoptT/Pmass)

            ! Set diagnostics to zero for variables not used during overwintering

            IC_Cann = 0.0_rk

            IC_p = 0.0_rk
            NxCap_p = 0.0_rk
            colCap_p = 0.0_rk
            Nx_p = 0.0_rk
            digC_p = 0.0_rk
            digN_p = 0.0_rk
            digP_p = 0.0_rk
            stoichCon_p = 0.0_rk
            opAE_p = 0.0_rk
            qnAE_p = 0.0_rk

            AEqlCon_p = 0.0_rk

            fZIRDc = 0.0_rk
            fZIRDn = 0.0_rk
            fZIRDp = 0.0_rk
            P_reg=0._rk ! Total including R1p 
            N_reg=0._rk ! Total including R1n
            assC=0._rk
            Cxs=0._rk
            Cvd=0._rk
            C_syn=0._rk
            balCat=0._rk
            incC=0._rk
            regC=0._rk
            assP=0._rk
            assN=0._rk
            Cass=0._rk
            Czoo=0._rk
            Pvd=0._rk ! this goes to R1p
            Nvd=0._rk! This goes to R1n
            CannCvd=0._rk
            incP=0._rk
            incN=0._rk
            regP=0._rk
            ingC_zoo=0._rk
            ingP_zoo=0._rk
            ingN_zoo=0._rk
            ingSi_zoo=0._rk
            regN=0._rk
            CatCO2=0._rk ! catabolic respiration [activity respiration?]
            CatRCC=0._rk
            C_syn=0._rk
            Crecy=0._rk
            Cvd=0._rk
            digCannC=0._rk
            digC=0._rk
            digN=0._rk
            digP=0._rk
            minRat=0._rk
            RatNC=0._rk
            RatPC=0._rk
            DOCvoid=0._rk
            AE_C=0._rk
            GGE_C=0._rk
            C_p=0._rk
            if ( self%swCI .NE. 0) then
                CI_pOP = 0.0_rk
                PR_pALT = 0.0_rk
                Enc_p = 0.0_rk
                rXSA = 0.0_rk
                v_Zoo = 0.0_rk
           else
                PCRiI_p = 0.0_rk
           end if
            
            do iprey=1,self%nprey
                _SET_DIAGNOSTIC_(self%id_fpreyc(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreyn(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreyp(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreys(iprey),0.0_rk)
            end do
            ! _SET_DIAGNOSTIC_(self%id_calc,0.0_rk)

         end if

         _SET_DIAGNOSTIC_(self%id_ZooCtot,ZooCPtot)
         _SET_DIAGNOSTIC_(self%id_fZIRPc,fZIRPc)
         _SET_DIAGNOSTIC_(self%id_fZIRPn,fZIRPn/NMass)
         _SET_DIAGNOSTIC_(self%id_fZIRPp,fZIRPp/PMass)

         _SET_DIAGNOSTIC_(self%id_fZIO3c,fZIO3c)

         _SET_DIAGNOSTIC_(self%id_fZIRDc,fZIRDc)
         _SET_DIAGNOSTIC_(self%id_fZIRDn,fZIRDn)
         _SET_DIAGNOSTIC_(self%id_fZIRDp,fZIRDp)
            ! operational opAE_p
         if (debug) write(*,*) 'pHreg', pHreg, 'Sreg', Sreg, 'Treg', Treg
         _SET_DIAGNOSTIC_(self%id_pHreg, pHreg)
         _SET_DIAGNOSTIC_(self%id_Treg, Treg)
         _SET_DIAGNOSTIC_(self%id_Sreg, Sreg)
         _SET_DIAGNOSTIC_(self%id_MCcon, MCcon)
         _SET_DIAGNOSTIC_(self%id_CCu, CCu)
         _SET_DIAGNOSTIC_(self%id_GCu, GCu)
         _SET_DIAGNOSTIC_(self%id_RelMC, RelMC)
         _SET_DIAGNOSTIC_(self%id_CannCon, CannCon)
         _SET_DIAGNOSTIC_(self%id_AEqnCon, AEqnCon)
         _SET_DIAGNOSTIC_(self%id_Sat, Sat)
         _SET_DIAGNOSTIC_(self%id_Hlth, Hlth)
         _SET_DIAGNOSTIC_(self%id_BR, BR)
         _SET_DIAGNOSTIC_(self%id_UmT, UmT)            
         _SET_DIAGNOSTIC_(self%id_UmOp, UmOp)!     ! Temperature effect:
         _SET_DIAGNOSTIC_(self%id_IC_cann, IC_Cann)
         do iprey=1,self%nprey
            _SET_DIAGNOSTIC_(self%id_IC_p(iprey), IC_p(iprey))            
            _SET_DIAGNOSTIC_(self%id_NxCap_p(iprey), NxCap_p(iprey))!     ! Toxicity of prey effect:
            _SET_DIAGNOSTIC_(self%id_colCap_p(iprey), colCap_p(iprey))
            _SET_DIAGNOSTIC_(self%id_Nx_p(iprey), Nx_p(iprey))
            _SET_DIAGNOSTIC_(self%id_digC_p(iprey),digC_p(iprey))
            _SET_DIAGNOSTIC_(self%id_digN_p(iprey),digN_p(iprey))
            _SET_DIAGNOSTIC_(self%id_digP_p(iprey),digP_p(iprey))
            _SET_DIAGNOSTIC_(self%id_predCon_p(iprey), predCon_p(iprey))
            ! _SET_DIAGNOSTIC_(self%id_digFe_p(iprey),digFe_p(iprey))
            _SET_DIAGNOSTIC_(self%id_stoichCon_p(iprey),stoichCon_p(iprey))
            _SET_DIAGNOSTIC_(self%id_PCRiI_p(iprey),PCRiI_p(iprey))
            _SET_DIAGNOSTIC_(self%id_opAE_p(iprey),opAE_p(iprey))
            _SET_DIAGNOSTIC_(self%id_qnAE_p(iprey),qnAE_p(iprey))

            _SET_DIAGNOSTIC_(self%id_AEqlCon_p(iprey),AEqlCon_p(iprey))

            _SET_DIAGNOSTIC_(self%id_TotpreyC_p(iprey),C_p(iprey))
         end do
         _SET_DIAGNOSTIC_(self%id_PCoptT,PCoptT)
         _SET_DIAGNOSTIC_(self%id_P_reg,P_reg) ! Total including R1p 
         _SET_DIAGNOSTIC_(self%id_N_reg,N_reg) ! Total including R1n
         _SET_DIAGNOSTIC_(self%id_assC,assC)
         _SET_DIAGNOSTIC_(self%id_Cxs,Cxs)
         _SET_DIAGNOSTIC_(self%id_Cvd,Cvd)
         _SET_DIAGNOSTIC_(self%id_C_syn,C_syn)
         _SET_DIAGNOSTIC_(self%id_balCat,balCat)
         _SET_DIAGNOSTIC_(self%id_incC,incC)
         _SET_DIAGNOSTIC_(self%id_regC,regC)
         _SET_DIAGNOSTIC_(self%id_assP,assP)
         _SET_DIAGNOSTIC_(self%id_assN,assN)
         _SET_DIAGNOSTIC_(self%id_Cass,Cass)
         _SET_DIAGNOSTIC_(self%id_Czoo,Czoo)
         _SET_DIAGNOSTIC_(self%id_Pvd,Pvd) ! this goes to R1p
         _SET_DIAGNOSTIC_(self%id_Nvd,Nvd)! This goes to R1n
         _SET_DIAGNOSTIC_(self%id_CannCvd,CannCvd)
         _SET_DIAGNOSTIC_(self%id_incP,incP)
         _SET_DIAGNOSTIC_(self%id_incN,incN)
         _SET_DIAGNOSTIC_(self%id_regP,regP)
         _SET_DIAGNOSTIC_(self%id_ingC_zoo,ingC_zoo)
         _SET_DIAGNOSTIC_(self%id_ingP_zoo,ingP_zoo)
         _SET_DIAGNOSTIC_(self%id_ingN_zoo,ingN_zoo)
         _SET_DIAGNOSTIC_(self%id_ingSi_zoo,ingSi_zoo)
         _SET_DIAGNOSTIC_(self%id_regN,regN)
         _SET_DIAGNOSTIC_(self%id_Dth,Dth)
         _SET_DIAGNOSTIC_(self%id_Sat,Sat)
         _SET_DIAGNOSTIC_(self%id_CatCO2,CatCO2) ! catabolic respiration [activity respiration?]
         _SET_DIAGNOSTIC_(self%id_CatRCC,CatRCC) ! Rest respiration?
         _SET_DIAGNOSTIC_(self%id_C_syn,C_syn)
         _SET_DIAGNOSTIC_(self%id_Crecy,Crecy)
         _SET_DIAGNOSTIC_(self%id_Cvd,Cvd)
         _SET_DIAGNOSTIC_(self%id_digCannC,digCannC)
         _SET_DIAGNOSTIC_(self%id_digC,digC)
         _SET_DIAGNOSTIC_(self%id_digN,digN)
         _SET_DIAGNOSTIC_(self%id_digP,digP)
         _SET_DIAGNOSTIC_(self%id_minRat,minRat)
         _SET_DIAGNOSTIC_(self%id_RatNC,RatNC)
         _SET_DIAGNOSTIC_(self%id_RatPC,RatPC)
         ! _SET_DIAGNOSTIC_(self%id_digFe,digFe)
         _SET_DIAGNOSTIC_(self%id_Docvoid,DOCvoid)
         _SET_DIAGNOSTIC_(self%id_AE_C,AE_C)
         _SET_DIAGNOSTIC_(self%id_GGE_C,GGE_C)
         if ( self%swCI .NE. 0) then
            _SET_DIAGNOSTIC_(self%id_rXSA, rXSA)
            _SET_DIAGNOSTIC_(self%id_v_Zoo, v_Zoo)
            _SET_DIAGNOSTIC_(self%id_csm,csm) 
            _SET_DIAGNOSTIC_(self%id_csmOp,csmOp) 
            _SET_DIAGNOSTIC_(self%id_cso,cso) 
            _SET_DIAGNOSTIC_(self%id_csoOp,csoOp) 
            _SET_DIAGNOSTIC_(self%id_csopt,csopt) 
            _SET_DIAGNOSTIC_(self%id_rcso,rcso) 
            _SET_DIAGNOSTIC_(self%id_rcsm,rcsm) 
            do iprey=1,self%nprey
                _SET_DIAGNOSTIC_(self%id_CI_pOP(iprey),CI_pOP(iprey))
                _SET_DIAGNOSTIC_(self%id_ENC_p(iprey),ENC_p(iprey))
                _SET_DIAGNOSTIC_(self%id_PR_pALT(iprey),PR_pALT(iprey))
            end do
         end if
      

      ! Leave spatial loops (if any)
      _LOOP_END_

   end subroutine do

function get_sinking_rate(self,_ARGUMENTS_LOCAL_) result(SD)
    class (type_ersem_drama_metazoa),intent(in) :: self
    _DECLARE_ARGUMENTS_LOCAL_

    real(rk) :: c,metc, Sat, RelMC, CCu, MCC
    real(rk) :: SD
    real(rk) :: protCTot

      _GET_(self%id_c,c)
      _GET_(self%id_metc,metc)
         
      protCTot = c + metc! +alloC.  Using background values to avoid division by 0 (but does this accumulate?)
         !(total) protist C-biomass  (mgC m-3)
      !metabolite C within Protists  (gC gC-1)
      MCC=0._rk
      IF(metc>0._rk) MCC = metc/protCTot  ! Need to make sure protect from zero
      !if (debug) write(*,*) 'MC', MC
      
   !relative lwm pool between a stated maximum and minimum size (dl) HP: what is lwm -ask Kevin   WetMass?
      IF(MCC>self%MCopt) then
            RelMC= 1._rk
      elseif(MCC>self%MCo) then
            RelMC = (MCC-self%MCo)/(self%MCopt-self%MCo)
      else
            RelMC=0._rk
      endif
      
      ! Modulation of Swimming behaviours controlled by RelMC/CCu/Satiation
! C-status related to the size of the MC pool (1 is a high status, 0 is poor status) (dl)
      CCu = (1._rk+self%CCuK**self%CCuH)*RelMC**self%CCuH/(RelMC**self%CCuH+self%CCuK**self%CCuH)
    
     !  satiation control (dl)
      Sat = CCu**self%satK
      SD = 0._rk      
     IF (protCTot>.1_rk) SD = self%ASm*2._rk*(((1._rk+self%ASK**self%ASH)*(Sat**self%ASH)/(Sat**self%ASH+self%ASK**self%ASH))-0.5_rk)


 end function

 subroutine get_vertical_movement(self,_ARGUMENTS_GET_VERTICAL_MOVEMENT_)
    class (type_ersem_drama_metazoa),intent(in) :: self
    _DECLARE_ARGUMENTS_GET_VERTICAL_MOVEMENT_

    real(rk) :: SD

    _LOOP_BEGIN_

!         Retrieve local state
      SD = -get_sinking_rate(self,_ARGUMENTS_LOCAL_)
      ! _SET_DIAGNOSTIC_(self%id_AS, SD)
      ! Add sinking rate to all state variables
      _SET_VERTICAL_MOVEMENT_(self%id_c,SD)
      _SET_VERTICAL_MOVEMENT_(self%id_metC,SD)
      _SET_DIAGNOSTIC_(self%id_ws, SD)
    _LOOP_END_

 end subroutine get_vertical_movement

end module
