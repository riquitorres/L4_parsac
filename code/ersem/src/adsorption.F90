#include "fabm_driver.h"


!Adsoprtion coded from aed model in fabm_v0 code by Helen Powley.
! frp replaced with N1p/K1p to match ERSEM notation. Addition of different layers in the benthic module.
! Note benthic code may not be suitable for coupling with ERSEM as designed to provide a flux across the sediment water interface. 
!_SET_STATE_ changed to ODE. However, my understanding is that state state was used as the set ode needs to come last as its an equilibrium rather 
!than source-sink term so may need to be changed back

!Documentation can be found here https://aquaticecodynamics.github.io/aed-science/inorganic-phosphorus.html

module ersem_adsorption

   use fabm_types
   use fabm_particle

   use ersem_shared 
   use ersem_pelagic_base

   implicit none

   private

   type,extends(type_ersem_pelagic_base),public :: type_ersem_adsorption
      ! Variables
      type (type_state_variable_id) :: id_N1p, id_tssext,id_ETW, id_TA 
      type (type_dependency_id)     ::  id_phx, id_ESS
      type (type_diagnostic_variable_id)     :: id_PO4par, id_PO4dis, id_fN1pads_N1p, id_PO4tot_new


      ! Parameters
    !  real(rk) :: Ksed_K1p,theta_sed_K1p, 
      real(rk) :: Kpo4p,Kadsratio,Qmax, w_po4ads 
      integer  :: PO4AdsorptionModel
      logical :: ads_use_pH, ads_use_external_tss! , use_benthos, ben_use_aedsed, ben_use_oxy !, simPO4Adsorption, 
   contains
!     Model procedures
      procedure :: initialize
      procedure :: do
!      procedure :: do_bottom
   end type

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_adsorption),intent(inout),target :: self
      integer,                         intent(in)           :: configunit
!
!EOP
!-----------------------------------------------------------------------
!BOC
      ! Initialize pelagic base model (this also sets the time unit to per day, instead of the default per second)
      call self%initialize_ersem_base(sedimentation=.true.)

      ! NB: all rates must be provided in values per day,
      ! Retrieve parameter values
       call self%get_parameter(self%PO4AdsorptionModel,'PO4AdsorptionModel','-','Model to use for pelagic PO4 adsorption (1) Ji et al., 2008 2)Chao et al., 2010',minimum =1, maximum =2)

!      call self%get_parameter(self%Ksed_K1p,'Ksed_K1p','mmol O2 m-3', 'half saturation oxygen concentration controlling sediment PO4 flux', default = 30.0_rk)  !Hp documentation says 20-100
!      call self%get_parameter(self%theta_sed_K1p,'theta_sed_K1p','', 'Arrenhius temperature multiplier for sediment PO4', default = 1.05_rk)
      call self%get_parameter(self%Kpo4p,'Kpo4p','m3/g', 'partition coefficient') !HP in Ji et al, 2008 range is from 0.01 to 0.1 m3/g   
      call self%get_parameter(self%Kadsratio,'Kadsratio','l/mg', 'Ratio of adsoprton and desorption rate coefficents for phosphorus', default = 0.7_rk) !HP:Taken from documentation rather than code (1.05)
      call self%get_parameter(self%Qmax,'Qmax','mg P/mg SS', 'Maximum adsorption capacity of phosphorus', default = 0.0051_rk)  ! HP:Documentation says 0.004-0.006, value from Chao et al., 2010, orginial code had 1.05
      call self%get_parameter(self%w_po4ads,'w_po4ads','m/d', 'settling rate of adsorbed PO4', default = 0.00_rk) !HP: documentation says -0.01
                        
!      call self%get_parameter(self%simPO4Adsorption,'simPO4Adsorption','', '', default = .false.)
      call self%get_parameter(self%ads_use_external_tss,'ads_use_external_tss','', '', default = .false.)
      call self%get_parameter(self%ads_use_pH,'ads_use_pH','', '', default = .false.)
      



   ! HP commented
   if (self%ads_use_external_tss) then 
      call self%register_state_dependency(self%id_tssext,'tssext', 'mg/l','suspended sediment') !Need to double check units
   else
      call self%register_dependency(self%id_ESS,standard_variables%mass_concentration_of_suspended_matter)
   endif 
      !register adsorbed phosporus as state variable  
      
   !   CALL self%register_state_variable(self%id_N1pads,'N1p_ads','mmol/m**3','adsorbed phosphorus',     &
   !                   0._rk,minimum=0._rk,no_river_dilution=.false.,vertical_movement=self%w_po4ads)
      call self%get_parameter(self%rm,     'rm',     'm/d',     'background sinking velocity',     default=0.0_rk)
      call self%add_constituent('p',1.e-12_rk,   1e-12_rk)
      
      
      ! Register links to nutrient and oxygen pools.
      call self%register_state_dependency(self%id_N1p,'N1p','mmol P/m^3',  'phosphate')         
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)

      ! Register environmental dependencies (temperature, pH)
      !call self%register_dependency(self%id_ETW,standard_variables%temperature)
      call self%register_dependency(self%id_phx,standard_variables%ph_reported_on_total_scale)
      
   ! Register diagnostic variables
      call self%register_diagnostic_variable(self%id_PO4dis,'PO4dis','mmol/m**3',  'New dissolved P',  source=source_do)
      call self%register_diagnostic_variable(self%id_PO4par,'PO4par','mmol/m**3',  'New adsorpbed P',  source=source_do)
      call self%register_diagnostic_variable(self%id_fN1pads_N1p,'fN1pads_N1p','mmol/m**3 d-1',  'release of adsorbed P to dissolved P',  source=source_do)
     call self%register_diagnostic_variable(self%id_PO4tot_new,'PO4tot_new','mmol/m**3',  'New total P',  source=source_do)


   end subroutine initialize

   subroutine do(self,_ARGUMENTS_DO_)

      class (type_ersem_adsorption),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: tss,pH   !ETW
      real(rk) :: N1p,N1pads
      real(rk) :: SSconc, PO4dis, PO4par, PO4tot, buffer, f_pH, K, Qm
      real(rk) :: one_e_neg_ten, D1m

      one_e_neg_ten = 1e-10
      
        ! Enter spatial loops (if any)
        _LOOP_BEGIN_
      
         ! Temperature dependence
        ! _GET_(self%id_ETW,ETW)
        if (self%ads_use_external_tss) then 
           _GET_(self%id_tssext,tss)    ! FABM local total susp solids
        else
           _GET_(self%id_ESS,tss)    ! model host local total susp solids
        endif 
          ! Retrieve current (local) state variable values.
         _GET_(self%id_N1p,N1p)         ! dissolved PO4
         _GET_(self%id_p,N1pads)   ! adsorped PO4
         
         PO4dis   = 0._rk
         PO4par   = 0._rk
         buffer   = 0._rk
         f_pH     = 1._rk
         SSconc   = tss
         
         
         ! calculate the total possible PO4 for sorption, and solids
         PO4tot  = MAX(one_e_neg_ten, N1p + N1pads)  ! Co in Chao (mg) mmol in ERSEM
         SSconc  = MAX(one_e_neg_ten, SSconc )       ! s in Chao  (mg = mol/L * g/mol * mg/g)  !HP g/m3=mg/l in Ji 2008
         
         
         if (self%PO4AdsorptionModel == 1) then
             !-----------------------------------------------------
             ! This is the model for PO4 sorption from Ji 2008:
             !
             ! Ji, Z-G. 2008. Hydrodynamics and Water Quality. Wiley Press.
             !
			 
             PO4par = (self%Kpo4p*SSconc) / (1._rk +self%Kpo4p*SSconc) * PO4tot  !
             PO4dis = 1._rk / (1._rk+self%Kpo4p*SSconc) * PO4tot
         elseif(self%PO4AdsorptionModel == 2) then
             !-----------------------------------------------------
              ! This is the model for PO4 sorption from Chao et al. 2010:
             !
             ! Chao, X. et al. 2010. Three-dimensional numerical simulation of
             !   water quality and sediment associated processes with application
             !   to a Mississippi delta lake. J. Environ. Manage. 91 p1456-1466.
             
             SSconc  = SSconc *1000._rk !mgSS m-3
             !
             if(self%ads_use_pH) then
                 _GET_(self%id_phx,pH) ! pH

                 if(pH > 11.) pH = 11.0_rk
                 if(pH < 3.)  pH = 3.0_rk

             ! -0.0094x2 + 0.0428x + 0.9574
             ! (ursula.salmon@uwa.edu.au: fPH for PO4 sorption to Fe in Mine Lakes)
                 f_pH = -0.0094_rk*pH*pH + 0.0428_rk*pH + 0.9574_rk
             else
                 f_pH = 1._rk
             end if
             
             
             ! calculate particulate fraction based on quadratic solution
             K  = self%Kadsratio*31/1000  ! l/mg (??) to m3/mmol P
             Qm = self%Qmax /31._rk !mgP/mg SS to mmol P/mg SS

             ! Chao Eq 16
             buffer = SQRT(((PO4tot+(1._rk/K)-(SSconc*Qm*f_pH)))**2._rk + (4._rk*f_pH*SSconc*Qm/K))  
             PO4par  = 0.5_rk * ((PO4tot+(1._rk/K)+(SSconc*Qm*f_pH))  - buffer  )
			 
			 

             ! Check for stupid solutions
             IF(PO4par > PO4tot) PO4par = PO4tot
             IF(PO4par < 0._rk) PO4par = 0._rk

             ! Now set dissolved portion
             PO4dis = PO4tot - PO4par

        else
             !-----------------------------------------------------
             ! No model is selected
             RETURN
       end if

    !   _SET_STATE_(self%id_N1p,PO4dis)       ! Dissolved PO4
    !  _SET_STATE_(self%id_N1pads,PO4par)    ! Adsorped PO4
       
          
       ! Try these if set state doesn't work
       _SET_ODE_(self%id_N1p, PO4dis-N1p)   ! Difference between old and new stae 
       _SET_ODE_(self%id_p, PO4par-N1pads)
       _SET_ODE_(self%id_TA,  -1*(PO4dis-N1p)) ! Alkalinity contributions: -1 for PO4
	   
	_SET_DIAGNOSTIC_(self%id_PO4par, PO4par)
	_SET_DIAGNOSTIC_(self%id_PO4dis, PO4dis)
	!_SET_DIAGNOSTIC_(self%id_PO4tot, PO4tot)
	_SET_DIAGNOSTIC_(self%id_PO4tot_new, PO4par + PO4dis)
        _SET_DIAGNOSTIC_(self%id_fN1pads_N1p, PO4par-N1pads)
        
         
      ! Leave spatial loops (if any)
      _LOOP_END_

   end subroutine do
   

end module
