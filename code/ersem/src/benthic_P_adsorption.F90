#include "fabm_driver.h"


!Adsoprtion coded from aed model in fabm_v0 code by Helen Powley.
! frp replaced with N1p/K1p to match ERSEM notation. Addition of different layers in the benthic module.
! Note benthic code may not be suitable for coupling with ERSEM as designed to provide a flux across the sediment water interface. 
!_SET_STATE_ changed to ODE. However, my understanding is that state state was used as the set ode needs to come last as its an equilibrium rather 
!than source-sink term so may need to be changed back

!Documentation can be found here https://aquaticecodynamics.github.io/aed-science/inorganic-phosphorus.html

module ersem_benthic_P_adsorption

   use fabm_types
   use fabm_particle

   use ersem_shared 
   !use ersem_pelagic_base
   use ersem_benthic_base 

   implicit none

   private

   type,extends(type_ersem_benthic_base),public :: type_ersem_benthic_P_adsorption
      ! Variables
    !  type (type_state_variable_id) :: id_N1p,  id_tssext
      type (type_bottom_state_variable_id) ::  id_K1p2, id_G2o2!, id_sed_ads_p_l2
      type (type_horizontal_dependency_id) :: id_D1m, id_poro !,id_layer2_thickness
     ! type (type_dependency_id)     :: id_ETW, id_phx !id_tssext
     !type (type_diagnostic_variable_id)     :: id_PO4par, id_PO4dis, id_PO4tot, id_PO4tot_new
      type (type_horizontal_diagnostic_variable_id)     :: id_sed_K1p, id_oxy_m3,id_fsed_K1p ! id_sed_K1p_l2, , id_O2_P_flux, id_P_Ji,id_P_Chao
      type (type_bottom_state_variable_id) ::  id_K1p,   id_G2o,    id_benTA!,id_sed_ads_p
      ! Parameters
      real(rk) :: Fsed_K1p,Ksed_K1p,theta_sed_K1p,rate!, Fsed_K1p_l2
      real(rk) :: Kpo4p,Kadsratio,Qmax, w_po4ads ,ben_pm_conc
      !integer  :: PO4AdsorptionModel
      logical ::  use_benthos, ben_use_ersemsed, ben_use_oxy !, simPO4Adsorption, ads_use_pH, ads_use_external_tss,
      integer  :: ben_mod
   contains
!     Model procedures
      procedure :: initialize
     ! procedure :: do
      procedure :: do_bottom
   end type

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_benthic_P_adsorption),intent(inout),target :: self
      integer,                         intent(in)           :: configunit
!
!EOP
!-----------------------------------------------------------------------
!BOC
      ! Initialize pelagic base model (this also sets the time unit to per day, instead of the default per second)
      call self%initialize_ersem_benthic_base()
	  call self%get_parameter(self%ben_mod,'ben_mod','','Model for ads/desorption of benthic phosphorus &
	     (0: aedmodel, 1: Ji et al., 2008, 3: Chao et al., 2010',default=0)


      ! NB: all rates must be provided in values per day,
      ! Retrieve parameter values
       ! call self%get_parameter(self%PO4AdsorptionModel,'PO4AdsorptionModel','-','Model to use for pelagic PO4 adsorption (1) Ji et al., 2008 2)Chao et al., 2010',minimum =1, maximum =2)
! !      call self%get_parameter(self%N1p_initial,   'N1p_initial',  'mmol m-3',               'Initial PO4 concentration', default = 4.5_rk)
      if (self%ben_mod==0) then
            call self%get_parameter(self%Fsed_K1p,'Fsed_K1p','mmol P m-2 d-1','Maximum sediment PO4 flux at 20C', default = 3.5_rk)

            call self%get_parameter(self%theta_sed_K1p,'theta_sed_K1p','', 'Arrenhius temperature multiplier for sediment PO4', default = 1.05_rk)
            call self%get_parameter(self%rate,'rate','d-1', 'rate of P desorption')
      else if  (self%ben_mod==1) then
            call self%get_parameter(self%Kpo4p,'Kpo4p','m3/g', 'partition coefficient') !HP in Ji et al, 2008 range is from 0.01 to 0.1 m3/g   
      else if  (self%ben_mod==2) then
            call self%get_parameter(self%Kadsratio,'Kadsratio','l/mg', 'Ratio of adsoprton and desorption rate coefficents for phosphorus', default = 0.7_rk) !HP:Taken from documentation rather than code (1.05)
            call self%get_parameter(self%Qmax,'Qmax','mg P/mg SS', 'Maximum adsorption capacity of phosphorus', default = 0.0051_rk)  ! HP:Documentation says 0.004-0.006, value from Chao et al., 2010, orginial code had 1.05         
     end if
               
      if (self%ben_mod>=1) call self%get_parameter(self%ben_pm_conc, 'ben_pm_conc', 'g/m^3','particulate matter in sediment')
      
      call self%get_parameter(self%use_benthos,'use_benthos','', '', default = .false.)
      call self%get_parameter(self%ben_use_oxy,'ben_use_oxy','', '')
      
      if (self%ben_use_oxy)  call self%get_parameter(self%Ksed_K1p,'Ksed_K1p','mmol O2 m-3', 'half saturation oxygen concentration controlling sediment PO4 flux', default = 30.0_rk)  !Hp documentation says 20-100
      call self%get_parameter(self%ben_use_ersemsed,'ben_use_ersemsed','', '') 

      call self%add_constituent('p',1.e-12_rk,   1e-12_rk)
	  
      ! Register links to nutrient and oxygen pools.
      call self%register_state_dependency(self%id_K1p, 'K1p', 'mmol P/m^2','benthic phosphate in aerobic layer')
     ! call self%register_state_dependency(self%id_K1p2, 'K1p2', 'mmol P/m^2','benthic phosphate in anaerobic layer')
   
      call self%register_state_dependency(self%id_G2o,'G2o','mmol O_2/m^2','benthic oxygen')
     ! call self%register_state_dependency(self%id_G2o2,'G2o2','mmol O_2/m^2',  'benthic oxygen in 2nd layer')
      
      call self%register_state_dependency(self%id_benTA,'benTA','mEq/m^2','benthic alkalinity in aerobic layer')
         
      call self%register_dependency(self%id_D1m,depth_of_bottom_interface_of_layer_1)
      call self%register_dependency(self%id_poro,sediment_porosity)
    !  call self%register_dependency(self%id_layer2_thickness,'layer2_thickness','m','thickness of 2nd layer')

      
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)

      ! Register environmental dependencies (temperature, pH)
      call self%register_dependency(self%id_ETW,standard_variables%temperature)


      call self%register_diagnostic_variable(self%id_fsed_K1p,'fsed_K1p','mmol P/m**2/d',  ' release of adsorbed P to dissolved phosphate  in aerobic layer',  source=source_do_bottom)
     ! call self%register_diagnostic_variable(self%id_sed_K1p_l2,'sed_K1p_l2','mmol P/m**2/d', &
      !                                   'benthic adsorbed to dissolved phosphate flux in layer 2',  source=source_do_bottom)  
      call self%register_diagnostic_variable(self%id_oxy_m3,'oxy_m3','mmol O/m**3',  'oxygen concentration (m-3) in oxic layer',  source=source_do_bottom)   
       
       

                                                    

   end subroutine initialize


   
   subroutine do_bottom(self,_ARGUMENTS_DO_BOTTOM_)   
      class (type_ersem_benthic_P_adsorption), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      
      !-------------------------------------------------------------------------------
      ! Calculate pelagic bottom fluxes and benthic sink and source terms of AED phosphorus.
      ! Everything in units per surface area (not volume!) per time.
      !-------------------------------------------------------------------------------

          real(rk) :: ETW
          real(rk) :: K1p,K1p2, oxy, oxy_l2, oxy_m3, oxy_l2_m3 
          real(rk) :: K1p_flux,K1p_flux_l2,  sed_K1p, sed_ads_p,  ben_pm_conc !Fsed_K1p, Fsed_K1p_l2,, sed_ads_p_l2,
          real(rk) ::  D1m, temp, pH,O2_P_flux,  po4_ads, po4tot  !layer2_thickness, 
          real(rk)::    buffer, ben_pm_conc_mg,PO4_ads_Chao, f_pH, K,PO4dis_chao, Qm
	  real(rk)::   buffer_O2,PO4_ads_Chao_O2, O2_fac, PO4_ads_Chao_m3, PO4_tot_m3, poro
          
          if (self%use_benthos) then 

              ! Enter spatial loops (if any)
              _HORIZONTAL_LOOP_BEGIN_
      
              ! Retrieve current environmental conditions for the bottom pelagic layer.
              _GET_(self%id_ETW,temp)  ! local temperature

              ! Retrieve current (local) state variable values.
               _GET_HORIZONTAL_(self%id_K1p,K1p) ! phosphorus in aerobic layer    !HP: not sure if this should be pelagic or benthic phosphate
              !_GET_HORIZONTAL_(self%id_K1p2,K1p2) ! phosphorus in anaerobic layer  !HP: not sure if this should be pelagic or benthic phosphate
           
              !Get layer 1 and layer2 thickness
              _GET_HORIZONTAL_(self%id_D1m,D1m)   
              _GET_HORIZONTAL_(self%id_poro,poro)  
            !  _GET_HORIZONTAL_(self%id_layer2_thickness,layer2_thickness)

  
              _GET_HORIZONTAL_(self%id_p,sed_ads_p)
		  
  
		  
	      if (self%ben_mod>=1) then
                  PO4tot = K1p + sed_ads_p
	         ! PO4tot_l2 = K1p2 + sed_ads_p_l2
               !   pm_conc = ben_pm/D1m*1000 !kg m-2 to g m-3
				 
				 !             if(self%ads_use_pH) then
!                 _GET_(self%id_phx,pH) ! pH!
!
!                 if(pH > 11.) pH = 11.0_rk
!                 if(pH < 3.)  pH = 3.0_rk
!
!             ! -0.0094x2 + 0.0428x + 0.9574
!             ! (ursula.salmon@uwa.edu.au: fPH for PO4 sorption to Fe in Mine Lakes)
 !                f_pH = -0.0094_rk*pH*pH + 0.0428_rk*pH + 0.9574_rk
!             else
                  f_pH = 1._rk
!             end if
	      endif	
			  
	      if (self%ben_use_oxy) then 
		     
	          _GET_HORIZONTAL_(self%id_G2o,oxy)
                  ! _GET_HORIZONTAL_(self%id_G2o2,oxy_l2)
             
                  oxy_m3=oxy/(poro*D1m )  !mmol m-3
                  ! oxy_l2_m3=oxy_l2/layer2_thickness
          
                  !Avoid negative oxygen values
                  oxy_m3=max(0._rk, oxy_m3)

                  ! Sediment flux dependent on oxygen and temperature
                  O2_fac = self%Ksed_K1p/(self%Ksed_K1p+oxy_m3)  
	      else if (self%ben_mod==0) then
		      O2_fac=1._rk
	      else
		      O2_fac=0._rk
	      end if  
		   
	      if (self%ben_mod==0) then
		   K1p_flux = self%rate*sed_ads_p * O2_fac * (self%theta_sed_K1p**(temp-20.0))  
		!	   K1p_flux_l2 =   min (sed_ads_p_l2, sed_ads_p_l2 * O2_fac * (self%theta_sed_K1p**(temp-20.0))  
	     else if (self%ben_mod==1) then
	           PO4_ads = (self%Kpo4p*self%ben_pm_conc) / (1._rk +self%Kpo4p*self%ben_pm_conc) * PO4tot    !(m3/g*g/m3)/(self%Kpo4p*self%ben_pm_conc) * mmol/m2 
		!   PO4_ads_l2 = (self%Kpo4p*pm_conc) / (1._rk +self%Kpo4p*pm_conc) * PO4tot
		   K1p_flux= sed_ads_p-(PO4_ads*(1._rk-O2_fac))
	     else if (self%ben_mod==2) then 
		   PO4_tot_m3=PO4tot/D1m
		   
		  ! calculate particlate fraction based on quadratic solution
                   K  = self%Kadsratio*31._rk/1000._rk  ! l/mg (??) to m3/mmol P
                   Qm = self%Qmax /31._rk !mgP/mg SS to mmol P/mg SS
	           ben_pm_conc_mg= self%ben_pm_conc*1000._rk  !mg m-3
	           
                   !write (*,*) O2_fac
                   ! Chao Eq 16
                   
                   
                   buffer = SQRT(((PO4_tot_m3+(1._rk/K)-(ben_pm_conc_mg*Qm*f_pH)))**2._rk + (4._rk*f_pH*ben_pm_conc_mg*Qm/K))  
                   PO4_ads_Chao_m3  = 0.5_rk * ((PO4_tot_m3+(1._rk/K)+(ben_pm_conc_mg*Qm*f_pH))  - buffer  )
                   
                   !Convert from mmol m-3 back into mmol m-2
                   
		   PO4_ads_Chao = PO4_ads_Chao_m3*D1m	   
	     	! Check for stupid solutions
	     	
                  IF(PO4_ads_Chao > PO4tot) PO4_ads_Chao = PO4tot
                  IF(PO4_ads_Chao < 0._rk) PO4_ads_Chao = 0._rk
                  
	          K1p_flux = sed_ads_p-(PO4_ads_chao*(1._rk-O2_fac))
	     end if
		   



         _SET_BOTTOM_ODE_(self%id_K1p, K1p_flux)
        ! _SET_BOTTOM_ODE_(self%id_K1p2,K1p_flux_l2)
   
             !HP: NOT IN AED model code
         _SET_BOTTOM_ODE_(self%id_p,-K1p_flux)
      !   _SET_BOTTOM_ODE_(self%id_sed_ads_p_l2,-K1p_flux_l2)

         ! Alkalinity contributions: -1 for PO4
         _SET_BOTTOM_ODE_(self%id_benTA, -K1p_flux)
   
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_oxy_m3,oxy_m3)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fsed_K1p,K1p_flux)
        ! _SET_HORIZONTAL_DIAGNOSTIC_(self%id_sed_K1p_l2,K1p_flux_l2)
		 

         ! Leave spatial loops (if any)
         _HORIZONTAL_LOOP_END_
     else
         return
     end if
   end subroutine do_bottom

end module
