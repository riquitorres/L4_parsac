#include "fabm_driver.h"

module ersem_light_erie

   use fabm_types
   use ersem_shared

   implicit none

   private

   type,extends(type_base_model),public :: type_ersem_light_erie
      ! Identifiers for diagnostic variables
      type (type_diagnostic_variable_id)   :: id_EIR, id_parEIR, id_xEPS,id_Attchl
      type (type_dependency_id)            :: id_dz, id_xEPSp, id_ESS, id_iopABSp
      type (type_state_variable_id)            :: id_tssext
      type (type_horizontal_dependency_id) :: id_I_0

      ! Parameters
      real(rk) :: EPSESSX,EPS0X,pEIR_eowX
      logical :: use_external_tss
   contains
!     Model procedures
      procedure :: initialize
      procedure :: get_light
   end type type_ersem_light_erie

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_light_erie),intent(inout),target :: self
      integer,                     intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
!EOP
!-----------------------------------------------------------------------
!BOC
      call self%get_parameter(self%EPS0X,    'EPS0r',   '1/m',   'background shortwave attenuation', default=4.E-2_rk)
      call self%get_parameter(self%EPSESSX,  'EPSESS',  'm^2/mg','specific shortwave attenuation of SPM', default=4.E-5_rk)
      call self%get_parameter(self%pEIR_eowX,'pEIR_eow','-',     'photosynthetically active fraction of shortwave radiation', default=.5_rk)
      call self%get_parameter(self%use_external_tss,'use_external_tss','', '', default = .false.)


      ! Register diagnostic variables
      call self%register_diagnostic_variable(self%id_EIR,'EIR','W/m^2','shortwave radiation', &
              standard_variable=standard_variables%downwelling_shortwave_flux,source=source_do_column)
      call self%register_diagnostic_variable(self%id_parEIR,'parEIR','W/m^2','photosynthetically active radiation', &
              standard_variable=standard_variables%downwelling_photosynthetic_radiative_flux,source=source_do_column)
      call self%register_diagnostic_variable(self%id_xEPS,'xEPS','1/m','attenuation coefficient of shortwave flux', &
              source=source_do_column)
      call self%register_diagnostic_variable(self%id_Attchl,'AttChl','1/m','attenuation coefficient of shortwave flux due to chlorophyl', &
              source=source_do_column)

      ! Register environmental dependencies (temperature, shortwave radiation)
      call self%register_dependency(self%id_I_0,standard_variables%surface_downwelling_shortwave_flux)
      call self%register_dependency(self%id_dz, standard_variables%cell_thickness)
      call self%register_dependency(self%id_xEPSp,standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux)
      if (self%use_external_tss) then 
           call self%register_state_dependency(self%id_tssext,'tssext', 'mg/l','suspended sediment') !Need to double check units
      else
         call self%register_dependency(self%id_ESS,standard_variables%mass_concentration_of_suspended_matter)
      endif 
!	  CALL self%register_dependency(self%id_ESS,standard_variables%mass_concentration_of_suspended_matter)
      call self%register_dependency(self%id_iopABSp,particulate_organic_absorption_coefficient) ! to avoid changing to much of the code we are using iopABS for chl attenuation rather than absorption
   end subroutine

   subroutine get_light(self,_ARGUMENTS_VERTICAL_)
      class (type_ersem_light_erie),intent(in) :: self
      _DECLARE_ARGUMENTS_VERTICAL_

      real(rk) :: buffer,dz,xEPS,xtnc,EIR,ESS,iopABS

      _GET_HORIZONTAL_(self%id_I_0,buffer)

      buffer = max(buffer, 0.0_rk)

      _VERTICAL_LOOP_BEGIN_
         _GET_(self%id_dz,dz)     ! Layer height (m)
         _GET_(self%id_xEPSp,xEPS) ! Extinction coefficient of shortwave radiation, due to particulate organic material (m-1)
         if (self%use_external_tss) then 
           _GET_(self%id_tssext,ESS)    ! FABM local total susp solids
         else
           _GET_(self%id_ESS,ESS)    ! model host local total susp solids
         endif 
         _GET_(self%id_iopABSp,iopABS) ! attenuation coefficient of shortwave radiation, due to chl in particulate organic material (m-1)
         xEPS = iopABS+ xEPS + self%EPS0X + self%EPSESSX*ESS
         ! protect against negative xEPS as values come from experimental fit to observations from Aslip et al 2024
         xEPS = max(xEPS,0.0000001_rk)
         xtnc = xEPS*dz
         EIR = buffer/xtnc*(1.0_rk-exp(-xtnc))  ! Note: this computes the vertical average, not the value at the layer centre.
         buffer = buffer*exp(-xtnc)
         _SET_DIAGNOSTIC_(self%id_EIR,EIR)                     ! Local shortwave radiation
         _SET_DIAGNOSTIC_(self%id_parEIR,EIR*self%pEIR_eowX)   ! Local photosynthetically active radiation
         _SET_DIAGNOSTIC_(self%id_xEPS,xEPS)                   ! Vertical attenuation of shortwave radiation due to POM and DOC
         _SET_DIAGNOSTIC_(self%id_Attchl,iopABS)               ! Vertical attenuation of shortwave radiation due to chl
      _VERTICAL_LOOP_END_

   end subroutine get_light

end module
