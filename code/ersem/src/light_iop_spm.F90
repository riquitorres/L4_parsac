#include "fabm_driver.h"

module ersem_light_iop_spm

   use fabm_types
   use ersem_shared

   implicit none

   private

   type,extends(type_base_model),public :: type_ersem_light_iop_spm
      ! Identifiers for diagnostic variables
      type (type_diagnostic_variable_id)   :: id_EIR, id_parEIR, id_xEPS, id_iopABS, id_iopBBS
      type (type_dependency_id)            :: id_dz,id_ESS, id_iopABSp, id_iopBBSp 
      type (type_horizontal_dependency_id) :: id_I_0, id_zenithA
      type (type_state_variable_id)            :: id_tssext

      ! Parameters
      real(rk) :: abESSX,a0w,b0w,pEIR_eowX, a0p, b0p
      logical :: use_external_tss
   contains
!     Model procedures
      procedure :: initialize
      procedure :: get_light
   end type type_ersem_light_iop_spm

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_light_iop_spm),intent(inout),target :: self
      integer,                     intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
!EOP
!-----------------------------------------------------------------------
!BOC
      ! Set time unit to d-1
      ! This implies that all rates (sink/source terms, vertical velocities) are given in d-1.
      self%dt = 86400._rk
      call self%get_parameter(self%a0w,    'a0w',   '1/m',   'absorption coefficient of clear water', default=.036_rk) 
      call self%get_parameter(self%b0w,    'b0w',   '1/m',   'backscatter coefficient of clear water', default=.0016_rk) 
      call self%get_parameter(self%a0p,    'a0p',   'm^2/g',   'specific shortwave absorption coefficient of suspended matter', default=.031_rk) 
      call self%get_parameter(self%b0p,    'b0p',   'm^2/g',   'specific shortwave backscatter coefficient  of suspended matter', default=.0055_rk) 
      call self%get_parameter(self%use_external_tss,'use_external_tss','', '', default = .false.)

      call self%get_parameter(self%pEIR_eowX,'pEIR_eow','-', 'photosynthetically active fraction of shortwave radiation', default=.5_rk) 

      ! Register diagnostic variables
      call self%register_diagnostic_variable(self%id_EIR,'EIR','W/m^2','shortwave radiation', &
              standard_variable=standard_variables%downwelling_shortwave_flux,source=source_do_column)
      call self%register_diagnostic_variable(self%id_parEIR,'parEIR','W/m^2','photosynthetically active radiation', &
              standard_variable=standard_variables%downwelling_photosynthetic_radiative_flux,source=source_do_column)
      call self%register_diagnostic_variable(self%id_xEPS,'xEPS','1/m','attenuation coefficient of shortwave flux', &
              source=source_do_column)
      call self%register_diagnostic_variable(self%id_iopABS,'iopABS','1/m','absorption coefficient of shortwave flux', &
              source=source_do_column)
      call self%register_diagnostic_variable(self%id_iopBBS,'iopBBS','1/m','backscatter coefficient of shortwave flux', &
              source=source_do_column)
      if (self%use_external_tss) then 
         call self%register_state_dependency(self%id_tssext,'tssext', 'mg/l','suspended sediment') !Need to double check units
      else
         call self%register_dependency(self%id_ESS,standard_variables%mass_concentration_of_suspended_matter)
      endif 
    
      ! Register environmental dependencies (temperature, shortwave radiation)
      call self%register_dependency(self%id_I_0,standard_variables%surface_downwelling_shortwave_flux)
      call self%register_dependency(self%id_dz, standard_variables%cell_thickness)
      call self%register_horizontal_dependency(self%id_zenithA, type_horizontal_standard_variable(name='zenith_angle')) 
      call self%register_dependency(self%id_iopABSp,particulate_organic_absorption_coefficient)
      call self%register_dependency(self%id_iopBBSp,particulate_organic_backscatter_coefficient)
end subroutine initialize

   
   subroutine get_light(self,_ARGUMENTS_VERTICAL_)
      class (type_ersem_light_iop_spm),intent(in) :: self
      _DECLARE_ARGUMENTS_VERTICAL_

      real(rk) :: buffer,dz,xEPS,iopABS,iopBBS,xtnc,EIR,zenithA, ESS
      real(rk),parameter :: bpk=.00022_rk

      _GET_HORIZONTAL_(self%id_I_0,buffer)
      _GET_HORIZONTAL_(self%id_zenithA,zenithA)   ! Zenith angle
      buffer = max(buffer, 0.0_rk)

      _VERTICAL_LOOP_BEGIN_
         _GET_(self%id_dz,dz)          ! Layer height (m)
         if (self%use_external_tss) then 
            _GET_(self%id_tssext,ESS)    ! FABM local total susp solids
         else
            _GET_(self%id_ESS,ESS)    ! model host local total susp solids
         endif 
         _GET_(self%id_iopABSp,iopABS) ! Absorption coefficient of shortwave radiation, due to particulate organic material (m-1)
         _GET_(self%id_iopBBSp,iopBBS) ! Backscatter coefficient of shortwave radiation, due to particulate organic material (m-1)
         iopABS = iopABS+self%a0p*ESS+self%a0w
         iopBBS = iopBBS+self%b0p*ESS+self%b0w
         xEPS = (1._rk+.005_rk*zenithA)*iopABS+4.18_rk*(1._rk-.52_rk*exp(-10.8_rk*iopABS))*iopBBS
         xtnc = xEPS*dz
         EIR = buffer/xtnc*(1.0_rk-exp(-xtnc))  ! Note: this computes the vertical average, not the value at the layer centre.
         buffer = buffer*exp(-xtnc)
         _SET_DIAGNOSTIC_(self%id_EIR,EIR)                     ! Local shortwave radiation
         _SET_DIAGNOSTIC_(self%id_parEIR,EIR*self%pEIR_eowX)   ! Local photosynthetically active radiation
         _SET_DIAGNOSTIC_(self%id_xEPS,xEPS)                   ! Vertical attenuation of shortwave radiation
         _SET_DIAGNOSTIC_(self%id_iopABS,iopABS)               ! Vertical absorption of shortwave radiation
         _SET_DIAGNOSTIC_(self%id_iopBBS,iopBBS)               ! Vertical backscattering of shortwave radiation
      _VERTICAL_LOOP_END_

   end subroutine get_light

end module
