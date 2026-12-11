#include "fabm_driver.h"

module ersem_drama_allelopathy
   use fabm_types
   use ersem_shared
   use ersem_pelagic_base

   implicit none

   private

   type, extends(type_ersem_pelagic_base), public :: type_ersem_drama_allelopathy
      ! type (type_diagnostic_variable_id) :: id_decay             
       type (type_state_variable_id) :: id_DOC,id_DOP,id_DON  
       type (type_diagnostic_variable_id) :: id_AlleloPC, id_AlleloNC
      real(rk) :: XalloC_decR = 0.0_rk
      real(rk) :: AlloPC, AlloNC  
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_ersem_drama_allelopathy), intent(inout), target :: self
      integer,                   intent(in)            :: configunit
      real(rk) :: c0
      ! character(len=10) :: composition
      ! Initialize pelagic base model (this also sets the time unit to per day, instead of the default per second)
      call self%initialize_ersem_base(sedimentation=.false.)
      
      ! call self%get_parameter(composition, 'composition', '', 'elemental composition')
      ! Retrieve parameter values
      call self%get_parameter(c0,          'c0',     'mg C/m^3','background carbon concentration', default=0.0_rk)
      call self%get_parameter(self%XalloC_decR,   'XalloC_decR',  'd-1',  'decay rate of external allelopath')


      call self%register_state_dependency(self%id_DOC,'DOC','mg C/m^3',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_DOP,'DOP','mmol P/m^3','dissolved organic phosphorus')
      call self%register_state_dependency(self%id_DON,'DON','mmol N/m^3','dissolved organic nitrogen')
      
      call self%get_parameter(self%AlloPC,'AlloPC','mgP/mgC','P:C ratio in allelopath')
      call self%get_parameter(self%AlloNC,'AlloNC','mgN/mgC','N:C ratio in allelopath')
      
      call self%register_diagnostic_variable(self%id_AlleloPC,'AlleloPC','mgP/mgC','P:C ratio in allelopath')
      call self%register_diagnostic_variable(self%id_AlleloNC,'AlleloNC','mgN/mgC','N:C ratio in allelopath')

      call self%add_constituent('c',1.e-4_rk,   c0, qn=self%AlloNC/Nmass, qp= self%AlloPC/Pmass)
      ! call self%register_diagnostic_variable(self%id_xdiss, 'xdiss', 's-1', 'shear rate', standard_variable=shear_rate)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_ersem_drama_allelopathy), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: decay, XalloC

      _LOOP_BEGIN_
         _GET_(self%id_c, XalloC)

         ! First-order loss of external allelopath C to DOC, with associated
         ! N and P released using the configured elemental ratios.
         decay=0._rk
         if (XalloC > 0.0_rk) decay = XalloC * self%XalloC_decR
         _SET_ODE_(self%id_c, - decay)
         _SET_ODE_(self%id_DOC,   decay)
         _SET_ODE_(self%id_DON,   decay*self%AlloNC/Nmass)
         _SET_ODE_(self%id_DOP,   decay*self%AlloPC/Pmass)
         
         _SET_DIAGNOSTIC_(self%id_AlleloPC, self%AlloPC)
         _SET_DIAGNOSTIC_(self%id_AlleloNC, self%AlloNC)
         
      _LOOP_END_
   end subroutine

end module
