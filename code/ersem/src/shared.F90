module ersem_shared

   use fabm_types
   use fabm_standard_variables

   implicit none

   public

   ! Parameter to reproduce pre-SSB-v1 ERSEM behaviour, including several obvious flaws/inconsistencies.
   logical, parameter :: legacy_ersem_compatibility = .false.

   real(rk),parameter :: CMass   = 12.011_rk
   real(rk),parameter :: NMass   = 14.0067_rk
   real(rk),parameter :: PMass   = 30.973762_rk
   real(rk),parameter :: SiMass  = 28.0855_rk
   real(rk),parameter :: OMass   = 15.999_rk
   real(rk),parameter :: FeMass  = 55.845_rk
   real(rk),parameter :: qnRPIcX = 1.26E-02_rk
   real(rk),parameter :: qpRPIcX = 7.86E-04_rk
   real(rk),parameter :: qsRPIcX = 15._rk/106._rk/CMass
   real(rk),parameter :: ZeroX   = 1e-8_rk
   real(rk),parameter :: pi=acos(-1._rk)
   real(rk),parameter :: deg2rad=pi/180._rk
! DRAMA parameters for initial split of cell carbon with protCtot = 58 and initProt = 50
   real(rk),parameter :: qCCRPIcX_drama = 0.841_rk ! from  initProt/((1+(NCopt*0.36*0.1))*(1+MCo/(1-MCo)))
   real(rk),parameter :: qmetCRPIcX_drama = 0.154_rk ! coreC*((MCm+MCo)/2)/(1-(MCm+MCo)/2)
   real(rk),parameter :: qPSappRPIcX_drama = 0.0045_rk ! ,(coreC*NCopt*0.36)*0.1
   real(rk),parameter :: qalloCRPIcX_drama = 0.00017_rk !! coreC*alloCo*2
   real(rk),parameter :: BK = 0.0000862_rk ! eV K-1                       Bolzmann constant

   !
#ifdef IRON
   logical,parameter :: use_iron = .true.
#else
   logical,parameter :: use_iron = .false.
#endif

   ! Aggregate diagnostics for e.g., carbon budgets.
   type (type_bulk_standard_variable),parameter :: total_chlorophyll = type_bulk_standard_variable(name='total_chlorophyll',units='mg/m^3',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_nitrogenase_activity = type_bulk_standard_variable(name='total_nitrogenase_activity',units='mg Nit /m^3 d-1',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_calcite_in_biota = type_bulk_standard_variable(name='total_calcite_in_biota',units='mg C/m^3',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_alloc_in_pp = type_bulk_standard_variable(name='total_alloc_in_pp',units='mg C/m^3',aggregate_variable=.true.)   
   type (type_bulk_standard_variable),parameter :: secchi_depth = type_bulk_standard_variable(name='secchi_depth',units='m')

   ! Aggregate variables for benthic bioturbation and bioirrigation (summed over all fauna).
   type (type_bulk_standard_variable),parameter :: total_bioturbation_activity = type_bulk_standard_variable(name='total_bioturbation_activity',units='mg C/m^2/d',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_bioirrigation_activity = type_bulk_standard_variable(name='total_bioirrigation_activity',units='mg C/m^2/d',aggregate_variable=.true.)

   ! Standard benthic variables used to make implicit based on matching standard names coupling possible.
   type (type_horizontal_standard_variable),parameter :: depth_of_sediment_column = type_horizontal_standard_variable(name='depth_of_sediment_column',units='m')
   type (type_horizontal_standard_variable),parameter :: diffusivity_in_sediment_layer_1 = type_horizontal_standard_variable(name='diffusivity_in_sediment_layer_1',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: diffusivity_in_sediment_layer_2 = type_horizontal_standard_variable(name='diffusivity_in_sediment_layer_2',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: diffusivity_in_sediment_layer_3 = type_horizontal_standard_variable(name='diffusivity_in_sediment_layer_3',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: particulate_diffusivity_due_to_bioturbation = type_horizontal_standard_variable(name='particulate_diffusivity_due_to_bioturbation',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: bioturbation_depth = type_horizontal_standard_variable(name='bioturbation_depth',units='m')
   type (type_horizontal_standard_variable),parameter :: sediment_porosity = type_horizontal_standard_variable(name='sediment_porosity',units='-')
   type (type_horizontal_standard_variable),parameter :: depth_of_bottom_interface_of_layer_1 = type_horizontal_standard_variable(name='depth_of_bottom_interface_of_layer_1',units='m')
   type (type_horizontal_standard_variable),parameter :: depth_of_bottom_interface_of_layer_2 = type_horizontal_standard_variable(name='depth_of_bottom_interface_of_layer_2',units='m')
   type (type_horizontal_standard_variable),parameter :: pelagic_benthic_transfer_constant = type_horizontal_standard_variable(name='pelagic_benthic_transfer_constant',units='d/m')
   type (type_horizontal_standard_variable),parameter :: sediment_erosion = type_horizontal_standard_variable(name='sediment_erosion',units='m/d')
   type (type_interior_standard_variable), parameter :: epsilon = type_interior_standard_variable(name='specific_turbulent_kinetic_energy_dissipation', units='m2/s3')
   type (type_interior_standard_variable), parameter :: specific_turbulent_kinetic_energy = type_interior_standard_variable(name='turbulent_kinetic_energy', units='m2s-2')   ! 
   type (type_bulk_standard_variable),parameter :: particulate_organic_absorption_coefficient = type_bulk_standard_variable(name='particulate_organic_absorption_coefficient',units='1/m',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: particulate_organic_backscatter_coefficient = type_bulk_standard_variable(name='particulate_organic_backscatter_coefficient',units='1/m',aggregate_variable=.true.)

   ! Gelbstoff absorption. 
   type (type_horizontal_standard_variable),parameter :: gelbstoff_absorption_from_satellite = type_horizontal_standard_variable(name='gelbstoff_absorption_from_satellite',units='1/m')

   ! Zenith angle.
   type (type_horizontal_standard_variable),parameter :: zenith_angle = type_horizontal_standard_variable(name='zenith_angle',units='degrees')

end module
