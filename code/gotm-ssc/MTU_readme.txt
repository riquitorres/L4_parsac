Read-in SSC Implementation
1. Source Code

All modified source files are included in the code/ folder.

To locate all modifications, simply search for chuyan in the source code. 

The modifications are located in the following files:

ERSEM/src/light_lakeErie.F90
GOTM/src/observations/observations.F90
GOTM/src/gotm/gotm.F90
GOTM/src/fabm/gotm_fabm.F90

2. Running the Model

I have rerun all four station simulations. The corresponding NetCDF output files and run.log files are included in their respective folders.

To run the model with the read-in SSC option, please make the following changes.

(a) fabm.yaml

Use the Lake Erie light attenuation module:

light:
  model: ersem/light_erie
  parameters:
    EPS0r: -0.03
    EPSESS: 0.09
    pEIR_eow: 0.5
    use_external_tss: false

(b) gotm.yaml
  
   - Add an SSC input section

ssc:
  method: file
  constant_value: 0.0
  file: ./station_input/WE12/Erie_ssc_2018_mgL_WE12.dat
  column: 1

   - Disable the original absorption_of_silt input

Comment out the following section:

# absorption_of_silt:
#   method: constant
#   constant_value: 0.07
#   file:
#   column: 1
#   scale_factor: 1.0
#   offset: 0.0

3. SSC input file

The SSC input file must be in units of mg/L.

