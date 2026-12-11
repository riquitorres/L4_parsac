# FABM institute "drama_mixo": DRAMA protist/mixoplankton models that build on ERSEM.
# Requires the ERSEM institute (with the DRAMA modules) in the same FABM build:
#   -DFABM_INSTITUTES="ersem;drama_mixo" -DFABM_ERSEM_BASE=<ersem> -DFABM_DRAMA_MIXO_BASE=<this repo>

if(NOT "ersem" IN_LIST ALL_INSTITUTES)
  message(FATAL_ERROR "drama_mixo needs the ersem institute: add ersem to FABM_INSTITUTES and set FABM_ERSEM_BASE.")
endif()

add_library(fabm_models_drama_mixo OBJECT
            drama_mixo_model_library.F90
            mixoplankton.F90
           )

# fabm_base for FABM modules/headers; fabm_models_ersem for ersem_shared,
# ersem_pelagic_base and ersem_drama_utils (and to build ERSEM first).
target_link_libraries(fabm_models_drama_mixo PRIVATE fabm_base fabm_models_ersem)
