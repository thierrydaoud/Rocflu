# ppiclF and gslib (replaces libpicl/Makefile and gslib's install script).

set(PPICLF_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/core)
set(PPICLF_USER_DIR   ${CMAKE_CURRENT_SOURCE_DIR}/models)
set(GSLIB_DIR         ${CMAKE_CURRENT_SOURCE_DIR}/gslib)

# --- gslib -------------------------------------------------------------------
# The objects gslib's own Makefile puts in libgs.a, with the options ppiclF's
# install script passes (MPI, trailing underscore, pgslib_/pfgslib_ prefixes,
# user exit, no BLAS choice).
set(GSLIB_SOURCES gs sort sarray_transfer sarray_sort gs_local fail crystal
                  comm tensor fcrystal findpts findpts_local obbox poly lob_bnd
                  findpts_el_3 findpts_el_2)
list(TRANSFORM GSLIB_SOURCES PREPEND ${GSLIB_DIR}/gslib/src/)
list(TRANSFORM GSLIB_SOURCES APPEND .c)

# ppiclf_mxm.F90: the Fortran routines gslib calls (pfgslib_mxm, the exit handler).
add_library(gs STATIC ${GSLIB_SOURCES} ${PPICLF_SOURCE_DIR}/ppiclf_mxm.F90)
target_include_directories(gs PRIVATE ${GSLIB_DIR}/gslib/src)
target_compile_definitions(gs PRIVATE MPI UNDERSCORE GLOBAL_LONG_LONG
                           PREFIX=pgslib_ FPREFIX=pfgslib_ USE_USR_EXIT)
target_compile_options(gs PRIVATE $<$<COMPILE_LANGUAGE:C>:${GSLIB_C_FLAGS}>
                                  $<$<COMPILE_LANGUAGE:Fortran>:${PPICLF_Fortran_FLAGS}>)
target_link_libraries(gs PUBLIC MPI::MPI_C)

# --- ppiclF ------------------------------------------------------------------
# One module per file; CMake orders the compilation by module dependencies.
set(PPICLF_SOURCES
    ${PPICLF_SOURCE_DIR}/particle_options.F90
    ${PPICLF_SOURCE_DIR}/particle_parallel.F90
    ${PPICLF_SOURCE_DIR}/particle_bins.F90
    ${PPICLF_SOURCE_DIR}/particle_ghosts.F90
    ${PPICLF_SOURCE_DIR}/particle_overlap_grid.F90
    ${PPICLF_SOURCE_DIR}/particle_walls.F90
    ${PPICLF_SOURCE_DIR}/particle_state.F90
    ${PPICLF_USER_DIR}/particle_model_inputs.F90
    ${PPICLF_USER_DIR}/particle_model_scratch.F90
    ${PPICLF_SOURCE_DIR}/particle_globals.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_unsteady.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_data.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_slot_registry.F90
    ${PPICLF_USER_DIR}/ppiclf_user.F90
    ${PPICLF_USER_DIR}/ppiclf_user_ParticleState.F90
    ${PPICLF_USER_DIR}/ppiclf_user_subbinMap.F90
    ${PPICLF_USER_DIR}/ppiclf_user_QuasiSteady.F90
    ${PPICLF_USER_DIR}/ppiclf_user_Fluctuations.F90
    ${PPICLF_USER_DIR}/ppiclf_user_AddedMass.F90
    ${PPICLF_USER_DIR}/Added_Mass/ppiclf_user_AddedMass_functions.F90
    ${PPICLF_USER_DIR}/Added_Mass/ppiclf_user_AddedMass_subroutines.F90
    ${PPICLF_USER_DIR}/ppiclf_user_HeatTransfer.F90
    ${PPICLF_USER_DIR}/ppiclf_user_Torque.F90
    ${PPICLF_USER_DIR}/ppiclf_user_Lift.F90
    ${PPICLF_USER_DIR}/ppiclf_user_ViscousUnsteady.F90
    ${PPICLF_USER_DIR}/ppiclf_user_EvalNearestNeighbor.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_neighbor.F90
    ${PPICLF_USER_DIR}/ppiclf_user_OutputFields.F90
    ${PPICLF_USER_DIR}/ppiclf_user_Layout.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_comm.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_bincounts.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_op.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_io.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_solve.F90
    ${PPICLF_SOURCE_DIR}/ppiclf_wall.F90)

add_library(ppiclF STATIC ${PPICLF_SOURCES})
set_target_properties(ppiclF PROPERTIES
  Fortran_FORMAT FREE
  Fortran_PREPROCESS ON
  Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules/ppiclF)
target_include_directories(ppiclF PRIVATE
  ${PPICLF_USER_DIR} ${PPICLF_SOURCE_DIR} ${PPICLF_LAYOUT_DIR}
  ${GSLIB_DIR}/include)
target_compile_options(ppiclF PRIVATE ${PPICLF_Fortran_FLAGS})
target_link_libraries(ppiclF PUBLIC gs datatypes MPI::MPI_Fortran)
