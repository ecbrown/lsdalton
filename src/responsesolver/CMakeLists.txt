add_library(responsesolver
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/rsp_cmplx_sym.F90
    ${CMAKE_CURRENT_LIST_DIR}/rsp_cmplx_sym_new.F90
    ${CMAKE_CURRENT_LIST_DIR}/rsp_complex.F90
    ${CMAKE_CURRENT_LIST_DIR}/rsp_solver.F90
    ${CMAKE_CURRENT_LIST_DIR}/rsp_std_sym.F90
  )

target_compile_options(responsesolver
  PRIVATE
  "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(responsesolver
  PUBLIC
    SolverUtilities
  )

target_link_libraries(lsdalton
  PUBLIC
    responsesolver
  )
