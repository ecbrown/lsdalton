add_library(pdpack
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/jacobi.F
    ${CMAKE_CURRENT_LIST_DIR}/eispack.F
    ${CMAKE_CURRENT_LIST_DIR}/linpack.F
    ${CMAKE_CURRENT_LIST_DIR}/cholesky.F
    ${CMAKE_CURRENT_LIST_DIR}/invroutines.F
  )

# if BLAS and/or LAPACK not found, compile own implementation
if(USE_BUILTIN_BLAS)
  target_sources(pdpack
    PUBLIC
      ${CMAKE_CURRENT_LIST_DIR}/blas_wrapper.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_dblas1.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_dblas2.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_dblas3.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_sblas.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_qblas.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_zblas.F
    )
endif()

if(USE_BUILTIN_LAPACK)
  target_sources(pdpack
    PUBLIC
      ${CMAKE_CURRENT_LIST_DIR}/gp_dlapack.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_zlapack.F
      ${CMAKE_CURRENT_LIST_DIR}/gp_zgesvd.F
    )
endif()

target_link_libraries(lsdalton
  PUBLIC
    pdpack
  )
