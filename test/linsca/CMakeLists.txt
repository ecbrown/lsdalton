add_lsdalton_test(NAME linsca_counterpoise                     )
add_lsdalton_test(NAME linsca_energy_Si                        )
add_lsdalton_test(
  NAME
    linsca_energy_restart
  LABELS
    "ContinuousIntegration;restart"
  PARAM
    "-restart -D linsca_energy_restart"
  )
add_lsdalton_test(NAME linsca_VanLenthe                        )
add_lsdalton_test(NAME linsca_emsl                             )
add_lsdalton_test(NAME linsca_las                              )
add_lsdalton_test(NAME linsca_dft_energy                       )
add_lsdalton_test(NAME linsca_rhf_stability                    )
# TODO Uncomment or remove
#add_lsdalton_test(linsca_direct_dens                      )
add_lsdalton_test(NAME linsca_arh_davidson                     )
add_lsdalton_test(NAME linsca_arh_ls_davidson                  )
add_lsdalton_test(NAME linsca_trilevel_2nd_local               )
add_lsdalton_test(NAME linsca_trilevel_2nd_all                 )
add_lsdalton_test(NAME lsdalton_dft_ssfgrid                    )
add_lsdalton_test(NAME PipekMezeyMulliken LABELS "OrbLoc")
add_lsdalton_test(NAME linsca_lcm_nongc   LABELS "OrbLoc")
add_lsdalton_test(NAME test_soeo                               )
add_lsdalton_test(NAME linsca_unrest_energy                    )
add_lsdalton_test(NAME linsca_unrest_dft_energy                )
add_lsdalton_test(NAME linsca_uhf_stability                    )

add_lsdalton_runtest(NAME linsca_energy            LABELS "ContinuousIntegration")
add_lsdalton_runtest_v1(NAME linsca_symtest           LABELS "ContinuousIntegration")
add_lsdalton_runtest_v1(NAME linsca_pfm               LABELS "OrbLoc")
add_lsdalton_runtest_v1(NAME PipekMezeyLowdin         LABELS "OrbLoc")
add_lsdalton_runtest_v1(NAME linsca_mwpurifyatomstart )
add_lsdalton_runtest_v1(NAME linsca_mwpurify          )
add_lsdalton_runtest_v1(NAME linsca_admm1             )
add_lsdalton_runtest_v1(NAME linsca_admm_basopt       )
add_lsdalton_runtest_v1(NAME linsca_arh               )
add_lsdalton_runtest_v1(NAME linsca_atoms             )
add_lsdalton_runtest_v1(NAME linsca_lindep            )
add_lsdalton_runtest_v1(NAME linsca_unrest_trilevel   )

# Conditionally available tests
#Special case for pbe and pbe0 due to a ~e-5 discreapancy between Pawel Salek's
#PSFUN code and XCFUN. XCFUN pbe version is correct, and PSFUN is only slightly
#wrong
if(ENABEL_XCFUN)
  add_lsdalton_runtest_v1(NAME linsca_trilevel               LABELS "ContinuousIntegration")
else()
  add_lsdalton_runtest_v1(NAME linsca_trilevel_psfun)
endif()

if(ENABLE_RSP)
  add_lsdalton_runtest_v1(NAME linsca_admm       LABELS "lsresponse")
  add_lsdalton_runtest_v1(NAME linsca_admm_rapid LABELS "lsresponse;essential;ContinuousIntegration")
  add_lsdalton_runtest_v1(NAME linsca_admm_df    LABELS "lsresponse")
  add_lsdalton_runtest_v1(NAME linsca_admm2     )
  add_lsdalton_runtest_v1(NAME linsca_admmQ     )
  add_lsdalton_runtest_v1(NAME linsca_admmP     )
  add_lsdalton_runtest_v1(NAME linsca_admmS     )
  add_lsdalton_runtest_v1(NAME linsca_admmS-KT3X)
endif()
