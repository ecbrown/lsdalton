add_lsdalton_runtest(NAME aim_wfx_export LABELS "aim")
if(ENABLE_AIM_H5 AND HDF5_FOUND)
  add_lsdalton_runtest(NAME aim_h5_export LABELS "aim")
endif()
