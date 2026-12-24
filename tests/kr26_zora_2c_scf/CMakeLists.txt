if(ENABLE_MPI)
    set(_kr26_zora_2c_scf_launcher "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
endif()

add_integration_test(
  NAME "Kr26_ZORA_2C_SCF"
  LABELS "mrchem;Kr;scf;energy;zora;spinor;medium"
  COST 200
  LAUNCH_AGENT ${_kr26_zora_2c_scf_launcher}
  )
