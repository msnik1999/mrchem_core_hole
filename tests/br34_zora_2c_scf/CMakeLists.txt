if(ENABLE_MPI)
    set(_br34_zora_2c_scf_launcher "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
endif()

add_integration_test(
  NAME "Br34_ZORA_2C_SCF"
  LABELS "mrchem;Br;scf;energy;zora;spinor;medium"
  COST 200
  LAUNCH_AGENT ${_br34_zora_2c_scf_launcher}
  )
