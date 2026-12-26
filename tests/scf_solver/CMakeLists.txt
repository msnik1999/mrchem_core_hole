target_sources(mrchem-tests
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/kain.cpp
  )

add_Catch_test(
  NAME kain
  LABELS "kain;scf_solver;short"
  )
