abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
AddTest(
  TARGET MODULE_RI_hybrid_gauge_phase_test
  LIBS parameter base device
  SOURCES test_hybrid_gauge_phase.cpp ../mix_dmk_2d.cpp
)
AddTest(
  TARGET MODULE_RI_dm_mixing_test
  LIBS parameter base device
  SOURCES dm_mixing_test.cpp ../mix_dmk_2d.cpp
)
AddTest(
  TARGET MODULE_RI_ri_cv_io_test
  LIBS base device parameter
  SOURCES ri_cv_io_test.cpp
)
AddTest(
  TARGET MODULE_RI_abfs_vector3_order
  LIBS parameter
  SOURCES abfs_vec3_order_test.cpp
)
install(DIRECTORY support DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

addtest(
  TARGET MODULE_RI_invmat_ri
  LIBS parameter base device ${math_libs}
  SOURCES test_invmat_ri.cpp ../invmat_ri.cpp ../lri_cv_tools.cpp
          ../abfs_construct_pca.cpp
          ../../../source_basis/module_ao/orb_atomic_lm.cpp)
# Keep only the tensor eigensolver from the PCA translation unit in this focused test.
target_compile_options(MODULE_RI_invmat_ri PRIVATE -ffunction-sections -fdata-sections)
target_link_options(MODULE_RI_invmat_ri PRIVATE -Wl,--gc-sections)
