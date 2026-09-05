abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
AddTest(
  TARGET MODULE_RI_EXX_SYMMETRY_rotation
  LIBS base device symmetry neighbor parameter
  SOURCES symmetry_rotation_test.cpp td_kpoint_symmetry_cache_test.cpp
          ../symmetry_rotation.cpp ../symmetry_rotation_output.cpp ../irreducible_sector.cpp ../irreducible_sector_bvk.cpp
          ../../../module_rt/td_kpoint_symmetry.cpp
          ../../../../source_basis/module_ao/parallel_orbitals.cpp
          ../../../../source_estate/module_dm/density_matrix.cpp
          ../../../../source_lcao/module_hcontainer/base_matrix.cpp
          ../../../../source_lcao/module_hcontainer/atom_pair.cpp
          ../../../../source_lcao/module_hcontainer/hcontainer.cpp

)

# The cache fixture exercises the LibRI-backed sHG restoration implementation.
# Keep the feature explicit because this target is also useful in configurations
# where optional definitions are stripped from unit-test executables.
target_compile_definitions(MODULE_RI_EXX_SYMMETRY_rotation PRIVATE __EXX)
