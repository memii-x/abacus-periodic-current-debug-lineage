abacus_disable_feature_definitions(__LCAO)
abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)
AddTest(
  TARGET MODULE_CELL_SYMMETRY_grid_compatibility
  LIBS base device
  SOURCES test_grid_compatibility.cpp ../grid_compatibility.cpp
)
AddTest(
  TARGET MODULE_CELL_SYMMETRY_field
  LIBS base device
  SOURCES test_field_symmetry.cpp ../field_symmetry.cpp
)
AddTest(
  TARGET MODULE_CELL_SYMMETRY_rotation_k
  LIBS base device symmetry parameter psi ${math_libs}
  SOURCES test_symm_rotation_k.cpp klist_test_stubs.cpp ../../parallel_kpoints.cpp
    ../../../source_lcao/module_rt/unitary_full_state.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/func_folding.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
)
AddTest(
  TARGET MODULE_CELL_SYMMETRY_analysis
  LIBS base device symmetry
  SOURCES symm_test.cpp symm_test_analysis.cpp
)
AddTest(
  TARGET MODULE_CELL_SYMMETRY_symtrz
  LIBS base device symmetry
  SOURCES symm_test.cpp symm_test_symtrz.cpp
)
AddTest(
  TARGET MODULE_CELL_SYMMETRY_rotation_spin
  LIBS parameter base ${math_libs} device
  SOURCES symm_rot_spin_test.cpp ../symm_rot_spin.cpp
)
AddTest(
  TARGET MODULE_CELL_SYMMETRY_rho_soc
  LIBS parameter base ${math_libs} device symmetry
  SOURCES symm_rho_soc_test.cpp klist_test_stubs.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/density_matrix.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dmr_gamma.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dm_tools.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dmr_k.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dmr_td.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dmr_full.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
    ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
)

AddTest(
  TARGET MODULE_CELL_SYMMETRY_static_magnetic_plan
  LIBS base device
  SOURCES test_static_magnetic_plan.cpp ../static_magnetic_plan.cpp
)

AddTest(
  TARGET MODULE_CELL_SYMMETRY_rt_field_operations
  LIBS base device symmetry parameter
  SOURCES test_rt_field_operations.cpp klist_test_stubs.cpp
)
