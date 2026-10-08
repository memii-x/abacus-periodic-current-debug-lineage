abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)

if(ENABLE_LCAO)
AddTest(
  TARGET MODULE_LCAO_unitary_covariance_diagnostics_test
  LIBS base device symmetry parameter psi ${math_libs}
  SOURCES ../module_rt/test/test_unitary_covariance_diagnostics.cpp
    ../module_rt/unitary_covariance_diagnostics.cpp
    ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
)

AddTest(
  TARGET MODULE_LCAO_endpoint_potential_diagnostics_test
  LIBS parameter base device
  SOURCES ../module_rt/test/test_endpoint_potential_diagnostics.cpp
    ../module_rt/endpoint_potential_diagnostics.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
    ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)

# Register here: module_operator_lcao/test is not traversed by the current
# consolidated LCAO build. Link production OperatorLCAO, not its test mock.
AddTest(
  TARGET MODULE_LCAO_operator_cache_test
  LIBS parameter psi base device container
  SOURCES ../module_operator_lcao/test/test_operator_lcao.cpp
    ../module_operator_lcao/operator_lcao.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/operator.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/func_folding.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/func_transfer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/output_hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/transfer.cpp
    ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/test/tmp_mocks.cpp
    ../module_rt/td_folding.cpp
)

AddTest(
  TARGET MODULE_LCAO_init_dm_from_file_test
  LIBS parameter base device symmetry
  SOURCES test_init_dm_from_file.cpp tmp_mocks.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/density_matrix.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dmr_gamma.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dmr_init.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dm_setter.cpp
    ${ABACUS_SOURCE_DIR}/source_estate/module_dm/dm_getter.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/read_hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/func_transfer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/func_folding.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/transfer.cpp
    ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp

    ${ABACUS_SOURCE_DIR}/source_io/module_dm/write_dmr.cpp
    ${ABACUS_SOURCE_DIR}/source_cell/ucell_io.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/output_hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_cell/klist.cpp ${ABACUS_SOURCE_DIR}/source_cell/klist_io.cpp
    ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
    ${ABACUS_SOURCE_DIR}/source_cell/reciprocal_grid.cpp
)

AddTest(
  TARGET MODULE_LCAO_output_hcontainer_consistency_test
  LIBS parameter base device
  SOURCES test_output_hcontainer_consistency.cpp tmp_mocks.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/read_hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/output_hcontainer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/func_transfer.cpp
    ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/transfer.cpp
    ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
    ${ABACUS_SOURCE_DIR}/source_io/module_dm/write_dmr.cpp
    ${ABACUS_SOURCE_DIR}/source_cell/ucell_io.cpp
)

AddTest(
  TARGET MODULE_LCAO_init_chg_hr_error_test
  LIBS parameter base device
  SOURCES test_init_chg_hr_error.cpp
)
endif()
