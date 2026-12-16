abacus_disable_feature_definitions(__MLALGO)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__ROCM)

install(DIRECTORY support DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

AddTest(
  TARGET MODULE_ESTATE_dm_constructor_test
  LIBS parameter  base device symmetry
  SOURCES test_dm_constructor.cpp ../density_matrix.cpp ../dmr_gamma.cpp ../dmr_init.cpp ../dm_setter.cpp ../dm_getter.cpp tmp_mocks.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
  ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/klist.cpp ${ABACUS_SOURCE_DIR}/source_cell/klist_io.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/reciprocal_grid.cpp
)

AddTest(
  TARGET MODULE_ESTATE_dm_init_test
  LIBS parameter  base device symmetry
  SOURCES test_dm_r_init.cpp ../density_matrix.cpp ../dmr_gamma.cpp ../dmr_init.cpp ../dm_setter.cpp ../dm_getter.cpp tmp_mocks.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
  ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/klist.cpp ${ABACUS_SOURCE_DIR}/source_cell/klist_io.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/reciprocal_grid.cpp
)

AddTest(
  TARGET MODULE_ESTATE_dm_cal_DMR_test
  LIBS parameter  base device symmetry psi
  SOURCES test_cal_dm_r.cpp ../density_matrix.cpp ../dmr_gamma.cpp ../dmr_init.cpp ../dm_setter.cpp ../dm_getter.cpp ../dm_tools.cpp ../dmr_k.cpp ../dmr_td.cpp ../dmr_full.cpp tmp_mocks.cpp
  test_unitary_dmr_workspace.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/test/test_unitary_dmr_workspace.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/test/test_unitary_full_state.cpp
  ${ABACUS_SOURCE_DIR}/source_io/test/test_accepted_current_density.cpp
  ${ABACUS_SOURCE_DIR}/source_io/module_current/accepted_current_density.cpp
  ../dm_from_psi.cpp
  test_edm_tddft.cpp ../edm_tddft.cpp
  test_edm.cpp ${ABACUS_SOURCE_DIR}/source_lcao/edm.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/test/test_force_rt_overlap_kernel.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/force_rt_overlap_kernel.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/overlap_force_snapshot.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/test/test_overlap_force_snapshot.cpp
  ${ABACUS_SOURCE_DIR}/source_io/module_current/td_current_io_comm.cpp
    ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/zone_map.cpp
    ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/zone_wave.cpp
    ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/zone_current.cpp
    ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/zone_readout.cpp
    ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/zone_overlap.cpp
    ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/endpoint_overlap.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/func_folding.cpp
  test_unitary_endpoint_hamilt.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/td_folding.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/middle_hamilt.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/solve_propagation.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/occupied_lowdin.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/occupied_lowdin_parallel.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/selected_band_transfer.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/sewing_timing.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/fixed_sewing_frame.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/test/test_fixed_sewing_frame.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/unitary_full_state.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/unitary_dmr_workspace.cpp
  ${ABACUS_SOURCE_DIR}/source_lcao/module_rt/unitary_endpoint_hamilt.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
  ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/klist.cpp ${ABACUS_SOURCE_DIR}/source_cell/klist_io.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/parallel_kpoints.cpp
  ${ABACUS_SOURCE_DIR}/source_cell/reciprocal_grid.cpp
)

# Keep actual current contractions; discard unrelated orbital setup/writers,
# matching the existing focused current test target's native-kernel linkage.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND UNIX AND NOT APPLE)
  target_compile_options(MODULE_ESTATE_dm_cal_DMR_test PRIVATE -ffunction-sections -fdata-sections)
  target_link_options(MODULE_ESTATE_dm_cal_DMR_test PRIVATE -Wl,--gc-sections)
endif()

AddTest(
  TARGET MODULE_ESTATE_dm_soc_magnetization_roundtrip_test
  LIBS parameter  base device
  SOURCES test_soc_magnetization_roundtrip.cpp ../density_matrix.cpp ../dmr_gamma.cpp ../dmr_init.cpp ../dm_setter.cpp ../dm_getter.cpp ../dm_tools.cpp ../dmr_k.cpp ../dmr_td.cpp ../dmr_full.cpp tmp_mocks.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/base_matrix.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/hcontainer.cpp
  ${ABACUS_SOURCE_DIR}/source_hamilt/module_hcontainer/atom_pair.cpp
  ${ABACUS_SOURCE_DIR}/source_basis/module_ao/parallel_orbitals.cpp
)
