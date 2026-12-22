abacus_disable_feature_definitions(__MPI)
abacus_disable_feature_definitions(__CUDA)
abacus_disable_feature_definitions(__UT_USE_CUDA)
abacus_disable_feature_definitions(__UT_USE_ROCM)
abacus_disable_feature_definitions(__ROCM)

if(ENABLE_LCAO)

AddTest(
  TARGET MODULE_LCAO_traveling_density
  LIBS parameter base device
  SOURCES test_traveling_density.cpp ../traveling_density.cpp
)

AddTest(
  TARGET MODULE_LCAO_traveling_phase
  LIBS parameter base device
  SOURCES test_traveling_phase.cpp ../traveling_phase.cpp
)

AddTest(
  TARGET MODULE_LCAO_pauli_panel_test
  LIBS parameter psi base device
  SOURCES test_pauli_panel.cpp ../pauli_panel.cpp
)
if(ABACUS_GINT_XSMM_ROOT)
  target_compile_definitions(MODULE_LCAO_pauli_panel_test PRIVATE ABACUS_GINT_XSMM)
  target_include_directories(MODULE_LCAO_pauli_panel_test SYSTEM PRIVATE "${ABACUS_GINT_XSMM_ROOT}/include")
  target_link_libraries(MODULE_LCAO_pauli_panel_test PRIVATE "${ABACUS_GINT_XSMM_ROOT}/lib/libxsmm.a" ${CMAKE_DL_LIBS})
endif()

AddTest(
  TARGET MODULE_LCAO_gint_common_test
  LIBS parameter psi base device
  SOURCES test_gint_common.cpp
    tmp_mocks.cpp
    ../gint_common.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
)

AddTest(
  TARGET MODULE_LCAO_gint_precision_test
  LIBS parameter base device
  SOURCES test_gint_precision.cpp
    tmp_mocks.cpp
)

AddTest(
  TARGET MODULE_LCAO_gint_prec_ctrl_test
  LIBS parameter base device
  SOURCES test_gint_prec_ctrl.cpp
    ../gint_prec_ctrl.cpp
)

endif()
