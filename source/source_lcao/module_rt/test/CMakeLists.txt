# test_unitary_dmr_workspace.cpp is registered in source_estate/module_dm/unittests
# under MODULE_ESTATE_dm_cal_DMR_test, which supplies the production DMR chain
# and existing geometry link stubs. Do not register a duplicate target here.
set(SNAP_PSIBETA_CUDA_TEST_SOURCES)
AddTest(
  TARGET MODULE_LCAO_imag_time_hybrid_test
  LIBS base device ${math_libs}
  SOURCES test_imag_time_hybrid.cpp ../imag_time_hybrid.cpp ../imag_time_hybrid_force.cpp ../imag_time_symmetry.cpp
    ../kspace_covariant_derivative.cpp
)
set_tests_properties(MODULE_LCAO_imag_time_hybrid_test PROPERTIES
  ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME MODULE_LCAO_imag_time_hybrid_test_threaded
  COMMAND $<TARGET_FILE:MODULE_LCAO_imag_time_hybrid_test>)
set_tests_properties(MODULE_LCAO_imag_time_hybrid_test_threaded PROPERTIES
  PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
AddTest(
  TARGET MODULE_LCAO_hubbard_current_test
  SOURCES test_hubbard_current.cpp ../hubbard_current.cpp
)
AddTest(
  TARGET MODULE_LCAO_hg_merge_contract_test
  LIBS parameter base device
  SOURCES test_hg_merge_contract.cpp
    ../../../source_estate/module_pot/td_field_manager.cpp
    ../../../source_estate/module_pot/td_field_profiles.cpp
    ../hubbard_current.cpp
)
# This native-owner integration test needs the production object's complete
# link closure, but excludes the executable's main.cpp. The property is
# resolved after source/CMakeLists.txt has assembled that closure.
AddTest(
  TARGET MODULE_LCAO_response_solver_state_test
  LIBS "$<TARGET_PROPERTY:${ABACUS_BIN_NAME},LINK_LIBRARIES>"
  SOURCES test_response_solver_state.cpp
)
set_tests_properties(MODULE_LCAO_response_solver_state_test PROPERTIES
  ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME MODULE_LCAO_response_solver_state_test_parallel
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
    $<TARGET_FILE:MODULE_LCAO_response_solver_state_test>)
set_tests_properties(MODULE_LCAO_response_solver_state_test_parallel PROPERTIES
  PROCESSORS 2 TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
AddTest(
  TARGET MODULE_LCAO_response_memory_image_test
  SOURCES test_response_memory_image.cpp ../response_memory_image.cpp
)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  AddTest(
    TARGET MODULE_LCAO_response_k_branch_test
    LIBS rt
    SOURCES test_response_k_branch.cpp ../response_k_branch.cpp ../response_shared_memory.cpp ../response_memory_image.cpp
  )
  AddTest(
    TARGET MODULE_LCAO_response_shared_memory_test
    LIBS rt
    SOURCES test_response_shared_memory.cpp ../response_shared_memory.cpp ../response_memory_image.cpp
  )
endif()
AddTest(
  TARGET MODULE_LCAO_propagation_endpoint_test
  LIBS parameter psi base device
  SOURCES test_propagation_endpoint.cpp ../propagation_endpoint.cpp ../td_folding.cpp ../paired_fold.cpp
    ../paired_sweep.cpp
    ../sewing_timing.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_selected_band_transfer_test
  LIBS parameter base device
  SOURCES test_selected_band_transfer.cpp ../selected_band_transfer.cpp
)
AddTest(
  TARGET MODULE_LCAO_sewing_timing_test
  LIBS parameter base device
  SOURCES test_sewing_timing.cpp ../sewing_timing.cpp
)
add_test(NAME MODULE_LCAO_sewing_timing_test_parallel
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
    $<TARGET_FILE:MODULE_LCAO_sewing_timing_test>)
set_tests_properties(MODULE_LCAO_sewing_timing_test_parallel PROPERTIES PROCESSORS 2 TIMEOUT 60)
AddTest(
  TARGET MODULE_LCAO_scc_snapshot_test
  LIBS parameter base device
  SOURCES test_scc_snapshot.cpp ../scc_snapshot.cpp
)
if(USE_CUDA)
  list(APPEND SNAP_PSIBETA_CUDA_TEST_SOURCES
       ../kernels/cuda/snap_psibeta_kernel.cu
       ../kernels/cuda/snap_psibeta_gpu.cu)
endif()

add_library(tddft_test_lib tddft_test.cpp)
target_link_libraries(tddft_test_lib PRIVATE Threads::Threads GTest::gtest_main GTest::gmock_main)
#target_include_directories(tddft_test_lib PUBLIC $<$<COMPILE_LANGUAGE:CXX>:${GTEST_INCLUDE_DIRS}>)

AddTest(
  TARGET MODULE_LCAO_image_transport_test
  LIBS parameter base device
  SOURCES test_image_transport.cpp ../image_transport.cpp
)

AddTest(
  TARGET MODULE_LCAO_evolve_selected_test
  LIBS parameter psi base device tddft_test_lib
  SOURCES test_evolve_selected.cpp test_k_owner.cpp ../k_owner.cpp ../k_owner_dense.cpp ../resident_k.cpp ../evolve_psi.cpp ../middle_hamilt.cpp
    ../fixed_sewing_frame.cpp
    ../norm_psi.cpp ../propagator.cpp ../propagator_cn2.cpp
    ../propagator_taylor.cpp ../propagator_etrs.cpp ../upsi.cpp
    ../band_energy.cpp ../solve_propagation.cpp
    ../occupied_lowdin.cpp ../occupied_lowdin_parallel.cpp
    ../selected_band_transfer.cpp
    ../sewing_timing.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)

if(ENABLE_MPI)
  AddTest(
    TARGET MODULE_LCAO_solve_propagation_test
    LIBS parameter base device ${math_libs}
    SOURCES test_solve_propagation.cpp ../solve_propagation.cpp
      ../fixed_sewing_frame.cpp ../occupied_lowdin.cpp ../occupied_lowdin_parallel.cpp
      ../selected_band_transfer.cpp
      ../sewing_timing.cpp
      ../../../source_basis/module_ao/parallel_orbitals.cpp
  )
endif()

AddTest(
  TARGET MODULE_LCAO_fixed_occupied_set_test
  LIBS parameter base device
  SOURCES test_fixed_occupied_set.cpp ../fixed_occupied_set.cpp
)

AddTest(
  TARGET MODULE_LCAO_occupied_lowdin_test
  LIBS parameter base device
  SOURCES test_occupied_lowdin.cpp ../occupied_lowdin.cpp
)

AddTest(
  TARGET MODULE_LCAO_occupied_lowdin_parallel_test
  LIBS parameter psi base device tddft_test_lib
  SOURCES test_occupied_lowdin_parallel.cpp ../occupied_lowdin_parallel.cpp ../occupied_lowdin.cpp
    ../selected_band_transfer.cpp
    ../sewing_timing.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)

AddTest(
  TARGET MODULE_LCAO_store_hs_matrix_test
  LIBS parameter psi base device tddft_test_lib
  SOURCES test_store_hs_matrix.cpp ../store_hs_matrix.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)

AddTest(
  TARGET MODULE_LCAO_real_space_hs_history_test
  LIBS parameter psi base device
  SOURCES test_real_space_hs_history.cpp test_native_endpoint_hs.cpp ../td_folding.cpp
    ../image_transport.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)

AddTest(
  TARGET MODULE_LCAO_tddft_middle_hamilt_test
  LIBS parameter base device tddft_test_lib
  SOURCES middle_hamilt_test.cpp ../middle_hamilt.cpp 
)

AddTest(
  TARGET MODULE_LCAO_tddft_band_energy_test
  LIBS parameter base device tddft_test_lib
  SOURCES band_energy_test.cpp ../band_energy.cpp ../../../source_basis/module_ao/parallel_orbitals.cpp
)

AddTest(
  TARGET MODULE_LCAO_tddft_norm_psi_test
  LIBS parameter base device tddft_test_lib
  SOURCES norm_psi_test.cpp ../norm_psi.cpp 
)

AddTest(
  TARGET MODULE_LCAO_tddft_upsi_test
  LIBS parameter base device tddft_test_lib
  SOURCES upsi_test1.cpp upsi_test2.cpp upsi_test3.cpp ../upsi.cpp 
)

AddTest(
  TARGET MODULE_LCAO_tddft_propagator_test
  LIBS parameter base device tddft_test_lib
  SOURCES propagator_test1.cpp propagator_test2.cpp propagator_test3.cpp ../propagator.cpp ../propagator_cn2.cpp ../propagator_taylor.cpp ../propagator_etrs.cpp
)

AddTest(
  TARGET MODULE_LCAO_tddft_snap_psibeta_half_test
  LIBS parameter base device orb numerical_atomic_orbitals tddft_test_lib
  SOURCES snap_psb_half_tddft_test.cpp ../radial_interpolation.cpp ../snap_proj_half_tddft.cpp ../snap_psb_half_tddft.cpp
          ../../center2orb.cpp
          ../../center2orb_orb11.cpp
          ../../center2orb_orb21.cpp
          ../../setup_nonlocal.cpp
          ../../../source_cell/atom_spec.cpp
          ../../../source_cell/atom_pseudo.cpp
          ../../../source_cell/pseudo.cpp
          ../../../source_cell/read_pp.cpp
          ../../../source_cell/read_pp_complete.cpp
          ../../../source_cell/read_pp_upf201.cpp
          ../../../source_cell/read_pp_upf100.cpp
          ../../../source_cell/read_pp_vwr.cpp
          ../../../source_cell/read_pp_blps.cpp
          ../../../source_io/module_hs/pos_op_mat.cpp
          ../../../source_io/module_hs/pos_op_basis.cpp
          ../../../source_io/module_hs/pos_op_calc.cpp
          ../../../source_io/module_hs/pos_op_writer.cpp
          ../../../source_io/module_hs/lat_r_csr.cpp
          ../../../source_io/module_hs/pos_op_csr.cpp
          ../../../source_pw/module_pwdft/soc.cpp
          ${SNAP_PSIBETA_CUDA_TEST_SOURCES}
)

AddTest(
  TARGET MODULE_LCAO_tddft_rad_interp_test
  LIBS base device
  SOURCES rad_interp_test.cpp ../radial_interpolation.cpp
)

if(USE_CUDA)
  AddTest(
    TARGET MODULE_LCAO_tddft_rad_interp_cuda_test
    LIBS base device
    SOURCES rad_interp_cuda_test.cu ../radial_interpolation.cpp
  )
endif()

if(ENABLE_MPI)
  AddTest(
    TARGET MODULE_LCAO_md_boundary_layout
    LIBS "$<TARGET_PROPERTY:${ABACUS_BIN_NAME},LINK_LIBRARIES>"
    SOURCES test_md_boundary_layout.cpp
  )
  add_test(NAME MODULE_LCAO_md_boundary_layout_np4
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:MODULE_LCAO_md_boundary_layout> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(MODULE_LCAO_md_boundary_layout MODULE_LCAO_md_boundary_layout_np4
    PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endif()

AddTest(
  TARGET MODULE_LCAO_imag_time_symmetry_test
  LIBS base device ${math_libs}
  SOURCES test_imag_time_symmetry.cpp ../imag_time_symmetry.cpp ../kspace_covariant_derivative.cpp
    ../imag_time_hybrid.cpp ../imag_time_hybrid_force.cpp
)
set_tests_properties(MODULE_LCAO_imag_time_symmetry_test PROPERTIES
  ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")

add_test(NAME MODULE_LCAO_imag_time_symmetry_test_threaded
  COMMAND $<TARGET_FILE:MODULE_LCAO_imag_time_symmetry_test>)
set_tests_properties(MODULE_LCAO_imag_time_symmetry_test_threaded PROPERTIES
  PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")

if(ENABLE_MPI)
  AddTest(
    TARGET MODULE_LCAO_zone_math_test
    LIBS parameter psi base device ${math_libs}
    SOURCES test_zone_current.cpp ../zone_current.cpp
        ../fixed_sewing_frame.cpp
        test_zone_overlap.cpp ../zone_overlap.cpp
        test_density_predictor.cpp ../density_predictor.cpp
        test_density_secants.cpp ../trial_plan.cpp ../zone_policy.cpp
        test_zone_plane.cpp ../zone_plane.cpp
        test_zone_math.cpp ../zone_sampling.cpp ../zone_map.cpp ../zone_wave.cpp ../zone_math.cpp
      ../k_owner_dense.cpp ../occupied_lowdin.cpp
      ../../../source_hamilt/module_hcontainer/base_matrix.cpp
      ../../../source_hamilt/module_hcontainer/hcontainer.cpp
      ../../../source_hamilt/module_hcontainer/atom_pair.cpp
      ../../../source_basis/module_ao/parallel_orbitals.cpp
      ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
  )
endif()

add_executable(MODULE_LCAO_zone_sampling_test test_zone_sampling.cpp ../zone_sampling.cpp)
target_include_directories(MODULE_LCAO_zone_sampling_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
target_compile_options(MODULE_LCAO_zone_sampling_test PRIVATE -UNDEBUG)
add_test(NAME MODULE_LCAO_zone_sampling_test COMMAND MODULE_LCAO_zone_sampling_test)

add_executable(MODULE_LCAO_zone_policy_test test_zone_policy.cpp ../zone_policy.cpp)
target_include_directories(MODULE_LCAO_zone_policy_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/.. ${CMAKE_CURRENT_SOURCE_DIR}/../../..)
target_compile_options(MODULE_LCAO_zone_policy_test PRIVATE -UNDEBUG)
add_test(NAME MODULE_LCAO_zone_policy_test COMMAND MODULE_LCAO_zone_policy_test)

add_executable(MODULE_LCAO_spin_response_test test_spin_response.cpp)
target_include_directories(MODULE_LCAO_spin_response_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../..)
target_compile_options(MODULE_LCAO_spin_response_test PRIVATE -UNDEBUG -U__MPI)
add_test(NAME MODULE_LCAO_spin_response_test COMMAND MODULE_LCAO_spin_response_test)
