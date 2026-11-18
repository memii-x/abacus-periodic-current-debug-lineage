# test_unitary_dmr_workspace.cpp is registered in source_estate/module_dm/unittests
# under MODULE_ESTATE_dm_cal_DMR_test, which supplies the production DMR chain
# and existing geometry link stubs. Do not register a duplicate target here.
set(SNAP_PSIBETA_CUDA_TEST_SOURCES)
AddTest(
  TARGET MODULE_LCAO_shg_curvature_provider_test
  LIBS parameter psi base device gint hcontainer orb neighbor cell_info
  SOURCES test_shg_curvature_provider.cpp ../../../source_base/test/mpi_test_main.cpp
    ../shg_curvature_provider.cpp ../accepted_curvature_history.cpp ../accepted_curvature_capture.cpp
    ../accepted_curvature_error.cpp ../accepted_curvature_gate.cpp ../accepted_curvature_stencil.cpp
    ../accepted_curvature_time_folding.cpp ../time_dependent_folding_jet.cpp
    ../time_dependent_folding_third.cpp ../metric_root_jet.cpp ../physical_generator_jet.cpp
    ../actual_map_defect_jet.cpp ../common_phase_stage_jet.cpp ../td_folding.cpp
    ../output_density_h_probe.cpp ../output_density_h_closure.cpp
    ../../../source_cell/magnetism.cpp
    ../../../source_hamilt/module_xc/xc_functional.cpp
    ../../../source_hamilt/module_xc/libxc_setup.cpp
)
if(ENABLE_LIBXC)
  target_link_libraries(MODULE_LCAO_shg_curvature_provider_test PRIVATE Libxc::xc)
endif()
AddTest(
  TARGET MODULE_LCAO_shg_compensation_step_test
  LIBS parameter psi base device
  SOURCES test_shg_compensation_step.cpp ../../../source_base/test/mpi_test_main.cpp
    ../shg_compensation_step.cpp ../accepted_curvature_history.cpp ../accepted_curvature_capture.cpp
    ../accepted_curvature_error.cpp ../accepted_curvature_gate.cpp ../accepted_curvature_stencil.cpp
    ../accepted_curvature_time_folding.cpp ../time_dependent_folding_jet.cpp
    ../time_dependent_folding_third.cpp ../metric_root_jet.cpp ../physical_generator_jet.cpp
    ../actual_map_defect_jet.cpp ../common_phase_stage_jet.cpp ../td_folding.cpp
    ../actual_map_defect_parallel.cpp ../actual_map_defect_step.cpp ../occupied_lowdin.cpp
    ../middle_hamilt.cpp ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_td_pot_hybrid_test
  LIBS parameter psi base device orb numerical_atomic_orbitals neighbor hcontainer cell_info symmetry container
  SOURCES test_td_pot_hybrid.cpp ../../../source_base/test/mpi_test_main.cpp
    ../../module_operator_lcao/td_pot_hybrid.cpp ../../module_operator_lcao/operator_lcao.cpp
    ../td_info.cpp ../td_folding.cpp ../../../source_hamilt/operator.cpp
    ../../center2orb.cpp ../../center2orb_orb11.cpp ../../center2orb_orb21.cpp
    ../../../source_io/module_hs/pos_op_mat.cpp ../../../source_io/module_hs/pos_op_basis.cpp
    ../../../source_io/module_hs/pos_op_calc.cpp ../../../source_io/module_hs/pos_op_writer.cpp
    ../../../source_io/module_hs/lat_r_csr.cpp ../../../source_io/module_hs/pos_op_csr.cpp
    ../../../source_cell/klist.cpp ../../../source_cell/klist_io.cpp
    ../../../source_cell/parallel_kpoints.cpp ../../../source_cell/reciprocal_grid.cpp
    ../../../source_cell/magnetism.cpp
)
target_compile_definitions(MODULE_LCAO_td_pot_hybrid_test PRIVATE
  ABACUS_CONNECTION_ORBITAL_DIR="${PROJECT_SOURCE_DIR}/tests/PP_ORB/")
# Keep production field/position/overlap construction, but discard unrelated
# potential-file writers and propagation entrypoints rather than mock them.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(MODULE_LCAO_td_pot_hybrid_test PRIVATE -ffunction-sections -fdata-sections)
  target_link_options(MODULE_LCAO_td_pot_hybrid_test PRIVATE -Wl,--gc-sections)
endif()
AddTest(
  TARGET MODULE_LCAO_accepted_curvature_history_test
  LIBS parameter psi base device
  SOURCES test_accepted_curvature_history.cpp ../accepted_curvature_history.cpp ../accepted_curvature_capture.cpp ../accepted_curvature_error.cpp ../accepted_curvature_midpoint.cpp ../accepted_curvature_gate.cpp ../accepted_curvature_stencil.cpp ../solve_propagation.cpp
    ../accepted_curvature_time_folding.cpp ../time_dependent_folding_jet.cpp ../time_dependent_folding_third.cpp ../metric_root_jet.cpp ../physical_generator_jet.cpp ../actual_map_defect_jet.cpp ../common_phase_stage_jet.cpp ../td_folding.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_time_dependent_folding_jet_test
  LIBS parameter psi base device
  SOURCES test_time_dependent_folding_jet.cpp ../time_dependent_folding_jet.cpp ../td_folding.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_physical_generator_jet_test
  LIBS parameter base device
  SOURCES test_physical_generator_jet.cpp ../physical_generator_jet.cpp ../metric_connection.cpp ../actual_map_defect_jet.cpp
    ../common_phase_stage_jet.cpp ../actual_map_defect_step.cpp ../occupied_lowdin.cpp
)
AddTest(
  TARGET MODULE_LCAO_candidate_bs_generator_test
  LIBS parameter psi base device
  SOURCES test_candidate_bs_generator.cpp ../candidate_bs_generator.cpp
    ../fixed_ion_folding_jet.cpp ../fixed_ion_phase_jet.cpp ../time_dependent_folding_jet.cpp
    ../metric_root_jet.cpp ../physical_generator_jet.cpp ../td_folding.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_pt_affine_action_jet_test
  LIBS parameter base device
  SOURCES test_pt_affine_action_jet.cpp ../pt_affine_action_jet.cpp
)
AddTest(
  TARGET MODULE_LCAO_interaction_picture_step_test
  LIBS parameter base device
  SOURCES test_interaction_picture_step.cpp ../interaction_picture_step.cpp
)
AddTest(
  TARGET MODULE_LCAO_frozen_pt_model_test
  LIBS parameter base device
  SOURCES test_frozen_pt_model.cpp ../frozen_pt_model.cpp ../pt_affine_action_jet.cpp ../occupied_lowdin.cpp
)
AddTest(
  TARGET MODULE_LCAO_all_k_pt_midpoint_test
  LIBS parameter psi base device
  SOURCES test_all_k_pt_midpoint.cpp ../../../source_base/test/mpi_test_main.cpp
    test_frozen_gap_preconditioner.cpp ../frozen_gap_preconditioner.cpp
    ../all_k_pt_midpoint.cpp ../actual_map_defect_step.cpp ../actual_map_defect_parallel.cpp
    ../occupied_lowdin.cpp ../pt_affine_action_jet.cpp ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_common_phase_stage_jet_test
  LIBS parameter base device
  SOURCES test_common_phase_stage_jet.cpp ../common_phase_stage_jet.cpp
)
AddTest(
  TARGET MODULE_LCAO_fixed_ion_folding_jet_test
  LIBS parameter psi base device
  SOURCES test_fixed_ion_folding_jet.cpp ../fixed_ion_folding_jet.cpp ../fixed_ion_phase_jet.cpp ../td_folding.cpp
    ../metric_root_jet.cpp ../actual_map_defect_jet.cpp ../actual_map_defect_step.cpp ../occupied_lowdin.cpp
    ../../../source_hamilt/module_hcontainer/base_matrix.cpp
    ../../../source_hamilt/module_hcontainer/hcontainer.cpp
    ../../../source_hamilt/module_hcontainer/atom_pair.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_metric_root_jet_test
  LIBS parameter base device
  SOURCES test_metric_root_jet.cpp ../metric_root_jet.cpp ../fixed_ion_phase_jet.cpp ../actual_map_defect_jet.cpp
)
AddTest(
  TARGET MODULE_LCAO_fixed_ion_phase_jet_test
  LIBS parameter base device
  SOURCES test_fixed_ion_phase_jet.cpp ../fixed_ion_phase_jet.cpp
)
AddTest(
  TARGET MODULE_LCAO_actual_map_defect_jet_test
  LIBS parameter base device
  SOURCES test_actual_map_defect_jet.cpp ../actual_map_defect_jet.cpp ../actual_map_defect_step.cpp ../occupied_lowdin.cpp
)
AddTest(
  TARGET MODULE_LCAO_actual_map_defect_step_test
  LIBS parameter base device
  SOURCES test_actual_map_defect_step.cpp ../actual_map_defect_step.cpp ../occupied_lowdin.cpp
)
AddTest(
  TARGET MODULE_LCAO_output_density_h_closure_test
  LIBS parameter base device
  SOURCES test_output_density_h_closure.cpp ../output_density_h_closure.cpp
)
AddTest(
  TARGET MODULE_LCAO_gint_vl_real_test
  LIBS parameter psi base device container gint hcontainer orb neighbor cell_info planewave xc_ symmetry numerical_atomic_orbitals dftu surchem
  SOURCES test_gint_vl.cpp ../../../source_base/test/mpi_test_main.cpp
    ../../../source_cell/magnetism.cpp
    ../output_density_h_probe.cpp ../output_density_h_closure.cpp ../accepted_curvature_error.cpp
    ../shg_compensation_runtime.cpp ../shg_curvature_provider.cpp ../shg_compensation_step.cpp
    ../accepted_curvature_history.cpp ../accepted_curvature_capture.cpp
    ../accepted_curvature_gate.cpp ../accepted_curvature_stencil.cpp
    ../accepted_curvature_time_folding.cpp ../time_dependent_folding_jet.cpp
    ../time_dependent_folding_third.cpp ../metric_root_jet.cpp ../physical_generator_jet.cpp
    ../actual_map_defect_jet.cpp ../common_phase_stage_jet.cpp ../td_folding.cpp
    ../actual_map_defect_parallel.cpp ../actual_map_defect_step.cpp ../occupied_lowdin.cpp
    ../middle_hamilt.cpp ../candidate_density_hr_snapshot.cpp ../all_k_candidate_density.cpp
    ../all_k_candidate_density_jet.cpp
    ../all_k_candidate_dmk.cpp ../all_k_candidate_quadratic_jet.cpp
    ../hybrid_translation_phase_jet.cpp ../all_k_candidate_phase_density_jet.cpp
    ../all_k_candidate_stage.cpp ../candidate_bs_generator.cpp ../pt_affine_action_jet.cpp
    ../interaction_picture_step.cpp
    ../all_k_pt_midpoint.cpp
    ../pt_compensation_runtime.cpp
    ../frozen_pt_model.cpp
    ../frozen_gap_preconditioner.cpp
    ../../hamilt_lcao.cpp ../../hamilt_lcao_factory.cpp ../../setup_exx.cpp ../../setup_deepks.cpp
    ../../module_operator_lcao/operator_lcao.cpp ../../module_operator_lcao/overlap.cpp
    ../../module_operator_lcao/ekinetic.cpp ../../module_operator_lcao/nonlocal.cpp
    ../../module_operator_lcao/veff_lcao.cpp ../../module_operator_lcao/td_pot_hybrid.cpp
    ../../module_operator_lcao/td_ekinetic_lcao.cpp ../../module_operator_lcao/td_nonlocal_lcao.cpp
    ../../module_operator_lcao/dspin_lcao.cpp
    ../../module_deltaspin/spin_constrain.cpp ../../module_deltaspin/cal_mw.cpp
    ../../module_deltaspin/deltaspin_state.cpp ../../spar_hsr.cpp
    ../snap_psb_half_tddft.cpp ../snap_proj_half_tddft.cpp ../snap_pha_half_tddft.cpp ../radial_interpolation.cpp
    ../td_info.cpp ../../../source_hamilt/operator.cpp
    ../../center2orb.cpp ../../center2orb_orb11.cpp ../../center2orb_orb21.cpp
    ../../../source_io/module_hs/pos_op_mat.cpp ../../../source_io/module_hs/pos_op_basis.cpp
    ../../../source_io/module_hs/pos_op_calc.cpp ../../../source_io/module_hs/pos_op_writer.cpp
    ../../../source_io/module_hs/lat_r_csr.cpp ../../../source_io/module_hs/pos_op_csr.cpp
    ../../../source_cell/klist.cpp ../../../source_cell/klist_io.cpp
    ../../../source_cell/parallel_kpoints.cpp ../../../source_cell/reciprocal_grid.cpp
    ../../../source_pw/module_pwdft/stru_fac.cpp
    ../../../source_estate/module_pot/potential_new.cpp ../../../source_estate/module_pot/potential_types.cpp
    ../../../source_estate/module_pot/pot_local.cpp ../../../source_estate/module_pot/pot_xc.cpp
    ../../../source_estate/module_pot/h_tddft_pw.cpp ../../../source_estate/module_pot/td_field_manager.cpp
    ../../../source_estate/module_pot/td_field.cpp ../../../source_estate/module_pot/td_field_profiles.cpp
    ../../../source_estate/module_pot/pot_sep.cpp ../../../source_estate/module_pot/efield.cpp
    ../../../source_estate/module_pot/gatefield.cpp
    ../../../source_estate/occ_matrix.cpp
    ../fixed_ion_folding_jet.cpp ../fixed_ion_phase_jet.cpp ../selected_band_layout.cpp
    ../../../source_estate/module_pot/density_potential_snapshot.cpp
    ../../../source_estate/module_pot/density_potential_response.cpp
    ../../../source_estate/module_pot/h_hartree_pw.cpp
    ../../../source_estate/module_charge/charge.cpp
    ../../../source_estate/module_charge/chg_tools.cpp
    ../../../source_estate/module_dm/density_matrix.cpp
    ../../../source_estate/module_dm/dmr_init.cpp
    ../../../source_estate/module_dm/dmr_gamma.cpp
    ../../../source_estate/module_dm/dmr_k.cpp
    ../../../source_estate/module_dm/dmr_td.cpp
    ../../../source_estate/module_dm/dmr_full.cpp
    ../../../source_estate/module_dm/dm_tools.cpp
    ../../../source_estate/module_dm/dm_setter.cpp
    ../../../source_estate/module_dm/dm_getter.cpp
    ../../../source_estate/module_dm/dm_from_psi.cpp
    ../../rho_tau_lcao.cpp
)
if(ENABLE_LIBXC)
  target_link_libraries(MODULE_LCAO_gint_vl_real_test PRIVATE Libxc::xc)
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(MODULE_LCAO_gint_vl_real_test PRIVATE -ffunction-sections -fdata-sections)
  target_link_options(MODULE_LCAO_gint_vl_real_test PRIVATE -Wl,--gc-sections)
endif()
AddTest(
  TARGET MODULE_LCAO_actual_map_defect_parallel_test
  LIBS parameter psi base device
  SOURCES test_actual_map_defect_parallel.cpp ../actual_map_defect_parallel.cpp
    ../actual_map_defect_step.cpp ../occupied_lowdin.cpp
    ../../../source_base/test/mpi_test_main.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)
AddTest(
  TARGET MODULE_LCAO_metric_connection_test
  LIBS parameter base device
  SOURCES test_metric_connection.cpp ../metric_connection.cpp
)
AddTest(
  TARGET MODULE_LCAO_selected_band_layout_test
  LIBS parameter psi base device
  SOURCES test_selected_band_layout.cpp ../selected_band_layout.cpp
    ../../../source_base/test/mpi_test_main.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
)
AddTest(
  TARGET MODULE_LCAO_coupled_defect_step_test
  LIBS parameter base device
  SOURCES test_coupled_defect_step.cpp ../coupled_defect_step.cpp ../occupied_lowdin.cpp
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
  LIBS parameter psi base device
  SOURCES test_evolve_selected.cpp ../evolve_psi.cpp ../selected_band_layout.cpp ../middle_hamilt.cpp
    ../../../source_base/test/mpi_test_main.cpp
    ../norm_psi.cpp ../propagator.cpp ../propagator_cn2.cpp
    ../propagator_taylor.cpp ../propagator_etrs.cpp ../upsi.cpp
    ../band_energy.cpp ../solve_propagation.cpp
    ../occupied_lowdin.cpp ../occupied_lowdin_parallel.cpp
    ../actual_map_defect_parallel.cpp ../actual_map_defect_step.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)

AddTest(
  TARGET MODULE_LCAO_evolve_elec_test
  LIBS parameter psi base device container
  SOURCES test_evolve_elec.cpp ../evolve_elec.cpp ../evolve_psi.cpp ../selected_band_layout.cpp ../middle_hamilt.cpp
    ../../../source_base/test/mpi_test_main.cpp
    ../norm_psi.cpp ../propagator.cpp ../propagator_cn2.cpp
    ../propagator_taylor.cpp ../propagator_etrs.cpp ../upsi.cpp
    ../band_energy.cpp ../solve_propagation.cpp
    ../occupied_lowdin.cpp ../occupied_lowdin_parallel.cpp
    ../actual_map_defect_parallel.cpp ../actual_map_defect_step.cpp
    ../../../source_basis/module_ao/parallel_orbitals.cpp
    ../../../source_hamilt/module_hcontainer/test/tmp_mocks.cpp
)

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
  SOURCES test_real_space_hs_history.cpp ../td_folding.cpp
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
