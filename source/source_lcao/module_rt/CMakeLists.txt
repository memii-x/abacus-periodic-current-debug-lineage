if(ENABLE_LCAO)
    list(APPEND objects
        evolve_elec.cpp
        evolve_psi.cpp
        store_hs_matrix.cpp
        occupied_lowdin.cpp
        coupled_defect_step.cpp
        metric_connection.cpp
        actual_map_defect_step.cpp
        actual_map_defect_parallel.cpp
        actual_map_defect_jet.cpp
        metric_root_jet.cpp
        fixed_ion_phase_jet.cpp
        fixed_ion_folding_jet.cpp
        common_phase_stage_jet.cpp
        physical_generator_jet.cpp
        pt_affine_action_jet.cpp
        time_dependent_folding_jet.cpp
        accepted_curvature_history.cpp
        accepted_curvature_capture.cpp
        shg_curvature_provider.cpp
        shg_compensation_step.cpp
        shg_compensation_runtime.cpp
        accepted_curvature_error.cpp
        output_density_h_closure.cpp
        output_density_h_probe.cpp
        candidate_density_hr_snapshot.cpp
        all_k_candidate_density.cpp
        all_k_candidate_density_jet.cpp
        accepted_curvature_midpoint.cpp
        accepted_curvature_gate.cpp
        accepted_curvature_stencil.cpp
        accepted_curvature_time_folding.cpp
        time_dependent_folding_third.cpp
        occupied_lowdin_parallel.cpp
        fixed_occupied_set.cpp
        unitary_full_state.cpp
        unitary_dmr_workspace.cpp
        unitary_endpoint_hamilt.cpp
        image_transport.cpp
        band_energy.cpp
        middle_hamilt.cpp
        norm_psi.cpp
        propagator.cpp
        propagator_cn2.cpp
        propagator_taylor.cpp
        propagator_etrs.cpp
        upsi.cpp
        td_info.cpp
        velocity_op.cpp
        radial_interpolation.cpp
        snap_proj_half_tddft.cpp
        snap_psb_half_tddft.cpp
        snap_pha_half_tddft.cpp
        td_folding.cpp
        solve_propagation.cpp
        boundary_fix.cpp
        td_moving_gauge.cpp
        force_rt_overlap.cpp
    )

    if(USE_CUDA)
        list(APPEND objects
            kernels/cuda/snap_psibeta_kernel.cu
            kernels/cuda/snap_psibeta_gpu.cu
            kernels/cuda/norm_psi_kernel.cu
            kernels/cuda/band_energy_kernel.cu
        )
    endif()

    add_library(
        tddft
        OBJECT
        ${objects}
    )

    if(ENABLE_COVERAGE)
    add_coverage(tddft)
    endif()

    IF (BUILD_TESTING)
        if(ENABLE_MPI)
            add_subdirectory(test)
        endif()
    endif()

endif()
