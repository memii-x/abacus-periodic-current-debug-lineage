if(ENABLE_LCAO)
    list(APPEND objects
        evolve_elec.cpp
        k_owner.cpp
        k_owner_dense.cpp
        resident_k.cpp
        zone_current.cpp
        zone_overlap.cpp
        endpoint_overlap.cpp
        zone_readout.cpp
        zone_map.cpp
        zone_sampling.cpp
        zone_math.cpp
        zone_plane.cpp
        density_predictor.cpp
        zone_wave.cpp
        zone_step.cpp
        zone_selection.cpp
        zone_policy.cpp
        trial_plan.cpp
        scalar_restart.cpp
        kspace_covariant_derivative.cpp
        imag_time_symmetry.cpp
        imag_time_lcao_symmetry.cpp
        imag_time_hybrid.cpp
        imag_time_hybrid_force.cpp
        imag_time_lcao_ao.cpp
        imag_time_native_seed.cpp
        response_solver_state.cpp
        native_endpoint_dftu.cpp
        response_k_branch.cpp
        propagation_endpoint.cpp
        paired_fold.cpp
        paired_sweep.cpp
        evolve_psi.cpp
        store_hs_matrix.cpp
        occupied_lowdin.cpp
        occupied_lowdin_parallel.cpp
        selected_band_transfer.cpp
        fixed_occupied_set.cpp
        fixed_sewing_frame.cpp
        unitary_full_state.cpp
        sewing_timing.cpp
        scc_snapshot.cpp
        overlap_force_snapshot.cpp
        unitary_dmr_workspace.cpp
        unitary_endpoint_hamilt.cpp
        image_transport.cpp
        response_memory_image.cpp
        response_shared_memory.cpp
        band_energy.cpp
        middle_hamilt.cpp
        norm_psi.cpp
        propagator.cpp
        propagator_cn2.cpp
        propagator_taylor.cpp
        propagator_etrs.cpp
        upsi.cpp
        td_info.cpp
        traveling_nonlocal.cpp
        traveling_frames.cpp
        traveling_orbitals.cpp
        velocity_op.cpp
        hubbard_current.cpp
        radial_interpolation.cpp
        snap_proj_half_tddft.cpp
        snap_psb_half_tddft.cpp
        snap_pha_half_tddft.cpp
        td_folding.cpp
        solve_propagation.cpp
        boundary_fix.cpp
        td_moving_gauge.cpp
        force_rt_overlap.cpp
        force_rt_overlap_kernel.cpp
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

    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_libraries(tddft PUBLIC rt)
    endif()

    if(ENABLE_COVERAGE)
    add_coverage(tddft)
    endif()

    IF (BUILD_TESTING)
        if(ENABLE_MPI)
            add_subdirectory(test)
        endif()
    endif()

endif()
