#add_subdirectory(kernels/cuda)
if(ENABLE_LCAO)

list(APPEND objects
    biggrid_info.cpp
    big_grid.cpp
    divide_info.cpp
    gint_atom.cpp
    gint_info.cpp
    gint.cpp
    gint_vl.cpp
    gint_vl_metagga.cpp
    gint_vl_nspin4.cpp
    gint_vl_mgga_n4.cpp
    gint_rho.cpp
    traveling_grid.cpp
    traveling_density.cpp
    traveling_phase.cpp
    gint_drho.cpp
    gint_tau.cpp
    gint_fvl.cpp
    gint_fvl_meta.cpp
    gint_env_gamma.cpp
    gint_env_k.cpp
    gint_dvlocal.cpp
    localcell_info.cpp
    pauli_grid.cpp
    scalar_grid.cpp
    pauli_panel.cpp
    phi_operator.cpp
    set_ddphi.cpp
    unitcell_info.cpp
    gint_common.cpp
    gint_interface.cpp
    gint_prec_ctrl.cpp
    )
if(USE_CUDA)
  list(APPEND objects
      kernel/gint_gpu_vars.cpp
      kernel/phi_operator_gpu.cu
      kernel/phi_operator_kernel.cu
      kernel/set_const_mem.cu
      batch_biggrid.cpp
      gint_vl_gpu.cpp
      gint_rho_gpu.cpp
      gint_fvl_gpu.cpp
      gint_vl_metagga_gpu.cpp
      gint_vl_nspin4_gpu.cpp
      gint_vl_mgga_n4_gpu.cpp
      gint_tau_gpu.cpp
      gint_fvl_meta_gpu.cpp
      kernel/dgemm_vbatch.cu
  )
endif()

add_library(
    gint
    OBJECT
    ${objects}
)

# Optional, local FP64 small-matrix kernels. The default has no extra dependency.
if(ABACUS_GINT_XSMM_ROOT)
  target_compile_definitions(gint PRIVATE ABACUS_GINT_XSMM)
  target_include_directories(gint SYSTEM PRIVATE "${ABACUS_GINT_XSMM_ROOT}/include")
  target_link_libraries(gint PUBLIC "${ABACUS_GINT_XSMM_ROOT}/lib/libxsmm.a" ${CMAKE_DL_LIBS})
endif()

if(BUILD_TESTING)
  add_subdirectory(test)
endif()

if(ENABLE_COVERAGE)
  add_coverage(gint)
endif()

endif()
