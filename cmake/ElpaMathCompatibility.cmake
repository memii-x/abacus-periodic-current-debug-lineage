include_guard(GLOBAL)

# Keep this string-only check separately testable without loading an external
# library or running an eigensolver. Do not hide an incompatible runtime with
# LD_PRELOAD or by changing the user's OpenMP thread count.
function(abacus_validate_elpa_openmp openmp_libraries compiler elpa_dependencies)
  set(_uses_gnu FALSE)
  set(_uses_intel FALSE)
  if(";${openmp_libraries};" MATCHES ";gomp;")
    set(_uses_gnu TRUE)
  elseif(";${openmp_libraries};" MATCHES ";iomp5;")
    set(_uses_intel TRUE)
  elseif(NOT openmp_libraries)
    if(compiler STREQUAL "GNU")
      set(_uses_gnu TRUE)
    elseif(compiler MATCHES "Intel")
      set(_uses_intel TRUE)
    endif()
  endif()
  if(_uses_gnu AND elpa_dependencies MATCHES "libiomp5")
    message(FATAL_ERROR
      "ELPA links Intel OpenMP (libiomp5), but ABACUS selects GNU OpenMP "
      "(libgomp). Use an ELPA built with the same OpenMP runtime or a matching "
      "compiler toolchain. ELPA_FORCE_omp_threads is not a coherent-build fix.")
  endif()
  if(_uses_intel AND elpa_dependencies MATCHES "libgomp")
    message(FATAL_ERROR
      "ELPA links GNU OpenMP (libgomp), but ABACUS selects Intel OpenMP "
      "(libiomp5). Rebuild ELPA or select a matching compiler toolchain.")
  endif()
endfunction()

function(abacus_configure_elpa_math target library mkl_libraries)
  get_target_property(_elpa_dependencies ${target} INTERFACE_LINK_LIBRARIES)
  if(NOT _elpa_dependencies)
    set(_elpa_dependencies "")
  endif()
  if(mkl_libraries)
    set(_elpa_links)
    foreach(_dependency IN LISTS _elpa_dependencies)
      get_filename_component(_name "${_dependency}" NAME)
      if(_name MATCHES "^(lib|-l)?mkl_.*ilp64")
        message(FATAL_ERROR "ELPA requests ILP64 MKL; ABACUS requires LP64.")
      endif()
      # ELPA pkg-config may inject a different Fortran interface or sequential
      # MKL before ABACUS's selected threaded backend. Use exactly one provider
      # closure. Keep non-MKL dependencies, includes and compile/link options.
      if(NOT _name MATCHES "^(lib|-l)?mkl_")
        list(APPEND _elpa_links "${_dependency}")
      endif()
    endforeach()
    list(APPEND _elpa_links ${mkl_libraries})
    set_property(TARGET ${target} PROPERTY INTERFACE_LINK_LIBRARIES "${_elpa_links}")
    message(STATUS "ELPA uses ABACUS's selected MKL link closure: ${mkl_libraries}")
  endif()

  if(NOT ENABLE_OPENMP)
    return()
  endif()
  set(_runtime_evidence "${_elpa_dependencies}")
  # Inspect ELPA's direct ELF dependencies without executing it. These are
  # indirect dependencies of ABACUS and can be absent from the .pc file.
  # This is not a recursive audit of every third-party DSO. Other platforms retain their
  # existing package behavior; do not assume their library format is ELF.
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT CMAKE_CROSSCOMPILING)
    if(CMAKE_READELF AND EXISTS "${library}")
      execute_process(COMMAND "${CMAKE_READELF}" -d "${library}"
        RESULT_VARIABLE _elf_status OUTPUT_VARIABLE _elf_dynamic
        ERROR_VARIABLE _elf_error)
      if(NOT _elf_status EQUAL 0)
        message(FATAL_ERROR "Cannot inspect ELPA runtime dependencies: ${_elf_error}")
      endif()
      string(APPEND _runtime_evidence "\n${_elf_dynamic}")
    else()
      message(WARNING "ELPA OpenMP dependencies could not be inspected; verify the external toolchain.")
    endif()
  endif()
  abacus_validate_elpa_openmp("${OpenMP_CXX_LIB_NAMES}" "${CMAKE_CXX_COMPILER_ID}"
                              "${_runtime_evidence}")
endfunction()
