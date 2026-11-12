cmake_minimum_required(VERSION 3.16)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(abacus_mkl_interface_test LANGUAGES CXX)
  enable_testing()
  set(ENABLE_MPI ON)
  set(ENABLE_OPENMP OFF)
  list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../../../../cmake/modules")
  find_package(MPI REQUIRED)
  find_package(MKL REQUIRED)
  string(TOLOWER "${MKL_INTERFACE}" _abacus_mkl_interface)
  add_library(mkl_interface_adapters INTERFACE)
  if(_abacus_mkl_interface STREQUAL "ilp64")
    target_sources(mkl_interface_adapters INTERFACE
      ../ilp64_blas_connector.cpp ../ilp64_lapack_connector.cpp
      ../ilp64_blacs_connector.cpp ../ilp64_scalapack_connector.cpp)
    target_compile_definitions(mkl_interface_adapters INTERFACE MKL_ILP64)
  endif()
  target_include_directories(mkl_interface_adapters INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/../../..")
  target_link_libraries(mkl_interface_adapters INTERFACE abacus::mkl_scalapack MPI::MPI_CXX)
else()
  add_library(mkl_interface_adapters INTERFACE)
  target_link_libraries(mkl_interface_adapters INTERFACE base parameter abacus::linalg_libs MPI::MPI_CXX)
endif()

add_executable(MODULE_BASE_mkl_integer_interface test_mkl_integer_interface.cpp)
target_compile_features(MODULE_BASE_mkl_integer_interface PRIVATE cxx_std_11)
target_compile_definitions(MODULE_BASE_mkl_integer_interface PRIVATE __MPI)
target_link_libraries(MODULE_BASE_mkl_integer_interface PRIVATE mkl_interface_adapters)
foreach(ranks IN ITEMS 1 4)
  add_test(NAME MODULE_BASE_mkl_integer_interface_${ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
      $<TARGET_FILE:MODULE_BASE_mkl_integer_interface>)
  set_tests_properties(MODULE_BASE_mkl_integer_interface_${ranks}
    PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1")
endforeach()
