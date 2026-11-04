"""Configure-only ELPA/MKL regression fixtures; no scientific calculation."""

import pathlib
import subprocess
import tempfile
import unittest


MODULE = pathlib.Path(__file__).resolve().parents[2] / 'cmake' / 'ElpaMathCompatibility.cmake'


class ElpaMathCompatibility(unittest.TestCase):
    def configure(self, body, expect_success=True):
        with tempfile.TemporaryDirectory(prefix='abacus-elpa-policy-') as folder:
            root = pathlib.Path(folder)
            text = ('cmake_minimum_required(VERSION 3.16)\n'
                    'project(ElpaMathPolicy NONE)\n'
                    'include("%s")\n' % MODULE.as_posix())
            (root / 'CMakeLists.txt').write_text(text + body, encoding='utf-8')
            run = subprocess.run(['cmake', '-S', str(root), '-B', str(root / 'build')],
                                 capture_output=True, text=True, check=False)
            output = run.stdout + run.stderr
            if expect_success:
                self.assertEqual(run.returncode, 0, output)
            else:
                self.assertNotEqual(run.returncode, 0, output)
            return output

    def test_gnu_and_intel_mismatches_are_rejected(self):
        output = self.configure(
            'abacus_validate_elpa_openmp("gomp;pthread" "GNU" "libiomp5.so")\n', False)
        self.assertIn('ELPA links Intel OpenMP', output)
        output = self.configure(
            'abacus_validate_elpa_openmp("iomp5" "IntelLLVM" "libgomp.so.1")\n', False)
        self.assertIn('ELPA links GNU OpenMP', output)

    def test_matching_and_non_openmp_elpa_are_accepted(self):
        self.configure(
            'abacus_validate_elpa_openmp("gomp" "GNU" "libgomp.so.1")\n'
            'abacus_validate_elpa_openmp("iomp5" "Intel" "libiomp5.so")\n'
            'abacus_validate_elpa_openmp("gomp" "GNU" "liblapack.so.3")\n')

    def test_mkl_dependencies_are_replaced_not_prepended(self):
        self.configure(r'''
set(ENABLE_OPENMP OFF)
add_library(ELPA::ELPA INTERFACE IMPORTED)
set_property(TARGET ELPA::ELPA PROPERTY INTERFACE_LINK_LIBRARIES
  "/elpa/libelpa.so;/mkl/libmkl_intel_lp64.so;-lmkl_sequential;mkl_core;pthread;m")
set_property(TARGET ELPA::ELPA PROPERTY INTERFACE_COMPILE_OPTIONS "-keep-option")
abacus_configure_elpa_math(ELPA::ELPA "/elpa/libelpa.so" "abacus::mkl_scalapack")
get_target_property(actual ELPA::ELPA INTERFACE_LINK_LIBRARIES)
if(NOT actual STREQUAL "/elpa/libelpa.so;pthread;m;abacus::mkl_scalapack")
  message(FATAL_ERROR "Unexpected numerical closure: ${actual}")
endif()
get_target_property(options ELPA::ELPA INTERFACE_COMPILE_OPTIONS)
if(NOT options STREQUAL "-keep-option")
  message(FATAL_ERROR "ELPA compilation options were lost")
endif()
''')

    def test_non_mkl_provider_is_unchanged(self):
        self.configure(r'''
set(ENABLE_OPENMP OFF)
add_library(ELPA::ELPA INTERFACE IMPORTED)
set(expected "/elpa/libelpa.so;lapack;blas;scalapack;gfortran")
set_property(TARGET ELPA::ELPA PROPERTY INTERFACE_LINK_LIBRARIES "${expected}")
abacus_configure_elpa_math(ELPA::ELPA "/elpa/libelpa.so" "")
get_target_property(actual ELPA::ELPA INTERFACE_LINK_LIBRARIES)
if(NOT actual STREQUAL expected)
  message(FATAL_ERROR "Non-MKL dependency closure changed")
endif()
''')

    def test_ilp64_is_not_silently_replaced(self):
        output = self.configure(r'''
set(ENABLE_OPENMP OFF)
add_library(ELPA::ELPA INTERFACE IMPORTED)
set_property(TARGET ELPA::ELPA PROPERTY INTERFACE_LINK_LIBRARIES "elpa;mkl_intel_ilp64")
abacus_configure_elpa_math(ELPA::ELPA "/elpa/libelpa.so" "abacus::mkl")
''', False)
        self.assertIn('ELPA requests ILP64 MKL', output)

    def test_real_elf_dependency_check_without_loading_library(self):
        # Exercise the native inspection branch with the system's read-only
        # ELF inspector; no fake success is inferred from a string-only test.
        import shutil
        import sys
        if not sys.platform.startswith('linux') or not shutil.which('readelf'):
            self.skipTest('Requires native ELF inspection')
        executable = pathlib.Path(sys.executable).resolve().as_posix()
        self.configure('set(ENABLE_OPENMP ON)\n'
                       'set(CMAKE_SYSTEM_NAME Linux)\n'
                       'find_program(CMAKE_READELF readelf REQUIRED)\n'
                       'set(OpenMP_CXX_LIB_NAMES gomp)\n'
                       'set(CMAKE_CXX_COMPILER_ID GNU)\n'
                       'add_library(ELPA::ELPA INTERFACE IMPORTED)\n'
                       'abacus_configure_elpa_math(ELPA::ELPA "%s" "")\n' % executable)


if __name__ == '__main__':
    unittest.main()
