#!/bin/bash
module load cmake
module load abacus
CMAKE_INSTALL_PREFIX=/public/home/hlx/zya/abacus_version_manage/abacus-develop-0520/abacus-develop
CMAKE_CXX_COMPILER=icpx
MPI_CXX_COMPILER=mpiicpc
ELPA_DIR=/public/software/elpa/2021.11.002
ELPA_LIBRARY=$ELPA_DIR/lib/libelpa_openmp.so
CEREAL_INCLUDE_DIR=/public/software/cereal/1.3.2/include
Libxc_DIR=/public/software/libxc/6.2.2
LIBRI_DIR=/public/home/hlx/zya/software/LibRI
LIBCOMM_DIR=/public/software/LibComm/0.1.1

cmake -B build \
-DCMAKE_CXX_COMPILER=$CMAKE_CXX_COMPILER \
-DMPI_CXX_COMPILER=$MPI_CXX_COMPILER \
-DCMAKE_INSTALL_PREFIX=$CMAKE_INSTALL_PREFIX \
-DELPA_DIR=$ELPA_DIR \
-DELPA_LIBRARY=$ELPA_LIBRARY \
-DCEREAL_INCLUDE_DIR=$CEREAL_INCLUDE_DIR \
-DLibxc_DIR=$Libxc_DIR \
-DUSE_OPENMP=ON \
-DENABLE_LIBRI=ON \
-DGIT_SUBMODULE=OFF \
-DLIBRI_DIR=$LIBRI_DIR \
-DLIBCOMM_DIR=$LIBCOMM_DIR \
-DDEBUG_INFO=OFF \

cmake --build build/ -j 20
cmake --install build/