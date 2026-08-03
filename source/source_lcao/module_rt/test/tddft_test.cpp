#include "tddft_test.h"

#include <cstdlib>

#include <gtest/gtest.h>
#include <mpi.h>

#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

/************************************************
 *  unit test of module_rt
 ***********************************************/

int myprow, nprow, ictxt, mypcol, npcol;

void MPIInit()
{
    int myrank;
    int mysize;

    MPI_Init(NULL, NULL);
    MPI_Comm_size(MPI_COMM_WORLD, &mysize);
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);

    // Set up BLACS context and grid
    int nprocs;
    nprow = 1;
    npcol = std::getenv("ABACUS_TEST_USE_WORLD_GRID") == nullptr ? 1 : mysize;
    Cblacs_pinfo(&myrank, &mysize);
    Cblacs_get(-1, 0, &ictxt);
    char order[] = "Row";
    Cblacs_gridinit(&ictxt, order, nprow, npcol);
    Cblacs_gridinfo(ictxt, &nprow, &npcol, &myprow, &mypcol);
}

/************************************************
 *  unit test of module_rt
 ***********************************************/
int main(int argc, char** argv)
{
    MPIInit();

    int result = 0;
    testing::InitGoogleTest(&argc, argv);
    result = RUN_ALL_TESTS();

    Cblacs_gridexit(ictxt);

    MPI_Finalize();
    return 0;
}
