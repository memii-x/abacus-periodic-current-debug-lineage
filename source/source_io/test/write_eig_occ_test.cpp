#include "source_base/global_variable.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <streambuf>
#include <sstream>
#ifdef __MPI
#include "source_base/parallel_global.h"
#include "source_cell/parallel_kpoints.h"
#include "mpi.h"
#endif
#include "../module_energy/write_eig_occ.h"
#include "for_testing_klist.h"

/************************************************
 *  unit test of write_eig_occ
 ***********************************************/

/**
 * - Tested Functions:
 *   - write_eig_occ()
 *     - print out electronic eigen energies and
 *     - occupation
 */

class IstateInfoTest : public ::testing::Test
{
  protected:
    K_Vectors* kv = nullptr;
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    void initialize_pools()
    {
        GlobalV::KPAR = 1;
        const int bndpar = 1;
        Parallel_Global::init_pools(GlobalV::NPROC,
                                GlobalV::MY_RANK,
                                bndpar,
                                GlobalV::KPAR,
                                GlobalV::NPROC_IN_BNDGROUP,
                                GlobalV::RANK_IN_BPGROUP,
                                GlobalV::MY_BNDGROUP,
                                GlobalV::NPROC_IN_POOL,
                                GlobalV::RANK_IN_POOL,
                                GlobalV::MY_POOL);

    }
    int initialize_kpoints(const int count, const int nspin)
    {
        initialize_pools();
        kv->set_nkstot(count);
        int nkstot = kv->get_nkstot();
        kv->para_k.kinfo(nkstot, GlobalV::KPAR, GlobalV::MY_POOL, GlobalV::RANK_IN_POOL,
                        GlobalV::NPROC_IN_POOL, nspin);
        kv->set_nks(kv->para_k.nks_pool[GlobalV::MY_POOL]);
        return nkstot;
    }
    void SetUp()
    {
        kv = new K_Vectors;
    }
    void TearDown()
    {
        delete kv;
    }
};

TEST_F(IstateInfoTest, OutIstateInfoS1)
{
    // Global variables
    const int nbands = 4;
    const int nspin = 1;
    const std::string out_dir = "./";
    const int nkstot_init = 10;
    int nkstot = initialize_kpoints(nkstot_init, nspin);

    // The number of plane waves for each k point
    kv->ngk.resize(nkstot);
    kv->ik2iktot.resize(nkstot);
    for(int i=0; i<nkstot; ++i)
    {
        kv->ngk[i]=299;
        kv->ik2iktot[i]=i;
    }

    // Initialize the number of bands
    ekb.create(kv->get_nks(), nbands);
    wg.create(kv->get_nks(), nbands);

    // fill the eigenvalues
    ekb.fill_out(0.15);
    
    // fill the weights
    wg.fill_out(0.0);

    // setup coordinates of k-points
    kv->kvec_c.resize(kv->get_nkstot());
    int i = 0;
    for (auto& kd: kv->kvec_c)
    {
        kd.set(0.01 * i, 0.01 * i, 0.01 * i);
        ++i;
    }
   
    {
        std::ofstream stale_file("eig_occ.txt");
        stale_file << "stale calculation" << std::endl;
    }

    // A new calculation truncates stale output, then later ionic steps append.
    ModuleIO::write_eig_file(ekb, wg, *kv, nbands, nspin, out_dir, 0);
    ModuleIO::write_eig_file(ekb, wg, *kv, nbands, nspin, out_dir, 1);

    // check the output files
    std::ifstream ifs;
    ifs.open("eig_occ.txt");
    std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_THAT(str, testing::HasSubstr("Electronic state energy (eV) and occupations"));
    EXPECT_THAT(str, testing::HasSubstr("spin=1 k-point=1/10 Cartesian=0.0000000 0.0000000 0.0000000 (299 plane wave)"));
    EXPECT_THAT(str, testing::HasSubstr("1 2.040854700000000 0.000000000000000"));
    EXPECT_THAT(str, testing::Not(testing::HasSubstr("stale calculation")));
    EXPECT_THAT(str, testing::HasSubstr("1     # ionic step"));
    EXPECT_THAT(str, testing::HasSubstr("2     # ionic step"));
    ifs.close();

    remove("eig_occ.txt");
}

TEST_F(IstateInfoTest, WriteEigFileMatchesCompleteGoldenBytes)
{
    const int nbands = 2;
    const int nspin = 1;
    const std::string out_dir = "./";
    initialize_kpoints(1, nspin);
    const int local_nks = kv->get_nks();
    kv->ngk = {7};
    kv->ik2iktot = {0};
    kv->kvec_c.resize(1);
    kv->kvec_c[0].set(0.0, 0.0, 0.0);
    ekb.create(local_nks, nbands);
    wg.create(local_nks, nbands);
    ekb.fill_out(0.0);
    wg.fill_out(0.0);
    wg(0, 1) = 0.5;
    ModuleIO::write_eig_file(ekb, wg, *kv, nbands, nspin, out_dir, 0);
    std::ifstream ifs("eig_occ.txt", std::ios::binary);
    const std::string actual((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    const std::string expected =
        "1     # ionic step\n"
        " Electronic state energy (eV) and occupations\n"
        " Spin number 1\n"
        " spin=1 k-point=1/1 Cartesian=0.0000000 0.0000000 0.0000000 (7 plane wave)\n"
        " 1 0.000000000000000 0.000000000000000\n"
        " 2 0.000000000000000 0.5000000000000000\n\n";
    EXPECT_EQ(actual, expected);
    ifs.close();
    if (GlobalV::MY_RANK == 0)
    {
        remove("eig_occ.txt");
    }
}

class EigFlushCounter : public std::stringbuf
{
  public:
    int flushes = 0;
    int sync() override
    {
        ++flushes;
        return std::stringbuf::sync();
    }
};

TEST_F(IstateInfoTest, WriteEigIterFlushesOnceAndKeepsGoldenBytes)
{
    const int nbands = 2;
    const int nspin = 1;
    initialize_kpoints(1, nspin);
    const int local_nks = kv->get_nks();
    kv->ik2iktot = {0};
    ekb.create(local_nks, nbands);
    wg.create(local_nks, nbands);
    ekb.fill_out(0.0);
    wg.fill_out(0.0);
    wg(0, 1) = 0.5;
    EigFlushCounter counter;
    std::ostream& stream = GlobalV::ofs_running;
    std::streambuf* previous = stream.rdbuf(&counter);
    stream.clear();
    ModuleIO::write_eig_iter(ekb, wg, *kv, nbands, nspin);
    stream.rdbuf(previous);
    const std::string expected =
        "\n PRINT #EIGENVALUES# AND #OCCUPATIONS#\n"
        " spin=1 k-point=1\n"
        "   Index   Eigenvalues(eV)       Occupations\n"
        "       1                 0                 0\n"
        "       2                 0               0.5\n\n";
    EXPECT_EQ(counter.flushes, 1);
    if (GlobalV::MY_RANK == 0)
    {
        EXPECT_EQ(counter.str(), expected);
    }
}

#ifdef __MPI
int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);

    testing::InitGoogleTest(&argc, argv);
    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &GlobalV::MY_RANK);
    int result = RUN_ALL_TESTS();

    MPI_Finalize();

    return result;
}
#endif
