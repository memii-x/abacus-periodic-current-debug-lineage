#include "source_base/global_variable.h"

#define private public
#include "source_io/module_parameter/parameter.h"
#undef private
#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <streambuf>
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
    GlobalV::KPAR = 1;
    PARAM.input.nbands = 4;
    PARAM.sys.nbands_l = 4;
    PARAM.input.nspin = 1;
    PARAM.sys.global_out_dir = "./";
    PARAM.input.out_app_flag = false;
    remove("eig_occ.txt");

    // MPI setting
    Parallel_Global::init_pools(GlobalV::NPROC,
                                GlobalV::MY_RANK,
                                PARAM.input.bndpar,
                                GlobalV::KPAR,
                                GlobalV::NPROC_IN_BNDGROUP,
                                GlobalV::RANK_IN_BPGROUP,
                                GlobalV::MY_BNDGROUP,
                                GlobalV::NPROC_IN_POOL,
                                GlobalV::RANK_IN_POOL,
                                GlobalV::MY_POOL);

    const int nkstot_init = 10;
    kv->set_nkstot(nkstot_init);
    int nkstot = kv->get_nkstot();
    kv->para_k.kinfo(nkstot, GlobalV::KPAR, GlobalV::MY_POOL, GlobalV::RANK_IN_POOL, 
    GlobalV::NPROC_IN_POOL, PARAM.input.nspin);
    kv->set_nks(kv->para_k.nks_pool[GlobalV::MY_POOL]);

    // The number of plane waves for each k point
    kv->ngk.resize(nkstot);
    kv->ik2iktot.resize(nkstot);
    for(int i=0; i<nkstot; ++i)
    {
        kv->ngk[i]=299;
        kv->ik2iktot[i]=i;
    }

    // Initialize the number of bands
    ekb.create(kv->get_nks(), PARAM.input.nbands);
    wg.create(kv->get_nks(), PARAM.input.nbands);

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
   
    // write eigenvalues and occupations
    const int istep_in = -1;
    ModuleIO::write_eig_file(ekb, wg, *kv, istep_in);

    // Compare complete bytes, not only selected lines.  A second truncate
    // write must reproduce the first output exactly, while append must add one
    // exact copy after it.
    const auto read_eig = []() {
        std::ifstream ifs("eig_occ.txt", std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    };
    const std::string first = read_eig();
    EXPECT_THAT(first, testing::HasSubstr("Electronic state energy (eV) and occupations"));
    EXPECT_THAT(first, testing::HasSubstr("spin=1 k-point=1/10 Cartesian=0.0000000 0.0000000 0.0000000 (299 plane wave)"));
    EXPECT_THAT(first, testing::HasSubstr("1 2.040854700000000 0.000000000000000"));
    ASSERT_FALSE(first.empty());

    ModuleIO::write_eig_file(ekb, wg, *kv, istep_in);
    EXPECT_EQ(read_eig(), first);

    PARAM.input.out_app_flag = true;
    ModuleIO::write_eig_file(ekb, wg, *kv, istep_in);
    EXPECT_EQ(read_eig(), first + first);

    remove("eig_occ.txt");
}

TEST_F(IstateInfoTest, WriteEigFileMatchesCompleteGoldenBytes)
{
    GlobalV::KPAR = 1;
    PARAM.input.nbands = 2;
    PARAM.sys.nbands_l = 2;
    PARAM.input.nspin = 1;
    PARAM.sys.global_out_dir = "./";
    PARAM.input.out_app_flag = false;
    remove("eig_occ.txt");

    Parallel_Global::init_pools(GlobalV::NPROC,
                                GlobalV::MY_RANK,
                                PARAM.input.bndpar,
                                GlobalV::KPAR,
                                GlobalV::NPROC_IN_BNDGROUP,
                                GlobalV::RANK_IN_BPGROUP,
                                GlobalV::MY_BNDGROUP,
                                GlobalV::NPROC_IN_POOL,
                                GlobalV::RANK_IN_POOL,
                                GlobalV::MY_POOL);

    kv->set_nkstot(1);
    int nkstot = kv->get_nkstot();
    kv->para_k.kinfo(nkstot,
                     GlobalV::KPAR,
                     GlobalV::MY_POOL,
                     GlobalV::RANK_IN_POOL,
                     GlobalV::NPROC_IN_POOL,
                     PARAM.input.nspin);
    kv->set_nks(kv->para_k.nks_pool[GlobalV::MY_POOL]);
    kv->ngk = {7};
    kv->ik2iktot = {0};
    kv->kvec_c.resize(1);
    kv->kvec_c[0].set(0.0, 0.0, 0.0);

    ekb.create(kv->get_nks(), PARAM.input.nbands);
    wg.create(kv->get_nks(), PARAM.input.nbands);
    ekb.fill_out(0.0);
    wg.fill_out(0.0);
    wg(0, 1) = 0.5;

    ModuleIO::write_eig_file(ekb, wg, *kv, 0);

    std::ifstream ifs("eig_occ.txt", std::ios::binary);
    const std::string actual((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    const std::string expected =
        "1     # ionic step\n"
        " Electronic state energy (eV) and occupations\n"
        " Spin number 1\n"
        " spin=1 k-point=1/1 Cartesian=0.0000000 0.0000000 0.0000000 (7 plane wave)\n"
        " 1 0.000000000000000 0.000000000000000\n"
        " 2 0.000000000000000 0.5000000000000000\n"
        "\n";
    EXPECT_EQ(actual, expected);

    remove("eig_occ.txt");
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
