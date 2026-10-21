#include "../module_wf/write_wfc_nao.h"
#include "source_base/module_out/filename.h"

#include "source_io/module_parameter/parameter.h"
#include "source_base/module_out/binstream.h"
#include "source_base/global_variable.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/fs_compat.h"
#include "source_base/parallel_common.h"

#include <cstdio>
#include <iterator>
#include <sstream>

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#ifdef __MPI
#include "mpi.h"
#endif

/// @brief Friend helper to mutate PARAM private members in unit tests.
/// @details Parameter grants friend access to TestParameters so the test can
/// modify input/sys fields without `#define private public`. The class must
/// stay at global scope to match the friend declaration in parameter.h;
/// an anonymous-namespace class would not be the friend.
class TestParameters
{
  public:
    static Input_para& input() { return PARAM.input; }
    static System_para& sys() { return PARAM.sys; }
};

TEST(GenWfcLcaoFnameTest, OutType1GammaOnlyOutAppFlagTrue)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 0;
    const std::vector<int> ik2iktot = {0};
    const int nspin = 1;
    const int nkstot = 1;
    const int out_type = 1;
    const bool out_app_flag = true;
    const bool gamma_only = true;
    // if out_app_flag = true, then the 'g' label will not show up
    const int istep = 0;

	std::string result = ModuleIO::filename_output(
			directory, property, basis, ik, ik2iktot, nspin, 
			nkstot, out_type, out_app_flag, gamma_only, istep);

    // output .txt file when out_type=1
	std::string expected_output = "wf_nao.txt";

    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutType2GammaOnlyOutAppFlagFalse)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 1;
    const std::vector<int> ik2iktot = {0,1};
    const int nspin = 2;
    const int nkstot = 2;
    const int out_type = 2;
    const bool out_app_flag = false;
    const bool gamma_only = true;
    // if out_app_flag = false, then the 'g' label appears
    const int istep = 2;

	std::string result = ModuleIO::filename_output(
			directory, property, basis, ik, ik2iktot, nspin, 
			nkstot, out_type, out_app_flag, gamma_only, istep);

    // output .dat file when out_type=2
    std::string expected_output = "wfs2g3_nao.dat";
    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutTypeInvalid)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 2;
    const std::vector<int> ik2iktot = {0,1,2};
    const int nspin = 1;
    const int nkstot = 3;
    const int out_type = 3;
    const bool out_app_flag = true;
    const bool gamma_only = false;
    const int istep = 3;

    // catch the screen output
    testing::internal::CaptureStdout();

	std::string result = ModuleIO::filename_output(
			directory, property, basis, ik, ik2iktot, nspin, 
			nkstot, out_type, out_app_flag, gamma_only, istep);

    std::string output = testing::internal::GetCapturedStdout();

    // a .txt is chosen if out_type is not 1 or 2
    std::string expected_output = "wfk3_nao.txt";
    EXPECT_EQ(result, expected_output);
}

template <typename T>
void read_bin(const std::string& name, std::vector<T>& data)
{
    std::ifstream ifs(name, std::ios::binary);
    ifs.seekg(0, std::ios::beg);
    int nbands=0;
    int nbasis=0;
    if (std::is_same<T, std::complex<double>>::value)
    {
        ifs.ignore(sizeof(int));
        ifs.ignore(sizeof(double) * 3);
    }
    ifs.read(reinterpret_cast<char*>(&nbands), sizeof(int));
    ifs.read(reinterpret_cast<char*>(&nbasis), sizeof(int));
    data.resize(nbands * nbasis);

    for (int i = 0; i < nbands; i++)
    {
        ifs.ignore(sizeof(int));
        ifs.ignore(sizeof(double) * 2);
        for (int j = 0; j < nbasis; j++)
        {
            ifs.read(reinterpret_cast<char*>(&data[i * nbasis + j]), sizeof(T));
        }
    }
    ifs.close();
}

class WriteWfcLcaoTest : public testing::Test
{
  protected:
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    std::vector<ModuleBase::Vector3<double>> kvec_c;

    std::vector<double> psi_init_double;
    std::vector<std::complex<double>> psi_init_complex;
    std::vector<double> psi_local_double;
    std::vector<std::complex<double>> psi_local_complex;
    Parallel_Orbitals pv;
    int nk = 2;
    int nbands = 3;
    int nbasis = 4;
    int nbands_local = 0;
    int nbasis_local = 0;

    // mohan add 2025-05-11
    std::vector<int> ik2iktot = {0,1};
    int nkstot = 2;
    bool out_app_flag = true;

    void SetUp() override
    {
        ekb.create(nk, nbands); // in this test the value of ekb and wg is not important and not used.
        wg.create(nk, nbands);
        kvec_c.resize(nk, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
        psi_init_double.resize(nk * nbands * nbasis);
        psi_init_complex.resize(nk * nbands * nbasis);
        for (int i = 0; i < nk * nbands * nbasis; i++)
        {
            psi_init_double[i] = i * 0.1;
            psi_init_complex[i] = std::complex<double>(i * 0.2, i * 0.3);
        }
#ifdef __MPI
        pv.init(nbasis, nbands, 1, MPI_COMM_WORLD);
        for (int i = 0; i < 9; i++)
        {
            pv.desc_wfc[i] = pv.desc[i];
        }

        // create a global PV, and distribute the psi_init to local
        Parallel_2D pv_glb;
        pv_glb.init(nbasis, nbands, std::max(nbasis, nbands), MPI_COMM_WORLD);
        psi_local_double.resize(nk * pv.get_row_size() * pv.get_col_size());
        psi_local_complex.resize(nk * pv.get_row_size() * pv.get_col_size());
        for (int ik = 0; ik < nk; ik++)
        {
            Cpxgemr2d(nbasis,
                      nbands,
                      psi_init_double.data() + ik * nbands * nbasis,
                      1,
                      1,
                      pv_glb.desc,
                      psi_local_double.data() + ik * pv.get_row_size() * pv.get_col_size(),
                      1,
                      1,
                      pv.desc,
                      pv.blacs_ctxt);
            Cpxgemr2d(nbasis,
                      nbands,
                      psi_init_complex.data() + ik * nbands * nbasis,
                      1,
                      1,
                      pv_glb.desc,
                      psi_local_complex.data() + ik * pv.get_row_size() * pv.get_col_size(),
                      1,
                      1,
                      pv.desc,
                      pv.blacs_ctxt);
        }
        nbands_local = pv.get_col_size();
        nbasis_local = pv.get_row_size();
#else
        psi_local_double = psi_init_double;
        psi_local_complex = psi_init_complex;
        nbands_local = nbands;
        nbasis_local = nbasis;
#endif
    }

    bool writer_root() const
    {
#ifdef __MPI
        return pv.blacs_in_this_processor(0, 0);
#else
        return true;
#endif
    }

    template <typename T>
    void check_explicit_directory(std::vector<T>& local, const std::vector<T>& expected, const int nspin)
    {
        const std::string test_name = testing::UnitTest::GetInstance()->current_test_info()->name();
        const std::string explicit_dir = "./" + test_name + "-explicit/";
        const std::string legacy_dir = "./" + test_name + "-legacy/";
        bool ready = true;
        if (writer_root())
        {
            const int first = ModuleBase::make_directory(explicit_dir);
            const bool first_ready = first == 0 || errno == EEXIST;
            const int second = ModuleBase::make_directory(legacy_dir);
            const bool second_ready = second == 0 || errno == EEXIST;
            ready = first_ready && second_ready;
        }
        Parallel_Common::bcast_bool(ready);
        ASSERT_TRUE(ready);
        const int out_type = 2;
        const bool append = false;
        const int step = 6;
        psi::Psi<T> wavefunctions(local.data(), nk, nbands_local, nbasis_local, nbasis_local, true);
        const std::string old_out_dir = TestParameters::sys().global_out_dir;
        const std::string old_wfc_dir = TestParameters::sys().global_wfc_dir;
        TestParameters::sys().global_out_dir = legacy_dir;
        TestParameters::sys().global_wfc_dir = legacy_dir;
        ModuleIO::write_wfc_nao(out_type, append, wavefunctions, ekb, wg, kvec_c,
                                ik2iktot, nkstot, pv, nspin, step);
        ModuleIO::write_wfc_nao_to_dir(explicit_dir, out_type, append, wavefunctions, ekb, wg, kvec_c,
                                       ik2iktot, nkstot, pv, nspin, step);
        TestParameters::sys().global_out_dir = old_out_dir;
        TestParameters::sys().global_wfc_dir = old_wfc_dir;

        if (writer_root())
        {
            for (int ik = 0; ik < nk; ++ik)
            {
                const std::string index = std::to_string(ik + 1);
                const std::string block = std::is_same<T, double>::value ? "s" + index : "k" + index;
                const std::string leaf = "wf" + block + "g7_nao.dat";
                const std::string explicit_path = explicit_dir + leaf;
                const std::string legacy_path = legacy_dir + leaf;
                std::ifstream first(explicit_path.c_str(), std::ios::binary);
                std::ifstream second(legacy_path.c_str(), std::ios::binary);
                EXPECT_TRUE(first.good());
                EXPECT_TRUE(second.good());
                const std::string first_bytes((std::istreambuf_iterator<char>(first)), std::istreambuf_iterator<char>());
                const std::string second_bytes((std::istreambuf_iterator<char>(second)), std::istreambuf_iterator<char>());
                EXPECT_FALSE(first_bytes.empty());
                EXPECT_EQ(first_bytes, second_bytes);
                first.close();
                second.close();
                std::vector<T> actual;
                read_bin(explicit_path, actual);
                EXPECT_EQ(actual.size(), nbands * nbasis);
                if (actual.size() == static_cast<std::size_t>(nbands * nbasis))
                {
                    for (int value = 0; value < nbands * nbasis; ++value)
                    {
                        EXPECT_EQ(actual[value], expected[ik * nbands * nbasis + value]);
                    }
                }
                EXPECT_EQ(std::remove(explicit_path.c_str()), 0);
                EXPECT_EQ(std::remove(legacy_path.c_str()), 0);
            }
            const std::string explicit_parent = explicit_dir.substr(0, explicit_dir.size() - 1);
            const std::string legacy_parent = legacy_dir.substr(0, legacy_dir.size() - 1);
            EXPECT_EQ(std::remove(explicit_parent.c_str()), 0);
            EXPECT_EQ(std::remove(legacy_parent.c_str()), 0);
        }
    }
};

TEST_F(WriteWfcLcaoTest, ExplicitDirectoryKeepsRealNativeBinaryAndStepNames)
{
    check_explicit_directory(psi_local_double, psi_init_double, 2);
}

TEST_F(WriteWfcLcaoTest, ExplicitDirectoryKeepsComplexNativeBinaryAndStepNames)
{
    check_explicit_directory(psi_local_complex, psi_init_complex, 1);
}

TEST_F(WriteWfcLcaoTest, WriteWfcLcao)
{
    TestParameters::sys().global_out_dir = "./";

    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int nspin = 2;
    const int out_type = 2;
    const bool gamma_only = true;
    const int istep = -1;

    psi::Psi<double> my_psi(psi_local_double.data(), nk, nbands_local, nbasis_local, nbasis_local, true);

	ModuleIO::write_wfc_nao(out_type, out_app_flag, my_psi, ekb, wg, kvec_c, 
			ik2iktot, nkstot, pv, nspin, istep);

    // check the output file
    if (GlobalV::MY_RANK == 0)
    {
        for (int ik = 0; ik < nk; ik++)
		{
			std::string fname = ModuleIO::filename_output(
					directory, property, basis, ik, ik2iktot, nspin, 
					nkstot, out_type, out_app_flag, gamma_only, istep);

            std::ifstream file1(fname);
            EXPECT_TRUE(file1.good());
            std::vector<double> data;
            read_bin(fname, data);

            EXPECT_EQ(data.size(), nbands * nbasis);

            for (int i = 0; i < nbands * nbasis; i++)
            {
                EXPECT_DOUBLE_EQ(data[i], psi_init_double[nbands * nbasis * ik + i]);
            }
            // remove the output files
            std::remove(fname.c_str());
        }
    }
}

TEST_F(WriteWfcLcaoTest, WriteWfcLcaoComplex)
{
    TestParameters::sys().global_out_dir = "./";

    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int nspin = 1;
    const int out_type = 2;
    const bool gamma_only = false;
    const int istep = -1;

    psi::Psi<std::complex<double>> my_psi(psi_local_complex.data(), nk, nbands_local, nbasis_local, true);

	ModuleIO::write_wfc_nao(out_type, out_app_flag, my_psi, ekb, wg, kvec_c, 
			ik2iktot, nkstot, pv, nspin, istep);

    // check the output file
    if (GlobalV::MY_RANK == 0)
    {
        for (int ik = 0; ik < nk; ik++)
        {
			std::string fname = ModuleIO::filename_output(
					directory, property, basis, ik, ik2iktot, nspin, 
					nkstot, out_type, out_app_flag, gamma_only, istep);

            std::ifstream file1(fname);
            EXPECT_TRUE(file1.good());
            std::vector<std::complex<double>> data;
            read_bin(fname, data);

            EXPECT_EQ(data.size(), nbands * nbasis);
            for (int i = 0; i < nbands * nbasis; i++)
            {
                EXPECT_DOUBLE_EQ(data[i].real(), psi_init_complex[nbands * nbasis * ik + i].real());
                EXPECT_DOUBLE_EQ(data[i].imag(), psi_init_complex[nbands * nbasis * ik + i].imag());
            }
            // remove the output files
            std::remove(fname.c_str());
        }
    }
}

TEST(ModuleIOTest, WriteWfcNao)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        GlobalV::DRANK = 0;
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 2;

        // Set up test data
        std::string filename = "test_wfc_nao.txt";
        std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
        ModuleBase::matrix ekb(2, 2);
        ekb(0, 0) = 0.5;
        ekb(1, 0) = 0.6;
        ekb(0, 1) = 0.7;
        ekb(1, 1) = 0.8;
        ModuleBase::matrix wg(2, 2);
        wg(0, 0) = 0.9;
        wg(1, 0) = 1.0;
        wg(0, 1) = 1.1;
        wg(1, 1) = 1.2;

        // Call the function to be tested
        ModuleIO::wfc_nao_write2file(filename, ctot.data(), TestParameters::sys().nlocal, 0, ekb, wg, false);

        // Check the output file
        std::ifstream ifs(filename);
        std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        EXPECT_THAT(str, testing::HasSubstr("2 (number of bands)"));
        EXPECT_THAT(str, testing::HasSubstr("2 (number of orbitals)"));
        EXPECT_THAT(str, testing::HasSubstr("1 (band)"));
        EXPECT_THAT(str, testing::HasSubstr("2 (band)"));
        std::istringstream lines(str);
        std::string line;
        std::getline(lines, line);
        std::getline(lines, line);
        for (int band = 0; band < 2; ++band)
        {
            std::getline(lines, line);
            EXPECT_EQ(std::stoi(line), band + 1);
            std::getline(lines, line);
            EXPECT_EQ(std::stod(line), ekb(0, band));
            std::getline(lines, line);
            EXPECT_EQ(std::stod(line), wg(0, band));
            std::getline(lines, line);
            std::istringstream coefficients(line);
            for (int orbital = 0; orbital < 2; ++orbital)
            {
                double value = 0.0;
                coefficients >> value;
                EXPECT_EQ(value, ctot[band * 2 + orbital]);
            }
        }
        ifs.close();

        // clean up
        std::remove(filename.c_str()); // remove the test file
    }
}

TEST(ModuleIOTest, WriteWfcNaoBinary)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        GlobalV::DRANK = 0;
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 2;

        // Set up test data
        std::string filename = "test_wfc_nao.dat";
        std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
        ModuleBase::matrix ekb(2, 2);
        ekb(0, 0) = 0.5;
        ekb(1, 0) = 0.6;
        ekb(0, 1) = 0.7;
        ekb(1, 1) = 0.8;
        ModuleBase::matrix wg(2, 2);
        wg(0, 0) = 0.9;
        wg(1, 0) = 1.0;
        wg(0, 1) = 1.1;
        wg(1, 1) = 1.2;

        // Call the function to be tested
        ModuleIO::wfc_nao_write2file(filename, ctot.data(), TestParameters::sys().nlocal, 0, ekb, wg, true);

        // Check the output file
        Binstream wfc(filename, "r");
        int nbands, nlocal;
        wfc >> nbands;
        wfc >> nlocal;
        EXPECT_EQ(nbands, 2);
        EXPECT_EQ(nlocal, 2);
        for (int i = 0; i < nbands; i++)
        {
            int band_index;
            double ekb, wg;
            wfc >> band_index;
            wfc >> ekb;
            wfc >> wg;
            EXPECT_EQ(band_index, i + 1);
            EXPECT_DOUBLE_EQ(ekb, 0.5 + i * 0.2);
            EXPECT_DOUBLE_EQ(wg, 0.9 + i * 0.2);
            for (int j = 0; j < nlocal; j++)
            {
                double ctot;
                wfc >> ctot;
                EXPECT_DOUBLE_EQ(ctot, 0.1 + i * 0.2 + j * 0.1);
            }
        }
        wfc.close();

        // clean up
        std::remove(filename.c_str()); // remove the test file
    }
}

TEST(ModuleIOTest, WriteWfcNaoComplex)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 3;
        // set up test data
        std::string name = "test_wfc_nao_complex.txt";
        int ik = 0;
        ModuleBase::Vector3<double> kvec_c{0.0, 0.0, 0.0};
        ModuleBase::matrix ekb(1, 2);
        ekb(0, 0) = 0.9;
        ekb(0, 1) = 1.1;
        ModuleBase::matrix wg(1, 2);
        wg(0, 0) = 0.11;
        wg(0, 1) = 0.22;
        std::vector<std::complex<double>> ctot = {std::complex<double>(1.0, 0.0),
                                                  std::complex<double>(2.0, 0.0),
                                                  std::complex<double>(3.0, 0.0),
                                                  std::complex<double>(0.0, 1.0),
                                                  std::complex<double>(0.0, 2.0),
                                                  std::complex<double>(0.0, 3.0)};

        // Call the function
        ModuleIO::wfc_nao_write2file_complex(name, ctot.data(), TestParameters::sys().nlocal, ik, kvec_c, ekb, wg);
        // Check the output file
        std::ifstream ifs(name);
        std::string str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        EXPECT_THAT(str, testing::HasSubstr("1 (index of k points)"));
        EXPECT_THAT(str, testing::HasSubstr("0 0 0"));
        EXPECT_THAT(str, testing::HasSubstr("2 (number of bands)"));
        EXPECT_THAT(str, testing::HasSubstr("3 (number of orbitals)"));
        EXPECT_THAT(str, testing::HasSubstr("1 (band)"));
        EXPECT_THAT(str, testing::HasSubstr("(Ry)"));
        EXPECT_THAT(str, testing::HasSubstr("(Occupations)"));
        EXPECT_THAT(str, testing::HasSubstr("2 (band)"));
        // ifs.close();
        //  Clean up
        std::remove(name.c_str());
    }
}

TEST(ModuleIOTest, WriteWfcNaoComplexBinary)
{
    if (GlobalV::MY_RANK == 0)
    {
        // Set up GlobalV
        TestParameters::input().nbands = 2;
        TestParameters::sys().nlocal = 3;
        // set up test data
        std::string name = "test_wfc_nao_complex.dat";
        int ik = 0;
        ModuleBase::Vector3<double> kvec_c{0.0, 0.0, 0.0};
        ModuleBase::matrix ekb(1, 2);
        ekb(0, 0) = 0.9;
        ekb(0, 1) = 1.1;
        ModuleBase::matrix wg(1, 2);
        wg(0, 0) = 0.11;
        wg(0, 1) = 0.22;
        std::vector<std::complex<double>> ctot = {std::complex<double>(1.0, 0.0),
                                                  std::complex<double>(2.0, 2.0),
                                                  std::complex<double>(3.0, 4.0),
                                                  std::complex<double>(4.0, 4.0),
                                                  std::complex<double>(5.0, 6.0),
                                                  std::complex<double>(6.0, 8.0)};

        // Call the function
        ModuleIO::wfc_nao_write2file_complex(name, ctot.data(), TestParameters::sys().nlocal, ik, kvec_c, ekb, wg, true);
        // Check the output file

        Binstream wfc(name, "r");
        int ik1, nbands, nlocal;
        double kx, ky, kz;
        wfc >> ik1;
        wfc >> kx;
        wfc >> ky;
        wfc >> kz;
        wfc >> nbands;
        wfc >> nlocal;
        EXPECT_EQ(ik1, 1);
        EXPECT_DOUBLE_EQ(kx, 0.0);
        EXPECT_DOUBLE_EQ(ky, 0.0);
        EXPECT_DOUBLE_EQ(kz, 0.0);
        EXPECT_EQ(nbands, 2);
        EXPECT_EQ(nlocal, 3);
        for (int i = 0; i < nbands; i++)
        {
            int band_index;
            double ekb, wg;
            wfc >> band_index;
            wfc >> ekb;
            wfc >> wg;
            EXPECT_EQ(band_index, i + 1);
            EXPECT_DOUBLE_EQ(ekb, 0.9 + i * 0.2);
            EXPECT_DOUBLE_EQ(wg, 0.11 + i * 0.11);
            for (int j = 0; j < nlocal; j++)
            {
                std::complex<double> ctot;
                wfc >> ctot;
                EXPECT_DOUBLE_EQ(ctot.real(), 1.0 + i * 3.0 + j * 1.0);
                EXPECT_DOUBLE_EQ(ctot.imag(), 0.0 + i * 4.0 + j * 2.0);
            }
        }
        wfc.close();
        // Clean up
        std::remove(name.c_str());
    }
}

TEST(ModuleIOTest, WriteWfcNaoBinaryOpenFail)
{
#ifdef __MPI
    int my_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    if (my_rank != 0)
    {
        return;
    }
#endif
    const int nlocal = 2;
    std::string filename = "/nonexistent_dir/test_wfc_nao.dat";
    std::vector<double> ctot = {0.1, 0.2, 0.3, 0.4};
    ModuleBase::matrix ekb(2, 2);
    ModuleBase::matrix wg(2, 2);

    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleIO::wfc_nao_write2file(filename, ctot.data(), nlocal, 0, ekb, wg, true),
                ::testing::ExitedWithCode(1),
                "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
}

TEST(ModuleIOTest, WriteWfcNaoComplexBinaryOpenFail)
{
#ifdef __MPI
    int my_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    if (my_rank != 0)
    {
        return;
    }
#endif
    const int nlocal = 3;
    std::string name = "/nonexistent_dir/test_wfc_nao_complex.dat";
    int ik = 0;
    ModuleBase::Vector3<double> kvec_c{0.0, 0.0, 0.0};
    ModuleBase::matrix ekb(1, 2);
    ModuleBase::matrix wg(1, 2);
    std::vector<std::complex<double>> ctot = {std::complex<double>(1.0, 0.0),
                                              std::complex<double>(2.0, 0.0),
                                              std::complex<double>(3.0, 0.0),
                                              std::complex<double>(0.0, 1.0),
                                              std::complex<double>(0.0, 2.0),
                                              std::complex<double>(0.0, 3.0)};

    testing::internal::CaptureStdout();
    EXPECT_EXIT(ModuleIO::wfc_nao_write2file_complex(name, ctot.data(), nlocal, ik, kvec_c, ekb, wg, true),
                ::testing::ExitedWithCode(1),
                "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("TIME STATISTICS"));
}

int main(int argc, char** argv)
{
    GlobalV::MY_RANK = 0;
#ifdef __MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &GlobalV::MY_RANK);
#endif

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}
