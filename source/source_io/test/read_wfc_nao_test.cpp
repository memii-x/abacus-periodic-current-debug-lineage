#include "gtest/gtest.h"
#include "gmock/gmock.h"
#include "source_io/module_wf/read_wfc_nao.h"
#include "source_io/module_wf/wfc_nao_tar.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_io/module_wf/write_wfc_nao.h"
#include "source_base/module_out/filename.h"
#include "source_base/global_function.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>

/************************************************
 *  unit test of functions in read_wfc_nao.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - distri_wfc_nao()
 *     - calculate memory required.
 *   - read_wfc_nao()
 *     - read wave functions from file.
 */

class ReadWfcNaoTest : public ::testing::Test
{
protected:
    int my_rank = 0;
    int nproc = 1;
    std::string binary_test_dir;
#ifndef _WIN32
    void check_packed(int spin);
#endif

    void SetUp() override
    {
#ifdef __MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
        MPI_Comm_size(MPI_COMM_WORLD, &nproc);
#endif
        binary_test_dir = "./read_wfc_nao_binary_np" + std::to_string(nproc) + "/";
        ModuleBase::GlobalFunc::MAKE_DIR(binary_test_dir);
#ifdef __MPI
        MPI_Barrier(MPI_COMM_WORLD);
#endif
    }

    void TearDown() override
    {
#ifdef __MPI
        MPI_Barrier(MPI_COMM_WORLD);
#endif
        if (my_rank == 0)
        {
            std::remove((binary_test_dir + "wf_nao.dat").c_str());
            std::remove((binary_test_dir + "wf_nao.txt").c_str());
            std::remove((binary_test_dir + "wfk1_nao.dat").c_str());
            std::remove(binary_test_dir.substr(0, binary_test_dir.size() - 1).c_str());
        }
#ifdef __MPI
        MPI_Barrier(MPI_COMM_WORLD);
#endif
    }

    void initialize_parallel_orbitals(Parallel_Orbitals& para, const int nlocal, const int nbands)
    {
#ifdef __MPI
        std::ofstream ofs_running, ofs_warning;
        para.init(nlocal, nlocal, 1, MPI_COMM_WORLD);
        para.set_nloc_wfc_Eij(nbands, ofs_running, ofs_warning);
        para.set_desc_wfc_Eij(nlocal, nbands, para.nrow);
#else
        para.set_serial(nlocal, nlocal);
        para.nrow_bands = nlocal;
        para.ncol_bands = nbands;
#endif
    }
};


TEST_F(ReadWfcNaoTest,ReadWfcNao)
{
      //Global variables
      const int nbands = 3;
      const int nlocal = 3;
      const std::string readin_dir = "./support/";
      const int nks = 1;
      const int nspin = 1;
      int my_rank = 0;

      Parallel_Orbitals ParaV;
#ifdef __MPI
      MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
      std::ofstream ofs_running, ofs_warning;
      ParaV.init(nlocal, nlocal, 1, MPI_COMM_WORLD);   
      ParaV.set_nloc_wfc_Eij(nbands, ofs_running, ofs_warning);   
      ParaV.set_desc_wfc_Eij(nlocal, nbands, ParaV.nrow);
#else
      ParaV.set_serial(nlocal, nlocal);
      ParaV.nrow_bands = nlocal;
      ParaV.ncol_bands = nbands;  
#endif 

      psi::Psi<double> psid;
      ModuleBase::matrix ekb;
      ModuleBase::matrix wg;
      ekb.create(nks,nbands);
      wg.create(nks,nbands);

      std::vector<int> ik2iktot = {0};
      const int nkstot = 1;

      // Act
	  ModuleIO::read_wfc_nao(readin_dir, ParaV, psid,
			  ekb, wg, ik2iktot, nkstot, nspin, false);
      // Assert
      EXPECT_NEAR(ekb(0,1),0.31482195194888534794941393,1e-5);
      EXPECT_NEAR(wg(0,1),0.0,1e-5);
      if (my_rank == 0)
      {
            EXPECT_NEAR(psid(0,0,0),5.3759239842e-01,1e-5);
      }
}

TEST_F(ReadWfcNaoTest, ReadWfcNaoPart)
{
    //Global variables
    const int nbands = 2;
    const int skip_band = 1;
    const int nlocal = 3;
    const std::string readin_dir = "./support/";
    const int nks = 1;
    const int nspin = 1;
    const int nstep = -1;
    int my_rank = 0;

    Parallel_Orbitals ParaV;
#ifdef __MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    std::ofstream ofs_running, ofs_warning;
    ParaV.init(nlocal, nlocal, 1, MPI_COMM_WORLD);
    ParaV.set_nloc_wfc_Eij(nbands, ofs_running, ofs_warning); 
    ParaV.set_desc_wfc_Eij(nlocal, nbands, ParaV.nrow);
#else
    ParaV.set_serial(nlocal, nlocal);
    ParaV.nrow_bands = nlocal;
    ParaV.ncol_bands = nbands;
#endif 

    psi::Psi<double> psid;
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    ekb.create(nks, nbands);
    wg.create(nks, nbands);

	std::vector<int> ik2iktot = {0};
	const int nkstot = 1;

	// Act
	ModuleIO::read_wfc_nao(readin_dir, ParaV, psid,
			ekb, wg, ik2iktot, nkstot, nspin, false, skip_band, nstep);

    // Assert
    EXPECT_NEAR(ekb(0, 1), 7.4141254894954844445464914e-01, 1e-5);
    if (my_rank == 0)
    {
        EXPECT_NEAR(psid(0, 0, 0), 1.8587183851, 1e-5);
    }
}

TEST_F(ReadWfcNaoTest, ReadBinaryGamma)
{
    const int nbands = 2;
    const int nlocal = 3;
    Parallel_Orbitals para;
    initialize_parallel_orbitals(para, nlocal, nbands);

    const std::vector<double> coefficients = {0.1, 0.2, 0.3, 1.1, 1.2, 1.3};
    ModuleBase::matrix ekb_source(1, nbands);
    ModuleBase::matrix wg_source(1, nbands);
    ekb_source(0, 0) = -0.5;
    ekb_source(0, 1) = 0.7;
    wg_source(0, 0) = 2.0;
    wg_source(0, 1) = 0.0;
    if (my_rank == 0)
    {
        ModuleIO::wfc_nao_write2file(binary_test_dir + "wf_nao.dat",
                                     coefficients.data(),
                                     nlocal,
                                     0,
                                     ekb_source,
                                     wg_source,
                                     true,
                                     false);
    }
#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    psi::Psi<double> psi_read;
    ModuleBase::matrix ekb(1, nbands);
    ModuleBase::matrix wg(1, nbands);
    const std::vector<int> ik2iktot = {0};
    EXPECT_TRUE(ModuleIO::read_wfc_nao(binary_test_dir,
                                       para,
                                       psi_read,
                                       ekb,
                                       wg,
                                       ik2iktot,
                                       1,
                                       1,
                                       true));
    EXPECT_DOUBLE_EQ(ekb(0, 0), ekb_source(0, 0));
    EXPECT_DOUBLE_EQ(ekb(0, 1), ekb_source(0, 1));
    EXPECT_DOUBLE_EQ(wg(0, 0), wg_source(0, 0));
    EXPECT_DOUBLE_EQ(wg(0, 1), wg_source(0, 1));
    if (my_rank == 0)
    {
        EXPECT_DOUBLE_EQ(psi_read(0, 0, 0), coefficients[0]);
    }
}

TEST_F(ReadWfcNaoTest, ReadBinaryGammaFloat)
{
    const int nbands = 2;
    const int nlocal = 3;
    Parallel_Orbitals para;
    initialize_parallel_orbitals(para, nlocal, nbands);

    const std::vector<double> coefficients = {0.1, 0.2, 0.3, 1.1, 1.2, 1.3};
    ModuleBase::matrix ekb_source(1, nbands);
    ModuleBase::matrix wg_source(1, nbands);
    ekb_source(0, 0) = -0.5;
    ekb_source(0, 1) = 0.7;
    wg_source(0, 0) = 2.0;
    wg_source(0, 1) = 0.0;
    if (my_rank == 0)
    {
        ModuleIO::wfc_nao_write2file(binary_test_dir + "wf_nao.dat",
                                     coefficients.data(),
                                     nlocal,
                                     0,
                                     ekb_source,
                                     wg_source,
                                     true,
                                     false);
    }
#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    psi::Psi<float> psi_read;
    ModuleBase::matrix ekb(1, nbands);
    ModuleBase::matrix wg(1, nbands);
    const std::vector<int> ik2iktot = {0};
    EXPECT_TRUE(ModuleIO::read_wfc_nao(binary_test_dir,
                                       para,
                                       psi_read,
                                       ekb,
                                       wg,
                                       ik2iktot,
                                       1,
                                       1,
                                       true));
    EXPECT_DOUBLE_EQ(ekb(0, 0), ekb_source(0, 0));
    EXPECT_DOUBLE_EQ(ekb(0, 1), ekb_source(0, 1));
    EXPECT_DOUBLE_EQ(wg(0, 0), wg_source(0, 0));
    EXPECT_DOUBLE_EQ(wg(0, 1), wg_source(0, 1));
    if (my_rank == 0)
    {
        EXPECT_FLOAT_EQ(psi_read(0, 0, 0), static_cast<float>(coefficients[0]));
    }
}

TEST_F(ReadWfcNaoTest, ReadBinaryComplex)
{
    const int nbands = 2;
    const int nlocal = 3;
    Parallel_Orbitals para;
    initialize_parallel_orbitals(para, nlocal, nbands);

    const std::vector<std::complex<double>> coefficients
        = {{0.1, -0.1}, {0.2, -0.2}, {0.3, -0.3}, {1.1, 0.4}, {1.2, 0.5}, {1.3, 0.6}};
    ModuleBase::matrix ekb_source(1, nbands);
    ModuleBase::matrix wg_source(1, nbands);
    ekb_source(0, 0) = -0.4;
    ekb_source(0, 1) = 0.8;
    wg_source(0, 0) = 1.0;
    wg_source(0, 1) = 0.0;
    if (my_rank == 0)
    {
        ModuleIO::wfc_nao_write2file_complex(binary_test_dir + "wfk1_nao.dat",
                                             coefficients.data(),
                                             nlocal,
                                             0,
                                             ModuleBase::Vector3<double>(0.25, 0.0, 0.0),
                                             ekb_source,
                                             wg_source,
                                             true,
                                             false);
    }
#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    psi::Psi<std::complex<double>> psi_read;
    ModuleBase::matrix ekb(1, nbands);
    ModuleBase::matrix wg(1, nbands);
    const std::vector<int> ik2iktot = {0};
    EXPECT_TRUE(ModuleIO::read_wfc_nao(binary_test_dir,
                                       para,
                                       psi_read,
                                       ekb,
                                       wg,
                                       ik2iktot,
                                       1,
                                       1,
                                       true));
    EXPECT_DOUBLE_EQ(ekb(0, 0), ekb_source(0, 0));
    EXPECT_DOUBLE_EQ(ekb(0, 1), ekb_source(0, 1));
    EXPECT_DOUBLE_EQ(wg(0, 0), wg_source(0, 0));
    EXPECT_DOUBLE_EQ(wg(0, 1), wg_source(0, 1));
    if (my_rank == 0)
    {
        EXPECT_DOUBLE_EQ(psi_read(0, 0, 0).real(), coefficients[0].real());
        EXPECT_DOUBLE_EQ(psi_read(0, 0, 0).imag(), coefficients[0].imag());
    }
}


#ifndef _WIN32
TEST_F(ReadWfcNaoTest, AbandonedTemporaryAndFailedArchive)
{
    using ModuleIO::wfc_tar::FrameOutput;
    if (my_rank == 0)
    {
        const std::string file = binary_test_dir + "abandoned.tar";
        {
            ModuleIO::wfc_tar::Writer writer;
            EXPECT_TRUE(writer.open(file));
            EXPECT_TRUE(writer.begin("example.dat", 3));
            writer.write("abc", 3);
            EXPECT_TRUE(writer.end());
            EXPECT_TRUE(writer.close_part());
            EXPECT_FALSE(std::ifstream(file).good());
            EXPECT_TRUE(std::ifstream(file + ".part").good());
        }
        EXPECT_FALSE(std::ifstream(file).good());
        EXPECT_FALSE(std::ifstream(file + ".part").good());
    }
    FrameOutput frame;
    EXPECT_FALSE(frame.available());
    frame.allow(true);
    {
        FrameOutput nested;
        EXPECT_FALSE(FrameOutput::current()->available());
    }
    EXPECT_TRUE(frame.available());
    frame.on_archive([this]() { return my_rank != 0; });
    int failed = !frame.finish_archive();
    Parallel_Reduce::reduce_max(failed);
    EXPECT_EQ(1, failed);
    frame.on_clock([this]() { return my_rank != 0; });
    failed = !frame.finish_clock();
    Parallel_Reduce::reduce_max(failed);
    EXPECT_EQ(1, failed);
}

void ReadWfcNaoTest::check_packed(const int spin)
{
    const int mesh = 3;
    const int nk = spin == 2 ? mesh * 2 : mesh;
    const int nbands = 2;
    const int nlocal = 3;
    const int step = 6;
    Parallel_Orbitals para;
    initialize_parallel_orbitals(para, nlocal, nbands);
    std::vector<int> mapping(nk);
    for (int k = 0; k < nk; ++k) { mapping[k] = k; }
    std::vector<ModuleBase::Vector3<double>> points(nk);
    ModuleBase::matrix energies(nk, nbands);
    ModuleBase::matrix weights(nk, nbands);
    psi::Psi<std::complex<double>> original;
    original.resize(nk, para.ncol_bands, para.nrow_bands);
    for (int k = 0; k < nk; ++k)
    {
        points[k].x = (k % mesh) * 0.125;
        for (int b = 0; b < nbands; ++b)
        {
            energies(k, b) = k + 0.1 * b;
            weights(k, b) = 1.0 / (k + b + 1);
        }
        for (int b = 0; b < para.ncol_bands; ++b)
        {
            for (int i = 0; i < para.nrow_bands; ++i)
            {
                const double value = 10.0 * my_rank + k + 0.1 * b + 0.01 * i;
                original(k, b, i) = {value, -value};
            }
        }
    }
    const std::string directory = binary_test_dir + "WFC/";
    const std::string tar = directory + "wfg7_nao.tar";
    ModuleBase::GlobalFunc::MAKE_DIR(directory);
    const char* zone = std::getenv("ABACUS_RT_ZONE");
    const char* option = std::getenv("ABACUS_RT_WFC");
    const std::string old_zone = zone ? zone : "";
    const std::string old_option = option ? option : "";
    const bool had_zone = zone != nullptr;
    const bool had_option = option != nullptr;
    setenv("ABACUS_RT_ZONE", "auto", 1);
    setenv("ABACUS_RT_WFC", "tar", 1);
    ModuleIO::write_wfc_nao_to_dir(binary_test_dir, 2, false, original, energies, weights, points,
                                    mapping, nk, para, spin, step);
    {
        ModuleIO::wfc_tar::FrameOutput frame;
        frame.allow(true);
        ModuleIO::write_wfc_nao_to_dir(directory, 2, false, original, energies, weights, points,
                                        mapping, nk, para, spin, step, true);
        EXPECT_TRUE(frame.pending());
        if (my_rank == 0)
        {
            EXPECT_FALSE(std::ifstream(tar).good());
            EXPECT_TRUE(std::ifstream(tar + ".part").good());
            frame.on_clock([&tar]() { return std::ifstream(tar).good(); });
        }
        int failed = !frame.finish_archive();
        Parallel_Reduce::reduce_max(failed);
        EXPECT_EQ(failed, 0);
        EXPECT_TRUE(frame.finish_clock());
        EXPECT_FALSE(frame.pending());
    }
    if (had_zone)
    {
        setenv("ABACUS_RT_ZONE", old_zone.c_str(), 1);
    }
    else
    {
        unsetenv("ABACUS_RT_ZONE");
    }
    if (had_option)
    {
        setenv("ABACUS_RT_WFC", old_option.c_str(), 1);
    }
    else
    {
        unsetenv("ABACUS_RT_WFC");
    }

    ModuleBase::matrix ekb(nk, nbands);
    ModuleBase::matrix wg(nk, nbands);
    psi::Psi<std::complex<double>> restored;
    const auto load = [&]() {
        return ModuleIO::read_wfc_nao(binary_test_dir, para, restored, ekb, wg, mapping, nk, spin, true, 0, step);
    };
    ASSERT_TRUE(load());
    const auto check_k = [&](const std::vector<ModuleBase::Vector3<double>>& expected)
    {
        return ModuleIO::read_wfc_nao(binary_test_dir, para, restored, ekb, wg, mapping, nk, spin, true, 0, step, &expected);
    };
    auto changed = points;
    std::swap(changed[1], changed[2]);
    EXPECT_FALSE(check_k(changed));
    changed = points;
    changed[0].z += 0.01;
    EXPECT_FALSE(check_k(changed));
    changed = points;
    changed.pop_back();
    EXPECT_FALSE(check_k(changed));
    ASSERT_TRUE(check_k(points));
    for (int k = 0; k < nk; ++k)
    {
        for (int b = 0; b < nbands; ++b)
        {
            EXPECT_EQ(energies(k, b), ekb(k, b));
            EXPECT_EQ(weights(k, b), wg(k, b));
        }
        for (int b = 0; b < para.ncol_bands; ++b)
        {
            for (int i = 0; i < para.nrow_bands; ++i)
            {
                EXPECT_EQ(original(k, b, i), restored(k, b, i));
            }
        }
    }

    const auto member = [spin, mesh](int record) {
        const std::string suffix = spin == 1 ? "" : (spin == 4 ? "s4" : (record <= mesh ? "s1" : "s2"));
        return "wfk" + std::to_string((record - 1) % mesh + 1) + suffix + "g7_nao.dat";
    };
    const std::string conflict = directory + member(nk);
    if (my_rank == 0)
    {
        std::ifstream packed(tar, std::ios::binary);
        for (int k = 1; k <= nk; ++k)
        {
            const auto file = binary_test_dir + member(k);
            std::ifstream loose(file, std::ios::binary);
            const std::string bytes((std::istreambuf_iterator<char>(loose)), std::istreambuf_iterator<char>());
            EXPECT_FALSE(bytes.empty());
            std::string data(bytes.size(), 0);
            packed.seekg(512, std::ios::cur);
            if (!data.empty())
            {
                packed.read(&data[0], data.size());
            }
            EXPECT_EQ(data, bytes);
            const auto padding = (512 - bytes.size() % 512) % 512;
            packed.seekg(padding, std::ios::cur);
            loose.close();
            std::remove(file.c_str());
        }
        std::ofstream stale(conflict, std::ios::binary);
        stale << "stale";
    }
    EXPECT_FALSE(load());
    if (my_rank == 0)
    {
        std::remove(conflict.c_str());
        std::ofstream partial(tar + ".part", std::ios::binary);
        partial << "interrupted";
    }
    EXPECT_FALSE(load());
    if (my_rank == 0)
    {
        const std::string partial = tar + ".part";
        std::remove(partial.c_str());
        std::ofstream damaged(tar, std::ios::binary | std::ios::app);
        damaged << 'x';
    }
    EXPECT_FALSE(load());
    if (my_rank == 0)
    {
        std::remove(tar.c_str());
        std::remove(directory.c_str());
    }
}

TEST_F(ReadWfcNaoTest, ReadPackedGeneration) { check_packed(1); }
TEST_F(ReadWfcNaoTest, ReadPackedCollinear) { check_packed(2); }
TEST_F(ReadWfcNaoTest, ReadPackedSpinor) { check_packed(4); }
#endif

TEST_F(ReadWfcNaoTest, ReadBinaryPart)
{
    const int nbands_file = 3;
    const int nbands = 2;
    const int skip_band = 1;
    const int nlocal = 3;
    Parallel_Orbitals para;
    initialize_parallel_orbitals(para, nlocal, nbands);

    const std::vector<double> coefficients
        = {0.1, 0.2, 0.3, 1.1, 1.2, 1.3, 2.1, 2.2, 2.3};
    ModuleBase::matrix ekb_source(1, nbands_file);
    ModuleBase::matrix wg_source(1, nbands_file);
    for (int ib = 0; ib < nbands_file; ++ib)
    {
        ekb_source(0, ib) = -0.5 + ib;
        wg_source(0, ib) = 2.0 - ib;
    }
    if (my_rank == 0)
    {
        ModuleIO::wfc_nao_write2file(binary_test_dir + "wf_nao.dat",
                                     coefficients.data(),
                                     nlocal,
                                     0,
                                     ekb_source,
                                     wg_source,
                                     true,
                                     false);
    }
#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    psi::Psi<double> psi_read;
    ModuleBase::matrix ekb(1, nbands);
    ModuleBase::matrix wg(1, nbands);
    const std::vector<int> ik2iktot = {0};
    EXPECT_TRUE(ModuleIO::read_wfc_nao(binary_test_dir,
                                       para,
                                       psi_read,
                                       ekb,
                                       wg,
                                       ik2iktot,
                                       1,
                                       1,
                                       true,
                                       skip_band));
    EXPECT_DOUBLE_EQ(ekb(0, 0), ekb_source(0, 1));
    EXPECT_DOUBLE_EQ(ekb(0, 1), ekb_source(0, 2));
    EXPECT_DOUBLE_EQ(wg(0, 0), wg_source(0, 1));
    EXPECT_DOUBLE_EQ(wg(0, 1), wg_source(0, 2));
    if (my_rank == 0)
    {
        EXPECT_DOUBLE_EQ(psi_read(0, 0, 0), coefficients[nlocal]);
    }
}

TEST_F(ReadWfcNaoTest, BinaryDoesNotFallBackToText)
{
    const int nbands = 2;
    const int nlocal = 2;
    Parallel_Orbitals para;
    initialize_parallel_orbitals(para, nlocal, nbands);

    const std::vector<double> coefficients = {0.25, 0.5, 0.75, 1.0};
    ModuleBase::matrix ekb_source(1, nbands);
    ModuleBase::matrix wg_source(1, nbands);
    if (my_rank == 0)
    {
        ModuleIO::wfc_nao_write2file(binary_test_dir + "wf_nao.txt",
                                     coefficients.data(),
                                     nlocal,
                                     0,
                                     ekb_source,
                                     wg_source,
                                     false,
                                     false);
    }
#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    psi::Psi<double> psi_read;
    ModuleBase::matrix ekb(1, nbands);
    ModuleBase::matrix wg(1, nbands);
    const std::vector<int> ik2iktot = {0};
    EXPECT_FALSE(ModuleIO::read_wfc_nao(binary_test_dir,
                                        para,
                                        psi_read,
                                        ekb,
                                        wg,
                                        ik2iktot,
                                        1,
                                        1,
                                        true));
}

TEST_F(ReadWfcNaoTest, RejectTruncatedBinary)
{
    const int nbands = 2;
    const int nlocal = 2;
    Parallel_Orbitals para;
    initialize_parallel_orbitals(para, nlocal, nbands);

    if (my_rank == 0)
    {
        std::ofstream ofs(binary_test_dir + "wf_nao.dat", std::ios::binary);
        ofs.write(reinterpret_cast<const char*>(&nbands), sizeof(nbands));
        ofs.write(reinterpret_cast<const char*>(&nlocal), sizeof(nlocal));
    }
#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    psi::Psi<double> psi_read;
    ModuleBase::matrix ekb(1, nbands);
    ModuleBase::matrix wg(1, nbands);
    const std::vector<int> ik2iktot = {0};
    EXPECT_FALSE(ModuleIO::read_wfc_nao(binary_test_dir,
                                        para,
                                        psi_read,
                                        ekb,
                                        wg,
                                        ik2iktot,
                                        1,
                                        1,
                                        true));
}



#ifdef __MPI
int main(int argc, char** argv)
{
    GlobalV::MY_RANK = 0;

    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &GlobalV::MY_RANK);

    testing::InitGoogleTest(&argc, argv);
    ::testing::TestEventListeners& listeners = ::testing::UnitTest::GetInstance()->listeners();

    if (GlobalV::MY_RANK != 0) {
        delete listeners.Release(listeners.default_result_printer());
    }

    int result = RUN_ALL_TESTS();
    // A failure confined to a non-root reader must not be overwritten by rank zero.
    Parallel_Reduce::reduce_max(result);

    if (GlobalV::MY_RANK == 0 && result != 0)
    {
        std::cout << "ERROR:some tests are not passed" << std::endl;
	}

    MPI_Finalize();
    return result;
}
#endif
