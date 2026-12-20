#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_estate/module_charge/chg_rhog_io.h"
#include "source_estate/module_charge/charge_write_scope.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_tag.h"
#include "source_base/module_parallel/para_bridge.h"
#ifdef __MPI
#include "source_basis/module_pw/test/test_tool.h"
#include "mpi.h"
#endif
#include <array>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>

/**
 * - Tested Functions:
 *  - read_rhog()
 *  - write_rhog()
 *
 * All binary inputs are generated inside the tests (either via write_rhog
 * round-trip or by hand-crafting the byte layout), so no support/*.dat file
 * is required. The hand-crafted case (ReadLegacyBinaryFormat) pins the
 * on-disk format against silent drift of the writer.
 */

class ReadRhogTest : public ::testing::Test
{
  protected:
    ModulePW::PW_Basis rhopw;
    std::vector<std::vector<std::complex<double>>> rhog_data;
    std::vector<std::complex<double>*> rhog;
    Parallel::ParaWorld pw_world = Parallel::make_pw_world();
    std::ostringstream warning_stream;

    static ModuleBase::Matrix3 latvec()
    {
        return ModuleBase::Matrix3(-0.5, 0.0, 0.5,
                                   0.0, 0.5, 0.5,
                                   -0.5, 0.5, 0.0);
    }

    void setup_pw_basis()
    {
#ifdef __MPI
        rhopw.initmpi(pw_world.size(), pw_world.rank(), pw_world.comm());
#endif
        // Small, explicitly-sized FFT grid: avoids the expensive automatic
        // grid search in initgrids(lat0, latvec, ecut) while still providing
        // a few dozen planewaves for meaningful IO tests.
        rhopw.initgrids(6.5, latvec(), 8, 8, 8);
        rhopw.initparameters(false, 120);
        rhopw.setuptransform();
        rhopw.collect_local_pw();
    }

    // Fill rhog_data with distinct, deterministic values for nspin channels.
    void fill_rhog(const int nspin)
    {
        rhog_data.assign(nspin, std::vector<std::complex<double>>(rhopw.npw));
        rhog.clear();
        for (int is = 0; is < nspin; ++is)
        {
            for (int ig = 0; ig < rhopw.npw; ++ig)
            {
                rhog_data[is][ig] = std::complex<double>((is + 1) * 1.0 * ig, (is + 1) * 0.1 * ig);
            }
            rhog.push_back(rhog_data[is].data());
        }
    }

    // Write a binary rhog file by hand (no write_rhog), keeping the exact
    // field order documented in chg_rhog_io.cpp:
    //   [3][gamma_only][npwtot][nspin][3]
    //   [9][b1..b3 (9 doubles)][9]
    //   [3*npwtot][miller ints][3*npwtot]
    //   per spin: [npwtot][complex doubles][npwtot]
    // Only rank 0 writes; call sites must ensure the data lives on rank 0.
    void write_binary_by_hand(const std::string& filename,
                              const int gamma_only_flag,
                              const int nspin_file,
                              const std::vector<std::array<int, 3>>& miller,
                              const std::vector<std::vector<std::complex<double>>>& values) const
    {
        if (pw_world.rank() != 0)
        {
            return;
        }
        const int npw_file = static_cast<int>(miller.size());
        std::ofstream ofs(filename, std::ios::binary);

        int size = 3;
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&gamma_only_flag), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&npw_file), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&nspin_file), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));

        size = 9;
        const ModuleBase::Matrix3 GT = latvec().Inverse();
        const double b[9] = {GT.e11, GT.e12, GT.e13, GT.e21, GT.e22, GT.e23, GT.e31, GT.e32, GT.e33};
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        ofs.write(reinterpret_cast<const char*>(b), 9 * sizeof(double));
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));

        size = 3 * npw_file;
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        for (const auto& m : miller)
        {
            ofs.write(reinterpret_cast<const char*>(m.data()), 3 * sizeof(int));
        }
        ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));

        size = npw_file;
        for (int is = 0; is < nspin_file; ++is)
        {
            ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
            ofs.write(reinterpret_cast<const char*>(values[is].data()), npw_file * sizeof(std::complex<double>));
            ofs.write(reinterpret_cast<const char*>(&size), sizeof(int));
        }
        ofs.close();
    }

    virtual void SetUp()
    {
        // Buffers are sized to the actual basis in each test via fill_rhog
        // after setup_pw_basis(); allocate a minimal placeholder here.
        rhog_data.resize(1, std::vector<std::complex<double>>(1));
        rhog.push_back(rhog_data[0].data());
    }
};

// Round-trip: write known data with write_rhog, read back, verify values.
// Replaces the old support/charge-density.dat based test.
TEST_F(ReadRhogTest, ReadRhog)
{
    setup_pw_basis();
    fill_rhog(1);

    const std::string tmpfile = "test_rhog_read.dat";
    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(write_result);

    std::vector<std::complex<double>> read_back(rhopw.npw);
    std::complex<double>* read_ptr = read_back.data();
    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, &read_ptr, pw_world, nullptr);
    ASSERT_TRUE(read_result);

    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        EXPECT_DOUBLE_EQ(read_back[ig].real(), rhog_data[0][ig].real());
        EXPECT_DOUBLE_EQ(read_back[ig].imag(), rhog_data[0][ig].imag());
    }
    std::remove(tmpfile.c_str());
}

// Pin the on-disk binary format: hand-craft a file (without write_rhog)
// and check read_rhog maps values to the correct G-vectors.
TEST_F(ReadRhogTest, ReadLegacyBinaryFormat)
{
    setup_pw_basis();
    fill_rhog(1);

    // Both ranks and file must agree on the same signed Miller labels.
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}, {{0, 0, 1}}};

    std::vector<std::vector<std::complex<double>>> values(1, std::vector<std::complex<double>>(2));
    values[0][0] = std::complex<double>(1.5, -0.5);
    values[0][1] = std::complex<double>(2.5, 3.5);

    const std::string tmpfile = "test_rhog_legacy.dat";
    write_binary_by_hand(tmpfile, 0, 1, miller, values);

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(read_result);

    // Only the owning rank has the corresponding local plane wave.
    for (int i = 0; i < 2; ++i)
    {
        int found = 0;
        for (int ig = 0; ig < rhopw.npw; ++ig)
        {
            const auto& g = rhopw.gdirect[ig];
            if (g.x == miller[i][0] && g.y == miller[i][1] && g.z == miller[i][2])
            {
                EXPECT_EQ(values[0][i], rhog_data[0][ig]);
                ++found;
            }
        }
        Parallel::reduce_all(found, pw_world);
        EXPECT_EQ(1, found);
    }
    std::remove(tmpfile.c_str());
}

// Test the read_rhog function when the file is not found
TEST_F(ReadRhogTest, NotFoundFile)
{
    setup_pw_basis();
    fill_rhog(1);
    std::string filename = "notfound.txt";

    bool result = module_charge::read_rhog(filename, &rhopw, 1, rhog.data(), pw_world, &warning_stream);

    std::string expected_content = " module_charge::read_rhog  warning : Can't open file notfound.txt\n";
    EXPECT_FALSE(result);
    if (pw_world.rank() == 0)
    {
        EXPECT_EQ(warning_stream.str(), expected_content);
    }
}

// Test the read_rhog function when gamma_only is inconsistent
TEST_F(ReadRhogTest, InconsistentGammaOnly)
{
    setup_pw_basis();
    fill_rhog(1);

    // Self-generate a file with gamma_only=0, nspin=1.
    const std::string tmpfile = "test_rhog_gamma.dat";
    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(write_result);

    // Flip gamma_only and shrink npwtot to trigger the warning branches.
    rhopw.gamma_only = true;
    rhopw.npwtot -= 1;

    bool result = module_charge::read_rhog(tmpfile, &rhopw, 2, rhog.data(), pw_world, &warning_stream);

    std::string expected_content
        = " module_charge::read_rhog  warning : some planewaves in file are not used\n module_charge::read_rhog  warning : some "
          "spin channels in file are missing\n module_charge::read_rhog  warning : gamma_only read from file is "
          "inconsistent with INPUT\n";

    EXPECT_FALSE(result);
    if (pw_world.rank() == 0)
    {
        EXPECT_EQ(warning_stream.str(), expected_content);
    }
    std::remove(tmpfile.c_str());
}

// Test the read_rhog function when some planewaves in file are missing
TEST_F(ReadRhogTest, SomePWMissing)
{
    setup_pw_basis();
    fill_rhog(1);

    const std::string tmpfile = "test_rhog_missing.dat";
    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    ASSERT_TRUE(write_result);

    // Pretend the basis holds more planewaves than the file.
    rhopw.npwtot += 1;

    bool result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog.data(), pw_world, &warning_stream);

    std::string expected_content = " module_charge::read_rhog  warning : some planewaves in file are missing\n";
    EXPECT_TRUE(result);
    if (pw_world.rank() == 0)
    {
        EXPECT_EQ(warning_stream.str(), expected_content);
    }
    std::remove(tmpfile.c_str());
}

// Test read_rhog with os_warning=nullptr (silent mode, must not crash)
TEST_F(ReadRhogTest, OsNullptrSilent)
{
    std::string filename = "notfound.txt";
    bool result = module_charge::read_rhog(filename, &rhopw, 1, rhog.data(), pw_world, nullptr);
    EXPECT_FALSE(result);
}

// Test write_rhog round-trip: write then read back, verify data consistency
TEST_F(ReadRhogTest, WriteRoundTrip)
{
    setup_pw_basis();
    fill_rhog(1);

    std::string tmpfile = "test_rhog_roundtrip.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(1, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    rhog_read.push_back(rhog_read_data[0].data());

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 1, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    int diff_count = 0;
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        if (std::abs(rhog[0][ig] - rhog_read[0][ig]) > 1e-10)
        {
            ++diff_count;
        }
    }
    EXPECT_EQ(diff_count, 0) << diff_count << " planewave values differ after round-trip";

    std::remove(tmpfile.c_str());
}

// Test write_rhog when the output path is not writable
TEST_F(ReadRhogTest, WriteFileFail)
{
    setup_pw_basis();
    fill_rhog(1);

    // try to write to a directory path (not a file) — should fail
    bool result = module_charge::write_rhog("/tmp", rhopw.gamma_only, &rhopw, 1, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_FALSE(result);
}

TEST_F(ReadRhogTest, PairedCheckpointReplacesOnlyOnSuccessfulJoin)
{
    if (pw_world.size() == 1) { return; }
    setup_pw_basis();
    fill_rhog(1);
    const std::string complete = "test_rhog_complete.dat";
    const std::string next = "test_rhog_next.dat";
    const char* key = "ABACUS_RT_RHOG";
    const char* previous = std::getenv(key);
    const std::string saved = previous ? previous : "";
    const bool had_setting = previous != nullptr;
    EXPECT_EQ(0, unsetenv(key));
    const auto write = [&](const std::string& path) {
        return module_charge::write_rhog(path, rhopw.gamma_only, &rhopw, 1,
                                         latvec(), rhog.data(), pw_world, nullptr);
    };
    const auto bytes = [](const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        using Iterator = std::istreambuf_iterator<char>;
        return std::string(Iterator(in), Iterator());
    };
    EXPECT_TRUE(write(complete));
    if (pw_world.rank() == 0)
    {
        std::ofstream old(next);
        old << "previous";
    }
    Parallel::barrier(pw_world);
    using Scope = module_charge::ChargeWriteScope;
    Scope force(true);
    {
        Scope::Permit ending(true, true);
        EXPECT_TRUE(write(next));
    }
    if (pw_world.rank() == 0) { EXPECT_EQ("previous", bytes(next)); }
    EXPECT_TRUE(force.finish());
    if (pw_world.rank() == 0)
    {
        EXPECT_FALSE(bytes(complete).empty());
        EXPECT_TRUE(bytes(complete) == bytes(next));
        std::remove(complete.c_str());
        std::remove(next.c_str());
    }
    // A directory cannot be replaced by a regular file. All ranks must
    // receive the same failure even though only one calls rename.
    {
        Scope::Permit ending(true, true);
        EXPECT_TRUE(write("."));
    }
    EXPECT_FALSE(force.finish());
    if (had_setting) { EXPECT_EQ(0, setenv(key, saved.c_str(), 1)); }
}

TEST_F(ReadRhogTest, SingleWriterMatchesRankOrderAndReportsOpenFailure)
{
    setup_pw_basis();
    const char* key = "ABACUS_RT_RHOG";
    const char* previous = std::getenv(key);
    const bool had_setting = previous != nullptr;
    const std::string saved = had_setting ? previous : "";
    const auto lattice = latvec();
    const double rank = pw_world.rank();
    const std::complex<double> offset(rank, -rank);
    for (int channels : {1, 2, 4})
    {
        fill_rhog(channels);
        for (auto& component : rhog_data)
        {
            for (auto& value : component)
            {
                value += offset;
            }
        }
        const auto suffix = std::to_string(channels) + ".dat";
        const auto legacy = "test_rhog_legacy_" + suffix;
        const auto single = "test_rhog_single_" + suffix;
        const auto automatic = "test_rhog_auto_" + suffix;
        EXPECT_EQ(0, unsetenv(key));
        EXPECT_TRUE(module_charge::write_rhog(legacy, rhopw.gamma_only, &rhopw, channels,
                                              lattice, rhog.data(), pw_world, nullptr));
        {
            module_charge::ChargeWriteScope active(true);
            EXPECT_TRUE(module_charge::write_rhog(automatic, rhopw.gamma_only, &rhopw, channels,
                                                  lattice, rhog.data(), pw_world, nullptr));
            EXPECT_TRUE(active.finish());
        }
        EXPECT_EQ(0, setenv(key, "single", 1));
        EXPECT_TRUE(module_charge::write_rhog(single, rhopw.gamma_only, &rhopw, channels,
                                              lattice, rhog.data(), pw_world, nullptr));
        if (pw_world.rank() == 0)
        {
            std::ifstream original(legacy, std::ios::binary);
            std::ifstream candidate(single, std::ios::binary);
            std::ifstream selected(automatic, std::ios::binary);
            using Bytes = std::istreambuf_iterator<char>;
            const std::string expected{Bytes(original), Bytes()};
            const std::string actual{Bytes(candidate), Bytes()};
            EXPECT_FALSE(expected.empty());
            EXPECT_EQ(expected.size(), actual.size());
            EXPECT_TRUE(expected == actual);
            EXPECT_TRUE(expected == std::string(Bytes(selected), Bytes()));
            original.close();
            candidate.close();
            selected.close();
            std::remove(legacy.c_str());
            std::remove(single.c_str());
            std::remove(automatic.c_str());
        }
    }
    EXPECT_FALSE(module_charge::write_rhog(".", rhopw.gamma_only, &rhopw, 4,
                                            lattice, rhog.data(), pw_world, nullptr));
    if (had_setting) { EXPECT_EQ(0, setenv(key, saved.c_str(), 1)); }
    else { EXPECT_EQ(0, unsetenv(key)); }
}

// Test write_rhog with nspin=2, round-trip both channels
TEST_F(ReadRhogTest, WriteRoundTripNspin2)
{
    setup_pw_basis();
    fill_rhog(2);

    std::string tmpfile = "test_rhog_roundtrip_nspin2.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 2, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(2, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    rhog_read.push_back(rhog_read_data[0].data());
    rhog_read.push_back(rhog_read_data[1].data());

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 2, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    int diff_count = 0;
    for (int is = 0; is < 2; ++is)
    {
        for (int ig = 0; ig < rhopw.npw; ++ig)
        {
            if (std::abs(rhog[is][ig] - rhog_read[is][ig]) > 1e-10)
            {
                ++diff_count;
            }
        }
    }
    EXPECT_EQ(diff_count, 0) << diff_count << " planewave values differ after nspin=2 round-trip";

    std::remove(tmpfile.c_str());
}

// Test write_rhog with nspin=4, round-trip all 4 channels
TEST_F(ReadRhogTest, WriteRoundTripNspin4)
{
    setup_pw_basis();
    fill_rhog(4);

    std::string tmpfile = "test_rhog_roundtrip_nspin4.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 4, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(4, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    for (int is = 0; is < 4; ++is)
    {
        rhog_read.push_back(rhog_read_data[is].data());
    }

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 4, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    int diff_count = 0;
    for (int is = 0; is < 4; ++is)
    {
        for (int ig = 0; ig < rhopw.npw; ++ig)
        {
            if (std::abs(rhog[is][ig] - rhog_read[is][ig]) > 1e-10)
            {
                ++diff_count;
            }
        }
    }
    EXPECT_EQ(diff_count, 0) << diff_count << " planewave values differ after nspin=4 round-trip";

    std::remove(tmpfile.c_str());
}

// Test the special path L173-181: file nspin=2 read as input nspin=4
// Expected behavior: rhog[0] preserved, rhog[1] and rhog[2] zeroed,
// rhog[3] <- old rhog[1]
TEST_F(ReadRhogTest, ReadRhogNspin2To4SpecialPath)
{
    setup_pw_basis();
    fill_rhog(2);

    // Override with simple, distinct values for this scenario.
    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        rhog_data[0][ig] = std::complex<double>(10.0 + ig, 0.0);
        rhog_data[1][ig] = std::complex<double>(20.0 + ig, 0.0);
    }

    std::string tmpfile = "test_rhog_nspin2_to_4.dat";

    bool write_result = module_charge::write_rhog(tmpfile, rhopw.gamma_only, &rhopw, 2, latvec(), rhog.data(), pw_world, nullptr);
    EXPECT_TRUE(write_result);

    std::vector<std::vector<std::complex<double>>> rhog_read_data(4, std::vector<std::complex<double>>(rhopw.npw));
    std::vector<std::complex<double>*> rhog_read;
    for (int is = 0; is < 4; ++is)
    {
        rhog_read.push_back(rhog_read_data[is].data());
    }

    bool read_result = module_charge::read_rhog(tmpfile, &rhopw, 4, rhog_read.data(), pw_world, nullptr);
    EXPECT_TRUE(read_result);

    for (int ig = 0; ig < rhopw.npw; ++ig)
    {
        EXPECT_NEAR(rhog_read_data[0][ig].real(), 10.0 + ig, 1e-10);
        EXPECT_NEAR(rhog_read_data[0][ig].imag(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[1][ig].real(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[1][ig].imag(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[2][ig].real(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[2][ig].imag(), 0.0, 1e-10);
        EXPECT_NEAR(rhog_read_data[3][ig].real(), 20.0 + ig, 1e-10);
        EXPECT_NEAR(rhog_read_data[3][ig].imag(), 0.0, 1e-10);
    }

    std::remove(tmpfile.c_str());
}

TEST_F(ReadRhogTest, ReadRhogRetainsOnlyCommonGAndPadsScalarSpin)
{
    setup_pw_basis();
    const std::string path = "test_rhog_intersection.dat";
    // z=4 is on the Gamma stick but outside the sphere on this 8^3 grid.
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 4}}, {{8, 0, 0}}, {{0, 0, 0}}, {{0, 0, -1}}};
    const std::complex<double> gamma(7, 0);
    const std::complex<double> minus_z(2, -1);
    write_binary_by_hand(path, 0, 1, miller, {{80., 90., gamma, minus_z}});
    for (int spins : {2, 4})
    {
        fill_rhog(spins);
        std::ostringstream warnings;
        ASSERT_TRUE(module_charge::read_rhog(path, &rhopw, spins, rhog.data(), pw_world, &warnings));
        if (pw_world.rank() == 0)
        {
            EXPECT_NE(warnings.str().find("some spin channels in file are missing"), std::string::npos);
        }
        int found = 0;
        for (int ig = 0; ig < rhopw.npw; ++ig)
        {
            const auto& g = rhopw.gdirect[ig];
            std::complex<double> expected;
            if (g.x == 0 && g.y == 0 && (g.z == 0 || g.z == -1))
            {
                expected = g.z == 0 ? gamma : minus_z;
                ++found;
            }
            EXPECT_EQ(expected, rhog_data[0][ig]);
            for (int is = 1; is < spins; ++is)
            {
                EXPECT_EQ(std::complex<double>(), rhog_data[is][ig]);
            }
        }
        Parallel::reduce_all(found, pw_world);
        EXPECT_EQ(2, found);
    }
    if (pw_world.rank() == 0)
    {
        std::remove(path.c_str());
    }
}

TEST_F(ReadRhogTest, ReadRhogRejectsInvalidRecordsWithoutPublishingPartialCharge)
{
    setup_pw_basis();
    fill_rhog(2);
    const auto original = rhog_data;
    const std::string path = "test_rhog_bad_records.dat";
    const std::vector<std::array<int, 3>> miller = {{{0, 0, 0}}};
    write_binary_by_hand(path, 0, 2, miller, {{7.}, {8.}});
    std::string bytes;
    if (pw_world.rank() == 0)
    {
        std::ifstream in(path, std::ios::binary);
        bytes.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    }
    const auto reject = [&](const std::string& data)
    {
        if (pw_world.rank() == 0)
        {
            std::ofstream out(path, std::ios::binary);
            out.write(data.data(), data.size());
            EXPECT_TRUE(out.good());
        }
        EXPECT_FALSE(module_charge::read_rhog(path, &rhopw, 2, rhog.data(), pw_world, nullptr));
        EXPECT_EQ(original, rhog_data);
    };
    const std::size_t g_begin = 7 * sizeof(int) + 9 * sizeof(double);
    const std::size_t rho_begin = g_begin + 5 * sizeof(int);
    const std::size_t spin_bytes = 2 * sizeof(int) + sizeof(std::complex<double>);
    const std::size_t end = rho_begin + 2 * spin_bytes;
    for (std::size_t offset : {std::size_t(0), sizeof(int), 2 * sizeof(int), 3 * sizeof(int), 4 * sizeof(int),
                               5 * sizeof(int), g_begin - sizeof(int), g_begin, rho_begin - sizeof(int),
                               rho_begin, end - sizeof(int)})
    {
        SCOPED_TRACE(offset);
        std::string damaged = bytes;
        if (pw_world.rank() == 0 && damaged.size() == end)
        {
            const int bad = std::numeric_limits<int>::max();
            std::memcpy(&damaged[offset], &bad, sizeof(bad));
        }
        reject(damaged);
    }
    for (std::size_t length : {std::size_t(0), g_begin - 1, rho_begin - 1, end - 1})
    {
        SCOPED_TRACE(length);
        reject(bytes.substr(0, length));
    }
    reject(bytes + 'x');
    if (pw_world.rank() == 0)
    {
        std::remove(path.c_str());
    }
}

TEST_F(ReadRhogTest, ReadRhogRejectsBadSpinDuplicateGAndInvalidRank)
{
    setup_pw_basis();
    fill_rhog(2);
    const auto original = rhog_data;
    const std::string path = "test_rhog_bad_layout.dat";
    const std::array<int, 3> zero = {{0, 0, 0}};
    const auto reject = [&]()
    {
        EXPECT_FALSE(module_charge::read_rhog(path, &rhopw, 2, rhog.data(), pw_world, nullptr));
        EXPECT_EQ(original, rhog_data);
    };
    write_binary_by_hand(path, 0, 4, {zero}, {{1.}, {2.}, {3.}, {4.}});
    reject();
    write_binary_by_hand(path, 0, 3, {zero}, {{1.}, {2.}, {3.}});
    reject();
    write_binary_by_hand(path, 0, 2, {zero, zero}, {{1., 2.}, {3., 4.}});
    reject();
    write_binary_by_hand(path, 0, 2, {zero}, {{1.}, {std::numeric_limits<double>::infinity()}});
    reject();
    write_binary_by_hand(path, 0, 2, {zero}, {{1.}, {2.}});
    // Only the last rank fails. Its peers must also return before reading
    // components, without committing any charge or hanging in a broadcast.
    if (pw_world.rank() == pw_world.size() - 1)
    {
        rhog[1] = nullptr;
    }
    reject();
    rhog[1] = rhog_data[1].data();
    if (pw_world.rank() == 0)
    {
        std::remove(path.c_str());
    }
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int nproc = 1;
    int myrank = 0;
    int nproc_in_pool = 1;
    int kpar = 1;
    int mypool = 0;
    int rank_in_pool = 0;
    setupmpi(argc, argv, nproc, myrank);
    divide_pools(nproc, myrank, nproc_in_pool, kpar, mypool, rank_in_pool);
#endif

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();

#ifdef __MPI
    finishmpi();
#endif
    return result;
}
