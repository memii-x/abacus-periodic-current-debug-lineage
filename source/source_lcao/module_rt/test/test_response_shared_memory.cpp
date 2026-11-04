#include "source_lcao/module_rt/response_shared_memory.h"

#include <gtest/gtest.h>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__linux__)
#include <fcntl.h>
#include <spawn.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
extern char** environ;
#endif

namespace
{
ModuleRT::ResponseMemoryIdentity identity()
{
    ModuleRT::ResponseMemoryIdentity result;
    result.backend_commit = "08618a3b73bd3975002a7e7b4ce20e7df42492d7";
    result.backend_abi = "native-shm-v1";
    result.material_fingerprint = "same-material";
    result.layout_fingerprint = "same-rank-same-fullBZ-layout";
    return result;
}

ModuleRT::ResponseMemoryImage sample()
{
    ModuleRT::ResponseMemoryState state;
    state.accepted_scf = true;
    ModuleRT::ResponseMemoryBuilder builder(identity(), state);
    const double rho[] = {1.25, -2.5, 1.e-250};
    builder.add_real64("rho", {3}, rho, 3);
    return builder.finish();
}

#if defined(__linux__)
class ResponseSharedMemory : public testing::Test
{
  protected:
    void SetUp() override
    {
        const auto* info = testing::UnitTest::GetInstance()->current_test_info();
        name = "/abacus_response_test_" + std::to_string(getpid()) + "_" + info->name();
        ModuleRT::response_shm_unlink(name);
    }
    void TearDown() override { ModuleRT::response_shm_unlink(name); }

    int spawn_helper(const char* filter)
    {
        char executable[4096];
        const ssize_t length = readlink("/proc/self/exe", executable, sizeof(executable) - 1);
        if (length < 0)
        {
            throw std::runtime_error("cannot find standalone shared memory test executable");
        }
        executable[length] = '\0';
        std::string option = std::string("--gtest_filter=") + filter;
        char* arguments[] = {executable, &option[0], nullptr};
        std::string selected = "ABACUS_RESPONSE_SHM_TEST_NAME=" + name;
        std::vector<char*> environment;
        const std::string key = "ABACUS_RESPONSE_SHM_TEST_NAME=";
        for (char** entry = environ; *entry != nullptr; ++entry)
        {
            if (std::string(*entry).find(key) != 0)
            {
                environment.push_back(*entry);
            }
        }
        environment.push_back(&selected[0]);
        environment.push_back(nullptr);
        pid_t process = 0;
        const int spawned = posix_spawn(&process, executable, nullptr, nullptr, arguments, environment.data());
        if (spawned != 0)
        {
            throw std::runtime_error("cannot spawn native shared memory test helper");
        }
        int status = 0;
        if (waitpid(process, &status, 0) != process || !WIFEXITED(status))
        {
            throw std::runtime_error("shared memory test helper did not exit normally");
        }
        return WEXITSTATUS(status);
    }

    std::string name;
};

TEST(ResponseSharedMemoryHelper, ReadsNativePayloadInIndependentProcess)
{
    const char* selected = std::getenv("ABACUS_RESPONSE_SHM_TEST_NAME");
    if (selected == nullptr)
    {
        GTEST_SKIP() << "helper is selected by native process test";
    }
    const auto image = ModuleRT::response_shm_read(selected, identity());
    double values[3] = {};
    image.field("rho").copy_real64(values, 3);
    EXPECT_EQ(values[0], 1.25);
    EXPECT_EQ(values[1], -2.5);
    EXPECT_EQ(values[2], 1.e-250);
    values[0] = 999;
}

TEST(ResponseSharedMemoryHelper, PublishesPayloadThenExits)
{
    const char* selected = std::getenv("ABACUS_RESPONSE_SHM_TEST_NAME");
    if (selected == nullptr)
    {
        GTEST_SKIP() << "helper is selected by native process test";
    }
    ModuleRT::response_shm_publish(selected, sample());
}

TEST_F(ResponseSharedMemory, ExchangesReadOnlyMotherAcrossIndependentProcesses)
{
    ModuleRT::response_shm_publish(name, sample());
    const int descriptor = shm_open(name.c_str(), O_RDONLY, 0);
    ASSERT_GE(descriptor, 0);
    struct stat status;
    ASSERT_EQ(fstat(descriptor, &status), 0);
    EXPECT_EQ(status.st_mode & (S_IWUSR | S_IWGRP | S_IWOTH), 0u);
    close(descriptor);
    EXPECT_EQ(spawn_helper("ResponseSharedMemoryHelper.ReadsNativePayloadInIndependentProcess"), 0);
    const auto mother = ModuleRT::response_shm_read(name, identity());
    double values[3] = {};
    mother.field("rho").copy_real64(values, 3);
    EXPECT_EQ(values[0], 1.25);
}

TEST_F(ResponseSharedMemory, SurvivesProducerExitUntilExplicitCleanup)
{
    EXPECT_EQ(spawn_helper("ResponseSharedMemoryHelper.PublishesPayloadThenExits"), 0);
    EXPECT_NO_THROW(ModuleRT::response_shm_read(name, identity()));
    ModuleRT::response_shm_unlink(name);
    EXPECT_THROW(ModuleRT::response_shm_read(name, identity()), std::runtime_error);
    EXPECT_NO_THROW(ModuleRT::response_shm_unlink(name));
}

TEST_F(ResponseSharedMemory, RejectsExistingNameAndForeignRankWithoutOverwriting)
{
    ModuleRT::response_shm_publish(name, sample());
    EXPECT_THROW(ModuleRT::response_shm_publish(name, sample()), std::runtime_error);
    auto wrong = identity();
    wrong.mpi_size = 2;
    wrong.mpi_rank = 1;
    EXPECT_THROW(ModuleRT::response_shm_read(name, wrong), std::invalid_argument);
    EXPECT_NO_THROW(ModuleRT::response_shm_read(name, identity()));
    EXPECT_THROW(ModuleRT::response_shm_read(name, identity(), 24), std::invalid_argument);
}

TEST_F(ResponseSharedMemory, RejectsInvalidNamesAndTruncatedObjects)
{
    EXPECT_THROW(ModuleRT::response_shm_publish("bad", sample()), std::invalid_argument);
    EXPECT_THROW(ModuleRT::response_shm_publish("/bad/name", sample()), std::invalid_argument);
    EXPECT_THROW(ModuleRT::response_shm_unlink("/bad name"), std::invalid_argument);
    const int descriptor = shm_open(name.c_str(), O_CREAT | O_EXCL | O_RDWR, S_IRUSR | S_IWUSR);
    ASSERT_GE(descriptor, 0);
    ASSERT_EQ(ftruncate(descriptor, 8), 0);
    close(descriptor);
    EXPECT_THROW(ModuleRT::response_shm_read(name, identity()), std::invalid_argument);
}
#else
TEST(ResponseSharedMemory, ExplicitlyReportsUnsupportedPlatform)
{
    EXPECT_THROW(ModuleRT::response_shm_publish("/valid_name", sample()), std::runtime_error);
    EXPECT_THROW(ModuleRT::response_shm_read("/valid_name", identity()), std::runtime_error);
}
#endif
}
