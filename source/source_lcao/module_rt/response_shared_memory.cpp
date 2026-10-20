#include "response_shared_memory.h"

#include <cerrno>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

#if defined(__linux__)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace
{
void validate_name(const std::string& name)
{
    if (name.size() < 2 || name.size() > 240 || name[0] != '/' || name.find('/', 1) != std::string::npos)
    {
        throw std::invalid_argument("invalid response shared memory name");
    }
    for (std::size_t index = 1; index < name.size(); ++index)
    {
        const char value = name[index];
        const bool letter = (value >= 'a' && value <= 'z') || (value >= 'A' && value <= 'Z');
        const bool digit = value >= '0' && value <= '9';
        if (!letter && !digit && value != '_' && value != '-' && value != '.')
        {
            throw std::invalid_argument("unsupported response shared memory name character");
        }
    }
}

#if defined(__linux__)
std::runtime_error system_error(const std::string& operation)
{
    const int error = errno;
    const std::string message = operation + ": " + std::strerror(error);
    return std::runtime_error(message);
}

class Mapping
{
  public:
    explicit Mapping(int fd) : fd_(fd) {}
    ~Mapping()
    {
        if (address_ != MAP_FAILED)
        {
            munmap(address_, size_);
        }
        close(fd_);
    }

    void map(std::size_t size, int protection)
    {
        address_ = mmap(nullptr, size, protection, MAP_SHARED, fd_, 0);
        if (address_ == MAP_FAILED)
        {
            throw system_error("response shm mmap");
        }
        size_ = size;
    }

    void* address() const { return address_; }

  private:
    Mapping(const Mapping&) = delete;
    Mapping& operator=(const Mapping&) = delete;
    int fd_;
    void* address_ = MAP_FAILED;
    std::size_t size_ = 0;
};
#endif

enum class IdentityReadStage { strict, preliminary_derivation };

ModuleRT::ResponseMemoryImage read_response_image(
    const std::string& name,
    const ModuleRT::ResponseMemoryIdentity& expected,
    std::size_t max_bytes,
    IdentityReadStage stage)
{
    validate_name(name);
#if defined(__linux__)
    const int descriptor = shm_open(name.c_str(), O_RDONLY | O_CLOEXEC, 0);
    if (descriptor == -1)
    {
        throw system_error("response shm open read-only");
    }
    Mapping mapping(descriptor);
    struct stat status;
    if (fstat(descriptor, &status) != 0)
    {
        throw system_error("response shm stat");
    }
    const std::uint64_t hard_max_bytes = UINT64_C(64) * 1024 * 1024 * 1024;
    if (status.st_size < 24 || static_cast<std::uint64_t>(status.st_size) > max_bytes
        || static_cast<std::uint64_t>(status.st_size) > hard_max_bytes
        || static_cast<std::uint64_t>(status.st_size) > std::numeric_limits<std::size_t>::max())
    {
        throw std::invalid_argument("response shm payload length is unsupported");
    }
    const std::size_t size = static_cast<std::size_t>(status.st_size);
    mapping.map(size, PROT_READ);
    ModuleRT::ResponseMemoryImage result = ModuleRT::ResponseMemoryImage::decode(mapping.address(), size);
    if (stage == IdentityReadStage::strict)
    {
        result.validate_identity(expected);
    }
    else
    {
        const auto& source = result.identity();
        if (source.backend_commit != expected.backend_commit || source.backend_abi != expected.backend_abi
            || source.material_fingerprint != expected.material_fingerprint || source.mpi_size != expected.mpi_size
            || source.mpi_rank != expected.mpi_rank || source.pool_size != expected.pool_size
            || source.pool_rank != expected.pool_rank || expected.layout_fingerprint.empty())
        {
            throw std::invalid_argument("response derivation preliminary backend/material/rank identity mismatch");
        }
    }
    return result;
#else
    (void)expected;
    (void)max_bytes;
    (void)stage;
    throw std::runtime_error("response native shared memory requires Linux");
#endif
}
}

namespace ModuleRT
{
void response_shm_publish(const std::string& name, const ResponseMemoryImage& image)
{
    validate_name(name);
#if defined(__linux__)
    const std::vector<unsigned char> bytes = image.encode();
    if (bytes.size() > static_cast<std::uint64_t>(std::numeric_limits<off_t>::max()))
    {
        throw std::overflow_error("response shm object exceeds off_t");
    }
    const int descriptor = shm_open(name.c_str(), O_CREAT | O_EXCL | O_RDWR | O_CLOEXEC, S_IRUSR | S_IWUSR);
    if (descriptor == -1)
    {
        throw system_error("response shm create");
    }
    try
    {
        Mapping mapping(descriptor);
        const off_t length = static_cast<off_t>(bytes.size());
        if (ftruncate(descriptor, length) != 0)
        {
            throw system_error("response shm resize");
        }
        const int protection = PROT_READ | PROT_WRITE;
        mapping.map(bytes.size(), protection);
        std::memcpy(mapping.address(), bytes.data(), bytes.size());
        if (mprotect(mapping.address(), bytes.size(), PROT_READ) != 0)
        {
            throw system_error("response shm protect");
        }
        if (fchmod(descriptor, S_IRUSR) != 0)
        {
            throw system_error("response shm permissions");
        }
    }
    catch (...)
    {
        shm_unlink(name.c_str());
        throw;
    }
#else
    (void)image;
    throw std::runtime_error("response native shared memory requires Linux");
#endif
}

ResponseMemoryImage response_shm_read(const std::string& name, const ResponseMemoryIdentity& expected)
{
    const std::uint64_t ceiling = UINT64_C(64) * 1024 * 1024 * 1024;
    std::size_t max_bytes = std::numeric_limits<std::size_t>::max();
    if (ceiling < max_bytes)
    {
        max_bytes = static_cast<std::size_t>(ceiling);
    }
    return response_shm_read(name, expected, max_bytes);
}

ResponseMemoryImage response_shm_read(const std::string& name,
                                     const ResponseMemoryIdentity& expected,
                                     std::size_t max_bytes)
{
    return read_response_image(name, expected, max_bytes, IdentityReadStage::strict);
}

ResponseMemoryImage response_shm_read_for_derivation(
    const std::string& name,
    const ResponseMemoryIdentity& expected_native_target_identity,
    std::size_t max_bytes)
{
    return read_response_image(name, expected_native_target_identity, max_bytes, IdentityReadStage::preliminary_derivation);
}

void response_shm_unlink(const std::string& name)
{
    validate_name(name);
#if defined(__linux__)
    if (shm_unlink(name.c_str()) != 0 && errno != ENOENT)
    {
        throw system_error("response shm unlink");
    }
#else
    throw std::runtime_error("response native shared memory requires Linux");
#endif
}
}
