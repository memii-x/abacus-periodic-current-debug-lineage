#include "wfc_nao_tar.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cstring>
#include <fstream>
#include <sys/stat.h>
#ifdef _WIN32
#include <io.h>
#else
#include <dirent.h>
#endif

namespace ModuleIO
{
namespace wfc_tar
{
namespace
{
using Block = std::array<char, 512>;
const char zeros[1024] = {};
const std::uint64_t max_size = 077777777777ULL;

std::string suffix(int step)
{
    return "g" + std::to_string(1LL + step) + "_nao";
}

bool loose_name(const std::string& name, const std::string& tail)
{
    const auto split = name.find_first_not_of("0123456789", 3);
    if (name.compare(0, 3, "wfk") != 0 || split == std::string::npos || split == 3)
    {
        return false;
    }
    // Both spin channels and spinors share one generation with the
    // scalar naming scheme. A matching loose record makes it ambiguous.
    const auto first = name.compare(split, 2, "s1") == 0 || name.compare(split, 2, "s2") == 0
                       || name.compare(split, 2, "s4") == 0 ? split + 2 : split;
    return name.compare(first, std::string::npos, tail) == 0;
}

// One directory listing per archive. Probing every possible k individually
// would restore the metadata round trips that dominate on network mounts.
bool no_loose_files(const std::string& directory, int step)
{
    const std::string tail = suffix(step) + ".dat";
#ifdef _WIN32
    struct _finddata_t item;
    const std::string pattern = directory + "*";
    const auto handle = _findfirst(pattern.c_str(), &item);
    if (handle == -1)
    {
        return false;
    }
    bool clean = true;
    do
    {
        if (loose_name(item.name, tail))
        {
            clean = false;
            break;
        }
    } while (_findnext(handle, &item) == 0);
    clean = clean && errno == ENOENT;
    return _findclose(handle) == 0 && clean;
#else
    DIR* entries = opendir(directory.c_str());
    if (!entries)
    {
        return false;
    }
    bool clean = false;
    for (;;)
    {
        errno = 0;
        const dirent* item = readdir(entries);
        if (!item)
        {
            clean = errno == 0;
            break;
        }
        if (loose_name(item->d_name, tail))
        {
            break;
        }
    }
    return closedir(entries) == 0 && clean;
#endif
}

std::size_t padding(std::uint64_t size)
{
    return (512 - size % 512) % 512;
}

// A canonical ustar header allows a strict comparison on restart, including
// name, type, checksum and all unused fields. No paths are ever extracted.
bool make_header(Block& block, const std::string& member, std::uint64_t size)
{
    if (member.empty() || member.size() >= 100 || member.find_first_of("/\\") != std::string::npos
        || size == 0 || size > max_size)
    {
        return false;
    }
    block.fill(0);
    char* data = block.data();
    std::memcpy(data, member.data(), member.size());
    std::memcpy(data + 100, "0000644", 7);
    std::memcpy(data + 108, "0000000", 7);
    std::memcpy(data + 116, "0000000", 7);
    std::snprintf(data + 124, 12, "%011llo", static_cast<unsigned long long>(size));
    std::memcpy(data + 136, "00000000000", 11);
    std::memset(data + 148, ' ', 8);
    data[156] = '0';
    std::memcpy(data + 257, "ustar", 5);
    std::memcpy(data + 263, "00", 2);
    unsigned int sum = 0;
    for (unsigned char byte : block)
    {
        sum += byte;
    }
    std::snprintf(data + 148, 7, "%06o", sum);
    return true;
}
} // namespace

bool full_grid(const std::vector<int>& mapping, int nk, int total)
{
    if (nk <= 1 || nk != total || mapping.size() != static_cast<std::size_t>(nk))
    {
        return false;
    }
    for (int k = 0; k < nk; ++k)
    {
        if (mapping[k] != k)
        {
            return false;
        }
    }
    return true;
}

std::uint64_t record_size(int orbitals, int bands)
{
    if (orbitals <= 0 || bands <= 0)
    {
        return 0;
    }
    const std::uint64_t header = 3 * sizeof(int) + 3 * sizeof(double);
    const std::uint64_t band = sizeof(int) + 2ULL * sizeof(double) * (1ULL + orbitals);
    if (static_cast<std::uint64_t>(bands) > (max_size - header) / band)
    {
        return 0;
    }
    return header + band * bands;
}

std::string path(const std::string& directory, int step)
{
    return directory + "wf" + suffix(step) + ".tar";
}

Storage inspect(const std::string& directory, int step, bool creating)
{
    const std::string archive = path(directory, step);
#ifdef _WIN32
    struct _stat info;
    const bool exists = _stat(archive.c_str(), &info) == 0;
#else
    struct stat info;
    const bool exists = lstat(archive.c_str(), &info) == 0;
#endif
    if (!exists && errno != ENOENT)
    {
        return Storage::Conflict;
    }
    // An interrupted replacement can coexist with an older complete generation.
    {
        const std::string partial = archive + ".part";
#ifdef _WIN32
        const bool busy = _stat(partial.c_str(), &info) == 0;
#else
        const bool busy = lstat(partial.c_str(), &info) == 0;
#endif
        if (busy || errno != ENOENT)
        {
            return Storage::Conflict;
        }
    }
#ifndef _WIN32
    if (exists && (stat(archive.c_str(), &info) != 0 || !S_ISREG(info.st_mode)))
    {
        return Storage::Conflict;
    }
#endif
    if ((creating || exists) && !no_loose_files(directory, step))
    {
        return Storage::Conflict;
    }
    return exists ? Storage::Archive : Storage::Files;
}

Writer::~Writer()
{
    cancel();
}

void Writer::cancel()
{
    if (file_)
    {
        std::fclose(file_);
        file_ = nullptr;
        staged_ = true;
    }
    if (staged_)
    {
        std::remove(partial_.c_str());
        staged_ = false;
    }
}

bool Writer::open(const std::string& archive)
{
    if (file_ || staged_) { return false; }
    target_ = archive;
    partial_ = archive + ".part";
    buffer_.resize(2 * 1024 * 1024);
    file_ = std::fopen(partial_.c_str(), "wbx");
    valid_ = file_ && std::setvbuf(file_, buffer_.data(), _IOFBF, buffer_.size()) == 0;
    return valid_;
}

bool Writer::begin(const std::string& member, std::uint64_t size)
{
    Block block;
    valid_ = valid_ && make_header(block, member, size)
             && std::fwrite(block.data(), 1, block.size(), file_) == block.size();
    remaining_ = size;
    padding_ = padding(size);
    return valid_;
}

void Writer::write(const char* data, std::size_t length)
{
    valid_ = valid_ && length <= remaining_ && std::fwrite(data, 1, length, file_) == length;
    if (valid_)
    {
        remaining_ -= length;
    }
}

bool Writer::end()
{
    valid_ = valid_ && remaining_ == 0 && std::fwrite(zeros, 1, padding_, file_) == padding_;
    return valid_;
}

bool Writer::close_part()
{
    if (!file_)
    {
        return false;
    }
    const bool complete = valid_ && std::fwrite(zeros, 1, sizeof(zeros), file_) == sizeof(zeros)
                          && std::fflush(file_) == 0 && !std::ferror(file_);
    const bool closed = file_ && std::fclose(file_) == 0;
    file_ = nullptr;
    staged_ = complete && closed;
    if (!staged_) { std::remove(partial_.c_str()); }
    return staged_;
}

bool Writer::commit()
{
    if (!staged_) { return false; }
    if (std::rename(partial_.c_str(), target_.c_str()) != 0)
    {
        cancel();
        return false;
    }
    staged_ = false;
    return true;
}

bool Writer::publish()
{
    return close_part() && commit();
}

bool read_header(std::ifstream& stream, const std::string& member, std::uint64_t& size)
{
    Block block;
    if (!stream.read(block.data(), block.size()))
    {
        return false;
    }
    size = 0;
    for (int i = 124; i < 135; ++i)
    {
        if (block[i] < '0' || block[i] > '7')
        {
            return false;
        }
        size = 8 * size + (block[i] - '0');
    }
    Block expected;
    return make_header(expected, member, size) && block == expected;
}

bool finish_record(std::ifstream& stream, std::uint64_t size, std::uint64_t consumed, bool last)
{
    if (!consumed || consumed > size)
    {
        return false;
    }
    if (consumed < size)
    {
        const auto skipped = static_cast<std::streamoff>(size - consumed);
        stream.seekg(skipped, std::ios::cur);
    }
    char tail[1536];
    const std::size_t count = padding(size) + (last ? sizeof(zeros) : 0);
    if (!stream.read(tail, count) || !std::all_of(tail, tail + count, [](char c) { return c == 0; }))
    {
        return false;
    }
    return !last || (stream.peek() == std::char_traits<char>::eof() && !stream.bad());
}
} // namespace wfc_tar
} // namespace ModuleIO
