#ifndef MODULE_IO_WFC_NAO_TAR_H
#define MODULE_IO_WFC_NAO_TAR_H

#include <cstdint>
#include <cstdio>
#include <iosfwd>
#include <string>
#include <vector>

namespace ModuleIO
{
namespace wfc_tar
{
enum class Storage { Files, Archive, Conflict };

bool full_grid(const std::vector<int>& mapping, int nk, int total);
std::uint64_t record_size(int orbitals, int bands);
std::string path(const std::string& directory, int step);
Storage inspect(const std::string& directory, int step, bool creating);

class Writer
{
  public:
    Writer() = default;
    Writer(const Writer&) = delete;
    Writer& operator=(const Writer&) = delete;
    ~Writer();
    void cancel();
    bool open(const std::string& archive);
    bool begin(const std::string& member, std::uint64_t size);
    void write(const char* data, std::size_t length);
    bool end();
    bool publish();

  private:
    std::string target_;
    std::string partial_;
    std::FILE* file_ = nullptr;
    std::vector<char> buffer_;
    std::uint64_t remaining_ = 0;
    std::size_t padding_ = 0;
    bool valid_ = false;
};

bool read_header(std::ifstream& stream, const std::string& member, std::uint64_t& size);
bool finish_record(std::ifstream& stream, std::uint64_t size, std::uint64_t consumed, bool last);
} // namespace wfc_tar
} // namespace ModuleIO
#endif
