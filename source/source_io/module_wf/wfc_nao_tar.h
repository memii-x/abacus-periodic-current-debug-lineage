#ifndef MODULE_IO_WFC_NAO_TAR_H
#define MODULE_IO_WFC_NAO_TAR_H

#include <cstdint>
#include <cstdio>
#include <iosfwd>
#include <functional>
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

// A force evaluation can overlap closing the temporary archive with the
// observables. Only its last, accepted, paired MD/TD checkpoint is eligible.
// A nested evaluation never inherits permission to use the outer slot.
class FrameOutput
{
  public:
    FrameOutput() : previous_(current()) { owner() = this; }
    ~FrameOutput() { owner() = previous_; }
    FrameOutput(const FrameOutput&) = delete;
    FrameOutput& operator=(const FrameOutput&) = delete;

    static FrameOutput* current()
    {
        return owner();
    }

    void allow(bool enable) { allowed_ = enable; }
    bool available() const { return allowed_ && !archive_; }
    bool pending() const { return bool(archive_); }
    void protect_generation(int step) { protected_step_ = step; }
    bool protected_generation(int step) const { return protected_step_ >= 0 && protected_step_ == step; }

    // The density writer runs on the pool root. Other ranks hold an
    // empty action but enter the same completion vote before the archive.
    void on_density(std::function<bool()>& action) noexcept
    {
        density_.swap(action);
        awaiting_density_ = true;
    }
    bool awaiting_density() const { return awaiting_density_; }
    bool finish_density()
    {
        awaiting_density_ = false;
        if (!run(density_)) { density_failed_ = true; }
        return !density_failed_;
    }

    void on_archive(const std::function<bool()>& commit) { archive_ = commit; }
    template<class Clock>
    void on_clock(const Clock& action) noexcept
    {
        try { clock_ = action; }
        catch (...) { clock_failed_ = true; }
    }

    // The archive and the field marker may have different root ranks.
    // The integrator shares the status between these two calls.
    bool finish_archive() { return ready() && run(archive_); }
    bool finish_clock() { return ready() && run(clock_); }

  private:
    static bool run(std::function<bool()>& task)
    {
        std::function<bool()> work;
        work.swap(task);
        try { return !work || work(); }
        catch (...) { return false; }
    }

    static FrameOutput*& owner()
    {
        static thread_local FrameOutput* instance = nullptr;
        return instance;
    }

    FrameOutput* previous_;
    bool allowed_ = false;
    int protected_step_ = -1;
    bool ready() const { return !awaiting_density_ && !density_failed_ && !clock_failed_; }
    bool clock_failed_ = false;
    bool awaiting_density_ = false;
    bool density_failed_ = false;
    std::function<bool()> density_;
    std::function<bool()> archive_;
    std::function<bool()> clock_;
};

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
    bool close_part();
    bool commit();
    bool publish();

  private:
    std::string target_;
    std::string partial_;
    std::FILE* file_ = nullptr;
    std::vector<char> buffer_;
    std::uint64_t remaining_ = 0;
    std::size_t padding_ = 0;
    bool valid_ = false;
    bool staged_ = false;
};

bool read_header(std::ifstream& stream, const std::string& member, std::uint64_t& size);
bool finish_record(std::ifstream& stream, std::uint64_t size, std::uint64_t consumed, bool last);
} // namespace wfc_tar
} // namespace ModuleIO
#endif
