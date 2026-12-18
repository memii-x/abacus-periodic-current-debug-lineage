#ifndef MODULE_IO_CURRENT_STREAMS_H
#define MODULE_IO_CURRENT_STREAMS_H

#include <fstream>
#include <string>
#include <vector>

namespace ModuleIO
{
// One MD invocation owns a stable set of per-k writers. Every step is
// flushed before the existing collective check. A restart gets new handles.
class CurrentStreams
{
  public:
    CurrentStreams() : previous_(current()) { current() = this; }
    ~CurrentStreams() { current() = previous_; }
    CurrentStreams(const CurrentStreams&) = delete;
    CurrentStreams& operator=(const CurrentStreams&) = delete;

    static CurrentStreams* active() { return current(); }
    bool automatic = false;

    // Keep descriptor headroom for MPI and other writers. This affects
    // handle lifetime only. All records are still flushed every step.
    static bool persistent(int points, int ranks, long limit)
    {
        if (ranks <= 0 || points <= 0) { return false; }
        const long budget = limit > 0 ? limit - limit / 4 : 32;
        const int local = 1 + (points - 1) / ranks;
        return local <= 1024 && local <= budget;
    }

    void prepare(int count)
    {
        if (files_.size() != static_cast<std::size_t>(count))
        {
            close();
            files_ = std::vector<Writer>(count);
        }
    }

    std::ofstream& stream(int slot, const std::string& path)
    {
        Writer& writer = files_[slot];
        if (writer.path != path)
        {
            if (writer.file.is_open()) { writer.file.close(); }
            writer.file.exceptions(std::ios::failbit | std::ios::badbit);
            writer.file.open(path, std::ios::app);
            writer.path = path;
        }
        return writer.file;
    }

    void close()
    {
        for (Writer& writer : files_)
        {
            if (writer.file.is_open()) { writer.file.close(); }
        }
        files_.clear();
    }

  private:
    static CurrentStreams*& current()
    {
        static thread_local CurrentStreams* context = nullptr;
        return context;
    }
    struct Writer
    {
        std::string path;
        std::ofstream file;
    };
    CurrentStreams* previous_;
    std::vector<Writer> files_;
};
} // namespace ModuleIO
#endif
