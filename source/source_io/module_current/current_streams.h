#ifndef MODULE_IO_CURRENT_STREAMS_H
#define MODULE_IO_CURRENT_STREAMS_H

#include <fstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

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
            if (!close()) { throw std::ios_base::failure("Cannot close current output"); }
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

    bool close()
    {
        int failed = 0;
        const int count = static_cast<int>(files_.size());
        if (count == 0) { return true; }
#ifdef _OPENMP
        const int workers = omp_get_max_threads() < 8 ? omp_get_max_threads() : 8;
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers) if(count > 1) reduction(|:failed)
#endif
        for (int i = 0; i < count; ++i)
        {
            auto& file = files_[i].file;
            if (!file.is_open()) { continue; }
            // Attempt every close, even when an earlier file reports
            // a delayed write error. The driver reports it collectively.
            try { file.close(); }
            catch (const std::ios_base::failure&) { failed = 1; }
            if (file.fail()) { failed = 1; }
        }
        files_.clear();
        return failed == 0;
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
