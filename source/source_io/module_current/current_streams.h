#ifndef MODULE_IO_CURRENT_STREAMS_H
#define MODULE_IO_CURRENT_STREAMS_H

#include <atomic>
#include <fstream>
#include <future>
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
    ~CurrentStreams()
    {
        if (pending_.valid()) { pending_.wait(); }
        current() = previous_;
    }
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
        if (pending_.valid() || files_.size() != static_cast<std::size_t>(count))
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

    // Called by the owner after the final per-k flush. No MPI in the
    // worker. The original close site joins it before reporting errors.
    void start_close()
    {
        if (files_.empty() || pending_.valid()) { return; }
        try
        {
            pending_ = std::async(std::launch::async, &CurrentStreams::drain, this);
        }
        catch (const std::system_error&)
        {
            // No worker was created. close() will drain all slots.
        }
    }

    bool close()
    {
        const int count = static_cast<int>(files_.size());
        if (count == 0) { return true; }
        int failed = 0;
        // With many k points the usual OpenMP team helps complete any
        // remaining files. Each slot is claimed exactly once.
        if (next_.load(std::memory_order_relaxed) < count)
        {
#ifdef _OPENMP
            const int workers = omp_get_max_threads() < 8 ? omp_get_max_threads() : 8;
#pragma omp parallel num_threads(workers) if(count > 1) reduction(|:failed)
#endif
            {
                if (!drain()) { failed = 1; }
            }
        }
        if (pending_.valid())
        {
            try { if (!pending_.get()) { failed = 1; } }
            catch (const std::exception&) { failed = 1; }
        }
        files_.clear();
        next_.store(0, std::memory_order_relaxed);
        return failed == 0;
    }

  private:
    bool drain()
    {
        bool success = true;
        const int count = static_cast<int>(files_.size());
        for (;;)
        {
            const int i = next_.fetch_add(1, std::memory_order_relaxed);
            if (i >= count) { return success; }
            auto& file = files_[i].file;
            if (!file.is_open()) { continue; }
            try { file.close(); }
            catch (const std::ios_base::failure&) { success = false; }
            if (file.fail()) { success = false; }
        }
    }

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
    std::atomic<int> next_{0};
    std::future<bool> pending_;
};
} // namespace ModuleIO
#endif
