#pragma once

#include <fstream>
#include <new>
#include <sstream>
#include <string>
#include <vector>

namespace ModuleIO
{
// Single writer for an MD invocation. Only the writing rank opens a file.
class RtEigStream
{
  public:
    explicit RtEigStream(bool enabled) : previous_(active())
    {
        active() = enabled ? this : nullptr;
    }
    ~RtEigStream() { active() = previous_; }
    RtEigStream(const RtEigStream&) = delete;
    RtEigStream& operator=(const RtEigStream&) = delete;

    static RtEigStream* current() { return active(); }

    std::ofstream& begin(const std::string& file, bool append)
    {
        if (out_.is_open() && (!append || file != path_))
        {
            out_.close();
        }
        if (!out_.is_open())
        {
            if (buffer_.empty())
            {
                buffer_.resize(256 * 1024);
                out_.rdbuf()->pubsetbuf(buffer_.data(), buffer_.size());
            }
            path_ = file;
            out_.open(file.c_str(), append ? std::ios::app : std::ios::trunc);
        }
        return out_;
    }

    std::ofstream& stream() { return out_; }

    // Only the original stream writes the file. The workers render
    // disjoint consecutive k ranges, with the file's locale.
    template<class Writer>
    static void write_ranges(std::ostream& out, int begin, int end, int workers, const Writer& render)
    {
        if (workers <= 1 || workers > end - begin)
        {
            render(out, begin, end);
            return;
        }
        std::vector<std::string> payload;
        try
        {
            payload.resize(workers);
        }
        catch (const std::bad_alloc&)
        {
            render(out, begin, end);
            return;
        }
        const auto locale = out.getloc();
        const long long count = end - begin;
        int failed = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers) reduction(|:failed)
#endif
        for (int worker = 0; worker < workers; ++worker)
        {
            try
            {
                std::ostringstream stream;
                stream.imbue(locale);
                const int first = begin + count * worker / workers;
                const int last = begin + count * (worker + 1) / workers;
                render(stream, first, last);
                if (!stream) { failed = 1; }
                payload[worker] = stream.str();
            }
            catch (...) { failed = 1; }
        }
        if (failed)
        {
            // No byte of this group has reached the destination yet.
            render(out, begin, end);
            return;
        }
        for (const auto& text : payload) { out.write(text.data(), text.size()); }
    }

  private:
    static RtEigStream*& active()
    {
        static thread_local RtEigStream* slot = nullptr;
        return slot;
    }
    RtEigStream* previous_;
    std::string path_;
    std::vector<char> buffer_;
    std::ofstream out_;
};
} // namespace ModuleIO
