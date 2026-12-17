#pragma once

#include <fstream>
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
