#include "response_worker_request.h"
#include "source_io/module_parameter/input_parameter.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace
{
std::string trim(const std::string& value)
{
    const std::size_t first = value.find_first_not_of(" \t\r");
    if (first == std::string::npos)
    {
        return std::string();
    }
    const std::size_t last = value.find_last_not_of(" \t\r");
    return value.substr(first, last - first + 1);
}

std::uint64_t unsigned_value(const std::string& value, const std::string& key)
{
    if (value.empty())
    {
        throw std::invalid_argument("Missing unsigned response worker value: " + key);
    }
    std::uint64_t result = 0;
    for (const char character : value)
    {
        if (character < '0' || character > '9')
        {
            throw std::invalid_argument("Invalid unsigned response worker value: " + key);
        }
        const unsigned int digit = static_cast<unsigned int>(character - '0');
        const std::uint64_t remaining = std::numeric_limits<std::uint64_t>::max() - digit;
        if (result > remaining / 10)
        {
            throw std::overflow_error("Response worker value overflow: " + key);
        }
        result = result * 10 + digit;
    }
    return result;
}

int integer_value(const std::string& value, const std::string& key)
{
    const std::uint64_t result = unsigned_value(value, key);
    const std::uint64_t maximum = static_cast<std::uint64_t>(std::numeric_limits<int>::max());
    if (result > maximum)
    {
        throw std::overflow_error("Response worker integer overflow: " + key);
    }
    return static_cast<int>(result);
}

std::vector<int> force_sample_steps(const std::string& value, const int propagation_steps)
{
    const std::size_t maximum_samples = 4096;
    std::vector<int> result;
    std::size_t begin = 0;
    while (begin < value.size())
    {
        if (result.size() == maximum_samples)
        {
            throw std::invalid_argument("Oversized response force sample selection");
        }
        const std::size_t separator = value.find(',', begin);
        const std::size_t length = separator == std::string::npos ? std::string::npos : separator - begin;
        const std::string token = value.substr(begin, length);
        if (token.empty() || (token.size() > 1 && token.front() == '0'))
        {
            throw std::invalid_argument("Noncanonical response force sample step");
        }
        const int step = integer_value(token, "force_sample_steps");
        if (step > propagation_steps || (!result.empty() && step <= result.back()))
        {
            throw std::invalid_argument("Response force sample steps must increase within propagation bounds");
        }
        result.push_back(step);
        if (separator == std::string::npos)
        {
            break;
        }
        begin = separator + 1;
        if (begin == value.size())
        {
            throw std::invalid_argument("Empty response force sample step");
        }
    }
    if (result.size() < 3 || result.front() != 0 || result.back() != propagation_steps)
    {
        throw std::invalid_argument("At least three response force samples must include initial and final steps");
    }
    return result;
}

bool hexadecimal(const std::string& value, const std::size_t expected)
{
    if (value.size() != expected)
    {
        return false;
    }
    for (const char character : value)
    {
        if (!std::isxdigit(static_cast<unsigned char>(character)))
        {
            return false;
        }
    }
    return true;
}

void require_absolute(const std::string& path, const std::string& field)
{
    if (path.empty() || path.front() != '/' || path.find('\0') != std::string::npos)
    {
        throw std::invalid_argument("Response worker requires an absolute POSIX path: " + field);
    }
}

std::string native_restart_directory(const std::string& path, const std::string& field)
{
    require_absolute(path, field);
    if (path.size() < 2 || path.size() > 4000)
    {
        throw std::invalid_argument("Invalid response native restart directory: " + field);
    }
    for (const unsigned char character : path)
    {
        if (character < 32 || character == 127 || character == '\\')
        {
            throw std::invalid_argument("Invalid response native restart path character: " + field);
        }
    }
    std::size_t begin = 1;
    while (begin < path.size())
    {
        const std::size_t end = path.find('/', begin);
        const std::size_t length = end == std::string::npos ? end : end - begin;
        const std::string part = path.substr(begin, length);
        if (part.empty() || part == "." || part == "..")
        {
            throw std::invalid_argument("Response native restart directory must be canonical: " + field);
        }
        if (end == std::string::npos)
        {
            break;
        }
        begin = end + 1;
    }
    if (path.back() == '/')
    {
        return path;
    }
    return path + '/';
}
} // namespace

namespace ModuleRT
{
std::string response_periodic_restart_path(const ResponseWorkerRequest& request,
                                         const int electronic_step,
                                         const int output_interval)
{
    if (request.native_restart_dir.empty() || output_interval <= 0
        || electronic_step <= 0 || electronic_step >= request.propagation_steps
        || electronic_step % output_interval != 0)
    {
        return std::string();
    }
    std::string base = request.native_restart_dir;
    if (base.back() == '/')
    {
        base.pop_back();
    }
    return base + "-step" + std::to_string(electronic_step) + "/";
}

ResponseWorkerRequest::ResponseWorkerRequest(const std::vector<int>& force_sample_steps)
    : force_sample_steps_(force_sample_steps)
{
}

bool ResponseWorkerRequest::samples_force_at(const int electronic_step) const
{
    if (electronic_step < 0 || electronic_step > propagation_steps)
    {
        throw std::invalid_argument("Response force observation step is outside propagation bounds");
    }
    return force_sample_steps_.empty()
        || std::binary_search(force_sample_steps_.begin(), force_sample_steps_.end(), electronic_step);
}

ResponseWorkerRequest read_response_worker_request(const std::string& path)
{
    std::ifstream input(path.c_str(), std::ios::binary);
    if (!input)
    {
        throw std::runtime_error("Cannot open response worker request");
    }
    const std::set<std::string> required = {
        "schema", "role", "snapshot_prefix", "source_id", "ready_path", "release_path", "branch_id",
        "propagation_steps", "mpi_ranks", "timeout_seconds", "output_path", "max_snapshot_bytes", "kpoint_mode"};
    std::set<std::string> allowed = required;
    allowed.insert("force_sample_steps");
    allowed.insert("detach_snapshot");
    allowed.insert("berry_sample_on_force_steps");
    allowed.insert("native_restart_dir");
    allowed.insert("resume_native_restart_dir");
    allowed.insert("resume_step");
    std::map<std::string, std::string> values;
    std::string line;
    std::size_t bytes = 0;
    while (std::getline(input, line))
    {
        bytes += line.size() + 1;
        if (bytes > 65536 || line.find('\0') != std::string::npos)
        {
            throw std::invalid_argument("Oversized or binary response worker control record");
        }
        if (!line.empty() && line.back() == '\r')
        {
            line.pop_back();
        }
        if (trim(line).empty())
        {
            continue;
        }
        const std::size_t separator = line.find('=');
        if (separator == std::string::npos)
        {
            throw std::invalid_argument("Response worker controls require key=value");
        }
        const std::string key = trim(line.substr(0, separator));
        const std::string raw_value = line.substr(separator + 1);
        const std::string value = trim(raw_value);
        if (allowed.count(key) == 0 || value.empty() || !values.emplace(key, value).second)
        {
            throw std::invalid_argument("Unknown, empty or duplicate response worker field: " + key);
        }
        if (key == "force_sample_steps" && raw_value != value)
        {
            throw std::invalid_argument("Noncanonical whitespace in response force sample selection");
        }
    }
    for (const std::string& key : required)
    {
        if (values.count(key) == 0)
        {
            throw std::invalid_argument("Missing response worker field: " + key);
        }
    }
    if (!input.eof() || values.at("schema") != "abacus.rt-response.worker.v2")
    {
        throw std::invalid_argument("Incomplete or unsupported response worker protocol");
    }
    const int propagation_steps = integer_value(values.at("propagation_steps"), "propagation_steps");
    std::vector<int> selection;
    if (values.count("force_sample_steps") != 0)
    {
        if (values.at("role") != "branch")
        {
            throw std::invalid_argument("Only response branches may select force sample steps");
        }
        selection = force_sample_steps(values.at("force_sample_steps"), propagation_steps);
    }
    ResponseWorkerRequest result(selection);
    if (values.count("berry_sample_on_force_steps") != 0)
    {
        if (selection.empty() || values.at("berry_sample_on_force_steps") != "1")
        {
            throw std::invalid_argument("Sparse Berry requires a branch force schedule and canonical value 1");
        }
        result.berry_sample_on_force_steps = true;
    }
    result.role = values.at("role");
    if (result.role != "producer" && result.role != "branch" && result.role != "cleanup")
    {
        throw std::invalid_argument("Unknown response worker role");
    }
    result.kpoint_mode = values.at("kpoint_mode");
    if ((result.kpoint_mode != "full_bz" && result.kpoint_mode != "field_subgroup")
        || (result.role != "branch" && result.kpoint_mode != "full_bz"))
    {
        throw std::invalid_argument("Unsupported response worker role/kpoint_mode combination");
    }
    result.snapshot_prefix = values.at("snapshot_prefix");
    const std::string prefix = "/abacus_rtresponse_";
    if (result.snapshot_prefix.compare(0, prefix.size(), prefix) != 0
        || !hexadecimal(result.snapshot_prefix.substr(prefix.size()), 32))
    {
        throw std::invalid_argument("Invalid response snapshot prefix");
    }
    result.source_id = values.at("source_id");
    if (!hexadecimal(result.source_id, 64))
    {
        throw std::invalid_argument("Response worker source_id must be a SHA256 identity");
    }
    result.ready_path = values.at("ready_path");
    result.release_path = values.at("release_path");
    result.output_path = values.at("output_path");
    require_absolute(result.ready_path, "ready_path");
    require_absolute(result.release_path, "release_path");
    require_absolute(result.output_path, "output_path");
    result.branch_id = values.at("branch_id");
    if (result.branch_id.size() > 128)
    {
        throw std::invalid_argument("Oversized branch identity");
    }
    for (const char character : result.branch_id)
    {
        const bool permitted = std::isalnum(static_cast<unsigned char>(character))
            || character == '_' || character == '-' || character == '.';
        if (!permitted)
        {
            throw std::invalid_argument("Invalid response branch identity");
        }
    }
    result.propagation_steps = propagation_steps;
    result.mpi_ranks = integer_value(values.at("mpi_ranks"), "mpi_ranks");
    result.timeout_seconds = integer_value(values.at("timeout_seconds"), "timeout_seconds");
    result.max_snapshot_bytes = unsigned_value(values.at("max_snapshot_bytes"), "max_snapshot_bytes");
    if (values.count("detach_snapshot") != 0)
    {
        if (result.role != "producer" || (values.at("detach_snapshot") != "0" && values.at("detach_snapshot") != "1"))
        {
            throw std::invalid_argument("detach_snapshot is only a canonical producer boolean");
        }
        result.detach_snapshot = values.at("detach_snapshot") == "1";
    }
    const bool branch = result.role == "branch";
    if (result.mpi_ranks < 1 || result.timeout_seconds < 1 || result.max_snapshot_bytes < 1
        || (branch && result.propagation_steps < 1) || (!branch && result.propagation_steps != 0))
    {
        throw std::invalid_argument("Invalid response worker lifecycle bounds");
    }
    const bool output_restart = values.count("native_restart_dir") != 0;
    const bool input_restart = values.count("resume_native_restart_dir") != 0;
    const bool resume_step = values.count("resume_step") != 0;
    if ((!branch && (output_restart || input_restart || resume_step)) || input_restart != resume_step)
    {
        throw std::invalid_argument("Native restart controls require a branch and paired resume directory/step");
    }
    if (output_restart)
    {
        result.native_restart_dir = native_restart_directory(values.at("native_restart_dir"), "native_restart_dir");
    }
    if (input_restart)
    {
        result.resume_native_restart_dir = native_restart_directory(values.at("resume_native_restart_dir"),
                                                                    "resume_native_restart_dir");
        result.resume_step = integer_value(values.at("resume_step"), "resume_step");
        if (result.resume_step <= 0 || result.resume_step >= result.propagation_steps
            || result.resume_native_restart_dir == result.native_restart_dir)
        {
            throw std::invalid_argument("Invalid response native restart resume step or output directory");
        }
    }
    return result;
}

std::string response_rank_segment_name(const std::string& prefix, const int rank)
{
    if (rank < 0)
    {
        throw std::invalid_argument("Negative response worker rank");
    }
    return prefix + "_rank_" + std::to_string(rank);
}

void require_response_restart_input(const ResponseWorkerRequest& request, const Input_para& input)
{
    if (request.resume_native_restart_dir.empty())
    {
        if (input.mdp.md_restart || input.init_wfc == "file")
        {
            throw std::invalid_argument("Response INPUT requests a restart without a native resume request");
        }
        return;
    }
    if (request.role != "branch" || !input.mdp.md_restart
        || input.init_wfc != "file" || input.init_wfc_file_format != "binary")
    {
        throw std::invalid_argument("Native response resume requires md_restart and binary file initialization");
    }
    const std::string read_directory = native_restart_directory(input.read_file_dir, "INPUT read_file_dir");
    if (read_directory != request.resume_native_restart_dir)
    {
        throw std::invalid_argument("Response INPUT read_file_dir differs from the requested native restart directory");
    }
}

std::string response_json_string(const std::string& value)
{
    std::ostringstream result;
    result << '"';
    for (const char character : value)
    {
        const unsigned char byte = static_cast<unsigned char>(character);
        if (character == '"' || character == '\\')
        {
            result << '\\' << character;
        }
        else if (byte < 32)
        {
            throw std::invalid_argument("Control character in response JSON metadata");
        }
        else
        {
            result << character;
        }
    }
    result << '"';
    return result.str();
}
} // namespace ModuleRT
