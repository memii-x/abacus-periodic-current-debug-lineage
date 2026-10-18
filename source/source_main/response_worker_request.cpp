#include "response_worker_request.h"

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
} // namespace

namespace ModuleRT
{
ResponseWorkerRequest read_response_worker_request(const std::string& path)
{
    std::ifstream input(path.c_str(), std::ios::binary);
    if (!input)
    {
        throw std::runtime_error("Cannot open response worker request");
    }
    const std::set<std::string> allowed = {
        "schema", "role", "snapshot_prefix", "source_id", "ready_path", "release_path", "branch_id",
        "propagation_steps", "mpi_ranks", "timeout_seconds", "output_path", "max_snapshot_bytes", "kpoint_mode"};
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
        line = trim(line);
        if (line.empty())
        {
            continue;
        }
        const std::size_t separator = line.find('=');
        if (separator == std::string::npos)
        {
            throw std::invalid_argument("Response worker controls require key=value");
        }
        const std::string key = trim(line.substr(0, separator));
        const std::string value = trim(line.substr(separator + 1));
        if (allowed.count(key) == 0 || value.empty() || !values.emplace(key, value).second)
        {
            throw std::invalid_argument("Unknown, empty or duplicate response worker field: " + key);
        }
    }
    if (!input.eof() || values.size() != allowed.size()
        || values.at("schema") != "abacus.rt-response.worker.v2")
    {
        throw std::invalid_argument("Incomplete or unsupported response worker protocol");
    }
    ResponseWorkerRequest result;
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
    result.propagation_steps = integer_value(values.at("propagation_steps"), "propagation_steps");
    result.mpi_ranks = integer_value(values.at("mpi_ranks"), "mpi_ranks");
    result.timeout_seconds = integer_value(values.at("timeout_seconds"), "timeout_seconds");
    result.max_snapshot_bytes = unsigned_value(values.at("max_snapshot_bytes"), "max_snapshot_bytes");
    const bool branch = result.role == "branch";
    if (result.mpi_ranks < 1 || result.timeout_seconds < 1 || result.max_snapshot_bytes < 1
        || (branch && result.propagation_steps < 1) || (!branch && result.propagation_steps != 0))
    {
        throw std::invalid_argument("Invalid response worker lifecycle bounds");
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
