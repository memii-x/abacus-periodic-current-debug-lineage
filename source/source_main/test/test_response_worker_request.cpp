#include "../response_worker_request.h"
#include "source_io/module_parameter/input_parameter.h"

#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
std::string request_text()
{
    return "schema=abacus.rt-response.worker.v2\nrole=branch\nkpoint_mode=field_subgroup\n"
        "snapshot_prefix=/abacus_rtresponse_0123456789abcdef0123456789abcdef\n"
        "source_id=0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef\n"
        "ready_path=/tmp/response ready.json\nrelease_path=/tmp/response release.txt\n"
        "branch_id=d00_h00\npropagation_steps=4\nmpi_ranks=2\ntimeout_seconds=60\n"
        "output_path=/tmp/observations.tsv\nmax_snapshot_bytes=1048576\n";
}

void write_file(const std::string& path, const std::string& value)
{
    std::ofstream stream(path.c_str(), std::ios::binary | std::ios::trunc);
    stream << value;
    if (!stream)
    {
        throw std::runtime_error("Cannot write control fixture");
    }
}

void expect_rejection(const std::string& path, const std::string& value)
{
    write_file(path, value);
    try
    {
        ModuleRT::read_response_worker_request(path);
    }
    catch (const std::exception&)
    {
        return;
    }
    throw std::runtime_error("Malformed worker request was accepted");
}

std::string replace_field(std::string text, const std::string& old_value, const std::string& new_value)
{
    const std::size_t at = text.find(old_value);
    if (at == std::string::npos)
    {
        throw std::runtime_error("Missing test field");
    }
    text.replace(at, old_value.size(), new_value);
    return text;
}

std::string consecutive_selection(const int count)
{
    std::string result = "force_sample_steps=";
    for (int step = 0; step < count; ++step)
    {
        if (step != 0)
        {
            result += ',';
        }
        result += std::to_string(step);
    }
    return result + '\n';
}

void check_force_samples(const std::string& path, const std::string& valid)
{
    write_file(path, valid);
    const auto legacy = ModuleRT::read_response_worker_request(path);
    if (!legacy.force_sample_steps().empty())
    {
        throw std::runtime_error("Legacy worker gained an explicit force selection");
    }
    for (int step = 0; step <= legacy.propagation_steps; ++step)
    {
        if (!legacy.samples_force_at(step))
        {
            throw std::runtime_error("Legacy force selection skipped an endpoint");
        }
    }

    expect_rejection(path, valid + "berry_sample_on_force_steps=1\n");
    expect_rejection(path, valid + "force_sample_steps=0,2,4\nberry_sample_on_force_steps=0\n");
    write_file(path, valid + "force_sample_steps=0,2,4\nberry_sample_on_force_steps=1\n");
    if (!ModuleRT::read_response_worker_request(path).berry_sample_on_force_steps)
    {
        throw std::runtime_error("Sparse Berry policy lost in request parsing");
    }
    write_file(path, valid + "force_sample_steps=0,2,4\n");
    const auto sparse = ModuleRT::read_response_worker_request(path);
    const std::vector<int> expected = {0, 2, 4};
    if (sparse.force_sample_steps() != expected || !sparse.samples_force_at(0)
        || !sparse.samples_force_at(2) || !sparse.samples_force_at(4)
        || sparse.samples_force_at(1) || sparse.samples_force_at(3))
    {
        throw std::runtime_error("Explicit force selection changed its accepted endpoints");
    }
    ModuleRT::ResponseWorkerRequest assigned;
    assigned = sparse;
    if (assigned.force_sample_steps() != expected)
    {
        throw std::runtime_error("Worker request assignment lost immutable force selection");
    }
    expect_rejection(path, valid + "force_sample_steps=0,4\n");

    const std::vector<std::string> malformed = {
        "", "0", "4", "1,2,4", "0,1,3", "0,2,5", "0,4,5", "0,4,2", "0,2,2,4",
        "0,0,4", ",0,2,4", "0,2,4,", "0,,2,4", "-0,2,4", "0,-1,4", "+0,2,4", "0,2,+4",
        "00,2,4", "0,2,04", " 0,2,4", "0,2,4 ", "0,2,4\t", "0, 2,4", "0,2 ,4", "0,2\t,4",
        "0,2.0,4", "0,0x2,4", "0,2,2147483648", "0,2,18446744073709551616"};
    for (const std::string& selection : malformed)
    {
        expect_rejection(path, valid + "force_sample_steps=" + selection + '\n');
    }
    expect_rejection(path, valid + "force_sample_steps=0,2,4\nforce_sample_steps=0,2,4\n");
    const std::string missing_required = replace_field(valid, "mpi_ranks=2\n", "");
    expect_rejection(path, missing_required + "force_sample_steps=0,2,4\n");

    const std::string full_bz = replace_field(valid, "kpoint_mode=field_subgroup", "kpoint_mode=full_bz");
    write_file(path, full_bz + "force_sample_steps=0,2,4\n");
    if (ModuleRT::read_response_worker_request(path).force_sample_steps().size() != 3)
    {
        throw std::runtime_error("Full-BZ branch rejected force selection");
    }
    std::string producer = replace_field(full_bz, "role=branch", "role=producer");
    producer = replace_field(producer, "propagation_steps=4", "propagation_steps=0");
    expect_rejection(path, producer + "force_sample_steps=0\n");
    const std::string cleanup = replace_field(producer, "role=producer", "role=cleanup");
    expect_rejection(path, cleanup + "force_sample_steps=0\n");

    const std::string largest_valid = replace_field(valid, "propagation_steps=4", "propagation_steps=4095");
    const std::string maximum_selection = consecutive_selection(4096);
    write_file(path, largest_valid + maximum_selection);
    if (ModuleRT::read_response_worker_request(path).force_sample_steps().size() != 4096)
    {
        throw std::runtime_error("Maximum-size force selection was rejected");
    }
    const std::string too_many = replace_field(valid, "propagation_steps=4", "propagation_steps=4096");
    const std::string oversized_selection = consecutive_selection(4097);
    expect_rejection(path, too_many + oversized_selection);
}

void check_native_restart_controls(const std::string& path, const std::string& valid)
{
    write_file(path, valid);
    const auto legacy = ModuleRT::read_response_worker_request(path);
    if (!legacy.native_restart_dir.empty() || !legacy.resume_native_restart_dir.empty() || legacy.resume_step != 0)
    {
        throw std::runtime_error("Legacy worker gained native restart controls");
    }
    write_file(path, valid + "native_restart_dir=/tmp/native-first\n");
    const auto save = ModuleRT::read_response_worker_request(path);
    if (save.native_restart_dir != "/tmp/native-first/" || save.resume_step != 0)
    {
        throw std::runtime_error("Native restart output directory was not normalized");
    }
    const std::string resume = "resume_native_restart_dir=/tmp/native-first/\nresume_step=2\n";
    write_file(path, valid + resume + "native_restart_dir=/tmp/native-second/\nforce_sample_steps=0,2,4\n");
    const auto continued = ModuleRT::read_response_worker_request(path);
    const std::vector<int> expected_steps = {0, 2, 4};
    if (continued.resume_step != 2 || continued.propagation_steps != 4
        || continued.resume_native_restart_dir != "/tmp/native-first/"
        || continued.native_restart_dir != "/tmp/native-second/"
        || continued.force_sample_steps() != expected_steps)
    {
        throw std::runtime_error("Native resume controls changed the absolute endpoint or complete sampling schedule");
    }
    Input_para input;
    ModuleRT::require_response_restart_input(legacy, input);
    input.init_wfc = "file";
    input.init_wfc_file_format = "binary";
    input.mdp.md_restart = true;
    input.read_file_dir = "/tmp/native-first";
    ModuleRT::require_response_restart_input(continued, input);
    const auto reject_input = [](const ModuleRT::ResponseWorkerRequest& request, const Input_para& candidate)
    {
        try
        {
            ModuleRT::require_response_restart_input(request, candidate);
        }
        catch (const std::invalid_argument&)
        {
            return;
        }
        throw std::runtime_error("Mismatched native restart INPUT was accepted");
    };
    reject_input(legacy, input);
    input.read_file_dir = "/tmp/native-unrelated";
    reject_input(continued, input);
    input.read_file_dir = "/tmp/native-first/";
    input.init_wfc_file_format = "txt";
    reject_input(continued, input);
    input.init_wfc_file_format = "binary";
    input.mdp.md_restart = false;
    reject_input(continued, input);
    expect_rejection(path, valid + "resume_step=2\n");
    expect_rejection(path, valid + "resume_native_restart_dir=/tmp/native-first\n");
    expect_rejection(path, valid + resume + "native_restart_dir=/tmp/native-first\n");
    const std::vector<std::string> invalid_steps = {"0", "4", "5", "-1", "+1", "1.5", "2147483648"};
    for (const auto& step : invalid_steps)
    {
        expect_rejection(path, valid + "resume_native_restart_dir=/tmp/native-first\nresume_step=" + step + '\n');
    }
    const std::vector<std::string> invalid_dirs = {
        "", "relative", "C:/native", "/", "//", "/tmp//", "/tmp//native", "/tmp/./native",
        "/tmp/../native", "/tmp/native/..", "/tmp/a\tb", "/tmp/a\\b"};
    for (const auto& directory : invalid_dirs)
    {
        expect_rejection(path, valid + "native_restart_dir=" + directory + '\n');
        expect_rejection(path, valid + "resume_native_restart_dir=" + directory + "\nresume_step=2\n");
    }
    std::string producer = replace_field(valid, "role=branch", "role=producer");
    producer = replace_field(producer, "kpoint_mode=field_subgroup", "kpoint_mode=full_bz");
    producer = replace_field(producer, "propagation_steps=4", "propagation_steps=0");
    const std::string cleanup = replace_field(producer, "role=producer", "role=cleanup");
    const std::vector<std::string> controls = {"native_restart_dir=/tmp/native-first\n", resume, "resume_step=0\n"};
    for (const auto& control : controls)
    {
        expect_rejection(path, producer + control);
        expect_rejection(path, cleanup + control);
    }
    const std::string missing_required = replace_field(valid, "snapshot_prefix=/abacus_rtresponse_0123456789abcdef0123456789abcdef\n", "");
    expect_rejection(path, missing_required + resume);
    expect_rejection(path, valid + "checkpoint_prefix=/tmp/not-supported\n");
    expect_rejection(path, valid + "resume_checkpoint_prefix=/tmp/not-supported\nresume_step=2\n");
}
} // namespace

int main(int argc, char** argv)
{
    if (argc != 2)
    {
        return 2;
    }
    const std::string path(argv[1]);
    try
    {
        const std::string valid = request_text();
        write_file(path, valid);
        const auto parsed = ModuleRT::read_response_worker_request(path);
        if (parsed.propagation_steps != 4 || parsed.mpi_ranks != 2
            || parsed.ready_path != "/tmp/response ready.json" || parsed.kpoint_mode != "field_subgroup")
        {
            throw std::runtime_error("Valid worker request changed its values");
        }
        check_force_samples(path, valid);
        check_native_restart_controls(path, valid);
        write_file(path, replace_field(valid, "max_snapshot_bytes=1048576", "max_snapshot_bytes=0"));
        const auto server_request = ModuleRT::read_response_worker_request(path);
        if (server_request.max_snapshot_bytes != 0)
        {
            throw std::runtime_error("Unlimited server snapshot capacity was changed");
        }
        ModuleRT::ResponseWorkerRequest checkpoint;
        checkpoint.native_restart_dir = "/tmp/branch/native-restart/";
        checkpoint.propagation_steps = 870;
        if (ModuleRT::response_periodic_restart_path(checkpoint, 500, 500)
                != "/tmp/branch/native-restart-step500/"
            || !ModuleRT::response_periodic_restart_path(checkpoint, 0, 500).empty()
            || !ModuleRT::response_periodic_restart_path(checkpoint, 499, 500).empty()
            || !ModuleRT::response_periodic_restart_path(checkpoint, 870, 435).empty()
            || !ModuleRT::response_periodic_restart_path(checkpoint, 500, 0).empty())
        {
            throw std::runtime_error("Periodic checkpoint cadence or final-state isolation failed");
        }
        checkpoint.native_restart_dir.clear();
        if (!ModuleRT::response_periodic_restart_path(checkpoint, 500, 500).empty())
        {
            throw std::runtime_error("Unrequested periodic checkpoint was enabled");
        }
        expect_rejection(path, valid + "role=branch\n");
        expect_rejection(path, valid + "unknown=1\n");
        expect_rejection(path, replace_field(valid, "propagation_steps=4", "propagation_steps=-1"));
        expect_rejection(path, replace_field(valid, "mpi_ranks=2", "mpi_ranks=0"));
        expect_rejection(path, replace_field(valid, "timeout_seconds=60", "timeout_seconds=1.5"));
        expect_rejection(path, replace_field(valid, "max_snapshot_bytes=1048576",
                                            "max_snapshot_bytes=18446744073709551616"));
        expect_rejection(path, replace_field(valid, "role=branch", "role=producer"));
        expect_rejection(path, replace_field(valid, "ready_path=/tmp/response ready.json",
                                            "ready_path=relative.json"));
        expect_rejection(path, replace_field(valid, "worker.v2", "worker.v1"));
        expect_rejection(path, replace_field(valid, "kpoint_mode=field_subgroup", "kpoint_mode=automatic"));
        expect_rejection(path, replace_field(valid, "kpoint_mode=field_subgroup\n", ""));
        std::string producer = replace_field(valid, "role=branch", "role=producer");
        producer = replace_field(producer, "propagation_steps=4", "propagation_steps=0");
        expect_rejection(path, producer);
        producer = replace_field(producer, "kpoint_mode=field_subgroup", "kpoint_mode=full_bz");
        write_file(path, producer);
        const auto legacy_producer = ModuleRT::read_response_worker_request(path);
        if (legacy_producer.kpoint_mode != "full_bz" || legacy_producer.detach_snapshot)
        {
            throw std::runtime_error("Full-BZ mother control was not preserved");
        }
        write_file(path, producer + "detach_snapshot=1\n");
        if (!ModuleRT::read_response_worker_request(path).detach_snapshot)
        {
            throw std::runtime_error("Producer detach control was lost");
        }
        write_file(path, producer + "detach_snapshot=0\n");
        if (ModuleRT::read_response_worker_request(path).detach_snapshot)
        {
            throw std::runtime_error("Resident producer was detached");
        }
        expect_rejection(path, valid + "detach_snapshot=1\n");
        const std::string cleanup = replace_field(producer, "role=producer", "role=cleanup");
        expect_rejection(path, cleanup + "detach_snapshot=1\n");
        expect_rejection(path, producer + "detach_snapshot=true\n");
        expect_rejection(path, producer + "detach_snapshot=2\n");
        write_file(path, replace_field(producer, "role=producer", "role=cleanup"));
        if (ModuleRT::read_response_worker_request(path).role != "cleanup")
        {
            throw std::runtime_error("Full-BZ cleanup control was not accepted");
        }
        expect_rejection(path, replace_field(valid, "0123456789abcdef0123456789abcdef\nsource_id",
                                            "../escape\nsource_id"));
        expect_rejection(path, valid + std::string(65536, 'x'));
        expect_rejection(path, valid + std::string(1, '\0'));
        const auto escaped = ModuleRT::response_json_string("a\"b\\c");
        if (escaped != "\"a\\\"b\\\\c\"")
        {
            throw std::runtime_error("JSON metadata escaping failed");
        }
        const auto name = ModuleRT::response_rank_segment_name("/example", 2);
        if (name != "/example_rank_2")
        {
            throw std::runtime_error("Rank segment naming changed");
        }
        std::remove(path.c_str());
        std::cout << "worker request valid controls, rejection cases and metadata checks passed\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::remove(path.c_str());
        std::cerr << error.what() << '\n';
        return 1;
    }
}
