#include "response_worker.h"
#include "response_worker_request.h"

#include "source_base/constants.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_reduce.h"
#include "source_io/module_parameter/input_parameter.h"

#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <thread>

#ifdef COMMIT_INFO
#include "commit.h"
#endif

#if defined(__LCAO) && defined(__linux__)
#include "source_esolver/esolver_ks_lcao_tddft.h"
#include "source_lcao/module_rt/response_shared_memory.h"
#include "source_lcao/module_rt/response_solver_state.h"
#include <sys/stat.h>
#endif

namespace
{
std::string source_commit()
{
#ifdef ABACUS_SOURCE_COMMIT
    return ABACUS_SOURCE_COMMIT;
#else
    return "unrecorded-build";
#endif
}

void require_collective_success(int failure, const std::string& context)
{
    Parallel_Reduce::reduce_max(failure);
    if (failure != 0)
    {
        throw std::runtime_error(context);
    }
}

#if defined(__LCAO) && defined(__linux__)
using ResponseSolver = ModuleESolver::ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_CPU>;

void write_ready(const ModuleRT::ResponseWorkerRequest& request,
                 const ModuleRT::ResponseMemoryIdentity& identity,
                 const ModuleRT::ResponseBranchLayout& layout,
                 const long long bytes)
{
    if (layout.reduced || layout.full_kpoints == 0 || layout.representative_kpoints != layout.full_kpoints)
    {
        throw std::runtime_error("Response producer did not retain the full spin-free k mesh");
    }
    const std::string temporary = request.ready_path + ".tmp";
    std::ofstream stream(temporary.c_str(), std::ios::out | std::ios::trunc);
    stream << "{\"schema\":\"abacus.rt-response.ready.v2\",\"status\":\"ready\","
           << "\"snapshot_prefix\":" << ModuleRT::response_json_string(request.snapshot_prefix)
           << ",\"source_id\":" << ModuleRT::response_json_string(request.source_id)
           << ",\"mpi_ranks\":" << request.mpi_ranks
           << ",\"snapshot_bytes_total\":" << bytes
           << ",\"layout_id\":" << ModuleRT::response_json_string(identity.layout_fingerprint)
           << ",\"full_k_count_spin_free\":" << layout.full_kpoints
           << ",\"representative_k_count_spin_free\":" << layout.representative_kpoints
           << ",\"backend_id\":" << ModuleRT::response_json_string(ModuleRT::response_backend_id())
           << "}\n";
    stream.close();
    if (!stream || std::rename(temporary.c_str(), request.ready_path.c_str()) != 0)
    {
        std::remove(temporary.c_str());
        throw std::runtime_error("Cannot publish response worker ready metadata");
    }
}

void write_native_indices(std::ostream& output, const std::vector<int>& indices)
{
    output << '[';
    for (std::size_t index = 0; index < indices.size(); ++index)
    {
        if (index != 0)
        {
            output << ',';
        }
        output << indices[index];
    }
    output << ']';
}

void write_native_reciprocal_shifts(std::ostream& output,
                                   const std::vector<std::array<std::int64_t, 3>>& shifts)
{
    output << '[';
    for (std::size_t index = 0; index < shifts.size(); ++index)
    {
        if (index != 0)
        {
            output << ',';
        }
        output << '[' << shifts[index][0] << ',' << shifts[index][1] << ',' << shifts[index][2] << ']';
    }
    output << ']';
}

void write_native_layout(const ModuleRT::ResponseWorkerRequest& request,
                         const ModuleRT::ResponseBranchLayout& layout,
                         const double tolerance)
{
    const bool native_restart = !request.resume_native_restart_dir.empty();
    if ((!native_restart && !layout.common_layout_verified)
        || layout.source_layout_id.empty() || layout.target_layout_id.empty()
        || layout.full_kpoints == 0 || layout.representative_kpoints == 0
        || layout.representative_kpoints > layout.full_kpoints
        || layout.representative_reciprocal_shifts.size() != layout.representative_kpoints
        || layout.reduced != (request.kpoint_mode == "field_subgroup"))
    {
        throw std::runtime_error("Incomplete native branch layout evidence after import");
    }
    if (!layout.reduced || layout.identity_map)
    {
        for (const auto& shift : layout.representative_reciprocal_shifts)
        {
            if (shift[0] != 0 || shift[1] != 0 || shift[2] != 0)
            {
                throw std::runtime_error("Full or identity native branch has a reciprocal shift");
            }
        }
    }
    const std::string path = request.output_path + ".layout.json";
    const std::string temporary = path + ".tmp";
    std::ostringstream output;
    output << std::scientific << std::setprecision(17)
           << "{\"schema\":\"abacus.rt-response.native-layout.v2\",\"source_id\":"
           << ModuleRT::response_json_string(request.source_id)
           << ",\"snapshot_prefix\":" << ModuleRT::response_json_string(request.snapshot_prefix)
           << ",\"branch_id\":" << ModuleRT::response_json_string(request.branch_id)
           << ",\"backend_id\":" << ModuleRT::response_json_string(ModuleRT::response_backend_id())
           << ",\"snapshot_layout_id\":" << ModuleRT::response_json_string(layout.source_layout_id)
           << ",\"branch_layout_id\":" << ModuleRT::response_json_string(layout.target_layout_id)
           << ",\"common_layout_verified\":" << (layout.common_layout_verified ? "true" : "false")
           << ",\"full_k_count_spin_free\":" << layout.full_kpoints
           << ",\"representative_k_count_spin_free\":" << layout.representative_kpoints
           << ",\"requested_mode\":" << ModuleRT::response_json_string(request.kpoint_mode)
           << ",\"effective_mode\":" << ModuleRT::response_json_string(request.kpoint_mode)
           << ",\"identity_map\":" << (layout.identity_map ? "true" : "false")
           << ",\"time_reversal\":false,\"reduction_active\":";
    output << (layout.representative_kpoints < layout.full_kpoints ? "true" : "false");
    if (native_restart)
    {
        output << ",\"origin\":\"native_wfc_restart\"";
    }
    output << ",\"native_map\":{\"full_to_representative\":";
    write_native_indices(output, layout.full_to_representative);
    output << ",\"representative_full_indices\":";
    write_native_indices(output, layout.representative_full_indices);
    output << ",\"representative_reciprocal_shifts\":";
    write_native_reciprocal_shifts(output, layout.representative_reciprocal_shifts);
    output << ",\"reciprocal_shift_convention\":\"target_k_equals_source_k_plus_G\"";
    output << ",\"star_sizes\":";
    write_native_indices(output, layout.star_sizes);
    output << ",\"member_operations\":";
    write_native_indices(output, layout.member_operations);
    output << ",\"restoration_indices\":";
    write_native_indices(output, layout.restoration_indices);
    output << ",\"permitted_operations\":";
    write_native_indices(output, layout.permitted_operations);
    const bool projected = layout.reduced && !native_restart;
    output << "},\"import_validation\":{\"checked\":" << (projected ? "true" : "false")
           << ",\"tolerance\":" << tolerance;
    const std::vector<std::string> metrics = {
        "dmk_relative", "dmr_relative", "weight_relative", "overlap_relative", "generator_relative"};
    for (const std::string& name : metrics)
    {
        output << ',' << ModuleRT::response_json_string(name) << ':';
        if (!projected)
        {
            output << "null";
            continue;
        }
        const ModuleRT::ResponseCompatibilityCheck* measured = nullptr;
        for (const auto& check : layout.compatibility)
        {
            if (check.name == name)
            {
                if (measured != nullptr)
                {
                    throw std::runtime_error("Duplicate native branch compatibility measurement: " + name);
                }
                measured = &check;
            }
        }
        if (measured == nullptr || !measured->performed || !std::isfinite(measured->measured)
            || measured->measured < 0.0 || measured->measured > tolerance
            || measured->tolerance <= 0.0 || measured->tolerance > tolerance)
        {
            throw std::runtime_error("Missing or failed native branch compatibility measurement: " + name);
        }
        output << measured->measured;
    }
    output << ",\"checks\":[";
    for (std::size_t index = 0; index < layout.compatibility.size(); ++index)
    {
        const auto& check = layout.compatibility[index];
        if (!std::isfinite(check.measured) || !std::isfinite(check.tolerance))
        {
            throw std::runtime_error("Nonfinite native compatibility evidence");
        }
        if (index != 0)
        {
            output << ',';
        }
        output << "{\"name\":" << ModuleRT::response_json_string(check.name)
               << ",\"performed\":" << (check.performed ? "true" : "false")
               << ",\"measured\":" << check.measured << ",\"tolerance\":" << check.tolerance << '}';
    }
    output << "]}}\n";
    std::ofstream stream(temporary.c_str(), std::ios::out | std::ios::trunc);
    stream << output.str();
    stream.close();
    if (!stream || std::rename(temporary.c_str(), path.c_str()) != 0)
    {
        std::remove(temporary.c_str());
        throw std::runtime_error("Cannot publish native response branch layout evidence");
    }
}

void wait_for_release(const ModuleRT::ResponseWorkerRequest& request, const int rank)
{
    const auto begin = std::chrono::steady_clock::now();
    bool released = false;
    int failed = 0;
    while (!released && failed == 0)
    {
        if (rank == 0)
        {
            std::ifstream stream(request.release_path.c_str());
            if (stream)
            {
                std::string command;
                std::getline(stream, command);
                released = command == "release";
                failed = released ? 0 : 1;
            }
            const auto elapsed = std::chrono::steady_clock::now() - begin;
            const auto seconds = std::chrono::duration_cast<std::chrono::seconds>(elapsed).count();
            if (seconds >= request.timeout_seconds)
            {
                failed = 1;
            }
        }
        Parallel_Common::bcast_bool(released);
        Parallel_Common::bcast_int(failed);
        if (!released && failed == 0)
        {
            const std::chrono::milliseconds poll_interval(100);
            std::this_thread::sleep_for(poll_interval);
        }
    }
    if (failed != 0)
    {
        throw std::runtime_error("Response producer release timeout or invalid control message");
    }
}

void require_common_force_samples(const ModuleRT::ResponseWorkerRequest& request, const int rank)
{
    int sample_count = static_cast<int>(request.force_sample_steps().size());
    Parallel_Common::bcast_int(sample_count);
    std::vector<int> root_selection;
    if (rank == 0)
    {
        root_selection = request.force_sample_steps();
    }
    else
    {
        root_selection.resize(sample_count);
    }
    if (sample_count != 0)
    {
        Parallel_Common::bcast_int(root_selection.data(), sample_count);
    }
    int sparse_berry = request.berry_sample_on_force_steps ? 1 : 0;
    Parallel_Common::bcast_int(sparse_berry);
    const int failure = root_selection != request.force_sample_steps()
        || sparse_berry != (request.berry_sample_on_force_steps ? 1 : 0);
    require_collective_success(failure, "Response force sample selection differs between ranks");
    int resume_step = request.resume_step;
    std::string restart_output = request.native_restart_dir;
    std::string restart_input = request.resume_native_restart_dir;
    Parallel_Common::bcast_int(resume_step);
    Parallel_Common::bcast_string(restart_output);
    Parallel_Common::bcast_string(restart_input);
    const int restart_failure = resume_step != request.resume_step
        || restart_output != request.native_restart_dir || restart_input != request.resume_native_restart_dir;
    require_collective_success(restart_failure, "Response native restart selection differs between ranks");
}

void save_native_restart(ResponseSolver& solver,
                         UnitCell& cell,
                         const ModuleRT::ResponseWorkerRequest& request,
                         const int rank)
{
    if (request.native_restart_dir.empty())
    {
        return;
    }
    int failure = 0;
    if (rank == 0)
    {
        const std::string wfc_dir = request.native_restart_dir + "WFC";
        failure = ::mkdir(request.native_restart_dir.c_str(), 0700) != 0;
        if (failure == 0)
        {
            failure = ::mkdir(wfc_dir.c_str(), 0700) != 0;
        }
    }
    require_collective_success(failure, "Native restart output must be a fresh directory");
    try
    {
        const bool is_world_root = rank == 0;
        solver.write_response_native_restart(cell, request.native_restart_dir, is_world_root);
    }
    catch (const std::exception& error)
    {
        std::cerr << "Response native restart rank " << rank << ": " << error.what() << '\n';
        failure = 1;
    }
    require_collective_success(failure, "Cannot save native restart on every rank");
    if (rank == 0)
    {
        const std::string path = request.native_restart_dir + "response_restart.complete";
        const std::string temporary = path + ".tmp";
        std::ofstream output(temporary.c_str(), std::ios::out | std::ios::trunc);
        output << "schema=abacus.rt-response.native-restart.v1\n"
               << "source_id=" << request.source_id << '\n'
               << "branch_id=" << request.branch_id << '\n'
               << "mpi_ranks=" << request.mpi_ranks << '\n'
               << "electronic_step=" << solver.response_electronic_step() << '\n'
               << "backend_commit=" << source_commit() << '\n'
               << "storage=binary_wfc_and_Restart_td\n";
        output.close();
        failure = !output || std::rename(temporary.c_str(), path.c_str()) != 0;
        if (failure != 0)
        {
            std::remove(temporary.c_str());
        }
    }
    require_collective_success(failure, "Cannot publish complete native restart marker");
}

void write_header(std::ofstream& output, const int atoms, const bool explicit_force_samples)
{
    output << "electronic_step\ttime_fs\tEx_V_A\tEy_V_A\tEz_V_A\tAx_ha\tAy_ha\tAz_ha"
           << "\tenergy_Ry\taccepted_source_version";
    if (explicit_force_samples)
    {
        output << "\tforce_sampled";
    }
    for (int atom = 0; atom < atoms; ++atom)
    {
        output << "\tFx_" << atom << "_eV_A\tFy_" << atom << "_eV_A\tFz_" << atom << "_eV_A";
    }
    output << '\n';
}

void observe_endpoint(ResponseSolver& solver,
                      UnitCell& cell,
                      const Input_para& input,
                      const ModuleRT::ResponseWorkerRequest& request,
                      std::ofstream& output,
                      std::ofstream& native_corrected_output,
                      const int expected_step,
                      const int rank)
{
    const int step = solver.response_electronic_step();
    int failure = step != expected_step;
    require_collective_success(failure, "Response electronic endpoint does not match propagation step");
    // Selection is made only after all ranks confirm the actual accepted step.
    const bool sampled = request.samples_force_at(step);
    const bool explicit_force_samples = !request.force_sample_steps().empty();
    const char sampled_flag = sampled ? '1' : '0';
    ModuleBase::matrix force;
    ModuleBase::matrix native_corrected;
    if (sampled)
    {
        solver.response_cal_force(cell, force, native_corrected);
        failure = force.nr != cell.nat || force.nc != 3
            || native_corrected.nr != cell.nat || native_corrected.nc != 3;
        require_collective_success(failure, "Response force shape does not match original atom ordering");
    }
    if (rank == 0)
    {
        const auto field = solver.response_electric_field_ha();
        const auto potential = solver.response_vector_potential_ha();
        const double energy = solver.cal_energy();
        const auto source_version = solver.response_accepted_source_version();
        const double field_to_V_A = ModuleBase::Hartree_to_eV / ModuleBase::BOHR_TO_A;
        const double force_to_eV_A = ModuleBase::Ry_to_eV / ModuleBase::BOHR_TO_A;
        output << step << '\t' << std::scientific << std::setprecision(17) << step * input.td_dt
               << '\t' << field.x * field_to_V_A << '\t' << field.y * field_to_V_A
               << '\t' << field.z * field_to_V_A << '\t' << potential.x
               << '\t' << potential.y << '\t' << potential.z << '\t' << energy
               << '\t' << source_version;
        if (explicit_force_samples)
        {
            output << '\t' << sampled_flag;
        }
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            for (int direction = 0; direction < 3; ++direction)
            {
                output << '\t';
                if (sampled)
                {
                    output << force(atom, direction) * force_to_eV_A;
                }
            }
        }
        output << '\n';
        output.flush();
        native_corrected_output << step << '\t' << std::scientific << std::setprecision(17) << step * input.td_dt
               << '\t' << field.x * field_to_V_A << '\t' << field.y * field_to_V_A
               << '\t' << field.z * field_to_V_A << '\t' << potential.x
               << '\t' << potential.y << '\t' << potential.z << '\t' << energy
               << '\t' << source_version;
        if (explicit_force_samples)
        {
            native_corrected_output << '\t' << sampled_flag;
        }
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            for (int direction = 0; direction < 3; ++direction)
            {
                native_corrected_output << '\t';
                if (sampled)
                {
                    native_corrected_output << native_corrected(atom, direction) * force_to_eV_A;
                }
            }
        }
        native_corrected_output << '\n';
        native_corrected_output.flush();
        failure = !output || !native_corrected_output;
    }
    require_collective_success(failure, "Cannot write response endpoint observations");
}
#endif
} // namespace

namespace ModuleRT
{
std::string response_backend_id()
{
    return "abacus.rt-response.native.v2:" + source_commit();
}

void print_response_capabilities(std::ostream& output)
{
    bool available = false;
#if defined(__LCAO) && defined(__linux__)
    available = true;
#endif
    output << "{\"schema\":\"abacus.rt-response.capabilities.v2\","
           << "\"worker_protocol\":\"abacus.rt-response.worker.v2\",\"native_memory\":";
    output << (available ? "true" : "false");
    output << ",\"transport\":\"posix_shm\",\"snapshot_layout\":\"full_bz\","
           << "\"branch_layout_modes\":[\"full_bz\",\"field_subgroup\"],"
           << "\"projection\":\"full_to_representatives_same_mpi_ao_fft_bands\","
           << "\"kpoint_equivalence\":\"modulo_integer_reciprocal\","
           << "\"native_k_evidence_schema\":\"abacus.rt-response.native-layout.v2\","
           << "\"backend_id\":" << response_json_string(response_backend_id())
           << ",\"source_commit\":" << response_json_string(source_commit())
           << ",\"cleanup\":" << (available ? "true" : "false")
           << ",\"snapshot_detach\":" << (available ? "true" : "false");
    if (available)
    {
        output << ",\"berry_sampling\":\"explicit_berry_steps_v1\""
               << ",\"observation_sampling\":\"explicit_force_steps_v1\""
               << ",\"checkpoint\":\"abacus_native_restart_v1\""
               << ",\"periodic_checkpoint\":\"accepted_step_out_freq_td_v1\""
               << ",\"checkpoint_precision\":\"binary_float64_and_max_digits10_fields\""
               << ",\"charge_extrapolation_modes\":[\"none\",\"first-order\"]";
    }
    output << ",\"support_scope\":\"CPU fixed-ion semilocal nspin1 occupied sHG fixed-frame; native binary WFC restart with unchanged MPI/dt/field\","
           << "\"scientific_acceptance\":\"unassessed\"}\n";
}

void cleanup_response_worker(const ResponseWorkerRequest& request)
{
    if (request.role != "cleanup")
    {
        throw std::invalid_argument("Response cleanup requires the explicit cleanup role");
    }
#if defined(__LCAO) && defined(__linux__)
    for (int rank = 0; rank < request.mpi_ranks; ++rank)
    {
        const std::string name = response_rank_segment_name(request.snapshot_prefix, rank);
        response_shm_unlink(name);
    }
#else
    throw std::runtime_error("Native response shared memory requires a Linux LCAO build");
#endif
}

void run_response_worker(ModuleESolver::ESolver& base_solver,
                         UnitCell& cell,
                         const Input_para& input,
                         const ResponseWorkerRequest& request,
                         const int world_size,
                         const int world_rank)
{
#if defined(__LCAO) && defined(__linux__)
    if (request.mpi_ranks != world_size || request.role == "cleanup")
    {
        throw std::invalid_argument("Response worker rank allocation/role mismatch");
    }
    require_common_force_samples(request, world_rank);
    const bool requested_subgroup = request.kpoint_mode == "field_subgroup";
    if (input.td_kpoint_symmetry != requested_subgroup
        || (request.role == "producer" && requested_subgroup))
    {
        throw std::invalid_argument("Response request kpoint_mode does not match the actual INPUT");
    }
    auto* solver = dynamic_cast<ResponseSolver*>(&base_solver);
    if (solver == nullptr)
    {
        throw std::invalid_argument("Response worker requires a supported CPU LCAO RT solver");
    }
    ResponseMemoryIdentity supplied;
    supplied.backend_commit = source_commit();
    supplied.backend_abi = "abacus.rt-response.native.v2";
    supplied.material_fingerprint = request.source_id;
    supplied.mpi_size = static_cast<std::uint64_t>(world_size);
    supplied.mpi_rank = static_cast<std::uint64_t>(world_rank);
    supplied.pool_size = supplied.mpi_size;
    supplied.pool_rank = supplied.mpi_rank;
    int preparation_failure = 0;
    ResponseMemoryIdentity identity;
    const bool native_restart = !request.resume_native_restart_dir.empty();
    try
    {
        const std::vector<int> berry_steps = request.berry_sample_on_force_steps
            ? request.force_sample_steps() : std::vector<int>();
        if (native_restart)
        {
            solver->prepare_response_native_restart(cell, berry_steps, request.resume_step);
        }
        else
        {
            solver->prepare_response_memory_worker(cell, berry_steps);
        }
        identity = solver->response_memory_identity(cell, supplied);
    }
    catch (const std::exception& error)
    {
        std::cerr << "Response preparation rank " << world_rank << ": " << error.what() << '\n';
        preparation_failure = 1;
    }
    require_collective_success(preparation_failure, "Cannot prepare compatible native owners on every rank");
    const std::string segment = response_rank_segment_name(request.snapshot_prefix, world_rank);
    if (request.role == "producer")
    {
        solver->advance_response_memory(cell, 1);
        std::unique_ptr<ResponseMemoryImage> image;
        long long bytes = 0;
        int failure = 0;
        try
        {
            identity = solver->response_memory_identity(cell, supplied);
            image.reset(new ResponseMemoryImage(solver->capture_response_ground_state(cell, identity)));
        }
        catch (const std::exception& error)
        {
            std::cerr << "Response capture rank " << world_rank << ": " << error.what() << '\n';
            failure = 1;
        }
        require_collective_success(failure, "Cannot freeze the accepted ground state on every rank");
        bool published = false;
        try
        {
            const std::size_t size = image->encoded_size();
            const auto signed_max = static_cast<std::uint64_t>(std::numeric_limits<long long>::max() / world_size);
            const bool exceeds_snapshot_budget = request.max_snapshot_bytes != 0 && size > request.max_snapshot_bytes;
            if (exceeds_snapshot_budget || size > signed_max)
            {
                throw std::runtime_error("Ground-state image exceeds per-rank snapshot budget");
            }
            bytes = static_cast<long long>(size);
            response_shm_publish(segment, *image);
            published = true;
        }
        catch (const std::exception& error)
        {
            std::cerr << "Response publication rank " << world_rank << ": " << error.what() << '\n';
            failure = 1;
        }
        Parallel_Reduce::reduce_max(failure);
        if (failure != 0)
        {
            if (published)
            {
                response_shm_unlink(segment);
            }
            throw std::runtime_error("Cannot publish complete ground-state images on all ranks");
        }
        image.reset();
        Parallel_Reduce::reduce_all(bytes);
        try
        {
            if (world_rank == 0)
            {
                write_ready(request, identity, solver->response_branch_layout(), bytes);
            }
        }
        catch (const std::exception& error)
        {
            std::cerr << "Response readiness rank " << world_rank << ": " << error.what() << '\n';
            failure = 1;
        }
        Parallel_Reduce::reduce_max(failure);
        try
        {
            if (failure != 0)
            {
                throw std::runtime_error("Response ready metadata publication failed");
            }
            if (!request.detach_snapshot)
            {
                wait_for_release(request, world_rank);
            }
        }
        catch (...)
        {
            response_shm_unlink(segment);
            throw;
        }
        if (!request.detach_snapshot)
        {
            response_shm_unlink(segment);
        }
    }
    else
    {
        int failure = 0;
        if (!native_restart)
        {
            std::unique_ptr<ResponseMemoryImage> image;
            try
            {
                if (request.max_snapshot_bytes > std::numeric_limits<std::size_t>::max())
                {
                    throw std::runtime_error("Snapshot budget cannot be represented on this platform");
                }
                // Zero delegates capacity to the server allocation and OS.
                const auto maximum = request.max_snapshot_bytes == 0
                    ? std::numeric_limits<std::size_t>::max()
                    : static_cast<std::size_t>(request.max_snapshot_bytes);
                if (requested_subgroup)
                {
                    image.reset(new ResponseMemoryImage(response_shm_read_for_derivation(segment, identity, maximum)));
                }
                else
                {
                    image.reset(new ResponseMemoryImage(response_shm_read(segment, identity, maximum)));
                }
            }
            catch (const std::exception& error)
            {
                std::cerr << "Response import read rank " << world_rank << ": " << error.what() << '\n';
                failure = 1;
            }
            require_collective_success(failure, "Cannot read the same accepted mother state on every rank");
            const double compatibility_tolerance = 1.0e-8;
            solver->import_response_ground_state(cell, *image, identity, compatibility_tolerance);
        }
        const double compatibility_tolerance = 1.0e-8;
        try
        {
            if (world_rank == 0)
            {
                write_native_layout(request, solver->response_branch_layout(), compatibility_tolerance);
            }
        }
        catch (const std::exception& error)
        {
            std::cerr << "Response layout evidence rank " << world_rank << ": " << error.what() << '\n';
            failure = 1;
        }
        require_collective_success(failure, "Cannot publish verified native branch layout evidence");
        std::ofstream output;
        std::ofstream native_corrected_output;
        const bool explicit_force_samples = !request.force_sample_steps().empty();
        if (world_rank == 0)
        {
            output.open(request.output_path.c_str(), std::ios::out | std::ios::trunc);
            const std::string corrected_path = request.output_path + ".native_corrected.tsv";
            native_corrected_output.open(corrected_path.c_str(), std::ios::out | std::ios::trunc);
            write_header(output, cell.nat, explicit_force_samples);
            write_header(native_corrected_output, cell.nat, explicit_force_samples);
            failure = !output || !native_corrected_output;
        }
        require_collective_success(failure, "Cannot create response observations");
        const int initial_step = native_restart ? request.resume_step : 0;
        observe_endpoint(*solver, cell, input, request, output, native_corrected_output, initial_step, world_rank);
        for (int step = initial_step; step < request.propagation_steps; ++step)
        {
            solver->advance_response_memory(cell, 1);
            const int expected_step = step + 1;
            observe_endpoint(*solver, cell, input, request, output, native_corrected_output, expected_step, world_rank);
            // The response worker owns this loop; ordinary MD restart cadence
            // cannot publish its binary WFC checkpoint. Preserve each accepted
            // interval in a fresh sibling directory and publish its marker last.
            const std::string periodic_path = ModuleRT::response_periodic_restart_path(
                request, expected_step, input.out_freq_td);
            if (!periodic_path.empty())
            {
                ModuleRT::ResponseWorkerRequest periodic = request;
                periodic.native_restart_dir = periodic_path;
                save_native_restart(*solver, cell, periodic, world_rank);
            }
        }
        save_native_restart(*solver, cell, request, world_rank);
    }
    solver->finish_response_memory_worker();
#else
    static_cast<void>(base_solver);
    static_cast<void>(cell);
    static_cast<void>(input);
    static_cast<void>(request);
    static_cast<void>(world_size);
    static_cast<void>(world_rank);
    throw std::runtime_error("Native response workers require a Linux LCAO build");
#endif
}
} // namespace ModuleRT
