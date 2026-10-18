#include "response_worker.h"
#include "response_worker_request.h"

#include "source_base/constants.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_reduce.h"
#include "source_io/module_parameter/input_parameter.h"

#include <chrono>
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
                 const long long bytes)
{
    const std::string temporary = request.ready_path + ".tmp";
    std::ofstream stream(temporary.c_str(), std::ios::out | std::ios::trunc);
    stream << "{\"schema\":\"abacus.rt-response.ready.v1\",\"status\":\"ready\","
           << "\"snapshot_prefix\":" << ModuleRT::response_json_string(request.snapshot_prefix)
           << ",\"source_id\":" << ModuleRT::response_json_string(request.source_id)
           << ",\"mpi_ranks\":" << request.mpi_ranks
           << ",\"snapshot_bytes_total\":" << bytes
           << ",\"layout_id\":" << ModuleRT::response_json_string(identity.layout_fingerprint)
           << ",\"backend_id\":" << ModuleRT::response_json_string(ModuleRT::response_backend_id())
           << "}\n";
    stream.close();
    if (!stream || std::rename(temporary.c_str(), request.ready_path.c_str()) != 0)
    {
        std::remove(temporary.c_str());
        throw std::runtime_error("Cannot publish response worker ready metadata");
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

void write_header(std::ofstream& output, const int atoms)
{
    output << "electronic_step\ttime_fs\tEx_V_A\tEy_V_A\tEz_V_A\tAx_ha\tAy_ha\tAz_ha"
           << "\tenergy_Ry\taccepted_source_version";
    for (int atom = 0; atom < atoms; ++atom)
    {
        output << "\tFx_" << atom << "_eV_A\tFy_" << atom << "_eV_A\tFz_" << atom << "_eV_A";
    }
    output << '\n';
}

void observe_endpoint(ResponseSolver& solver,
                      UnitCell& cell,
                      const Input_para& input,
                      std::ofstream& output,
                      std::ofstream& native_corrected_output,
                      const int rank)
{
    ModuleBase::matrix force;
    ModuleBase::matrix native_corrected;
    solver.response_cal_force(cell, force, native_corrected);
    int failure = force.nr != cell.nat || force.nc != 3
        || native_corrected.nr != cell.nat || native_corrected.nc != 3;
    require_collective_success(failure, "Response force shape does not match original atom ordering");
    if (rank == 0)
    {
        const auto field = solver.response_electric_field_ha();
        const auto potential = solver.response_vector_potential_ha();
        const int step = solver.response_electronic_step();
        const double field_to_V_A = ModuleBase::Hartree_to_eV / ModuleBase::BOHR_TO_A;
        const double force_to_eV_A = ModuleBase::Ry_to_eV / ModuleBase::BOHR_TO_A;
        output << step << '\t' << std::scientific << std::setprecision(17) << step * input.td_dt
               << '\t' << field.x * field_to_V_A << '\t' << field.y * field_to_V_A
               << '\t' << field.z * field_to_V_A << '\t' << potential.x
               << '\t' << potential.y << '\t' << potential.z << '\t' << solver.cal_energy()
               << '\t' << solver.response_accepted_source_version();
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            for (int direction = 0; direction < 3; ++direction)
            {
                output << '\t' << force(atom, direction) * force_to_eV_A;
            }
        }
        output << '\n';
        output.flush();
        native_corrected_output << step << '\t' << std::scientific << std::setprecision(17) << step * input.td_dt
               << '\t' << field.x * field_to_V_A << '\t' << field.y * field_to_V_A
               << '\t' << field.z * field_to_V_A << '\t' << potential.x
               << '\t' << potential.y << '\t' << potential.z << '\t' << solver.cal_energy()
               << '\t' << solver.response_accepted_source_version();
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            for (int direction = 0; direction < 3; ++direction)
            {
                native_corrected_output << '\t' << native_corrected(atom, direction) * force_to_eV_A;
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
    return "abacus.rt-response.native.v1:" + source_commit();
}

void print_response_capabilities(std::ostream& output)
{
    bool available = false;
#if defined(__LCAO) && defined(__linux__)
    available = true;
#endif
    output << "{\"schema\":\"abacus.rt-response.capabilities.v1\","
           << "\"worker_protocol\":\"abacus.rt-response.worker.v1\",\"native_memory\":";
    output << (available ? "true" : "false");
    output << ",\"transport\":\"posix_shm\",\"layout_mode\":\"same_full_bz\","
           << "\"backend_id\":" << response_json_string(response_backend_id())
           << ",\"source_commit\":" << response_json_string(source_commit())
           << ",\"cleanup\":" << (available ? "true" : "false")
           << ",\"support_scope\":\"CPU fixed-ion semilocal nspin1 occupied sHG fixed-frame; no restart\","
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
    auto* solver = dynamic_cast<ResponseSolver*>(&base_solver);
    if (solver == nullptr)
    {
        throw std::invalid_argument("Response worker requires a supported CPU LCAO RT solver");
    }
    ResponseMemoryIdentity supplied;
    supplied.backend_commit = source_commit();
    supplied.backend_abi = "abacus.rt-response.native.v1";
    supplied.material_fingerprint = request.source_id;
    supplied.mpi_size = static_cast<std::uint64_t>(world_size);
    supplied.mpi_rank = static_cast<std::uint64_t>(world_rank);
    supplied.pool_size = supplied.mpi_size;
    supplied.pool_rank = supplied.mpi_rank;
    int preparation_failure = 0;
    ResponseMemoryIdentity identity;
    try
    {
        solver->prepare_response_memory_worker(cell);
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
            if (size > request.max_snapshot_bytes || size > signed_max)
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
                write_ready(request, identity, bytes);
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
            wait_for_release(request, world_rank);
        }
        catch (...)
        {
            response_shm_unlink(segment);
            throw;
        }
        response_shm_unlink(segment);
    }
    else
    {
        std::unique_ptr<ResponseMemoryImage> image;
        int failure = 0;
        try
        {
            if (request.max_snapshot_bytes > std::numeric_limits<std::size_t>::max())
            {
                throw std::runtime_error("Snapshot budget cannot be represented on this platform");
            }
            const auto maximum = static_cast<std::size_t>(request.max_snapshot_bytes);
            image.reset(new ResponseMemoryImage(response_shm_read(segment, identity, maximum)));
        }
        catch (const std::exception& error)
        {
            std::cerr << "Response import read rank " << world_rank << ": " << error.what() << '\n';
            failure = 1;
        }
        require_collective_success(failure, "Cannot read the same accepted mother state on every rank");
        solver->import_response_ground_state(cell, *image, identity);
        image.reset();
        std::ofstream output;
        std::ofstream native_corrected_output;
        if (world_rank == 0)
        {
            output.open(request.output_path.c_str(), std::ios::out | std::ios::trunc);
            const std::string corrected_path = request.output_path + ".native_corrected.tsv";
            native_corrected_output.open(corrected_path.c_str(), std::ios::out | std::ios::trunc);
            write_header(output, cell.nat);
            write_header(native_corrected_output, cell.nat);
            failure = !output || !native_corrected_output;
        }
        require_collective_success(failure, "Cannot create response observations");
        observe_endpoint(*solver, cell, input, output, native_corrected_output, world_rank);
        for (int step = 0; step < request.propagation_steps; ++step)
        {
            solver->advance_response_memory(cell, 1);
            observe_endpoint(*solver, cell, input, output, native_corrected_output, world_rank);
        }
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
