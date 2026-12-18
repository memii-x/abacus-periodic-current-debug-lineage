#include "endpoint_overlap.h"

#ifdef __MPI
#include "zone_overlap.h"
#include "zone_readout.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Values = std::vector<ZoneScalar>;
using Clock = std::chrono::steady_clock;

// The same physical k range as ZoneWave. Each source sends H then S for a k.
// The slots are obtained from the actual AO layout, including reordered grids.
void gather_operators(const ModuleRT::UnitaryEndpointHamilt& endpoint,
                      const Parallel_Orbitals& layout, const ZoneWave& owner, int nk,
                      Values& h, Values& s)
{
    const auto comm = layout.comm();
    const auto world = Parallel::ParaWorld::make_mpi("endpoint_overlap", comm);
    const int ranks = world.size();
    const int n = layout.get_global_row_size();
    const int area = n * n;
    const int local = static_cast<int>(layout.get_local_size());
    std::vector<int> slots{local};
    for (int j = 0; j < layout.ncol; ++j)
    {
        const int col = layout.local2global_col(j);
        for (int i = 0; i < layout.nrow; ++i)
        {
            slots.push_back(layout.local2global_row(i) + n * col);
        }
    }
    const auto maps = Parallel_Reduce::allgather_comm(slots, comm);
    std::vector<int> send_count(ranks);
    std::vector<int> send_offset(ranks);
    std::vector<int> receive_count(ranks);
    std::vector<int> receive_offset(ranks);
    std::vector<int> first_slot(ranks);
    int pos = 0;
    int total = 0;
    for (int r = 0; r < ranks; ++r)
    {
        const int first = static_cast<int>(1LL * nk * r / ranks);
        const int last = static_cast<int>(1LL * nk * (r + 1) / ranks);
        send_offset[r] = 2 * first * local;
        send_count[r] = 2 * (last - first) * local;
        const int size = maps.at(pos++);
        first_slot[r] = pos;
        pos += size;
        receive_offset[r] = total;
        receive_count[r] = 2 * owner.count() * size;
        total += receive_count[r];
    }
    if (pos != area + ranks || total != 2 * owner.count() * area)
    {
        throw std::invalid_argument("Endpoint AO layout coverage");
    }
    Values packed;
    Values received;
    int failed = 0;
    try
    {
        packed.resize(2 * nk * local + 1);
        received.resize(total + 1);
        h.resize(total / 2);
        s.resize(total / 2);
    }
    catch (const std::exception&)
    {
        failed = 1;
    }
    Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, comm);
    if (failed) { throw std::runtime_error("Endpoint H/S exchange allocation failed"); }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < nk; ++k)
    {
        auto* dst = packed.data() + 2 * k * local;
        std::copy_n(endpoint.local_h(k).data(), local, dst);
        std::copy_n(endpoint.local_s(k).data(), local, dst + local);
    }
    Parallel::alltoallv_complex(packed.data(), send_count.data(), send_offset.data(),
                               received.data(), receive_count.data(), receive_offset.data(), world);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < owner.count(); ++k)
    {
        for (int r = 0; r < ranks; ++r)
        {
            const int size = maps[first_slot[r] - 1];
            const auto* source = received.data() + receive_offset[r] + 2 * k * size;
            for (int i = 0; i < size; ++i)
            {
                const int index = k * area + maps[first_slot[r] + i];
                h[index] = source[i];
                s[index] = source[size + i];
            }
        }
    }
}
} // namespace

bool EndpointForceView::enabled(const Parallel_Orbitals& layout, const K_Vectors& points) const
{
    const char* mode = std::getenv("ABACUS_RT_FORCE");
    const int n = layout.get_global_row_size();
    const int nk = points.get_nks();
    const int bands = weights_.nc;
    const bool requested = ModuleBase::SpatialKernelScope::use_fixed(mode, "endpoint");
    int use = requested && nk > 0 && n > 0 && bands > 0 && bands <= n
              && weights_.nr == nk && wave_.get_nk() == nk && wave_.get_k_first()
              && wave_.get_nbands() == layout.ncol_bands && wave_.get_nbasis() == layout.nrow
              && layout.desc_wfc[1] == layout.desc[1] && layout.desc_wfc[2] == n && layout.desc_wfc[3] == bands
              && layout.desc_wfc[4] == layout.desc[4] && layout.desc_wfc[5] == layout.desc[5]
              && layout.desc_wfc[6] == 0 && layout.desc_wfc[7] == 0 && layout.desc_wfc[8] == layout.nrow
              && 2LL * n * n <= std::numeric_limits<int>::max() / nk;
    const auto comm = layout.comm();
    Parallel_Reduce::reduce_comm_in_place(&use, 1, MPI_MIN, comm);
    return use != 0;
}

void EndpointForceView::contract(ModuleBase::matrix& force, const K_Vectors& points,
                                 const Parallel_Orbitals& layout, const UnitCell& cell,
                                 const std::vector<hamilt::HContainer<double>*>& gradients,
                                 const ZoneVector& electric_ry)
{
    const auto start = Clock::now();
    const int nk = points.get_nks();
    const int last = nk - 1;
    endpoint_.updateHk(last);
    CurrentFrame frame;
    frame.n = layout.get_global_row_size();
    frame.bands = zone_occupied_count(weights_, layout);
    frame.field = endpoint_.identity().a_ha;
    frame.lattice = {{cell.a1, cell.a2, cell.a3}};
    frame.lat0 = cell.lat0;
    const ZoneWave owner(layout, nk, weights_.nc, frame.bands);
    const auto comm = layout.comm();
    frame.coefficients = owner.gather(wave_);
    for (int i = 0; i < owner.count(); ++i)
    {
        const int k = owner.first() + i;
        frame.points.push_back(points.kvec_d[k]);
        for (int j = 0; j < frame.bands; ++j)
        {
            frame.weights.push_back(weights_(k, j));
        }
    }
    for (int d = 0; d < 3; ++d)
    {
        gather_scalar_bank(*gradients[d], layout, frame.banks[d + 2]);
    }
    const auto assembled = Clock::now();
    Values h;
    Values s;
    gather_operators(endpoint_, layout, owner, nk, h, s);
    const auto ready = Clock::now();
    const int width = 3 * cell.nat;
    const int size = nk * width;
    std::vector<double> terms;
    CurrentTimes timing;
    int failed = 0;
    try
    {
        const int* offsets = cell.get_iat2iwt();
        std::vector<int> starts(offsets, offsets + cell.nat);
        starts.push_back(frame.n);
        const auto mine = scalar_overlap_folded(frame, electric_ry, starts, timing, h, s);
        terms.resize(size);
        std::copy(mine.begin(), mine.end(), terms.begin() + width * owner.first());
    }
    catch (const std::exception& error)
    {
        failed = 1;
        std::cerr << "Endpoint overlap k group " << owner.first() << ": " << error.what() << std::endl;
    }
    Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, comm);
    if (failed) { throw std::runtime_error("Full-grid endpoint overlap failed"); }
    Parallel_Reduce::reduce_comm_in_place(terms.data(), size, MPI_SUM, comm);
    std::vector<double> total(width, 0.);
    for (int k = 0; k < nk; ++k)
    {
        for (int i = 0; i < width; ++i)
        {
            total[i] += terms[k * width + i];
        }
    }
    for (double x : total)
    {
        if (!std::isfinite(x)) { throw std::runtime_error("Nonfinite endpoint overlap"); }
    }
    std::copy(total.begin(), total.end(), force.c);
    const auto end = Clock::now();
    int ranks = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(comm, ranks, rank);
    if (rank == 0)
    {
        const int step = endpoint_.identity().electronic_step;
        std::ostringstream line;
        line << std::scientific << std::setprecision(16)
             << "RT_OVERLAP step=" << step << " mode=endpoint nk=" << nk << " atoms=" << cell.nat
             << " bands=" << frame.bands << " spin=1 import=" << std::chrono::duration<double>(assembled-start).count()
             << " hs=" << std::chrono::duration<double>(ready-assembled).count()
             << " fold=" << timing.fold << " contract=" << timing.trace
             << " elapsed=" << std::chrono::duration<double>(end-start).count() << '\n';
        const char* trace = std::getenv("ABACUS_RT_FORCE_TRACE");
        if (trace && std::strcmp(trace, "1") == 0)
        {
            line << "RT_OVERLAP_TRACE " << step;
            for (double x : total) { line << " " << x; }
            for (double x : terms) { line << " " << x; }
            line << '\n';
        }
        std::cout << line.str();
    }
}
} // namespace module_rt
#endif
