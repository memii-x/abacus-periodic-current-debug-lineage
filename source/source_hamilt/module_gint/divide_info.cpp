#include "divide_info.h"

#ifdef __MPI
#include "grid_boxes.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_device.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <utility>
#endif

namespace ModuleGint
{

DivideInfo::DivideInfo(
    int startidx_bx_old, int startidx_by_old, int startidx_bz_old,
    int nbx_old, int nby_old, int nbz_old,
    std::shared_ptr<const UnitCellInfo> unitcell_info, bool is_redevided)
    : startidx_bx_old_(startidx_bx_old), startidx_by_old_(startidx_by_old), startidx_bz_old_(startidx_bz_old),
      nbx_old_(nbx_old), nby_old_(nby_old), nbz_old_(nbz_old),
      startidx_bx_new_(startidx_bx_old), startidx_by_new_(startidx_by_old), startidx_bz_new_(startidx_bz_old),
      nbx_new_(nbx_old), nby_new_(nby_old), nbz_new_(nbz_old),
      unitcell_info_(unitcell_info), is_redivided_(is_redevided)
    {
        if(!is_redivided_)
        {
            localcell_info_ = std::make_shared<LocalCellInfo>(startidx_bx_new_, startidx_by_new_, startidx_bz_new_,
                                                            nbx_new_, nby_new_, nbz_new_, unitcell_info_);
        }
        // Paired redistribution starts from a copy of this original FFT box.
    }


#ifdef __MPI
namespace
{
using SlabClock = std::chrono::steady_clock;
constexpr int potential_tag = 26701;
constexpr int density_tag = 26702;

double elapsed_since(const SlabClock::time_point& start)
{
    return std::chrono::duration<double>(SlabClock::now() - start).count();
}
} // namespace

// Gint entry points are sequential on a rank. A single geometry owns the
// mapped field or density increment and the donor's contiguous wire buffer.
struct DivideInfo::Exchange
{
    MPI_Comm comm = MPI_COMM_NULL;
    int rank = 0;
    int peer = 0;
    int step = 0;
    bool donor = false;
    int xy = 0;
    int original = 0;
    int kept = 0;
    int moved = 0;
    int kept_start = 0;
    int moved_start = 0;
    int count = 0;
    std::vector<double> local;
    std::vector<double> wire;
    int fields = 0;
    int densities = 0;
    double copy_time = 0.0;
    double message_time = 0.0;

    bool boxes = false;
    std::vector<GridBox> fft_boxes{};
    std::vector<GridBox> grid_boxes{};
    std::vector<double> receive;

    void redistribute(const double* from, double* to, bool reverse)
    {
        const auto& src = reverse ? grid_boxes : fft_boxes;
        const auto& dst = reverse ? fft_boxes : grid_boxes;
        const int tag = reverse ? density_tag : potential_tag;
        // At each round the same XOR mask pairs the active ranks. Each
        // direction can have a different volume, including zero.
        for (int mask = 0; mask < static_cast<int>(src.size()); ++mask)
        {
            const int other = rank ^ mask;
            const int out = src[rank].overlap(dst[other]).volume();
            const int in = dst[rank].overlap(src[other]).volume();
            if (!out && !in) { continue; }
            const auto pack = SlabClock::now();
            src[rank].rows(dst[other], [&](int offset, int pos, int n) {
                std::copy_n(from + offset, n, wire.data() + pos);
            });
            copy_time += elapsed_since(pack);
            if (mask)
            {
                const auto message = SlabClock::now();
                const auto send = [&]() {
                    if (out) { Parallel_Common::send_data(wire.data(), out, other, tag, comm); }
                };
                if (rank < other) { send(); }
                if (in) { Parallel_Common::recv_data(receive.data(), in, other, tag, comm, MPI_STATUS_IGNORE); }
                if (rank > other) { send(); }
                message_time += elapsed_since(message);
            }
            const auto unpack = SlabClock::now();
            const double* buffer = mask ? receive.data() : wire.data();
            dst[rank].rows(src[other], [&](int offset, int pos, int n) {
                if (reverse)
                {
                    for (int i = 0; i < n; ++i) { to[offset + i] += buffer[pos + i]; }
                }
                else { std::copy_n(buffer + pos, n, to + offset); }
            });
            copy_time += elapsed_since(unpack);
        }
    }

    ~Exchange()
    {
        if (!fields && !densities) { return; }
        // Non-root cout is suppressed by the host. Never synchronize on teardown.
        std::printf("RT_SLAB_TIME step=%d rank=%d peer=%d fields=%d densities=%d bytes_each=%zu "
                    "copy_s=%.9g message_s=%.9g\n",
                    step, rank, peer, fields, densities, sizeof(double) * count, copy_time, message_time);
    }
};

bool DivideInfo::pair_slabs(const Parallel::ParaWorld& pool, const std::vector<int>& widths, int step)
{
    // Two adjacent rank pairs on one node. Only an entirely empty outer
    // owner can give up its FFT box for local integration. The two FFT
    // boxes themselves and the Fourier transforms remain untouched.
    const int rank = pool.rank();
    const int outer = rank < 2 ? 0 : 3;
    const int inner = rank < 2 ? 1 : 2;
    const bool donor = rank == inner;
    const int nz = unitcell_info_->get_nbz();
    const auto first = [nz](int r) { return (nz / 4) * r + std::min(r, nz % 4); };
    const int outside = first(outer);
    const int outside_end = first(outer + 1);
    const int lo = first(inner);
    const int hi = first(inner + 1);
    if (hi - lo < 2) { return false; }

    std::vector<double> work(nz, 0.0);
    for (std::size_t i = 0; i < widths.size(); ++i)
    {
        if (!widths[i]) { continue; }
        const int z = i % nz;
        if (z >= outside && z < outside_end) { return false; }
        const double w = widths[i];
        work[z] += w * w;
    }
    double total = 0.0;
    for (int z = lo; z < hi; ++z) { total += work[z]; }
    int span = 0;
    double best = total;
    double cost = 0.0;
    for (int length = 1; length < hi - lo; ++length)
    {
        const int z = rank < 2 ? hi - length : lo + length - 1;
        cost += work[z];
        const double error = std::abs(total - 2.0 * cost);
        if (cost > 0.0 && cost < total && error < best)
        {
            span = length;
            best = error;
        }
    }
    if (!span) { return false; }

    const int bz = unitcell_info_->get_bgrid_info()->get_nmz();
    const int kept = hi - lo - span;
    const int kept_begin = rank < 2 ? lo : lo + span;
    const int moved_begin = rank < 2 ? hi - span : lo;
    const long long xy = 1LL * unitcell_info_->get_nmx() * unitcell_info_->get_nmy();
    if (xy * bz * (hi - lo) > std::numeric_limits<int>::max()) { return false; }
    auto ex = std::make_shared<Exchange>();
    ex->rank = rank;
    ex->step = step;
    ex->peer = donor ? outer : inner;
    ex->donor = donor;
    ex->comm = pool.comm();
    ex->xy = static_cast<int>(xy);
    ex->original = (hi - lo) * bz;
    ex->kept = kept * bz;
    ex->moved = span * bz;
    ex->kept_start = (kept_begin - lo) * bz;
    ex->moved_start = (moved_begin - lo) * bz;
    ex->count = ex->xy * ex->moved;
    startidx_bz_new_ = donor ? kept_begin : moved_begin;
    nbz_new_ = donor ? kept : span;
    localcell_info_ = std::make_shared<LocalCellInfo>(startidx_bx_old_, startidx_by_old_, startidx_bz_new_,
                                                     nbx_old_, nby_old_, nbz_new_, unitcell_info_);
    ex->local.resize(localcell_info_->get_mgrids_num());
    if (donor) { ex->wire.resize(ex->count); }
    exchange_ = std::move(ex);
    is_redivided_ = true;
    return true;
}

bool DivideInfo::balance_boxes(const Parallel::ParaWorld& pool, const std::vector<int>& widths, int step, bool estimate_gain)
{
    const auto& uc = *unitcell_info_;
    auto ex = std::make_shared<Exchange>();
    const GridCuts cuts(uc.get_nbx(), uc.get_nby(), uc.get_nbz(), widths);
    if (!cuts.plan(pool.size(), ex->fft_boxes, ex->grid_boxes)
        || (estimate_gain && !cuts.worth_exchange(ex->fft_boxes, ex->grid_boxes)))
    {
        return false;
    }
    const int rank = pool.rank();
    const GridBox mine = ex->grid_boxes[rank];
    const auto& bg = *uc.get_bgrid_info();
    const int scale[] = {bg.get_nmx(), bg.get_nmy(), bg.get_nmz()};
    for (auto* layout : {&ex->fft_boxes, &ex->grid_boxes})
    {
        for (auto& box : *layout)
        {
            for (int d = 0; d < 3; ++d)
            {
                box.lo[d] *= scale[d];
                box.hi[d] *= scale[d];
            }
            if (box.volume() > std::numeric_limits<int>::max()) { return false; }
        }
    }
    ex->rank = rank;
    ex->peer = -1;
    ex->step = step;
    ex->boxes = true;
    ex->comm = pool.comm();
    long long capacity = 0;
    for (int r = 0; r < pool.size(); ++r)
    {
        const auto send = ex->fft_boxes[rank].overlap(ex->grid_boxes[r]).volume();
        const auto recv = ex->grid_boxes[rank].overlap(ex->fft_boxes[r]).volume();
        capacity = std::max(capacity, std::max(send, recv));
        if (r != rank) { ex->count += static_cast<int>(send); }
    }
    ex->wire.resize(capacity);
    ex->receive.resize(capacity);
    startidx_bx_new_ = mine.lo[0];
    startidx_by_new_ = mine.lo[1];
    startidx_bz_new_ = mine.lo[2];
    nbx_new_ = mine.length(0);
    nby_new_ = mine.length(1);
    nbz_new_ = mine.length(2);
    localcell_info_ = std::make_shared<LocalCellInfo>(startidx_bx_new_, startidx_by_new_, startidx_bz_new_,
                                                      nbx_new_, nby_new_, nbz_new_, unitcell_info_);
    ex->local.resize(localcell_info_->get_mgrids_num());
    exchange_ = std::move(ex);
    is_redivided_ = true;
    return true;
}

int DivideInfo::transfer_planes() const
{
    return exchange_ ? exchange_->moved : 0;
}

int DivideInfo::local_points() const
{
    if (exchange_) { return static_cast<int>(exchange_->local.size()); }
    return localcell_info_ ? localcell_info_->get_mgrids_num() : 0;
}

const double* DivideInfo::import_field(const double* fft) const
{
    if (!exchange_) { return fft; }
    import_field(fft, exchange_->local.data());
    return exchange_->local.data();
}

void DivideInfo::import_field(const double* fft, double* local) const
{
    if (!exchange_ || !local) { return; }
    auto& e = *exchange_;
    if (e.boxes)
    {
        e.redistribute(fft, local, false);
        ++e.fields;
        return;
    }
    if (e.donor)
    {
        // z runs fastest. The borrowed planes are not one contiguous
        // subarray of the old slab, but one slice of each (x,y) row.
        const auto start = SlabClock::now();
        for (int i = 0; i < e.xy; ++i)
        {
            const double* row = fft + i * e.original;
            std::copy_n(row + e.kept_start, e.kept, local + i * e.kept);
            std::copy_n(row + e.moved_start, e.moved, e.wire.data() + i * e.moved);
        }
        e.copy_time += elapsed_since(start);
    }
    const auto message = SlabClock::now();
    if (e.donor) { Parallel_Common::send_data(e.wire.data(), e.count, e.peer, potential_tag, e.comm); }
    else { Parallel_Common::recv_data(local, e.count, e.peer, potential_tag, e.comm, MPI_STATUS_IGNORE); }
    e.message_time += elapsed_since(message);
    ++e.fields;
}

double* DivideInfo::begin_density() const
{
    auto& e = *exchange_;
    const auto start = SlabClock::now();
    std::fill(e.local.begin(), e.local.end(), 0.0);
    e.copy_time += elapsed_since(start);
    return e.local.data();
}

void DivideInfo::export_density(double* fft) const
{
    if (!exchange_) { return; }
    export_density(exchange_->local.data(), fft);
}

void DivideInfo::export_density(const double* local, double* fft) const
{
    if (!exchange_ || !local) { return; }
    auto& e = *exchange_;
    if (e.boxes)
    {
        e.redistribute(local, fft, true);
        ++e.densities;
        return;
    }
    if (!e.donor && local != e.local.data())
    {
        const auto copy = SlabClock::now();
        std::copy_n(local, e.local.size(), e.local.data());
        e.copy_time += elapsed_since(copy);
    }
    const auto message = SlabClock::now();
    if (e.donor) { Parallel_Common::recv_data(e.wire.data(), e.count, e.peer, density_tag, e.comm, MPI_STATUS_IGNORE); }
    else { Parallel_Common::send_data(e.local.data(), e.count, e.peer, density_tag, e.comm); }
    e.message_time += elapsed_since(message);
    ++e.densities;
    if (!e.donor) { return; }

    // The API adds to rho. Never send the existing values or overwrite the
    // helper's own FFT planes, which have no contribution from local AOs.
    const auto start = SlabClock::now();
    for (int i = 0; i < e.xy; ++i)
    {
        double* row = fft + i * e.original;
        const double* here = local + i * e.kept;
        const double* there = e.wire.data() + i * e.moved;
        for (int z = 0; z < e.kept; ++z) { row[e.kept_start + z] += here[z]; }
        for (int z = 0; z < e.moved; ++z) { row[e.moved_start + z] += there[z]; }
    }
    e.copy_time += elapsed_since(start);
}
#endif
} // namespace ModuleGint
