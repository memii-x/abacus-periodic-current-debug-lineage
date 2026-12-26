#include "zone_wave.h"

#ifdef __MPI
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
// Only integer indices survive a step. The communicator, k partition,
// variable return limits, coefficients and physical phases are always fresh.
struct ZoneColumnMap
{
    int basis = 0;
    int occupied = 0;
    std::vector<int> axes;
    std::vector<std::vector<int>> slots;
};

namespace
{
void all_valid(bool valid, const char* reason, const Parallel::ParaWorld& world)
{
    int failed = !valid;
    Parallel::reduce_max(failed, world);
    if (failed)
    {
        throw std::invalid_argument(reason);
    }
}
} // namespace

void ZoneWave::Segments::append(long long length)
{
    if (length < 0 || length > std::numeric_limits<int>::max() - size)
    {
        throw std::overflow_error("Zone coefficient exchange size");
    }
    offsets.push_back(size);
    counts.push_back(static_cast<int>(length));
    size += static_cast<int>(length);
}

bool ZoneWave::supports(const Parallel_Orbitals& layout, int nk, int bands, int occupied)
{
    const int n = layout.get_global_row_size();
    return nk > 0 && occupied > 0 && occupied <= bands && bands <= n
        && layout.desc_wfc[1] == layout.desc[1] && layout.desc_wfc[2] == n && layout.desc_wfc[3] == bands
        && layout.desc_wfc[4] == layout.desc[4] && layout.desc_wfc[5] == layout.desc[5]
        && layout.desc_wfc[6] == 0 && layout.desc_wfc[7] == 0 && layout.desc_wfc[8] == layout.nrow
        && nk <= std::numeric_limits<int>::max() / n / occupied;
}

ZoneWave::ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied)
    : ZoneWave(layout, nk, bands, occupied, 0, nk)
{
}

ZoneWave::ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied, int offset, int storage_nk)
    : ZoneWave(layout, nk, bands, occupied, offset, storage_nk, nullptr)
{
}

ZoneWave::ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied,
                   int offset, int storage_nk, Map* cache)
    : nk_(nk), offset_(offset), storage_nk_(storage_nk), bands_(bands), rows_(layout.nrow), cols_(layout.ncol_bands)
{
    const auto comm = layout.comm();
    world_ = Parallel::ParaWorld::make_mpi_ptr("zone_wave", comm);
    const int ranks = world_->size();
    const int me = world_->rank();
    const int n = layout.get_global_row_size();
    const bool valid = supports(layout, nk, bands, occupied) && offset >= 0 && offset <= storage_nk - nk;
    all_valid(valid, "Zone wave layout", *world_);
    basis_ = n;
    extent_ = n * occupied;
    first_ = static_cast<int>(1LL * nk * me / ranks);
    count_ = static_cast<int>(1LL * nk * (me + 1) / ranks) - first_;
    // Exchange the two axes instead of their Cartesian product. Comparing
    // them in communicator order catches remote ownership changes too.
    std::vector<int> local{rows_, 0};
    for (int i = 0; i < rows_; ++i)
    {
        local.push_back(layout.local2global_row(i));
    }
    for (int j = 0; j < cols_; ++j)
    {
        const int col = layout.local2global_col(j);
        if (col >= occupied) { break; }
        local.push_back(col);
        ++local[1];
    }
    std::vector<int> axes = Parallel_Reduce::allgather_comm(local, comm);
    if (cache && *cache && (*cache)->basis == n && (*cache)->occupied == occupied && (*cache)->axes == axes)
    {
        map_ = *cache;
        reused_map_ = true;
    }
    else
    {
        std::shared_ptr<ZoneColumnMap> plan = std::make_shared<ZoneColumnMap>();
        plan->basis = n;
        plan->occupied = occupied;
        plan->slots.resize(ranks);
        std::size_t pos = 0;
        std::vector<int> seen(extent_);
        for (int rank = 0; rank < ranks; ++rank)
        {
            const int nr = axes.at(pos++);
            const int nc = axes.at(pos++);
            std::vector<int>& slots = plan->slots[rank];
            slots.reserve(std::size_t(nr) * nc);
            for (int j = 0; j < nc; ++j)
            {
                const int col = axes.at(pos + nr + j);
                for (int i = 0; i < nr; ++i)
                {
                    const int index = axes.at(pos + i) + n * col;
                    ++seen.at(index);
                    slots.push_back(index);
                }
            }
            pos += nr + nc;
        }
        if (pos != axes.size() || std::count(seen.begin(), seen.end(), 1) != extent_)
        {
            throw std::invalid_argument("Zone occupied coefficient coverage");
        }
        plan->axes.swap(axes);
        map_ = plan;
        if (cache) { *cache = map_; }
    }
    active_ = static_cast<int>(map_->slots[me].size());
    for (int rank = 0; rank < ranks; ++rank)
    {
        const int span = static_cast<int>(1LL * nk * (rank + 1) / ranks - 1LL * nk * rank / ranks);
        distributed_.append(1LL * span * active_);
        owned_.append(1LL * count_ * map_->slots[rank].size());
    }
}

void ZoneWave::limit_returns(const std::vector<int>& active_bands, const ModuleBase::matrix& weights)
{
    const int capacity = extent_ / basis_;
    const auto& local = map_->slots[world_->rank()];
    bool valid = active_bands.size() == static_cast<std::size_t>(nk_)
                 && weights.nr == nk_ && weights.nc == bands_ && std::is_sorted(local.begin(), local.end());
    for (int width : active_bands)
    {
        valid = valid && width > 0 && width <= capacity;
    }
    std::vector<int> limits;
    std::vector<double> common;
    if (valid)
    {
        try
        {
            limits = active_bands;
            common.resize(nk_ * capacity);
            for (int k = 0; k < nk_; ++k)
            {
                for (int b = 0; b < capacity; ++b) { common[k * capacity + b] = weights(k, b); }
            }
        }
        catch (const std::exception&)
        {
            valid = false;
        }
    }
    all_valid(valid, "Invalid zone return band limits", *world_);
    // The owner and the distributed endpoint DMK must use the same
    // frozen weights, even if their positive prefixes have identical sizes.
    Parallel::bcast_double(common.data(), nk_ * capacity, *world_);
    bool same = true;
    for (int k = 0; k < nk_; ++k)
    {
        for (int b = 0; b < capacity; ++b)
        {
            const double w = common[k * capacity + b];
            same = same && w == weights(k, b) && (w > 0.0) == (b < limits[k]);
        }
    }
    all_valid(same, "Inconsistent zone occupation weights", *world_);
    for (int& width : limits)
    {
        width *= basis_;
    }
    return_extents_.swap(limits);
}

int ZoneWave::return_count(int k, const std::vector<int>& map) const
{
    if (return_extents_.empty())
    {
        return static_cast<int>(map.size());
    }
    // BLACS owns noncontiguous global bands. Each map is ordered by the
    // global column-major slot, so a global prefix is also a local prefix.
    const auto end = std::lower_bound(map.begin(), map.end(), return_extents_[k]);
    return static_cast<int>(end - map.begin());
}

ZoneScalar* ZoneWave::base(const Wave& wave) const
{
    const bool valid = wave.get_k_first() && wave.get_nk() == storage_nk_ && wave.get_nbands() == cols_
        && wave.get_nbasis() == rows_ && (!active_ || wave.get_pointer());
    all_valid(valid, "Zone k-first wavefunction storage", *world_);
    const std::size_t skip = std::size_t(offset_) * rows_ * cols_;
    return active_ ? wave.get_pointer() - wave.get_psi_bias() + skip : nullptr;
}

void ZoneWave::prepare(std::vector<ZoneScalar>& host, std::vector<ZoneScalar>& owner) const
{
    bool ok = true;
    try
    {
        host.resize(std::size_t(distributed_.size) + 1);
        owner.resize(std::size_t(owned_.size) + 1);
    }
    catch (const std::exception&)
    {
        ok = false;
    }
    all_valid(ok, "Zone exchange allocation failed", *world_);
}

std::vector<ZoneScalar> ZoneWave::gather(const Wave& wave) const
{
    return gather(wave, nullptr);
}

std::vector<ZoneScalar> ZoneWave::gather(const Wave& wave, std::vector<ZoneScalar>* staging) const
{
    const ZoneScalar* input = base(wave);
    const std::size_t stride = std::size_t(rows_) * cols_;
    const std::size_t first = std::size_t(distributed_.size) + 1;
    const std::size_t span = first + std::size_t(owned_.size) + 1;
    std::vector<ZoneScalar> storage;
    // Do not grow a retained buffer, for example on a single process.
    if (!staging || staging->size() < span) { staging = &storage; }
    std::vector<ZoneScalar> out;
    bool ok = true;
    try
    {
        if (staging == &storage) { storage.resize(span); }
        out.resize(std::size_t(count_) * extent_);
    }
    catch (const std::exception&) { ok = false; }
    all_valid(ok, "Zone input allocation failed", *world_);
    auto* packed = staging->data();
    auto* received = packed + first;
    const int length = active_ ? nk_ : 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(distributed_.size >= 65536)
#endif
    for (int k = 0; k < length; ++k)
    {
        std::copy_n(input + k * stride, active_, packed + std::size_t(k) * active_);
    }
    Parallel::alltoallv_complex(packed, distributed_.counts.data(), distributed_.offsets.data(),
                               received, owned_.counts.data(), owned_.offsets.data(), *world_);
    // One worker writes each complete column block. Empty map entries
    // participate in the exchange without dereferencing a missing column.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(owned_.size >= 65536)
#endif
    for (int k = 0; k < count_; ++k)
    {
        for (std::size_t r = 0; r < map_->slots.size(); ++r)
        {
            const auto* p = received + owned_.offsets[r] + std::size_t(k) * map_->slots[r].size();
            for (int slot : map_->slots[r]) { out[k * extent_ + slot] = *p++; }
        }
    }
    return out;
}

void ZoneWave::return_shared(const std::vector<ZoneScalar>& columns, Wave& wave) const
{
    auto* out = base(wave);
    const auto& local = map_->slots[world_->rank()];
    const std::size_t stride = std::size_t(rows_) * cols_;
    bool valid = columns.size() == std::size_t(nk_) * extent_;
    // The maps partition all occupied rows. Verify every coefficient once,
    // before publishing any of them. Empty ranks join the same reduction.
    if (valid)
    {
        int invalid = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(| : invalid) if(columns.size() >= 65536)
#endif
        for (int k = first_; k < first_ + count_; ++k)
        {
            const int limit = return_extents_.empty() ? extent_ : return_extents_[k];
            for (int i = 0; i < limit; ++i)
            {
                if (!std::isfinite(std::abs(columns[k * extent_ + i]))) { invalid = 1; }
            }
        }
        valid = invalid == 0;
    }
    all_valid(valid, "Invalid shared zone wavefunction", *world_);
    if (!active_) { return; }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < nk_; ++k)
    {
        const int count = return_count(k, local);
        for (int j = 0; j < count; ++j)
        {
            out[k * stride + j] = columns[k * extent_ + local[j]];
        }
    }
}

double ZoneWave::return_columns(const std::vector<ZoneScalar>& input, Wave& wave, bool check) const
{
    ZoneScalar* out = base(wave);
    const bool valid = input.size() == std::size_t(count_) * extent_;
    all_valid(valid, "Zone trial coefficient extent", *world_);
    std::vector<ZoneScalar> packed;
    std::vector<ZoneScalar> received;
    prepare(received, packed);
    for (int r = 0; r < world_->size(); ++r)
    {
        ZoneScalar* p = packed.data() + owned_.offsets[r];
        const auto& map = map_->slots[r];
        for (int k = 0; k < count_; ++k)
        {
            const int channel_k = first_ + k;
            const int count = return_count(channel_k, map);
            for (int j = 0; j < count; ++j)
            {
                p[j] = input[k * extent_ + map[j]];
            }
            // prepare() value-initializes padding. Never read trial tail slots.
            p += map.size();
        }
    }
    Parallel::alltoallv_complex(packed.data(), owned_.counts.data(), owned_.offsets.data(),
                               received.data(), distributed_.counts.data(), distributed_.offsets.data(), *world_);
    double error = 0.0;
    const std::size_t stride = std::size_t(rows_) * cols_;
    const auto& local = map_->slots[world_->rank()];
    for (int k = 0; k < nk_; ++k)
    {
        const int count = return_count(k, local);
        for (int j = 0; j < count; ++j)
        {
            const ZoneScalar value = received[k * active_ + j];
            const double delta = check ? std::abs(value - out[k * stride + j]) : std::abs(value);
            if (!std::isfinite(delta))
            {
                error = std::numeric_limits<double>::infinity();
            }
            else if (check)
            {
                error = std::max(error, delta);
            }
        }
    }
    Parallel::reduce_max(error, *world_);
    if (!std::isfinite(error))
    {
        throw std::runtime_error("Nonfinite zone wavefunction");
    }
    if (!check && active_)
    {
        for (int k = 0; k < nk_; ++k)
        {
            const int count = return_count(k, local);
            std::copy_n(received.data() + k * active_, count, out + k * stride);
        }
    }
    return error;
}
} // namespace module_rt
#endif
