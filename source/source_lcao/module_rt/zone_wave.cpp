#include "zone_wave.h"

#ifdef __MPI
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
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
    : nk_(nk), offset_(offset), storage_nk_(storage_nk), bands_(bands), rows_(layout.nrow), cols_(layout.ncol_bands)
{
    const auto comm = layout.comm();
    world_ = Parallel::ParaWorld::make_mpi_ptr("zone_wave", comm);
    const int ranks = world_->size();
    const int me = world_->rank();
    const int n = layout.get_global_row_size();
    const bool valid = supports(layout, nk, bands, occupied) && offset >= 0 && offset <= storage_nk - nk;
    all_valid(valid, "Zone wave layout", *world_);
    extent_ = n * occupied;
    first_ = static_cast<int>(1LL * nk * me / ranks);
    count_ = static_cast<int>(1LL * nk * (me + 1) / ranks) - first_;
    std::vector<int> local{0};
    for (int j = 0; j < cols_; ++j)
    {
        const int col = layout.local2global_col(j);
        if (col >= occupied)
        {
            break;
        }
        for (int i = 0; i < rows_; ++i)
        {
            local.push_back(layout.local2global_row(i) + n * col);
        }
    }
    active_ = static_cast<int>(local.size()) - 1;
    local[0] = active_;
    const std::vector<int> indices = Parallel_Reduce::allgather_comm(local, comm);
    std::size_t pos = 0;
    std::vector<int> seen(extent_);
    for (int rank = 0; rank < ranks; ++rank)
    {
        const int length = indices.at(pos++);
        const int span = static_cast<int>(1LL * nk * (rank + 1) / ranks - 1LL * nk * rank / ranks);
        distributed_.append(1LL * span * active_);
        owned_.append(1LL * count_ * length);
        maps_.emplace_back();
        for (int j = 0; j < length; ++j)
        {
            const int index = indices.at(pos++);
            ++seen.at(index);
            maps_.back().push_back(index);
        }
    }
    if (std::count(seen.begin(), seen.end(), 1) != extent_)
    {
        throw std::invalid_argument("Zone occupied coefficient coverage");
    }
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
    const ZoneScalar* input = base(wave);
    const std::size_t stride = std::size_t(rows_) * cols_;
    std::vector<ZoneScalar> packed;
    std::vector<ZoneScalar> received;
    prepare(packed, received);
    for (int k = 0; active_ && k < nk_; ++k)
    {
        std::copy_n(input + k * stride, active_, packed.data() + k * active_);
    }
    Parallel::alltoallv_complex(packed.data(), distributed_.counts.data(), distributed_.offsets.data(),
                               received.data(), owned_.counts.data(), owned_.offsets.data(), *world_);
    std::vector<ZoneScalar> out(std::size_t(count_) * extent_);
    for (int r = 0; r < world_->size(); ++r)
    {
        const ZoneScalar* p = received.data() + owned_.offsets[r];
        for (int k = 0; k < count_; ++k)
        {
            for (int slot : maps_[r])
            {
                out[k * extent_ + slot] = *p++;
            }
        }
    }
    return out;
}

void ZoneWave::return_shared(const std::vector<ZoneScalar>& columns, Wave& wave) const
{
    auto* out = base(wave);
    const auto& local = maps_[world_->rank()];
    const std::size_t stride = std::size_t(rows_) * cols_;
    bool valid = columns.size() == std::size_t(nk_) * extent_;
    // The maps partition all occupied rows. Verify every coefficient once,
    // before publishing any of them. Empty ranks join the same reduction.
    if (valid)
    {
        for (int k = first_; k < first_ + count_; ++k)
        {
            for (int i = 0; i < extent_; ++i)
            {
                if (!std::isfinite(std::abs(columns[k * extent_ + i]))) { valid = false; }
            }
        }
    }
    all_valid(valid, "Invalid shared zone wavefunction", *world_);
    if (!active_) { return; }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < nk_; ++k)
    {
        for (int j = 0; j < active_; ++j)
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
        for (int k = 0; k < count_; ++k)
        {
            for (int slot : maps_[r])
            {
                *p++ = input[k * extent_ + slot];
            }
        }
    }
    Parallel::alltoallv_complex(packed.data(), owned_.counts.data(), owned_.offsets.data(),
                               received.data(), distributed_.counts.data(), distributed_.offsets.data(), *world_);
    double error = 0.0;
    const std::size_t stride = std::size_t(rows_) * cols_;
    for (int k = 0; k < nk_; ++k)
    {
        for (int j = 0; j < active_; ++j)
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
            std::copy_n(received.data() + k * active_, active_, out + k * stride);
        }
    }
    return error;
}
} // namespace module_rt
#endif
