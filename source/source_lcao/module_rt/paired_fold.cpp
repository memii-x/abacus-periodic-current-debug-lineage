#include "paired_fold.h"
#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/module_external/blas_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Scalar = PairedFold::Scalar;
using Vector = PairedFold::Vector;
using Image = ModuleBase::Vector3<int>;
using Pair = hamilt::AtomPair<Scalar>;
// Performance tile only. Both phases are evaluated in one matrix product.
const int tile = PairedFold::width();

struct Factors
{
    Vector image;
    Scalar stage;
    Scalar arrival;
};

struct Scratch
{
    std::vector<Scalar> blocks;
    std::vector<Scalar> phases;
    std::vector<Scalar> values;

    void apply(const Pair& pair, const std::vector<Factors>& factors,
               const Vector* points, int count, const Parallel_Orbitals& layout, Scalar* output)
    {
        const int nr = static_cast<int>(factors.size());
        const int rows = pair.get_row_size();
        const int cols = pair.get_col_size();
        if (!rows || !cols || !nr)
        {
            return;
        }
        const int area = rows * cols;
        const int width = 2 * count;
        blocks.resize(std::size_t(area) * nr);
        phases.resize(std::size_t(width) * nr);
        values.resize(std::size_t(area) * width);
        for (int j = 0; j < nr; ++j)
        {
            std::copy_n(pair.get_pointer(j), area, blocks.data() + std::size_t(area) * j);
            const auto& f = factors[j];
            for (int k = 0; k < count; ++k)
            {
                const double arg = (points[k] * f.image) * ModuleBase::TWO_PI;
                double sn = 0.0;
                double cs = 0.0;
                ModuleBase::libm::sincos(arg, &sn, &cs);
                const Scalar z(cs, sn);
                phases[std::size_t(k) * nr + j] = z * f.stage;
                phases[std::size_t(k + count) * nr + j] = z * f.arrival;
            }
        }
        // R blocks are independently row-major. Flatten each into one column.
        BlasConnector::gemm_cm('N', 'N', area, width, nr, Scalar(1), blocks.data(), area,
                               phases.data(), nr, Scalar(0), values.data(), area);
        for (int k = 0; k < width; ++k)
        {
            const Scalar* src = values.data() + std::size_t(k) * area;
            Scalar* dst = output + std::size_t(k) * layout.nloc
                          + std::size_t(pair.get_begin_col()) * layout.nrow + pair.get_begin_row();
            for (int j = 0; j < cols; ++j)
            {
                for (int i = 0; i < rows; ++i)
                {
                    dst[std::size_t(j) * layout.nrow + i] += src[i * cols + j];
                }
            }
        }
    }
};
} // namespace

PairedFold::PairedFold(const Bank& hr, const Bank& sr, const UnitCell& cell,
                       const Parallel_Orbitals& layout, const std::vector<Vector>& points,
                       const Vector& state, const Phases& stage, ModuleRT::SewingTiming* timing, ResidentK* resident)
    : RealSpaceEndpointMatrices<Scalar>(hr, sr, cell, layout, points, state, true, timing),
      hr_(hr), sr_(sr), cell_(cell), layout_(layout), points_(points), state_(state), stage_(stage), resident_(resident)
{
}

void PairedFold::fill(const Bank& bank, std::vector<Scalar>& output)
{
    output.assign(std::max<std::size_t>(1, std::size_t(2 * count_) * layout_.nloc), Scalar(0));
    const int pairs = bank.size_atom_pairs();
    std::vector<std::vector<Factors>> factors(pairs);
    for (int p = 0; p < pairs; ++p)
    {
        const auto& pair = bank.get_atom_pair(p);
        const int rows = pair.get_row_size();
        const int cols = pair.get_col_size();
        if (!rows || !cols)
        {
            continue;
        }
        if (rows < 0 || cols < 0 || pair.get_begin_row() < 0 || pair.get_begin_col() < 0
            || pair.get_begin_row() > layout_.nrow - rows || pair.get_begin_col() > layout_.ncol - cols
            || rows > std::numeric_limits<int>::max() / cols || pair.get_R_size() > std::numeric_limits<int>::max())
        {
            throw std::invalid_argument("Invalid paired fold block");
        }
        factors[p].reserve(pair.get_R_size());
        for (int j = 0; j < static_cast<int>(pair.get_R_size()); ++j)
        {
            const Image r = pair.get_R_index(j);
            const auto cart = double(r.x) * cell_.a1 + double(r.y) * cell_.a2 + double(r.z) * cell_.a3;
            const double arg = state_ * cart * cell_.lat0;
            if (!pair.get_pointer(j) || !std::isfinite(arg))
            {
                throw std::invalid_argument("Invalid paired fold values");
            }
            factors[p].push_back({Vector(r.x, r.y, r.z), stage_.at(r), std::polar(1.0, arg)});
        }
    }
    // As in folding_HR_td, different atom pairs write disjoint AO rectangles.
    int failed = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(|:failed)
#endif
    {
        Scratch work;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int p = 0; p < pairs; ++p)
        {
            try
            {
                work.apply(bank.get_atom_pair(p), factors[p], points_.data() + first_, count_, layout_, output.data());
            }
            catch (...)
            {
                failed = 1;
            }
        }
    }
    if (failed)
    {
        throw std::runtime_error("Paired fold workspace failed");
    }
}

void PairedFold::matrices(int k, EndpointMatrices& stage, EndpointMatrices& arrival)
{
    if (k < 0 || std::size_t(k) >= points_.size() || layout_.nrow < 0 || layout_.ncol < 0
        || std::size_t(layout_.nrow) * layout_.ncol != std::size_t(layout_.nloc))
    {
        throw std::invalid_argument("Invalid paired fold layout or k point");
    }
    if (k < first_ || k >= first_ + count_)
    {
        first_ = k;
        count_ = static_cast<int>(std::min<std::size_t>(tile, points_.size() - k));
        try
        {
            fill(hr_, h_);
            fill(sr_, s_);
        }
        catch (...)
        {
            count_ = 0;
            throw;
        }
    }
    const auto block = [&](std::vector<Scalar>& bank, int slot) -> ModuleBase::MatrixBlock<Scalar>
    {
        return {bank.data() + std::size_t(slot) * layout_.nloc, std::size_t(layout_.nrow),
                std::size_t(layout_.ncol), layout_.desc};
    };
    const int slot = k - first_;
    stage = {block(h_, slot), block(s_, slot)};
    arrival = {block(h_, slot + count_), block(s_, slot + count_)};
}
} // namespace module_rt
