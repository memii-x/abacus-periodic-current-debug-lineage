#include "resident_k.h"
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace module_rt
{
void ResidentK::enter(int step, int iteration, unsigned long long source, const FieldPair& fields)
{
    // A retry at the same iteration, a replay and a new left endpoint all
    // invalidate the cache. The host keeps geometry, images and k order fixed
    // between consecutive trials of the same electronic step.
    ready_ = ready_ && iteration > 1 && iteration == iteration_ + 1 && step == step_
             && source == source_ && fields == fields_;
    step_ = step;
    iteration_ = iteration;
    source_ = source;
    fields_ = fields;
    hit_ = false;
}

bool ResidentK::matches(const std::vector<int>& signature, double dt) const
{
    return ready_ && signature == signature_ && dt == dt_;
}

void ResidentK::begin(std::vector<int> signature, double dt, bool hit, int basis, int bands,
                      int nk, int width, int rank, int ranks)
{
    if (width <= 0 || ranks <= 0 || rank < 0 || rank >= ranks || nk < 1)
    {
        throw std::invalid_argument("Invalid owner partition");
    }
    if (hit && !matches(signature, dt))
    {
        throw std::logic_error("Invalid resident k hit");
    }
    ready_ = false;
    hit_ = hit;
    if (hit)
    {
        return;
    }
    signature_ = std::move(signature);
    dt_ = dt;
    square_ = basis * basis;
    columns_ = basis * bands;
    slots_.assign(nk, -1);
    int local = 0;
    // Mirror KOwnerBatch::flush, including its last partial batch. The tile
    // used for real-space folds does not determine ownership.
    for (int start = 0; start < nk;)
    {
        const int count = std::min(width, nk - start);
        const int per_rank = 1 + (count - 1) / ranks;
        const int owned = std::max(0, std::min(per_rank, count - rank * per_rank));
        for (int i = 0; i < owned; ++i)
        {
            slots_[start + rank * per_rank + i] = local++;
        }
        start += count;
    }
    data_.resize(std::size_t(local) * (3 * square_ + columns_));
}

const ResidentK::Scalar* ResidentK::fixed(int global_k, const Scalar* full, bool checking)
{
    const int slot = slots_.at(global_k);
    if (slot < 0)
    {
        throw std::logic_error("No local resident k slot");
    }
    Scalar* fixed = data_.data() + std::size_t(slot) * (3 * square_ + columns_);
    if (hit_ && !checking)
    {
        return fixed;
    }
    // Full input is stage H/S, arrival H/S, left H/S and occupied left C.
    // Only the arithmetic midpoint of stage and left S enters this CN.
    const Scalar* stage_s = full + square_;
    const Scalar* arrival_s = full + 3 * square_;
    const Scalar* left_s = full + 5 * square_;
    const Scalar* left_c = full + 6 * square_;
    if (hit_)
    {
        if (!std::equal(arrival_s, left_s, fixed + square_)
            || !std::equal(left_c, left_c + columns_, fixed + 3 * square_))
        {
            throw std::runtime_error("Resident arrival S, left H or occupied C changed");
        }
        for (int j = 0; j < square_; ++j)
        {
            if (fixed[j] != 0.5 * (left_s[j] + stage_s[j]))
            {
                throw std::runtime_error("Resident propagation midpoint S changed");
            }
        }
    }
    else
    {
        for (int j = 0; j < square_; ++j)
        {
            fixed[j] = 0.5 * (left_s[j] + stage_s[j]);
        }
        std::copy(arrival_s, left_s, fixed + square_);
        std::copy_n(left_c, columns_, fixed + 3 * square_);
    }
    return fixed;
}

} // namespace module_rt
