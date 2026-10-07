#include "fixed_occupied_set.h"

#include <cmath>
#include <stdexcept>

namespace module_rt
{
void FixedOccupiedSet::reset()
{
    k_count_ = 0;
    band_count_ = 0;
    weights_.clear();
    bands_.clear();
    positive_weights_.clear();
}

bool FixedOccupiedSet::ready() const
{
    return !weights_.empty();
}

void FixedOccupiedSet::capture(const int k_count, const int band_count, const double* weights)
{
    if (ready())
    {
        throw std::logic_error("RT occupied set is already frozen");
    }
    if (k_count <= 0 || band_count <= 0 || !weights)
    {
        throw std::invalid_argument("Invalid RT occupation dimensions");
    }
    const std::size_t size = static_cast<std::size_t>(k_count) * band_count;
    std::vector<double> accepted_weights(weights, weights + size);
    std::vector<std::vector<int>> accepted_bands(k_count);
    std::vector<std::vector<double>> accepted_positive_weights(k_count);
    for (int ik = 0; ik < k_count; ++ik)
    {
        for (int band = 0; band < band_count; ++band)
        {
            const double weight = accepted_weights[ik * band_count + band];
            if (!std::isfinite(weight) || weight < 0.0)
            {
                throw std::invalid_argument("Nonfinite or negative RT occupation weight");
            }
            if (weight > 0.0)
            {
                accepted_bands[ik].push_back(band);
                accepted_positive_weights[ik].push_back(weight);
            }
        }
    }
    weights_.swap(accepted_weights);
    bands_.swap(accepted_bands);
    positive_weights_.swap(accepted_positive_weights);
    k_count_ = k_count;
    band_count_ = band_count;
}

void FixedOccupiedSet::validate(const int k_count, const int band_count, const double* weights) const
{
    if (!ready() || k_count != k_count_ || band_count != band_count_ || !weights)
    {
        throw std::logic_error("Missing or changed frozen RT occupation layout");
    }
    for (std::size_t i = 0; i < weights_.size(); ++i)
    {
        if (weights[i] != weights_[i])
        {
            throw std::logic_error("RT occupation weights changed after freezing");
        }
    }
}

const std::vector<std::vector<int>>& FixedOccupiedSet::bands() const
{
    return bands_;
}

const std::vector<std::vector<double>>& FixedOccupiedSet::positive_weights() const
{
    return positive_weights_;
}
}
