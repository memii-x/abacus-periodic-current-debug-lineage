#include "accepted_curvature_error.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
namespace
{
double value_norm(const double value) { return std::abs(value); }
double value_norm(const std::complex<double>& value) { return std::abs(value); }

template <typename T>
void require_same_topology(const hamilt::HContainer<T>& reference,
                           const hamilt::HContainer<T>& candidate)
{
    if (reference.get_paraV() != candidate.get_paraV()
        || reference.size_atom_pairs() != candidate.size_atom_pairs()
        || reference.is_gamma_only() != candidate.is_gamma_only())
    {
        throw std::invalid_argument("H-closure residual layout/topology mismatch");
    }
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& old_pair = reference.get_atom_pair(ip);
        const hamilt::AtomPair<T>* fresh_pair = nullptr;
        for (int jp = 0; jp < candidate.size_atom_pairs(); ++jp)
        {
            const auto& pair = candidate.get_atom_pair(jp);
            if (pair.get_atom_i() == old_pair.get_atom_i()
                && pair.get_atom_j() == old_pair.get_atom_j())
            {
                fresh_pair = &pair;
                break;
            }
        }
        if (fresh_pair == nullptr
            || fresh_pair->get_R_size() != old_pair.get_R_size()
            || fresh_pair->get_begin_row() != old_pair.get_begin_row()
            || fresh_pair->get_begin_col() != old_pair.get_begin_col()
            || fresh_pair->get_row_size() != old_pair.get_row_size()
            || fresh_pair->get_col_size() != old_pair.get_col_size())
        {
            throw std::invalid_argument("H-closure residual atom-pair topology mismatch");
        }
        for (int ir = 0; ir < old_pair.get_R_size(); ++ir)
        {
            if (fresh_pair->find_R(old_pair.get_R_index(ir)) < 0)
            {
                throw std::invalid_argument("H-closure residual translation mismatch");
            }
        }
    }
}

template <typename T>
HContainerL2Terms local_terms(const hamilt::HContainer<T>& reference,
                              const hamilt::HContainer<T>& candidate)
{
    require_same_topology(reference,candidate);
    long double difference = 0.0L;
    long double scale = 0.0L;
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& old_pair = reference.get_atom_pair(ip);
        const auto* fresh_pair = candidate.find_pair(old_pair.get_atom_i(),old_pair.get_atom_j());
        for (int ir = 0; ir < old_pair.get_R_size(); ++ir)
        {
            const auto* old_values = old_pair.get_HR_values(ir).get_pointer();
            const int matching = fresh_pair->find_R(old_pair.get_R_index(ir));
            const auto* fresh_values = fresh_pair->get_HR_values(matching).get_pointer();
            const int count = old_pair.get_row_size()*old_pair.get_col_size();
            if (count > 0 && (old_values == nullptr || fresh_values == nullptr))
            {
                throw std::invalid_argument("H-closure residual contains an unallocated block");
            }
            for (int j = 0; j < count; ++j)
            {
                const double old_norm = value_norm(old_values[j]);
                const double fresh_norm = value_norm(fresh_values[j]);
                if (!std::isfinite(old_norm) || !std::isfinite(fresh_norm))
                {
                    throw std::invalid_argument("H-closure residual contains a nonfinite value");
                }
                const long double delta = value_norm(fresh_values[j]-old_values[j]);
                difference += delta*delta;
                scale += static_cast<long double>(old_norm)*old_norm;
            }
        }
    }
    if (!std::isfinite(static_cast<double>(difference))
        || !std::isfinite(static_cast<double>(scale)))
    {
        throw std::runtime_error("H-closure residual overflow");
    }
    HContainerL2Terms result;
    result.squared_difference = static_cast<double>(difference);
    result.squared_reference = static_cast<double>(scale);
    return result;
}

double normalized(const HContainerL2Terms& terms)
{
    const long double denominator = std::max(1.0L, std::sqrt(static_cast<long double>(terms.squared_reference)));
    const long double result = std::sqrt(static_cast<long double>(terms.squared_difference)) / denominator;
    if (!std::isfinite(static_cast<double>(result)))
    {
        throw std::runtime_error("H-closure residual overflow");
    }
    return static_cast<double>(result);
}
}

HContainerL2Terms local_hcontainer_l2_terms(const hamilt::HContainer<double>& reference,
                                             const hamilt::HContainer<double>& candidate)
{
    return local_terms(reference,candidate);
}

HContainerL2Terms local_hcontainer_l2_terms(
    const hamilt::HContainer<std::complex<double>>& reference,
    const hamilt::HContainer<std::complex<double>>& candidate)
{
    return local_terms(reference,candidate);
}

template <typename T>
HContainerL2Terms local_vector_terms(
    const std::vector<const hamilt::HContainer<T>*>& reference,
    const std::vector<const hamilt::HContainer<T>*>& candidate)
{
    if (reference.size() != candidate.size())
    {
        throw std::invalid_argument("H-closure residual spin-count mismatch");
    }
    HContainerL2Terms result;
    for (std::size_t spin = 0; spin < reference.size(); ++spin)
    {
        if (reference[spin] == nullptr || candidate[spin] == nullptr)
        {
            throw std::invalid_argument("H-closure residual contains a missing spin");
        }
        const auto terms = local_terms(*reference[spin],*candidate[spin]);
        result.squared_difference += terms.squared_difference;
        result.squared_reference += terms.squared_reference;
        if (!std::isfinite(result.squared_difference)
            || !std::isfinite(result.squared_reference))
        {
            throw std::runtime_error("H-closure residual spin sum overflow");
        }
    }
    return result;
}

HContainerL2Terms local_hcontainer_l2_terms(
    const std::vector<const hamilt::HContainer<double>*>& reference,
    const std::vector<const hamilt::HContainer<double>*>& candidate)
{
    return local_vector_terms(reference,candidate);
}

HContainerL2Terms local_hcontainer_l2_terms(
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& reference,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& candidate)
{
    return local_vector_terms(reference,candidate);
}

double local_hcontainer_l2_residual(const hamilt::HContainer<double>& reference,
                                    const hamilt::HContainer<double>& candidate)
{
    return normalized(local_hcontainer_l2_terms(reference,candidate));
}

double local_hcontainer_l2_residual(
    const hamilt::HContainer<std::complex<double>>& reference,
    const hamilt::HContainer<std::complex<double>>& candidate)
{
    return normalized(local_hcontainer_l2_terms(reference,candidate));
}
}
