#include "propagation_endpoint.h"
#include "sewing_timing.h"
#include "td_folding.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/hamilt_base.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
EndpointMatrices prepare_propagation_endpoint(hamilt::HamiltBase& hamiltonian,
    const int k_index, EndpointMatrixProvider* provider, ModuleRT::SewingTiming* timing)
{
    {
        const auto phase = ModuleRT::SewingTiming::PropagationPhase::HamiltonianFold;
        ModuleRT::SewingTiming::PropagationScope fold_scope(timing, phase);
        hamiltonian.updateHk(k_index);
    }
    if (provider != nullptr)
    {
        return provider->prepare(k_index);
    }
    return EndpointMatrices{};
}

StoredEndpointMatrices::StoredEndpointMatrices(hamilt::HamiltBase& hamiltonian,
    EndpointMatrixProvider& source, const int k_count, ModuleRT::SewingTiming* timing)
{
    if (k_count < 0)
    {
        throw std::invalid_argument("Invalid precomputed endpoint count");
    }
    h_.resize(k_count);
    s_.resize(k_count);
    endpoints_.resize(k_count);
    for (int k = 0; k < k_count; ++k)
    {
        const auto endpoint = prepare_propagation_endpoint(hamiltonian, k, &source, timing);
        const std::size_t h_size = endpoint.h.row * endpoint.h.col;
        const std::size_t s_size = endpoint.s.row * endpoint.s.col;
        if (h_size != 0)
        {
            h_[k].assign(endpoint.h.p, endpoint.h.p + h_size);
        }
        if (s_size != 0)
        {
            s_[k].assign(endpoint.s.p, endpoint.s.p + s_size);
        }
        endpoints_[k] = endpoint;
        endpoints_[k].h.p = h_[k].data();
        endpoints_[k].s.p = s_[k].data();
    }
}

EndpointMatrices StoredEndpointMatrices::prepare(const int k_index)
{
    if (k_index < 0 || static_cast<std::size_t>(k_index) >= endpoints_.size())
    {
        throw std::out_of_range("Missing precomputed propagation endpoint");
    }
    return endpoints_[k_index];
}

template <typename TR>
RealSpaceEndpointMatrices<TR>::RealSpaceEndpointMatrices(const hamilt::HContainer<TR>& hr,
    const hamilt::HContainer<TR>& sr, const UnitCell& cell,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& k_points,
    const ModuleBase::Vector3<double>& state_a, const bool column_major,
    ModuleRT::SewingTiming* timing)
    : hr_(hr), sr_(sr), cell_(cell), layout_(layout), k_points_(k_points),
      state_a_(state_a), column_major_(column_major), timing_(timing)
{
    if (!std::isfinite(state_a.x) || !std::isfinite(state_a.y) || !std::isfinite(state_a.z)
        || layout.nloc < 0)
    {
        throw std::invalid_argument("Invalid propagation endpoint state/layout");
    }
    h_.resize(layout.nloc);
    s_.resize(layout.nloc);
}

template <typename TR>
void RealSpaceEndpointMatrices<TR>::append_phases(const hamilt::HContainer<TR>& matrix)
{
    for (int pair_index = 0; pair_index < matrix.size_atom_pairs(); ++pair_index)
    {
        const auto& pair = matrix.get_atom_pair(pair_index);
        for (int image = 0; image < pair.get_R_size(); ++image)
        {
            const auto r = pair.get_R_index(image);
            if (phase_.find(r) != phase_.end())
            {
                continue;
            }
            // Preserve the original arithmetic order (also for skew cells).
            const auto cart = double(r.x) * cell_.a1 + double(r.y) * cell_.a2 + double(r.z) * cell_.a3;
            const double argument = state_a_ * cart * cell_.lat0;
            if (!std::isfinite(argument))
            {
                throw std::invalid_argument("Nonfinite coefficient-state phase");
            }
            phase_.emplace(r, std::polar(1.0, argument));
        }
    }
}

template <typename TR>
EndpointMatrices RealSpaceEndpointMatrices<TR>::prepare(const int k_index)
{
    if (k_index < 0 || static_cast<std::size_t>(k_index) >= k_points_.size())
    {
        throw std::out_of_range("Missing propagation endpoint k point");
    }
    {
        const auto phase = ModuleRT::SewingTiming::PropagationPhase::EndpointPhaseTable;
        ModuleRT::SewingTiming::PropagationScope phase_scope(timing_, phase);
        append_phases(hr_);
        append_phases(sr_);
    }
    const auto phase = ModuleRT::SewingTiming::PropagationPhase::EndpointFold;
    ModuleRT::SewingTiming::PropagationScope fold_scope(timing_, phase);
    std::fill(h_.begin(), h_.end(), std::complex<double>(0.0, 0.0));
    std::fill(s_.begin(), s_.end(), std::complex<double>(0.0, 0.0));
    const int leading = column_major_ ? layout_.nrow : layout_.ncol;
    const int order = column_major_ ? 1 : 0;
    folding_HR_td(hr_, h_.data(), k_points_[k_index], state_a_, phase_, leading, order);
    folding_HR_td(sr_, s_.data(), k_points_[k_index], state_a_, phase_, leading, order);
    EndpointMatrices result;
    result.h = {h_.data(), static_cast<std::size_t>(layout_.nrow),
                static_cast<std::size_t>(layout_.ncol), layout_.desc};
    result.s = {s_.data(), static_cast<std::size_t>(layout_.nrow),
                static_cast<std::size_t>(layout_.ncol), layout_.desc};
    return result;
}

template class RealSpaceEndpointMatrices<double>;
template class RealSpaceEndpointMatrices<std::complex<double>>;
}
