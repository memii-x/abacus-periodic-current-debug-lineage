#include "unitary_full_state.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_base/parallel_reduce.h"
#include <cmath>
#include <stdexcept>

namespace ModuleRT
{
void UnitaryFullState::require_accepted() const
{
    if (identity_.layer != UnitaryStateLayer::Accepted)
    {
        throw std::logic_error("RT observable requires an accepted full-state snapshot");
    }
}

UnitaryFullState restore_static_unitary_state(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& representative_weights,
    const std::vector<std::vector<std::complex<double>>>& representative_coefficients,
    const std::vector<std::vector<std::complex<double>>>& representative_dmk,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout)
{
    const int nk = representatives.kstars.size();
    const int nbands = coefficient_layout.get_global_col_size();
    const int channels = representative_weights.nr == 2 * nk ? 2 : 1;
    int invalid = nk <= 0 || nbands <= 0 || representative_weights.nr != channels * nk
        || representative_weights.nc != nbands || representative_weights.c == nullptr
        || representative_dmk.size() != static_cast<std::size_t>(representative_weights.nr)
        || (identity.layer == UnitaryStateLayer::Accepted
            && representative_coefficients.size() != static_cast<std::size_t>(representative_weights.nr))
        || identity.electronic_step < 0 || identity.scf_iteration < 0
        || !std::isfinite(identity.time) || identity.time < 0.0
        || !std::isfinite(identity.a_ha.x) || !std::isfinite(identity.a_ha.y) || !std::isfinite(identity.a_ha.z)
        || identity.sewing_generation != sewing.get_sewing_generation()
        || (identity.layer != UnitaryStateLayer::Trial && identity.layer != UnitaryStateLayer::Accepted);
    if (!invalid)
    {
        for (int row = 0; row < representative_weights.nr; ++row)
        {
            for (int band = 0; band < nbands; ++band)
            {
                const double value = representative_weights(row,band);
                invalid |= !std::isfinite(value) || value < 0.0;
            }
        }
    }
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, ao_layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("RT full-state snapshot has invalid source/weight metadata"); }
#ifdef __MPI
    const int metadata[6] = {identity.electronic_step, identity.scf_iteration,
        static_cast<int>(identity.layer), nk, nbands, channels};
    int minimum[6];
    int maximum[6];
    Parallel_Reduce::reduce_comm(metadata, minimum, 6, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(metadata, maximum, 6, MPI_MAX, ao_layout.comm());
    for (int i = 0; i < 6; ++i) { invalid |= minimum[i] != maximum[i]; }
    const double endpoint[4] = {identity.time, identity.a_ha.x, identity.a_ha.y, identity.a_ha.z};
    double endpoint_min[4];
    double endpoint_max[4];
    Parallel_Reduce::reduce_comm(endpoint, endpoint_min, 4, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(endpoint, endpoint_max, 4, MPI_MAX, ao_layout.comm());
    for (int i = 0; i < 4; ++i) { invalid |= endpoint_min[i] != endpoint_max[i]; }
    unsigned long long version_min = 0;
    unsigned long long version_max = 0;
    Parallel_Reduce::reduce_comm(&identity.source_version, &version_min, 1, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(&identity.source_version, &version_max, 1, MPI_MAX, ao_layout.comm());
    invalid |= version_min != version_max;
    if (invalid) { throw std::invalid_argument("RT full-state snapshot has rank-inconsistent source identity"); }
    const int count = representative_weights.nr * nbands;
    std::vector<double> weights_min(count);
    std::vector<double> weights_max(count);
    Parallel_Reduce::reduce_comm(representative_weights.c, weights_min.data(), count, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(representative_weights.c, weights_max.data(), count, MPI_MAX, ao_layout.comm());
    if (weights_min != weights_max) { throw std::invalid_argument("RT frozen weights differ across ranks"); }
#endif
    UnitaryFullState result;
    result.identity_ = identity;
    // DM restoration validates mapping and divides its existing weights once.
    result.dmk_ = sewing.restore_unitary_dm_full_order(representatives, mapping, representative_dmk, ao_layout);
    if (identity.layer == UnitaryStateLayer::Accepted)
    {
        result.coefficients_ = sewing.restore_unitary_wfc_full_order(
            representatives, mapping, representative_coefficients, ao_layout, coefficient_layout);
    }
    const int full_nk = mapping.full_points.size();
    const int rows = channels * full_nk;
    result.weights_.create(rows, nbands);
    for (int spin = 0; spin < channels; ++spin)
    {
        for (int member = 0; member < full_nk; ++member)
        {
            const int representative = mapping.representative_indices[member];
            const int source = spin * nk + representative;
            const int target = spin * full_nk + member;
            for (int band = 0; band < nbands; ++band)
            {
                result.weights_(target,band) = representative_weights(source,band) / mapping.star_sizes[representative];
            }
        }
    }
    result.full_points_ = mapping.full_points;
    return result;
}
}
