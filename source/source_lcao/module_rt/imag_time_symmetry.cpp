#include "imag_time_symmetry.h"
#include "imag_time_hybrid.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace
{
using Matrix = ModuleBase::ComplexMatrix;
using Complex = std::complex<double>;
Matrix adjoint(const Matrix& value) { return ModuleBase::transpose(value,true); }
Matrix conjugate(Matrix value)
{
    for (int i = 0; i < value.size; ++i) { value.c[i] = std::conj(value.c[i]); }
    return value;
}
Matrix acted(const Matrix& value, const bool anti) { return anti ? conjugate(value) : value; }
Matrix identity(const int size)
{
    Matrix value(size,size);
    value.set_as_identity_matrix();
    return value;
}
double norm(const Matrix& value)
{
    double square = 0.0;
    for (int i = 0; i < value.size; ++i)
    {
        if (!std::isfinite(value.c[i].real()) || !std::isfinite(value.c[i].imag()))
        { throw std::invalid_argument("nonfinite magnetic sewing matrix"); }
        square += std::norm(value.c[i]);
    }
    return std::sqrt(square);
}
Matrix inverse(Matrix value)
{
    const int size = value.nr;
    if (size == 0 || size != value.nc) { throw std::invalid_argument("nonsquare magnetic AO sewing"); }
    std::vector<int> pivot(size);
    std::vector<Complex> work(2*size);
    int info = 0;
    LapackConnector::zgetrf(size,size,value,size,pivot.data(),&info);
    if (info == 0) { LapackConnector::zgetri(size,value,size,pivot.data(),work.data(),2*size,&info); }
    if (info != 0) { throw std::domain_error("singular magnetic AO sewing"); }
    return value;
}
void check_map(const MagneticOccupiedMap& map, const Matrix& value)
{
    if (map.ao.nr == 0 || map.ao.nr != map.ao.nc || value.nr != map.ao.nr
        || map.occupied_rotation.nr != value.nc || map.occupied_rotation.nc != value.nc)
    { throw std::invalid_argument("inconsistent magnetic occupied sewing dimensions"); }
}
}

std::array<Matrix, 4> magnetic_pauli_image(
    const Matrix& orbital, const std::array<std::array<double, 3>, 3>& spin_rotation,
    const bool antiunitary, const std::array<Matrix, 4>& source)
{
    std::array<Matrix, 4> spatial;
    std::array<Matrix, 4> target;
    const double parity = antiunitary ? -1.0 : 1.0;
    for (int component = 0; component < 4; ++component)
    {
        if (source[component].nr != orbital.nc || source[component].nc != orbital.nc)
        { throw std::invalid_argument("invalid magnetic Pauli orbital layout"); }
        spatial[component] = orbital * source[component] * adjoint(orbital);
        target[component].create(orbital.nr, orbital.nr);
    }
    target[0] = spatial[0];
    for (int axis = 0; axis < 3; ++axis)
    {
        for (int source_axis = 0; source_axis < 3; ++source_axis)
        {
            target[axis+1] += parity * spin_rotation[axis][source_axis] * spatial[source_axis+1];
        }
    }
    return target;
}

KSpaceMatrices magnetic_string_gradient_image(const ImagTimeStringImage& image, const KSpaceMatrices& source)
{
    if (image.permutation.size() != source.size() || image.endpoints.size() != source.size())
    { throw std::invalid_argument("incomplete magnetic string gradient map"); }
    KSpaceMatrices target(source.size());
    std::vector<bool> visited(source.size(), false);
    for (std::size_t i = 0; i < source.size(); ++i)
    {
        const int destination = image.permutation[i];
        if (destination < 0 || destination >= static_cast<int>(source.size()) || visited[destination])
        { throw std::invalid_argument("invalid magnetic string endpoint permutation"); }
        visited[destination] = true;
        target[destination] = magnetic_covector_image(image.endpoints[i], source[i]);
    }
    return target;
}

MagneticOccupiedMap align_magnetic_occupied_map(
    const Matrix& ao, const bool anti, const Matrix& source, const Matrix& target,
    const Matrix& metric, const double tolerance)
{
    if (!(tolerance > 0.0) || !std::isfinite(tolerance) || source.nr == 0 || source.nc == 0
        || source.nr != target.nr || source.nc != target.nc || ao.nr != source.nr || ao.nc != source.nr
        || metric.nr != source.nr || metric.nc != source.nr)
    { throw std::invalid_argument("invalid magnetic subspace alignment"); }
    norm(ao);
    norm(source);
    norm(target);
    norm(metric);
    const Matrix transported = ao * acted(source,anti);
    const Matrix unit = identity(source.nc);
    const double scale = std::sqrt(static_cast<double>(source.nc));
    if (norm(adjoint(transported)*metric*transported-unit) > tolerance*scale
        || norm(adjoint(target)*metric*target-unit) > tolerance*scale)
    { throw std::domain_error("magnetic sewing does not preserve the occupied metric"); }
    MagneticOccupiedMap map;
    map.antiunitary = anti;
    map.ao = ao;
    map.inverse_ao_adjoint = adjoint(inverse(ao));
    map.occupied_rotation = unitary_overlap_factor(adjoint(transported)*metric*target);
    const Matrix difference = transported*map.occupied_rotation-target;
    const double square = std::real(ModuleBase::trace(adjoint(difference)*metric*difference));
    map.initial_subspace_error = std::sqrt(std::max(0.0,square))/scale;
    if (!std::isfinite(map.initial_subspace_error) || map.initial_subspace_error > tolerance)
    { throw std::domain_error("initial occupied subspace breaks the magnetic operation"); }
    return map;
}

Matrix magnetic_coefficient_image(const MagneticOccupiedMap& map, const Matrix& source)
{
    check_map(map,source);
    return map.ao * acted(source,map.antiunitary) * map.occupied_rotation;
}

Matrix magnetic_covector_image(const MagneticOccupiedMap& map, const Matrix& source)
{
    check_map(map,source);
    return map.inverse_ao_adjoint * acted(source,map.antiunitary) * map.occupied_rotation;
}

Matrix magnetic_real_adjoint(const MagneticOccupiedMap& map, const Matrix& target)
{
    check_map(map,target);
    const Matrix linear = adjoint(map.ao)*target*adjoint(map.occupied_rotation);
    return acted(linear,map.antiunitary);
}

ImagTimePointReduction::ImagTimePointReduction(
    std::vector<int> sources, std::vector<MagneticOccupiedMap> images,
    std::vector<std::vector<MagneticOccupiedMap>> stabilizers, const double tolerance)
    : sources_(std::move(sources)), images_(std::move(images)), stabilizers_(std::move(stabilizers))
{
    if (!(tolerance > 0.0) || !std::isfinite(tolerance) || sources_.empty()
        || images_.size() != sources_.size() || stabilizers_.size() != sources_.size())
    { throw std::invalid_argument("incomplete magnetic point reduction"); }
    multiplicities_.assign(sources_.size(),0);
    members_.resize(sources_.size());
    for (int k = 0; k < static_cast<int>(sources_.size()); ++k)
    {
        const int rep = sources_[k];
        if (images_[k].ao.nr == 0 || images_[k].ao.nr != images_[k].ao.nc
            || images_[k].occupied_rotation.nr == 0
            || images_[k].occupied_rotation.nr != images_[k].occupied_rotation.nc)
        { throw std::invalid_argument("empty or nonsquare magnetic point image"); }
        if (rep < 0 || rep >= static_cast<int>(sources_.size()) || sources_[rep] != rep)
        { throw std::invalid_argument("invalid magnetic representative index"); }
        ++multiplicities_[rep];
        members_[rep].push_back(k);
        if (rep == k)
        {
            representatives_.push_back(k);
            if (images_[k].antiunitary
                || norm(images_[k].ao-identity(images_[k].ao.nr)) > tolerance
                || norm(images_[k].occupied_rotation-identity(images_[k].occupied_rotation.nr)) > tolerance)
            { throw std::invalid_argument("representative image must be the identity; use its stabilizer table"); }
        }
        else if (!stabilizers_[k].empty())
        { throw std::invalid_argument("stabilizers belong only to representative points"); }
    }
}

void ImagTimePointReduction::require_layout(const KSpaceMatrices& matrices) const
{
    if (matrices.size() != sources_.size()) { throw std::invalid_argument("magnetic full-buffer layout mismatch"); }
}

Matrix ImagTimePointReduction::project_coefficients(const int rep, const Matrix& value) const
{
    if (sources_.at(rep) != rep) { throw std::invalid_argument("not a magnetic representative"); }
    Matrix result = value;
    for (const auto& map : stabilizers_[rep]) { result += magnetic_coefficient_image(map,value); }
    result *= 1.0/(1.0+stabilizers_[rep].size());
    return result;
}

KSpaceMatrices ImagTimePointReduction::restore(const KSpaceMatrices& representatives,
                                              const Restoration quantity, const ImagTimeExecution& execution) const
{
    require_layout(representatives);
    if (representatives.front().nr == 0 || representatives.front().nc == 0)
    { throw std::invalid_argument("empty magnetic representative block"); }
    const Matrix zero(representatives.front().nr, representatives.front().nc);
    KSpaceMatrices full(representatives.size(), zero);
    execution.for_each(sources_.size(), [&](const int k) {
        const int source = sources_[k];
        if (source == k) { full[k] = representatives[k]; return; }
        const auto& map = images_[k];
        switch (quantity)
        {
        case Restoration::coefficients:
            full[k] = magnetic_coefficient_image(map, representatives[source]);
            break;
        case Restoration::covectors:
            full[k] = magnetic_covector_image(map, representatives[source]);
            break;
        case Restoration::multipliers:
            full[k] = adjoint(map.occupied_rotation) * acted(representatives[source], map.antiunitary) * map.occupied_rotation;
            break;
        case Restoration::inverse_metrics:
            full[k] = map.ao * acted(representatives[source], map.antiunitary) * adjoint(map.ao);
            break;
        }
    });
    execution.sum(full);
    return full;
}

KSpaceMatrices ImagTimePointReduction::restore_coefficients(const KSpaceMatrices& representatives) const
{
    const ImagTimeExecution execution;
    return restore(representatives, Restoration::coefficients, execution);
}

KSpaceMatrices ImagTimePointReduction::restore_coefficients(
    const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const
{
    return restore(representatives, Restoration::coefficients, execution);
}

KSpaceMatrices ImagTimePointReduction::restore_covectors(const KSpaceMatrices& representatives) const
{
    const ImagTimeExecution execution;
    return restore(representatives, Restoration::covectors, execution);
}

KSpaceMatrices ImagTimePointReduction::restore_covectors(
    const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const
{
    return restore(representatives, Restoration::covectors, execution);
}

KSpaceMatrices ImagTimePointReduction::restore_multipliers(const KSpaceMatrices& representatives) const
{
    const ImagTimeExecution execution;
    return restore(representatives, Restoration::multipliers, execution);
}

KSpaceMatrices ImagTimePointReduction::restore_multipliers(
    const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const
{
    return restore(representatives, Restoration::multipliers, execution);
}

KSpaceMatrices ImagTimePointReduction::restore_inverse_metrics(const KSpaceMatrices& representatives) const
{
    const ImagTimeExecution execution;
    return restore(representatives, Restoration::inverse_metrics, execution);
}

KSpaceMatrices ImagTimePointReduction::restore_inverse_metrics(
    const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const
{
    return restore(representatives, Restoration::inverse_metrics, execution);
}

KSpaceMatrices ImagTimePointReduction::mean_representative_covectors(const KSpaceMatrices& full) const
{
    const ImagTimeExecution execution;
    return mean_representative_covectors(full, execution);
}

KSpaceMatrices ImagTimePointReduction::mean_representative_covectors(
    const KSpaceMatrices& full, const ImagTimeExecution& execution) const
{
    require_layout(full);
    const Matrix zero(full.front().nr, full.front().nc);
    KSpaceMatrices mean(full.size(), zero);
    execution.for_each(representatives_.size(), [&](const int index) {
        const int rep = representatives_[index];
        for (const int k : members_[rep])
        {
            if (k == rep) { mean[rep] += full[k]; }
            else { mean[rep] += magnetic_real_adjoint(images_[k], full[k]); }
        }
        mean[rep] *= 1.0 / multiplicities_[rep];
        Matrix projected = mean[rep];
        for (const auto& map : stabilizers_[rep]) { projected += magnetic_real_adjoint(map, mean[rep]); }
        mean[rep] = (1.0 / (1.0 + stabilizers_[rep].size())) * projected;
    });
    execution.sum(mean);
    return mean;
}
}
