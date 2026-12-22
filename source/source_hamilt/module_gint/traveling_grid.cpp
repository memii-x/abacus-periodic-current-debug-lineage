#include "traveling_grid.h"
#include "traveling_phase.h"
#include "gint_common.h"
#include "gint_info.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

namespace ModuleGint
{
namespace
{
using Complex = std::complex<double>;
using Vector = ModuleBase::Vector3<double>;
using Image = ModuleBase::Vector3<int>;
using Bank = hamilt::HContainer<Complex>;
using Values = std::vector<Complex>;

struct AtomPanel
{
    int atom = 0;
    int width = 0;
    Image image;
    std::vector<Vector> relative;
    Values base;
    Values delta;
};

struct Panel
{
    std::vector<int> indices;
    std::vector<AtomPanel> atoms;
};

struct Derivatives
{
    std::array<Values, 3> gradient;
    std::array<Values, 3> delta_gradient;
    Values time;
    Values delta_time;
};

// Row-major (bra,ket) output is the column-major product ket * bra^dagger.
void product(int bra, int ket, int points, const Values& left,
             const Values& right, Complex scale, Values& result)
{
    const Complex one(1.0, 0.0);
    BlasConnector::gemm_cm('N', 'C', ket, bra, points, scale, right.data(), ket,
                           left.data(), bra, one, result.data(), ket);
}

void difference(int bra, int ket, int points, const Values& left,
                const Values& delta_left, const Values& right,
                const Values& delta_right, Complex scale, Values& result)
{
    product(bra, ket, points, delta_left, right, scale, result);
    product(bra, ket, points, left, delta_right, scale, result);
    product(bra, ket, points, delta_left, delta_right, scale, result);
}

void accumulate(Bank& bank, const AtomPanel& left, const AtomPanel& right,
                const Values& values)
{
    const Image image = right.image - left.image;
    auto* block = bank.find_matrix(left.atom, right.atom, image);
    if (!block)
    {
        double peak = 0.0;
        for (const auto value : values) { peak = std::max(peak, std::abs(value)); }
        if (peak > 1.0e-20) { throw std::runtime_error("Traveling grid pair exceeds integral support"); }
        return;
    }
    auto* target = block->get_pointer();
    for (std::size_t i = 0; i < values.size(); ++i)
    {
#pragma omp atomic update
        reinterpret_cast<double*>(target)[2 * i] += values[i].real();
#pragma omp atomic update
        reinterpret_cast<double*>(target)[2 * i + 1] += values[i].imag();
    }
}

void weight(const AtomPanel& atom, const std::vector<double>& weights,
            Values& base, Values& delta)
{
    base.resize(atom.base.size());
    delta.resize(atom.delta.size());
    for (std::size_t g = 0; g < weights.size(); ++g)
    {
        for (int i = 0; i < atom.width; ++i)
        {
            const std::size_t index = g * atom.width + i;
            base[index] = weights[g] * atom.base[index];
            delta[index] = weights[g] * atom.delta[index];
        }
    }
}
}

struct TravelingGrid::Data
{
    const GintInfo& grid;
    std::vector<Panel> panels;
    std::array<std::unique_ptr<Bank>, Channels> integrals;
    bool connection_only;
    Data(const GintInfo& info, bool only) : grid(info), connection_only(only) {}
};

TravelingGrid::TravelingGrid(const GintInfo& grid, const std::vector<TravelingRate>& rates,
                             bool connection_only)
{
    ModuleBase::timer::start("TravelingGrid", "TravelingGrid");
    data_.reset(new Data(grid, connection_only));
    if (grid.get_nspin() != 1 || rates.size() != static_cast<std::size_t>(grid.get_nat())
        || grid.use_gpu())
    {
        throw std::invalid_argument("Traveling grid requires matching scalar CPU atom rates");
    }
    for (int channel = 0; channel < Channels; ++channel)
    {
        if (connection_only && channel != Connection) { continue; }
        data_->integrals[channel].reset(new Bank(grid.get_hr<Complex>()));
    }
    bool zero_phase = true;
    for (const auto& rate : rates)
    {
        zero_phase &= rate.velocity.norm2() == 0.0 && rate.acceleration.norm2() == 0.0;
    }
    if (zero_phase)
    {
        ModuleBase::timer::end("TravelingGrid", "TravelingGrid");
        return;
    }
    data_->panels.resize(grid.get_bgrids_num());
    const UnitCell& cell = *grid.get_ucell();
    const double volume = grid.get_mgrid_volume();
    int failed = 0;
#pragma omp parallel for schedule(dynamic)
    for (int b = 0; b < grid.get_bgrids_num(); ++b)
    {
        try
        {
            const auto& big = *grid.get_biggrids()[b];
            auto& panel = data_->panels[b];
            big.set_mgrids_local_idx(panel.indices);
            const int points = static_cast<int>(panel.indices.size());
            std::vector<Derivatives> derivatives;
            for (const auto* atom : big.get_atoms())
            {
                AtomPanel sample;
                sample.atom = atom->get_iat();
                // Gint stores the negative of the physical atomic image.
                sample.image = -atom->get_R();
                sample.width = atom->get_nw();
                const auto& rate = rates[sample.atom];
                big.set_atom_relative_coords(atom, sample.relative);
                for (auto& r : sample.relative) { r -= rate.offset; }
                const int length = sample.width * points;
                std::vector<double> phi(length);
                std::array<std::vector<double>, 3> grad;
                Derivatives deriv;
                sample.base.resize(length);
                sample.delta.resize(length);
                deriv.time.resize(length);
                deriv.delta_time.resize(length);
                for (int d = 0; d < 3; ++d)
                {
                    grad[d].resize(length);
                    deriv.gradient[d].resize(length);
                    deriv.delta_gradient[d].resize(length);
                }
                atom->set_phi_dphi(sample.relative, sample.width, phi.data(),
                                   grad[0].data(), grad[1].data(), grad[2].data());
                for (int g = 0; g < points; ++g)
                {
                    const auto phase = traveling_phase(sample.relative[g], rate);
                    for (int i = 0; i < sample.width; ++i)
                    {
                        const int index = g * sample.width + i;
                        const double value = phi[index];
                        sample.base[index] = value;
                        sample.delta[index] = phase.increment * value;
                        double moving = 0.0;
                        for (int d = 0; d < 3; ++d)
                        {
                            deriv.gradient[d][index] = grad[d][index];
                            deriv.delta_gradient[d][index] = phase.increment * grad[d][index]
                                + phase.gradient[d] * value;
                            moving -= rate.center_velocity[d] * grad[d][index];
                        }
                        deriv.time[index] = moving;
                        deriv.delta_time[index] = phase.increment * moving + phase.time_derivative * value;
                    }
                }
                panel.atoms.push_back(std::move(sample));
                derivatives.push_back(std::move(deriv));
            }
            for (std::size_t i = 0; i < panel.atoms.size(); ++i)
            {
                const auto& left = panel.atoms[i];
                for (std::size_t j = 0; j < panel.atoms.size(); ++j)
                {
                    const auto& right = panel.atoms[j];
                    const int area = left.width * right.width;
                    Values result(area);
                    difference(left.width, right.width, points, left.base, left.delta,
                               derivatives[j].time, derivatives[j].delta_time, volume, result);
                    accumulate(*data_->integrals[Connection], left, right, result);
                    if (connection_only) { continue; }
                    result.assign(area, Complex{});
                    difference(left.width, right.width, points, left.base, left.delta,
                               right.base, right.delta, volume, result);
                    accumulate(*data_->integrals[Overlap], left, right, result);
                    result.assign(area, Complex{});
                    for (int d = 0; d < 3; ++d)
                    {
                        difference(left.width, right.width, points, derivatives[i].gradient[d],
                                   derivatives[i].delta_gradient[d], derivatives[j].gradient[d],
                                   derivatives[j].delta_gradient[d], volume, result);
                    }
                    accumulate(*data_->integrals[Kinetic], left, right, result);
                    const Vector origin = cell.get_tau(left.atom) * cell.lat0 + rates[left.atom].offset;
                    for (int d = 0; d < 3; ++d)
                    {
                        result.assign(area, Complex{});
                        const Complex momentum_scale(0.0, -volume);
                        difference(left.width, right.width, points, left.base, left.delta,
                                   derivatives[j].gradient[d], derivatives[j].delta_gradient[d],
                                   momentum_scale, result);
                        accumulate(*data_->integrals[MomentumX + d], left, right, result);
                        std::vector<double> coordinates(points);
                        for (int g = 0; g < points; ++g) { coordinates[g] = left.relative[g][d] + origin[d]; }
                        Values weighted_base;
                        Values weighted_delta;
                        weight(right, coordinates, weighted_base, weighted_delta);
                        result.assign(area, Complex{});
                        difference(left.width, right.width, points, left.base, left.delta,
                                   weighted_base, weighted_delta, volume, result);
                        accumulate(*data_->integrals[PositionX + d], left, right, result);
                    }
                }
            }
            if (connection_only) { panel.atoms.clear(); }
        }
        catch (const std::exception&)
        {
#pragma omp atomic write
            failed = 1;
        }
    }
    Parallel_Reduce::reduce_all(failed);
    if (failed) { throw std::runtime_error("Failed to integrate traveling orbital geometry"); }
    ModuleBase::timer::end("TravelingGrid", "TravelingGrid");
}

TravelingGrid::~TravelingGrid() = default;

void TravelingGrid::geometry(Channel channel, Bank& destination) const
{
    if (!data_->integrals.at(channel)) { throw std::invalid_argument("Unavailable traveling grid channel"); }
    hr_gint_to_hR(*data_->integrals[channel], destination);
}

void TravelingGrid::potential(const double* local_potential, Bank& destination) const
{
    ModuleBase::timer::start("TravelingGrid", "potential");
    if (data_->connection_only) { throw std::logic_error("Connection-only grid has no potential panels"); }
    auto result = data_->grid.get_hr<Complex>();
    const double volume = data_->grid.get_mgrid_volume();
    int failed = 0;
#pragma omp parallel for schedule(dynamic)
    for (int b = 0; b < static_cast<int>(data_->panels.size()); ++b)
    {
        try
        {
            const auto& panel = data_->panels[b];
            const int points = static_cast<int>(panel.indices.size());
            std::vector<double> weights(points);
            for (int g = 0; g < points; ++g) { weights[g] = local_potential[panel.indices[g]]; }
            for (const auto& right : panel.atoms)
            {
                Values base;
                Values delta;
                weight(right, weights, base, delta);
                for (const auto& left : panel.atoms)
                {
                    Values values(left.width * right.width);
                    difference(left.width, right.width, points, left.base, left.delta, base, delta, volume, values);
                    accumulate(result, left, right, values);
                }
            }
        }
        catch (const std::exception&)
        {
#pragma omp atomic write
            failed = 1;
        }
    }
    Parallel_Reduce::reduce_all(failed);
    if (failed) { throw std::runtime_error("Failed to integrate traveling local potential"); }
    hr_gint_to_hR(result, destination);
    ModuleBase::timer::end("TravelingGrid", "potential");
}

void TravelingGrid::density(const Bank& complex_density, double* local_density) const
{
    ModuleBase::timer::start("TravelingGrid", "density");
    if (data_->connection_only) { throw std::logic_error("Connection-only grid has no density panels"); }
    std::vector<Bank> grid_density;
    grid_density.push_back(data_->grid.get_hr<Complex>());
    std::vector<Bank*> source(1, const_cast<Bank*>(&complex_density));
    dm_2d_to_gint(data_->grid, source, grid_density);
    double integrated_increment = 0.0;
#pragma omp parallel for schedule(dynamic) reduction(+:integrated_increment)
    for (int b = 0; b < static_cast<int>(data_->panels.size()); ++b)
    {
        const auto& panel = data_->panels[b];
        const int points = static_cast<int>(panel.indices.size());
        for (const auto& left : panel.atoms)
        {
            for (const auto& right : panel.atoms)
            {
                const Image image = right.image - left.image;
                const auto* block = grid_density[0].find_matrix(left.atom, right.atom, image);
                if (!block) { continue; }
                const auto* dm = block->get_pointer();
                for (int g = 0; g < points; ++g)
                {
                    double value = 0.0;
                    for (int i = 0; i < left.width; ++i)
                    {
                        const int li = g * left.width + i;
                        for (int j = 0; j < right.width; ++j)
                        {
                            const int rj = g * right.width + j;
                            const Complex increment = std::conj(left.delta[li]) * right.base[rj]
                                + std::conj(left.base[li]) * right.delta[rj]
                                + std::conj(left.delta[li]) * right.delta[rj];
                            value += (dm[i * right.width + j] * increment).real();
                        }
                    }
                    local_density[panel.indices[g]] += value;
                    integrated_increment += value;
                }
            }
        }
    }
    if (std::getenv("ABACUS_RT_TRAVELING_AUDIT"))
    {
        integrated_increment *= data_->grid.get_mgrid_volume();
        const auto& overlap = *data_->integrals[Overlap];
        double contracted_increment = 0.0;
        for (int i = 0; i < overlap.size_atom_pairs(); ++i)
        {
            const auto& pair = overlap.get_atom_pair(i);
            for (int r = 0; r < pair.get_R_size(); ++r)
            {
                const auto* dm = grid_density[0].find_matrix(pair.get_atom_i(), pair.get_atom_j(), pair.get_R_index(r));
                if (!dm) { continue; }
                const auto* s = pair.get_pointer(r);
                for (int j = 0; j < pair.get_size(); ++j)
                {
                    contracted_increment += (dm->get_pointer()[j] * s[j]).real();
                }
            }
        }
        Parallel_Reduce::reduce_all(integrated_increment);
        Parallel_Reduce::reduce_all(contracted_increment);
        std::cout << "RT_TRAVELING_CHARGE grid=" << integrated_increment
                  << " metric=" << contracted_increment
                  << " error=" << std::abs(integrated_increment - contracted_increment) << std::endl;
    }
    ModuleBase::timer::end("TravelingGrid", "density");
}
}
