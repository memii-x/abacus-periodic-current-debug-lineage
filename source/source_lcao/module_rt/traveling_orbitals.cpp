#include "traveling_orbitals.h"
#include "traveling_frames.h"
#include "source_cell/unitcell.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_gint/traveling_grid.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_estate/module_dm/density_matrix.h"
#include <stdexcept>

namespace module_rt
{
namespace
{
using Bank = TravelingOrbitals::Bank;
using Complex = TravelingOrbitals::Complex;
std::unique_ptr<Bank> empty_bank(const Parallel_Orbitals& layout, const std::vector<int>& shape)
{
    std::unique_ptr<Bank> result(new Bank(&layout, nullptr, &shape));
    result->set_zero();
    return result;
}
}

TravelingOrbitals::TravelingOrbitals(const UnitCell& cell, const Parallel_Orbitals& layout,
    const hamilt::HContainer<double>& overlap, const hamilt::HContainer<double>& hamiltonian,
    const std::vector<int>& midpoint_images, const ModuleGint::GintInfo& grid,
    const TravelingFrame& rates)
{
    const auto overlap_shape = overlap.get_ijr_info();
    const auto hamiltonian_shape = hamiltonian.get_ijr_info();
    s_ = empty_bank(layout, overlap_shape);
    kinetic_ = empty_bank(layout, hamiltonian_shape);
    h_ = empty_bank(layout, hamiltonian_shape);
    d_ = empty_bank(layout, midpoint_images);
    lattice_[0] = cell.a1 * cell.lat0;
    lattice_[1] = cell.a2 * cell.lat0;
    lattice_[2] = cell.a3 * cell.lat0;
    grid_.reset(new ModuleGint::TravelingGrid(grid, rates.endpoint, false));
    grid_->geometry(ModuleGint::TravelingGrid::Overlap, *s_);
    grid_->geometry(ModuleGint::TravelingGrid::Kinetic, *kinetic_);
    for (int axis = 0; axis < 3; ++axis)
    {
        x_[axis] = empty_bank(layout, overlap_shape);
        p_[axis] = empty_bank(layout, hamiltonian_shape);
        const auto position = static_cast<ModuleGint::TravelingGrid::Channel>(ModuleGint::TravelingGrid::PositionX + axis);
        const auto momentum = static_cast<ModuleGint::TravelingGrid::Channel>(ModuleGint::TravelingGrid::MomentumX + axis);
        grid_->geometry(position, *x_[axis]);
        grid_->geometry(momentum, *p_[axis]);
    }
    ModuleGint::TravelingGrid midpoint(grid, rates.midpoint, true);
    midpoint.geometry(ModuleGint::TravelingGrid::Connection, *d_);
    for (std::size_t i = 0; i < d_->get_nnr(); ++i) { d_->get_wrapper()[i] *= Complex(0.0, -2.0); }
    add(*kinetic_, *h_);
}

TravelingOrbitals::~TravelingOrbitals() = default;
void TravelingOrbitals::release_grid() { grid_.reset(); }
const TravelingOrbitals::Bank& TravelingOrbitals::overlap() const { return *s_; }
const TravelingOrbitals::Bank& TravelingOrbitals::hamiltonian() const { return *h_; }
const TravelingOrbitals::Bank& TravelingOrbitals::position(int axis) const { return *x_.at(axis); }
const TravelingOrbitals::Bank& TravelingOrbitals::momentum(int axis) const { return *p_.at(axis); }
const TravelingOrbitals::Bank& TravelingOrbitals::connection() const { return *d_; }

void TravelingOrbitals::add(const Bank& correction, Bank& target)
{
    for (int i = 0; i < correction.size_atom_pairs(); ++i)
    {
        const auto& pair = correction.get_atom_pair(i);
        for (int image = 0; image < pair.get_R_size(); ++image)
        {
            const auto r = pair.get_R_index(image);
            auto* destination = target.find_matrix(pair.get_atom_i(), pair.get_atom_j(), r);
            if (!destination) { throw std::runtime_error("Traveling AO correction exceeds operator support"); }
            const auto* values = pair.get_pointer(image);
            for (int j = 0; j < pair.get_size(); ++j) { destination->get_pointer()[j] += values[j]; }
        }
    }
}

std::unique_ptr<TravelingOrbitals::Bank> TravelingOrbitals::complex_copy(const hamilt::HContainer<double>& source)
{
    const auto shape = source.get_ijr_info();
    const auto& layout = *source.get_paraV();
    auto result = empty_bank(layout, shape);
    for (std::size_t i = 0; i < source.get_nnr(); ++i) { result->get_wrapper()[i] = source.get_wrapper()[i]; }
    return result;
}

std::unique_ptr<TravelingOrbitals::Bank> TravelingOrbitals::complex_copy(const Bank& source)
{
    return std::unique_ptr<Bank>(new Bank(source));
}

void TravelingOrbitals::update_potential(const double* potential,
                                        const ModuleBase::Vector3<double>& electric_field)
{
    if (!grid_) { throw std::logic_error("Cannot refresh a frozen traveling endpoint"); }
    h_->set_zero();
    grid_->potential(potential, *h_);
    add(*kinetic_, *h_);
    for (int i = 0; i < s_->size_atom_pairs(); ++i)
    {
        const auto& pair = s_->get_atom_pair(i);
        for (int image = 0; image < pair.get_R_size(); ++image)
        {
            const auto r = pair.get_R_index(image);
            const double rx = r.x;
            const double ry = r.y;
            const double rz = r.z;
            const auto displacement = lattice_[0] * rx + lattice_[1] * ry + lattice_[2] * rz;
            auto* target = h_->find_matrix(pair.get_atom_i(), pair.get_atom_j(), r)->get_pointer();
            const auto* overlap = pair.get_pointer(image);
            for (int d = 0; d < 3; ++d)
            {
                const auto* x = x_[d]->find_matrix(pair.get_atom_i(), pair.get_atom_j(), r)->get_pointer();
                for (int j = 0; j < pair.get_size(); ++j)
                {
                    target[j] += 2.0 * electric_field[d] * (x[j] - displacement[d] * overlap[j]);
                }
            }
        }
    }
}

void TravelingOrbitals::density(const Bank& matrix, double* rho) const
{
    if (!grid_) { throw std::logic_error("Cannot evaluate density on a frozen traveling endpoint"); }
    grid_->density(matrix, rho);
}

void TravelingOrbitals::density_from_dmk(const std::vector<std::vector<Complex>>& dmk,
    const std::vector<ModuleBase::Vector3<double>>& points,
    const ModuleBase::Vector3<double>& vector_potential, double* rho) const
{
    const auto* layout = s_->get_paraV();
    const int count = static_cast<int>(dmk.size());
    module_dm::DensityMatrix<Complex, Complex> matrix(layout, 1, points, count, 1);
    matrix.init_dmr(*s_);
    matrix.get_dmk_vec() = dmk;
    std::map<ModuleBase::Vector3<int>, Complex> phases;
    for (int i = 0; i < s_->size_atom_pairs(); ++i)
    {
        const auto& pair = s_->get_atom_pair(i);
        for (int image = 0; image < pair.get_R_size(); ++image)
        {
            const auto r = pair.get_R_index(image);
            const double rx = r.x;
            const double ry = r.y;
            const double rz = r.z;
            const auto translation = lattice_[0] * rx + lattice_[1] * ry + lattice_[2] * rz;
            const double angle = vector_potential * translation;
            phases[r] = std::polar(1.0, angle);
        }
    }
    matrix.cal_dmr_td(phases, vector_potential, -1);
    density(*matrix.get_dmr_ptr(1), rho);
}
}
