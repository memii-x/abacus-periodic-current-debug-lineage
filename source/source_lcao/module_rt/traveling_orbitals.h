#ifndef MODULE_RT_TRAVELING_ORBITALS_H
#define MODULE_RT_TRAVELING_ORBITALS_H

#include "source_base/vector3.h"
#include <array>
#include <complex>
#include <memory>
#include <vector>

class UnitCell;
class Parallel_Orbitals;
namespace hamilt { template<class T> class HContainer; }
namespace ModuleGint { class GintInfo; class TravelingGrid; }
namespace module_rt
{
struct TravelingFrame;
class TravelingOrbitals
{
  public:
    using Complex = std::complex<double>;
    using Bank = hamilt::HContainer<Complex>;
    TravelingOrbitals(const UnitCell& cell, const Parallel_Orbitals& layout,
        const hamilt::HContainer<double>& overlap, const hamilt::HContainer<double>& hamiltonian,
        const std::vector<int>& midpoint_images, const ModuleGint::GintInfo& grid,
        const TravelingFrame& rates);
    ~TravelingOrbitals();
    void update_potential(const double* potential, const ModuleBase::Vector3<double>& electric_field);
    void density(const Bank& matrix, double* rho) const;
    void density_from_dmk(const std::vector<std::vector<Complex>>& dmk,
        const std::vector<ModuleBase::Vector3<double>>& points,
        const ModuleBase::Vector3<double>& vector_potential, double* rho) const;
    void release_grid();
    const Bank& overlap() const;
    const Bank& hamiltonian() const;
    const Bank& position(int axis) const;
    const Bank& momentum(int axis) const;
    const Bank& connection() const;
    static void add(const Bank& correction, Bank& target);
    static std::unique_ptr<Bank> complex_copy(const hamilt::HContainer<double>& source);
    static std::unique_ptr<Bank> complex_copy(const Bank& source);
  private:
    std::unique_ptr<ModuleGint::TravelingGrid> grid_;
    std::unique_ptr<Bank> s_;
    std::unique_ptr<Bank> kinetic_;
    std::unique_ptr<Bank> h_;
    std::unique_ptr<Bank> d_;
    std::array<std::unique_ptr<Bank>, 3> x_;
    std::array<std::unique_ptr<Bank>, 3> p_;
    std::array<ModuleBase::Vector3<double>, 3> lattice_;
};
}
#endif
