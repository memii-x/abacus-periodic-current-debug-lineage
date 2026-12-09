#ifndef MODULE_RT_IMAG_TIME_LCAO_SYMMETRY_H
#define MODULE_RT_IMAG_TIME_LCAO_SYMMETRY_H

#include "imag_time_symmetry.h"
#include "source_cell/module_symmetry/static_magnetic_plan.h"
#include <memory>

class UnitCell;
class K_Vectors;
class Parallel_Orbitals;
class Plus_U_Base;
class Charge;
namespace module_rt
{
struct StaticHubbardImage
{
    int source;
    int target;
    int l;
    bool antiunitary;
    ModuleBase::ComplexMatrix orbital;
    std::array<std::array<double, 3>, 3> spin_rotation;
};

struct StaticLcaoMagneticReduction
{
    ModuleSymmetry::StaticMagneticPlan plan;
    std::unique_ptr<ImagTimePointReduction> points;
    ImagTimeStringReduction strings;
    std::vector<StaticHubbardImage> hubbard_images;
    double metric_error = 0.0;
    double hamiltonian_error = 0.0;
    double occupied_error = 0.0;
};

StaticLcaoMagneticReduction make_static_lcao_magnetic_reduction(
    const UnitCell& cell, const K_Vectors& kv, const Parallel_Orbitals& layout,
    const std::array<int, 3>& fft, const std::array<double, 3>& electric,
    const std::vector<SpectralKString>& strings, const KSpaceMatrices& metric,
    const KSpaceMatrices& hamiltonian, const KSpaceMatrices& occupied, const CrossKLinks& links,
    const KSpaceMatrices& source_dipole,
    const Plus_U_Base* hubbard, double tolerance);

double static_lcao_density_error(const ModuleSymmetry::StaticMagneticPlan& plan, const Charge& charge);
double static_lcao_hubbard_error(const StaticLcaoMagneticReduction& reduction, const Plus_U_Base& hubbard);
}
#endif
