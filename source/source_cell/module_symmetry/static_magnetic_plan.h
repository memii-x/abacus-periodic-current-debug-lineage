#ifndef MODULE_SYMMETRY_STATIC_MAGNETIC_PLAN_H
#define MODULE_SYMMETRY_STATIC_MAGNETIC_PLAN_H

#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include <array>
#include <string>
#include <vector>

namespace ModuleSymmetry
{
// Forward geometric convention: f_target = f_source * direct + translation.
// Reciprocal points transform by eta * k_source * inverse(direct)^T.
// Native M-dagger sewing uses the inverse spatial operation; adapters must
// resolve that operation explicitly rather than reuse the forward ID.
struct StaticMagneticOperation
{
    int id = -1;
    bool antiunitary = false;
    ModuleBase::Matrix3 direct;
    ModuleBase::Vector3<double> translation;
};

struct StaticMagneticGeometry
{
    ModuleBase::Matrix3 lattice;
    std::vector<ModuleBase::Vector3<double>> positions;
    std::vector<ModuleBase::Vector3<double>> moments;
    std::vector<int> species;
    std::vector<std::array<int, 3>> mobility;
    std::array<int, 3> fft;
};

struct StaticMagneticMap
{
    StaticMagneticOperation operation;
    ModuleBase::Matrix3 cartesian;
    std::vector<int> atoms;
    std::vector<ModuleBase::Vector3<int>> atom_returns;
    std::vector<int> points;
    // Unwrapped eta*k*inverse(direct)^T minus stored target k.
    std::vector<ModuleBase::Vector3<int>> reciprocal_returns;
};

struct StaticStringImage
{
    int representative = -1;
    int operation = -1; // index in the accepted map table, never an original ID
    int shift = 0;
    int orientation = 1;
};

struct StaticMagneticPlan
{
    std::vector<StaticMagneticMap> maps;
    std::vector<int> point_representatives;
    std::vector<int> point_source; // full-grid index of the representative
    std::vector<int> point_operation;
    std::vector<int> point_multiplicity; // nonzero only at representative indices
    std::vector<int> string_representatives;
    std::vector<StaticStringImage> strings;
    std::vector<std::string> rejected;
};

// This only certifies geometric/grid algebra, not H/S, links, +U or the state.
// Accepted operations must form a group after all filters; otherwise reject.
StaticMagneticPlan make_static_magnetic_plan(
    const StaticMagneticGeometry& geometry,
    const std::vector<StaticMagneticOperation>& candidates,
    const ModuleBase::Vector3<double>& electric_field,
    const std::vector<ModuleBase::Vector3<double>>& full_points,
    const std::vector<std::vector<int>>& closed_strings,
    double tolerance);

// Retain a deterministic closed subgroup of a discretely validated mask.
// A passing geometry operation is not automatically a valid discrete symmetry.
std::vector<int> static_magnetic_closed_subset(const StaticMagneticPlan& plan,
                                              const std::vector<bool>& allowed,
                                              double tolerance);

// Full FFT arrays use native [x][y][z] order and physical Pauli components.
double static_magnetic_density_error(const StaticMagneticPlan& plan,
                                    const std::array<int, 3>& fft,
                                    const std::array<std::vector<double>, 4>& density);

// Diagnostic group projection: callers must report raw covariance error first.
std::vector<ModuleBase::Vector3<double>> static_magnetic_force_average(
    const StaticMagneticPlan& plan,
    const std::vector<ModuleBase::Vector3<double>>& forces);
}
#endif
