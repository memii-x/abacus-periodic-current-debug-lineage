#ifndef MODULE_RT_SCC_SNAPSHOT_H
#define MODULE_RT_SCC_SNAPSHOT_H

#include <array>
#include <iosfwd>
#include <vector>

namespace ModuleBase { class matrix; }
namespace ModuleRT
{
struct UnitaryStateIdentity;

struct SccRadialSnapshot
{
    std::vector<double> r;
    std::vector<double> rab;
    std::vector<double> rho_at;
};

// Values are copied from the initialized force grid, never inferred from the
// INPUT cutoff. G arrays describe this pool rank's retained reciprocal points.
struct SccGridSnapshot
{
    std::array<int, 3> dimensions = {{0,0,0}};
    int startz = 0;
    int nplane = 0;
    int poolrank = 0;
    int poolsize = 1;
    int nspin = 1;
    int total_g = 0;
    int ig0 = -1;
    bool gamma_only = false;
    double tpiba = 0.0;
    std::vector<std::array<double, 3>> gdirect;
    std::vector<std::array<double, 3>> gcar;
    std::vector<double> gsquared; // actual gg_uniq[ig2igg[ig]]
    std::vector<int> atom_types;
    std::vector<std::array<double, 3>> tau; // Cartesian / lat0, as in force_scc
    std::vector<SccRadialSnapshot> species;
};

void write_scc_grid_snapshot(std::ostream& output, const SccGridSnapshot& grid);

// Local arrays use spin-major, ((ix*ny+iy)*nplane+local_z) indexing.
// Natural records include both sides of the single live potential update and
// its input/output charge. Consumer records contain the exact force input.
void write_scc_natural_snapshot(std::ostream& output, const UnitaryStateIdentity& identity,
    const ModuleBase::matrix& before, const ModuleBase::matrix& after,
    const ModuleBase::matrix& vnew, const ModuleBase::matrix& charge_before,
    const ModuleBase::matrix& charge_after);
void write_scc_consumer_snapshot(std::ostream& output, const UnitaryStateIdentity& identity,
    const ModuleBase::matrix& vnew);

// In the full-k trial record, source_version identifies the shared left history.
struct NativeSccIdentity
{
    int step;
    int iteration;
    unsigned long long left_version;
    double time_fs;
    std::array<double, 3> a_state;
};
void write_scc_natural_snapshot(std::ostream& output, const NativeSccIdentity& identity,
    const ModuleBase::matrix& before, const ModuleBase::matrix& after,
    const ModuleBase::matrix& vnew, const ModuleBase::matrix& rho_in, const ModuleBase::matrix& rho_out);
void write_scc_consumer_snapshot(std::ostream& output, const NativeSccIdentity& identity,
    const ModuleBase::matrix& vnew);
}
#endif
