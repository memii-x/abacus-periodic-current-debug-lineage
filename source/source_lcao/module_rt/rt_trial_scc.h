#ifndef MODULE_RT_RT_TRIAL_SCC_H
#define MODULE_RT_RT_TRIAL_SCC_H

#include <complex>
#include <iosfwd>
#include <string>

class Charge;
class K_Vectors;
class Parallel_Orbitals;
class UnitCell;
namespace base_device { struct DEVICE_CPU; }
namespace container { class Tensor; }
namespace elecstate { class TDFieldManager; }
namespace ModuleBase { class matrix; template <class T> class Vector3; }
namespace ModulePW { class PW_Basis; }
namespace psi { template <typename T, typename Device> class Psi; }

namespace ModuleRT
{
// One rank-local file per process. The tensors are the actual arguments selected
// for solve_psi after folding the previous chronological H/S into this phase.
void write_trial_left(const std::string& filename, int step, const K_Vectors& kpoints,
    const Parallel_Orbitals& layout, const psi::Psi<std::complex<double>, base_device::DEVICE_CPU>& previous,
    const container::Tensor& folded_h, const container::Tensor& folded_s, const Charge& charge,
    const ModuleBase::matrix& potential, const ModuleBase::matrix& weights, const elecstate::TDFieldManager& field);

void write_trial_scc_grid(std::ostream& out, const UnitCell& cell, const ModulePW::PW_Basis& grid, int nspin);
void write_trial_scc_natural(std::ostream& out, const UnitCell& cell, const ModulePW::PW_Basis& grid,
    int step, int iteration, unsigned long long left_version, double time_fs, const ModuleBase::Vector3<double>& a_state,
    const ModuleBase::matrix& before, const ModuleBase::matrix& after, const ModuleBase::matrix& vnew,
    const ModuleBase::matrix& rho_in, const ModuleBase::matrix& rho_out);
void write_trial_scc_consumer(std::ostream& out, int step, int iteration, unsigned long long left_version, double time_fs,
    const ModuleBase::Vector3<double>& a_state, const ModuleBase::matrix& vnew);
}
#endif
