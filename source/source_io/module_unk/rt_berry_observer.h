#ifndef MODULE_IO_RT_BERRY_OBSERVER_H
#define MODULE_IO_RT_BERRY_OBSERVER_H

#include "source_base/vector3.h"
#include "source_psi/psi.h"

#include <complex>
#include <fstream>
#include <memory>
#include <string>

class berryphase;
class UnitCell;
class Grid_Driver;
class K_Vectors;
class LCAO_Orbitals;
class Parallel_Orbitals;
namespace ModulePW { class PW_Basis; class PW_Basis_K; }

namespace ModuleIO
{
/** Read-only, first-order Berry observation for fixed-ion, full-grid nspin=1 validation. */
class RTBerryObserver
{
  public:
    RTBerryObserver(const std::string& output_dir, const Parallel_Orbitals* pv,
                    bool writer, std::ostream& running_log);
    ~RTBerryObserver();

    void observe(const UnitCell& ucell, const Grid_Driver& gd, const K_Vectors& kv,
                 const LCAO_Orbitals& orb, int step, double time_fs,
                 const ModuleBase::Vector3<double>& endpoint_a,
                 const psi::Psi<std::complex<double>>* wavefunctions,
                 const ModulePW::PW_Basis* rhopw, const ModulePW::PW_Basis_K* wfcpw);

  private:
    const Parallel_Orbitals* pv_ = nullptr;
    std::unique_ptr<berryphase> berry_;
    std::ofstream output_;
};
}
#endif
