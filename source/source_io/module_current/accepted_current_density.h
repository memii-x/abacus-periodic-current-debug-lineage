#ifndef MODULE_IO_ACCEPTED_CURRENT_DENSITY_H
#define MODULE_IO_ACCEPTED_CURRENT_DENSITY_H

#include "source_lcao/module_rt/unitary_full_state.h"
#include <map>
#include <memory>

class Parallel_Orbitals;
class UnitCell;
namespace module_dm { template <typename TK, typename TR> class DensityMatrix; }
namespace hamilt { template <typename T> class HContainer; }

namespace ModuleIO
{
// Current needs complex DMR; the real accepted-density owner used by rho/force
// cannot supply its imaginary part. This owner folds accepted Q once per source.
class AcceptedCurrentDensity
{
public:
    AcceptedCurrentDensity();
    ~AcceptedCurrentDensity();
    AcceptedCurrentDensity(const AcceptedCurrentDensity&) = delete;
    AcceptedCurrentDensity& operator=(const AcceptedCurrentDensity&) = delete;
    std::vector<const hamilt::HContainer<std::complex<double>>*> prepare(
        const ModuleRT::UnitaryFullState& state, const ModuleRT::UnitaryStateIdentity& expected,
        const ModuleBase::matrix& weights, const K_Vectors& grid, int channels,
        const Parallel_Orbitals& layout, const hamilt::HContainer<std::complex<double>>& shape,
        const UnitCell& cell, const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase);
    std::size_t fold_generation() const { return fold_generation_; }
    void invalidate();
private:
    std::vector<std::unique_ptr<hamilt::HContainer<std::complex<double>>>> density_;
    ModuleRT::UnitaryStateIdentity identity_;
    const Parallel_Orbitals* layout_owner_ = nullptr;
    const ModuleRT::UnitaryFullState* state_owner_ = nullptr;
    std::vector<int> layout_key_;
    std::vector<int> shape_key_;
    std::map<ModuleBase::Vector3<int>, std::complex<double>> phase_;
    std::size_t fold_generation_ = 0;
};

// Local trace only: caller owns the single communicator reduction. Both spin
// channels are read separately, without mutating/summing a shared DMR owner.
ModuleBase::Vector3<double> contract_standard_current_density(
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& density,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& operators,
    int channels, const Parallel_Orbitals& layout);
}
#endif
