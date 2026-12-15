#ifndef MODULE_RT_PAIRED_FOLD_H
#define MODULE_RT_PAIRED_FOLD_H

#include "propagation_endpoint.h"

namespace module_rt
{
class ResidentK;
// An opt-in capability of a single full-zone, complex, column-major SCF sweep.
// prepare() remains the ordinary per-k reference even in a paired check.
class PairedFold final : public RealSpaceEndpointMatrices<std::complex<double>>
{
  public:
    using Scalar = std::complex<double>;
    using Vector = ModuleBase::Vector3<double>;
    using Phases = std::map<ModuleBase::Vector3<int>, Scalar>;
    using Bank = hamilt::HContainer<Scalar>;
    PairedFold(const Bank& hr, const Bank& sr, const UnitCell& cell,
               const Parallel_Orbitals& layout, const std::vector<Vector>& points,
               const Vector& state, const Phases& stage, ModuleRT::SewingTiming* timing, ResidentK* resident);
    ResidentK* resident() const { return resident_; }
    // Called after updateHk(0). Values and R keys must be invariant over k.
    // Views expire on refill. The owner cache has its own lifetime.
    static int width() { return 32; }
    void matrices(int k, EndpointMatrices& stage, EndpointMatrices& arrival);

  private:
    void fill(const Bank& bank, std::vector<Scalar>& output);
    const Bank& hr_;
    const Bank& sr_;
    const UnitCell& cell_;
    const Parallel_Orbitals& layout_;
    const std::vector<Vector>& points_;
    const Vector state_;
    const Phases& stage_;
    ResidentK* const resident_;
    int first_ = 0;
    int count_ = 0;
    std::vector<Scalar> h_;
    std::vector<Scalar> s_;
};

// Only the complex specialization has this capability. The esolver is also
// instantiated with real H(R), which keeps its normal endpoint provider.
inline const PairedFold::Bank* complex_bank(const PairedFold::Bank* bank)
{
    return bank;
}
inline const PairedFold::Bank* complex_bank(const hamilt::HContainer<double>*)
{
    return nullptr;
}
} // namespace module_rt
#endif
