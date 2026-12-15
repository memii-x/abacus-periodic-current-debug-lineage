#ifndef MODULE_RT_PAIRED_SWEEP_H
#define MODULE_RT_PAIRED_SWEEP_H

#include "propagation_endpoint.h"
#include <iosfwd>

namespace module_rt
{
class PairedFold;
class ResidentK;

// One optional SCF sweep. The original reference still advances in check mode.
class PairedSweep
{
  public:
    PairedSweep(EndpointMatrixProvider* provider, bool dense, bool dense_check, const char* option);
    ResidentK* resident() const { return resident_; }
    bool valid() const { return valid_; }
    bool enabled() const { return fold_ != nullptr; }
    bool checking() const { return check_; }
    void prepare(int k, int nk, hamilt::HamiltBase& hamiltonian);
    void select(EndpointMatrices& stage, EndpointMatrices& arrival);
    void report(int step, int iteration, std::ostream& log);

  private:
    PairedFold* fold_ = nullptr;
    ResidentK* resident_ = nullptr;
    bool valid_ = false;
    bool check_ = false;
    double error_ = 0.0;
    EndpointMatrices stage_{};
    EndpointMatrices arrival_{};
};
} // namespace module_rt
#endif
