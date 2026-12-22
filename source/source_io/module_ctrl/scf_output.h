#ifndef MODULE_IO_SCF_OUTPUT_H
#define MODULE_IO_SCF_OUTPUT_H

#include "source_io/module_parameter/input_parameter.h"

namespace ModuleIO
{
// Take convergence at the reader's own stage. Band output precedes mixing,
// while the reciprocal-space backup and energy breakdown follow it.
class ScfOutput
{
  public:
    explicit ScfOutput(const Input_para& input) : period_(input.out_freq_elec), last_(input.scf_nmax) {}

    bool due(int iteration, bool converged) const
    {
        const bool periodic = period_ > 0 && iteration % period_ == 0;
        return converged || iteration == last_ || periodic;
    }

    int first_report() const
    {
        return period_ > 0 && period_ < last_ ? period_ : last_;
    }

  private:
    int period_;
    int last_;
};
} // namespace ModuleIO
#endif
