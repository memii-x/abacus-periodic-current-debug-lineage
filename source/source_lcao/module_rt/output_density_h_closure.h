#ifndef MODULE_RT_OUTPUT_DENSITY_H_CLOSURE_H
#define MODULE_RT_OUTPUT_DENSITY_H_CLOSURE_H

#include <vector>

namespace ModuleBase { class matrix; }

namespace module_rt
{
// Own the actual trial potential, not Potential::vnew: cal_converged can be
// called twice, in which case vnew no longer contains the original difference.
// This is an iteration-local probe, never accepted curvature history.
class OutputDensityPotentialTrial
{
  public:
    void capture(const ModuleBase::matrix& potential, int local_grid_size,
                 int electronic_step, int iteration);
    std::vector<double> difference(const ModuleBase::matrix& output_potential,
                                  int local_grid_size, int electronic_step, int iteration) const;
    void reset();
    bool ready() const { return step_ >= 0; }

  private:
    std::vector<double> trial_;
    int step_ = -1;
    int iteration_ = 0;
};
}
#endif
