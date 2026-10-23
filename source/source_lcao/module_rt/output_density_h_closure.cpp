#include "output_density_h_closure.h"
#include "source_base/matrix.h"

#include <cmath>
#include <stdexcept>

namespace module_rt
{
namespace
{
void validate_potential(const ModuleBase::matrix& potential, int local_grid_size)
{
    if (local_grid_size < 0
        || (local_grid_size > 0 && (potential.nr != 1 || potential.nc != local_grid_size || !potential.c))
        || (local_grid_size == 0 && (potential.nr < 0 || potential.nc < 0
                                    || (potential.nr != 0 && potential.nc != 0))))
    {
        throw std::invalid_argument("Output-density H probe requires a matching one-spin potential grid");
    }
    for (int i = 0; i < local_grid_size; ++i)
    {
        if (!std::isfinite(potential.c[i]))
        {
            throw std::invalid_argument("Nonfinite output-density H probe potential");
        }
    }
}
}

void OutputDensityPotentialTrial::capture(const ModuleBase::matrix& potential, int local_grid_size,
                                          int electronic_step, int iteration)
{
    validate_potential(potential, local_grid_size);
    if (electronic_step < 0 || iteration < 1 || (ready() && electronic_step < step_)
        || (electronic_step == step_ && iteration < iteration_))
    {
        throw std::invalid_argument("Output-density H probe capture chronology mismatch");
    }
    std::vector<double> replacement(local_grid_size);
    for (int i = 0; i < local_grid_size; ++i) { replacement[i] = potential.c[i]; }
    trial_.swap(replacement);
    step_ = electronic_step;
    iteration_ = iteration;
}

std::vector<double> OutputDensityPotentialTrial::difference(const ModuleBase::matrix& output_potential,
                                                          int local_grid_size, int electronic_step,
                                                          int iteration) const
{
    validate_potential(output_potential, local_grid_size);
    if (!ready() || electronic_step != step_ || iteration != iteration_
        || trial_.size() != static_cast<std::size_t>(local_grid_size))
    {
        throw std::invalid_argument("Output-density H probe has no matching trial snapshot");
    }
    std::vector<double> delta(local_grid_size);
    for (int i = 0; i < local_grid_size; ++i)
    {
        delta[i] = output_potential.c[i] - trial_[i];
        if (!std::isfinite(delta[i]))
        {
            throw std::overflow_error("Output-density H probe potential difference overflow");
        }
    }
    return delta;
}

void OutputDensityPotentialTrial::reset()
{
    trial_.clear();
    step_ = -1;
    iteration_ = 0;
}
}
