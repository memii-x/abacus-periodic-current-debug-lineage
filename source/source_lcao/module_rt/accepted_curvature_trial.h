#ifndef MODULE_RT_ACCEPTED_CURVATURE_TRIAL_H
#define MODULE_RT_ACCEPTED_CURVATURE_TRIAL_H

#include "accepted_curvature_error.h"

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>

namespace module_rt
{
// Owns exactly one SCF trial H(R) vector.  A caller may replace it after every
// non-converged SCF iteration and compare the final accepted iteration against
// the immediately preceding trial.  This object never promotes a trial into
// accepted curvature history and never mutates the caller's HContainer owners.
template <typename T>
class AcceptedCurvatureTrial
{
  public:
    using Container = hamilt::HContainer<T>;

    void capture(const std::vector<const Container*>& trial,
                 const int electronic_step,
                 const std::uint64_t iteration_version)
    {
        if (trial.empty() || electronic_step < 0 || iteration_version == 0)
        {
            throw std::invalid_argument("Invalid accepted-curvature trial stamp");
        }
        if (ready() && (electronic_step < step_ || iteration_version <= iteration_version_))
        {
            throw std::invalid_argument("Trial capture chronology must advance or reset explicitly");
        }
        std::vector<std::unique_ptr<Container>> replacement;
        replacement.reserve(trial.size());
        const auto* layout = trial.front() == nullptr ? nullptr : trial.front()->get_paraV();
        for (const auto* source : trial)
        {
            if (source == nullptr || source->get_paraV() != layout)
            {
                throw std::invalid_argument("Trial H(R) spin layout mismatch");
            }
            // Reuse the residual validator before copying: even a first trial
            // must have allocated, finite blocks and a representable norm.
            // Failure leaves the previously captured multi-spin state intact.
            local_hcontainer_l2_terms(*source, *source);
            std::unique_ptr<Container> copy(new Container(*source));
            copy->add(*source);
            replacement.push_back(std::move(copy));
        }
        // Every source is fully copied before any mutable state is replaced.
        trial_.swap(replacement);
        step_ = electronic_step;
        iteration_version_ = iteration_version;
    }

    bool ready() const { return !trial_.empty(); }
    int electronic_step() const { return step_; }
    std::uint64_t iteration_version() const { return iteration_version_; }
    std::size_t spin_count() const { return trial_.size(); }

    HContainerL2Terms compare(
        const std::vector<const Container*>& accepted,
        const int electronic_step,
        const std::uint64_t iteration_version) const
    {
        if (!ready())
        {
            throw std::invalid_argument("No accepted-curvature trial is ready");
        }
        if (electronic_step != step_ || iteration_version <= iteration_version_)
        {
            throw std::invalid_argument("Accepted/trial chronology mismatch");
        }
        std::vector<const Container*> trial_view;
        trial_view.reserve(trial_.size());
        for (const auto& owner : trial_) { trial_view.push_back(owner.get()); }
        return local_hcontainer_l2_terms(trial_view,accepted);
    }

    void reset()
    {
        trial_.clear();
        step_ = -1;
        iteration_version_ = 0;
    }

  private:
    std::vector<std::unique_ptr<Container>> trial_;
    int step_ = -1;
    std::uint64_t iteration_version_ = 0;
};
} // namespace module_rt

#endif
