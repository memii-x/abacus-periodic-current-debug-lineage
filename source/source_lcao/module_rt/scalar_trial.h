#ifndef MODULE_RT_SCALAR_TRIAL_H
#define MODULE_RT_SCALAR_TRIAL_H

#ifdef __MPI
#include "zone_map.h"

namespace module_rt
{
// The solver owns this view only during a single density conversion.
// A nested conversion cannot see its caller's density.
class ScalarTrial
{
  public:
    ScalarTrial() : previous_(active()) { active() = this; }
    ~ScalarTrial() { active() = previous_; }
    ScalarTrial(const ScalarTrial&) = delete;
    ScalarTrial& operator=(const ScalarTrial&) = delete;

    static ScalarTrial*& active()
    {
        static thread_local ScalarTrial* slot = nullptr;
        return slot;
    }

    const hamilt::HContainer<double>* source = nullptr;
    const std::vector<double>* values = nullptr;
    const std::vector<ZonePair>* pairs = nullptr;
    bool check = false;

  private:
    ScalarTrial* previous_;
};
} // namespace module_rt
#endif
#endif
