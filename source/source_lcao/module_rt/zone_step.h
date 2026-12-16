#ifndef MODULE_RT_ZONE_STEP_H
#define MODULE_RT_ZONE_STEP_H

#ifdef __MPI
#include "zone_wave.h"
#include "zone_math.h"
#include <iosfwd>
#include <memory>

namespace ModuleBase { class matrix; }
namespace module_dm { template<class TK, class TR> class DensityMatrix; }

namespace module_rt
{
struct ZoneBanks
{
    const hamilt::HContainer<ZoneScalar>& h;
    const hamilt::HContainer<ZoneScalar>& s;
    const hamilt::HContainer<double>& density;
};

struct ZoneSetup
{
    const Parallel_Orbitals& layout;
    const std::vector<ZoneVector>& points;
    const ModuleBase::matrix& weights;
    ZonePhases fields;
    double dt_fs;
};

// The host retains the field clock, convergence decision and end-of-step
// operators. A successful sweep produces a trial, not an accepted endpoint.
class ZoneStep
{
  public:
    using Density = module_dm::DensityMatrix<ZoneScalar, double>;
    using Wave = ZoneWave::Wave;
    static std::unique_ptr<ZoneStep> request(int step, bool compatible);
    ~ZoneStep();
    bool feedback() const { return !check_; }
    void begin(const ZoneSetup& setup, const ZoneBanks& banks, const Wave& previous,
               const hamilt::HContainer<ZoneScalar>& old_h, const hamilt::HContainer<ZoneScalar>& old_s);
    void propose(int iteration, const ZoneBanks& banks, Wave& wave, ModuleBase::matrix& energies);
    void probe(const hamilt::HContainer<ZoneScalar>& fresh,Density& target);
    void density(Density& target, int iteration, std::ostream& log);
    void finish(int iteration, bool accepted, Wave& wave, std::ostream& log);

  private:
    enum class Reuse { None, Fold, Right, Series, Plane, Both };
    ZoneStep(int step, bool check, Reuse reuse);
    struct State;
    std::unique_ptr<State> state_;
    int step_;
    bool check_;
    const Reuse reuse_;
};
} // namespace module_rt
#endif
#endif
