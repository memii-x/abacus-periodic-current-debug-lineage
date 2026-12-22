#ifndef MODULE_RT_ZONE_STEP_H
#define MODULE_RT_ZONE_STEP_H

#ifdef __MPI
#include "zone_wave.h"
#include "zone_math.h"
#include <iosfwd>
#include <memory>

class UnitCell;
namespace ac { struct Result; }
struct Input_para;
namespace ModuleBase { class matrix; }
namespace module_dm { template<class TK, class TR> class DensityMatrix; }

namespace module_rt
{
namespace zone_policy { enum class Reuse; }
template<typename TR> class RealSpaceHSHistory;

struct ZoneBanks
{
    const hamilt::HContainer<ZoneScalar>& h;
    const hamilt::HContainer<ZoneScalar>& s;
    const hamilt::HContainer<double>& density;
};

struct CollinearBanks
{
    const std::vector<hamilt::HContainer<double>*>& h;
    const hamilt::HContainer<double>& s;
    const RealSpaceHSHistory<double>& history;
    unsigned long long source;
};

class TD_MovingGauge;
class TravelingNonlocal;
class TravelingOrbitals;
struct ZoneSetup
{
    const Parallel_Orbitals& layout;
    const std::vector<ZoneVector>& points;
    const ModuleBase::matrix& weights;
    ZonePhases fields;
    double dt_fs;
    const UnitCell* cell;
    const TD_MovingGauge* motion;
    const TravelingNonlocal* traveling;
    const TravelingNonlocal* previous_traveling;
    const TravelingOrbitals* orbitals;
    const TravelingOrbitals* previous_orbitals;
};

// The host retains the field clock, convergence decision and end-of-step
// operators. A successful sweep produces a trial, not an accepted endpoint.
class ZoneStep
{
  public:
    using Density = module_dm::DensityMatrix<ZoneScalar, double>;
    using Wave = ZoneWave::Wave;
    enum class Frame { None, Full, Representatives };
    enum class Readout { Electronic, Force };
    static bool automatic_readout(const Input_para& input, const ModuleBase::matrix& weights,
                                  const Parallel_Orbitals& layout, const std::vector<int>& isk, Readout consumer);
    static std::unique_ptr<ZoneStep> request(ac::Result& owner, int step, bool report, bool compatible, bool allow_native,
                                             bool needs_trial_dmk, Frame frame, int spins,
                                             const ModuleBase::matrix& weights, const Parallel_Orbitals& layout);
    ~ZoneStep();
    bool feedback() const { return !check_; }
    // A representative carries a star weight, not the density of its rotated members.
    bool provides_density() const { return feedback() && !representatives_; }
    void begin(const ZoneSetup& setup, const ZoneBanks& banks, const Wave& previous,
               const hamilt::HContainer<ZoneScalar>& old_h, const hamilt::HContainer<ZoneScalar>& old_s);
    static bool collinear_layout(int spins, const std::vector<int>& isk, const ModuleBase::matrix& weights);
    void propose_collinear(const ZoneSetup& setup, int iteration,
                           const CollinearBanks& banks, Density& target,
                           const Wave& previous, Wave& wave, ModuleBase::matrix& energies);
    void propose(int iteration, const ZoneBanks& banks, Wave& wave, ModuleBase::matrix& energies);
    void probe(const hamilt::HContainer<ZoneScalar>& fresh, Density& target,
               const zone_sampling::Sample& sample);
    // Returns true only when this trial's representative DMK has been supplied.
    bool representative_dmk(int step, int iteration, const ModuleBase::matrix& weights,
                            const Wave& wave, Density& target, std::ostream& log) const;
    void density(Density& target, int iteration, std::ostream& log);
    void finish(int iteration, bool accepted, Wave& wave, std::ostream& log);

  private:
    using Reuse = zone_policy::Reuse;
    ZoneStep(ac::Result& owner, int step, bool check, Reuse reuse, bool representatives);
    struct State;
    bool dmk_channel(State& channel, int step, int iteration, const ModuleBase::matrix& weights,
                     Density& target, bool compare, std::ostream& log) const;
    static bool permits_handoff(const ModuleBase::matrix& weights, const Parallel_Orbitals& layout);
    static int prefix(const ModuleBase::matrix& weights, int first, int nk);
    static Reuse interval_mode(bool automatic);
    void report(const State& channel, int iteration, double dd, std::ostream& log) const;
    void finish_channel(State& channel, int iteration, bool accepted, Wave& wave, std::ostream& log);
    void sweep(State& channel, Wave& wave, ModuleBase::matrix& energies);
    void emit(State& channel, Density& target, int iteration, std::ostream& log);
    ac::Result& owner_;
    std::unique_ptr<State> state_;
    std::vector<std::unique_ptr<State>> channels_;
    int step_;
    bool check_;
    const Reuse reuse_;
    const bool representatives_;
};
} // namespace module_rt
#endif
#endif
