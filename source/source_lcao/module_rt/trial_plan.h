#ifndef MODULE_RT_TRIAL_PLAN_H
#define MODULE_RT_TRIAL_PLAN_H

#include <string>

struct Input_para;
namespace module_charge { class DirectDensity; }

namespace module_rt
{
// Snapshot before the first electronic step. Even an empty explicit
// option suppresses an implicit choice. Own the bytes returned by getenv.
class TrialOption
{
  public:
    explicit TrialOption(const char* key);
    const char* get() const { return supplied_ ? value_.c_str() : nullptr; }
    bool is(const char* value) const { return supplied_ && value_ == value; }

  private:
    bool supplied_ = false;
    std::string value_;
};

struct TrialOptions
{
    TrialOption dmk{"ABACUS_RT_DMK"};
    TrialOption columns{"ABACUS_RT_COLUMNS"};
    TrialOption scf{"ABACUS_RT_SCF"};
    TrialOption predict{"ABACUS_RT_PREDICT"};
    TrialOption fit{"ABACUS_RT_FIT"};
    TrialOption response{"ABACUS_RT_RESPONSE"};
    TrialOption history{"ABACUS_RT_DRIFT_HISTORY"};
    TrialOption check{"ABACUS_RT_CHECK"};
    TrialOption sample{"ABACUS_RT_FIT_SAMPLE"};
    TrialOption position{"ABACUS_RT_POSITION"};
    TrialOption seed{"ABACUS_RT_SEED_DENSITY"};
    bool automatic;
    bool grid;
    bool slab;
    bool rho;
    bool rhog;
    bool drift_trace;
    bool archive;
    bool replace_dmr;
    bool ordinary;
    bool spatial;
    bool ordinary_soc;
    bool native_soc;
    bool mixing_supported;
    bool local_field_supported;
    explicit TrialOptions(const Input_para& input);
    bool fit_override() const { return scf.get() || fit.get() || response.get() || history.get(); }
    bool custom_grid() const { return grid || slab || sample.get(); }
};

// The TD solver computes these once for the electronic endpoint. Scalar
// companions and native spinor H/S have different readers and lifetimes.
struct EndpointReaders
{
    enum class Density { None, Replay, Save };
    Density density = Density::None;
    bool periodic = false;
    bool final_substep = false;
    bool mobile_spinor = false;
    bool replay = false;
    bool save_native = false;
    bool onsite = false;
    bool capture_scc = false;
    bool native_scc = false;
    bool native_history = false;
    bool two_spins = false;
    bool defer_fixed = false;
    bool skip_host_dmk = false;

    bool paired() const { return save_density() && final_substep && !two_spins; }
    bool transient() const { return !replay && !save_native; }
    bool save_density() const { return density == Density::Save; }
    bool load_density() const { return density == Density::Replay; }

    struct Step
    {
        int q;
        int shift;
        bool last;
        bool moving;
        bool exchange;
        bool response;
        bool defer;
        bool next_overwrites;
    };
    static EndpointReaders plan(const Input_para& input, const Step& step);
};

// Each index denotes a complete candidate, not a partial requirement
// that can be satisfied by a different rank.
struct TrialVotes
{
    enum Candidate { Direct, Secant, Spectral, Start, Channels, Recycle, RecycleChannels,
                     Cumulative, Contracting, Drift, ReuseDrift, HostTrials, TimeSeed,
                     OneInterior, TwoInterior, MatchingSlab, Count };
    int veto[Count];
    TrialVotes();
    void offer(Candidate candidate, bool available);
};

// Both a force endpoint and its replay can supply an exact anchor.
// Advance alone may use earlier operators from the same drift.
enum class FieldMode { Off, Rebuild, Advance };

struct TrialPlan
{
    enum class Mixer { Host, HostTrials, Direct, Secant, Spectral, Start, Channels, Recycle,
                       RecycleChannels, Cumulative, Contracting, Drift, ReuseDrift, TimeSeed };
    Mixer mixer = Mixer::Host;
    int interior = 0;
    bool direct() const { return mixer != Mixer::Host && !host_trials(); }
    bool host_trials() const { return mixer == Mixer::HostTrials; }
    bool time_seed() const { return mixer == Mixer::TimeSeed; }
    bool fit() const { return direct() && mixer != Mixer::Direct; }
    bool spectral() const { return fit() && mixer != Mixer::Secant; }
    bool start() const { return channels() || mixer == Mixer::Start; }
    bool cumulative() const { return mixer == Mixer::Cumulative; }
    bool contracting() const { return drift() || mixer == Mixer::Contracting; }
    bool drift() const { return mixer == Mixer::Drift || mixer == Mixer::ReuseDrift || time_seed(); }
    bool recycle() const;
    bool channels() const;
    const char* name(int spin) const;
    static TrialPlan resolve(const TrialVotes& votes);
    FieldMode local_field(bool advancing, bool anchor, bool panel, bool exact_exchange) const;
};

// A prediction may update the next input but never authorize publication.
// An unavailable prediction does not enter any mixer.
enum class TrialAction { Retry, Field, Panel, Full };
TrialAction classify_trial(bool field, bool field_usable, bool panel, bool panel_complete);

enum class Evaluation { Full, Anchor, Panel, Field };

struct TrialSchedule
{
    // A panel sequence cannot bridge a requested full result. Time
    // extrapolation of the SCF input has no such restriction.
    void reserve_readers(const Input_para& input, int limit);
    bool permits_proposal(int iteration) const { return iteration < first_reader; }
    bool may_overlap_backup(int limit) const { return first_reader >= limit; }
    Evaluation request(int iteration, int limit, bool fallback, bool field_ready) const;
    int full_at = 5;
    int interior = 0;
    bool sequence = false;
    bool ready = false;
    bool adaptive = false;
    bool price = false;
    bool preview(int iteration, int limit, bool fallback) const;
    bool continue_after(const TrialPlan& plan, int iteration, double residual,
                        double threshold, bool separate_history) const;
    void advance(int iteration, bool more, bool early, bool second);
    module_charge::DirectDensity* update_for(TrialAction action, const TrialPlan& plan,
                                             module_charge::DirectDensity& regular,
                                             module_charge::DirectDensity& guess) const;

  private:
    int first_reader = 0;
};
} // namespace module_rt
#endif
