#ifndef MODULE_CHARGE_DIRECT_DENSITY_H
#define MODULE_CHARGE_DIRECT_DENSITY_H

#include <cmath>
#include <vector>

namespace module_charge
{
// One real-space SCF loop. Only the next input changes. Acceptance is always
// decided by chgmixing_ks_trial on the unmodified output and input densities.
class DirectDensity
{
  public:
    DirectDensity() = default;
    // The enclosing electronic step owns the optional next-input correction.
    explicit DirectDensity(const std::vector<double>& correction) : correction_(&correction) {}
    DirectDensity(const std::vector<double>& correction, bool fit_start)
        : correction_(&correction), fit_start_(fit_start) {}

    // A predicted potential supplies a single density input. It has no
    // correction, contraction test, or access to Broyden history.
    static DirectDensity initial_guess()
    {
        DirectDensity guess;
        guess.progress_ = Progress::InitialGuess;
        return guess;
    }

    enum class Progress { PerTrial, SinceStart, Contracting, HostMixer, InitialGuess };
    DirectDensity(const std::vector<double>& correction, Progress policy)
        : correction_(&correction), fit_start_(true), progress_(policy) {}

    template<class Density, class Mixer>
    void update(Density& charge, Mixer& mixer, double residual)
    {
        if (progress_ == Progress::InitialGuess)
        {
            charge.save_rho_before_sum_band();
            return;
        }
        // A sampled output can supply the original mixer, but it
        // cannot be accepted or replace the mixer by a direct update.
        if (progress_ == Progress::HostMixer)
        {
            mixer.mix_rho(&charge);
            return;
        }
        const std::size_t stride = charge.nrxx;
        const bool has_fit = correction_ && (charge.nspin == 1 || charge.nspin == 2 || charge.nspin == 4)
            && correction_->size() == stride * charge.nspin;
        // This selects the next trial method only. The unmodified density
        // difference has already been tested for physical convergence.
        const bool cumulative = progress_ == Progress::SinceStart;
        const double target = 0.1 * (cumulative ? envelope_ : previous_);
        // A usable measured inverse action and a decreasing raw residual
        // allow a new input without prescribing a decade of progress.
        const bool contracting = progress_ == Progress::Contracting;
        const bool contracts = updates_ == 0 || (contracting ? has_fit && residual < previous_
            : residual <= target && (!cumulative || residual < previous_));
        // The first plain trial measures the first secant. Allow that fit once
        // on a decreasing residual, then require the full two-step reduction.
        const bool first_fit = fit_start_ && updates_ == 1 && has_fit && residual < previous_;
        if (!fallback_ && std::isfinite(residual) && residual > 0.0 && (contracts || first_fit))
        {
            // Same pre-normalization output as mix_rho saves for delta_escf.
            charge.save_rho_before_sum_band();
            if (has_fit)
            {
                for (int s = 0; s < charge.nspin; ++s)
                {
                    const double* row = correction_->data() + s * stride;
                    for (int i = 0; i < charge.nrxx; ++i) { charge.rho[s][i] += row[i]; }
                }
            }
            if (cumulative)
            {
                // Earlier reductions can offset a slow trial. Never spend
                // that surplus on a growing residual or carry it past a step.
                envelope_ = updates_ == 0 ? residual : target;
                previous_ = residual;
            }
            else
            {
                previous_ = contracts ? residual : target;
            }
            ++updates_;
            return;
        }
        fallback_ = true;
        mixer.mix_rho(&charge);
    }

    // A screened response is a next-input proposal only, even when
    // its computed residual happens to be below the SCF threshold.
    void set_proposal(bool proposal) { proposal_ = proposal; }
    // Compare the first full residual after a sequence to the previous
    // full residual. Intermediate reductions only inform the trial model.
    // This changes the next input policy, not the stopping criterion.
    void set_sequence_proposal(bool proposal)
    {
        if (!proposal_ && proposal) { full_residual_ = previous_; }
        if (proposal_ && !proposal) { previous_ = full_residual_; }
        set_proposal(proposal);
    }
    bool permits_acceptance() const { return !proposal_ && progress_ != Progress::InitialGuess; }
    int updates() const { return updates_; }
    bool fallback() const { return fallback_; }

  private:
    double full_residual_ = 0.0;
    bool proposal_ = false;
    int updates_ = 0;
    bool fallback_ = false;
    double previous_ = 0.0;
    const std::vector<double>* correction_ = nullptr;
    bool fit_start_ = false;
    Progress progress_ = Progress::PerTrial;
    double envelope_ = 0.0;
};

} // namespace module_charge
#endif
