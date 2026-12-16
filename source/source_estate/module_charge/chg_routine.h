#ifndef CHG_ROUTINE_H
#define CHG_ROUTINE_H

#include <cmath>
#include <vector>

#include "source_estate/elecstate.h" // use pelec
#include "source_estate/module_charge/charge.h" // use chr
#include "source_estate/module_charge/chg_mix.h" // use p_chgmix
#include "source_basis/module_pw/pw_basis.h" // use PW_Basis
#include "source_io/module_parameter/input_parameter.h" // use Input_para
#include "source_cell/unitcell.h"

// Plus_U_Base forward declaration, full definition in source_pw/module_pwdft/dftu_base.h
class Plus_U_Base;

namespace module_charge
{

/// Aggregated SCF convergence thresholds and status flags for chgmixing_ks
struct ScfMixingCtx
{
    double hsolver_error;  ///< solver error from diagonalization
    double scf_thr;        ///< charge density convergence threshold
    double scf_ene_thr;    ///< energy convergence threshold
    bool converged_u;      ///< whether DFT+U has converged
    bool ks_run;           ///< whether the current run is a KS calculation (PARAM.globalv.ks_run)
    double drho;            ///< charge density deviation (in/out)
    bool oscillate_esolver; ///< whether esolver oscillates (out)
    bool conv_esolver;      ///< whether esolver converged (out)
};

void chgmixing_ks(const int iter,
        UnitCell& ucell,
        elecstate::ElecState* pelec,
        Charge &chr,
        const ModulePW::PW_Basis& rhopw,
        Charge_Mixing* p_chgmix,
        ScfMixingCtx& ctx,
        const Input_para& inp);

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

    enum class Progress { PerTrial, SinceStart, Contracting };
    DirectDensity(const std::vector<double>& correction, Progress policy)
        : correction_(&correction), fit_start_(true), progress_(policy) {}

    void update(Charge& charge, Charge_Mixing& mixer, double residual)
    {
        const bool has_fit = correction_ && correction_->size() == static_cast<std::size_t>(charge.nrxx);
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
                for (int i = 0; i < charge.nrxx; ++i) { charge.rho[0][i] += (*correction_)[i]; }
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
    bool permits_acceptance() const { return !proposal_; }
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

void chgmixing_ks_trial(const int iter,
        UnitCell& ucell,
        elecstate::ElecState* pelec,
        Charge &chr,
        const ModulePW::PW_Basis& rhopw,
        Charge_Mixing* p_chgmix,
        ScfMixingCtx& ctx,
        const Input_para& inp,
        DirectDensity* direct);

void chgmixing_ks_pw(const int iter,
        Charge_Mixing* p_chgmix,
        Plus_U_Base& dftu,
        const bool mag_converged, ///< whether DeltaSpin magnetization converged; pass true when sc_mag_switch is off
        const Input_para& inp); // input parameters

void chgmixing_ks_lcao(const int iter, // scf iteration number
        Charge_Mixing* p_chgmix, // charge mixing class
        Plus_U_Base& dftu,
        const int nnr, // dimension of density matrix
        const Input_para& inp); // input parameters

}


#endif
