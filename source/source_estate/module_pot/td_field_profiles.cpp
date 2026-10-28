#include "td_field_profiles.h"

#include "source_base/constants.h"

#include <cmath>
#include <limits>

namespace elecstate
{

namespace
{

bool signed_exponential(const double log_magnitude, const double sign, double& result)
{
    if (std::isnan(log_magnitude) || log_magnitude > std::log(std::numeric_limits<double>::max()))
    {
        return false;
    }
    result = sign * std::exp(log_magnitude);
    return std::isfinite(result);
}

} // namespace

TDErfProfile::TDErfProfile(const double rate, const double center, const double amplitude)
    : rate_(rate), center_(center), amplitude_(amplitude), left_tail_(0.5 * std::erfc(rate * center))
{
}

double TDErfProfile::electric_field(const TDFieldSample& sample) const
{
    const double raw = 0.5 * std::erfc(rate_ * (center_ - sample.time));
    return amplitude_ * (raw - left_tail_) / (1.0 - left_tail_);
}

bool TDErfProfile::electric_field_jet(const TDFieldSample& sample, TDElectricFieldJet& jet) const
{
    if (!std::isfinite(rate_) || rate_ <= 0.0 || !std::isfinite(center_) || center_ < 0.0
        || !std::isfinite(amplitude_) || !std::isfinite(sample.time))
    {
        return false;
    }

    const double normalization = 1.0 - left_tail_;
    if (!std::isfinite(normalization) || normalization <= 0.0)
    {
        return false;
    }

    TDElectricFieldJet candidate;
    candidate.value_ha = electric_field(sample);
    if (!std::isfinite(candidate.value_ha))
    {
        return false;
    }

    const double time_from_center = sample.time - center_;
    if (!std::isfinite(time_from_center))
    {
        return false;
    }
    const double x = rate_ * time_from_center;
    if (!std::isfinite(x))
    {
        return false;
    }
    if (amplitude_ == 0.0)
    {
        candidate.first_derivative_ha_per_au_time = 0.0;
        candidate.second_derivative_ha_per_au_time2 = 0.0;
        jet = candidate;
        return true;
    }

    const double log_normalization = 0.5 * std::log(ModuleBase::PI) + std::log(normalization);
    const double x_squared = x * x;
    const double first_log_magnitude = std::log(std::abs(amplitude_)) + std::log(std::abs(rate_))
        - log_normalization - x_squared;
    const double first_sign = std::signbit(amplitude_) != std::signbit(rate_) ? -1.0 : 1.0;
    if (!signed_exponential(first_log_magnitude, first_sign, candidate.first_derivative_ha_per_au_time))
    {
        return false;
    }

    if (time_from_center == 0.0)
    {
        candidate.second_derivative_ha_per_au_time2 = 0.0;
    }
    else
    {
        const double second_log_magnitude = std::log(2.0) + std::log(std::abs(amplitude_))
            + 3.0 * std::log(rate_) + std::log(std::abs(time_from_center)) - log_normalization - x_squared;
        const double second_sign = std::signbit(amplitude_) == std::signbit(time_from_center) ? -1.0 : 1.0;
        if (!signed_exponential(second_log_magnitude, second_sign, candidate.second_derivative_ha_per_au_time2))
        {
            return false;
        }
    }

    jet = candidate;
    return true;
}

TDGaussianProfile::TDGaussianProfile(const double omega,
                                     const double phase,
                                     const double sigma,
                                     const double center_step,
                                     const double amplitude,
                                     const double dt)
    : omega_(omega), phase_(phase), sigma_(sigma), center_step_(center_step), amplitude_(amplitude), dt_(dt)
{
}

double TDGaussianProfile::electric_field(const TDFieldSample& sample) const
{
    const double relative_time = (sample.step_position() - center_step_) * dt_;
    return std::cos(omega_ * relative_time + phase_) * std::exp(-0.5 * relative_time * relative_time / (sigma_ * sigma_)) * amplitude_;
}

TDTrapezoidProfile::TDTrapezoidProfile(const double omega,
                                       const double phase,
                                       const double rise_end_step,
                                       const double plateau_end_step,
                                       const double fall_end_step,
                                       const double amplitude)
    : omega_(omega), phase_(phase), rise_end_step_(rise_end_step), plateau_end_step_(plateau_end_step), fall_end_step_(fall_end_step),
      amplitude_(amplitude)
{
}

double TDTrapezoidProfile::electric_field(const TDFieldSample& sample) const
{
    double envelope = 0.0;
    // Segment selection follows the electronic step, while step_position()
    // resolves the Simpson nodes used inside a selected linear segment.
    if (sample.electronic_step < rise_end_step_)
    {
        envelope = sample.step_position() / rise_end_step_;
    }
    else if (sample.electronic_step < plateau_end_step_)
    {
        envelope = 1.0;
    }
    else if (sample.electronic_step < fall_end_step_)
    {
        envelope = (fall_end_step_ - sample.step_position()) / (fall_end_step_ - plateau_end_step_);
    }
    return envelope * amplitude_ * std::cos(omega_ * sample.time + phase_);
}

TDTrigonometricProfile::TDTrigonometricProfile(const double omega1,
                                               const double omega2,
                                               const double phase1,
                                               const double phase2,
                                               const double amplitude)
    : omega1_(omega1), omega2_(omega2), phase1_(phase1), phase2_(phase2), amplitude_(amplitude)
{
}

double TDTrigonometricProfile::electric_field(const TDFieldSample& sample) const
{
    const double envelope = std::sin(omega2_ * sample.time + phase2_);
    return amplitude_ * std::cos(omega1_ * sample.time + phase1_) * envelope * envelope;
}

TDHeavisideProfile::TDHeavisideProfile(const double switch_step, const double amplitude) : switch_step_(switch_step), amplitude_(amplitude)
{
}

double TDHeavisideProfile::electric_field(const TDFieldSample& sample) const
{
    return sample.electronic_step < switch_step_ ? amplitude_ : 0.0;
}

TDSupersineProfile::TDSupersineProfile(const double omega,
                                       const double phase,
                                       const double sigma,
                                       const int start_step,
                                       const int end_step,
                                       const double amplitude,
                                       const double dt)
    : omega_(omega), phase_(phase), sigma_(sigma), start_step_(start_step), end_step_(end_step), amplitude_(amplitude), dt_(dt)
{
}

double TDSupersineProfile::electric_field(const TDFieldSample& sample) const
{
    // Integer substep coordinates make both pulse boundaries exactly zero and
    // avoid floating-point comparisons of independently constructed times.
    const long long start_substep = static_cast<long long>(start_step_) * sample.subdivisions;
    const long long end_substep = static_cast<long long>(end_step_) * sample.subdivisions;
    const long long sample_substep = static_cast<long long>(sample.electronic_step) * sample.subdivisions + sample.simpson_node;
    const long long local_substep = sample_substep - start_substep;
    const long long duration_substeps = end_substep - start_substep;
    const double duration = (end_step_ - start_step_) * dt_;

    double envelope = 0.0;
    double envelope_derivative = 0.0;
    if (local_substep > 0 && local_substep < duration_substeps)
    {
        const double x = static_cast<double>(local_substep) / duration_substeps;
        const double center_offset = x - 0.5;
        if (std::abs(center_offset) <= 1.0e-14)
        {
            // Symmetry fixes the envelope and its derivative at pulse center.
            envelope = 1.0;
        }
        else
        {
            const double sine = std::sin(ModuleBase::PI * x);
            const double log_sine = std::log(sine);
            const double absolute_offset = std::abs(center_offset);
            // Evaluate the variable-power envelope in logarithmic form for
            // better behavior near the compact-support boundaries.
            envelope = std::exp(ModuleBase::PI * absolute_offset * log_sine / sigma_);
            if (envelope > 0.0)
            {
                // Differentiate log(envelope) first, then use f' = f (log f)'.
                const double logarithmic_derivative
                    = ModuleBase::PI * std::copysign(1.0, center_offset) * log_sine / sigma_
                      + ModuleBase::PI * ModuleBase::PI * absolute_offset * std::cos(ModuleBase::PI * x) / (sigma_ * sine);
                envelope_derivative = envelope * logarithmic_derivative / duration;
            }
        }
    }

    const double time_from_center = (static_cast<double>(local_substep) / sample.subdivisions - 0.5 * (end_step_ - start_step_)) * dt_;
    const double carrier_phase = omega_ * time_from_center + phase_;
    // The derivative term is required so that this field is exactly -dA/dt
    // for the analytic compact-support supersine vector potential.
    return amplitude_ * (envelope * std::cos(carrier_phase) + envelope_derivative * std::sin(carrier_phase) / omega_);
}

} // namespace elecstate
