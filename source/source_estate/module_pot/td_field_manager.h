#ifndef TD_FIELD_MANAGER_H
#define TD_FIELD_MANAGER_H

#include "source_base/vector3.h"
#include "td_field.h"

#include <memory>
#include <string>
#include <vector>

struct Input_para;

namespace elecstate
{

/** @brief Direction-summed electric-field value and time derivatives. */
struct TDElectricFieldVectorJet
{
    ModuleBase::Vector3<double> value_ha;
    ModuleBase::Vector3<double> first_derivative_ha_per_au_time;
    ModuleBase::Vector3<double> second_derivative_ha_per_au_time2;
};

/**
 * @brief Own and advance all time-dependent electric fields in RT-TDDFT.
 *
 * The manager preserves per-occurrence values for output while also summing
 * fields that share a Cartesian direction. It is the single source of step,
 * electric-field, and vector-potential state for all spatial gauges.
 */
class TDFieldManager
{
  public:
    /** @brief Sample E at step*dt without integrating A (length gauge or initial state). */
    void prepare_sample(const int step);

    /** @brief Integrate [left_step*dt, (left_step+1)*dt] and sample E at sample_step*dt.
     * Repeating the same interval and sample is idempotent. Propagation A is the
     * endpoint average, not an exact midpoint sample.
     */
    void prepare_interval(const int left_step, const int sample_step);

    /** @brief LCAO arrival q: no integration at q=0, otherwise integrate [q-1,q].
     * Field activation uses arrival q, preserving the stable LCAO step contract.
     */
    void prepare_arrival(const int endpoint_step);

    /** @brief Supply file-based propagation samples before preparing any steps. */
    void set_A_samples(const std::vector<ModuleBase::Vector3<double>>& samples_ha);

    /** @brief Return integrated endpoints in Hartree units; unavailable for file-based propagation samples. */
    const ModuleBase::Vector3<double>& A_left_ha() const;
    const ModuleBase::Vector3<double>& A_right_ha() const;
    /** @brief Return the endpoint average or supplied file sample used for propagation, in Hartree units. */
    const ModuleBase::Vector3<double>& A_prop_ha() const;
    /** @brief Coefficient-state A: integrated endpoint, or legacy file-sample alias.
     * A file of stage samples cannot supply an independently resolved endpoint.
     */
    const ModuleBase::Vector3<double>& A_state_ha() const;

    /**
     * @brief Restore the electronic step and vector-potential state.
     *
     * @param file_dir Directory containing `Restart_td.txt`.
     */
    void read_restart(const std::string& file_dir);
    /** @brief Save three annotated data rows describing the interval state in Hartree units. */
    void write_restart(const std::string& file_dir) const;

    /** @brief Return the spatial-gauge selector supplied by `td_stype`. */
    int gauge() const;

    /** @brief Return the current zero-based electronic-step index. */
    int current_step() const;

    /** @brief Return the electronic time step in Hartree atomic time units. */
    double dt_ha() const;

    /** @brief Return the first reduced-coordinate cut of the length gauge. */
    double length_cut1() const;

    /** @brief Return the second reduced-coordinate cut of the length gauge. */
    double length_cut2() const;

    /** @brief Return whether the configured field is active at this step. */
    bool active() const;

    /** @brief Return all configured fields in input-occurrence order. */
    const std::vector<TDField>& fields() const;

    /** @brief Return per-occurrence field samples for the current step. */
    const std::vector<double>& field_vals_ha() const;

    /** @brief Return the direction-summed sampled electric field in Hartree atomic units. */
    const ModuleBase::Vector3<double>& efield_ha() const;

    /**
     * @brief Query the continuous-time field jet without changing manager state.
     *
     * This is a pure profile query, not a replacement for the manager's
     * arrival-step activation or integration rules. It succeeds for disabled
     * zero field, or for supported analytic profiles strictly inside the
     * physical window (start_step*dt, end_step*dt). File-based A samples,
     * unsupported or mixed profiles, and window boundaries are rejected. On
     * failure, @p jet is left unchanged. Time and derivatives use Hartree
     * atomic units.
     */
    bool electric_field_jet_at_time(double time_ha, TDElectricFieldVectorJet& jet) const;

    /**
     * @brief Estimate A at a physical time in the currently prepared interval.
     *
     * Anchors at the stored A_left and applies the existing Simpson rule to
     * the partial interval. This is a quadrature estimate, not an analytic A;
     * the anchor retains the accumulated integration error. The clock, sampled
     * fields, propagation A and restart state are not changed.
     *
     * Requires vector gauge, a prepared interval and a supported smooth field
     * strictly inside the physical activation window. Disabled fields give
     * the constant stored anchor. File-A samples, unsupported profiles and
     * invalid times/results are rejected, leaving @p potential_ha unchanged.
     */
    bool vector_potential_at_time(double time_ha, ModuleBase::Vector3<double>& potential_ha) const;

    /** @brief Query the actual currently prepared arrival interval, without advancing it.
     *
     * Vector gauges 1/2 only; time and derivatives are in Hartree atomic units.
     * Requires a successful prepare_arrival(q>0), not a legacy prepare_interval
     * or a file-A interval. The closed interval [(q-1)dt,qdt] is supported;
     * endpoint derivatives are sided from THIS interval. Activation follows
     * arrival q, exactly as the stored A integral, so tstart=1 includes [0,dt].
     * An inactive interval has zero E jets and constant A_left. Active profiles
     * must provide smooth analytic jets. Rejected calls leave output unchanged.
     * A is a partial-interval Simpson estimate anchored at stored A_left,
     * retaining accumulated quadrature error; A_prop stays the endpoint average.
     * Idempotent calls never replace the route that actually built an interval.
     */
    bool arrival_field_jet_at_time(double time_ha, TDElectricFieldVectorJet& jet) const;
    bool arrival_vector_potential_at_time(double time_ha, ModuleBase::Vector3<double>& potential_ha) const;

  private:
    TDFieldManager(bool enabled,
                   int gauge,
                   int start_step,
                   int end_step,
                   double dt,
                   double length_cut1,
                   double length_cut2,
                   std::vector<TDField> fields);

    bool enabled_;
    int gauge_;
    int start_step_;
    int end_step_;
    double dt_ha_;
    double length_cut1_;
    double length_cut2_;
    std::vector<TDField> fields_;
    int current_step_;
    bool active_;
    std::vector<double> field_vals_ha_;
    int interval_left_ = -1;
    bool interval_prepared_by_arrival_ = false;
    std::vector<ModuleBase::Vector3<double>> A_samples_ha_;
    ModuleBase::Vector3<double> A_left_ha_;
    ModuleBase::Vector3<double> A_right_ha_;
    ModuleBase::Vector3<double> A_prop_ha_;
    ModuleBase::Vector3<double> efield_ha_;
    void sample_field(const int step);
    void select_A_prop();
    void advance_interval(const int left_step, const int sample_step, const int activation_step,
                          bool prepared_by_arrival);
    bool profile_jet_at_time(double time_ha, TDElectricFieldVectorJet& jet) const;
    bool integrated_potential_at_time(double time_ha, ModuleBase::Vector3<double>& potential_ha) const;
    bool valid_arrival_time(double time_ha) const;

    friend std::shared_ptr<TDFieldManager> create_td_field_manager(const Input_para& input);
};

/**
 * @brief Build all field profiles and convert user input to propagation units.
 *
 * Parameters specific to a waveform are paired with `td_ttype` by occurrence,
 * while `td_vext_dire` is paired by the overall field index.
 *
 * @param input Validated ABACUS input parameters.
 * @return Shared manager used by the ESolver and time-dependent potential.
 */
std::shared_ptr<TDFieldManager> create_td_field_manager(const Input_para& input);

} // namespace elecstate

#endif
