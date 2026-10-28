#ifndef MODULE_RT_ACCEPTED_CURVATURE_HISTORY_H
#define MODULE_RT_ACCEPTED_CURVATURE_HISTORY_H

#include <complex>
#include <limits>
#include <memory>
#include <vector>

namespace hamilt
{
template <typename T> class HContainer;
}

namespace module_rt
{
struct CurvatureHistoryStamp
{
    int electronic_step = -1;
    unsigned long long source_version = 0;
    unsigned long long frame_epoch = 0;
    double time = 0.0;
    double timestep = 0.0;
    // Caller-owned stable identity: units, geometry/basis, MPI layout and spin.
    std::vector<int> identity;
};

struct CurvatureAcceptance
{
    bool physical_scf_converged = false;
    double h_closure_residual = 0.0;
    double h_closure_limit = 0.0;
    double h_error_bound = 0.0;
    double h_error_budget = 0.0;
};

enum class CurvatureEvidenceKind
{
    provided_bound,
    measured_exploratory
};

// Independent output-density H closure is a measured residual, not an error
// bound on the converged endpoint. The association identifies the accepted
// output of one physical SCF iteration in the same units/norm as closure_limit.
struct MeasuredCurvatureAcceptance
{
    bool physical_scf_converged = false;
    bool independent_output_h_measured = false;
    int electronic_step = -1;
    int scf_iteration = 0;
    unsigned long long source_version = 0;
    double h_closure_residual = std::numeric_limits<double>::quiet_NaN();
    double h_closure_limit = std::numeric_limits<double>::quiet_NaN();
};

// Exploratory complex-HR history owner. Three accepted snapshots only;
// current SCF trial is never stored here. Caller must establish physical
// closure/error evidence; metadata checks cannot prove those measurements.
// No runtime caller, implicit reset, MPI collective or serialized restart.
class AcceptedCurvatureHistory
{
  public:
    void append(const std::vector<const hamilt::HContainer<std::complex<double>>*>& hamiltonians,
        const hamilt::HContainer<std::complex<double>>& overlap,
        const CurvatureHistoryStamp& stamp, const CurvatureAcceptance& acceptance);
    void append_measured(const std::vector<const hamilt::HContainer<std::complex<double>>*>& hamiltonians,
        const hamilt::HContainer<std::complex<double>>& overlap,
        const CurvatureHistoryStamp& stamp, const MeasuredCurvatureAcceptance& acceptance);
    void reset();
    std::size_t size() const;
    // Number of spin-channel H blocks in the accepted snapshots. All nodes
    // are required to carry the same count by append().
    std::size_t hamiltonian_count() const;
    void validate_spin(std::size_t spin) const;
    CurvatureHistoryStamp stamp(std::size_t age) const;
    CurvatureEvidenceKind evidence_kind(std::size_t age) const;
    // Accessors reject the other evidence kind; measured residuals must never
    // escape through the legacy h_error_bound member.
    CurvatureAcceptance acceptance(std::size_t age) const;
    MeasuredCurvatureAcceptance measured_acceptance(std::size_t age) const;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> copy_hamiltonian(
        std::size_t age, std::size_t spin) const;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> copy_overlap(std::size_t age) const;

  private:
    struct Snapshot
    {
        CurvatureHistoryStamp stamp;
        CurvatureEvidenceKind evidence_kind = CurvatureEvidenceKind::provided_bound;
        CurvatureAcceptance acceptance;
        MeasuredCurvatureAcceptance measured_acceptance;
        std::vector<std::shared_ptr<const hamilt::HContainer<std::complex<double>>>> hamiltonians;
        std::shared_ptr<const hamilt::HContainer<std::complex<double>>> overlap;
    };
    void append_snapshot(const std::vector<const hamilt::HContainer<std::complex<double>>*>& hamiltonians,
        const hamilt::HContainer<std::complex<double>>& overlap, Snapshot next);
    std::vector<Snapshot> accepted_;
};
}

#endif
