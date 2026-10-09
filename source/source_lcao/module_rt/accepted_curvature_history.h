#ifndef MODULE_RT_ACCEPTED_CURVATURE_HISTORY_H
#define MODULE_RT_ACCEPTED_CURVATURE_HISTORY_H

#include <complex>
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
    void reset();
    std::size_t size() const;
    // Number of spin-channel H blocks in the accepted snapshots. All nodes
    // are required to carry the same count by append().
    std::size_t hamiltonian_count() const;
    void validate_spin(std::size_t spin) const;
    CurvatureHistoryStamp stamp(std::size_t age) const;
    CurvatureAcceptance acceptance(std::size_t age) const;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> copy_hamiltonian(
        std::size_t age, std::size_t spin) const;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> copy_overlap(std::size_t age) const;

  private:
    struct Snapshot
    {
        CurvatureHistoryStamp stamp;
        CurvatureAcceptance acceptance;
        std::vector<std::shared_ptr<const hamilt::HContainer<std::complex<double>>>> hamiltonians;
        std::shared_ptr<const hamilt::HContainer<std::complex<double>>> overlap;
    };
    std::vector<Snapshot> accepted_;
};
}

#endif
