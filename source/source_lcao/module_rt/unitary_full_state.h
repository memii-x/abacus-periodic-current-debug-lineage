#ifndef MODULE_RT_UNITARY_FULL_STATE_H
#define MODULE_RT_UNITARY_FULL_STATE_H

#include "source_cell/klist.h"
#include "source_base/matrix.h"
#include "source_psi/psi.h"
#include <memory>
#include <complex>
#include <vector>
#include <iosfwd>

class Parallel_2D;
struct Input_para;
namespace ModuleSymmetry { class Symmetry_rotation_k; struct ShgSewingSnapshot; }

namespace ModuleRT
{
enum class UnitaryStateLayer { Trial, Accepted };

enum class BerryOccupationKind
{
    ExactInsulator,
    LeadingBandManifold,
    UnsupportedInput
};

struct BerryOccupationDescriptor
{
    BerryOccupationKind kind = BerryOccupationKind::UnsupportedInput;
    int occupied_bands = 0;
    const char* reason = "invalid Berry occupation metadata";

    bool supported() const { return kind != BerryOccupationKind::UnsupportedInput; }
};

// Null means the connected basic consumer chain can be exercised. This is
// an implementation support check, not material accuracy/speed acceptance.
const char* unitary_consumer_rejection(const Input_para& input, bool exact_exchange);

// Existing insulating Berry determinant consumes the same leading occupied
// bands at every k/spin. K weights already include ABACUS spin degeneracy.
bool valid_insulating_berry_weights(const ModuleBase::matrix& weights,
    const std::vector<double>& k_weights, double electrons, int nspin, double tolerance);

// Classify the occupation metadata needed by a determinant Berry consumer.
// Smearing is diagnostic only for the leading-band Berry determinant.
// This descriptor never changes the weights used for propagation or density.
BerryOccupationDescriptor classify_berry_occupations(const ModuleBase::matrix& weights,
    const std::vector<double>& k_weights, double electrons, int nspin, double tolerance);

// Reject a terminal unaccepted trial before updating chronological history.
void require_unitary_scf_progress(bool converged, bool oscillating,
    int iteration, int maximum_iterations, const Parallel_2D& layout);

// EXX may finish an inner SCF and reset its counter for another outer loop.
// Such a transition is not acceptance of a chronological RT endpoint.
bool unitary_exx_outer_restart(bool exact_exchange, int completed_iteration,
    int next_iteration, bool converged, int maximum_iterations, const Parallel_2D& layout);

struct UnitaryStateIdentity
{
    UnitaryStateLayer layer = UnitaryStateLayer::Trial;
    int electronic_step = 0;
    int scf_iteration = 0;
    unsigned long long source_version = 0;
    std::size_t sewing_generation = 0;
    double time = 0.0; // physical time in fs
    ModuleBase::Vector3<double> a_ha; // atomic units, existing A_state_ha convention
};

// Same frozen occupation/source guard for owning and streamed restoration.
// This validates existing weights only; it never applies a normalization.
void validate_unitary_density_source(const ModuleBase::matrix& weights,
    const UnitaryStateIdentity& identity, int representatives, int channels,
    int bands, std::size_t sewing_generation, const Parallel_2D& layout);

// Caches validated weight values, never a time-layer acceptance decision.
// One instance belongs to one solver/communicator lifetime.
class UnitaryDensitySourceValidator
{
public:
    void validate(const ModuleBase::matrix& weights,
        const UnitaryStateIdentity& identity, int representatives, int channels,
        int bands, std::size_t sewing_generation, const Parallel_2D& layout);
private:
    std::vector<double> weights_;
};

class UnitaryFullState
{
public:
    const UnitaryStateIdentity& identity() const { return identity_; }
    const std::vector<std::vector<std::complex<double>>>& coefficients() const { return coefficients_; }
    const std::vector<std::vector<std::complex<double>>>& dmk() const { return dmk_; }
    const ModuleBase::matrix& weights() const { return weights_; }
    const std::vector<ModuleBase::Vector3<double>>& full_points() const { return full_points_; }
    const std::vector<int>& coefficient_layout_key() const { return coefficient_layout_key_; }
    const std::vector<int>& ao_layout_key() const { return ao_layout_key_; }
    std::size_t restored_dm_gemm_calls() const { return restored_dm_gemm_calls_; }
    std::size_t restored_wfc_gemm_calls() const { return restored_wfc_gemm_calls_; }
    void require_accepted() const;

private:
    UnitaryFullState() = default;
    template <typename TR> friend class UnitaryDmrWorkspace;
    void set_restored_metadata(const UnitaryStateIdentity& identity,
        const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout,
        const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& representative_weights);
    UnitaryStateIdentity identity_;
    std::vector<std::vector<std::complex<double>>> coefficients_;
    std::vector<std::vector<std::complex<double>>> dmk_;
    ModuleBase::matrix weights_;
    std::vector<ModuleBase::Vector3<double>> full_points_;
    std::vector<int> coefficient_layout_key_;
    std::vector<int> ao_layout_key_;
    std::size_t restored_dm_gemm_calls_ = 0;
    std::size_t restored_wfc_gemm_calls_ = 0;
    friend UnitaryFullState restore_unitary_state_impl(
        const ModuleSymmetry::Symmetry_rotation_k&, const K_Vectors&,
        const K_Vectors::UnitaryStarMap&, const ModuleBase::matrix&,
        const std::vector<std::vector<std::complex<double>>>&,
        const std::vector<std::vector<std::complex<double>>>&,
        const UnitaryStateIdentity&, const Parallel_2D&, const Parallel_2D&,
        const ModuleSymmetry::ShgSewingSnapshot*, bool);
    friend UnitaryFullState restore_identity_full_state(
        const K_Vectors&, const K_Vectors::UnitaryStarMap&, const ModuleBase::matrix&,
        std::vector<std::vector<std::complex<double>>>,
        const std::vector<std::vector<std::complex<double>>>&,
        const UnitaryStateIdentity&, const Parallel_2D&, const Parallel_2D&);
};

// True only for a full-BZ map whose every point is its own representative and
// whose sewing operation is the identity.  This is the safe fast-path
// predicate for full-k fixed-frame references; reduced stars must not use it.
bool is_identity_full_bz_map(const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping);

// Read-only view shared by Berry and future k-string consumers. The owner of
// the state, grid, and Psi remains the ESolver accepted-endpoint cache.
struct AcceptedFullStateView
{
    const UnitaryFullState* state = nullptr;
    const K_Vectors* grid = nullptr;
    const psi::Psi<std::complex<double>>* psi = nullptr;
    BerryOccupationDescriptor occupation;

    bool valid() const
    {
        return state != nullptr && grid != nullptr && psi != nullptr && occupation.supported();
    }
};

AcceptedFullStateView make_accepted_full_state_view(const UnitaryFullState& state,
    const K_Vectors& grid, const psi::Psi<std::complex<double>>& psi,
    double electrons, int nspin, double tolerance);

// Caller must have verified field/center conditions for static sewing and
// provide DMK from the same frozen occupations and propagated source as WFC.
// A/time are state identity, not a replacement for time-dependent sewing.
UnitaryFullState restore_static_unitary_state(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& representative_weights,
    const std::vector<std::vector<std::complex<double>>>& representative_coefficients,
    const std::vector<std::vector<std::complex<double>>>& representative_dmk,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout);

// Same owning state and consumers, with finite-A sewing in the endpoint frame.
UnitaryFullState restore_shg_unitary_state(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& representative_weights,
    const std::vector<std::vector<std::complex<double>>>& representative_coefficients,
    const std::vector<std::vector<std::complex<double>>>& representative_dmk,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout, const ModuleSymmetry::ShgSewingSnapshot& snapshot);

UnitaryFullState restore_shg_unitary_state(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& representative_weights,
    const std::vector<std::vector<std::complex<double>>>& representative_coefficients,
    const std::vector<std::vector<std::complex<double>>>& representative_dmk,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout, const ModuleSymmetry::ShgSewingSnapshot& snapshot,
    bool include_coefficients);

// Build the same owning state for an identity full-BZ map without constructing
// per-k AO sewing matrices or issuing dense restoration GEMMs.
// Coefficients are accepted by value so a temporary packing buffer can transfer
// its storage. Lvalue callers retain copy semantics; live DMK is always copied.
UnitaryFullState restore_identity_full_state(
    const K_Vectors& representatives, const K_Vectors::UnitaryStarMap& mapping,
    const ModuleBase::matrix& full_weights,
    std::vector<std::vector<std::complex<double>>> full_coefficients,
    const std::vector<std::vector<std::complex<double>>>& full_dmk,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout);

// Owning CPU Psi in the existing AO-row / band-column LCAO convention.
std::unique_ptr<psi::Psi<std::complex<double>>> make_unitary_psi(
    const UnitaryFullState& state, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout);

std::vector<std::vector<std::complex<double>>> pack_unitary_psi(
    psi::Psi<std::complex<double>>& source, int nks,
    const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout);

std::unique_ptr<psi::Psi<std::complex<double>>> restore_shg_accepted_psi(
    const UnitaryFullState& state, const ModuleSymmetry::Symmetry_rotation_k& sewing,
    const K_Vectors& representatives, const K_Vectors::UnitaryStarMap& mapping,
    psi::Psi<std::complex<double>>& accepted_representatives,
    const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout,
    const ModuleSymmetry::ShgSewingSnapshot& snapshot);

// Rank-local binary audit: explicit global index maps, no MPI gather and no
// mutation of owners/cursors. Reassemble off-line, never assume BLACS rank order.
void write_unitary_state_snapshot(std::ostream& output, const UnitaryFullState& state,
    const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout,
    const std::vector<std::vector<std::complex<double>>>& hamiltonian,
    const std::vector<std::vector<std::complex<double>>>& overlap);
void write_unitary_edmk_snapshot(std::ostream& output, const UnitaryFullState& state,
    const Parallel_2D& ao_layout, const std::vector<const std::complex<double>*>& energy_density);
}
#endif
