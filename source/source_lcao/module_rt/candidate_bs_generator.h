#ifndef ABACUS_CANDIDATE_BS_GENERATOR_H
#define ABACUS_CANDIDATE_BS_GENERATOR_H

#include "metric_root_jet.h"
#include "physical_generator_jet.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <array>
#include <complex>
#include <cstddef>
#include <vector>

namespace hamilt
{
template <typename T> class HContainer;
struct ShgFieldCacheSnapshot;
}
class Parallel_Orbitals;

namespace module_rt
{
struct CandidateBsFrame
{
    ModuleBase::Vector3<double> k_direct{0.0, 0.0, 0.0};
    ModuleBase::Matrix3 lattice;
    double lattice_scale = 0.0;
    double evaluation_time_ha = 0.0; // explicit caller time tag, not inferred.
    // Actual candidate evaluation time, not an arithmetic endpoint A average.
    // All fields/time derivatives use Hartree atomic units, A_dot=-E.
    ModuleBase::Vector3<double> vector_potential{0.0, 0.0, 0.0};
    ModuleBase::Vector3<double> electric_field{0.0, 0.0, 0.0};
    ModuleBase::Vector3<double> field_first{0.0, 0.0, 0.0};
    ModuleBase::Vector3<double> field_second{0.0, 0.0, 0.0};
    int local_rows = 0;
    int local_columns = 0;
    int hk_type = 1; // 0 row-major, 1 column-major, contiguous native local data.
};

struct CandidateBsNativeJet
{
    std::array<std::vector<std::complex<double>>, 3> hamiltonian_ha;
    std::array<std::vector<std::complex<double>>, 4> overlap;
    CandidateBsFrame frame; // retains actual t/A/E and native layout metadata.
    const Parallel_Orbitals* layout_owner = nullptr; // borrowed, must outlive use.
    std::size_t field_cache_generation = 0;
};

// Pure local native-R assembler; no density evaluation, history or collective.
// Caller MUST establish an actual synchronous Href/rho_ref pair before entry
// (fresh production HR construction with frozen/crosschecked potential/rho),
// and preserve that captured reference through the Hxc response evaluation.
// This API cannot prove such provenance from raw matrices or arbitrary tokens.
// captured_hr_source is the actual source HR owner recorded by that capture;
// its match to the field observer is checked, including available/generation.
// Href may be an independent deep copy of that source. The field stamp must
// come from the cached HR connection actually consumed, not current global E.
//
// hxc_ry[0] is candidate-minus-reference Hxc; hxc_ry[1/2] are actual directional
// path derivatives in the same unshifted, native frame. Core is fixed. No
// accepted-history Hbar derivatives or phase-folded matrices may be supplied.
// D_j are native field-free bohr connection blocks on the Href topology/layout.
// Native SR may have strictly smaller support (nonlocal H can connect disjoint
// orbitals), but every SR block must occur in Href with the same local layout.
// Fold SR on its own support; never truncate Href or invent missing SR values.
// All sources must retain complete unmerged R maps; gamma_only is rejected.
// B0=.5(Href_Ry+deltaHxc0_Ry)+(E-Eref_actual).D;
// B1=.5Hxc1_Ry+E1.D, B2=.5Hxc2_Ry+E2.D. Full phase product rules give B[0..2]
// and fixed native SR gives S[0..3]. Owned local buffers; layout owner borrowed.
// double/complex Href/S/D and production double PBE Hxc blocks are supported.
template <typename T>
CandidateBsNativeJet candidate_bs_native_jet(
    const hamilt::HContainer<T>& reference_hr_ry,
    const hamilt::HContainer<T>& overlap_r,
    const std::array<const hamilt::HContainer<T>*, 3>& field_connection,
    const std::array<const hamilt::HContainer<double>*, 3>& hxc_ry,
    const void* captured_hr_source,
    const hamilt::ShgFieldCacheSnapshot& reference_field_cache,
    const CandidateBsFrame& frame);

// Joint-k overload: frames must be nonempty and differ only in k_direct.
// Assemble the common immutable native-R blocks once, then use the same
// folding kernels for each frame. Every result owns its matrices; no cache
// or source pointer is retained beyond the scalar ownership contract above.
template <typename T>
std::vector<CandidateBsNativeJet> candidate_bs_native_jet(
    const hamilt::HContainer<T>& reference_hr_ry,
    const hamilt::HContainer<T>& overlap_r,
    const std::array<const hamilt::HContainer<T>*, 3>& field_connection,
    const std::array<const hamilt::HContainer<double>*, 3>& hxc_ry,
    const void* captured_hr_source,
    const hamilt::ShgFieldCacheSnapshot& reference_field_cache,
    const std::vector<CandidateBsFrame>& frames);

struct CandidateBsNativeValue
{
    std::vector<std::complex<double>> hamiltonian_ha; // B0 only; no H1/H2.
    std::array<std::vector<std::complex<double>>, 4> overlap; // true clock geometry.
    CandidateBsFrame frame;
    const Parallel_Orbitals* layout_owner = nullptr;
    std::size_t field_cache_generation = 0;
};

// Same reference/cache/native-frame contract as the full jet, but only the
// actual candidate-minus-reference Hxc VALUE is requested. A private primal
// A/k fold computes B0; no artificial B1/B2 or zero response blocks are made.
// S0..3 depend only on actual clock geometry and may be reused by the caller.
template <typename T>
CandidateBsNativeValue candidate_bs_native_value(
    const hamilt::HContainer<T>& reference_hr_ry,
    const hamilt::HContainer<T>& overlap_r,
    const std::array<const hamilt::HContainer<T>*, 3>& field_connection,
    const hamilt::HContainer<double>& delta_hxc0_ry,
    const void* captured_hr_source,
    const hamilt::ShgFieldCacheSnapshot& reference_field_cache,
    const CandidateBsFrame& frame);

// Same joint-k frame/ownership contract as the jet overload, requesting only
// the actual Hxc value. True S0..3 are folded independently at every k.
template <typename T>
std::vector<CandidateBsNativeValue> candidate_bs_native_value(
    const hamilt::HContainer<T>& reference_hr_ry,
    const hamilt::HContainer<T>& overlap_r,
    const std::array<const hamilt::HContainer<T>*, 3>& field_connection,
    const hamilt::HContainer<double>& delta_hxc0_ry,
    const void* captured_hr_source,
    const hamilt::ShgFieldCacheSnapshot& reference_field_cache,
    const std::vector<CandidateBsFrame>& frames);

struct CandidatePhysicalValue
{
    std::vector<std::complex<double>> physical_value; // F0 only, owned.
    InverseMetricRootJet inverse_metric; // true U0..2 for affine C bootstrap.
    double compatibility_residual = 0.0;
    double antihermitian_residual = 0.0;
};

// Explicit globally gathered column-major B0, plus already computed clock
// geometry. Only R0/R1/R2/U0 are read; R3 is NOT requested or certified.
// F0=-i U0 B0 U0+R1 U0, with true R1 retained. No fake B1/B2 is passed to
// physical_generator_jet. Zeroth compatibility is Sdot+i(B0^dag-B0)=0,
// Sdot=R0R1+R1R0; denominator=max(1,||Sdot||F+2||B0||F). Anti-Hermitian
// residual divides by max(1,||F0||F). Finite scale, root SPD/inverse and all
// consumed geometry identities are checked. Sources/time remain caller contracts.
CandidatePhysicalValue candidate_physical_value(int basis_size,
    const std::vector<std::complex<double>>& global_hamiltonian0_ha,
    const MetricRootJet& metric, double tolerance);

struct CandidatePhysicalGenerator
{
    MetricRootJet metric;
    PhysicalGeneratorJet generator;
};

// Separate owner boundary: inputs are already gathered GLOBAL, column-major
// B0..2/S0..3, not native local shards. Future orchestrator must gather on all
// ranks before this root-only algebra. No PBE/Gint callback is invoked here.
// Raw vector sizes cannot distinguish a disguised square local shard; the
// explicit global-gather provenance is a caller contract, not inferred here.
CandidatePhysicalGenerator finish_candidate_physical_generator(
    int basis_size,
    const std::array<std::vector<std::complex<double>>, 3>& global_hamiltonian_ha,
    const std::array<std::vector<std::complex<double>>, 4>& global_overlap,
    const MetricRootJetSettings& metric_settings, double generator_tolerance);

// Fixed physical time: ONLY the density direction varies. Fold at frozen A,
// with no E/phase time derivative and the Ry->Ha factor exactly once.
std::vector<std::complex<double>> candidate_fixed_time_delta_b(
    const hamilt::HContainer<double>& delta_hxc_ry, const CandidateBsFrame& frame);

// Retains the caller's baseline F0 (including true Rdot*U), without
// reconstructing it. Returns
// owned deltaF=-i U deltaB U; no artificial R1=0 generator is constructed.
// Baseline and deltaB must belong to the same candidate/frame. This is only
// deltaF; the caller supplies F0*a+deltaF*Q to pt_affine_first for true Ja.
std::vector<std::complex<double>> candidate_fixed_time_delta_f(
    int basis_size, const CandidatePhysicalGenerator& baseline,
    const std::vector<std::complex<double>>& global_delta_b_ha,
    double tolerance);
}
#endif
