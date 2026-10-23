#ifndef MODULE_RT_FIXED_SEWING_FRAME_H
#define MODULE_RT_FIXED_SEWING_FRAME_H

#include <complex>
#include <vector>

class UnitCell;
class Parallel_2D;
namespace ModuleBase { template <typename T> class Vector3; }

namespace module_rt
{
// Both reduced and fixed-full RT paths own an explicitly restored density.
// Full-crystal density averaging is reserved for the legacy (false,false) path.
bool uses_restored_rt_density(bool kpoint_symmetry, bool fixed_sewing_frame);

struct SewingOperatorResidual
{
    double overlap_max = 0.0;
    double overlap_frobenius = 0.0;
    double overlap_relative = 0.0;
    double overlap_reference_frobenius = 0.0;
    double generator_max = 0.0;
    double generator_frobenius = 0.0;
    double generator_relative = 0.0;
    double generator_reference_frobenius = 0.0;
    double unitary_max = 0.0;
};

// Read-only diagnostic, not a projector or a runtime acceptance threshold.
// All inputs are independently supplied column-major AO tiles on one layout.
// C_member=M^dagger C_rep; check S_rep=M S_member M^dagger and
// H_rep=M H_member M^dagger+S_rep K_Ry, K_Ry=2i dot(M) M^dagger.
// K may be a full, noncommuting matrix. No occupation/star scaling is applied.
// Call collectively on layout.comm(); every rank rejects any invalid tile.
SewingOperatorResidual measure_sewing_operator_covariance(
    const std::vector<std::complex<double>>& representative_h,
    const std::vector<std::complex<double>>& representative_s,
    const std::vector<std::complex<double>>& member_h,
    const std::vector<std::complex<double>>& member_s,
    const std::vector<std::complex<double>>& sewing,
    const std::vector<std::complex<double>>& connection_ry,
    const Parallel_2D& layout);

// Runtime support gate, separate from the mathematical phase constructor.
bool fixed_sewing_atoms_are_frozen(const UnitCell& cell);

// Center-phase sewing has K_Ry=V-M V M^dagger, V=2 E_Ha dot tau.
// This is diagonal even when the AO angular rotation is not diagonal.
// Returns an owning local column-major tile; no global state or field sampling.
std::vector<std::complex<double>> make_center_sewing_connection(
    const UnitCell& cell, const Parallel_2D& layout, int nspin, int operation,
    const ModuleBase::Vector3<double>& e_cartesian_ha);

// Global AO-indexed values for one immutable electronic step. Both old/new
// physical H/S must already be folded at propagation_phases' common A.
struct FixedSewingStep
{
    std::vector<std::complex<double>> initial_phases;
    std::vector<std::complex<double>> propagation_phases;
    std::vector<std::complex<double>> endpoint_phases;
    std::vector<double> connection_ry;
    std::vector<double> history_connection_ry;
};

// AO ordering is atom.stapos_wf + center*nw + orbital (nspin 1/2).
// Positions are fractional; A is Cartesian inverse bohr and E is Hartree.
FixedSewingStep make_fixed_sewing_step(const UnitCell& cell, int basis_size,
    int nspin, const ModuleBase::Vector3<double>& initial_a_ha,
    const ModuleBase::Vector3<double>& propagation_a_ha,
    const ModuleBase::Vector3<double>& endpoint_a_ha,
    const ModuleBase::Vector3<double>& propagation_e_ha,
    const ModuleBase::Vector3<double>& historical_e_ha);

// Local column-major tiles. The caller maps AO indices through its BLACS
// descriptor, never through MPI ranks. D_j=exp(i A_cart dot tau_j_cart).
// The connection is V_j=E_Ry dot tau_j_cart, with dot(A_Ha)=-E_Ha.
// Padding beyond the logical tile is preserved. Validation precedes mutation.
void fixed_sewing_frame_operators(
    const std::vector<std::complex<double>>& row_phases,
    const std::vector<std::complex<double>>& column_phases,
    const std::vector<double>& column_connection_ry,
    std::vector<std::complex<double>>& hamiltonian,
    std::vector<std::complex<double>>& overlap);

enum class SewingFrameDirection { ToFixed, ToPhysical };

// Y=D^dagger C (ToFixed), C=D Y (ToPhysical). Only local coefficient
// columns are touched; empty row/column tiles are valid.
void fixed_sewing_frame_coefficients(
    const std::vector<std::complex<double>>& row_phases,
    int local_band_count,
    SewingFrameDirection direction,
    std::vector<std::complex<double>>& coefficients);
}

#endif
