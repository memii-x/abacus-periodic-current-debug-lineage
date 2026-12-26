#ifndef ABACUS_HG_SYMMETRY_H
#define ABACUS_HG_SYMMETRY_H

#include "source_base/vector3.h"
#include "source_cell/module_symmetry/static_magnetic_plan.h"
#include "source_cell/module_symmetry/symm_rot_spin.h"

#include <array>
#include <complex>
#include <functional>
#include <string>
#include <vector>

class Charge;
class K_Vectors;
class UnitCell;

namespace ModuleBase
{
class ComplexMatrix;
}

namespace hg_fft
{
struct FieldMesh;
}

namespace hg_sym
{
using Z = std::complex<double>;

/// Atom-diagonal block of a k-space AO sewing operator mapping source_atom -> target_atom.
/// Stores a column-major dense (nw_atom * npol) x (nw_atom * npol) matrix combining
/// real-spherical-harmonic rotation T_l, spinor SU(2) / TRS (i*sigma_y when antiunitary
/// and npol == 2), and Bloch return-lattice phase exp(-i * 2*pi * k_target . R_ret).
struct AtomSewingBlock
{
    int source_atom = -1;
    int target_atom = -1;
    int atom_offset_src = 0;
    int atom_offset_dst = 0;
    int nw_atom = 0;
    int npol = 1;
    std::vector<Z> data;
};

/// Atom-block-sparse AO sewing transform mapping C(k_src) -> C(k_dst):
///   unitary:     C_dst = M * C_src
///   antiunitary: C_dst = M * conj(C_src)
struct BlockSewingOp
{
    int operation_index = 0;
    bool antiunitary = false;
    bool is_identity = false;
    int basis_size = 0;
    int npol = 1;
    std::vector<AtomSewingBlock> blocks;
};

/// Configuration for building the static HG magnetic/k-point symmetry plan.
struct BuildOptions
{
    int nspin = 1;
    bool symmetry_enabled = true;
    // First-order Taylor AO Wilson links (unkOverlap_lcao order 1) expand exp(-i q.(r - tau_row))
    // asymmetrically around the row atom, so string-reversing / antiunitary ops break B covariance
    // at O((qR)^2). Restricting to forward-string unitary ops preserves exact discrete B covariance.
    bool require_forward_unitary_strings = false;
    std::array<int, 3> fft = {{1, 1, 1}};
    ModuleBase::Vector3<double> electric_field;
    double tolerance = 1.0e-7;
};

/// Validated static HG symmetry reduction data for k-points, Wilson strings, and charge density.
struct StaticHgSymmetry
{
    int spatial_points = 0;
    int nspin = 1;
    int npol = 1;
    ModuleSymmetry::StaticMagneticPlan plan;
    std::vector<int> rep_k;
    std::vector<int> k_to_rep_idx;
    std::vector<int> k_multiplicity;
    std::vector<BlockSewingOp> k_sewing;
    std::vector<std::vector<BlockSewingOp>> rep_little_group;
    std::vector<int> rep_strings;
    std::vector<int> string_multiplicity;
    std::vector<int> validated_unitary_ops;
    bool active = false;
    std::string fallback_reason;
    // Lazily populated on rank 0 for fast O(N_fft) scalar/collinear charge symmetrization.
    mutable std::array<int, 3> cached_fft = {{0, 0, 0}};
    mutable std::vector<int> cached_orbit_offsets;
    mutable std::vector<int> cached_orbit_members;
};

/// Callback fetching full (replicated) column-major H (n*n), S (n*n), and occupied C (n*occ[spin])
/// for spin channel `spin` and full spatial k-point `k_sp`.
using FetchKMatrices = std::function<void(int spin, int k_sp, Z* h_out, Z* s_out, Z* c_occ_out)>;

/// Optional callback validating an operation on additional discrete operators (e.g. Wilson links).
using ExtraOpValidator = std::function<bool(const ModuleSymmetry::StaticMagneticMap& map,
                                            const std::vector<BlockSewingOp>& k_ops)>;

/// Build an atom-block-sparse AO sewing operator for one magnetic operation at target k-point.
BlockSewingOp build_block_sewing_op(const UnitCell& cell,
                                    int npol,
                                    int operation_index,
                                    const ModuleSymmetry::StaticMagneticMap& map,
                                    const std::vector<ModuleBase::ComplexMatrix>& rotmat_slm,
                                    const ModuleSymmetry::SpinRotation::Su2& spin_matrix,
                                    const ModuleBase::Vector3<double>& k_target_direct);

/// Build an identity BlockSewingOp of dimension `basis_size` (with `npol` spinor components).
BlockSewingOp make_identity_sewing_op(int basis_size, int npol);

/// Apply block-sparse sewing transform to column-major orbitals C_src (n x ncols) -> C_dst (n x ncols):
///   unitary:     C_dst = M * C_src
///   antiunitary: C_dst = M * conj(C_src)
void apply_orbitals(const BlockSewingOp& op, int n, int ncols, const Z* c_src, Z* c_dst);

/// Chain-rule adjoint accumulation for real-valued functional F(C_dst) with Wirtinger gradient
/// G_dst = dF / dC_dst^* (so delta F = 2 Re <G_dst, delta C_dst>):
///   unitary:     G_rep_accum += scale * (M^dagger * G_dst)
///   antiunitary: G_rep_accum += scale * conj(M^dagger * G_dst) = scale * (M^T * conj(G_dst))
void apply_adjoint_accumulate(const BlockSewingOp& op,
                              int n,
                              int ncols,
                              double scale,
                              const Z* g_dst,
                              Z* g_rep_accum);

/// Apply block-sparse similarity transform to a column-major n x n AO matrix:
///   unitary:     A_dst = M * A_src * M^dagger
///   antiunitary: A_dst = M * conj(A_src) * M^dagger
void apply_matrix_similarity(const BlockSewingOp& op, int n, const Z* a_src, Z* a_dst);

/// Project a representative-k gradient G_rep (n x ncols) onto the little group of rep_idx
/// using exact occupied gauge matrices U_h satisfying S_h(C_rep) = C_rep * U_h.
void project_little_group_gradient(const StaticHgSymmetry& sym,
                                   int rep_idx,
                                   int n,
                                   int ncols,
                                   const Z* c_rep,
                                   Z* g_rep);

/// Build and discretely validate the static HG magnetic/k-point symmetry plan from explicit
/// closed field strings (pass empty `closed_strings` for zero electric field).
/// Falls back cleanly to active == false (full BZ) if symmetry is disabled, the subgroup is
/// trivial, geometric planning fails, or H/S/occupied covariance validation rejects all
/// nontrivial operations.
StaticHgSymmetry build_static_hg_symmetry(const UnitCell& cell,
                                          const K_Vectors& kv,
                                          const std::vector<std::vector<int>>& closed_strings,
                                          const std::vector<int>& occupied,
                                          int basis_size,
                                          const BuildOptions& options,
                                          const FetchKMatrices& fetch_k,
                                          const ExtraOpValidator& extra_validator);

/// Overload extracting active closed field strings from `hg_fft::FieldMesh`.
StaticHgSymmetry build_static_hg_symmetry(const UnitCell& cell,
                                          const K_Vectors& kv,
                                          const hg_fft::FieldMesh& mesh,
                                          const std::vector<int>& occupied,
                                          int basis_size,
                                          const BuildOptions& options,
                                          const FetchKMatrices& fetch_k,
                                          const ExtraOpValidator& extra_validator);

/// Restore full-BZ column-major orbital buffers C_full[k] (size n*ncols each) from
/// representative buffers C_rep[r] (r in [0, sym.rep_k.size())).
void restore_full_orbitals(const StaticHgSymmetry& sym,
                           int n,
                           int ncols,
                           const std::vector<std::vector<Z>>& c_rep,
                           std::vector<std::vector<Z>>& c_full);

/// Callback-based full-BZ orbital restoration from representative k-points.
void restore_full_orbitals(
    const StaticHgSymmetry& sym,
    int n,
    int ncols,
    const std::function<void(int rep_idx, Z* c_out, double* ekb_out)>& read_rep,
    const std::function<void(int k_full, const Z* c_in, const double* ekb_in)>& write_full,
    bool with_energies);

/// Symmetrize a full real-space density grid (order [x][y][z], length fft[0]*fft[1]*fft[2]
/// per spin component) over the accepted magnetic subgroup in `plan`, preserving polar charge
/// density and axial time-reversal-odd spin density (mx, my, mz) for nspin == 4.
void symmetrize_realspace_density(const ModuleSymmetry::StaticMagneticPlan& plan,
                                  const std::array<int, 3>& fft,
                                  int nspin,
                                  std::vector<std::vector<double>>& density);

/// Symmetrize `chr.rho` in place over the accepted magnetic subgroup of `sym`.
/// No-op if `!sym.active` or `sym.plan.maps.size() <= 1`.
void symmetrize_charge_subgroup(const StaticHgSymmetry& sym, int nspin, Charge& chr);

/// Construct a fallback (full-BZ identity) StaticHgSymmetry object with a diagnostic reason.
StaticHgSymmetry make_fallback_symmetry(int spatial_points,
                                        int nspin,
                                        int npol,
                                        int basis_size,
                                        int total_strings,
                                        const std::string& reason);

} // namespace hg_sym

#endif // ABACUS_HG_SYMMETRY_H
