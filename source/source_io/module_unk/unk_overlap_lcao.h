#ifndef UNKOVERLAP_LCAO
#define UNKOVERLAP_LCAO

#include "source_base/sph_bessel_recursive.h"
#include "source_base/vector3.h"
#include "source_base/ylm.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include "source_basis/module_ao/orb_gaunt_table.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_lcao/center2orb_orb11.h"
#include "source_psi/psi.h"
#include "source_lcao/center2orb_orb21.h"
#include "source_lcao/center2orb.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "berryphase_lcao_moments.h"

#include <array>
#include <complex>
#include <cstddef>
#include <map>
#include <set>
#include <vector>

#ifdef ABACUS_BERRY_DIAGNOSTICS
class BerryPhaseDiagnostics;
#endif

namespace ModuleBase { class ComplexMatrix; }

class unkOverlap_lcao
{
  public:
    ModuleBase::Sph_Bessel_Recursive::D2* psb_ = nullptr;
    ORB_gaunt_table MGT;
    Numerical_Orbital_Lm orb_r; // New r vector, exists in atomic orbital form, expanded in solid spherical function
    Numerical_Orbital_Lm orb_r2_scalar;
    Numerical_Orbital_Lm orb_r2_tensor;
    std::vector<double> orb_r2_radial_;
    // Optional matched high-k copies used by the opt-in second-order link
    // tables (S/T/Q) so every Taylor coefficient shares one radial k-mesh.
    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> moment_orbitals_;

    std::vector<std::vector<std::vector<ModuleBase::Vector3<double>>>> orb1_orb2_R;
    std::vector<std::vector<std::vector<double>>> psi_psi;
    std::vector<std::vector<std::vector<ModuleBase::Vector3<double>>>> psi_r_psi;
    using SecondPositionMoment = berryphase_lcao::SecondPositionMoment;
    std::vector<std::vector<std::vector<SecondPositionMoment>>> psi_rr_psi;

    int kpoints_number=0;

    std::vector<double> rcut_orb_; // real space cutoffs of LCAO orbitals' radial functions

#ifdef ABACUS_BERRY_DIAGNOSTICS
    BerryPhaseDiagnostics* diagnostics_ = nullptr;
#endif

    std::map<
        size_t,
        std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, Center2_Orb::Orb11>>>>>>
        center2_orb11;

    std::map<
        size_t,
        std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, Center2_Orb::Orb21>>>>>>
        center2_orb21_r;

    std::map<
        size_t,
        std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, Center2_Orb::Orb21>>>>>>
        center2_orb21_r2_scalar;

    std::map<
        size_t,
        std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, std::map<size_t, Center2_Orb::Orb21>>>>>>
        center2_orb21_r2_tensor;

    unkOverlap_lcao();
    ~unkOverlap_lcao();

#ifdef ABACUS_BERRY_DIAGNOSTICS
    void set_diagnostics(BerryPhaseDiagnostics* diagnostics)
    {
        diagnostics_ = diagnostics;
    }
#endif

    void init(const UnitCell& ucell, const int nkstot, const LCAO_Orbitals& orb, const int link_order);
    void set_endpoint_vector_potential(const ModuleBase::Vector3<double>& a_ha);
    void capture_integral_layout(const Parallel_Orbitals& pv);
    bool can_reuse_integrals(const UnitCell& ucell, const LCAO_Orbitals& orb,
                             const Parallel_Orbitals& pv, int nkstot) const;
    int iw2it(const UnitCell& ucell, int iw);
    int iw2ia(const UnitCell& ucell, int iw);
    int iw2iL(const UnitCell& ucell, int iw);
    int iw2iN(const UnitCell& ucell, int iw);
    int iw2im(const UnitCell& ucell, int iw);
    void cal_R_number(const UnitCell& ucell, const Grid_Driver& gd);
    void cal_orb_overlap(const UnitCell& ucell);
    void prepare_midmatrix_pblas(const UnitCell& ucell,
                                 const int ik_L,
                                 const int ik_R,
                                 const ModuleBase::Vector3<double> dk,
                                 std::complex<double>* midmatrix,
                                 const Parallel_Orbitals& pv,
                                 const K_Vectors& kv);
    // Derivative of the order-two link at fixed lattice and reciprocal mesh.
    // atom is the global atom index, displacement is Cartesian in bohr, and
    // the result has the same local block-cyclic layout as the link.
    std::vector<std::complex<double>> second_order_link_derivative(const UnitCell& ucell,
                                                                int right_k,
                                                                const ModuleBase::Vector3<double>& dk,
                                                                const Parallel_Orbitals& pv,
                                                                const K_Vectors& kv,
                                                                int atom,
                                                                int cart);
    // Local AO-block contraction; the caller reduces ranks and applies k weights.
    // right_k[left] selects the endpoint paired with adjoints[left].
    std::array<double, 3> contract_second_order_link_derivatives(
        const UnitCell& ucell, const ModuleBase::Vector3<double>& dk,
        const Parallel_Orbitals& pv, const K_Vectors& kv,
        const std::vector<int>& right_k, const std::vector<ModuleBase::ComplexMatrix>& adjoints,
        int atom, bool threads);
    std::complex<double> det_berryphase(const UnitCell& ucell,
                                        const int ik_L,
                                        const int ik_R,
                                        const ModuleBase::Vector3<double> dk,
                                        const int occ_bands,
                                        const Parallel_Orbitals& para_orb,
                                        const psi::Psi<std::complex<double>>* psi_in,
                                        const K_Vectors& kv);
    bool compute_string_phases_lcao(const UnitCell& ucell,
                                    const std::vector<std::vector<int>>& k_index,
                                    int nppstr,
                                    const ModuleBase::Vector3<double>& dk,
                                    int occ_bands,
                                    const Parallel_Orbitals& para_orb,
                                    const psi::Psi<std::complex<double>>* psi_in,
                                    const K_Vectors& kv,
                                    std::vector<double>& phik);

  private:
    friend class UnkOverlapLcaoTest;
    struct OrbitalInfo
    {
        int atom_type = 0;
        int atom_index = 0;
        int angular_momentum = 0;
        int radial_index = 0;
        int magnetic_index = 0;
    };

    struct LocalElement
    {
        int global_row = -1;
        int global_column = -1;
        int local_index = -1;
        const std::vector<ModuleBase::Vector3<double>>* translations = nullptr;
        const std::vector<double>* overlaps = nullptr;
        const std::vector<ModuleBase::Vector3<double>>* position_overlaps = nullptr;
        const std::vector<SecondPositionMoment>* second_position_overlaps = nullptr;
        std::size_t phase_offset = 0;
    };

    std::complex<double> relative_second_order_link_gradient(const OrbitalInfo& row,
                                                             const OrbitalInfo& column,
                                                             const ModuleBase::Vector3<double>& distance,
                                                             const ModuleBase::Vector3<double>& q,
                                                             int cart) const;

    std::array<std::complex<double>, 3> relative_second_order_link_gradient_xyz(
        const OrbitalInfo& row, const OrbitalInfo& column,
        const ModuleBase::Vector3<double>& distance, const ModuleBase::Vector3<double>& q) const;

    struct PhaseKey
    {
        int atom_type = 0;
        int atom_index = 0;
        std::size_t translation_id = 0;

        bool operator<(const PhaseKey& other) const
        {
            if (atom_type != other.atom_type)
            {
                return atom_type < other.atom_type;
            }
            if (atom_index != other.atom_index)
            {
                return atom_index < other.atom_index;
            }
            return translation_id < other.translation_id;
        }
    };

    struct GeometryCache
    {
        bool valid = false;
        int ntype = 0;
        int nat = 0;
        double lat0 = 0.0;
        double tpiba = 0.0;
        ModuleBase::Vector3<double> a1;
        ModuleBase::Vector3<double> a2;
        ModuleBase::Vector3<double> a3;
        std::vector<ModuleBase::Vector3<double>> atom_tau;
        std::vector<int> orbital_counts;
        std::vector<int> angular_cutoffs;
        std::vector<std::vector<int>> radial_counts;
    };

    struct BerryWorkspace
    {
        std::vector<std::complex<double>> midmatrix;
        std::vector<std::complex<double>> c_matrix;
        std::vector<std::complex<double>> out_matrix;
        std::vector<int> ipiv;

        void resize(const std::size_t local_size, const int local_rows, const int block_size);
    };

    void build_orbital_index(const UnitCell& ucell);
    void invalidate_overlap_cache();
    bool cell_geometry_matches(const UnitCell& ucell) const;
    void capture_cell_geometry(const UnitCell& ucell);
    bool layout_matches(const Parallel_Orbitals& pv) const;
    void capture_layout(const Parallel_Orbitals& pv);
    bool build_local_element_cache(const UnitCell& ucell, const Parallel_Orbitals& pv);
    bool ensure_local_element_cache(const UnitCell& ucell, const Parallel_Orbitals& pv);
    void refresh_phase_cache(const int ik_R,
                             const ModuleBase::Vector3<double>& dk,
                             const ModuleBase::Vector3<double>& k_R,
                             const UnitCell& ucell);
    void refresh_field_phase_cache(const UnitCell& ucell);
    bool refresh_second_contraction_cache(const ModuleBase::Vector3<double>& q);
    void prepare_midmatrix_legacy(const UnitCell& ucell,
                                  const int ik_R,
                                  const ModuleBase::Vector3<double>& dk,
                                  std::complex<double>* midmatrix,
                                  const Parallel_Orbitals& pv,
                                  const K_Vectors& kv);
    void initialize_second_position_moment_orbitals(const LCAO_Orbitals& orb);
    void initialize_second_position_moment_integrals(const UnitCell& ucell, const LCAO_Orbitals& orb);
#ifdef ABACUS_BERRY_DIAGNOSTICS
    bool prepare_compare_requested() const;
    bool link_order_compare_requested() const;
    bool determinant_order_compare_requested() const;
    bool compare_cached_prepare(const UnitCell& ucell,
                                const int ik_R,
                                const ModuleBase::Vector3<double>& dk,
                                const std::complex<double>* cached_midmatrix,
                                const Parallel_Orbitals& pv,
                                const K_Vectors& kv);
    void compare_link_orders(const UnitCell& ucell,
                             const int ik_R,
                             const ModuleBase::Vector3<double>& dk,
                             const std::complex<double>* second_order_midmatrix,
                             const Parallel_Orbitals& pv,
                             const K_Vectors& kv);
    void compare_determinant_orders(const UnitCell& ucell,
                                    const int ik_L,
                                    const int ik_R,
                                    const ModuleBase::Vector3<double>& dk,
                                    const int occ_bands,
                                    const Parallel_Orbitals& para_orb,
                                    const psi::Psi<std::complex<double>>* psi_in,
                                    const K_Vectors& kv,
                                    const std::complex<double>& second_order_result);
#endif

    std::vector<OrbitalInfo> orbital_info_;
    std::vector<LocalElement> local_elements_;
    std::vector<std::size_t> local_phase_ids_;
    std::vector<PhaseKey> phase_keys_;
    std::vector<std::complex<double>> phase_values_;
    std::vector<ModuleBase::Vector3<double>> unique_translations_;
    std::vector<double> field_phase_arguments_;

    GeometryCache geometry_cache_;
    ModuleBase::Vector3<double> endpoint_A_ha_;
    const LCAO_Orbitals* orbital_owner_ = nullptr;
    int basis_kmesh_ = 0;
    double basis_dk_ = 0.0;
    double basis_dr_ = 0.0;
    double basis_rmax_ = 0.0;
    BerryWorkspace workspace_;
    std::size_t overlap_generation_ = 0;
    std::size_t local_cache_generation_ = 0;
    bool local_cache_valid_ = false;

    const Parallel_Orbitals* layout_owner_ = nullptr;
    int layout_nrow_ = 0;
    int layout_ncol_ = 0;
    long long layout_nloc_ = 0;
    int layout_block_size_ = 0;
    int layout_dim0_ = 0;
    int layout_dim1_ = 0;
    int layout_coord_row_ = 0;
    int layout_coord_column_ = 0;
#ifdef __MPI
    std::array<int, 9> layout_descriptor_{};
#endif

    bool phase_cache_valid_ = false;
    std::size_t phase_cache_generation_ = 0;
    int phase_cache_ik_R_ = -1;
    ModuleBase::Vector3<double> phase_cache_dk_;
    ModuleBase::Vector3<double> phase_cache_k_R_;
    double phase_cache_lat0_ = 0.0;
    ModuleBase::Vector3<double> phase_cache_A_;

    bool field_phase_cache_valid_ = false;
    double field_phase_lat0_ = 0.0;
    ModuleBase::Vector3<double> field_phase_A_;
    int link_order_ = 1;
    int moment_kmesh_factor_ = 1;
    int moment_kmesh_ = 0;
    bool second_cache_valid_ = false;
    ModuleBase::Vector3<double> second_cache_q_;
    std::size_t layout_epoch_ = 0;
    std::size_t second_cache_epoch_ = 0;
    std::size_t second_cache_generation_ = 0;
    int second_cache_order_ = 0;
    std::vector<std::vector<double>> second_contractions_;
};

#endif
