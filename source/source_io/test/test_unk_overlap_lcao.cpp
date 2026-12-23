#include "source_io/module_unk/unk_overlap_lcao.h"
#include "source_io/module_unk/berryphase.h"
#include "source_io/module_parameter/parameter.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include <gtest/gtest.h>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <new>
#include <sstream>

namespace ModuleSymmetry
{
class SymmetrySewingGeometryTestAccess
{
public:
    static void prepare_atom_map(Symmetry& symmetry, const Atom* atoms) { symmetry.set_atom_map(atoms); }
};
}

// Existing explicit test friendship of Parameter, no access-control macros.
class TestParameters
{
public:
    static void set_dimension(int n) { PARAM.sys.nlocal = n; }
};

TEST(BerryDistributedLayout, UninitializedWavefunctionDescriptorsHaveExplicitZeroState)
{
    // Poison backing memory so this does not accidentally pass when the stack
    // happens to contain zeros. The fallback must never inspect indeterminate
    // descriptor bytes before set_desc_wfc_Eij has been called.
    alignas(Parallel_Orbitals) unsigned char storage[sizeof(Parallel_Orbitals)];
    std::fill(storage,storage+sizeof(storage),0x5a);
    auto* layout = new (storage) Parallel_Orbitals();
    for (int entry = 0; entry < 9; ++entry)
    {
        EXPECT_EQ(layout->desc_wfc[entry],0);
        EXPECT_EQ(layout->desc_wfc1[entry],0);
        EXPECT_EQ(layout->desc_Eij[entry],0);
    }
    layout->~Parallel_Orbitals();
}

class UnkOverlapLcaoTest : public ::testing::Test
{
protected:
    using V = ModuleBase::Vector3<double>;
    using C = std::complex<double>;
    UnitCell cell;
    Parallel_Orbitals pv;
    K_Vectors kv;
    unkOverlap_lcao link;
    const int n = 4;
    int saved_dimension = 0;
    void check_matrix();
    void check_invalidations();
    void check_determinant();
    void check_determinant_layout(const Parallel_Orbitals& layout);
    void check_lifecycle();
    template <typename Fn>
    void with_lcao_input(const double nelec, const int nbands, Fn&& body);
    void check_polarization_output();
    void check_distributed_string_phases();
    void check_accepted_glide_link();

    void SetUp() override
    {
        saved_dimension = PARAM.globalv.nlocal;
        TestParameters::set_dimension(n);
        DIAG_WORLD = MPI_COMM_WORLD;
        ASSERT_EQ(pv.init(n, n, 1, DIAG_WORLD), 0);
        cell.ntype = 1;
        cell.nat = 2;
        cell.lat0 = 2.3;
        cell.tpiba = 2*std::acos(-1.0)/cell.lat0;
        cell.a1 = V(1., .2, 0.);
        cell.a2 = V(-.1, .9, .2);
        cell.a3 = V(.1, 0., 1.1);
        cell.atoms = new Atom[1];
        cell.set_atom_flag = true;
        cell.atoms[0].na = 2;
        cell.atoms[0].nw = 2;
        cell.atoms[0].nwl = 0;
        cell.atoms[0].l_nchi = {2};
        cell.atoms[0].tau = {V(.07, -.04, .02), V(-.11, .08, .03)};
        kv.kvec_c = {V(.12, -.07, .03), V(-.04, .13, .02)};
        link.orbital_info_.resize(n);
        link.orb1_orb2_R.resize(n);
        link.psi_psi.resize(n);
        link.psi_r_psi.resize(n);
        link.psi_rr_psi.resize(n);
        for (int i=0; i<n; ++i)
        {
            link.orbital_info_[i].atom_index = i/2;
            link.orb1_orb2_R[i].resize(n);
            link.psi_psi[i].resize(n);
            link.psi_r_psi[i].resize(n);
            link.psi_rr_psi[i].resize(n);
            for (int j=0; j<n; ++j)
            {
                // Include absent links and shared translations, not only diagonal entries.
                if (i==0 && j==3) continue;
                link.orb1_orb2_R[i][j] = {V(0.,0.,0.), cell.a1, -cell.a2};
                for (int r=0; r<3; ++r)
                {
                    const double s = .2+.03*i-.02*j+.01*r;
                    link.psi_psi[i][j].push_back(s);
                    link.psi_r_psi[i][j].push_back(V(.1*s, -.3*s, .2*s));
                    link.psi_rr_psi[i][j].push_back({s, -.2*s, .1*s, 1.3*s, -.4*s, .8*s});
                }
            }
        }
        link.capture_cell_geometry(cell);
        link.capture_integral_layout(pv);
    }

    void TearDown() override
    {
        TestParameters::set_dimension(saved_dimension);
        unsetenv("ABACUS_BERRY_Q_CACHE");
        unsetenv("ABACUS_BERRY_PREPARE_LEGACY");
        unsetenv("ABACUS_BERRY_DISTRIBUTED");
    }

    std::vector<C> evaluate(const V& dk, int right)
    {
        std::vector<C> result(pv.nloc);
        link.prepare_midmatrix_pblas(cell, 0, right, dk, result.data(), pv, kv);
        return result;
    }

    void expect_oracle(const std::vector<C>& result, const V& dk, int right, const V& a)
    {
        const V q = dk*cell.tpiba;
        const double pi = std::acos(-1.0);
        for(int col=0; col<pv.ncol; ++col)
        {
            const int j = pv.local2global_col(col);
            for(int row=0; row<pv.nrow; ++row)
            {
                const int i = pv.local2global_row(row);
                C expected(0.,0.);
                const V tau = cell.atoms[0].tau[i/2];
                for(std::size_t r=0; r<link.orb1_orb2_R[i][j].size(); ++r)
                {
                    const V translation = link.orb1_orb2_R[i][j][r];
                    const double theta = 2*pi*(kv.kvec_c[right]*translation-dk*tau)
                                       + cell.lat0*(a*translation);
                    const double tensor[3][3] = {
                        {link.psi_rr_psi[i][j][r][0], link.psi_rr_psi[i][j][r][1], link.psi_rr_psi[i][j][r][2]},
                        {link.psi_rr_psi[i][j][r][1], link.psi_rr_psi[i][j][r][3], link.psi_rr_psi[i][j][r][4]},
                        {link.psi_rr_psi[i][j][r][2], link.psi_rr_psi[i][j][r][4], link.psi_rr_psi[i][j][r][5]}};
                    double quadratic = 0.;
                    if(link.link_order_==2)
                        for(int x=0;x<3;++x) for(int y=0;y<3;++y) quadratic+=q[x]*tensor[x][y]*q[y];
                    const double linear = q*link.psi_r_psi[i][j][r];
                    const C overlap(link.psi_psi[i][j][r]-.5*quadratic, -linear);
                    const C phase(std::cos(theta),std::sin(theta));
                    expected += phase*overlap;
                }
                EXPECT_NEAR(std::abs(result[col*pv.nrow+row]-expected),0.,2e-14);
            }
        }
    }
};

void UnkOverlapLcaoTest::check_matrix()
{
    const V fields[] = {V(0.,0.,0.),V(.18,-.23,.05),V(-.09,.04,.13)};
    const V directions[] = {V(0.,0.,0.),V(.02,0.,0.),V(0.,-.03,0.),V(.01,-.02,.03)};
    for(int order=1;order<=2;++order)
    {
        link.link_order_=order;
        link.invalidate_overlap_cache();
        link.capture_cell_geometry(cell);
        for(const auto& field:fields)
        {
            link.set_endpoint_vector_potential(field);
            for(const auto& direction:directions) for(int right=0;right<2;++right)
            {
                const auto cached=evaluate(direction,right);
                expect_oracle(cached,direction,right,field);
                std::vector<C> legacy(pv.nloc);
                link.prepare_midmatrix_legacy(cell,right,direction,legacy.data(),pv,kv);
                for(std::size_t i=0;i<cached.size();++i) EXPECT_NEAR(std::abs(cached[i]-legacy[i]),0.,2e-14);
                setenv("ABACUS_BERRY_Q_CACHE","0",1);
                const auto uncached=evaluate(direction,right);
                unsetenv("ABACUS_BERRY_Q_CACHE");
                for(std::size_t i=0;i<cached.size();++i) EXPECT_EQ(cached[i],uncached[i]);
            }
        }
    }
}

void UnkOverlapLcaoTest::check_invalidations()
{
    link.link_order_=2;
    const V field(.18,-.23,.05);
    const V dk(.01,-.02,.03);
    link.set_endpoint_vector_potential(field);
    const auto first=evaluate(dk,0);
    ASSERT_TRUE(link.second_cache_valid_);
    const auto epoch=link.layout_epoch_;
    Parallel_Orbitals other;
    const int other_empty=other.init(n,n,4,DIAG_WORLD);
    const int expected_other_empty=other.nrow==0 || other.ncol==0;
    EXPECT_EQ(other_empty,expected_other_empty);
    EXPECT_FALSE(link.layout_matches(other));
    std::vector<C> changed_layout(other.nloc);
    link.prepare_midmatrix_pblas(cell,0,0,dk,changed_layout.data(),other,kv);
    EXPECT_GT(link.layout_epoch_,epoch);
    EXPECT_TRUE(link.layout_matches(other));
    const auto back=evaluate(dk,0);
    EXPECT_EQ(first,back);
    cell.atoms[0].tau[1].x+=.07;
    EXPECT_FALSE(link.cell_geometry_matches(cell));
    EXPECT_FALSE(link.ensure_local_element_cache(cell,pv));
    const auto moved=evaluate(dk,0); // Matrix fallback parity only; the solver must rebuild physical integrals.
    expect_oracle(moved,dk,0,field);
    link.invalidate_overlap_cache();
    link.capture_cell_geometry(cell);
    link.psi_rr_psi[1][1][0][0]+=.4;
    const auto rebuilt=evaluate(dk,0);
    expect_oracle(rebuilt,dk,0,field);
    EXPECT_EQ(link.second_cache_generation_,link.overlap_generation_);
    EXPECT_THROW(link.set_endpoint_vector_potential(V(std::numeric_limits<double>::quiet_NaN(),0.,0.)),std::invalid_argument);
}

TEST_F(UnkOverlapLcaoTest, SpinorLinkRepeatsTheSpatialKernelOnBothSpinDiagonals)
{
    const V field(.17,-.21,.09);
    const V dk(.14,.07,-.23);
    link.set_endpoint_vector_potential(field);
    const auto local = evaluate(dk, 1);
    std::vector<C> reference(n*n);
    for (int col = 0; col < pv.ncol; ++col)
    {
        for (int row = 0; row < pv.nrow; ++row)
        {
            reference[pv.local2global_row(row) + n*pv.local2global_col(col)] = local[row+pv.nrow*col];
        }
    }
    Parallel_Reduce::reduce_comm_in_place(reference.data(), n*n, MPI_SUM, pv.comm());
    const int dim = 2*n;
    TestParameters::set_dimension(dim);
    cell.set_iat2iwt_for_test({0,4}, 2);
    Parallel_Orbitals spinor;
    spinor.init(dim, dim, 1, DIAG_WORLD);
    for (const bool legacy : {false,true})
    {
        if (legacy) { setenv("ABACUS_BERRY_PREPARE_LEGACY","1",1); }
        std::vector<C> result(spinor.nloc);
        link.prepare_midmatrix_pblas(cell, 0, 1, dk, result.data(), spinor, kv);
        for (int col = 0; col < spinor.ncol; ++col)
        {
            const int j = spinor.local2global_col(col);
            for (int row = 0; row < spinor.nrow; ++row)
            {
                const int i = spinor.local2global_row(row);
                const C wanted = i%2 == j%2 ? reference[i/2+n*(j/2)] : C(0);
                EXPECT_NEAR(std::abs(result[row+spinor.nrow*col]-wanted),0.0,1e-13);
            }
        }
    }
}

TEST_F(UnkOverlapLcaoTest, SpinorOccupiedGaugeCancelsAroundWrappedString)
{
    const int dim = 2 * n;
    TestParameters::set_dimension(dim);
    cell.set_iat2iwt_for_test({0,4}, 2);
    Parallel_Orbitals layout;
    layout.init(dim, dim, 1, DIAG_WORLD);
    const std::vector<int> ngk(2, layout.nrow);
    psi::Psi<C> states(2, layout.ncol, layout.nrow, ngk, true);
    const V field(.17, -.21, .09);
    link.set_endpoint_vector_potential(field);
    const V reciprocal(1., 0., 0.);
    const V interior = kv.kvec_c[1] - kv.kvec_c[0];
    const V closure = reciprocal - interior;
    C phases[2][3];
    for (int gauge = 0; gauge < 2; ++gauge)
    {
        for (int point = 0; point < 2; ++point)
        {
            const double angle = gauge * (.27 + .16 * point);
            const C phase = std::polar(1.0, gauge * (.13 + .48 * point));
            for (int col = 0; col < layout.ncol; ++col)
            {
                const int band = layout.local2global_col(col);
                for (int row = 0; row < layout.nrow; ++row)
                {
                    const int basis = layout.local2global_row(row);
                    // Two independent occupied spinors; each mixes spin and spatial AO.
                    const C first = basis == 0 ? C(1.) : (basis == 3 ? C(0., .3) : C(0.));
                    const C second = basis == 1 ? C(.9) : (basis == 2 ? C(.2, .1) : C(0.));
                    C value(0.);
                    if (band == 0) { value = phase * (std::cos(angle) * first + std::sin(angle) * second); }
                    if (band == 1) { value = -std::sin(angle) * first + std::cos(angle) * second; }
                    states(point,col,row) = value;
                }
            }
        }
        phases[gauge][0] = link.det_berryphase(cell,0,1,interior,2,layout,&states,kv);
        phases[gauge][1] = link.det_berryphase(cell,1,0,closure,2,layout,&states,kv);
        phases[gauge][2] = link.det_berryphase(cell,0,0,reciprocal,2,layout,&states,kv);
    }
    const C gauge_ratio = std::polar(1.0, .48);
    EXPECT_NEAR(std::abs(phases[1][0] - gauge_ratio * phases[0][0]), 0., 2e-12);
    EXPECT_NEAR(std::abs(phases[1][1] - std::conj(gauge_ratio) * phases[0][1]), 0., 2e-12);
    EXPECT_NEAR(std::abs(phases[1][0] * phases[1][1] - phases[0][0] * phases[0][1]), 0., 2e-12);
    EXPECT_NEAR(std::abs(phases[1][2] - phases[0][2]), 0., 2e-12);
}

TEST_F(UnkOverlapLcaoTest, ActualMatrixMatchesIndependentOracleAndLegacy)
{
    check_matrix();
}

TEST_F(UnkOverlapLcaoTest, ChangesInvalidateLayoutGeometryAndMomentGenerations)
{
    check_invalidations();
}

void UnkOverlapLcaoTest::check_determinant()
{
    check_determinant_layout(pv);
    // Exercise the production WFC descriptors with nbands != nlocal. The
    // square test layout above intentionally remains as a compatibility
    // fallback for lightweight fixtures.
    Parallel_Orbitals wfc_layout;
    ASSERT_EQ(wfc_layout.init(n, n, 1, DIAG_WORLD), 0);
    std::ofstream unused_running;
    std::ofstream unused_warning;
    ASSERT_EQ(wfc_layout.set_nloc_wfc_Eij(2, unused_running, unused_warning), 0);
    wfc_layout.set_desc_wfc_Eij(n, 2, std::max(1, wfc_layout.nrow));
    check_determinant_layout(wfc_layout);
    Parallel_Orbitals sparse;
    const int sparse_empty=sparse.init(n,n,4,DIAG_WORLD);
    const int expected_sparse_empty=sparse.nrow==0 || sparse.ncol==0;
    EXPECT_EQ(sparse_empty,expected_sparse_empty);
    check_determinant_layout(sparse);
}

void UnkOverlapLcaoTest::check_determinant_layout(const Parallel_Orbitals& layout)
{
    unsetenv("ABACUS_BERRY_Q_CACHE");
    unsetenv("ABACUS_BERRY_PREPARE_LEGACY");
    const V dk(.01,-.02,.03);
    const V field(.18,-.23,.05);
    link.link_order_=2;
    link.set_endpoint_vector_potential(field);
    psi::Psi<C> states;
    const int local_basis=std::max(1,layout.nrow);
    const int local_columns = layout.ncol_bands > 0 ? layout.ncol_bands : layout.ncol;
    states.resize(2,local_columns,local_basis);
    for(int k=0;k<2;++k) for(int col=0;col<local_columns;++col) for(int row=0;row<layout.nrow;++row)
    {
        const int band=layout.local2global_col(col);
        const int basis=layout.local2global_row(row);
        const double angle=.11*k+.13*band;
        states(k,col,row)=basis==2*band ? C(std::cos(angle),std::sin(angle)) : C(0.,0.);
    }
    // Independent occupied-link oracle, not extracted from distributed output.
    C occupied[2][2];
    const double pi=std::acos(-1.0);
    const V q=dk*cell.tpiba;
    for(int row=0;row<2;++row) for(int col=0;col<2;++col)
    {
        const int i=2*row;
        const int j=2*col;
        C sum(0.,0.);
        for(std::size_t r=0;r<link.orb1_orb2_R[i][j].size();++r)
        {
            const V translation=link.orb1_orb2_R[i][j][r];
            const V tau=cell.atoms[0].tau[i/2];
            const double angle=2*pi*(kv.kvec_c[1]*translation-dk*tau)+cell.lat0*(field*translation);
            const auto& tensor=link.psi_rr_psi[i][j][r];
            const double quadratic=q.x*q.x*tensor[0]+2*q.x*q.y*tensor[1]+2*q.x*q.z*tensor[2]
                                   +q.y*q.y*tensor[3]+2*q.y*q.z*tensor[4]+q.z*q.z*tensor[5];
            const double linear=q*link.psi_r_psi[i][j][r];
            sum+=C(std::cos(angle),std::sin(angle))*C(link.psi_psi[i][j][r]-.5*quadratic,-linear);
        }
        const double coefficient_angle=.11+.13*col-.13*row;
        occupied[row][col]=sum*C(std::cos(coefficient_angle),std::sin(coefficient_angle));
    }
    const C determinant=occupied[0][0]*occupied[1][1]-occupied[0][1]*occupied[1][0];
    const C expected=determinant/std::abs(determinant);
    const C cached=link.det_berryphase(cell,0,1,dk,2,layout,&states,kv);
    EXPECT_NEAR(std::abs(cached-expected),0.,2e-12);
    setenv("ABACUS_BERRY_Q_CACHE","0",1);
    const C no_qcache=link.det_berryphase(cell,0,1,dk,2,layout,&states,kv);
    EXPECT_NEAR(std::abs(cached-no_qcache),0.,2e-12);
#ifdef ABACUS_BERRY_DIAGNOSTICS
    setenv("ABACUS_BERRY_PREPARE_LEGACY","1",1);
    const C legacy=link.det_berryphase(cell,0,1,dk,2,layout,&states,kv);
    EXPECT_NEAR(std::abs(cached-legacy),0.,2e-12);
#endif
}

void UnkOverlapLcaoTest::check_lifecycle()
{
    LCAO_Orbitals orbitals;
    const std::string filename="H_gga_8au_60Ry_2s1p.orb";
    const std::string directory=ABACUS_BERRY_TEST_ORBITAL_DIR;
    const std::string descriptor;
    std::ofstream log;
    int rank=0;
    int size=1;
    Parallel_Reduce::communicator_info(DIAG_WORLD,size,rank);
    orbitals.init(log,1,directory,&filename,descriptor,2,50.,.01,.01,12.,false,0,false,false,rank);
    link.orbital_owner_=&orbitals;
    link.basis_kmesh_=orbitals.get_kmesh();
    link.basis_dk_=orbitals.get_dk();
    link.basis_dr_=orbitals.get_dR();
    link.basis_rmax_=orbitals.get_Rmax();
    link.rcut_orb_=orbitals.cutoffs();
    link.kpoints_number=2;
    EXPECT_TRUE(link.can_reuse_integrals(cell,orbitals,pv,2));
    const V field(.18,-.23,.05);
    link.set_endpoint_vector_potential(field);
    EXPECT_TRUE(link.can_reuse_integrals(cell,orbitals,pv,2));
    EXPECT_FALSE(link.can_reuse_integrals(cell,orbitals,pv,3));
    cell.lat0+=.1;
    EXPECT_FALSE(link.can_reuse_integrals(cell,orbitals,pv,2));
    cell.lat0-=.1;
    link.capture_cell_geometry(cell);
    cell.atoms[0].l_nchi[0]=1;
    EXPECT_FALSE(link.can_reuse_integrals(cell,orbitals,pv,2));
    cell.atoms[0].l_nchi[0]=2;
    EXPECT_TRUE(link.can_reuse_integrals(cell,orbitals,pv,2));
    link.rcut_orb_[0]+=.1;
    EXPECT_FALSE(link.can_reuse_integrals(cell,orbitals,pv,2));
    link.rcut_orb_=orbitals.cutoffs();
    LCAO_Orbitals different_owner;
    EXPECT_FALSE(link.can_reuse_integrals(cell,different_owner,pv,2));
}

TEST_F(UnkOverlapLcaoTest, FixedWavefunctionsGiveIndependentOccupiedLinkPhase)
{
    check_determinant();
}

void UnkOverlapLcaoTest::check_accepted_glide_link()
{
    // Two equivalent s channels on each of two glide-related centers. Keep
    // the integral fixture independent of the sewing implementation.
    cell.latvec = ModuleBase::Matrix3(2.7,0,0.4,0,2.1,0,0,0,1);
    cell.a1 = V(2.7,0,0.4);
    cell.a2 = V(0,2.1,0);
    cell.a3 = V(0,0,1);
    auto& atom = cell.atoms[0];
    atom.stapos_wf = 0;
    atom.iw2l = {0,0};
    atom.iw2n = {0,1};
    atom.iw2m = {0,0};
    atom.taud = {V(0,0,0),V(0,0.5,0)};
    atom.tau = {V(0,0,0),V(0,1.05,0)};
    cell.st.iat2it = new int[2]{0,0};
    cell.st.iat2ia = new int[2]{0,1};
    int counts[1] = {2};
    int starts[1] = {0};
    double positions[6] = {};
    double rotated[6] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = 2;
    symmetry.ntype = 1;
    symmetry.na = counts;
    symmetry.istart = starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated;
    symmetry.nrotk = 2;
    symmetry.nrotk_anti = 0;
    symmetry.gmatrix[0] = ModuleBase::Matrix3();
    symmetry.gmatrix[1] = ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,-1);
    for (int op = 0; op < 2; ++op) { symmetry.kgmatrix[op] = symmetry.gmatrix[op]; }
    symmetry.gtrans[0] = V(0,0,0);
    symmetry.gtrans[1] = V(0,0.5,0);
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry,&atom);
    Parallel_2D coefficients;
    coefficients.set(n,1,1,pv.blacs_ctxt);
    pv.nbands = 1;
    pv.ncol_bands = coefficients.get_col_size();
    pv.nrow_bands = pv.nrow;
    pv.nloc_wfc = coefficients.get_local_size();
    pv.set_desc_wfc_Eij(n,1,std::max(1,pv.nrow));
    const V representative(.21,.34,0);
    const V member(-.21,.34,0);
    K_Vectors representatives;
    representatives.set_nks(1);
    representatives.set_nkstot(1);
    representatives.kvec_d = {representative};
    representatives.kstars = {{{0,representative},{1,member}}};
    representatives.ik2iktot = {0};
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(),size,rank);
    int spatial_count = 1;
    representatives.para_k.kinfo(spatial_count,1,0,rank,size,1);
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {member,representative};
    mapping.full_weights = {1.,1.};
    mapping.representative_points = {representative};
    mapping.representative_indices = {0,0};
    mapping.member_operations = {1,0};
    mapping.restoration_indices = {1,0};
    mapping.star_sizes = {2};
    mapping.permitted_operations = {0,1};
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.cal_Ms_for_operations(representatives,cell,pv,1,mapping.permitted_operations);
    const C c[4] = {C(.7,.1),C(.12,-.08),C(.2,-.3),C(-.11,.16)};
    std::vector<C> local_c(coefficients.get_local_size());
    for (int row = 0; row < coefficients.get_row_size(); ++row)
    {
        if (coefficients.get_col_size() > 0) { local_c[row] = c[coefficients.local2global_row(row)]; }
    }
    std::vector<C> local_q(pv.nloc);
    for (int col = 0; col < pv.ncol; ++col)
    {
        for (int row = 0; row < pv.nrow; ++row)
        { local_q[row+pv.nrow*col] = 2.*std::conj(c[pv.local2global_row(row)])*c[pv.local2global_col(col)]; }
    }
    ModuleBase::matrix weights(1,1);
    weights(0,0) = 2.;
    kv.kvec_c = {V(-.03,.12,.02),V(.08,-.07,.04)};
    const V dk(.01,-.02,.03);
    link.capture_cell_geometry(cell);
    link.link_order_ = 2;
    double largest_wrong_phase = 0.;
    double largest_error = 0.;
    int empty_wfc_with_matrix = pv.nloc_wfc == 0 && pv.nloc > 0;
    int empty_wfc_ranks = 0;
    Parallel_Reduce::reduce_comm(&empty_wfc_with_matrix,&empty_wfc_ranks,1,MPI_SUM,pv.comm());
    if (size == 4) { EXPECT_GT(empty_wfc_ranks,0); }
    for (const double ay : {.13,.32,.59})
    {
        const V a(0,ay,0);
        ModuleRT::UnitaryStateIdentity identity;
        identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
        identity.source_version = 1;
        identity.sewing_generation = sewing.get_sewing_generation();
        identity.a_ha = a;
        const auto snapshot = sewing.make_shg_sewing_snapshot(representatives,cell,pv,1,
            mapping.permitted_operations,a,0,ModuleSymmetry::SewingTimeLayer::Endpoint);
        const auto state = ModuleRT::restore_shg_unitary_state(sewing,representatives,mapping,weights,
            {local_c},{local_q},identity,pv,coefficients,snapshot);
        const auto states = ModuleRT::make_unitary_psi(state,pv,coefficients);
        C full[4];
        for (int radial = 0; radial < 2; ++radial)
        {
            full[radial] = std::polar(1.,-cell.lat0*1.05*ay)*c[2+radial];
            full[2+radial] = std::polar(1.,2.*std::acos(-1.)*.34+cell.lat0*1.05*ay)*c[radial];
        }
        // Dense scalar oracle: independently assemble every Taylor link entry
        // from raw moments, then contract analytic full/member coefficients.
        C determinant(0,0);
        const V q = dk*cell.tpiba;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        {
            C entry(0,0);
            for (std::size_t r = 0; r < link.orb1_orb2_R[i][j].size(); ++r)
            {
                const V translation = link.orb1_orb2_R[i][j][r];
                const auto& tensor = link.psi_rr_psi[i][j][r];
                const double quadratic = q.x*q.x*tensor[0]+2*q.x*q.y*tensor[1]+2*q.x*q.z*tensor[2]
                    +q.y*q.y*tensor[3]+2*q.y*q.z*tensor[4]+q.z*q.z*tensor[5];
                const double angle = 2.*std::acos(-1.)*(kv.kvec_c[1]*translation-dk*atom.tau[i/2])
                    +cell.lat0*(a*translation);
                entry += std::polar(1.,angle)*C(link.psi_psi[i][j][r]-.5*quadratic,-q*link.psi_r_psi[i][j][r]);
            }
            determinant += std::conj(full[i])*entry*c[j];
        }
        const C expected = determinant/std::abs(determinant);
        link.set_endpoint_vector_potential(a);
        const C actual = link.det_berryphase(cell,0,1,dk,1,pv,states.get(),kv);
        largest_error = std::max(largest_error,std::abs(actual-expected));
        EXPECT_LT(std::abs(actual-expected),2e-12);
        link.set_endpoint_vector_potential(V(0,0,0));
        const C wrong = link.det_berryphase(cell,0,1,dk,1,pv,states.get(),kv);
        largest_wrong_phase = std::max(largest_wrong_phase,std::abs(wrong-expected));

        // Exercise the complete three-direction polarization consumer with
        // this restored full-grid WFC, not a separately fabricated Psi.
        auto& input = const_cast<Input_para&>(PARAM.inp);
        const Input_para saved_input = input;
        input.basis_type = "lcao";
        input.nspin = 1;
        input.nelec = 2.0;
        input.nbands = 1;
        cell.omega = 12.0;
        cell.G = ModuleBase::Matrix3(1.,0.,0.,0.,1.,0.,0.,0.,1.);
        atom.ncpp.zv = 1.0;
        kv.nmp[0] = 2;
        kv.nmp[1] = 1;
        kv.nmp[2] = 1;
        kv.set_nkstot(2);
        kv.set_nks(2);
        berryphase polarization(&pv);
        auto& berry_link = polarization.lcao_method;
        berry_link.orbital_info_ = link.orbital_info_;
        berry_link.orb1_orb2_R = link.orb1_orb2_R;
        berry_link.psi_psi = link.psi_psi;
        berry_link.psi_r_psi = link.psi_r_psi;
        berry_link.psi_rr_psi = link.psi_rr_psi;
        berry_link.capture_cell_geometry(cell);
        berry_link.capture_integral_layout(pv);
        berry_link.link_order_ = 2;
        berry_link.set_endpoint_vector_potential(a);
        polarization.GDIR = 0;
        std::ostringstream all_polarization;
        polarization.Macroscopic_polarization(cell,0,states.get(),nullptr,nullptr,kv,all_polarization);
        const auto all_text = all_polarization.str();
        EXPECT_NE(all_text.find("TOTAL CARTESIAN POLARIZATION"),std::string::npos);
        EXPECT_EQ(all_text.find("nan"),std::string::npos);
        std::ostringstream repeat_polarization;
        polarization.Macroscopic_polarization(cell,0,states.get(),nullptr,nullptr,kv,repeat_polarization);
        EXPECT_EQ(repeat_polarization.str(),all_text);
        for (int direction = 1; direction <= 3; ++direction)
        {
            polarization.GDIR = direction;
            std::ostringstream one_polarization;
            polarization.Macroscopic_polarization(cell,0,states.get(),nullptr,nullptr,kv,one_polarization);
            const auto one_text = one_polarization.str();
            EXPECT_NE(one_text.find("VALUES OF POLARIZATION"),std::string::npos);
            EXPECT_EQ(one_text.find("nan"),std::string::npos);
        }
        input = saved_input;
    }
    EXPECT_GT(largest_wrong_phase,1e-3);
    std::cout << "AcceptedFiniteABerry link_error=" << largest_error
              << " missing_endpoint_A=" << largest_wrong_phase << std::endl;
}

TEST_F(UnkOverlapLcaoTest, AcceptedFiniteAGlideWavefunctionsFeedNativeBerryLink)
{
    check_accepted_glide_link();
}

TEST_F(UnkOverlapLcaoTest, IntegralReuseRequiresExactBasisGeometryAndLayout)
{
    check_lifecycle();
}

TEST_F(UnkOverlapLcaoTest, RealOrbitalSecondOrderDerivativeMatchesRebuiltSpinorLinks)
{
    LCAO_Orbitals orbitals;
    const std::string filename = "H_gga_8au_60Ry_2s1p.orb";
    const std::string directory = ABACUS_BERRY_TEST_ORBITAL_DIR;
    const std::string descriptor;
    std::ofstream log;
    int rank = 0;
    int ranks = 0;
    Parallel_Reduce::communicator_info(DIAG_WORLD, ranks, rank);
    orbitals.init(log, 1, directory, &filename, descriptor, 2, 50.0, 0.01, 0.01, 18.0,
                  false, 0, false, false, rank);
    Atom& species = cell.atoms[0];
    species.nwl = orbitals.Phi[0].getLmax();
    species.nw = 0;
    species.l_nchi.resize(species.nwl + 1);
    for (int l = 0; l <= species.nwl; ++l)
    {
        species.l_nchi[l] = orbitals.Phi[0].getNchi(l);
        species.nw += (2 * l + 1) * species.l_nchi[l];
    }
    const int spatial_size = 2 * species.nw;
    const int spinor_size = 2 * spatial_size;
    TestParameters::set_dimension(spinor_size);
    cell.itia2iat.create(1, 2);
    cell.itia2iat(0, 0) = 0;
    cell.itia2iat(0, 1) = 1;
    cell.set_iat2iwt_for_test({0, 2 * species.nw}, 2);
    cell.lat0 = 5.824;
    cell.tpiba = 2.0 * std::acos(-1.0) / cell.lat0;
    cell.a1 = V(1.0, 0.0, 0.0);
    cell.a2 = V(0.0, 1.0, 0.0);
    cell.a3 = V(0.0, 0.0, 1.0);
    species.tau = {V(0.217, -0.124, 0.039), V(-0.103, 0.128, 0.073)};
    kv.kvec_c = {V(0.42, -0.06, 0.01), V(-0.43, 0.01, 0.03)};
    const V dk(0.15, 0.07, 0.02);
    const std::vector<V> translations = {V(0.0, 0.0, 0.0), cell.a1, -cell.a2};

    Parallel_Orbitals spinor_layout;
    spinor_layout.init(spinor_size, spinor_size, 2, DIAG_WORLD);
    unkOverlap_lcao real_link;
    real_link.init(cell, 2, orbitals, 2);
    real_link.orb1_orb2_R.assign(spatial_size, std::vector<std::vector<V>>(spatial_size, translations));
    const auto evaluate_real = [&]() {
        real_link.cal_orb_overlap(cell);
        std::vector<C> result(spinor_layout.nloc);
        real_link.prepare_midmatrix_pblas(cell, 0, 1, dk, result.data(), spinor_layout, kv);
        return result;
    };
    const auto baseline = evaluate_real();
    kv.kvec_c[1].x += 1.0;
    const auto unwrapped = evaluate_real();
    kv.kvec_c[1].x -= 1.0;
    for (std::size_t i = 0; i < baseline.size(); ++i)
    {
        EXPECT_LT(std::abs(baseline[i] - unwrapped[i]), 1e-12);
    }

    std::vector<ModuleBase::ComplexMatrix> adjoints(2, ModuleBase::ComplexMatrix(spinor_size, spinor_size));
    const std::vector<int> right_k = {1, 0};
    for (int k = 0; k < 2; ++k)
    {
        for (int row = 0; row < spinor_size; ++row)
        {
            for (int col = 0; col < spinor_size; ++col)
            {
                adjoints[k](row, col) = C(std::sin(0.13 * (1 + row + 2 * col + k)),
                                          std::cos(0.17 * (2 + 3 * row + col + k)));
            }
        }
    }
    for (int atom = 0; atom < 2; ++atom)
    {
        const auto contracted = real_link.contract_second_order_link_derivatives(
            cell, dk, spinor_layout, kv, right_k, adjoints, atom, true);
        const auto serial = real_link.contract_second_order_link_derivatives(
            cell, dk, spinor_layout, kv, right_k, adjoints, atom, false);
        for (int cart = 0; cart < 3; ++cart)
        {
            double reference = 0.0;
            for (int k = 0; k < 2; ++k)
            {
                const auto derivative = real_link.second_order_link_derivative(
                    cell, right_k[k], dk, spinor_layout, kv, atom, cart);
                for (int col = 0; col < spinor_layout.ncol; ++col)
                {
                    for (int row = 0; row < spinor_layout.nrow; ++row)
                    {
                        const auto weight = adjoints[k](spinor_layout.local2global_row(row),
                                                        spinor_layout.local2global_col(col));
                        reference += std::real(std::conj(weight) * derivative[col * spinor_layout.nrow + row]);
                    }
                }
            }
            EXPECT_NEAR(contracted[cart], reference, 1e-11 * (1.0 + std::abs(reference)));
            EXPECT_DOUBLE_EQ(contracted[cart], serial[cart]);
        }
    }
    double error_coarse = 0.0;
    double error_refined = 0.0;
    double nonzero_derivative = 0.0;
    for (int cart = 0; cart < 3; ++cart)
    {
        static_cast<void>(evaluate_real());
        const auto first = real_link.second_order_link_derivative(cell, 1, dk, spinor_layout, kv, 0, cart);
        const auto second = real_link.second_order_link_derivative(cell, 1, dk, spinor_layout, kv, 1, cart);
        for (std::size_t i = 0; i < baseline.size(); ++i)
        {
            const C total = C(0.0, -dk[cart] * cell.tpiba) * baseline[i];
            EXPECT_LT(std::abs(first[i] + second[i] - total), 2e-13);
        }
        for (int atom = 0; atom < 2; ++atom)
        {
            const auto& derivative = atom == 0 ? first : second;
            const double reference_position = species.tau[atom][cart];
            for (const double step : {0.001, 0.0001})
            {
                species.tau[atom][cart] = reference_position + step / cell.lat0;
                const auto plus = evaluate_real();
                species.tau[atom][cart] = reference_position - step / cell.lat0;
                const auto minus = evaluate_real();
                species.tau[atom][cart] = reference_position;
                for (std::size_t i = 0; i < derivative.size(); ++i)
                {
                    const C difference = (plus[i] - minus[i]) / (2.0 * step);
                    const double error = std::abs(derivative[i] - difference);
                    double& largest = step == 0.001 ? error_coarse : error_refined;
                    largest = std::max(largest, error);
                    nonzero_derivative = std::max(nonzero_derivative, std::abs(derivative[i]));
                }
            }
        }
    }
    const double local_errors[3] = {error_coarse, error_refined, nonzero_derivative};
    double errors[3] = {};
    Parallel_Reduce::reduce_comm(local_errors, errors, 3, MPI_MAX, spinor_layout.comm());
    EXPECT_GT(errors[2], 0.1);
    EXPECT_LT(errors[1], 2e-7);
    EXPECT_LT(errors[1], 0.1 * errors[0]);
    std::cout << "SecondOrderNALinkDerivative coarse=" << errors[0] << " fine=" << errors[1]
              << " max_derivative=" << errors[2] << " ranks=" << ranks << std::endl;
}

template <typename Fn>
void UnkOverlapLcaoTest::with_lcao_input(const double nelec, const int nbands, Fn&& body)
{
    auto& input = const_cast<Input_para&>(PARAM.inp);
    const Input_para saved = input;
    input.basis_type = "lcao";
    input.nspin = 1;
    input.nelec = nelec;
    input.nbands = nbands;
    body();
    input = saved;
}

void UnkOverlapLcaoTest::check_polarization_output()
{
    with_lcao_input(2.0, 2, [&]() {
        cell.omega = 12.0;
        cell.G = ModuleBase::Matrix3(1., 0., 0., 0., 1., 0., 0., 0., 1.);
        cell.atoms[0].ncpp.zv = 2.0;
        kv.nmp[0] = 1;
        kv.nmp[1] = 1;
        kv.nmp[2] = 1;
        kv.set_nkstot(1);
        kv.kvec_c = {V(0., 0., 0.)};
        berryphase phase(&pv);
        auto& target = phase.lcao_method;
        target.orbital_info_ = link.orbital_info_;
        target.orb1_orb2_R = link.orb1_orb2_R;
        target.psi_psi = link.psi_psi;
        target.psi_r_psi = link.psi_r_psi;
        target.psi_rr_psi = link.psi_rr_psi;
        target.capture_cell_geometry(cell);
        target.capture_integral_layout(pv);
        target.set_endpoint_vector_potential(V(.02, -.03, .01));
        const std::vector<int> ngk(1, pv.nrow);
        psi::Psi<C> states(1, pv.ncol, pv.nrow, ngk, true);
        for (int col = 0; col < pv.ncol; ++col)
        {
            const int band = pv.local2global_col(col);
            for (int row = 0; row < pv.nrow; ++row)
            {
                const int basis = pv.local2global_row(row);
                states(0, col, row) = C(0.2 + 0.03 * basis + 0.01 * band, 0.04 * basis);
            }
        }
        // The production loop must reproduce three independent direction calls,
        // including repeated output on one persistent Berry object after q changes.
        for (int order : {1, 2})
        {
            target.link_order_ = order;
            target.invalidate_overlap_cache();
            std::ostringstream all;
            phase.GDIR = 0;
            phase.Macroscopic_polarization(cell, 0, &states, nullptr, nullptr, kv, all);
            const auto text = all.str();
            EXPECT_NE(text.find("TOTAL CARTESIAN POLARIZATION"), std::string::npos);
            EXPECT_EQ(text.find("nan"), std::string::npos);
            std::size_t position = text.find(" VALUES OF POLARIZATION");
            for (int direction = 1; direction <= 3; ++direction)
            {
                std::ostringstream single;
                phase.GDIR = direction;
                phase.Macroscopic_polarization(cell, 0, &states, nullptr, nullptr, kv, single);
                const auto one = single.str();
                const auto begin = one.find(" VALUES OF POLARIZATION");
                const auto block = one.substr(begin);
                EXPECT_EQ(text.substr(position, block.size()), block);
                position += block.size();
                phase.set_kpoints(kv, direction);
                const V reciprocal[3] = {V(1., 0., 0.), V(0., 1., 0.), V(0., 0., 1.)};
                const auto determinant = target.det_berryphase(
                    cell, 0, 0, reciprocal[direction - 1], 1, pv, &states, kv);
                const double expected = std::arg(determinant);
                const double actual = phase.stringPhase(cell, 0, 1, 0, &states, nullptr, nullptr, kv);
                EXPECT_NEAR(actual, expected, 1e-14);
            }
            std::ostringstream second;
            phase.GDIR = 0;
            phase.Macroscopic_polarization(cell, 0, &states, nullptr, nullptr, kv, second);
            EXPECT_EQ(second.str(), text);
        }
    });
}

TEST_F(UnkOverlapLcaoTest, AllDirectionOutputMatchesSingleCallsAndSingletonClosure)
{
    check_polarization_output();
}

void UnkOverlapLcaoTest::check_distributed_string_phases()
{
    with_lcao_input(4.0, 4, [&]() {
        unsetenv("ABACUS_BERRY_DISTRIBUTED");
        // Oblique cell (inherited from SetUp: a1=(1,.2,0), a2=(-.1,.9,.2), a3=(.1,0,1.1))
        // with matching oblique reciprocal lattice G = (A^{-1})^T.
        const ModuleBase::Matrix3 lat(
            cell.a1.x, cell.a1.y, cell.a1.z,
            cell.a2.x, cell.a2.y, cell.a2.z,
            cell.a3.x, cell.a3.y, cell.a3.z);
        cell.G = lat.Inverse().Transpose();
        cell.omega = std::abs(lat.Det()) * cell.lat0 * cell.lat0 * cell.lat0;
        cell.atoms[0].ncpp.zv = 2.0;
        const V b1(cell.G.e11, cell.G.e12, cell.G.e13);
        const V b2(cell.G.e21, cell.G.e22, cell.G.e23);
        const V b3(cell.G.e31, cell.G.e32, cell.G.e33);
        kv.nmp[0] = 2;
        kv.nmp[1] = 2;
        kv.nmp[2] = 1;
        kv.set_nks(4);
        kv.set_nkstot(4);
        kv.kvec_d = {V(0.0, 0.0, 0.0), V(0.5, 0.0, 0.0), V(0.0, 0.5, 0.0), V(0.5, 0.5, 0.0)};
        kv.kvec_c = {V(0.0, 0.0, 0.0), b1 * 0.5, b2 * 0.5, (b1 + b2) * 0.5};
        kv.isk.assign(4, 0);
        kv.ngk.assign(4, pv.nrow);

        berryphase phase(&pv);
        auto& target = phase.lcao_method;
        target.orbital_info_ = link.orbital_info_;
        target.orb1_orb2_R = link.orb1_orb2_R;
        target.psi_psi = link.psi_psi;
        target.psi_r_psi = link.psi_r_psi;
        target.psi_rr_psi = link.psi_rr_psi;
        target.capture_cell_geometry(cell);
        target.capture_integral_layout(pv);
        target.set_endpoint_vector_potential(V(0.03, -0.02, 0.01));

        const std::vector<int> ngk(4, pv.nrow);
        psi::Psi<C> states(4, pv.ncol, pv.nrow, ngk, true);
        for (int ik = 0; ik < 4; ++ik)
        {
            for (int col = 0; col < pv.ncol; ++col)
            {
                const int band = pv.local2global_col(col);
                for (int row = 0; row < pv.nrow; ++row)
                {
                    const int basis = pv.local2global_row(row);
                    const double diag = (basis == band) ? 1.0 : 0.0;
                    states(ik, col, row) = C(diag + 0.07 * basis - 0.05 * band + 0.02 * ik,
                                             0.03 * basis * (band + 1) - 0.04 * ik);
                }
            }
        }

        const V reciprocal[3] = {b1, b2, b3};
        for (int order : {1, 2})
        {
            target.link_order_ = order;
            target.invalidate_overlap_cache();
            // Exercise all 3 directions: boundary-crossing strings (dir 1,2) and single-point closure (dir 3).
            phase.GDIR = 0;
            std::ostringstream fast_out;
            phase.Macroscopic_polarization(cell, 0, &states, nullptr, nullptr, kv, fast_out);

            setenv("ABACUS_BERRY_DISTRIBUTED", "0", 1);
            std::ostringstream ref_out;
            phase.Macroscopic_polarization(cell, 0, &states, nullptr, nullptr, kv, ref_out);
            unsetenv("ABACUS_BERRY_DISTRIBUTED");
            EXPECT_NE(fast_out.str().find("TOTAL CARTESIAN POLARIZATION"), std::string::npos);
            EXPECT_EQ(fast_out.str().find("nan"), std::string::npos);

            for (int dir : {1, 2, 3})
            {
                std::vector<double> fast_phik;
                phase.set_kpoints(kv, dir);
                const V dk = phase.nppstr == 2
                                 ? reciprocal[dir - 1]
                                 : (kv.kvec_c[phase.k_index[0][1]] - kv.kvec_c[phase.k_index[0][0]]);
                EXPECT_TRUE(target.compute_string_phases_lcao(
                    cell, phase.k_index, phase.nppstr, dk, 2, pv, &states, kv, fast_phik));
                ASSERT_EQ(static_cast<int>(fast_phik.size()), phase.total_string);
                for (int s = 0; s < phase.total_string; ++s)
                {
                    const double ref_phase = phase.stringPhase(cell, s, 2, 0, &states, nullptr, nullptr, kv);
                    EXPECT_NEAR(fast_phik[s], ref_phase, 1e-13);
                }
            }
        }

        // Singular wavefunction (all zeros) must reject cleanly without silently writing NaN.
        psi::Psi<C> zero_states(4, pv.ncol, pv.nrow, ngk, true);
        for (int ik = 0; ik < 4; ++ik)
        {
            for (int col = 0; col < pv.ncol; ++col)
            {
                for (int row = 0; row < pv.nrow; ++row)
                {
                    zero_states(ik, col, row) = C(0.0, 0.0);
                }
            }
        }
        phase.set_kpoints(kv, 1);
        const V dk = kv.kvec_c[phase.k_index[0][1]] - kv.kvec_c[phase.k_index[0][0]];
        std::vector<double> untouched = {42.0};
        EXPECT_FALSE(target.compute_string_phases_lcao(
            cell, phase.k_index, phase.nppstr, dk, 2, pv, &zero_states, kv, untouched));
        EXPECT_EQ(untouched.size(), 1U);
        EXPECT_DOUBLE_EQ(untouched[0], 42.0);
        EXPECT_FALSE(target.compute_string_phases_lcao(
            cell, phase.k_index, phase.nppstr, dk, 2, pv, nullptr, kv, untouched));
    });
}

TEST_F(UnkOverlapLcaoTest, DistributedStringPhasesMatchScalapackPathAcrossOrders)
{
    check_distributed_string_phases();
}

int main(int argc,char** argv)
{
    MPI_Init(&argc,&argv);
    ::testing::InitGoogleTest(&argc,argv);
    const int result=RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}
