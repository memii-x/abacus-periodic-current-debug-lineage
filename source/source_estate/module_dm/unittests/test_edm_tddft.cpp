#include "source_estate/module_dm/edm_tddft.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_lcao/module_rt/unitary_endpoint_hamilt.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <limits>

namespace
{
using Complex = std::complex<double>;
using Dense = std::vector<Complex>;

Dense product(const Dense& a, const Dense& b)
{
    Dense result(4, 0.0);
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            for (int inner = 0; inner < 2; ++inner)
            {
                result[row + 2 * col] += a[row + 2 * inner] * b[inner + 2 * col];
            }
        }
    }
    return result;
}

Dense transpose(const Dense& a)
{
    return {a[0], a[2], a[1], a[3]};
}

Dense conjugate(const Dense& a)
{
    Dense result = a;
    for (auto& value : result) { value = std::conj(value); }
    return result;
}

Dense energy_reference(const Dense& h, const Dense& s, const Dense& q)
{
    const Complex determinant = s[0] * s[3] - s[1] * s[2];
    const Dense inverse = {s[3] / determinant, -s[1] / determinant,
                           -s[2] / determinant, s[0] / determinant};
    const Dense hs = product(h, inverse);
    const Dense sh = product(inverse, h);
    const Dense hs_transposed = transpose(hs);
    const Dense sh_transposed = transpose(sh);
    const Dense left = product(hs_transposed, q);
    const Dense right = product(q, sh_transposed);
    Dense result(4);
    for (int i = 0; i < 4; ++i) { result[i] = 0.5 * (left[i] + right[i]); }
    return result;
}

Dense local_matrix(const Dense& dense, const Parallel_Orbitals& pv)
{
    Dense result(pv.get_local_size());
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            if (pv.in_this_processor(row, col))
            {
                const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                result[index] = dense[row + 2 * col];
            }
        }
    }
    return result;
}

// Supplies independently constructed endpoint matrices to the real EDMK producer.
class EndpointMatrices : public hamilt::Hamilt<Complex>
{
public:
    explicit EndpointMatrices(const Parallel_Orbitals& pv) : pv_(pv) {}

    void append(const Dense& h, const Dense& s)
    {
        const Dense local_h = local_matrix(h, pv_);
        const Dense local_s = local_matrix(s, pv_);
        h_.push_back(local_h);
        s_.push_back(local_s);
    }

    void updateHk(const int ik) override { active_ = ik; }

    void matrix(hamilt::MatrixBlock<Complex>& h, hamilt::MatrixBlock<Complex>& s) override
    {
        h.p = h_.at(active_).data();
        s.p = s_.at(active_).data();
        h.row = s.row = pv_.get_row_size();
        h.col = s.col = pv_.get_col_size();
        h.desc = s.desc = pv_.desc;
    }

private:
    const Parallel_Orbitals& pv_;
    std::vector<Dense> h_;
    std::vector<Dense> s_;
    int active_ = 0;
};

struct ColumnGridOwner
{
    int context = -1;
    ~ColumnGridOwner() { if (context >= 0) { Cblacs_gridexit(context); } }
};

void check_actual_energy_covariance(const int channels, const bool column_grid)
{
    ColumnGridOwner grid;
    Parallel_Orbitals pv;
    if (column_grid)
    {
        int rank = 0;
        int size = 0;
        Cblacs_pinfo(&rank,&size);
        Cblacs_get(-1,0,&grid.context);
        std::vector<int> ranks(size);
        for (int i = 0; i < size; ++i) { ranks[i] = size-1-i; }
        const int rows = 1;
        Cblacs_gridmap(&grid.context,ranks.data(),rows,rows,size);
        pv.set(2,2,1,grid.context);
    }
    else { pv.init(2, 2, 1, MPI_COMM_WORLD); }
    const Dense m = {0.0, Complex(0, 1), 1.0, 0.0};
    const Dense identity = {1.0, 0.0, 0.0, 1.0};
    ModuleSymmetry::Symmetry_rotation_k sewing;
    const Dense local_m = local_matrix(m, pv);
    const Dense local_identity = local_matrix(identity, pv);
    sewing.set_density_rotations_for_testing({{{0, local_identity}, {1, local_m}}}, {{0}}, 2, channels);
    K_Vectors representatives;
    representatives.para_k.kpar = 1;
    representatives.set_nks(channels);
    representatives.set_nkstot(channels);
    for (int spin = 0; spin < channels; ++spin) { representatives.ik2iktot.push_back(spin); }
    representatives.kstars = {{{0, {0.125, 0, 0}}, {1, {-0.125, 0, 0}}}};
    K_Vectors::UnitaryStarMap map;
    map.full_points = {{-0.125, 0, 0}, {0.125, 0, 0}};
    map.full_weights = {0.5, 0.5};
    map.representative_points = {{0.125, 0, 0}};
    map.representative_indices = {0, 0};
    map.member_operations = {1, 0};
    map.restoration_indices = {1, 0};
    map.star_sizes = {2};
    map.permitted_operations = {0, 1};
    K_Vectors full_grid;
    full_grid.set_nks(2 * channels);
    full_grid.para_k.kpar = 1;
    for (int spin = 0; spin < channels; ++spin)
    {
        for (const auto& point : map.full_points)
        {
            full_grid.kvec_d.push_back(point);
            full_grid.isk.push_back(spin);
        }
    }
    module_dm::Setup_DM<Complex> rep;
    module_dm::Setup_DM<Complex> full;
    const int rep_count = 1;
    const int full_count = 2;
    rep.dm = new module_dm::DensityMatrix<Complex, double>(&pv, channels, map.representative_points,
                                                          rep_count, channels);
    full.dm = new module_dm::DensityMatrix<Complex, double>(&pv, channels, map.full_points,
                                                           full_count, channels);
    EndpointMatrices rep_endpoint(pv);
    std::vector<Dense> full_h;
    std::vector<Dense> full_s;
    std::vector<Dense> coefficients;
    ModuleBase::matrix weights(channels, 2);
    std::vector<Dense> expected_rep;
    std::vector<Dense> expected_full;
    const Dense mt = transpose(m);
    const Dense mc = conjugate(m);
    const Dense md = conjugate(mt);
    for (int spin = 0; spin < channels; ++spin)
    {
        const double scale = 1.0 + 0.3 * spin;
        // Positive S, complex Hermitian H/Q; H and S do not commute.
        const Dense s = {1.4, Complex(0.2, 0.1), Complex(0.2, -0.1), 1.1};
        Dense h = {0.8, Complex(0.13, -0.17), Complex(0.13, 0.17), 1.6};
        Dense q = {0.6, Complex(0.07, 0.04), Complex(0.07, -0.04), 0.25};
        for (auto& value : h) { value *= scale; }
        for (auto& value : q) { value *= scale; }
        rep_endpoint.append(h, s);
        const Dense q_local = local_matrix(q, pv);
        rep.dm->get_dmk_vec()[spin] = q_local;
        const double root = std::sqrt(q[0].real());
        const Complex lower = std::conj(q[1]) / root;
        const double diagonal = std::sqrt(q[3].real() - std::norm(lower));
        const Dense c = {root, lower, 0.0, diagonal};
        const Dense local_c = local_matrix(c, pv);
        coefficients.push_back(local_c);
        weights(spin, 0) = 1.0;
        weights(spin, 1) = 1.0;
        const Dense rep_reference = energy_reference(h, s, q);
        const Dense local_rep_reference = local_matrix(rep_reference, pv);
        expected_rep.push_back(local_rep_reference);
        // C'=M^dagger C is independently checked by actual geometry/Fourier
        // eigenproblem regression; H'=M^dagger H M, S'=M^dagger S M.
        const Dense mh = product(md, h);
        const Dense ms = product(md, s);
        const Dense member_h = product(mh, m);
        const Dense member_s = product(ms, m);
        const Dense local_member_h = local_matrix(member_h, pv);
        const Dense local_h = local_matrix(h, pv);
        const Dense local_member_s = local_matrix(member_s, pv);
        const Dense local_s = local_matrix(s, pv);
        full_h.push_back(local_member_h);
        full_h.push_back(local_h);
        full_s.push_back(local_member_s);
        full_s.push_back(local_s);
        const Dense mq = product(mt, q);
        Dense member_q = product(mq, mc);
        Dense identity_q = q;
        for (auto& value : member_q) { value *= 0.5; }
        for (auto& value : identity_q) { value *= 0.5; }
        const Dense member_reference = energy_reference(member_h, member_s, member_q);
        const Dense identity_reference = energy_reference(h, s, identity_q);
        const Dense local_member_reference = local_matrix(member_reference, pv);
        const Dense local_identity_reference = local_matrix(identity_reference, pv);
        expected_full.push_back(local_member_reference);
        expected_full.push_back(local_identity_reference);
    }
    const auto restored_q = sewing.restore_unitary_dm_full_order(representatives, map, rep.dm->get_dmk_vec(), pv);
    full.dm->get_dmk_vec() = restored_q;
    ModuleRT::UnitaryStateIdentity source;
    source.layer = ModuleRT::UnitaryStateLayer::Accepted;
    source.electronic_step = 3;
    source.scf_iteration = 4;
    source.source_version = 1;
    source.time = 0.48;
    source.a_ha.y = 0.07;
    source.sewing_generation = sewing.get_sewing_generation();
    const auto state = ModuleRT::restore_static_unitary_state(
        sewing, representatives, map, weights, coefficients, rep.dm->get_dmk_vec(), source, pv, pv);
    ModuleRT::UnitaryEndpointHamilt full_endpoint(state, source, full_grid, pv, full_h, full_s);
    full_endpoint.require_source(state);
    auto stale = source;
    ++stale.source_version;
    EXPECT_THROW(ModuleRT::UnitaryEndpointHamilt rejected(state, stale, full_grid, pv, full_h, full_s),
                 std::invalid_argument);
    stale = source;
    stale.a_ha.y += 0.01;
    EXPECT_THROW(ModuleRT::UnitaryEndpointHamilt rejected(state, stale, full_grid, pv, full_h, full_s),
                 std::invalid_argument);
    const auto original_point = full_grid.kvec_d[0];
    if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0) { full_grid.kvec_d[0].x += 0.25; }
    EXPECT_THROW(ModuleRT::UnitaryEndpointHamilt rejected(state, source, full_grid, pv, full_h, full_s),
                 std::invalid_argument);
    full_grid.kvec_d[0] = original_point;
    const Dense original_h = full_h[0];
    if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0)
    {
        const double nonfinite = std::numeric_limits<double>::quiet_NaN();
        full_h[0][0] = nonfinite;
    }
    EXPECT_THROW(ModuleRT::UnitaryEndpointHamilt rejected(state, source, full_grid, pv, full_h, full_s),
                 std::invalid_argument);
    full_h[0] = original_h;
    auto trial_source = source;
    trial_source.layer = ModuleRT::UnitaryStateLayer::Trial;
    const auto trial_state = ModuleRT::restore_static_unitary_state(
        sewing, representatives, map, weights, coefficients, rep.dm->get_dmk_vec(), trial_source, pv, pv);
    EXPECT_THROW(ModuleRT::UnitaryEndpointHamilt rejected(trial_state, trial_source, full_grid, pv, full_h, full_s),
                 std::invalid_argument);
    const auto newer_state = ModuleRT::restore_static_unitary_state(
        sewing, representatives, map, weights, coefficients, rep.dm->get_dmk_vec(), stale, pv, pv);
    EXPECT_THROW(full_endpoint.require_source(newer_state), std::invalid_argument);
    // Inputs are owned copies, not borrowed buffers or a mutable representative Hamilt.
    for (auto& block : full_h) { std::fill(block.begin(), block.end(), 0.0); }
    for (auto& block : full_s) { std::fill(block.begin(), block.end(), 0.0); }
    EXPECT_THROW(full_endpoint.updateHk(-1), std::invalid_argument);
    const int outside_grid = 2 * channels;
    EXPECT_THROW(full_endpoint.updateHk(outside_grid), std::invalid_argument);
    const int processes = pv.get_dim0() * pv.get_dim1();
    if (processes > 1)
    {
        const int different_index = pv.get_coord_row() == 0 && pv.get_coord_col() == 0 ? 0 : 1;
        EXPECT_THROW(full_endpoint.updateHk(different_index), std::invalid_argument);
    }
    const int old_descriptor_column = pv.desc[4];
    if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0) { ++pv.desc[4]; }
    EXPECT_THROW(full_endpoint.require_source(state), std::invalid_argument);
    EXPECT_THROW(full_endpoint.updateHk(0), std::invalid_argument);
    hamilt::MatrixBlock<Complex> rejected_h;
    hamilt::MatrixBlock<Complex> rejected_s;
    EXPECT_THROW(full_endpoint.matrix(rejected_h, rejected_s), std::invalid_argument);
    pv.desc[4] = old_descriptor_column;
    module_dm::edm_tddft(pv, rep, representatives, &rep_endpoint);
    module_dm::edm_tddft(pv, full, full_grid, &full_endpoint);
    std::vector<Dense> rep_energy(channels);
    for (int spin = 0; spin < channels; ++spin)
    {
        const auto& actual = rep.dm->edmk[spin];
        rep_energy[spin].assign(actual.c, actual.c + pv.get_local_size());
        for (std::size_t i = 0; i < expected_rep[spin].size(); ++i)
        {
            EXPECT_NEAR(std::abs(actual.c[i] - expected_rep[spin][i]), 0.0, 1e-12);
        }
    }
    const auto restored_energy = sewing.restore_unitary_dm_full_order(representatives, map, rep_energy, pv);
    for (int k = 0; k < 2 * channels; ++k)
    {
        for (std::size_t i = 0; i < expected_full[k].size(); ++i)
        {
            EXPECT_NEAR(std::abs(full.dm->edmk[k].c[i] - expected_full[k][i]), 0.0, 1e-12);
            EXPECT_NEAR(std::abs(full.dm->edmk[k].c[i] - restored_energy[k][i]), 0.0, 1e-12);
        }
    }
}
}

TEST(EdmTddft, ActualEndpointProducerUnitaryCovariance) { check_actual_energy_covariance(1,false); }
TEST(EdmTddft, ActualEndpointProducerIndependentSpinChannels) { check_actual_energy_covariance(2,false); }
TEST(EdmTddft, EmptyColumnBlocksAndReversedRanks) { check_actual_energy_covariance(2,true); }
