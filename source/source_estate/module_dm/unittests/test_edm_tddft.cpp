#include "source_estate/module_dm/edm_tddft.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include <gtest/gtest.h>
#include <algorithm>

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

void check_actual_energy_covariance(const int channels)
{
    Parallel_Orbitals pv;
    pv.init(2, 2, 1, MPI_COMM_WORLD);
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
    module_dm::Setup_DM<Complex> rep;
    module_dm::Setup_DM<Complex> full;
    const int rep_count = 1;
    const int full_count = 2;
    rep.dm = new module_dm::DensityMatrix<Complex, double>(&pv, channels, map.representative_points,
                                                          rep_count, channels);
    full.dm = new module_dm::DensityMatrix<Complex, double>(&pv, channels, map.full_points,
                                                           full_count, channels);
    EndpointMatrices rep_endpoint(pv);
    EndpointMatrices full_endpoint(pv);
    std::vector<Dense> expected_rep;
    std::vector<Dense> expected_full;
    const Dense mt = transpose(m);
    const Dense mc = conjugate(m);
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
        const Dense rep_reference = energy_reference(h, s, q);
        const Dense local_rep_reference = local_matrix(rep_reference, pv);
        expected_rep.push_back(local_rep_reference);
        const Dense mh = product(mt, h);
        const Dense ms = product(mt, s);
        const Dense member_h = product(mh, mc);
        const Dense member_s = product(ms, mc);
        full_endpoint.append(member_h, member_s);
        full_endpoint.append(h, s);
        const Dense md = conjugate(mt);
        const Dense mq = product(md, q);
        Dense member_q = product(mq, m);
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

TEST(EdmTddft, ActualEndpointProducerUnitaryCovariance) { check_actual_energy_covariance(1); }
TEST(EdmTddft, ActualEndpointProducerIndependentSpinChannels) { check_actual_energy_covariance(2); }
