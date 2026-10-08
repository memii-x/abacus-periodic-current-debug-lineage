#include "../operator_lcao.h"
#include "source_lcao/module_rt/td_info.h"
#include "gtest/gtest.h"

#include <complex>
#include <vector>

// Link-only TD symbols: these tests use the default zero-field folding path.
// Neither OperatorLCAO::init nor its folding implementation is mocked.
TD_info* TD_info::td_vel_op = nullptr;
ModuleBase::Vector3<double> TD_info::A_prop_ha;

namespace
{
template <typename TK, typename TR>
class ControlledGridPotential : public hamilt::OperatorLCAO<TK, TR>
{
  public:
    ControlledGridPotential(hamilt::HS_Matrix_K<TK>* hsk,
                            const std::vector<ModuleBase::Vector3<double>>& points,
                            hamilt::HContainer<TR>* hr,
                            const double& potential)
        : hamilt::OperatorLCAO<TK, TR>(hsk, points, hr), potential_(potential)
    {
        this->cal_type = hamilt::calculation_type::lcao_gint;
    }

    void contributeHR() override
    {
        ++integration_calls;
        this->hR->get_atom_pair(0).get_pointer(0)[0] += TR(potential_);
    }

    int integration_calls = 0;

  private:
    const double& potential_;
};

template <typename TK, typename TR>
void check_potential_update_requires_explicit_invalidation()
{
    Parallel_Orbitals layout;
    layout.set_serial(1, 1);
    const int atom_start[1] = {0};
    layout.set_atomic_trace(atom_start, 1, 1);
    hamilt::HContainer<TR> hr(&layout);
    hamilt::AtomPair<TR> pair(0, 0, &layout);
    hr.insert_pair(pair);
    hr.allocate(nullptr, true);
    hamilt::HS_Matrix_K<TK> hk(&layout);
    const ModuleBase::Vector3<double> zero;
    const std::vector<ModuleBase::Vector3<double>> points(1, zero);
    double potential = 5.0;
    ControlledGridPotential<TK, TR> op(&hk, points, &hr, potential);

    op.init(0);
    EXPECT_EQ(op.integration_calls, 1);
    EXPECT_EQ(hk.get_hk()[0], TK(5.0));

    // A potential-object update does not invalidate the operator's HR cache.
    potential = 7.0;
    op.init(0);
    EXPECT_EQ(op.integration_calls, 1);
    EXPECT_EQ(hk.get_hk()[0], TK(5.0));
    EXPECT_EQ(hr.get_atom_pair(0).get_pointer(0)[0], TR(5.0));

    // Rebuilding must clear old HR before integrating; no cumulative 5+7.
    op.set_hr_done(false);
    op.init(0);
    EXPECT_EQ(op.integration_calls, 2);
    EXPECT_EQ(hk.get_hk()[0], TK(7.0));
    EXPECT_EQ(hr.get_atom_pair(0).get_pointer(0)[0], TR(7.0));

    op.init(0);
    EXPECT_EQ(op.integration_calls, 2);
    EXPECT_EQ(hk.get_hk()[0], TK(7.0));
}
} // namespace

TEST(OperatorLcaoCache, RealPotentialUpdateNeedsInvalidation)
{
    check_potential_update_requires_explicit_invalidation<double, double>();
}

TEST(OperatorLcaoCache, ComplexPotentialUpdateNeedsInvalidation)
{
    check_potential_update_requires_explicit_invalidation<std::complex<double>, std::complex<double>>();
}
