#include "zone_policy.h"
#include "source_hamilt/module_gint/grid_boxes.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_estate/module_charge/charge_write_scope.h"

#include <cassert>
#include <stdexcept>

namespace
{
using namespace module_rt::zone_policy;

void expect_error(const int (&votes)[Count])
{
    try
    {
        select(votes);
    }
    catch (const std::invalid_argument&)
    {
        return;
    }
    assert(false);
}

void check_consumers()
{
    struct Outputs
    {
        int out_hsk[1];
        int out_hsr[1];
        int out_dmk[1];
        int out_dmr[1];
        bool out_dm_npz;
        std::vector<int> out_pchg;
        std::vector<int> out_wfc_norm;
        std::vector<int> out_wfc_re_im;
        int out_ldos[1];
        int out_mat_dh[1];
        int out_mat_dh_vl[1];
        int out_mat_dh_vh[1];
        int out_mat_dh_vxc[1];
    };
    Outputs out{};
    assert(standard_grid_outputs(out));
    assert(!needs_matrix_output(out));
    out.out_dmk[0] = 1;
    assert(needs_matrix_output(out));
    out.out_dmk[0] = 0;
    out.out_dm_npz = true;
    assert(needs_matrix_output(out));
    out.out_mat_dh_vl[0] = 1;
    assert(!standard_grid_outputs(out));
}

void check_grid_exchange()
{
    std::vector<ModuleGint::GridBox> src;
    std::vector<ModuleGint::GridBox> dst;
    std::vector<int> film(8 * 8 * 16);
    for (int i = 0; i < static_cast<int>(film.size()); ++i)
    {
        if (i % 16 >= 4 && i % 16 < 12) { film[i] = 7; }
    }
    const ModuleGint::GridCuts cuts(8, 8, 16, film);
    for (int ranks : {4, 8})
    {
        assert(cuts.plan(ranks, src, dst));
        assert(cuts.worth_exchange(src, dst));
        assert(!cuts.worth_exchange(src, src));
    }
    const std::vector<int> bulk(8 * 8 * 15, 13);
    const ModuleGint::GridCuts dense(8, 8, 15, bulk);
    assert(!dense.plan(8, src, dst) || !dense.worth_exchange(src, dst));
    assert(!dense.plan(16, src, dst));
}

void check_automatic()
{
    for (int ranks : {1, 2, 4, 7, 8, 10, 16})
    {
        int votes[Count] = {};
        votes[Automatic] = ranks;
        votes[Ordinary] = ranks;
        assert(select(votes).path == Path::Feedback);
        for (const auto missing : {TrialDensity, Conflict, Layout, Occupations})
        {
            votes[missing] = 1;
            const auto decision = select(votes);
            assert(decision.path == Path::Host);
            assert(decision.reason != Reason::None);
            assert(description(decision.reason)[0]);
            votes[missing] = 0;
        }
        votes[Ordinary] = 0;
        votes[Representatives] = ranks;
        assert(select(votes).path == Path::Feedback);
        votes[Layout] = 1;
        assert(select(votes).reason == Reason::Layout);
        votes[Layout] = 0;
        votes[Representatives] = 0;
        assert(select(votes).reason == Reason::Frame);
        votes[Full] = ranks;
        assert(select(votes).path == Path::Feedback);
        votes[Representatives] = 1;
        expect_error(votes);
    }
}

void check_motion()
{
    assert(motion(false, true, nullptr) == Motion::Disabled);
    assert(motion(false, true, "motion") == Motion::Disabled);
    assert(motion(true, false, nullptr) == Motion::Disabled);
    assert(motion(true, false, "off") == Motion::Disabled);
    assert(motion(true, false, "motion") == Motion::Predict);
    assert(motion(true, false, "motion_exact") == Motion::Exact);
    assert(motion(true, true, nullptr) == Motion::Predict);
    assert(motion(true, true, "off") == Motion::Exact);
    assert(motion(true, true, "motion_exact") == Motion::Exact);
    assert(motion(true, true, "joint") == Motion::Disabled);
}

void check_manual()
{
    int votes[Count] = {};
    votes[Host] = 4;
    assert(select(votes).path == Path::Host);
    votes[Host] = 0;
    votes[Ordinary] = 4;
    votes[Check] = 4;
    assert(select(votes).path == Path::Check);
    votes[Check] = 0;
    votes[Feedback] = 4;
    assert(select(votes).path == Path::Feedback);
    votes[Invalid] = 1;
    expect_error(votes);
    votes[Invalid] = 0;
    votes[Automatic] = 1;
    expect_error(votes);
    votes[Automatic] = 0;
    votes[Host] = 1;
    expect_error(votes);
}
} // namespace

int main()
{
    using Output = module_charge::ChargeWriteScope;
    assert(!Output::gather(2, 4, 1000));
    {
        Output md(true);
        assert(Output::gather(1, 4, 1000));
        assert(Output::gather(2, 2, 1000));
        assert(!Output::gather(2, 1, 1000));
        assert(!Output::gather(4, 4, 1000));
        assert(!Output::gather(1, 4, std::numeric_limits<int>::max()));
        {
            Output nested;
            assert(!Output::gather(1, 4, 1000));
        }
        assert(Output::gather(2, 4, 1000));
    }
    assert(!Output::gather(1, 4, 1000));
    using Scope = ModuleBase::SpatialKernelScope;
    assert(!Scope::enabled());
    {
        Scope outer(true);
        assert(Scope::use(nullptr, "lines"));
        assert(!Scope::use("off", "lines"));
        {
            Scope inner(false);
            assert(!Scope::enabled());
            assert(Scope::use("lines", "lines"));
        }
        assert(Scope::enabled());
    }
    assert(!Scope::enabled());
    assert(!Scope::fixed());
    {
        Scope frame(Scope::Family::FixedScalar);
        assert(!Scope::enabled());
        assert(!Scope::use(nullptr, "lines"));
        assert(Scope::use_fixed(nullptr, "endpoint"));
        assert(!Scope::use_fixed("off", "batch"));
        assert(Scope::use_fixed("real", "real"));
        {
            Scope ordinary(true);
            assert(!Scope::use_fixed(nullptr, "k"));
            assert(Scope::enabled());
        }
        assert(Scope::fixed());
    }
    assert(!Scope::fixed());
    assert(!Scope::covers(0, 0, 4));
    assert(!Scope::covers(16 * 32 * 32 - 1, 32, 16));
    assert(Scope::covers(16 * 32 * 32, 32, 16));
    assert(Scope::covers(5000, 25, 8));
    assert(conservative_fit(false, 1, 1.e-6));
    assert(!conservative_fit(false, 1, 1.e-8));
    assert(conservative_fit(true, 1, 1.e-10));
    assert(!conservative_fit(false, 4, 1.e-6));
    assert(!prefer_grid_response(208, 96 * 96 * 96));
    assert(prefer_grid_response(372, 100 * 100 * 50));
    assert(drift_fit(true, nullptr, nullptr, false));
    assert(!drift_fit(true, nullptr, nullptr, true));
    assert(drift_fit(true, "drift", nullptr, true));
    assert(!drift_fit(true, "drift", "off", true));
    const bool gaussian = frozen_gaussian("gaussian", 1, true, true);
    assert(gaussian);
    assert(frozen_gaussian("gauss", 1, true, true));
    assert(!frozen_gaussian("gaussian", 1, true, false));
    assert(!frozen_gaussian("gaussian", 1, false, true));
    assert(!frozen_gaussian("gaussian", 2, true, true));
    assert(!frozen_gaussian("gaussian", 4, true, true));
    assert(!frozen_gaussian("mp", 1, true, true));
    assert(host_trial_occupations("gaussian", true, gaussian));
    assert(host_trial_occupations("gaussian", false, gaussian));
    assert(!host_trial_occupations("gaussian", true, false));
    assert(host_trial_occupations("fixed", true, false));
    assert(!host_trial_occupations("fixed", false, false));
    assert(drift_fit(true, "drift", "motion", false));
    assert(!host_trial(8.e-6, 1.e-6));
    assert(host_trial(9.e-6, 1.e-6));
    assert(!host_trial(1.0, 0.0));
    assert(!early_residual_trial(1.0, 0.0));
    assert(!early_residual_trial(9.e-6, 1.e-8));
    assert(early_residual_trial(1.1e-5, 1.e-8));
    assert(!drift_fit(false, "drift", "motion", false));
    assert(!drift_fit(true, "contracting", nullptr, false));
    assert(!drift_fit(true, "off", "motion", false));
    assert(!drift_fit(true, nullptr, "off", false));
    assert(!drift_fit(true, nullptr, "motion_exact", false));
    assert(selected(nullptr, "real", true));
    assert(!selected("off", "real", true));
    assert(selected("real", "real", false));
    assert(!selected(nullptr, "real", false));
    assert(share_position(nullptr, true, true, true));
    assert(!share_position(nullptr, true, false, true));
    assert(!share_position(nullptr, true, true, false));
    assert(!share_position("shared", true, true, true));
    assert(!share_position("threads", false, true, true));
    assert(share_position("shared", false, false, false));
    assert(unused_edm(2, false));
    assert(!unused_edm(2, true));
    assert(!unused_edm(4, true));
    check_consumers();
    check_grid_exchange();
    check_automatic();
    check_motion();
    check_manual();
    return 0;
}
