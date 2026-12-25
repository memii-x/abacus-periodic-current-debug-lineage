#include "zone_policy.h"
#include "source_lcao/module_operator_lcao/spin_projectors.h"
#include "weighted_columns.h"
#include <limits>
#include "time_density.h"
#include "source_hamilt/module_gint/local_field_window.h"
#include <vector>
#include "source_hamilt/module_gint/grid_boxes.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_estate/module_charge/charge_write_scope.h"

#include <cassert>
#include <stdexcept>

namespace
{
using namespace module_rt::zone_policy;

void check_operator_consumers()
{
    struct Input
    {
        bool td_fixed_sewing_frame = true;
        bool td_kpoint_symmetry = true;
        bool fixed_atoms = true;
        std::string device = "cpu";
        int out_hsk[1] = {};
        int out_hsr[1] = {};
        int out_dmk[1] = {};
        int out_dmr[1] = {};
        bool out_dm_npz = false;
        int out_freq_td = 5;
        int out_wfc_lcao = 2;
    } input;
    assert(history_layout(input, 1, false, 5) == History::Fixed);
    input.out_wfc_lcao = 0;
    assert(history_layout(input, 1, false, 5) == History::Fixed);
    assert(history_layout(input, 2, false, 5) == History::Dense);
    input.out_hsk[0] = 1;
    assert(history_layout(input, 1, false, 5) == History::Dense);
    input.out_hsk[0] = 0;
    input.td_fixed_sewing_frame = false;
    input.td_kpoint_symmetry = false;
    input.out_dmk[0] = 1;
    assert(history_layout(input, 2, false, 4) == History::Scalar);
    assert(history_layout(input, 2, false, 5) == History::Dense);

    const auto standard = scalar_work(true, true, 1, 65536, true, false);
    const auto full = scalar_work(true, true, 1, 65536, true, true);
    assert(standard.fixed_right && standard.track_changes);
    assert(full.fixed_right && !full.track_changes);
    assert(!scalar_work(false, true, 1, 65536, true, false).fixed_right);
    assert(!scalar_work(true, false, 1, 65536, true, false).fixed_right);
    const auto empty = scalar_work(true, false, 0, 65536, true, false);
    assert(empty.fixed_right && !empty.track_changes);
    assert(!scalar_work(true, true, 1, 65536, false, false).fixed_right);
}

void check_density_checkpoint()
{
    struct Input
    {
        struct MD { std::string md_type = "nve"; } mdp;
        std::string esolver_type = "tddft";
        std::string basis_type = "lcao";
        std::string calculation = "md";
        std::string device = "cpu";
        std::string precision = "double";
        std::string gint_precision = "double";
        std::string dft_functional = "pbe";
        std::string symmetry = "-1";
        std::string smearing_method = "fixed";
        std::string scf_algorithm = "diagonalization";
        int nspin = 1;
        int td_stype = 2;
        int kpar = 1;
        int bndpar = 1;
        bool cal_force = true;
        bool td_kpoint_symmetry = false;
        bool td_fixed_sewing_frame = false;
        bool td_orthonormalize_diagnostics = false;
        bool td_sewing_diagnostics = false;
        bool dft_plus_u = false;
        bool deepks_scf = false;
        bool cal_stress = false;
        bool imp_sol = false;
        bool mixing_dmr = false;
        bool mixing_tau = false;
        bool ocp = false;
        bool noncolin = false;
        bool lspinorb = false;
        bool fixed_atoms = false;
        bool berry_phase = false;
        int td_orthonormalize_every = 1;
    } input;
    assert(density_checkpoint(input));
    input.scf_algorithm = "imag_time";
    assert(!density_checkpoint(input));
    input.scf_algorithm = "diagonalization";
    assert(spatial_layout(input) == automatic());
    assert(scalar_endpoint(input, false, false));
    for (const char* name : {"PBE", "pbesol", "PBEsol", "lda", "pz", "pwlda"})
    {
        input.dft_functional = name;
        assert(semilocal_functional(name));
        assert(spatial_input(input));
        assert(scalar_endpoint(input, false, false));
        const bool is_pbe = lower_ascii(name) == "pbe";
        assert(density_checkpoint(input) == is_pbe);
    }
    assert(!semilocal_functional("pw"));
    for (const char* unsupported : {"hse", "pbe0", "hf", "scan", "scan0", "r2scan", "default"})
    {
        input.dft_functional = unsupported;
        assert(!semilocal_functional(unsupported));
        assert(!spatial_input(input));
        assert(!density_checkpoint(input));
        assert(!scalar_endpoint(input, false, false));
    }
    input.dft_functional = "PBEsol";
    assert(!scalar_endpoint(input, true, false));
    assert(!scalar_endpoint(input, false, true));
    input.mixing_tau = true;
    assert(!spatial_input(input));
    assert(!density_checkpoint(input));
    input.mixing_tau = false;
    input.td_fixed_sewing_frame = true;
    input.fixed_atoms = true;
    assert(automatic_frame(input));
    input.mixing_tau = true;
    assert(!automatic_frame(input));
    input.mixing_tau = false;
    input.td_fixed_sewing_frame = false;
    input.fixed_atoms = false;
    input.dft_functional = "pbe";
    input.smearing_method = "gauss";
    assert(density_checkpoint(input));
    input.smearing_method = "gaussian";
    assert(density_checkpoint(input));
    input.nspin = 2;
    assert(!density_checkpoint(input));
    input.smearing_method = "fixed";
    assert(density_checkpoint(input));
    input.kpar = 2;
    assert(!density_checkpoint(input));
    input.kpar = 1;
    input.nspin = 4;
    assert(!density_checkpoint(input));
}

void check_local_field_window()
{
    using History = ModuleGint::LocalFieldWindow;
    using Trial = ModuleGint::LocalFieldTrial;
    struct Pair
    {
        int get_row_size() const { return 1; }
        int get_col_size() const { return 2; }
    };
    struct Bank
    {
        double values[2];
        int image;
        const double* get_wrapper() const { return values; }
        std::size_t get_nnr() const { return 2; }
        std::vector<int> get_ijr_info() const { return {0, 1, image}; }
        std::size_t size_atom_pairs() const { return 1; }
        Pair get_atom_pair(int) const { return {}; }
    };
    assert(local_field_budget(262144, 1.e-6, 5, 3));
    assert(!local_field_budget(262143, 1.e-6, 5, 3));
    assert(!local_field_budget(262144, 1.e-7, 5, 3));
    assert(!local_field_budget(262144, 1.e-6, 2, 3));
    assert(!local_field_budget(262144, 1.e-6, 5, 2));
    History history;
    Bank bank{{-8., 100.}, 0};
    const auto record = [&](int step, bool end_drift, double value)
    {
        history.arrive(step, false);
        Trial trial(&history, false, 2.);
        assert(!trial.prepare(bank));
        trial.before(bank.values);
        bank.values[0] += value;
        bank.values[1] -= value;
        trial.after(bank.values);
        assert(trial.captured() && !trial.used());
        trial.accept(step, trial.vetoes(end_drift));
    };
    record(10, true, 1.);
    assert(!history.ready() && history.size() == 1);
    record(11, false, 4.);
    assert(history.ready());
    history.arrive(12, false);
    Trial first(&history, true, 2.);
    assert(first.prepare(bank));
    first.apply(bank.values);
    assert(first.used() && !first.captured());
    assert(bank.values[0] == 4. && bank.values[1] == 88.);
    // Recompute the same time on the full grid and publish only its result.
    Trial accepted(&history, false, 2.);
    assert(!accepted.prepare(bank));
    accepted.before(bank.values);
    bank.values[0] += 9.;
    bank.values[1] -= 9.;
    accepted.after(bank.values);
    accepted.accept(12, accepted.vetoes(false));
    history.arrive(13, false);
    Trial quadratic(&history, true, 2.);
    assert(quadratic.prepare(bank));
    quadratic.apply(bank.values);
    assert(bank.values[0] == 29. && bank.values[1] == 63.);
    ++bank.image;
    Trial changed(&history, true, 2.);
    assert(!changed.prepare(bank) && !changed.used());
    --bank.image;
    // Abandoning step 13 breaks history. A completed force endpoint can
    // predict on arrival, then seeds the next drift just like its replay.
    history.arrive(14, false);
    assert(!history.ready() && history.size() == 0);
    record(15, true, 5.);
    record(16, false, 6.);
    record(17, false, 7.);
    record(18, false, 8.);
    record(19, false, 9.);
    history.arrive(20, false);
    Trial arrival(&history, true, 2.);
    assert(arrival.prepare(bank));
    Trial exact(&history, false, 2.);
    assert(!exact.prepare(bank));
    exact.before(bank.values);
    bank.values[0] += 10.;
    exact.after(bank.values);
    exact.accept(20, exact.vetoes(true));
    assert(!history.ready() && history.size() == 1);
    record(21, false, 11.);
    assert(history.ready());
    history.arrive(22, true);
    assert(history.size() == 0);
    record(25, true, 1.);
    record(26, false, 3.);
    history.arrive(27, false);
    Trial local(&history, false, 2.);
    assert(!local.prepare(bank));
    local.before(bank.values);
    local.after(bank.values);
    auto veto = local.vetoes(false);
    assert(!veto[0] && !veto[1]);
    veto[0] = 1; // Another rank could not capture the full matrix.
    local.accept(27, veto);
    assert(!history.ready() && history.size() == 0);
    assert(Trial::valid_residual(0.));
    assert(Trial::valid_residual(1.e-2));
    assert(!Trial::valid_residual(-1.));
    assert(!Trial::valid_residual(std::numeric_limits<double>::infinity()));
    assert(!Trial::valid_residual(std::numeric_limits<double>::quiet_NaN()));
}

void check_time_seed()
{
    namespace td = module_rt::time_density;
    struct Pulse
    {
        bool td_vext;
        std::vector<int> td_ttype;
        std::vector<double> td_gauss_freq;
        double td_dt;
        int td_tstart;
        int td_tend;
        std::vector<double> td_gauss_amp;
        std::string init_chg;
        std::vector<int> out_chg;
        std::vector<int> out_pot;
    };
    Pulse pulse{true, {0}, {1.7}, 0.01, 1, 12, {0.1}, "file", {0}, {0}};
    Pulse delayed = pulse;
    delayed.td_tstart = 101;
    delayed.td_tend = 200;
    assert(!td::available(delayed, 100, 3, 1.e-6));
    assert(td::available(delayed, 101, 3, 1.e-6));
    assert(td::available(pulse, 6, 3, 1.e-6));
    assert(!td::available(pulse, 6, 3, 1.e-5));
    assert(!td::available(pulse, 6, 2, 1.e-8));
    assert(!td::available(pulse, 2, 3, 1.e-8));
    assert(!td::available(pulse, 13, 3, 1.e-8));
    pulse.out_chg[0] = 2;
    assert(!td::available(pulse, 6, 3, 1.e-8));
    pulse.out_chg[0] = 0;
    pulse.out_pot[0] = 3;
    assert(!td::available(pulse, 6, 3, 1.e-8));
    pulse.out_pot[0] = 0;
    pulse.init_chg = "dm_no_renormalize";
    assert(!td::available(pulse, 6, 3, 1.e-8));
    pulse.init_chg = "file";
    pulse.td_gauss_amp[0] = 0.0;
    assert(!td::available(pulse, 6, 3, 1.e-8));
    pulse.td_gauss_amp[0] = 0.1;
    assert(td::available(pulse, 6, 3, 1.e-8));
    pulse.td_ttype.push_back(0);
    assert(!td::available(pulse, 6, 3, 1.e-8));

    // The predictor acts on a volume-scaled difference, not the moving
    // atomic contribution. The displaced ionic fit need not be linear.
    for (double freq : {0.0, 1.7, 3.0})
    {
        const double theta = 2.0 * std::acos(-1.0) * freq * pulse.td_dt;
        const auto value = [=](double t) {
            return freq == 0.0 ? 2.0 + t * t : 0.7 + std::sin(0.2 + t * theta);
        };
        const double a = value(3);
        const double b = value(2);
        const double c = value(1);
        double rho = 0.3 + (a + 0.92 * (a - b) - 0.11 * (b - c)) / 17.0;
        td::correct(&rho, &a, &b, &c, 1, 17.0, 0.92, -0.11, td::coefficient(freq, pulse.td_dt));
        assert(std::abs(rho - (0.3 + value(4) / 17.0)) < 1.e-13);
    }
}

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
    for (int ranks : {4, 8, 16})
    {
        assert(cuts.plan(ranks, src, dst));
        assert(cuts.worth_exchange(src, dst));
        assert(!cuts.worth_exchange(src, src));
        int volume = 0;
        long long retained = 0;
        for (int r = 0; r < ranks; ++r)
        {
            volume += dst[r].volume();
            retained += src[r].overlap(dst[r]).volume();
            assert(dst[r].lo[2] >= 4 && dst[r].hi[2] <= 12);
            for (int j = 0; j < r; ++j) { assert(!dst[r].overlap(dst[j]).volume()); }
        }
        assert(volume == 8 * 8 * 8);
        // On a small grid compare the optimized assignment with exhaustive matching.
        if (ranks <= 8)
        {
            std::vector<int> order;
            for (int r = 0; r < ranks; ++r) { order.push_back(r); }
            do
            {
                long long alternative = 0;
                for (int r = 0; r < ranks; ++r) { alternative += src[r].overlap(dst[order[r]]).volume(); }
                assert(alternative <= retained);
            } while (std::next_permutation(order.begin(), order.end()));
        }
    }
    assert(!cuts.plan(6, src, dst));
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
        for (const auto missing : {TrialDensity, Conflict, Operator, Layout, Occupations})
        {
            votes[missing] = 1;
            const auto decision = select(votes);
            assert(decision.path == Path::Host);
            assert(decision.reason != Reason::None);
            assert(description(decision.reason)[0]);
            votes[missing] = 0;
        }
        votes[Operator] = 1;
        assert(select(votes).reason == Reason::Operator);
        assert(std::strcmp(description(Reason::Operator), "unsupported_operator") == 0);
        votes[Operator] = 0;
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
    check_density_checkpoint();
    check_operator_consumers();
    assert(interval_request(nullptr, true) == Reuse::Both);
    assert(interval_request(nullptr, false) == Reuse::None);
    assert(interval_request("bad", true) == Reuse::Invalid);
    for (const auto mode : {Reuse::None, Reuse::Fold, Reuse::Right, Reuse::Series, Reuse::Plane, Reuse::Both})
    {
        assert(interval_request(interval_name(mode), true) == mode);
    }
    struct Weights
    {
        int nr, nc;
        double values[6];
        double operator()(int k, int b) const { return values[k * nc + b]; }
    };
    Weights w{2, 3, {0.5, 0.0, 0.0, 0.25, 1.e-18, 0.0}};
    std::vector<int> widths;
    assert(module_rt::weighted_columns(w, &widths) == 2);
    assert(widths == std::vector<int>({1, 2}));
    w.values[2] = 0.25;
    assert(module_rt::weighted_columns(w, nullptr) == 0);
    w.values[2] = 0.0;
    for (double invalid : {0.0, -0.25, std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::quiet_NaN()})
    {
        w.values[0] = invalid;
        assert(module_rt::weighted_columns(w, nullptr) == 0);
    }
    check_time_seed();
    check_local_field_window();
    using Output = module_charge::ChargeWriteScope;
    assert(!Output::gather(2, 4, 1000));
    {
        Output md(true);
        assert(Output::gather(1, 4, 1000));
        assert(Output::gather(2, 2, 1000));
        assert(!Output::gather(2, 1, 1000));
        assert(Output::gather(4, 4, 1000));
        assert(!Output::gather(4, 1, 1000));
        assert(!Output::gather(3, 4, 1000));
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
    {
        Scope spin(Scope::Family::Spinor);
        assert(Scope::spinor() && !Scope::enabled() && !Scope::fixed());
        using hamilt::spin_projectors::paired;
        assert(paired({}, 2) && paired({2, 3, 0, 1}, 2));
        assert(!paired({0}, 2) && !paired({0, 2}, 2));
        assert(!paired({1, 2}, 2) && !paired({-2, -1}, 2));
        assert(!paired({0, 1, 4, 5}, 2));
    }
    assert(!Scope::spinor());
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
    assert(interior_budget(262143, 1.e-8, 4) == 0);
    assert(interior_budget(262144, 1.e-8, 4) == 2);
    assert(interior_budget(262144, 1.e-9, 4) == 2);
    assert(interior_budget(262144, 1.e-9, 3) == 1);
    assert(interior_budget(262144, 1.e-8, 2) == 0);
    assert(interior_budget(1000000, 1.e-10, 6) == 0);
    assert(interior_budget(1000000, 1.e-7, 6) == 0);
    assert(!interior_work(1, 2, 80.0 * 1.e-8, 1.e-8));
    assert(interior_work(1, 2, 81.0 * 1.e-8, 1.e-8));
    assert(!interior_work(2, 2, 20.0 * 1.e-9, 1.e-9));
    assert(interior_work(2, 2, 21.0 * 1.e-9, 1.e-9));
    assert(!interior_work(2, 1, 1.0, 1.e-9));
    assert(!interior_work(1, 2, 1.0, 0.0));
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
    // Live XC operator traits (1=LDA, 2=GGA) vs mGGA/hybrid/EXX/tau/Laplacian.
    assert(semilocal_operator(1, false, false, false, false));
    assert(semilocal_operator(2, false, false, false, false));
    assert(!semilocal_operator(0, false, false, false, false));
    assert(!semilocal_operator(3, false, false, false, false));
    assert(!semilocal_operator(4, false, false, false, false));
    assert(!semilocal_operator(5, false, false, false, false));
    assert(!semilocal_operator(2, true, false, false, false));
    assert(!semilocal_operator(2, false, true, false, false));
    assert(!semilocal_operator(2, false, false, true, false));
    assert(!semilocal_operator(2, false, false, false, true));
    // Static onsite DFT+U (dft_plus_u==1) vs legacy dft_plus_u==2 and stateful U options.
    assert(static_onsite_u(1, false, 0.0, 0, false));
    assert(!static_onsite_u(0, false, 0.0, 0, false));
    assert(!static_onsite_u(2, false, 0.0, 0, false));
    assert(!static_onsite_u(1, true, 0.0, 0, false));
    assert(!static_onsite_u(1, false, 1.0, 0, false));
    assert(!static_onsite_u(1, false, 0.0, 1, false));
    assert(!static_onsite_u(1, false, 0.0, 2, false));
    assert(!static_onsite_u(1, false, 0.0, 0, true));
    // Non-negative smearing methods exclude MP1/MP2 (which can yield negative weights).
    for (const char* pos : {"gauss", "gaussian", "GAUSS", "fd", "fermi-dirac", "mv", "cold", "marzari-vanderbilt"})
    {
        assert(nonnegative_smearing(pos));
        assert(frozen_positive_smearing(pos, 1, true, true));
    }
    for (const char* excl : {"mp", "methfessel-paxton", "mp2", "mp3", "fixed", "unknown"})
    {
        assert(!nonnegative_smearing(excl));
        assert(!frozen_positive_smearing(excl, 1, true, true));
    }
    check_consumers();
    check_grid_exchange();
    check_automatic();
    check_motion();
    check_manual();
    return 0;
}
