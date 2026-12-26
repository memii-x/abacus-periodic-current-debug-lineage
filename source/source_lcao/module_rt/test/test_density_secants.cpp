#include "source_basis/module_pw/stick_scope.h"
#include "source_base/module_fft/fft_cpu.h"
#include "source_estate/module_charge/charge_write_scope.h"
#include "source_pw/module_pwdft/force_phases.h"
#include "source_hamilt/module_gint/grid_boxes.h"
#include "source_hamilt/module_gint/panel_support.h"
#include "source_hamilt/module_gint/panel_response.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_estate/module_charge/direct_density.h"
#include "source_lcao/module_rt/ionic_substeps.h"
#include "source_lcao/module_rt/density_secants.h"
#include "source_lcao/module_rt/trial_plan.h"
#include "source_lcao/module_rt/zone_policy.h"
#include "source_io/module_ctrl/scf_output.h"
#include "source_base/parallel_comm.h"
#include "source_io/module_energy/rt_eig_stream.h"
#include "source_io/module_wf/wfc_nao_tar.h"
#include "source_io/module_current/current_streams.h"
#include <cstdio>
#include <stdexcept>
#include <gtest/gtest.h>

namespace
{
TEST(TrialPlanTest, ARequestCanOnlyConsumeTheAdjacentEndpoint)
{
    const module_rt::ElectronicStep request{17, 4, 1, 5, false, true};
    EXPECT_NO_THROW(request.validate(16));
    EXPECT_THROW(request.validate(17), std::logic_error);
    EXPECT_THROW(request.validate(15), std::logic_error);
    const module_rt::ElectronicStep replay{15, 0, 0, 1, false, false};
    EXPECT_NO_THROW(replay.validate(14));
    const module_rt::ElectronicStep force{20, 4, 4, 5, false, true};
    EXPECT_THROW(force.validate(19), std::logic_error);
}

TEST(TrialPlanTest, RejectOnlyTheUnavailableCandidate)
{
    using namespace module_rt;
    TrialVotes votes;
    EXPECT_FALSE(TrialPlan::resolve(votes).direct());
    votes.offer(TrialVotes::HostTrials, true);
    votes.offer(TrialVotes::TimeSeed, true);
    votes.offer(TrialVotes::TwoInterior, true);
    votes.offer(TrialVotes::OneInterior, true);
    EXPECT_TRUE(TrialPlan::resolve(votes).time_seed());
    EXPECT_EQ(TrialPlan::resolve(votes).interior, 0);
    votes.offer(TrialVotes::MatchingSlab, true);
    EXPECT_EQ(TrialPlan::resolve(votes).interior, 2);
    votes.veto[TrialVotes::TwoInterior] = 1;
    EXPECT_EQ(TrialPlan::resolve(votes).interior, 1);
    votes.veto[TrialVotes::TimeSeed] = 1;
    EXPECT_TRUE(TrialPlan::resolve(votes).host_trials());
    EXPECT_FALSE(TrialPlan::resolve(votes).fit());
}

TEST(TrialPlanTest, FallbackAndLastIterationRequireCompleteMaps)
{
    using namespace module_rt;
    TrialSchedule schedule;
    Input_para input;
    input.out_freq_elec = 5;
    schedule.reserve_readers(input, 4);
    schedule.ready = true;
    EXPECT_FALSE(schedule.preview(2, 4, true));
    EXPECT_FALSE(schedule.preview(2, 2, false));
    EXPECT_TRUE(schedule.preview(2, 4, false));
    schedule.advance(2, false, false, false);
    EXPECT_FALSE(schedule.preview(3, 4, false));
    EXPECT_EQ(TrialAction::Retry, classify_trial(true, false, false, true));
    EXPECT_EQ(TrialAction::Retry, classify_trial(false, true, true, false));
    EXPECT_EQ(TrialAction::Field, classify_trial(true, true, false, true));
    EXPECT_EQ(TrialAction::Panel, classify_trial(false, true, true, true));
    EXPECT_EQ(TrialAction::Full, classify_trial(false, true, false, false));
}

TEST(TrialPlanTest, ScheduledReadersAndWritersAgreeBeforeAndAfterMixing)
{
    Input_para input;
    input.scf_nmax = 4;
    for (int frequency : {1, 2, 3, 4, 5})
    {
        input.out_freq_elec = frequency;
        const ModuleIO::ScfOutput writer(input);
        module_rt::TrialSchedule schedule;
        schedule.ready = true;
        schedule.reserve_readers(input, 4);
        using module_rt::Evaluation;
        EXPECT_EQ(schedule.may_overlap_backup(4), frequency >= 4);
        EXPECT_EQ(schedule.request(2, 4, false, false), frequency > 2 ? Evaluation::Panel : Evaluation::Full);
        EXPECT_EQ(schedule.request(4, 4, false, false), Evaluation::Full);
        for (int iter = 1; iter <= 4; ++iter)
        {
            const bool due = iter % frequency == 0 || iter == 4;
            EXPECT_EQ(writer.due(iter, false), due);
            EXPECT_TRUE(writer.due(iter, true));
            EXPECT_EQ(schedule.preview(iter, 4, false), iter < frequency && iter < 4);
            if (due) { EXPECT_FALSE(schedule.permits_proposal(iter)); }
        }
        schedule.ready = false;
        EXPECT_EQ(schedule.request(1, 4, false, true), frequency > 1 ? Evaluation::Field : Evaluation::Full);
    }
    module_rt::TrialSchedule restart;
    input.restart_save = true;
    restart.reserve_readers(input, 4);
    EXPECT_FALSE(restart.permits_proposal(1));
    EXPECT_FALSE(restart.may_overlap_backup(4));
}

TEST(TrialPlanTest, PredictionChangesOnlyTheNextInput)
{
    using namespace module_rt;
    using Update = module_charge::DirectDensity;
    TrialPlan plan;
    plan.mixer = TrialPlan::Mixer::TimeSeed;
    TrialSchedule schedule;
    const TrialPlan host;
    for (bool anchor : {false, true})
    {
        // Without a time seed, a force frame and its replay must agree.
        const auto expected = anchor ? FieldMode::Rebuild : FieldMode::Off;
        EXPECT_EQ(expected, host.local_field(true, anchor, false, false));
        EXPECT_EQ(expected, host.local_field(false, anchor, false, false));
    }
    EXPECT_EQ(FieldMode::Advance, plan.local_field(true, true, false, false));
    EXPECT_EQ(FieldMode::Advance, plan.local_field(true, false, false, false));
    EXPECT_EQ(FieldMode::Rebuild, plan.local_field(false, true, false, false));
    EXPECT_EQ(FieldMode::Off, plan.local_field(true, false, true, false));
    EXPECT_EQ(FieldMode::Off, plan.local_field(true, false, false, true));
    struct Charge
    {
        int nspin = 1;
        int nrxx = 1;
        int saves = 0;
        double** rho = nullptr;
        void save_rho_before_sum_band() { ++saves; }
    } charge;
    struct Mixer
    {
        void mix_rho(Charge*) { FAIL(); }
    } mixer;
    Update regular;
    Update guess = Update::initial_guess();
    for (double residual : {0., 1.e-2})
    {
        auto* update = schedule.update_for(TrialAction::Field, plan, regular, guess);
        ASSERT_EQ(update, &guess);
        EXPECT_FALSE(update->permits_acceptance());
        update->update(charge, mixer, residual);
        EXPECT_FALSE(regular.fallback());
        EXPECT_EQ(0, regular.updates());
        EXPECT_EQ(&regular, schedule.update_for(TrialAction::Full, plan, regular, guess));
        EXPECT_TRUE(regular.permits_acceptance());
    }
    EXPECT_EQ(2, charge.saves);
    EXPECT_THROW(schedule.update_for(TrialAction::Retry, plan, regular, guess), std::logic_error);
    EXPECT_THROW(schedule.update_for(TrialAction::Field, plan, regular, regular), std::logic_error);
    plan.mixer = TrialPlan::Mixer::HostTrials;
    EXPECT_EQ(&regular, schedule.update_for(TrialAction::Panel, plan, regular, guess));
    EXPECT_FALSE(regular.permits_acceptance());
    EXPECT_EQ(nullptr, schedule.update_for(TrialAction::Full, plan, regular, guess));
}

TEST(TrialPlanTest, PreserveDistinctSecantModes)
{
    using namespace module_rt;
    TrialVotes votes;
    votes.offer(TrialVotes::Recycle, true);
    auto plan = TrialPlan::resolve(votes);
    EXPECT_TRUE(plan.fit() && plan.spectral() && plan.recycle());
    EXPECT_FALSE(plan.channels() || plan.start() || plan.contracting());
    votes.offer(TrialVotes::ReuseDrift, true);
    plan = TrialPlan::resolve(votes);
    EXPECT_TRUE(plan.channels() && plan.start() && plan.contracting() && plan.recycle());
}

TEST(EndpointReadersTest, PairedCompanionRequiresBothClocksAndNeverReplacesReplay)
{
    using Readers = module_rt::EndpointReaders;
    Input_para input;
    input.esolver_type = "tddft";
    input.basis_type = "lcao";
    input.calculation = "md";
    input.mdp.md_type = "nve";
    input.mdp.md_restart = true;
    input.mdp.md_restartfreq = 2;
    input.td_stype = 2;
    input.dft_functional = "pbe";
    input.smearing_method = "fixed";
    input.symmetry = "-1";
    input.cal_force = true;
    input.out_wfc_lcao = 2;
    input.out_app_flag = false;
    input.device = "cpu";
    input.precision = "double";
    input.gint_precision = "double";
    input.kpar = 1;
    input.bndpar = 1;
    for (int stride : {1, 2, 5})
    {
        input.estep_per_md = stride;
        input.out_freq_td = stride;
        Readers::Step step{2 * stride, 2 * stride, true, true, false, false, false, false};
        input.nspin = 1;
        EXPECT_TRUE(Readers::plan(input, step).load_density());
        EXPECT_FALSE(Readers::plan(input, step).paired());
        step.q += stride;
        EXPECT_TRUE(Readers::plan(input, step).periodic);
        EXPECT_FALSE(Readers::plan(input, step).save_density());
        step.q += stride;
        EXPECT_TRUE(Readers::plan(input, step).paired());
        input.nspin = 2;
        EXPECT_TRUE(Readers::plan(input, step).save_density());
        EXPECT_FALSE(Readers::plan(input, step).paired());
        step.exchange = true;
        EXPECT_FALSE(Readers::plan(input, step).save_density());
    }
}

TEST(EndpointReadersTest, OverwriteRequiresAnUnobservedInteriorAndAnotherFullMap)
{
    using Readers = module_rt::EndpointReaders;
    Input_para input;
    input.out_freq_td = 5;
    Readers::Step step{6, 5, false, true, false, false, false, true};
    EXPECT_TRUE(Readers::plan(input, step).skip_host_dmk);
    step.q = 10;
    EXPECT_FALSE(Readers::plan(input, step).skip_host_dmk);
    step.q = 9;
    step.next_overwrites = false;
    EXPECT_FALSE(Readers::plan(input, step).skip_host_dmk);
    step.next_overwrites = true;
    input.restart_save = true;
    EXPECT_FALSE(Readers::plan(input, step).skip_host_dmk);
}

TEST(EndpointReadersTest, NativeOperatorsAndFixedFrameHaveDistinctLifetimes)
{
    using Readers = module_rt::EndpointReaders;
    Input_para input;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.device = "cpu";
    input.ks_solver = "scalapack_gvx";
    input.kpar = 1;
    input.bndpar = 1;
    input.td_stype = 2;
    input.propagator = 3;
    input.td_orthonormalize = true;
    input.td_fixed_sewing_frame = true;
    input.symmetry = "1";
    input.nspin = 4;
    input.lspinorb = true;
    input.dft_plus_u = 1;
    input.dft_functional = "pbe";
    input.out_current = 2;
    input.cal_force = false;
    input.mdp.dump_force = false;
    input.mdp.md_restart = true;
    input.init_wfc = "file";
    input.init_wfc_file_format = "binary";
    input.init_chg = "atomic";
    input.chg_extrap = "first-order";
    input.out_freq_td = 5;
    Readers::Step step{5, 5, false, true, false, false, false, false};
    const auto join = Readers::plan(input, step);
    EXPECT_TRUE(join.replay && join.onsite);
    EXPECT_FALSE(join.load_density());
    step.q = 6;
    step.last = false;
    step.defer = true;
    EXPECT_TRUE(Readers::plan(input, step).transient());
    EXPECT_TRUE(Readers::plan(input, step).defer_fixed);
    step.q = 10;
    EXPECT_TRUE(Readers::plan(input, step).save_native);
    EXPECT_FALSE(Readers::plan(input, step).defer_fixed);
}

TEST(IonicSubstepTest, LocalWrapAndExactEndpoints)
{
    for (const double drift : {0.0, 0.05, -0.05, 1.24, -1.24})
    {
        const double start = drift > 0.0 ? 0.98 : 0.02;
        const int total = -static_cast<int>(std::floor(start + drift));
        const double end = start + drift + total;
        for (int m : {1, 2, 5, 8})
        {
            double previous = start;
            int old = 0;
            for (int j = 1; j <= m; ++j)
            {
                int image = 0;
                const double f = module_rt::substep_coordinate(end, drift, total, j, m, image);
                int crossing = 0;
                for (int visit = 0; visit < 2; ++visit)
                {
                    EXPECT_EQ(module_rt::substep_arrival(end, drift, total, j, m, crossing), f);
                    EXPECT_EQ(crossing, image - old);
                }
                EXPECT_GE(f, 0.);
                EXPECT_LT(f, 1.);
                EXPECT_NEAR(f - previous - (image-old), drift/m, 1e-15);
                previous = f;
                old = image;
            }
            EXPECT_EQ(total, old);
            EXPECT_EQ(end, previous);
        }
    }
}

TEST(ScfCheckHistoryTest, IncompleteCandidateLeavesNoSchedulingSample)
{
    module_rt::ScfCheckHistory history;
    history.step = 4;
    history.record(1, 1.e-4, false, 0.);
    EXPECT_TRUE(history.check_next(2, 2.e-6, 1.e-7, nullptr, false));
    // A peer vetoes the map. No record is published for iteration two.
    EXPECT_EQ(0., history.residual[1]);
    EXPECT_EQ(0., history.trial_seconds[1]);
    history.record(3, 2.e-8, false, 1.);
    module_rt::ScfCheckHistory next;
    next.step = 5;
    EXPECT_FALSE(next.check_next(2, 2.e-6, 1.e-7, &history, false));
}

TEST(ScfCheckHistoryTest, PreviousStepOrCurrentContractionOnly)
{
    module_rt::ScfCheckHistory a;
    a.step = 8;
    a.record(1, 1e-5, false, 1.0);
    a.record(2, 1e-6, true, 0.1);
    a.record(3, 2e-8, true, 0.25);
    a.record(4, 6e-10, false, 0.30);
    module_rt::ScfCheckHistory b;
    b.step = 9;
    b.record(1, 3e-6, false, 0.5);
    b.record(2, 6e-7, true, 0.1);
    EXPECT_FALSE(b.check_next(1, b.residual[0], 1e-8, nullptr, false));
    EXPECT_FALSE(b.check_next(2, b.residual[1], 1e-8, nullptr, false));
    EXPECT_FALSE(b.check_next(2, b.residual[1], 1e-8, &a, false));
    EXPECT_TRUE(b.check_next(2, b.residual[1], 1e-8, &a, true));
    EXPECT_FALSE(b.check_next(2, b.residual[1], 1e-9, &a, true));
    EXPECT_TRUE(b.check_next(1, b.residual[0], 1e-6, &a, false));
    b.step = 10;
    EXPECT_FALSE(b.check_next(2, b.residual[1], 1e-8, &a, true));
    b.record(3, 7e-9, true, 0.2);
    EXPECT_TRUE(b.check_next(3, b.residual[2], 1e-9, nullptr, false));
    EXPECT_FALSE(b.check_next(3, b.residual[2], 7e-9, &a, true));
    EXPECT_FALSE(b.check_next(4, b.residual[3], 1e-9, &a, true));
}

TEST(CurrentStreamsTest, BoundTheLargestRankIncludingTheLastPartialBatch)
{
    using ModuleIO::CurrentStreams;
    EXPECT_TRUE(CurrentStreams::persistent(2662, 4, 1024));
    EXPECT_FALSE(CurrentStreams::persistent(2662, 4, 512));
    EXPECT_FALSE(CurrentStreams::persistent(4097, 4, 65536));
    EXPECT_TRUE(CurrentStreams::persistent(128, 4, -1));
    EXPECT_FALSE(CurrentStreams::persistent(129, 4, -1));
}

TEST(CurrentStreamsTest, FinishAllFilesAfterOneStreamFails)
{
    ModuleIO::CurrentStreams files;
    files.prepare(2);
    int rank = 0;
#ifdef __MPI
    int size = 0;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, size, rank);
#endif
    const auto base = testing::TempDir() + "td10-current-" + std::to_string(rank);
    const std::string first = base + "-1.dat";
    const std::string second = base + "-2.dat";
    auto& bad = files.stream(0, first);
    files.stream(1, second) << "last" << std::endl;
    bad.exceptions(std::ios::goodbit);
    bad.setstate(std::ios::badbit);
    EXPECT_FALSE(files.close());
    EXPECT_TRUE(files.close());
    EXPECT_EQ(0, std::remove(first.c_str()));
    EXPECT_EQ(0, std::remove(second.c_str()));
}

TEST(CurrentStreamsTest, DeferredCloseReportsFailureAndAllowsFreshFiles)
{
    ModuleIO::CurrentStreams files;
    int rank = 0;
#ifdef __MPI
    int size = 0;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, size, rank);
#endif
    const auto prefix = testing::TempDir() + "td10-final-" + std::to_string(rank) + "-";
    files.prepare(12);
    for (int i = 0; i < 12; ++i)
    {
        files.stream(i, prefix + std::to_string(i)) << i << std::endl;
    }
    auto& bad = files.stream(1, prefix + "1");
    bad.exceptions(std::ios::goodbit);
    bad.setstate(std::ios::badbit);
    files.start_close();
    files.start_close();
    EXPECT_FALSE(files.close());
    EXPECT_TRUE(files.close());
    files.prepare(12);
    files.stream(0, prefix + "0") << 20 << std::endl;
    files.start_close();
    files.prepare(12);
    EXPECT_TRUE(files.close());
    for (int i = 0; i < 12; ++i)
    {
        const auto name = prefix + std::to_string(i);
        std::ifstream input(name);
        int value = -1;
        EXPECT_TRUE(input >> value);
        EXPECT_EQ(i, value);
        if (i == 0)
        {
            EXPECT_TRUE(input >> value);
            EXPECT_EQ(20, value);
        }
        input.close();
        EXPECT_EQ(0, std::remove(name.c_str()));
    }
}

TEST(FramePublication, PublishHistoryBeforeArchiveAndClock)
{
    using ModuleIO::wfc_tar::FrameOutput;
    FrameOutput frame;
    int published = 0;
    std::function<bool()> density = [&]() { return ++published == 1; };
    frame.on_density(density);
    EXPECT_FALSE(density);
    frame.on_archive([&]() { return ++published == 2; });
    frame.on_clock([&]() { return ++published == 3; });
    EXPECT_TRUE(frame.awaiting_density());
    EXPECT_FALSE(frame.finish_archive());
    EXPECT_FALSE(frame.finish_clock());
    EXPECT_TRUE(frame.finish_density());
    EXPECT_TRUE(frame.finish_density());
    EXPECT_FALSE(frame.awaiting_density());
    EXPECT_TRUE(frame.finish_archive());
    EXPECT_TRUE(frame.finish_clock());
    EXPECT_EQ(published, 3);
}

TEST(FramePublication, NoPublicationAfterFailedCompanion)
{
    using ModuleIO::wfc_tar::FrameOutput;
    FrameOutput frame;
    int published = 0;
    std::function<bool()> fault = []() { return false; };
    frame.on_density(fault);
    frame.on_archive([&]() { ++published; return true; });
    frame.on_clock([&]() { ++published; return true; });
    EXPECT_FALSE(frame.finish_density());
    EXPECT_FALSE(frame.finish_archive());
    EXPECT_FALSE(frame.finish_clock());
    EXPECT_EQ(published, 0);
    FrameOutput peer;
    std::function<bool()> passive;
    peer.on_density(passive);
    EXPECT_TRUE(peer.awaiting_density());
    EXPECT_TRUE(peer.finish_density());
}

TEST(RtEigStreamTest, KeepOrderForRaggedRangesAndRetryBeforeAnyWrites)
{
    const auto render = [](std::ostream& out, int first, int last)
    {
        for (int i = first; i < last; ++i) { out << i << " "; }
    };
    for (int workers : {1, 2, 3, 9})
    {
        std::ostringstream out;
        ModuleIO::RtEigStream::write_ranges(out, 5, 12, workers, render);
        EXPECT_EQ("5 6 7 8 9 10 11 ", out.str());
    }
    std::ostringstream retry;
    const auto fail_chunk = [&](std::ostream& out, int first, int last)
    {
        render(out, first, last);
        if (first > 5) { out.setstate(std::ios_base::badbit); }
    };
    ModuleIO::RtEigStream::write_ranges(retry, 5, 12, 3, fail_chunk);
    EXPECT_EQ("5 6 7 8 9 10 11 ", retry.str());
}

TEST(RtEigStreamTest, TruncateAppendFlushAndRestart)
{
    using ModuleIO::RtEigStream;
    int rank = 0;
#ifdef __MPI
    int size = 0;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, size, rank);
#endif
    const auto file = testing::TempDir() + "td10-eig-" + std::to_string(rank) + ".txt";
    std::string line;
    {
        RtEigStream run(true);
        run.begin(file, false) << "stale";
        run.begin(file, false) << "first";
        {
            RtEigStream off(false);
            EXPECT_EQ(nullptr, RtEigStream::current());
        }
        EXPECT_EQ(&run, RtEigStream::current());
        run.begin(file, true) << " second" << std::flush;
        std::ifstream check(file);
        std::getline(check, line);
        EXPECT_EQ("first second", line);
    }
    EXPECT_EQ(nullptr, RtEigStream::current());
    {
        RtEigStream restart(true);
        restart.begin(file, true) << " third";
    }
    std::ifstream check(file);
    std::getline(check, line);
    EXPECT_EQ("first second third", line);
    check.close();
    std::remove(file.c_str());
}

TEST(PanelSupportTest, PackedBlocksRemainDisjointAndAligned)
{
    using ModuleGint::PanelLayout;
    double doubles[32];
    float singles[32];
    for (int start = 0; start < 16; ++start)
    {
        auto* d = PanelLayout::start(doubles + start);
        auto* s = PanelLayout::start(singles + start);
        EXPECT_EQ(0u, reinterpret_cast<std::uintptr_t>(d) % 64);
        EXPECT_EQ(0u, reinterpret_cast<std::uintptr_t>(s) % 64);
        EXPECT_LE(d - (doubles + start), 7);
        EXPECT_LE(s - (singles + start), 15);
    }
    for (std::size_t i = 0; i < 64; ++i)
    {
        const auto first = PanelLayout::offset(i);
        EXPECT_EQ(0u, first % 16);
        for (int r : {13, 27})
        {
            for (int c : {13, 27})
            {
                const int ld = c == 13 ? 16 : 32;
                EXPECT_LE(first + r*ld, PanelLayout::offset(i + r*c));
            }
        }
    }
}

TEST(PanelSupportTest, ExtendedBlocksCoverAllResidues)
{
    using ModuleGint::PanelLayout;
    // The offset map repeats after 48 native elements (64 packed).
    for (std::size_t i = 0; i < 48; ++i)
    {
        const auto first = PanelLayout::offset(i, true);
        EXPECT_EQ(0u, first % 16);
        for (int c = 7; c <= 40; ++c)
        {
            const int ld = PanelLayout::pitch(c);
            EXPECT_GE(ld, c);
            EXPECT_LE(ld, 40);
            for (int r = 7; r <= 40; ++r)
            {
                EXPECT_LE(first + r*ld, PanelLayout::offset(i + r*c, true));
            }
        }
    }
}

TEST(PanelSupportTest, MatchesGeometricRange)
{
    for (const int rows : {1, 36, 63, 64, 65, 125})
    {
        for (int start = 0; start <= rows; ++start)
        {
            ModuleGint::PanelSupport a;
            ModuleGint::PanelSupport b;
            int lo = rows;
            int hi = -1;
            for (int m = 0; m < rows; ++m)
            {
                const bool x = m >= start;
                const bool y = (m % 3 != 2);
                if (x) { a.insert(m); }
                if (y) { b.insert(m); }
                if (x && y)
                {
                    lo = std::min(lo, m);
                    hi = m;
                }
            }
            int first = -1;
            int count = -1;
            a.overlap(b, first, count);
            ASSERT_EQ(count, hi < 0 ? 0 : hi - lo + 1);
            if (count) { ASSERT_EQ(first, lo); }
        }
    }
}

class DensitySecantsTest : public ::testing::Test
{
  protected:
#ifdef __MPI
    // The zone math test driver intentionally initializes POOL_WORLD to null.
    MPI_Comm saved = MPI_COMM_NULL;
    void SetUp() override
    {
        saved = POOL_WORLD;
        POOL_WORLD = MPI_COMM_WORLD;
    }
    void TearDown() override { POOL_WORLD = saved; }
#endif
    module_rt::DensitySecants history;
    std::vector<double> delta;
};

TEST_F(DensitySecantsTest, ExactAffineMapAndChangeOfField)
{
    // F(x) = b + diag(-.05, .02) x, first b=(1,0), then b=(3,2).
    const double zero[] = {0., 0.};
    const double first[] = {1., 0.};
    const double next[] = {.95, 0.};
    history.begin(4, 2, 4, true);
    history.observe(zero, first, true, delta, false);
    EXPECT_TRUE(delta.empty());
    history.observe(first, next, true, delta, false);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(next[0] + delta[0], 1. / 1.05, 1e-13);
    EXPECT_NEAR(delta[1], 0., 1e-13);

    history.begin(5, 2, 4, true);
    const double field[] = {3., 2.};
    history.observe(zero, field, true, delta, false);
    EXPECT_EQ(history.rank(), 1);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(field[0] + delta[0], 3. / 1.05, 1e-13);
    EXPECT_NEAR(delta[1], 0., 1e-13);

    const double x[] = {1., 1.};
    const double y[] = {2.95, 2.02};
    history.observe(x, y, true, delta, false);
    EXPECT_EQ(history.rank(), 2);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(y[0] + delta[0], 3. / 1.05, 1e-13);
    EXPECT_NEAR(y[1] + delta[1], 2. / .98, 1e-13);

    history.observe(x, y, false, delta, false);
    EXPECT_EQ(history.rank(), 2);
    EXPECT_TRUE(delta.empty());
    history.begin(7, 2, 4, true);
    EXPECT_EQ(history.rank(), 0);
    history.observe(zero, first, true, delta, false);
    history.observe(first, next, true, delta, false);
    ASSERT_EQ(history.rank(), 1);
    history.begin(8, 2, 4, false);
    EXPECT_EQ(history.rank(), 0);
}

TEST_F(DensitySecantsTest, RecycleOnlyUnmeasuredDirectionsFromOneAcceptedStep)
{
    const double zero[] = {0., 0.};
    const double unit[] = {1., 0.};
    const double next[] = {.95, 0.};
    const std::vector<int> layout = {3, 2};
    module_rt::DensitySecants saved;
    history.begin(4, 2, 4, false);
    history.observe(zero, unit, true, delta, true);
    history.observe(unit, next, false, delta, true);
    history.publish(saved, 20, layout);

    history.begin(5, 2, 4, false);
    history.recycle(&saved, 20, layout);
    const double field[] = {3., 2.};
    history.observe(zero, field, true, delta, true);
    EXPECT_EQ(history.recycled_rank(), 1);
    EXPECT_EQ(history.rank(), 0);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(field[0] + delta[0], 3. / 1.05, 1e-13);
    EXPECT_NEAR(delta[1], 0., 1e-13);

    // A new slope on the old direction supersedes that prediction.
    const double updated[] = {3.04, 2.};
    history.observe(unit, updated, true, delta, true);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(updated[0] + delta[0], 3. / .96, 1e-13);
    EXPECT_NEAR(updated[1] + delta[1], 2. / .96, 1e-13);
    history.publish(saved, 21, layout);
    EXPECT_EQ(saved.rank(), 1);
    EXPECT_EQ(saved.recycled_rank(), 0);

    history.begin(6, 2, 4, false);
    history.recycle(&saved, 20, layout);
    EXPECT_EQ(history.recycled_rank(), 0);
    history.recycle(&saved, 21, {2, 3});
    EXPECT_EQ(history.recycled_rank(), 0);
    history.begin(7, 2, 4, false);
    history.recycle(&saved, 21, layout);
    EXPECT_EQ(history.recycled_rank(), 0);
    history.recycle(nullptr, 21, layout);
    EXPECT_EQ(history.recycled_rank(), 0);
}

TEST_F(DensitySecantsTest, SampledDirectionNeverEntersNextFullHistory)
{
    using module_rt::DensitySecants;
    DensitySecants full;
    DensitySecants saved;
    DensitySecants control;
    const std::vector<int> layout{7};
    const double zero[] = {0., 0.};
    const double first[] = {1., 0.};
    const double second[] = {.9, 0.};
    const double perturbed[] = {0., 1.};
    const double sampled[] = {1., .05};
    const double orthogonal[] = {0., 1.};
    full.begin(1, 2, 4, false);
    history.begin(1, 2, 4, false);
    control.begin(1, 2, 4, false);
    // The same vectors treated as three ordinary maps produce two
    // independent directions. A numerical rank rejection cannot hide a leak.
    control.observe_channels(zero, first, true, delta);
    control.observe_channels(perturbed, sampled, true, delta);
    control.observe_channels(first, second, true, delta);
    ASSERT_EQ(control.rank(), 2);
    full.record_full(zero, first);
    history.observe_channels(zero, first, true, delta);
    history.observe_channels(perturbed, sampled, true, delta, DensitySecants::GridMap::Sampled);
    ASSERT_EQ(history.rank(), 1);
    full.record_full(first, second);
    // The first full check can still require another SCF update.
    history.observe_channels(first, second, true, delta);
    ASSERT_EQ(full.rank(), 1);
    ASSERT_EQ(history.rank(), 1);
    full.publish(saved, 1, layout);
    history.begin(2, 2, 4, false);
    history.recycle(&saved, 1, layout);
    history.observe_channels(zero, orthogonal, true, delta);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(delta[0], 0., 1.e-13);
    EXPECT_NEAR(delta[1], 0., 1.e-13);
}

TEST_F(DensitySecantsTest, RecycleChannelsRetiresTheOldDirection)
{
    const double zero[] = {0., 0.};
    const double unit[] = {1., 0.};
    const double next[] = {.95, 0.};
    const double field[] = {2., 3.};
    const double rotated[] = {0., 1.};
    const double updated[] = {2., 3.02};
    module_rt::DensitySecants saved;
    history.begin(1, 2, 4, false);
    history.observe_channels(zero, unit, true, delta);
    history.observe_channels(unit, next, false, delta);
    history.publish(saved, 1, {7});
    history.begin(2, 2, 4, false);
    history.recycle(&saved, 1, {7});
    history.observe_channels(zero, field, true, delta);
    history.observe_channels(rotated, updated, true, delta);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(updated[0] + delta[0], 2. / 1.05, 1e-13);
    EXPECT_NEAR(updated[1] + delta[1], 3. / .98, 1e-13);
    history.publish(saved, 2, {7});
    history.begin(3, 2, 4, false);
    history.recycle(&saved, 2, {7});
    history.observe_channels(zero, unit, true, delta);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(delta[0], 0., 1e-13);
    EXPECT_NEAR(delta[1], 0., 1e-13);
}

TEST_F(DensitySecantsTest, ExpandingResponseDoesNotModifyPicard)
{
    const double x = 0.;
    const double y = 1.;
    const double z = 3.;
    history.begin(1, 1, 4, false);
    history.observe(&x, &y, true, delta, false);
    history.observe(&y, &z, true, delta, false);
    EXPECT_TRUE(delta.empty());
    EXPECT_EQ(history.rank(), 0);
}

#ifdef __MPI
TEST_F(DensitySecantsTest, FitsOneCoefficientAcrossUnequalSlabs)
{
    int ranks = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD, ranks, rank);
    const int local = rank + 1;
    const auto slope = [](int r) { return r % 2 == 0 ? -.05 : .02; };
    std::vector<double> x(local, 0.);
    std::vector<double> y(local, 1.);
    std::vector<double> z(local, 1. + slope(rank));
    history.begin(2, local, 4, true);
    history.observe(x.data(), y.data(), true, delta, false);
    history.observe(y.data(), z.data(), true, delta, false);
    double numerator = 0.;
    double denominator = 0.;
    for (int r = 0; r < ranks; ++r)
    {
        const double v = 1. - slope(r);
        numerator += (r + 1) * v * slope(r);
        denominator += (r + 1) * v * v;
    }
    ASSERT_EQ(delta.size(), x.size());
    for (double d : delta)
    {
        EXPECT_NEAR(d, slope(rank) * numerator / denominator, 1e-13);
    }
}
#endif

TEST_F(DensitySecantsTest, SpectralScaleActsOnUnmeasuredDirection)
{
    const double x[] = {0., 0.};
    const double first[] = {1., 0.};
    const double next[] = {.95, 0.};
    history.begin(0, 2, 3, true);
    history.observe(x, first, true, delta, true);
    history.observe(first, next, true, delta, true);
    history.begin(1, 2, 3, true);
    const double rotated[] = {0., 1.};
    history.observe(x, rotated, true, delta, true);
    ASSERT_EQ(delta.size(), 2u);
    EXPECT_NEAR(delta[0], 0., 1.e-13);
    EXPECT_NEAR(delta[1], -.05/1.05, 1.e-13);
}
TEST_F(DensitySecantsTest, TwoDensityRangesRecoverNeutralAffineResponse)
{
    const double x[] = {1.5, 1.5, 0.02, 0.02};
    const double dr[] = {0.001, -0.001, 0.001, -0.001};
    const double slope[] = {-0.19, -0.19, 0.13, 0.13};
    double y[4];
    double z[4];
    for (int i = 0; i < 4; ++i)
    {
        y[i] = x[i] + dr[i];
        z[i] = y[i] + slope[i] * dr[i];
    }
    history.begin(1, 4, 4, false);
    history.observe_channels(x, y, true, delta);
    EXPECT_TRUE(delta.empty());
    history.observe_channels(y, z, true, delta);
    ASSERT_EQ(delta.size(), 4u);
    for (int i = 0; i < 4; ++i)
    {
        EXPECT_NEAR(z[i] + delta[i], x[i] + dr[i] / (1.0 - slope[i]), 1.e-13);
    }
    history.begin(2, 4, 4, false);
    history.observe_channels(x, y, true, delta);
    EXPECT_TRUE(delta.empty());
    EXPECT_EQ(history.rank(), 0);
    history.observe_channels(y, z, false, delta);
    EXPECT_TRUE(delta.empty());
}

TEST_F(DensitySecantsTest, ChannelChangeIsNeutralAcrossSlabs)
{
    int rank = 0;
#ifdef __MPI
    int ranks = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD, ranks, rank);
#endif
    const int n = 2 + rank;
    std::vector<double> x(n, 0.0);
    x[0] = 1.5;
    x[1] = 0.02;
    auto y = x;
    y[0] += 0.001;
    y[1] -= 0.001;
    auto z = y;
    z[0] -= 0.00015;
    z[1] += 0.00015;
    if (rank > 0)
    {
        z[1] -= 0.00005;
        z[2] += 0.00005;
    }
    history.begin(1, n, 4, false);
    history.observe_channels(x.data(), y.data(), true, delta);
    history.observe_channels(y.data(), z.data(), true, delta);
    ASSERT_EQ(delta.size(), x.size());
    double change = 0.0;
    for (double value : delta) { change += value; }
#ifdef __MPI
    Parallel_Reduce::reduce_pool(change);
#endif
    EXPECT_NEAR(change, 0.0, 1.e-13);
}

} // namespace


TEST_F(DensitySecantsTest, ChannelFitRebasesOnFullEvaluation)
{
    using GridMap = module_rt::DensitySecants::GridMap;
    history.begin(1, 3, 4, false);
    const double first[] = {1.0, 1.0, 2.0};
    const double anchor[] = {1.1, 0.9, 2.0};
    const double trial[] = {1.08, 0.92, 2.0};
    const double full[] = {1.09, 0.92, 1.99};
    const double next[] = {1.09, 0.917, 1.993};
    history.observe_channels(first, anchor, false, delta);
    history.observe_channels(anchor, trial, false, delta, GridMap::Sampled);
    ASSERT_EQ(1, history.rank());
    EXPECT_TRUE(history.rebases(GridMap::Full));
    history.observe_channels(trial, full, false, delta);
    EXPECT_EQ(1, history.rank());
    EXPECT_FALSE(history.rebases(GridMap::Full));
    history.observe_channels(full, next, false, delta);
    EXPECT_EQ(2, history.rank());
}

TEST_F(DensitySecantsTest, OnlyObservedSamplesAffectTheNextSecant)
{
    using GridMap = module_rt::DensitySecants::GridMap;
    const double x[] = {0., 0., 0.};
    const double first[] = {1., 1., 1.};
    const double second[] = {1.1, 1., 1.};
    const double third[] = {1.1, 1.01, 1.};
    const double fourth[] = {1.1, 1.01, 1.001};
    history.begin(1, 3, 4, false);
    history.observe_channels(x, first, true, delta);
    // An abandoned preview never reaches the fit.
    EXPECT_FALSE(history.rebases(GridMap::Sampled));
    history.observe_channels(first, second, true, delta);
    ASSERT_EQ(history.rank(), 1);
    history.observe_channels(second, third, true, delta, GridMap::Sampled);
    EXPECT_FALSE(history.rebases(GridMap::Sampled));
    EXPECT_TRUE(history.rebases(GridMap::Full));
    history.observe_channels(third, fourth, true, delta, GridMap::Sampled);
    ASSERT_EQ(history.rank(), 3);
    EXPECT_TRUE(history.rebases(GridMap::Full));
    history.begin(2, 3, 4, false);
    EXPECT_FALSE(history.rebases(GridMap::Full));
}

TEST(PanelResponseTest, AdditiveReferencesAndTrialScope)
{
    using ModuleGint::PanelResponse;
    PanelResponse ref;
    EXPECT_FALSE(PanelResponse::active());
    {
        PanelResponse::Scope local(&ref);
        EXPECT_EQ(&ref, PanelResponse::active());
        const double x[] = {4., 3.};
        const double y[] = {8., 12.};
        const double origin[] = {2., 3.};
        const double full[] = {10., 9.};
        ref.density.capture(x, 2, origin, 2);
        ref.density.finish(full);
        ref.density.difference(y, ref.work);
        EXPECT_DOUBLE_EQ(ref.work[0], 4.);
        EXPECT_DOUBLE_EQ(ref.work[1], 9.);
        double next[] = {1., 3.};
        ref.density.add(next);
        EXPECT_DOUBLE_EQ(next[0], 9.);
        EXPECT_DOUBLE_EQ(next[1], 9.);
        PanelResponse::Scope nested(nullptr);
        EXPECT_FALSE(PanelResponse::active());
    }
    EXPECT_FALSE(PanelResponse::active());
}

TEST(PanelResponseTest, SequenceEndsOnFullEvaluation)
{
    using ModuleGint::PanelResponse;
    for (int limit = 1; limit <= 8; ++limit)
    {
        module_charge::DirectDensity step;
        for (int i = 1; i <= limit; ++i)
        {
            step.set_sequence_proposal(PanelResponse::use_increment(i, limit, true));
            EXPECT_EQ(step.permits_acceptance(), i == 1 || i == limit || i > 4);
            EXPECT_EQ(PanelResponse::use_increment(i, limit, false), (i == 2 || i == 4) && i < limit);
        }
        EXPECT_TRUE(step.permits_acceptance());
    }
}

TEST(PeriodicTrialTest, SubtractBeforeNarrowingAndRefreshOnlyTrial)
{
    ModuleGint::PanelResponse response;
    response.sampled = response.residual_products = true;
    auto& mesh = response.mesh;
    ASSERT_TRUE(mesh.init(4, 6, 1));
    std::vector<double> v(24, 4.0);
    std::vector<double> rho(24, 0.0);
    mesh.field(v.data(), false);
    std::fill_n(mesh.increment(), 24, 0.5);
    mesh.add_density(rho.data(), false);
    const double delta = std::ldexp(1.0, -32);
    response.begin(true);
    mesh.refresh(response.narrow());
    for (double& value : v) { value += delta; }
    const double* diff = mesh.field(v.data(), true);
    EXPECT_DOUBLE_EQ(delta, static_cast<float>(diff[0]));
    std::fill_n(mesh.increment(), 24, delta);
    mesh.add_density(rho.data(), true);
    for (double value : rho) { EXPECT_DOUBLE_EQ(1.0 + delta, value); }
    mesh.refresh(false);
    EXPECT_DOUBLE_EQ(0.0, mesh.field(v.data(), true)[0]);
    std::fill_n(mesh.increment(), 24, 0.0);
    std::fill(rho.begin(), rho.end(), 0.0);
    mesh.add_density(rho.data(), true);
    for (double value : rho) { EXPECT_DOUBLE_EQ(0.5 + delta, value); }
    response.begin(false);
    EXPECT_FALSE(response.narrow());
}

TEST(PeriodicTrialTest, SuccessiveIncrementsKeepFullReference)
{
    ModuleGint::PeriodicTrial mesh;
    ASSERT_TRUE(mesh.init(4, 6, 1));
    std::vector<double> field(24, 3.0);
    std::vector<double> rho(24, 0.0);
    mesh.field(field.data(), false);
    std::fill_n(mesh.increment(), 24, 1.25);
    mesh.add_density(rho.data(), false);
    for (double change : {0.1, -0.25, 0.01})
    {
        std::fill(field.begin(), field.end(), 3.0 + change);
        const double* restricted = mesh.field(field.data(), true);
        for (int i : {0, 2, 4, 12, 14, 16}) { EXPECT_NEAR(restricted[i], 4*change, 1.e-13); }
        double* values = mesh.increment();
        for (int i : {0, 2, 4, 12, 14, 16}) { values[i] = change; }
        std::fill(rho.begin(), rho.end(), 0.5);
        mesh.add_density(rho.data(), true);
        for (double x : rho) { EXPECT_NEAR(x, 1.75 + change, 1.e-13); }
    }
}

TEST(DensitySecantsTestPolicy, SampledBroydenUsesHostAndCannotConverge)
{
    struct Charge
    {
        int nrxx = 1;
        int nspin = 1;
        double** rho = nullptr;
        void save_rho_before_sum_band() { FAIL(); }
    } charge;
    struct Mixer
    {
        int calls = 0;
        void mix_rho(Charge*) { ++calls; }
    } mixer;
    using Update = module_charge::DirectDensity;
    const std::vector<double> unused;
    Update trial(unused, Update::Progress::HostMixer);
    trial.set_proposal(true);
    trial.update(charge, mixer, 1.e-14);
    EXPECT_EQ(1, mixer.calls);
    EXPECT_EQ(0, trial.updates());
    EXPECT_FALSE(trial.permits_acceptance());
}

TEST(PanelResponseTest, PredictionCannotAccept)
{
    ModuleGint::PanelResponse::Mask mask;
    mask.norms = {1., 0.01, 0.0001};
    mask.threshold = 0.001;
    EXPECT_TRUE(mask.omit(0, 2));
    EXPECT_TRUE(mask.omit(2, 0));
    EXPECT_FALSE(mask.omit(1, 0));
    module_charge::DirectDensity update;
    EXPECT_TRUE(update.permits_acceptance());
    update.set_proposal(true);
    EXPECT_FALSE(update.permits_acceptance());
    update.set_proposal(false);
    EXPECT_TRUE(update.permits_acceptance());
}

TEST_F(DensitySecantsTest, BlocksMatchChannelUpdateIncludingPartialBlock)
{
    const int count = 4263;
    module_rt::DensitySecants blocked;
    history.begin(1, count, 3, false);
    blocked.begin(1, count, 3, false);
    std::vector<double> x(count);
    std::vector<double> y(count);
    std::vector<double> other;
    for (int step = 0; step < 6; ++step)
    {
        for (int i = 0; i < count; ++i)
        {
            const double base = 1.0 / (i % 17 + 1);
            x[i] = base + 0.001 * std::sin((i + 1) * (step + 1) * 0.04);
            y[i] = base + (0.01 + 0.002 * (i % 8)) * (x[i] - base);
        }
        history.observe_channels(x.data(), y.data(), true, delta);
        blocked.observe_blocks(x.data(), y.data(), true, other, false);
        ASSERT_EQ(history.rank(), blocked.rank());
        ASSERT_EQ(delta.size(), other.size());
        for (int i = 0; i < static_cast<int>(delta.size()); ++i) { EXPECT_NEAR(delta[i], other[i], 1.e-13); }
    }
    EXPECT_EQ(3, blocked.rank());
}

TEST_F(DensitySecantsTest, ReciprocalPreservesMeasuredDirections)
{
    const double zero[] = {0., 0.};
    const double first[] = {1., 0.};
    const double next[] = {.95, 0.};
    history.begin(1, 2, 4, false);
    history.observe_blocks(zero, first, true, delta, true);
    EXPECT_TRUE(delta.empty());
    history.observe_blocks(first, next, true, delta, true);
    ASSERT_EQ(2u, delta.size());
    EXPECT_NEAR(next[0] + delta[0], 1. / 1.05, 1.e-13);
    EXPECT_NEAR(delta[1], 0., 1.e-13);
    history.observe_blocks(first, next, false, delta, true);
    EXPECT_TRUE(delta.empty());
    history.begin(2, 2, 4, false);
    history.observe_blocks(zero, first, true, delta, true);
    EXPECT_EQ(history.rank(), 0);
}


TEST(ResponseStencilTest, PeriodicWrapAndRankDeficiency)
{
    struct Slab
    {
        int nx = 9;
        int ny = 7;
        int nz = 8;
        int nplane = 8;
        int startz_current = 0;
        int poolrank = 0;
#ifdef __MPI
        MPI_Comm pool_world = MPI_COMM_SELF;
#endif
    } pw;
    module_rt::ResponseStencil stencil;
    std::vector<double> grid(504, 0.0);
    std::vector<double> out;
    grid[0] = 6.0;
    EXPECT_FALSE(stencil.configure(pw, 500, 3));
    ASSERT_TRUE(stencil.configure(pw, 504, 3));
    stencil.average(grid, out);
    for (int i = 0; i < 504; ++i)
    {
        const bool hit = i == 3 || i == 5 || i == 24 || i == 32 || i == 168 || i == 336;
        EXPECT_DOUBLE_EQ(out[i], hit ? 1.0 : 0.0);
    }
    const double stats[] = {2., 0., 0., 3., 0., 4., 1., 6., 12.};
    double coeff[] = {0., 0., 0.};
    module_rt::ResponseStencil::solve(stats, coeff);
    EXPECT_DOUBLE_EQ(coeff[0], 0.5);
    EXPECT_DOUBLE_EQ(coeff[1], 2.0);
    EXPECT_DOUBLE_EQ(coeff[2], 3.0);
    const double singular[] = {1., 1., 1., 1., 1., 1., 1., 1., 1.};
    module_rt::ResponseStencil::solve(singular, coeff);
    EXPECT_DOUBLE_EQ(coeff[0], 0.5);
}

TEST(GridCutsTest, DenseAndVacuum)
{
    for (int vacuum : {0, 3})
    {
        const int nz = 10 + 2 * vacuum;
        std::vector<int> widths(400 * nz, 0);
        for (int i = 0; i < 400 * nz; ++i)
        {
            if (i % nz >= vacuum && i % nz < nz - vacuum) { widths[i] = 7; }
        }
        ModuleGint::FourBoxes fft, grid;
        ASSERT_TRUE(ModuleGint::GridCuts(20, 20, nz, widths).plan(fft, grid));
        std::vector<int> hits(widths.size(), 0);
        for (const auto& box : grid)
        {
            ASSERT_EQ(1000, box.volume());
            std::vector<int> local(1000, 0);
            for (const auto& slab : fft)
            {
                std::vector<int> wire(slab.overlap(box).volume());
                slab.rows(box, [&](int off, int pos, int n) {
                    for (int j = 0; j < n; ++j)
                    {
                        const int i = (off + j) / slab.length(2) * nz + slab.lo[2] + (off + j) % slab.length(2);
                        wire.at(pos + j) = i;
                        ++hits.at(i);
                    }
                });
                box.rows(slab, [&](int off, int pos, int n) {
                    for (int j = 0; j < n; ++j) { local.at(off + j) = wire.at(pos + j); }
                });
            }
            int pos = 0;
            for (int x = box.lo[0]; x < box.hi[0]; ++x)
            {
                for (int y = box.lo[1]; y < box.hi[1]; ++y)
                {
                    for (int z = box.lo[2]; z < box.hi[2]; ++z)
                    {
                        ASSERT_EQ((x * 20 + y) * nz + z, local.at(pos++));
                    }
                }
            }
        }
        for (std::size_t i = 0; i < hits.size(); ++i) { ASSERT_EQ(widths[i] ? 1 : 0, hits[i]); }
    }
}

TEST(GridCutsTest, UnchangedWhenEmptyOrBalanced)
{
    ModuleGint::FourBoxes fft, grid;
    for (int w : {0, 2})
    {
        EXPECT_FALSE(ModuleGint::GridCuts(3, 4, 8, std::vector<int>(96, w)).plan(fft, grid));
    }
}

TEST(PeriodicTrialTest, InterpolationTransposeAndReference)
{
    ModuleGint::PeriodicTrial mesh;
    EXPECT_FALSE(mesh.init(7, 10, 2));
    ASSERT_TRUE(mesh.init(8, 10, 2));
    double rho[160], potential[160], exact[160], values[160];
    for (int k = 0; k < 160; ++k)
    {
        const int x = k / 20;
        const int y = k / 2 % 10;
        exact[k] = std::sin(x * std::acos(-1.0) / 4) + std::cos(y * std::acos(-1.0) / 5) + k % 2;
        values[k] = x % 2 || y % 2 ? 0.0 : exact[k];
        potential[k] = std::sin(0.37 * k);
        rho[k] = 1.0;
    }
    mesh.field(rho, false);
    std::fill_n(mesh.increment(), 160, 2.0);
    mesh.add_density(rho, false);
    const auto* restricted = mesh.field(potential, true);
    double lhs = 0, rhs = 0;
    for (int k = 0; k < 160; ++k)
    {
        lhs += exact[k] * (potential[k] - 1.0);
        rhs += values[k] * restricted[k];
    }
    EXPECT_NEAR(lhs, rhs, 1.e-11);
    std::copy_n(values, 160, mesh.increment());
    mesh.add_density(rho, true);
    for (int k = 0; k < 160; ++k) { EXPECT_NEAR(rho[k], 5.0 + exact[k], 1.e-12); }
}

TEST(PeriodicTrialTest, PairIntervalsAndBothPanelOrders)
{
    for (bool points : {false, true})
    {
        ModuleGint::PanelTile src{}, dst{};
        src.rows = 4;
        src.cols = 3;
        src.index = {2, 1, 4, 3};
        src.atoms = {{0, 1}, {1, 2}};
        src.density = {{0, 0, 1, 1, 0}, {0, 1, 1, 3, 1}};
        src.potential = {{1, 1, 0, 4, 3}};
        src.orbitals = {0, 1, 2, 3, 10, 11, 12, 13, 20, 21, 22, 23};
        if (!points) { src.orbitals = {0, 1, 2, 3, 10, 20, 11, 21, 12, 22, 13, 23}; }
        ModuleGint::compact_panel(src, dst, points, [](int k) { return k % 2 == 0; });
        EXPECT_EQ((std::vector<double>{0, 2, 10, 20, 12, 22}), dst.orbitals);
        ModuleGint::PanelTile preview{};
        std::vector<float> columns;
        const auto even = [](int k) { return k % 2 == 0; };
        ModuleGint::compact_panel(src, preview, points, even, columns);
        EXPECT_TRUE(preview.orbitals.empty());
        EXPECT_EQ((std::vector<float>{0, 2, 10, 20, 12, 22}), columns);
        EXPECT_EQ(preview.index, dst.index);
        ASSERT_EQ(preview.density.size(), 1u);
        EXPECT_EQ(preview.density.front().first, 1);
        EXPECT_EQ(preview.density.front().rows, 1);
        ASSERT_EQ(preview.potential.size(), 1u);
        EXPECT_EQ(preview.potential.front().rows, 2);
        ASSERT_EQ(1, dst.density.size());
        EXPECT_EQ(1, dst.density[0].first);
        EXPECT_EQ(1, dst.density[0].rows);
        EXPECT_EQ(2, dst.potential.at(0).rows);
    }
}

TEST(ForcePhasesTest, SignedAxesAndAtomRows)
{
    ModulePW::ForcePhases view;
    std::vector<std::complex<double>> table[3];
    const double angles[][3] = {{0.25, -1.125, 0.71}, {0.6, 0.33, -0.77}};
    for (int d = 0; d < 3; ++d)
    {
        const int n = d + 1;
        for (const auto& atom : angles)
        {
            for (int k = -n; k <= n; ++k) { table[d].push_back(std::polar(1.0, -k * atom[d])); }
        }
        view.axes[d] = table[d].data();
        view.stride[d] = 2 * n + 1;
    }
    view.indices = {{1, 2, 3}, {0, 4, 1}, {2, 0, 6}};
    for (int atom = 0; atom < 2; ++atom)
    {
        for (int i = 0; i < 3; ++i)
        {
            const auto h = view.indices[i];
            const double arg = (h.x - 1) * angles[atom][0] + (h.y - 2) * angles[atom][1]
                             + (h.z - 3) * angles[atom][2];
            double sine = 0.0, cosine = 0.0;
            view.evaluate(atom, i, sine, cosine);
            EXPECT_NEAR(sine, std::sin(arg), 2.e-15);
            EXPECT_NEAR(cosine, std::cos(arg), 2.e-15);
        }
    }
}

#if defined(__MPI) && defined(__FFTW3)
TEST_F(DensitySecantsTest, CoarseFieldOnDistributedPeriodicWave)
{
    struct Geometry
    {
        int nx = 20;
        int ny = 20;
        int nz = 0;
        int nplane = 8;
        int startz_current = 0;
        int poolrank = 0;
        MPI_Comm pool_world = POOL_WORLD;
        double tpiba = 0.25;
        struct Metric
        {
            double e11 = 1;
            double e12 = 0;
            double e13 = 0;
            double e21 = 0;
            double e22 = 1;
            double e23 = 0;
            double e31 = 0;
            double e32 = 0;
            double e33 = 1;
        } GGT;
    } pw;
    int ranks = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD, ranks, pw.poolrank);
    pw.nz = 8*ranks+8;
    if (!pw.poolrank) { pw.nplane += 8; }
    pw.startz_current = pw.poolrank ? 8*pw.poolrank+8 : 0;
    const int size = pw.nx * pw.ny * pw.nplane;
    const double angle = 2*std::acos(-1.0)/pw.nz;
    std::vector<double> x(size);
    for (int i = 0; i < size; ++i) { x[i] = 2 + std::cos(angle*(pw.startz_current+i%pw.nplane)); }
    module_rt::ResponseField field;
    module_rt::ResponseStencil stencil;
    ASSERT_TRUE(field.init(pw));
    ASSERT_TRUE(stencil.configure(pw, size, 4));
    std::vector<double> grad[3];
    stencil.reference_gradient(x, pw.nz, grad);
    std::vector<double> result;
    field.contract(x, grad, result);
    for (int i = 0; i < size; ++i)
    {
        const int z = pw.startz_current + i%pw.nplane;
        const double f = double(z%4)/4;
        const double a = angle*(z-z%4);
        const double e = -std::exp(-0.32*pw.tpiba*pw.tpiba)*((1-f)*std::sin(a) + f*std::sin(a+4*angle));
        const double dz = -pw.nz*std::sin(4*angle)*std::sin(z*angle)/4;
        ASSERT_NEAR(result[i], e*dz, 1.e-11);
    }
    std::fill(x.begin(), x.end(), 3.0);
    field.contract(x, grad, result);
    for (const auto value : result) { ASSERT_NEAR(value, 0.0, 1.e-12); }
}
#endif

#ifdef __MPI
TEST_F(DensitySecantsTest, ThinSlabsMatchTheWholePeriodicMesh)
{
    struct Slab
    {
        int nx = 9;
        int ny = 11;
        int nz = 0;
        int nplane = 0;
        int startz_current = 0;
        int poolrank = 0;
        MPI_Comm pool_world = POOL_WORLD;
    } pw;
    int ranks = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD, ranks, pw.poolrank);
    module_rt::ResponseStencil stencil;
    for (int example = 0; example < 3; ++example)
    {
        // Odd xy and narrow neighbors, then even xy with empty ranks.
        // Reconfigure the same stencil once more with all thick slabs.
        pw.nx = 9 + example;
        pw.nz = 0;
        for (int r = 0; r < ranks; ++r)
        {
            int layers = example == 2 ? 5 : 1 + r % 3;
            if (example == 1 && r % 3 == 0) { layers = 0; }
            if (r == ranks - 1) { layers += 9; }
            if (r == pw.poolrank)
            {
                pw.startz_current = pw.nz;
                pw.nplane = layers;
            }
            pw.nz += layers;
        }
        Slab full = pw;
        full.startz_current = 0;
        full.nplane = pw.nz;
        full.poolrank = 0;
        full.pool_world = MPI_COMM_SELF;
        const int lines = pw.nx * pw.ny;
        const int local_size = lines * pw.nplane;
        const int global_size = lines * pw.nz;
        module_rt::ResponseStencil reference;
        ASSERT_TRUE(reference.configure(full, global_size, 4));
        ASSERT_TRUE(stencil.configure(pw, local_size, 4));
        std::vector<double> grid(global_size);
        std::vector<double> slab(local_size);
        const auto index = [&](int i)
        {
            return (i / pw.nplane) * pw.nz + pw.startz_current + i % pw.nplane;
        };
        const auto compare = [&](const std::vector<double>& small, const std::vector<double>& all)
        {
            ASSERT_EQ(small.size(), slab.size());
            ASSERT_EQ(all.size(), grid.size());
            for (int i = 0; i < local_size; ++i)
            {
                EXPECT_NEAR(small[i], all[index(i)], 2.e-13);
            }
        };
        for (int pass = 0; pass < 2; ++pass)
        {
            for (int i = 0; i < global_size; ++i)
            {
                grid[i] = double((i * 37 + pass * 17) % 251 - 125) / 64.;
            }
            for (int i = 0; i < local_size; ++i) { slab[i] = grid[index(i)]; }
            std::vector<double> local[3];
            std::vector<double> expected[3];
            reference.average(grid, expected[0]);
            stencil.average(slab, local[0]);
            compare(local[0], expected[0]);
            reference.reference_gradient(grid, pw.nz, expected);
            stencil.reference_gradient(slab, pw.nz, local);
            for (int j = 0; j < 3; ++j) { compare(local[j], expected[j]); }
            reference.smooth(grid, expected[0]);
            stencil.smooth(slab, local[0]);
            compare(local[0], expected[0]);
        }
    }
}

TEST_F(DensitySecantsTest, TentAcrossUnevenBoundaries)
{
    struct Slab
    {
        int nx = 9;
        int ny = 10;
        int nz = 0;
        int nplane = 0;
        int startz_current = 0;
        int poolrank = 0;
        MPI_Comm pool_world = POOL_WORLD;
    } pw;
    int ranks = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD, ranks, pw.poolrank);
    pw.nz = 5*ranks + 4;
    pw.nplane = pw.poolrank == 0 ? 9 : 5;
    pw.startz_current = pw.poolrank == 0 ? 0 : 5*pw.poolrank + 4;
    const int size = pw.nx * pw.ny * pw.nplane;
    module_rt::ResponseStencil stencil;
    ASSERT_TRUE(stencil.configure(pw, size, 4));
    std::vector<double> input(size, 0.0), result;
    if (!pw.poolrank) { input[0] = 1.0; }
    stencil.smooth(input, result);
    const auto weight = [](int i, int n) { return std::max(0, 5 - std::min(i, n-i)) / 25.0; };
    for (int i = 0; i < size; ++i)
    {
        const double expected = weight(i / pw.nplane / pw.ny, pw.nx)
            * weight(i / pw.nplane % pw.ny, pw.ny)
            * weight(pw.startz_current + i % pw.nplane, pw.nz);
        EXPECT_NEAR(result[i], expected, 1.e-15);
    }
    std::fill(input.begin(), input.end(), 1.0);
    stencil.smooth(input, result);
    for (double x : result) { EXPECT_NEAR(x, 1.0, 1.e-15); }

    history.begin(1, size, 4, false);
    ASSERT_TRUE(history.use_weighted_stencil(pw));
    std::vector<double> zero(size, 0.0), next(size, 1.0);
    next[0] += 0.05;
    history.observe_blocks(zero.data(), input.data(), true, delta, false);
    history.observe_blocks(input.data(), next.data(), true, delta, false);
    ASSERT_EQ(delta.size(), input.size());
    for (double x : delta) { EXPECT_TRUE(std::isfinite(x)); }
    history.observe_blocks(input.data(), next.data(), false, delta, false);
    EXPECT_TRUE(delta.empty());
}
#endif

TEST_F(DensitySecantsTest, ChangeOfGridSkipsOnlyTheCrossingSecant)
{
    using GridMap = module_rt::DensitySecants::GridMap;
    const double x[] = {0., 0., 0.};
    const double first[] = {1., 1., 1.};
    const double second[] = {1.1, 1., 1.};
    const double third[] = {1.1, 1.01, 1.};
    const double fourth[] = {1.1, 1.01, 1.001};
    history.begin(1, 3, 4, false);
    history.observe_blocks(x, first, true, delta, false);
    history.observe_blocks(first, second, true, delta, false, GridMap::Sampled);
    ASSERT_EQ(history.rank(), 1);
    history.observe_blocks(second, third, true, delta, false);
    EXPECT_EQ(history.rank(), 1);
    EXPECT_EQ(delta.size(), 3);
    history.observe_blocks(third, fourth, true, delta, false);
    EXPECT_EQ(history.rank(), 2);
}

TEST(GridCutsTest, SplitUnevenSlabsWithEmptyOwners)
{
    using ModuleGint::GridBox;
    const int nz = 17;
    std::vector<int> widths(8 * 8 * nz, 0);
    for (int i = 0; i < static_cast<int>(widths.size()); ++i)
    {
        if (i % nz >= 6 && i % nz < 14) { widths[i] = 7; }
    }
    const ModuleGint::GridCuts cuts(8, 8, nz, widths);
    std::vector<GridBox> src, dst;
    EXPECT_FALSE(cuts.plan(3, src, dst));
    for (const int ranks : {2,4,8,16})
    {
        ASSERT_TRUE(cuts.plan(ranks, src, dst));
        ASSERT_EQ(src.size(), ranks);
        ASSERT_EQ(dst.size(), ranks);
        std::vector<int> hits(widths.size(), 0);
        for (int r = 0; r < ranks; ++r)
        {
            EXPECT_EQ(src[r].lo[2], r * (nz/ranks) + std::min(r, nz%ranks));
            const auto& box = dst[r];
            EXPECT_EQ(box.volume(), 512/ranks);
            int count = 0;
            for (int mask = 0; mask < ranks; ++mask)
            {
                const auto& slab = src[r ^ mask];
                std::vector<int> wire(slab.overlap(box).volume());
                slab.rows(box, [&](int off, int pos, int n) {
                    for (int j = 0; j < n; ++j)
                    {
                        const int z = (off+j) % slab.length(2) + slab.lo[2];
                        wire.at(pos+j) = (off+j) / slab.length(2) * nz + z;
                    }
                });
                box.rows(slab, [&](int off, int pos, int n) {
                    for (int j = 0; j < n; ++j)
                    {
                        const int xy = (off+j) / box.length(2);
                        const int x = box.lo[0] + xy / box.length(1);
                        const int y = box.lo[1] + xy % box.length(1);
                        const int z = box.lo[2] + (off+j) % box.length(2);
                        const int global = (x * 8 + y) * nz + z;
                        EXPECT_EQ(wire.at(pos+j), global);
                        ++hits.at(global);
                        ++count;
                    }
                });
            }
            EXPECT_EQ(count, box.volume());
        }
        for (std::size_t i = 0; i < hits.size(); ++i) { ASSERT_EQ(hits[i], widths[i] ? 1 : 0); }
    }
}

TEST(PeriodicTrialTest, InterlacedAliasingAndFaceTies)
{
    using Trial = ModuleGint::PeriodicTrial;
    EXPECT_EQ(Trial::filter(0, 0, 0, 8, 12, 10), 4.0);
    EXPECT_EQ(Trial::filter(2, 3, 0, 8, 12, 10), 2.0);
    EXPECT_EQ(Trial::filter(2, 3, 3, 8, 12, 10), 0.0);
    const auto shift = [](int x, int n) { return x >= 0 ? x-n/2 : x+n/2; };
    for (int i = -4; i < 4; ++i)
    {
        for (int j = -6; j < 6; ++j)
        {
            for (int k = -5; k < 5; ++k)
            {
                const int a = shift(i,8);
                const int b = shift(j,12);
                const int c = shift(k,10);
                const double f = Trial::filter(i,j,k,8,12,10);
                EXPECT_EQ(f, Trial::filter(-i,-j,-k,8,12,10));
                const double sum = f + Trial::filter(a,b,k,8,12,10)
                    + Trial::filter(a,j,c,8,12,10) + Trial::filter(i,b,c,8,12,10);
                EXPECT_NEAR(sum, 4.0, 1.e-14);
            }
        }
    }
}

#if defined(__MPI) && defined(__FFTW3)
TEST_F(DensitySecantsTest, RecoverFieldFromSuccessiveProjections)
{
    struct Geometry
    {
        int nx = 20;
        int ny = 20;
        int nz = 0;
        int nplane = 8;
        int startz_current = 0;
        int poolrank = 0;
        MPI_Comm pool_world = POOL_WORLD;
        double tpiba = 0.25;
        struct Metric
        {
            double e11 = 1;
            double e12 = 0;
            double e13 = 0;
            double e21 = 0;
            double e22 = 1;
            double e23 = 0;
            double e31 = 0;
            double e32 = 0;
            double e33 = 1;
        } GGT;
    } pw;
    int ranks = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD, ranks, pw.poolrank);
    pw.nz = 8*ranks+8;
    if (!pw.poolrank) { pw.nplane += 8; }
    pw.startz_current = pw.poolrank ? 8*pw.poolrank+8 : 0;
    const int size = pw.nx * pw.ny * pw.nplane;
    module_rt::DensitySecants reuse;
    std::vector<double> x(size);
    std::vector<double> y(size);
    std::vector<double> other;
    for (int step = 0; step < 2; ++step)
    {
        for (auto* fit : {&history, &reuse})
        {
            fit->begin(step, size, 3, false);
            ASSERT_TRUE(fit->use_weighted_stencil(pw));
            ASSERT_TRUE(fit->enable_field(pw));
        }
        reuse.reuse_field();
        EXPECT_EQ(reuse.field_recoveries(), 0);
        for (int m = 0; m < 6; ++m)
        {
            for (int i = 0; i < size; ++i)
            {
                const double a = 0.013*(i+3+pw.poolrank*107);
                const double r = 0.01*std::sin((m+1)*a)/(m+1);
                y[i] = 1.0 + 0.2*std::sin(0.2*a) + 0.12*r*std::cos(a);
                x[i] = y[i]-r;
            }
            using GridMap = module_rt::DensitySecants::GridMap;
            const GridMap grid_map = m == 2 ? GridMap::Sampled : GridMap::Full;
            history.observe_blocks(x.data(), y.data(), true, delta, false, grid_map);
            reuse.observe_blocks(x.data(), y.data(), true, other, false, grid_map);
            ASSERT_EQ(delta.size(), other.size());
            if (m) { ASSERT_EQ(delta.size(), x.size()); }
            double diff = 0.0;
            for (int i = 0; i < int(delta.size()); ++i) { diff = std::max(diff, std::abs(delta[i]-other[i])); }
            EXPECT_LT(diff, 1.e-12);
        }
        EXPECT_EQ(reuse.field_recoveries(), 2);
    }
}
#endif

TEST(ChargeWriteTest, JoinBeforeAnotherStepReplacesTheBackup)
{
    using Scope = module_charge::ChargeWriteScope;
    EXPECT_TRUE(Scope::before_backup());
    Scope force(true);
    int joined = 0;
    for (int step = 0; step < 4; ++step)
    {
        Scope::Permit permit(true);
        EXPECT_TRUE(Scope::before_backup());
        EXPECT_EQ(joined, step);
        ASSERT_EQ(Scope::available(), &force);
        force.accept([&joined]() { ++joined; return joined < 4; });
    }
    Scope::Permit endpoint(false);
    EXPECT_FALSE(Scope::available());
    EXPECT_FALSE(Scope::before_backup());
    EXPECT_EQ(4, joined);
    EXPECT_TRUE(force.finish());
}

TEST(ChargeWriteTest, OnlyOneInteriorWriteAndJoinWithinForce)
{
    using Scope = module_charge::ChargeWriteScope;
    int joined = 0;
    {
        Scope::Permit no_force_owner(true);
        EXPECT_FALSE(Scope::available());
    }
    Scope force;
    EXPECT_FALSE(Scope::available());
    {
        Scope::Permit permit(true);
        ASSERT_EQ(Scope::available(), &force);
        {
            Scope::Permit endpoint(false);
            EXPECT_FALSE(Scope::available());
        }
        ASSERT_EQ(Scope::available(), &force);
        Scope::available()->accept([&joined]() { ++joined; return false; });
        EXPECT_FALSE(Scope::available());
    }
    EXPECT_EQ(0, joined);
    EXPECT_FALSE(force.finish());
    EXPECT_EQ(1, joined);
    EXPECT_TRUE(force.finish());
    EXPECT_EQ(1, joined);
}

#ifdef __FFTW3
TEST(ScalarFFTTest, InPlaceLineBatchesAndTails)
{
    using Complex = std::complex<double>;
    for (int planes : {8, 9})
    {
        const int nx = 16;
        const int ny = 24;
        const int nz = 18;
        const int sticks = 120 + planes;
        ModuleBase::FFT_CPU<double> fft(0);
        fft.initfft(nx, ny, nz, nx/2-1, nx/2, sticks, planes, 1, false, true);
        fft.setupFFT();
        auto* p = fft.get_auxr_data();
        auto* z = fft.get_auxg_data();
        const int size = nx*ny*planes;
        std::fill_n(p, size, Complex());
        for (int k = 0; k < planes; ++k) { p[k] = Complex(k+1, 2-k); }
        fft.fftxyfor(p, p);
        double err = 0.0;
        for (int i = 0; i < size; ++i)
        {
            err = std::max(err, std::abs(p[i]-Complex(i%planes+1, 2-i%planes)));
        }
        fft.fftxybac(p, p);
        for (int i = 0; i < size; ++i)
        {
            const auto want = i < planes ? double(nx*ny)*Complex(i+1, 2-i) : Complex();
            err = std::max(err, std::abs(p[i]-want));
        }
        std::fill_n(z, nz*sticks, Complex());
        for (int k = 0; k < sticks; ++k) { z[k*nz] = Complex(k+1, 2-k); }
        fft.fftzfor(z, z);
        for (int i = 0; i < nz*sticks; ++i)
        {
            err = std::max(err, std::abs(z[i]-Complex(i/nz+1, 2-i/nz)));
        }
        fft.fftzbac(z, z);
        for (int i = 0; i < nz*sticks; ++i)
        {
            const auto want = i%nz == 0 ? double(nz)*Complex(i/nz+1, 2-i/nz) : Complex();
            err = std::max(err, std::abs(z[i]-want));
        }
        fft.clear();
        EXPECT_LT(err, 1.e-10);
    }
}
#endif

TEST(StickScopeTest, RankAlignmentAndLifetime)
{
    using ModulePW::StickScope;
    EXPECT_EQ(nullptr, StickScope::current());
    StickScope parent(true);
    EXPECT_EQ(&parent, StickScope::current());
    for (const int nz : {1, 50, 480})
    {
        std::size_t offset = 0;
        for (const int count : {0, 17, 854, 855, 1809, 1810})
        {
            const auto pitch = StickScope::pitch(count,nz);
            EXPECT_EQ(0u, (offset*16)%64);
            EXPECT_GE(pitch, std::size_t(count*nz));
            EXPECT_LT(pitch, std::size_t(count*nz+4));
            offset += pitch+4;
        }
    }
    {
        StickScope disabled(false);
        EXPECT_EQ(nullptr, StickScope::current());
    }
    EXPECT_EQ(&parent, StickScope::current());
}

TEST(StickScopeTest, LocalPagesAndAlternatingAlignment)
{
    for (const int page : {4096,65536})
    {
        for (const int nz : {50,480})
        {
            for (const int count : {1,854,857,1810})
            {
                const auto pitch = ModulePW::StickScope::local_pitch(count,nz,page);
                EXPECT_EQ(0u,pitch%page);
                const auto needed = std::size_t(count*nz+4)*16;
                EXPECT_GE(pitch,needed);
                EXPECT_LT(pitch,needed+page);
                for (int rank = 0; rank < 8; ++rank)
                {
                    const auto first = rank*2*pitch;
                    EXPECT_LE(first+needed,first+pitch);
                    EXPECT_LE(first+pitch+needed,(rank+1)*2*pitch);
                }
            }
        }
    }
}

#ifdef __MPI
#include "source_lcao/module_rt/accepted.h"
TEST(MovingPrediction, ForgetsGeometryBetweenDrifts)
{
    ac::Result route;
    route.begin(41);
    route.accept();
    route.saved = true;
    route.axes_set = true;
    route.local_s.resize(7);
    route.left_c.resize(8);
    route.column_workspace.resize(19);
    const auto* storage = route.column_workspace.data();
    route.change_geometry();
    EXPECT_EQ(41, route.origin);
    EXPECT_EQ(1, route.interval);
    EXPECT_FALSE(route.saved);
    EXPECT_FALSE(route.accepted());
    EXPECT_FALSE(route.axes_set);
    EXPECT_TRUE(route.local_s.empty());
    EXPECT_TRUE(route.left_c.empty());
    EXPECT_EQ(storage, route.column_workspace.data());
    route.begin(46);
    EXPECT_TRUE(route.column_workspace.empty());
    module_rt::zone_sampling::Policy plan;
    plan.handoff = module_rt::zone_sampling::Handoff::Fast;
    route.start(46, plan, false);
    EXPECT_FALSE(route.compare_grid());
    plan.handoff = module_rt::zone_sampling::Handoff::VerifyGrid;
    route.start(46, plan, false);
    EXPECT_TRUE(route.compare_grid());
    route.change_geometry();
    route.start(47, plan, false);
    EXPECT_TRUE(route.compare_grid());
    route.begin(51);
    plan.handoff = module_rt::zone_sampling::Handoff::Fast;
    route.start(51, plan, false);
    EXPECT_FALSE(route.compare_grid());
}
#endif

TEST(PeriodicTrialTest, PreserveOddAxisAndApplyAdjointToEverySlab)
{
    using ModuleGint::PeriodicTrial;
    PeriodicTrial mesh;
    EXPECT_FALSE(mesh.init(7, 10, 2));
    mesh.allow_stripes();
    EXPECT_FALSE(mesh.init(7, 9, 2));
    EXPECT_FALSE(mesh.init(1, 8, 2));
    EXPECT_FALSE(mesh.init(8, 6, 0));
    for (const int nx : {7, 10, 8})
    {
        const int ny = nx == 7 ? 10 : nx == 10 ? 9 : 8;
        const int nz = 3;
        const int n = nx * ny * nz;
        ASSERT_TRUE(mesh.init(nx, ny, nz));
        std::vector<double> phi(n);
        std::vector<double> grid(n);
        std::vector<double> original(n);
        double full = 0.0;
        int selected = 0;
        for (int i = 0; i < n; ++i)
        {
            const int x = i / (ny * nz);
            const int y = i / nz % ny;
            const int z = i % nz;
            const double hx = nx % 2 ? double(x*x - 2*x) : std::cos(2*std::acos(-1.)*x/nx);
            const double hy = ny % 2 ? std::exp(.03*y) : std::sin(2*std::acos(-1.)*y/ny);
            original[i] = hx + hy * (1+z);
            phi[i] = std::sin(.053*i) + .2*z;
            full += original[i] * phi[i];
            if (mesh.selected(x, y, z))
            {
                ++selected;
                grid[i] = original[i];
            }
        }
        const int expected = n / ((nx%2 ? 1 : 2) * (ny%2 ? 1 : 2));
        ASSERT_EQ(selected, expected);
        auto lifted = grid;
        mesh.transform(lifted.data(), false);
        mesh.transform(phi.data(), true);
        double coarse = 0.0;
        for (int i = 0; i < n; ++i)
        {
            EXPECT_NEAR(lifted[i], original[i], 1.e-12);
            coarse += grid[i] * phi[i];
        }
        EXPECT_NEAR(coarse, full, 1.e-10);
    }
}

TEST(PeriodicTrialTest, ResetInvalidatesBothFieldsBeforeAnyNewProjection)
{
    ModuleGint::PeriodicTrial trial;
    trial.allow_stripes();
    ASSERT_TRUE(trial.init(8, 7, 1));
    std::vector<double> values(8 * 10 * 2, 3.0);
    trial.field(values.data(), false);
    trial.add_density(values.data(), false);
    trial.refresh(true);
    ASSERT_TRUE(trial.init(8, 10, 2));
    EXPECT_FALSE(trial.refreshing());
    EXPECT_THROW(trial.field(values.data(), true), std::logic_error);
    EXPECT_THROW(trial.add_density(values.data(), true), std::logic_error);
    trial.field(values.data(), false);
    trial.add_density(values.data(), false);
    EXPECT_FALSE(trial.init(7, 9, 2));
    EXPECT_THROW(trial.field(values.data(), true), std::logic_error);
    EXPECT_THROW(trial.add_density(values.data(), true), std::logic_error);
}

TEST(ExecutionOptionsTest, SemilocalCapabilitiesCoverPbesolAndKeepBoundaries)
{
    Input_para input;
    input.calculation = "md";
    input.esolver_type = "tddft";
    input.basis_type = "lcao";
    input.mdp.md_type = "nve";
    input.device = "cpu";
    input.precision = "double";
    input.gint_precision = "double";
    input.td_stype = 2;
    input.propagator = 3;
    input.td_orthonormalize = true;
    input.td_orthonormalize_every = 1;
    input.kpar = 1;
    input.bndpar = 1;
    input.scf_thr_type = 2;
    input.mixing_mode = "broyden";
    input.mixing_restart = 0;
    input.nspin = 1;
    input.symmetry = "-1";
    input.estep_per_md = 4;
    input.mdp.md_restartfreq = 1;
    input.out_freq_td = 4;
    input.out_app_flag = false; // Paired checkpoints require separate snapshots.
    input.out_wfc_lcao = 2;
    input.cal_force = true;

    for (const char* name : {"pbe", "PBEsol", "pbesol", "lda", "pwlda"})
    {
        input.dft_functional = name;
        const module_rt::ExecutionOptions opts(input);
        EXPECT_TRUE(opts.spatial);
        EXPECT_TRUE(opts.mixing_supported);
        const module_rt::EndpointReaders::Step step{4, 0, true, true, false, false, false, false};
        const auto readers = module_rt::EndpointReaders::plan(input, step);
        const bool is_pbe = module_rt::zone_policy::lower_ascii(name) == "pbe";
        EXPECT_EQ(readers.save_density(), is_pbe);
    }

    for (const char* blocked : {"hse", "pbe0", "scan", "default"})
    {
        input.dft_functional = blocked;
        const module_rt::ExecutionOptions opts(input);
        EXPECT_FALSE(opts.spatial);
        EXPECT_FALSE(opts.mixing_supported);
        const module_rt::EndpointReaders::Step step{4, 0, true, true, false, false, false, false};
        const auto readers = module_rt::EndpointReaders::plan(input, step);
        EXPECT_FALSE(readers.save_density());
    }

    input.dft_functional = "PBEsol";
    input.mixing_tau = true;
    {
        const module_rt::ExecutionOptions opts(input);
        EXPECT_FALSE(opts.spatial);
        EXPECT_FALSE(opts.mixing_supported);
    }
    input.mixing_tau = false;
    input.dft_plus_u = 1;
    {
        const module_rt::ExecutionOptions opts(input);
        EXPECT_FALSE(opts.spatial);
    }
}
