#include "endpoint_banks.h"
#include "source_lcao/module_rt/scalar_trial.h"
#include "accepted.h"
#include "route.h"
#include "zone_sampling.h"
#include "zone_policy.h"
#include "fstream"
#include "zone_step.h"
#include "trial_plan.h"
#include "weighted_columns.h"
#include "td_moving_gauge.h"

#ifdef __MPI
#include "real_space_hs_history.h"
#include "source_cell/unitcell.h"
#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/module_external/blas_connector.h"
#include "source_estate/module_dm/dm_from_psi.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <new>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace module_rt
{
namespace
{
using Clock = std::chrono::steady_clock;

void collective(bool ok, const char* reason)
{
    int failed = !ok;
    Parallel_Reduce::reduce_all(failed);
    if (failed)
    {
        throw std::runtime_error(reason);
    }
}

double error(double value, double reference)
{
    const double e = std::abs(value - reference);
    return std::isfinite(e) ? e : std::numeric_limits<double>::infinity();
}
} // namespace

struct ZoneStep::State
{
    const Parallel_Orbitals& layout;
    ac::Result& owner_;
    const ExecutionOptions& options_;
    int spin = 0;
    int offset = 0;
    int nk = 0;
    int bands = 0;
    int occupied = 0;
    std::vector<int> band_counts;
    int iteration = 0;
    bool pending = false;
    bool delivered = false;
    ZoneBlocks accepted_columns;
    std::unique_ptr<ZoneWave> wave;
    std::unique_ptr<ZoneLayout<ZoneScalar>> h;
    std::unique_ptr<ZoneLayout<ZoneScalar>> s;
    std::unique_ptr<ZoneLayout<ZoneScalar>> old_h;
    std::unique_ptr<ZoneLayout<ZoneScalar>> old_s;
    std::unique_ptr<ZoneLayout<double>> real_h;
    std::unique_ptr<ZoneLayout<double>> real_old_h;
    std::shared_ptr<const ZoneLayout<double>> real_s;
    std::shared_ptr<const ZoneLayout<double>> real_old_s;
    std::unique_ptr<ZoneLayout<double>> d;
    std::unique_ptr<ZoneMath> math;
    ZoneBlocks left;
    ZoneBlocks history_h;
    ZoneBlocks history_s;
    ZoneBlocks sr;
    ZoneBlocks hr;
    // Presence means all owners selected incremental exchange at setup.
    std::unique_ptr<std::vector<double>> prior_local_h;
    bool fixed_right = false;
    int refreshed = -1;
    ZoneTrial trial;
    std::vector<double> local_density;
    ZoneBlocks local_complex_density;
    bool spinor_u = false;
    std::vector<double> energies;
    double dc = 0;
    double de = 0;
    Clock::time_point start;
    double gather_s = 0.0;
    double solve_s = 0.0;
    double distribute_s = 0.0;

    State(const Parallel_Orbitals& ao, ac::Result& owner, const ExecutionOptions& options, bool need_spinor_u)
        : layout(ao), owner_(owner), options_(options), spinor_u(need_spinor_u)
    {
        trial.keep_density = owner.active() || spinor_u;
    }

    bool resident = false;

    void retain(int step)
    {
        auto& slice = owner_.columns[spin];
        slice.step = step;
        slice.layout = &layout;
        slice.nk = nk;
        slice.offset = offset;
        slice.rows = layout.get_global_row_size();
        slice.first = wave->first();
        slice.bands = occupied;
        slice.widths = std::move(band_counts);
        slice.arrival = math->arrival();
        slice.points = math->local_points();
        // Active spinor owners still owe the current and band energy.
        // Result::commit returns their coefficients to this slice.
        if (real_h || !owner_.active()) { slice.values = std::move(trial.coefficients); }
    }

    void import_left(const ZoneSetup& setup, const Wave& previous, ZoneBlocks* workspace)
    {
        auto& slice = owner_.columns[spin];
        const int first = wave->first();
        const int count = wave->count();
        const int rows = layout.get_global_row_size();
        const int start = offset + first;
        int reuse = setup.left_field && !setup.fields.frame && setup.cell && !setup.cell->cell_parameter_updated
            && slice.step == owner_.q - 1 && slice.source && slice.source == setup.previous_source
            && slice.layout == &layout && slice.nk == nk && slice.offset == offset && slice.rows == rows
            && slice.first == first && slice.bands == occupied && slice.widths == band_counts
            && slice.arrival == *setup.left_field && slice.points.size() == std::size_t(count)
            && slice.values.size() == std::size_t(count) * rows * occupied
            && std::equal(slice.points.begin(), slice.points.end(), setup.points.begin() + start);
        // A rank with no local k may still supply host rows on a miss.
        Parallel_Reduce::reduce_comm_in_place(&reuse, 1, MPI_MIN, layout.comm());
        resident = reuse != 0;
        if (resident) { left = std::move(slice.values); }
        slice = EndpointColumns{};
        if (!resident) { left = wave->gather(previous, workspace); }
    }

    void initialize(const ZoneSetup& setup, const ZoneBanks& banks, const Wave& previous)
    {
        nk = static_cast<int>(setup.points.size());
        bands = setup.weights.nc;
        occupied = prefix(setup.weights, 0, nk);
        const bool valid = occupied > 0 && setup.weights.nr == nk && nk > 0;
        collective(valid, "Zone sweep requires frozen equal-weight occupied prefixes");
        int low = occupied;
        int high = occupied;
        Parallel_Reduce::reduce_min(low);
        Parallel_Reduce::reduce_max(high);
        if (low != high)
        {
            throw std::invalid_argument("Zone occupied counts differ between ranks");
        }
        wave.reset(new ZoneWave(layout, nk, bands, occupied, 0, nk, &owner_.column_maps[spin]));

        auto& a=owner_;
        if(a.fast()&&a.saved){
            ac::check(a.prev_step+1==a.q && a.prev_source==a.source && wave->first()==a.first && wave->count()==a.count
                      && occupied==a.bands && a.map && a.sm && a.dm,layout.comm(),"lost saved grid");
            h=std::move(a.map);
            s=std::move(a.sm);
            d=std::move(a.dm);
            h->validate(banks.h);
            d->validate(banks.density);
            ac::check(s->values(banks.s)==a.local_s,layout.comm(),"changed same geometry S");
            resident = true;
            left=std::move(a.left_c);
            sr=std::move(a.left_s);
            return;
        }
        auto* workspace = a.fast() ? &a.column_workspace : nullptr;
        import_left(setup, previous, workspace);
        h.reset(new ZoneLayout<ZoneScalar>(banks.h, layout));
        s.reset(new ZoneLayout<ZoneScalar>(banks.s, layout));
        d.reset(new ZoneLayout<double>(banks.density, layout));
        s->gather(banks.s, sr);
        if(a.fast()&&a.save_next)a.local_s=s->values(banks.s);
    }

    template<class T>
    void connect(const ZoneSetup& setup, const ZoneLayout<T>& map, const hamilt::HContainer<T>& s_bank)
    {
        if (!setup.motion) { return; }
        const auto& images = setup.motion->midpoint_images();
        int shared = s_bank.get_paraV() == &layout && s_bank.get_ijr_info() == images;
        Parallel_Reduce::reduce_min(shared);
        std::unique_ptr<hamilt::HContainer<T>> local;
        bool valid = true;
        try
        {
            if (shared) { local.reset(new hamilt::HContainer<T>(s_bank)); }
            else { local.reset(new hamilt::HContainer<T>(&layout, nullptr, &images)); }
            setup.motion->connection(*setup.cell, *local);
        }
        catch (const std::exception&) { valid = false; }
        collective(valid, "Failed to construct moving connection");
        ZoneBlocks values;
        std::unique_ptr<ZoneLayout<T>> separate;
        if (!shared)
        {
            const auto kind = map.graph().kind();
            separate.reset(new ZoneLayout<T>(*local, layout, kind));
        }
        const auto& mapping = shared ? map : *separate;
        mapping.gather(*local, values);
        const double scale = options_.basis_motion.is("1") ? 1.0 : 0.0;
        double peak = 0;
        int bad = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:peak,bad) if(values.size() >= 65536)
#endif
        for (int i = 0; i < static_cast<int>(values.size()); ++i)
        {
            const double size = std::abs(values[i]);
            if (!std::isfinite(size)) { bad = 1; }
            peak = std::max(peak, size);
            values[i] *= ZoneScalar(0.0, scale);
        }
        if (bad) { throw std::runtime_error("Nonfinite moving connection"); }
        std::cout << "RT_ZONE_MOTION spin=" << spin << " scale=" << scale << " realspace_max_ry=" << peak
                  << " shared_support=" << shared << std::endl;
        if (scale == 0.0) { return; }
        if (shared) { math->set_connection(std::move(values)); }
        else
        {
            const auto& graph = separate->graph();
            math->set_midpoint_connection(graph, std::move(values));
        }
    }

    void build_math(const ZoneSetup& setup, Reuse reuse)
    {
        ZoneDimensions shape;
        shape.first_k = offset + wave->first();
        shape.n = layout.get_global_row_size();
        shape.occupied = occupied;
        shape.dt_au = setup.dt_fs / ModuleBase::AU_to_FS;
        for (int i = 0; i < wave->count(); ++i)
        {
            const int k = shape.first_k + i;
            shape.points.push_back(setup.points.at(k));
            shape.weights.push_back(setup.weights(k, 0));
            if (!band_counts.empty())
            {
                shape.band_weights.emplace_back();
                auto& row = shape.band_weights.back();
                for (int b = 0; b < band_counts[k]; ++b) { row.push_back(setup.weights(k, b)); }
            }
        }
        const ZoneGeometry geometry = real_h
            ? ZoneGeometry{real_h->graph(), real_s->graph(), real_old_h->graph(), real_old_s->graph(), d->graph()}
            : ZoneGeometry{h->graph(), s->graph(), old_h ? old_h->graph() : h->graph(),
                           old_s ? old_s->graph() : s->graph(), d->graph()};
        const bool series = reuse == Reuse::Series || reuse == Reuse::Both;
        const bool planes = reuse == Reuse::Plane || reuse == Reuse::Both;
        auto& accepted = owner_;
        auto* workspace = !real_h && accepted.fast() ? &accepted.column_workspace : nullptr;
        math.reset(new ZoneMath(shape, geometry, setup.fields, series, planes, workspace));
        energies.resize(std::size_t(nk) * occupied);
    }

    void bands_to_host(ModuleBase::matrix& output, bool check)
    {
        std::fill(energies.begin(), energies.end(), 0.0);
        const int local = wave->first() * occupied;
        std::copy(trial.energies.begin(), trial.energies.end(), energies.begin() + local);
        const int count = nk * occupied;
        Parallel_Reduce::reduce_comm_in_place(energies.data(), count, MPI_SUM, layout.comm());
        de = 0;
        for (int k = 0; k < nk; ++k)
        {
            const int active = band_counts.empty() ? occupied : band_counts[k];
            for (int j = 0; j < active; ++j)
            {
                const double e = energies[k * occupied + j];
                if (check)
                {
                    de = std::max(de, error(e, output(offset + k, j)));
                }
                else
                {
                    output(offset + k, j) = e;
                }
            }
        }
        if (check)
        {
            Parallel_Reduce::reduce_max(de);
        }
    }

    // A State belongs to one electronic interval only. The solver reads
    // hr through const references until acceptance transfers ownership.
    void gather_h(const hamilt::HContainer<double>& local)
    {
        const auto& graph = real_h->graph();
        const auto comm = layout.comm();
        if (iteration == 1)
        {
            // The caller has already resolved the combined interval mode.
            const bool automatic = options_.automatic;
            const bool explicit_bank = options_.explicit_bank;
            const bool uniform = band_counts.empty();
            const bool direct = math->direct_scalar();
            const auto work = zone_policy::scalar_work(uniform, direct, wave->count(), graph.size(), automatic, explicit_bank);
            int enabled[] = {work.fixed_right, work.track_changes};
            if (work.track_changes)
            {
                try { prior_local_h.reset(new std::vector<double>); }
                catch (const std::bad_alloc&) { enabled[1] = 0; }
            }
            Parallel_Reduce::reduce_comm_in_place(enabled, 2, MPI_MIN, comm);
            fixed_right = enabled[0] != 0;
            if (!enabled[1]) { prior_local_h.reset(); }
        }
        refreshed = -1;
        if (!prior_local_h)
        {
            real_h->gather(local, hr);
            return;
        }
        auto current = real_h->values(local); // also verifies the graph on all ranks
        ZoneChanges changes;
        int sparse = iteration > 1 && hr.size() == static_cast<std::size_t>(graph.size());
        if (sparse)
        {
            try
            {
                sparse = graph.collect_changes(*prior_local_h, current, changes);
                const auto cost = changes.spans.size() * sizeof(int) + changes.values.size() * sizeof(double);
                // An empty owner participates even if other ranks send data.
                const auto full = current.size() * sizeof(double);
                if (full && cost >= full) { sparse = 0; }
            }
            catch (const std::bad_alloc&) { sparse = 0; }
        }
        Parallel_Reduce::reduce_comm_in_place(&sparse, 1, MPI_MIN, comm);
        if (sparse)
        {
            ZoneChanges all;
            all.spans = Parallel_Reduce::allgather_comm(changes.spans, comm);
            all.values = Parallel_Reduce::allgather_comm(changes.values, comm);
            refreshed = static_cast<int>(all.values.size());
            graph.apply_changes(std::move(all), hr);
        }
        else
        {
            const auto full = Parallel_Reduce::allgather_comm(current, comm);
            graph.unpack_real(full, hr);
        }
        prior_local_h->swap(current);
    }

    void solve(Reuse reuse, bool representatives)
    {
        std::string failure;
        bool ok = true;
        try
        {
            if (representatives)
            {
                math->propose_representatives({hr, sr, history_h, history_s}, left, trial);
            }
            else if (reuse == Reuse::None)
            {
                math->propose({hr, sr, history_h, history_s}, left, trial);
            }
            else
            {
                if (iteration == 1)
                {
                    if (reuse == Reuse::Right) { fixed_right = band_counts.empty(); }
                    math->bind_interval(sr, history_h, history_s, std::move(left), fixed_right);
                    ZoneBlocks{}.swap(history_h);
                    ZoneBlocks{}.swap(history_s);
                }
                math->propose_interval(hr, trial);
            }
            for (const double v : trial.pauli)
            {
                ok = ok && std::isfinite(v);
            }
            if (spinor_u && !representatives)
            {
                ok = ok && trial.density.size() == static_cast<std::size_t>(d->graph().size());
                for (const ZoneScalar& v : trial.density)
                {
                    ok = ok && std::isfinite(v.real()) && std::isfinite(v.imag());
                }
            }
        }
        catch (const std::exception& cause)
        {
            failure = cause.what();
            ok = false;
        }
        int failed = !ok;
        Parallel_Reduce::reduce_all(failed);
        if (failed)
        {
            throw std::runtime_error("Zone trial failed before density exchange " + failure);
        }
        if (representatives)
        {
            return;
        }
        const auto before_exchange = Clock::now();
        d->distribute(trial.pauli, local_density);
        if (spinor_u)
        {
            d->distribute_complex(trial.density, local_complex_density);
        }
        if (real_h)
        {
            solve_s = std::chrono::duration<double>(before_exchange - start).count() - gather_s;
            distribute_s = std::chrono::duration<double>(Clock::now() - before_exchange).count();
        }

        if(owner_.fast())grid_transfer::cache(owner_).bind(trial.pauli,d->graph(),{});
    }
};

ZoneStep::ZoneStep(ac::Result& owner, const ExecutionOptions& options, int step, bool check, Reuse reuse,
                   bool representatives, bool spinor_u)
    : owner_(owner), options_(options), step_(step), check_(check), reuse_(reuse),
      representatives_(representatives), spinor_u_(spinor_u) {}
ZoneStep::~ZoneStep() = default;

void ZoneStep::begin(const ZoneSetup& setup, const ZoneBanks& banks, const Wave& previous,
                     const hamilt::HContainer<ZoneScalar>& old_h, const hamilt::HContainer<ZoneScalar>& old_s)
{
    state_.reset(new State(setup.layout, owner_, options_, spinor_u_));
    State& t = *state_;
    const auto start=ac::now();auto& a=owner_;
    t.initialize(setup, banks, previous);

    const bool carry = a.fast() && a.saved;
    bool prior_operators = false;
    if (carry)
    {
        const auto sh=t.h->values(old_h);
        const auto ss=t.s->values(old_s);
        ac::check(sh==a.local_h && ss==a.local_s,setup.layout.comm(),"changed left operators");
        t.history_h=std::move(a.left_h);t.history_s=t.sr;
        a.saved=false;
    }
    else
    {
        t.old_h.reset(new ZoneLayout<ZoneScalar>(old_h, setup.layout));
        t.old_s.reset(new ZoneLayout<ZoneScalar>(old_s, setup.layout));
        if (t.resident && a.fast())
        {
            // A moving endpoint may change the new graph. Only compare the
            // previous physical banks with their own chronological snapshot.
            const auto h = t.old_h->values(old_h);
            const auto s = t.old_s->values(old_s);
            const auto& hm = t.old_h->graph();
            const auto& sm = t.old_s->graph();
            int valid = ac::same(hm.pairs(), a.previous_h.pairs)
                && ac::same(sm.pairs(), a.previous_s.pairs)
                && hm.matches_local(a.previous_h.values, h)
                && sm.matches_local(a.previous_s.values, s);
            Parallel_Reduce::reduce_comm_in_place(&valid, 1, MPI_MIN, setup.layout.comm());
            prior_operators = valid != 0;
        }
        if (prior_operators)
        {
            t.history_h = std::move(a.previous_h.values);
            t.history_s = std::move(a.previous_s.values);
        }
        a.previous_h = CurrentBank{};
        a.previous_s = CurrentBank{};
        if (!prior_operators)
        {
            t.old_h->gather(old_h, t.history_h);
            t.old_s->gather(old_s, t.history_s);
        }
    }
    const auto gather=ac::now();
    bool ready = true;
    try
    {
        t.build_math(setup, reuse_);
    }
    catch (const std::exception&)
    {
        ready = false;
    }
    collective(ready, "Failed to prepare a zone owner");
    t.connect(setup, *t.s, banks.s);

    std::ostringstream detail;
    detail<<std::scientific<<std::setprecision(12)<<"RT_BEGIN q="<<step_<<" carried="<<carry
          << " previous_operators=" << prior_operators
          <<" load="<<gather-start<<" tables="<<ac::now()-gather;
    std::cout<<detail.str()<<std::endl;
}

void ZoneStep::propose(int iteration, const ZoneBanks& banks, Wave& wave, ModuleBase::matrix& energies)
{
    State& t = *state_;
    if (t.pending || iteration != t.iteration + 1)
    {
        throw std::logic_error("Previous zone trial still pending");
    }
    t.start = Clock::now();
    t.iteration = iteration;
    t.h->gather(banks.h, t.hr);
    if (check_)
    {
        ZoneBlocks fresh;
        t.s->gather(banks.s, fresh);
        collective(fresh == t.sr, "Overlap changed within an electronic step");
    }
    sweep(t, wave, energies);
}

void ZoneStep::propose_collinear(const ZoneSetup& setup, int iteration,
                                 const CollinearBanks& banks, Density& target,
                                 const Wave& previous, Wave& wave, ModuleBase::matrix& energies)
{
    const std::vector<hamilt::HContainer<double>*>& h = banks.h;
    if (iteration == 1)
    {
        const hamilt::HContainer<double>& s = banks.s;
        const int spins = static_cast<int>(h.size());
        const int total = setup.weights.nr;
        collective(spins > 0 && spins <= 2 && total % spins == 0
                   && target.get_dmr_vec().size() == h.size() && total <= static_cast<int>(setup.points.size()),
                   "Collinear H and DMR spin layout mismatch");
        const auto setup_start = Clock::now();
        const auto* old_s = &banks.history.overlap(step_ - 1, banks.source);
        for (int spin = 0; spin < spins; ++spin)
        {
            const auto* old_h = &banks.history.hamiltonian(spin, step_ - 1, banks.source);
            const auto copied = Clock::now();
            channels_.emplace_back(new State(setup.layout, owner_, options_, false));
            State& t = *channels_.back();
            t.spin = spin;
            t.nk = total / spins;
            t.offset = spin * t.nk;
            t.bands = setup.weights.nc;
            t.occupied = prefix(setup.weights, t.offset, t.nk);
            if (t.occupied == 0 && spins == 1)
            {
                t.occupied = weighted_columns(setup.weights, &t.band_counts);
                int low = t.occupied;
                int high = t.occupied;
                Parallel_Reduce::reduce_min(low);
                Parallel_Reduce::reduce_max(high);
                if (!low || low != high || (reuse_ != Reuse::None && reuse_ != Reuse::Fold))
                {
                    throw std::logic_error("Inconsistent scalar occupation layout");
                }
            }
            t.wave.reset(new ZoneWave(t.layout, t.nk, t.bands, t.occupied, t.offset, total, &owner_.column_maps[spin]));
            if (!t.band_counts.empty()) { t.wave->limit_returns(t.band_counts, setup.weights); }
            t.import_left(setup, previous, nullptr);
            const auto wave_ready = Clock::now();
            using Map = ZoneLayout<double>;
            t.real_h.reset(new Map(*h[spin], t.layout, ZoneBasis::Scalar));
            t.real_old_h.reset(new Map(*old_h, t.layout, ZoneBasis::Scalar));
            t.d.reset(new Map(*target.get_dmr_ptr(spin + 1), t.layout, ZoneBasis::Scalar));
            const auto maps_ready = Clock::now();
            CurrentBank prior_h;
            if (EndpointBanks::take(EndpointBanks::Kind::H, EndpointBanks::Use::History,
                                    *old_h, t.layout, prior_h))
            {
                t.history_h = std::move(prior_h.values);
            }
            else { t.real_old_h->gather(*old_h, t.history_h); }
            // The two spins see the same overlap at a given endpoint. The
            // previous endpoint can have a different geometry and graph.
            if (spin == 0)
            {
                t.real_s = std::make_shared<Map>(s, t.layout, ZoneBasis::Scalar);
                t.real_old_s = std::make_shared<Map>(*old_s, t.layout, ZoneBasis::Scalar);
                t.real_s->gather(s, t.sr);
                CurrentBank prior_s;
                if (EndpointBanks::take(EndpointBanks::Kind::S, EndpointBanks::Use::History,
                                        *old_s, t.layout, prior_s))
                {
                    t.history_s = std::move(prior_s.values);
                }
                else { t.real_old_s->gather(*old_s, t.history_s); }
            }
            else
            {
                const State& first = *channels_.front();
                t.real_s = first.real_s;
                t.real_old_s = first.real_old_s;
                t.sr = first.sr;
                t.history_s = first.history_s;
            }
            const auto history_ready = Clock::now();
            bool ready = true;
            try
            {
                t.build_math(setup, reuse_);
            }
            catch (const std::exception&)
            {
                ready = false;
            }
            collective(ready, "Failed to prepare a collinear owner");
            t.connect(setup, *t.real_s, s);
            if (spins == 1 && options_.position_timing)
            {
                const auto done = Clock::now();
                std::ostringstream line;
                line << "RT_ZONE_SETUP q=" << step_
                     << " copy_s=" << std::chrono::duration<double>(copied - setup_start).count()
                     << " wave_s=" << std::chrono::duration<double>(wave_ready - copied).count()
                     << " maps_s=" << std::chrono::duration<double>(maps_ready - wave_ready).count()
                     << " history_s=" << std::chrono::duration<double>(history_ready - maps_ready).count()
                     << " math_s=" << std::chrono::duration<double>(done - history_ready).count() << '\n';
                std::cout << line.str();
            }
        }
    }
    for (auto& channel : channels_)
    {
        State& t = *channel;
        if (t.pending || iteration != t.iteration + 1)
        {
            throw std::logic_error("Previous spin trial still pending");
        }
        t.start = Clock::now();
        t.iteration = iteration;
        const auto& local_h = *h.at(t.spin);
        // request() enforces Reuse::None for both fixed-frame paths.
        if (channels_.size() == 1 && !check_ && !representatives_ && reuse_ == Reuse::Both) { t.gather_h(local_h); }
        else { t.real_h->gather(local_h, t.hr); }
        t.gather_s = std::chrono::duration<double>(Clock::now() - t.start).count();
        sweep(t, wave, energies);
    }
}

void ZoneStep::sweep(State& t, Wave& wave, ModuleBase::matrix& energies)
{
    t.solve(reuse_, representatives_);
    // The host must sew each trial, even when this iteration will be rejected.
    if (check_ || representatives_)
    {
        t.dc = t.wave->return_columns(t.trial.coefficients, wave, check_);
    }
    t.bands_to_host(energies, check_);
    t.pending = true;
}

bool ZoneStep::representative_dmk(int step, int iteration, const ModuleBase::matrix& weights,
                                  const Wave& wave, Density& target, std::ostream& log) const
{
    if (!feedback()) { return false; }
    const char* mode = options_.dmk.get();
    const bool spatial_owner = !state_ && (channels_.size() == 1 || channels_.size() == 2);
    if (!mode && (spatial_owner || state_) && options_.automatic)
    {
        mode = "zone";
    }
    const bool use = mode && std::strcmp(mode, "zone") == 0;
    const bool compare = mode && std::strcmp(mode, "check") == 0;
    int choices[] = {use, compare, !use && !compare};
    Parallel_Reduce::reduce_all(choices, 3);
    if ((choices[0] > 0) + (choices[1] > 0) + (choices[2] > 0) != 1)
    {
        if (!representatives_) { return false; }
        throw std::invalid_argument("Rank-inconsistent ABACUS_RT_DMK selection");
    }
    if (!use && !compare) { return false; }

    // Representatives need Q before trial restoration. Ordinary k owners
    // supply Q only at acceptance. Spinors own the full interleaved AO rows
    // in one state. Collinear channels can have unequal occupied widths.
    const auto available = [this](bool local, const char* reason) {
        int missing = !local;
        Parallel_Reduce::reduce_all(missing);
        if (missing && representatives_) { throw std::runtime_error(reason); }
        return missing == 0;
    };
    const bool spinor = !representatives_ && state_ && channels_.empty();
    const bool collinear = !representatives_ && !state_ && channels_.size() == 2;
    const bool single = !state_ && channels_.size() == 1;
    if (!available(spinor || single || collinear, "Missing density channel")) { return false; }
    State* channels[2] = {spinor ? state_.get() : channels_[0].get(),
                          collinear ? channels_[1].get() : nullptr};
    const int spins = collinear ? 2 : 1;
    const auto& layout = channels[0]->layout;
    const int n = layout.get_global_row_size();
    const int nr = layout.get_row_size();
    const int nc = layout.get_col_size();
    const std::size_t local_size = std::size_t(nr) * nc;
    auto& blocks = target.get_dmk_vec();
    const int total = wave.get_nk();
    bool ok = step == step_ && weights.nr == total && blocks.size() == std::size_t(total);
    for (const auto& block : blocks) { ok = ok && block.size() == local_size; }
    // Check both halves before publishing either. An unsupported spin
    // population uses the owning solver for the entire endpoint.
    for (int spin = 0; spin < spins; ++spin)
    {
        const State& t = *channels[spin];
        const bool expected_phase = representatives_ ? !t.delivered : t.delivered;
        bool valid_weights = prefix(weights, t.offset, t.nk) == t.occupied;
        if (single && !representatives_ && !t.band_counts.empty())
        {
            // A zero-padded exchange is rectangular. For the product and
            // export the physical width must agree with the solved prefix.
            std::vector<int> widths;
            valid_weights = weighted_columns(weights, &widths) == t.occupied && widths == t.band_counts;
        }
        ok = ok && &t.layout == &layout && t.pending && expected_phase && t.iteration == iteration
            && t.offset == spin * t.nk && total == spins * t.nk && weights.nc == t.bands
            && t.occupied > 0 && valid_weights
            && t.trial.coefficients.size() == std::size_t(t.wave->count()) * n * t.occupied;
        if (!representatives_)
        {
            const bool bank = spinor ? bool(t.h) : bool(t.real_h);
            ok = ok && bank && t.spin == spin && t.wave->first() >= 0
                && t.wave->first() + t.wave->count() <= t.nk && layout.desc[8] == nr
                && wave.get_k_first() && wave.get_nbasis() == nr && wave.get_nbands() == layout.ncol_bands;
            if (compare) { ok = ok && nr > 0 && wave.get_nbands() > 0 && wave.get_pointer(); }
        }
    }
    if (!available(ok, "Mismatched representative density trial")) { return false; }
    if (compare)
    {
        // The ordinary host wave is one step behind until finish(). Export a
        // private preview for the native comparison without overwriting it.
        std::unique_ptr<Wave> preview;
        if (!representatives_)
        {
            try
            {
                preview.reset(new Wave(wave));
            }
            catch (const std::exception&)
            {
                ok = false;
            }
            if (!available(ok, "DMK preview allocation failed")) { return false; }
            for (int spin = 0; spin < spins; ++spin)
            {
                const State& t = *channels[spin];
                t.wave->return_columns(t.trial.coefficients, *preview, false);
            }
        }
        const Wave& reference = preview ? *preview : wave;
        module_dm::dm_from_psi(&layout, weights, reference, target);
    }
    for (int spin = 0; spin < spins; ++spin)
    {
        if (!dmk_channel(*channels[spin], step, iteration, weights, target, compare, log))
        {
            // Allocation failed collectively before communication. Trial columns
            // are already present on the host for the representative route.
            if (representatives_ && !options_.automatic)
            {
                throw std::runtime_error("Representative density allocation failed");
            }
            return false;
        }
    }
    wave.fix_k(total - 1);
    return true;
}

bool ZoneStep::dmk_channel(State& t, int step, int iteration, const ModuleBase::matrix& weights,
                           Density& target, bool compare, std::ostream& log) const
{
    const auto start = Clock::now();
    const auto& layout = t.layout;
    const int n = layout.get_global_row_size();
    const int nr = layout.get_row_size();
    const int nc = layout.get_col_size();
    const int occ = t.occupied;
    const std::size_t extent = std::size_t(n) * occ;
    const std::size_t local_size = std::size_t(nr) * nc;
    auto& blocks = target.get_dmk_vec();

    // ZoneWave already checked n*occ*nk against the collective count limit.
    // Each k has exactly one owner. Share only the physical endpoint columns.
    int threads = 1;
#ifdef _OPENMP
    threads = std::min(t.nk, omp_get_max_threads());
#endif
    ZoneBlocks columns;
    // Full-zone owners have contiguous disjoint k ranges. Collect them
    // once for both the density product and the subsequent host export.
    const char* request = options_.columns.get();
    int share = !representatives_ && zone_policy::selected(request, "shared", options_.automatic);
    Parallel_Reduce::reduce_comm_in_place(&share, 1, MPI_MIN, layout.comm());
    std::vector<ZoneBlocks> scratch;
    std::vector<double> errors;
    const std::size_t panel = (std::size_t(nr) + nc) * occ;
    const std::size_t extra = compare ? local_size : 0;
    int failed = 0;
    try
    {
        if (!share) { columns.resize(extent * t.nk); }
        scratch.resize(threads);
        for (auto& space : scratch) { space.resize(panel + extra); }
        errors.resize(t.nk);
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, layout.comm());
    if (failed) { return false; }
    if (share)
    {
        if (!t.real_h && owner_.fast())
        {
            auto& work = owner_.column_workspace;
            // This final trial no longer needs its transformed operators.
            // The all-gather overwrites every active element before export.
            t.math->release_plane(work);
            columns.swap(work);
        }
        Parallel_Reduce::allgather_into(t.trial.coefficients, layout.comm(), columns);
    }
    else
    {
        const std::size_t offset = extent * t.wave->first();
        std::copy(t.trial.coefficients.begin(), t.trial.coefficients.end(), columns.begin() + offset);
        const int size = static_cast<int>(columns.size());
        Parallel_Reduce::reduce_comm_in_place(columns.data(), size, MPI_SUM, layout.comm());
    }

    // Match dm_from_psi: Q = [wg conj(C)] C^T in column-major BLACS storage.
    // Keep the full physical weight. For representatives only sewing divides by star size.
    const ZoneScalar one(1.0);
    const ZoneScalar zero(0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int k = 0; k < t.nk; ++k)
    {
        if (nr == 0 || nc == 0) { continue; }
        int worker = 0;
#ifdef _OPENMP
        worker = omp_get_thread_num();
#endif
        auto* left = scratch[worker].data();
        auto* right = left + std::size_t(nr) * occ;
        const int width = t.band_counts.empty() ? occ : t.band_counts[k];
        for (int b = 0; b < width; ++b)
        {
            const auto* v = columns.data() + k * extent + b * n;
            const double w = weights(t.offset + k, b);
            for (int i = 0; i < nr; ++i) { left[i + b * nr] = w * std::conj(v[layout.local2global_row(i)]); }
            for (int j = 0; j < nc; ++j) { right[j + b * nc] = v[layout.local2global_col(j)]; }
        }
        auto* out = compare ? left + panel : blocks[t.offset + k].data();
        BlasConnector::gemm_cm('N', 'T', nr, nc, width, one, left, nr, right, nc, zero, out, nr);
        if (compare)
        {
            for (std::size_t i = 0; i < local_size; ++i)
            {
                const double delta = std::abs(out[i] - blocks[t.offset + k][i]);
                if (!std::isfinite(delta)) { errors[k] = std::numeric_limits<double>::infinity(); }
                else { errors[k] = std::max(errors[k], delta); }
            }
        }
    }
    std::ostringstream row;
    const char* tag = representatives_ ? "RT_REP_DMK" : "RT_ACCEPT_DMK";
    const char* mode = compare ? "check" : "zone";
    row << std::scientific << std::setprecision(16)
        << tag << " step=" << step << " iter=" << iteration << " mode=" << mode
        << " nk=" << t.nk << " occupied=" << occ
        << " seconds_local=" << std::chrono::duration<double>(Clock::now() - start).count();
    if (compare)
    {
        double maximum = *std::max_element(errors.begin(), errors.end());
        Parallel_Reduce::reduce_comm_in_place(&maximum, 1, MPI_MAX, layout.comm());
        row << " dDMK=" << maximum;
    }
    if (share)
    {
        t.accepted_columns.swap(columns);
        row << " shared=1";
    }
    if (channels_.size() == 2) { row << " spin=" << t.spin << " offset=" << t.offset; }
    log << row.str() << std::endl;
    return true;
}

void ZoneStep::density(Density& target, int iteration, std::ostream& log)
{
    if (channels_.empty())
    {
        emit(*state_, target, iteration, log);
        return;
    }
    std::vector<const std::vector<double>*> local;
    for (auto& channel : channels_)
    {
        emit(*channel, target, iteration, log);
        local.push_back(&channel->local_density);
    }
    if (provides_density())
    {
        target.import_zone_channels(local, channels_.front()->layout);
        auto* view = ScalarTrial::active();
        if (view && channels_.size() == 1)
        {
            const State& state = *channels_.front();
            const char* option = options_.grid_density.get();
            int flags[] = {!zone_policy::selected(option, "direct", options_.automatic),
                           !(option && std::strcmp(option, "check") == 0)};
            Parallel_Reduce::reduce_comm_in_place(flags, 2, MPI_MAX, state.layout.comm());
            if (!flags[0] || !flags[1])
            {
                // distribute() has already reduced this entire real D(R).
                view->source = target.get_dmr_ptr(1);
                view->values = &state.trial.pauli;
                view->pairs = &state.d->graph().pairs();
                view->check = !flags[1];
            }
        }
    }
}

void ZoneStep::spinor_density(hamilt::HContainer<ZoneScalar>& target, int iteration, std::ostream& log) const
{
    if (!state_ || !state_->spinor_u || !state_->pending || !state_->delivered || state_->iteration != iteration)
    {
        throw std::logic_error("Mismatched zone trial spinor density");
    }
    const State& t = *state_;
    if (check_)
    {
        const std::vector<ZoneScalar> ref = t.d->values_complex(target);
        collective(ref.size() == t.local_complex_density.size(), "Zone reference spinor DMR");
        double diff = 0.0;
        for (std::size_t j = 0; j < ref.size(); ++j)
        {
            const double delta = std::abs(t.local_complex_density[j] - ref[j]);
            diff = std::isfinite(delta) ? std::max(diff, delta) : std::numeric_limits<double>::infinity();
        }
        Parallel_Reduce::reduce_max(diff);
        std::ostringstream row;
        row << std::scientific << std::setprecision(16)
            << "RT_ZONE_SPINOR_DMR step=" << step_ << " iter=" << iteration
            << " mode=check dSpinorDMR=" << diff;
        log << row.str() << std::endl;
        if (!std::isfinite(diff) || diff > 1.e-10)
        {
            throw std::runtime_error("Zone spinor DMR disagrees with reference");
        }
        return;
    }
    t.d->validate_complex(target);
    int invalid = t.local_complex_density.size() != target.get_nnr();
    for (std::size_t j = 0; !invalid && j < t.local_complex_density.size(); ++j)
    {
        const ZoneScalar& x = t.local_complex_density[j];
        invalid |= !std::isfinite(x.real()) || !std::isfinite(x.imag());
    }
    Parallel_Reduce::reduce_comm_in_place(&invalid, 1, MPI_MAX, t.layout.comm());
    if (invalid)
    {
        throw std::invalid_argument("Invalid zone complex spinor density import");
    }
    std::size_t offset = 0;
    for (int p = 0; p < target.size_atom_pairs(); ++p)
    {
        auto& pair = target.get_atom_pair(p);
        const int size = pair.get_size();
        for (std::size_t r = 0; size && r < pair.get_R_size(); ++r)
        {
            std::copy_n(t.local_complex_density.data() + offset, size, pair.get_pointer(r));
            offset += size;
        }
    }
}

void ZoneStep::emit(State& t, Density& target, int iteration, std::ostream& log)
{
    if (!t.pending || t.delivered || t.iteration != iteration)
    {
        throw std::logic_error("Mismatched zone trial density");
    }
    if (feedback())
    {
        // The batched kernel orthogonalizes every occupied k before emitting
        // its density. Retain the same per-k diagnostics as the host solver.
        for (int k = 0; k < t.nk; ++k)
        {
            const int active = t.band_counts.empty() ? t.occupied : t.band_counts[k];
            log << "RT_OCCUPIED_LOWDIN step=" << step_ << " k=" << t.offset + k << " selected=" << active
                << " bands=" << t.bands << " apply=1 metric=endpoint" << '\n';
            if (active != t.bands)
            {
                log << "RT_OCCUPIED_PROPAGATION rhs=" << active << " total=" << t.bands
                    << " backend=CPU" << '\n';
            }
        }
        log.flush();
    }
    if (representatives_)
    {
        report(t, iteration, 0.0, log);
        t.delivered = true;
        return;
    }
    double dd = 0;
    auto& local = *target.get_dmr_ptr(t.spin + 1);
    if (check_)
    {
        const std::vector<double> ref = t.d->values(local);
        collective(target.is_dmr_ready() && ref.size() == t.local_density.size(), "Zone reference DMR");
        for (std::size_t j = 0; j < ref.size(); ++j)
        {
            dd = std::max(dd, error(t.local_density[j], ref[j]));
        }
        Parallel_Reduce::reduce_max(dd);
    }
    else
    {
        t.d->validate(local);
        if (!t.real_h)
        {
            target.import_zone_dmr(t.local_density, local, t.layout);
        }
    }
    report(t, iteration, dd, log);
    t.delivered = true;
}

void ZoneStep::report(const State& t, int iteration, double dd, std::ostream& log) const
{
    const double elapsed = std::chrono::duration<double>(Clock::now() - t.start).count();
    std::ostringstream row;
    row << std::scientific << std::setprecision(16)
        << "RT_ZONE step=" << step_ << " iter=" << iteration << " mode=" << (check_ ? "check" : "feedback")
        << " nk=" << t.nk << " occupied=" << t.occupied << " DMR=" << t.d->graph().size()
        << " seconds_local=" << elapsed;
    if (iteration == 1)
    {
        row << " left_columns=" << (t.resident ? "resident" : "gather")
            << " column_map=" << (t.wave->reused_map() ? "reuse" : "build");
    }
    if (representatives_)
    {
        row << " density=sewn";
    }
    if (t.real_h)
    {
        row << " spin=" << t.spin << " offset=" << t.offset
            << " gather_s=" << t.gather_s << " solve_s=" << t.solve_s
            << " distribute_s=" << t.distribute_s << " four=" << int(t.trial.plane_points == 4);
        if (t.prior_local_h) { row << " scalar_interval=1"; }
        row << " fixed_rhs=" << t.fixed_right;
        if (t.prior_local_h && iteration > 1 && t.refreshed < 0) { row << " h_exchange=full"; }
        if (t.refreshed >= 0) { row << " changed_h=" << t.refreshed; }
    }
    if (reuse_ != Reuse::None)
    {
        row << " interval=" << zone_policy::interval_name(reuse_)
            << " cold=" << (iteration == 1) << " local_k=" << t.wave->count()
            << " fixed_elements=" << t.math->interval_elements() << " compact=" << t.math->scalar_metrics();
    }
    if (reuse_ == Reuse::Series || reuse_ == Reuse::Both || reuse_ == Reuse::Plane)
    {
        const int plane_points = t.trial.plane_points ? t.wave->count() : 0;
        int counts[] = {t.trial.series_hits, plane_points, t.trial.recovered_k};
        double maximum = t.trial.max_defect_squared;
        Parallel_Reduce::reduce_comm_in_place(counts, 3, MPI_SUM, t.layout.comm());
        if (counts[2] > 0)
        {
            row << " recovered_k=" << counts[2];
        }
        row << " plane_k=" << counts[1];
        if (reuse_ != Reuse::Plane)
        {
            Parallel_Reduce::reduce_comm_in_place(&maximum, 1, MPI_MAX, t.layout.comm());
            row << " series_hits=" << counts[0] << " pre_gram_frobenius=" << std::sqrt(maximum);
        }
    }
    if (check_)
    {
        row << " dC=" << t.dc << " dE_Ry=" << t.de;
        if (!representatives_)
        {
            row << " dDMR=" << dd;
        }
    }
    log << row.str() << std::endl;
    if (check_ && (t.dc > 1.e-9 || t.de > 1.e-10 || dd > 1.e-10))
    {
        throw std::runtime_error("Zone feedback disagrees with reference");
    }
}

void ZoneStep::probe(const hamilt::HContainer<ZoneScalar>& fresh, Density& target,
                     const zone_sampling::Sample& sample)
{
    if (!state_ || !feedback() || state_->pending || state_->delivered || state_->iteration < 1
        || state_->iteration > 2 || state_->nk != sample.count || sample.indices.empty())
    {
        throw std::logic_error("A response requires a rejected full-zone trial");
    }
    State& t = *state_;
    std::vector<double> response,local;
    t.h->gather(fresh,t.hr);
    bool ready = true;
    try
    {
        t.math->probe(t.hr, t.trial.coefficients, sample, response);
    }
    catch (const std::exception& cause)
    {
        ready = false;
        std::cerr << "RT probe: " << cause.what() << std::endl;
    }
    collective(ready, "Failed to form trial response");
    t.d->distribute(response,local);

    if(owner_.fast())grid_transfer::cache(owner_).bind(t.trial.pauli,t.d->graph(),std::move(response));
    for(std::size_t j=0; j<local.size(); ++j) local[j]+=t.local_density.at(j);
    target.import_zone_dmr(local,*target.get_dmr_ptr(1),t.layout);
}

void ZoneStep::finish(int iteration, bool accepted, Wave& wave, std::ostream& log, bool keep_columns)
{
    if (state_)
    {
        finish_channel(*state_, iteration, accepted, wave, log);
    }
    for (const auto& channel : channels_)
    {
        finish_channel(*channel, iteration, accepted, wave, log);
    }
    if (accepted)
    {
        owner_.clear_columns();
        if (keep_columns && provides_density() && !owner_.save_next)
        {
            if (state_) { state_->retain(step_); }
            for (auto& channel : channels_) { channel->retain(step_); }
        }
        state_.reset();
        channels_.clear();
    }
}

void ZoneStep::finish_channel(State& t, int iteration, bool accepted, Wave& wave, std::ostream& log)
{
    if (!t.pending || !t.delivered || t.iteration != iteration)
    {
        throw std::logic_error("Zone acceptance out of sequence");
    }
    if (accepted && provides_density())
    {
        if (t.accepted_columns.empty())
        {
            // Native DMK builds do not call the shared-column exporter.
            if (!t.real_h && owner_.fast()) { t.math->release_plane(owner_.column_workspace); }
            t.wave->return_columns(t.trial.coefficients, wave, false);
        }
        else
        {
            t.wave->return_shared(t.accepted_columns, wave);
            if (!t.real_h && owner_.fast()) { t.accepted_columns.swap(owner_.column_workspace); }
        }
        ++owner_.counters.psi_exports;
        if (t.real_h && channels_.size() == 1 && EndpointBanks::active())
        {
            auto& banks = *EndpointBanks::active();
            banks.save(EndpointBanks::Kind::H, *t.real_h, t.hr, step_);
            banks.save(EndpointBanks::Kind::S, *t.real_s, t.sr, step_);
        }

        auto& a=owner_;
        if (!t.real_h && a.active())
        {
            a.d = std::move(t.trial.density);
            a.accept();
            a.first=t.wave->first();a.count=t.wave->count();a.bands=t.occupied;
            a.dmap=t.d->graph().pairs();
            a.map=std::move(t.h);
            a.c=std::move(t.trial.coefficients);
            a.s.pairs=t.s->graph().pairs();
            a.s.values=std::move(t.sr);

            if(a.save_next){
                a.sm=std::move(t.s);
                a.dm=std::move(t.d);
            }
        }
        log << "RT_ZONE_EXPORT step=" << step_ << " iter=" << iteration << " nk=" << t.nk;
        if (t.real_h)
        {
            log << " spin=" << t.spin;
        }
        log << std::endl;
    }
    ZoneBlocks().swap(t.accepted_columns);
    t.pending = false;
    t.delivered = false;
}
} // namespace module_rt
#endif
