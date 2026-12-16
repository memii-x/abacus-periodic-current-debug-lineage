#include "accepted.h"
#include "route.h"
#include "zone_sampling.h"
#include "fstream"
#include "zone_step.h"

#ifdef __MPI
#include "band_energy.h"
#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <limits>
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

bool inactive(const char* key)
{
    const char* value = std::getenv(key);
    return !value || !value[0] || std::string(value) == "off";
}

void collective(bool ok, const char* reason)
{
    int failed = !ok;
    Parallel_Reduce::reduce_all(failed);
    if (failed)
    {
        throw std::runtime_error(reason);
    }
}

int prefix(const ModuleBase::matrix& weights)
{
    if (weights.nr < 1 || weights.nc < 1)
    {
        return 0;
    }
    int b = 0;
    while (b < weights.nc && weights(0, b) > 0)
    {
        ++b;
    }
    for (int k = 0; k < weights.nr; ++k)
    {
        for (int j = 0; j < weights.nc; ++j)
        {
            const double w = weights(k, j);
            if (!std::isfinite(w) || (j < b ? w <= 0 || w != weights(k, 0) : w != 0))
            {
                return 0;
            }
        }
    }
    return b;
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
    int nk = 0;
    int bands = 0;
    int occupied = 0;
    int iteration = 0;
    bool pending = false;
    bool delivered = false;
    std::unique_ptr<ZoneWave> wave;
    std::unique_ptr<ZoneLayout<ZoneScalar>> h;
    std::unique_ptr<ZoneLayout<ZoneScalar>> s;
    std::unique_ptr<ZoneLayout<ZoneScalar>> old_h;
    std::unique_ptr<ZoneLayout<ZoneScalar>> old_s;
    std::unique_ptr<ZoneLayout<double>> d;
    std::unique_ptr<ZoneMath> math;
    ZoneBlocks left;
    ZoneBlocks history_h;
    ZoneBlocks history_s;
    ZoneBlocks sr;
    ZoneBlocks hr;
    ZoneTrial trial;
    std::vector<double> local_density;
    std::vector<double> energies;
    double dc = 0;
    double de = 0;
    Clock::time_point start;

    explicit State(const Parallel_Orbitals& ao) : layout(ao) {}

    void initialize(const ZoneSetup& setup, const ZoneBanks& banks, const Wave& previous)
    {
        nk = static_cast<int>(setup.points.size());
        bands = setup.weights.nc;
        occupied = prefix(setup.weights);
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
        wave.reset(new ZoneWave(layout, nk, bands, occupied));

        auto& a=ac::shared();
        if(a.fast&&a.saved){
            ac::check(a.prev_step+1==a.q && a.prev_source==a.source && wave->first()==a.first && wave->count()==a.count
                      && occupied==a.bands && a.map && a.sm && a.dm,layout.comm(),"lost saved grid");
            h=std::move(a.map);
            s=std::move(a.sm);
            d=std::move(a.dm);
            h->validate(banks.h);
            d->validate(banks.density);
            ac::check(s->values(banks.s)==a.local_s,layout.comm(),"changed same geometry S");
            left=std::move(a.left_c);
            sr=std::move(a.left_s);
            return;
        }
        left = wave->gather(previous);
        h.reset(new ZoneLayout<ZoneScalar>(banks.h, layout));
        s.reset(new ZoneLayout<ZoneScalar>(banks.s, layout));
        d.reset(new ZoneLayout<double>(banks.density, layout));
        s->gather(banks.s, sr);
        if(a.fast&&a.save_next)a.local_s=s->values(banks.s);
    }

    void build_math(const ZoneSetup& setup, Reuse reuse)
    {
        ZoneDimensions shape;
        shape.first_k = wave->first();
        shape.n = layout.get_global_row_size();
        shape.occupied = occupied;
        shape.dt_au = setup.dt_fs / ModuleBase::AU_to_FS;
        for (int i = 0; i < wave->count(); ++i)
        {
            const int k = wave->first() + i;
            shape.points.push_back(setup.points.at(k));
            shape.weights.push_back(setup.weights(k, 0));
        }
        const ZoneGeometry geometry{h->graph(), s->graph(), (old_h?old_h->graph():h->graph()), (old_s?old_s->graph():s->graph()), d->graph()};
        const bool series = reuse == Reuse::Series || reuse == Reuse::Both;
        const bool planes = reuse == Reuse::Plane || reuse == Reuse::Both;
        math.reset(new ZoneMath(shape, geometry, setup.fields, series, planes));
        energies.resize(std::size_t(nk) * occupied);
    }

    void bands_to_host(ModuleBase::matrix& output, bool check)
    {
        std::fill(energies.begin(), energies.end(), 0.0);
        const int offset = wave->first() * occupied;
        std::copy(trial.energies.begin(), trial.energies.end(), energies.begin() + offset);
        const int count = nk * occupied;
        Parallel_Reduce::reduce_comm_in_place(energies.data(), count, MPI_SUM, layout.comm());
        de = 0;
        for (int k = 0; k < nk; ++k)
        {
            for (int j = 0; j < occupied; ++j)
            {
                const double e = energies[k * occupied + j];
                if (check)
                {
                    de = std::max(de, error(e, output(k, j)));
                }
                else
                {
                    output(k, j) = e;
                }
            }
        }
        if (check)
        {
            Parallel_Reduce::reduce_max(de);
        }
    }

    void solve(Reuse reuse)
    {
        std::string failure;
        bool ok = true;
        try
        {
            if (reuse == Reuse::None)
            {
                math->propose({hr, sr, history_h, history_s}, left, trial);
            }
            else
            {
                if (iteration == 1)
                {
                    math->bind_interval(sr, history_h, history_s, std::move(left), reuse == Reuse::Right);
                    ZoneBlocks{}.swap(history_h);
                    ZoneBlocks{}.swap(history_s);
                }
                math->propose_interval(hr, trial);
            }
            for (const double e : trial.energies)
            {
                ok = ok && std::isfinite(e);
            }
            for (const auto& c : trial.coefficients)
            {
                ok = ok && std::isfinite(c.real()) && std::isfinite(c.imag());
            }
            for (const double v : trial.pauli)
            {
                ok = ok && std::isfinite(v);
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
        d->distribute(trial.pauli, local_density);

        if(ac::shared().fast)grid_transfer::cache().bind(trial.pauli,d->graph(),{});
    }
};

ZoneStep::ZoneStep(int step, bool check, Reuse reuse)
    : step_(step), check_(check), reuse_(reuse) {}
ZoneStep::~ZoneStep() = default;

std::unique_ptr<ZoneStep> ZoneStep::request(int step, bool compatible)
{
    const char* option = std::getenv("ABACUS_RT_ZONE");
    const std::string mode = option ? option : "off";
    const bool off = mode.empty() || mode == "off";
    const bool check = mode == "check";
    const bool feedback = mode == "feedback";

    const bool allowed = off || (compatible && !prints_band_energy_matrix()
                                  && inactive("ABACUS_RT_K_OWNER") && inactive("ABACUS_RT_FOLD"));
    int flags[] = {off, check, feedback, !allowed || !(off || check || feedback)};
    Parallel_Reduce::reduce_all(flags, 4);
    if (flags[3] || (flags[0] > 0) + (flags[1] > 0) + (flags[2] > 0) != 1)
    {
        throw std::invalid_argument("ABACUS_RT_ZONE requires one compatible full-zone CPU mode");
    }
    if (off)
    {
        return nullptr;
    }
    const char* setting = std::getenv("ABACUS_RT_INTERVAL");
    const std::string interval = setting ? setting : "";
    const bool fold = interval == "fold";
    const bool right = interval == "rhs";
    const bool full = interval.empty() || interval == "off";
    const bool series = interval == "series";
    const bool planes = interval == "planes";
    const bool both = interval == "planes_series";
    int choices[] = {full, fold, right, series, planes, both, !(full || fold || right || series || planes || both)};
    Parallel_Reduce::reduce_all(choices, 7);
    const Reuse modes[] = {Reuse::None, Reuse::Fold, Reuse::Right, Reuse::Series, Reuse::Plane, Reuse::Both};
    Reuse reuse = Reuse::None;
    int selected = 0;
    for (int i = 0; i < 6; ++i)
    {
        if (choices[i])
        {
            ++selected;
            reuse = modes[i];
        }
    }
    if (choices[6] || selected != 1)
    {
        throw std::invalid_argument("Inconsistent or unknown zone interval rule");
    }
    return std::unique_ptr<ZoneStep>(new ZoneStep(step, check, reuse));
}

void ZoneStep::begin(const ZoneSetup& setup, const ZoneBanks& banks, const Wave& previous,
                     const hamilt::HContainer<ZoneScalar>& old_h, const hamilt::HContainer<ZoneScalar>& old_s)
{
    state_.reset(new State(setup.layout));
    State& t = *state_;
    const auto start=ac::now();auto& a=ac::shared();
    t.initialize(setup, banks, previous);

    const bool carry=a.fast&&a.saved;
    if(carry){
        const auto sh=t.h->values(old_h);
        const auto ss=t.s->values(old_s);
        ac::check(sh==a.local_h && ss==a.local_s,setup.layout.comm(),"changed left operators");
        t.history_h=std::move(a.left_h);t.history_s=t.sr;
        a.saved=false;
    }else{
    t.old_h.reset(new ZoneLayout<ZoneScalar>(old_h, setup.layout));
    t.old_s.reset(new ZoneLayout<ZoneScalar>(old_s, setup.layout));
    t.old_h->gather(old_h, t.history_h);
    t.old_s->gather(old_s, t.history_s);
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

    std::ostringstream detail;
    detail<<std::scientific<<std::setprecision(12)<<"RT_BEGIN q="<<step_<<" carried="<<carry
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
    t.solve(reuse_);
    t.dc = check_ ? t.wave->return_columns(t.trial.coefficients, wave, true) : 0.0;
    t.bands_to_host(energies, check_);
    t.pending = true;
}

void ZoneStep::density(Density& target, int iteration, std::ostream& log)
{
    State& t = *state_;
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
            log << "RT_OCCUPIED_LOWDIN step=" << step_ << " k=" << k << " selected=" << t.occupied
                << " bands=" << t.bands << " apply=1 metric=endpoint" << std::endl;
            if (t.occupied != t.bands)
            {
                log << "RT_OCCUPIED_PROPAGATION rhs=" << t.occupied << " total=" << t.bands
                    << " backend=CPU" << std::endl;
            }
        }
    }
    double dd = 0;
    auto& local = *target.get_dmr_ptr(1);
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
        target.import_zone_dmr(t.local_density, local, t.layout);
    }
    const double elapsed = std::chrono::duration<double>(Clock::now() - t.start).count();
    std::ostringstream row;
    row << std::scientific << std::setprecision(16)
        << "RT_ZONE step=" << step_ << " iter=" << iteration << " mode=" << (check_ ? "check" : "feedback")
        << " nk=" << t.nk << " occupied=" << t.occupied << " DMR=" << t.d->graph().size()
        << " seconds_local=" << elapsed;
    if (reuse_ != Reuse::None)
    {
        const char* rules[] = {"off", "fold", "rhs", "series", "planes", "planes_series"};
        row << " interval=" << rules[static_cast<int>(reuse_)]
            << " cold=" << (iteration == 1) << " local_k=" << t.wave->count()
            << " fixed_elements=" << t.math->interval_elements() << " compact=" << t.math->scalar_metrics();
    }
    if (reuse_ == Reuse::Series || reuse_ == Reuse::Both || reuse_ == Reuse::Plane)
    {
        int counts[] = {t.trial.series_hits, t.trial.plane_points ? t.wave->count() : 0};
        double maximum = t.trial.max_defect_squared;
        Parallel_Reduce::reduce_comm_in_place(counts, 2, MPI_SUM, t.layout.comm());
        row << " plane_k=" << counts[1];
        if (reuse_ != Reuse::Plane)
        {
            Parallel_Reduce::reduce_comm_in_place(&maximum, 1, MPI_MAX, t.layout.comm());
            row << " series_hits=" << counts[0] << " pre_gram_frobenius=" << std::sqrt(maximum);
        }
    }
    if (check_)
    {
        row << " dC=" << t.dc << " dE_Ry=" << t.de << " dDMR=" << dd;
    }
    log << row.str() << std::endl;
    if (check_ && (t.dc > 1.e-9 || t.de > 1.e-10 || dd > 1.e-10))
    {
        throw std::runtime_error("Zone feedback disagrees with reference");
    }
    t.delivered = true;
}

void ZoneStep::probe(const hamilt::HContainer<ZoneScalar>& fresh, Density& target)
{
    if (!state_ || !feedback() || state_->pending || state_->delivered || state_->iteration < 1
        || state_->iteration > 2 || state_->nk != zone_sampling::k_count)
    {
        throw std::logic_error("A response requires a rejected full-zone trial");
    }
    State& t = *state_;
    std::vector<double> response,local;
    t.h->gather(fresh,t.hr);
    bool ready = true;
    try
    {
        t.math->probe(t.hr, t.trial.coefficients, response);
    }
    catch (const std::exception& cause)
    {
        ready = false;
        std::cerr << "RT probe: " << cause.what() << std::endl;
    }
    collective(ready, "Failed to form trial response");
    t.d->distribute(response,local);

    if(ac::shared().fast)grid_transfer::cache().bind(t.trial.pauli,t.d->graph(),std::move(response));
    for(std::size_t j=0; j<local.size(); ++j) local[j]+=t.local_density.at(j);
    target.import_zone_dmr(local,*target.get_dmr_ptr(1),t.layout);
}

void ZoneStep::finish(int iteration, bool accepted, Wave& wave, std::ostream& log)
{
    State& t = *state_;
    if (!t.pending || !t.delivered || t.iteration != iteration)
    {
        throw std::logic_error("Zone acceptance out of sequence");
    }
    if (accepted && !check_)
    {
        t.wave->return_columns(t.trial.coefficients, wave, false);

        auto& a=ac::shared();
        if(a.active){
            a.accepted=true;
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
        log << "RT_ZONE_EXPORT step=" << step_ << " iter=" << iteration << " nk=" << t.nk << std::endl;
    }
    t.pending = false;
    t.delivered = false;
    if (accepted)
    {
        state_.reset();
    }
}
} // namespace module_rt
#endif
