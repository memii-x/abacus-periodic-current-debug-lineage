#ifndef MODULE_RT_ACCEPTED_H
#define MODULE_RT_ACCEPTED_H
#include "source_base/parallel_reduce.h"
#include "zone_current.h"
#include "zone_sampling.h"
#include "source_base/timer_wrapper.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <iostream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <stdexcept>

// The solver owns the handoff. A geometry interval owns its trial buffers.
namespace module_rt { struct ZoneColumnMap; }
namespace spatial_probe { struct Dual; }
namespace grid_transfer {struct Cache;}
namespace project_u {struct Sites;}
namespace ac {
using namespace module_rt;
inline double maximum(double x,double y){return std::isfinite(y)?std::max(x,y):HUGE_VAL;}
using C=ZoneScalar;
using VC=std::vector<C>;
using Pairs=std::vector<ZonePair>;
inline double now(){return ModuleBase::get_time();}
inline bool same(const Pairs& a,const Pairs& b){
    if(a.size()!=b.size())return false;
    for(std::size_t j=0;j<a.size();++j){
        const auto& x=a[j];const auto& y=b[j];
        if(x.row!=y.row||x.col!=y.col||x.rows!=y.rows||x.cols!=y.cols||x.offset!=y.offset||x.images.size()!=y.images.size())return false;
        for(std::size_t t=0;t<x.images.size();++t){
            const auto& v=x.images[t];const auto& w=y.images[t];
            if(v.x!=w.x||v.y!=w.y||v.z!=w.z)return false;
        }
    }
    return true;
}
inline void check(bool local,MPI_Comm comm,const char* label){
    int failed=!local;
    Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, comm);
    if(failed)throw std::runtime_error(label);
}
struct Result {
    struct AcceptedArtifacts
    {
        int step = -1;
        unsigned long long source_version = 0;
        bool host_psi_ready = false;
        bool host_dmk_ready = false;
        bool h_eff_ready = false;
        bool current_borrowed = false;
        bool current_done = false;
        bool berry_done = false;

        void reset_step()
        {
            current_borrowed = false;
            current_done = false;
            berry_done = false;
            h_eff_ready = false;
        }

        void publish(int accepted_step, unsigned long long version,
                     bool psi_ready, bool dmk_ready, bool heff_ready)
        {
            step = accepted_step;
            source_version = version;
            host_psi_ready = psi_ready;
            host_dmk_ready = dmk_ready;
            h_eff_ready = heff_ready;
        }

        bool psi_matches(int expected_step, unsigned long long expected_version, bool check_version) const
        {
            if (!host_psi_ready || step != expected_step) { return false; }
            return !check_version || (expected_version != 0 && source_version == expected_version);
        }

        bool dmk_matches(int expected_step, unsigned long long expected_version, bool check_version) const
        {
            if (!host_dmk_ready || step != expected_step) { return false; }
            return !check_version || (expected_version != 0 && source_version == expected_version);
        }
    };

    struct RuntimeCounters
    {
        unsigned long long psi_exports = 0;
        unsigned long long dmk_owner = 0;
        unsigned long long dmk_fallback = 0;
        unsigned long long dmk_deferred = 0;
        unsigned long long dmk_discarded = 0;
        unsigned long long wave_gather = 0;
        unsigned long long bank_copies = 0;
        unsigned long long pauli_calls = 0;
        unsigned long long pred_used = 0;
        unsigned long long berry_checks = 0;
    };

    bool active() const { return mode_ != zone_sampling::Handoff::Off; }
    bool fast() const { return mode_ == zone_sampling::Handoff::Fast || compare_grid(); }
    bool accepted() const { return phase_ != Phase::Trial; }
    bool reads_current() const { return read_current_; }
    bool pending_current() const { return read_current_ && phase_ == Phase::Accepted; }
    void accept() { phase_ = Phase::Accepted; }
    AcceptedArtifacts artifacts;
    RuntimeCounters counters;
    int q=0,first=0,count=0,bands=0;
    unsigned long long source=0;
    double stamp[22]={},old_energy=0.,new_energy=0.,error=0.,prep=0.,sparse_time=0.,check_time=0.;
    double gv=0.,trial=0.,outside=0.,obs=0.;
    std::unique_ptr<ZoneLayout<C>> map;
    bool saved=false,save_next=false;
    int prev_step=-1;
    unsigned long long prev_source=0;
    VC left_c,left_h,left_s,local_s,local_h;
    // Write-only staging for the next allgather within an ionic interval.
    // No coefficient, view, ownership map or version survives as an input.
    VC column_workspace;
    // Only the coefficients survive a change of geometry. The next
    // solver independently validates the source, image frame and layout.
    std::array<EndpointColumns, 2> columns;
    // Distribution indices only. ZoneWave rechecks both axes on every rank.
    std::array<std::shared_ptr<const ZoneColumnMap>, 2> column_maps;
    void clear_columns() { columns = {}; }
    void publish_source(unsigned long long version)
    {
        source = version;
        for (auto& slice : columns)
        {
            if (slice.step == q) { slice.source = version; }
        }
    }
    std::unique_ptr<ZoneLayout<C>> sm;
    std::unique_ptr<ZoneLayout<double>> dm;
    Pairs dmap;
    VC d,c;
    CurrentBank h,s;
    // The previous unphased spinor banks are checked against the actual
    // H/S history at the next geometry, independently of the current map.
    CurrentBank previous_h;
    CurrentBank previous_s;
    std::array<CurrentBank,3> axes;
    bool axes_set=false,deferred=false;
    // Owned by the ionic interval. Raw addresses and orbital products
    // must not survive a move, even when all dimensions remain identical.
    std::shared_ptr<grid_transfer::Cache> transfer;
    std::shared_ptr<project_u::Sites> project;
    std::shared_ptr<spatial_probe::Dual> sampling;
    int interval=0,origin=0;
    // A diagnostic grid projection compares independent constructions.
    // Its cost must not recur on every ordinary ionic interval.
    bool compare_grid() const { return mode_ == zone_sampling::Handoff::VerifyGrid; }
    // H and S are replicated. Only C is sliced over k owners, so a valid
    // endpoint can have no local columns while still owning BLACS rows.
    bool current_ready(unsigned long long version, int step, int nk, int orbitals) const
    {
        if (!fast() || !pending_current() || !source || version != source || q != step
            || h.values.empty() || s.values.empty() || nk <= 0 || first < 0 || count < 0 || first > nk - count
            || bands <= 0 || bands > orbitals || nk > std::numeric_limits<int>::max() / orbitals / bands)
        {
            return false;
        }
        return c.size() == std::size_t(count) * orbitals * bands;
    }
    void begin(int first){
        const int next=interval+1;
        const auto kept_artifacts = artifacts;
        const auto kept_counters = counters;
        std::array<std::shared_ptr<const ZoneColumnMap>, 2> maps = std::move(column_maps);
        // Import still checks step, source, layout, k points and endpoint
        // field collectively. No operator bank crosses this reset.
        std::array<EndpointColumns, 2> previous = std::move(columns);
        *this=Result{};
        columns = std::move(previous);
        column_maps = std::move(maps);
        artifacts = kept_artifacts;
        counters = kept_counters;
        interval=next;origin=first;
    }
    void change_geometry()
    {
        const int epoch = interval;
        const int first = origin;
        const auto kept_artifacts = artifacts;
        const auto kept_counters = counters;
        auto previous = std::move(columns);
        auto history_h = std::move(previous_h);
        auto history_s = std::move(previous_s);
        VC storage;
        storage.swap(column_workspace);
        std::array<std::shared_ptr<const ZoneColumnMap>, 2> maps = std::move(column_maps);
        *this = Result{};
        column_maps = std::move(maps);
        artifacts = kept_artifacts;
        counters = kept_counters;
        storage.swap(column_workspace);
        columns = std::move(previous);
        previous_h = std::move(history_h);
        previous_s = std::move(history_s);
        interval = epoch;
        origin = first;
    }
    void start(int step, const zone_sampling::Policy& plan, bool same_geometry_next)
    {
        for (auto& slice : columns)
        {
            if (slice.step != step - 1) { slice = EndpointColumns{}; }
        }
        artifacts.reset_step();
        mode_ = plan.handoff;
        read_current_ = plan.read_current;
        phase_ = Phase::Trial;
        deferred = false;
        q = step;
        save_next = fast() && same_geometry_next;
        gv=trial=outside=obs=error=sparse_time=check_time=0;
        stamp[0]=now();
    }

    // The observer borrows the accepted banks (with h strictly holding H_eff)
    // through the last snapshot. Only the endpoint owner advances history.
    void mark_current_borrowed()
    {
        if (!pending_current() || artifacts.current_borrowed)
        {
            throw std::logic_error("Unexpected or duplicate accepted current borrow");
        }
        artifacts.current_borrowed = true;
    }

    void return_current(CurrentFrame& frame)
    {
        if (!pending_current()) { throw std::logic_error("Unexpected accepted current"); }
        if (fast() || !axes_set)
        {
            for (int i = 0; i < 3; ++i) { axes[i] = std::move(frame.banks[i + 2]); }
            axes_set = true;
        }
        if (fast() && (save_next || columns[0].step == q))
        {
            c = std::move(frame.coefficients);
            h = std::move(frame.banks[0]);
            s = std::move(frame.banks[1]);
        }
        artifacts.current_borrowed = false;
        artifacts.current_done = true;
        phase_ = Phase::Observed;
    }

    void commit(MPI_Comm comm)
    {
        const bool complete = accepted() && !pending_current() && !artifacts.current_borrowed
            && source && origin > 0 && q >= origin;
        check(complete, comm, "missed transfer");
        if (save_next)
        {
            left_c = std::move(c);
            left_h = std::move(h.values);
            left_s = std::move(s.values);
            saved = true;
            prev_step = q;
            prev_source = source;
        }
        else
        {
            if (columns[0].step == q)
            {
                columns[0].values = std::move(c);
                if (fast())
                {
                    previous_h = std::move(h);
                    previous_s = std::move(s);
                }
            }
            map.reset();
        }
        VC{}.swap(d);
        VC{}.swap(c);
        h = CurrentBank();
        s = CurrentBank();
        mode_ = zone_sampling::Handoff::Off;
        phase_ = Phase::Trial;
    }
    void mark(int n){stamp[n]=now();}
    double diff(int i,int j)const{return stamp[j]-stamp[i];}
    double energy(const CurrentBank& bank,MPI_Comm comm){
        check(same(dmap,bank.pairs)&&bank.values.size()==d.size()&&d.size()>0,comm,"endpoint graphs");
        double u=0.;
        for(std::size_t i=0;i<d.size();++i)u+=std::real(d[i]*bank.values[i]);
        Parallel_Reduce::reduce_comm_in_place(&u, 1, MPI_SUM, comm);
        if(!std::isfinite(u))throw std::runtime_error("nonfinite sparse energy");
        return u;
    }
    void finish(MPI_Comm comm)
    {
        const auto dmap_size = d.size();
        const bool forwarded = fast();
        commit(comm);
        report(forwarded, dmap_size);
    }
    void report(bool forwarded, std::size_t dmap_size) const
    {
        std::ostringstream row;
        row<<std::setprecision(16)<<"RT_ACCEPT q="<<q<<" fast="<<forwarded<<" source="<<source<<" b="<<bands<<" nr="<<dmap_size<<" current="<<read_current_
           <<" epoch="<<interval<<" first="<<origin<<" deferred="<<int(deferred)<<" step="<<diff(0,19)<<" prep="<<diff(0,1)<<" scf="<<gv<<" trial="<<trial
           <<" export="<<diff(3,4)<<" dmk="<<diff(4,5)<<" U="<<diff(5,6)<<" store="<<diff(6,7)
           <<" history="<<diff(7,8)<<" energy="<<diff(8,9)<<" rest="<<diff(9,10)
           <<" cleanup="<<diff(10,11)<<" post="<<diff(11,12)<<" output="<<diff(12,13)
           <<" finish="<<diff(13,19)<<" eval="<<new_energy<<" delta="<<error
           <<" compare="<<check_time<<" sparse="<<sparse_time<<" import="<<obs;
        std::cout<<row.str()<<std::endl;
    }
    void report_counters(int step) const
    {
        std::ostringstream row;
        row << "RT_ACCEPT_COUNTERS q=" << step
            << " psi_exports=" << counters.psi_exports
            << " dmk_owner=" << counters.dmk_owner
            << " dmk_fallback=" << counters.dmk_fallback
            << " dmk_deferred=" << counters.dmk_deferred
            << " dmk_discarded=" << counters.dmk_discarded
            << " wave_gather=" << counters.wave_gather
            << " bank_copies=" << counters.bank_copies
            << " pauli_calls=" << counters.pauli_calls
            << " pred_used=" << counters.pred_used
            << " berry_checks=" << counters.berry_checks;
        std::cout << row.str() << std::endl;
    }

  private:
    enum class Phase { Trial, Accepted, Observed };
    Phase phase_ = Phase::Trial;
    zone_sampling::Handoff mode_ = zone_sampling::Handoff::Off;
    bool read_current_ = false;
};
// Legacy operator callbacks have no solver argument. Bind only on the
// calling thread during the electronic step. The slot never owns data.
class OperatorScope
{
  public:
    explicit OperatorScope(Result& owner)
    {
        previous_ = slot();
        slot() = &owner;
    }
    ~OperatorScope() { slot() = previous_; }
    OperatorScope(const OperatorScope&) = delete;
    OperatorScope& operator=(const OperatorScope&) = delete;

    static spatial_probe::Dual* sample()
    {
        Result* owner = slot();
        return owner ? owner->sampling.get() : nullptr;
    }

    static Result* current()
    {
        Result* owner = slot();
        return owner && owner->fast() ? owner : nullptr;
    }

    static void record_pauli_call()
    {
        Result* owner = slot();
        if (owner) { ++owner->counters.pauli_calls; }
    }

  private:
    static Result*& slot()
    {
        static thread_local Result* owner = nullptr;
        return owner;
    }
    Result* previous_;
};
}
#endif
