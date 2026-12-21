#ifndef MODULE_RT_ACCEPTED_H
#define MODULE_RT_ACCEPTED_H
#include "source_base/parallel_reduce.h"
#include "zone_current.h"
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

// A process owns a single solver. A geometry interval owns its trial buffers.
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
    bool fast=false,active=false,accepted=false,consumed=false;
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
    std::unique_ptr<ZoneLayout<C>> sm;
    std::unique_ptr<ZoneLayout<double>> dm;
    Pairs dmap;
    VC d,c;
    CurrentBank h,s;
    std::array<CurrentBank,3> axes;
    bool axes_set=false,deferred=false;
    // Owned by the ionic interval. Raw addresses and orbital products
    // must not survive a move, even when all dimensions remain identical.
    std::shared_ptr<grid_transfer::Cache> transfer;
    std::shared_ptr<project_u::Sites> project;
    int interval=0,origin=0;
    // A diagnostic grid projection compares independent constructions.
    // Its cost must not recur on every ordinary ionic interval.
    bool compare_grid() const { return verify_grid_ && fast; }
    // H and S are replicated. Only C is sliced over k owners, so a valid
    // endpoint can have no local columns while still owning BLACS rows.
    bool current_ready(unsigned long long version, int step, int nk, int orbitals) const
    {
        if (!active || !fast || !accepted || consumed || !source || version != source || q != step
            || h.values.empty() || s.values.empty() || nk <= 0 || first < 0 || count < 0 || first > nk - count
            || bands <= 0 || bands > orbitals || nk > std::numeric_limits<int>::max() / orbitals / bands)
        {
            return false;
        }
        return c.size() == std::size_t(count) * orbitals * bands;
    }
    void begin(int first){
        const int next=interval+1;
        *this=Result{};
        interval=next;origin=first;
    }
    void change_geometry()
    {
        const int epoch = interval;
        const int first = origin;
        VC storage;
        storage.swap(column_workspace);
        *this = Result{};
        storage.swap(column_workspace);
        interval = epoch;
        origin = first;
    }
    void start(int step, bool use, bool forward, bool verify_grid){
        verify_grid_ = verify_grid;
        deferred=false;active=use;q=step;accepted=consumed=false;
        fast = active && forward;
        gv=trial=outside=obs=error=sparse_time=check_time=0;

        stamp[0]=now();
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
    void report(MPI_Comm comm){
        check(accepted&&consumed&&source&&origin>0&&q>=origin,comm,"missed transfer");
        std::ostringstream row;
        row<<std::setprecision(16)<<"RT_ACCEPT q="<<q<<" fast="<<fast<<" source="<<source<<" b="<<bands<<" nr="<<d.size()
           <<" epoch="<<interval<<" first="<<origin<<" deferred="<<int(deferred)<<" step="<<diff(0,19)<<" prep="<<diff(0,1)<<" scf="<<gv<<" trial="<<trial
           <<" export="<<diff(3,4)<<" dmk="<<diff(4,5)<<" U="<<diff(5,6)<<" store="<<diff(6,7)
           <<" history="<<diff(7,8)<<" energy="<<diff(8,9)<<" rest="<<diff(9,10)
           <<" cleanup="<<diff(10,11)<<" post="<<diff(11,12)<<" output="<<diff(12,13)
           <<" finish="<<diff(13,19)<<" eval="<<new_energy<<" delta="<<error
           <<" compare="<<check_time<<" sparse="<<sparse_time<<" import="<<obs;
        std::cout<<row.str()<<std::endl;
        if(!save_next)map.reset();VC{}.swap(d);VC{}.swap(c);h=CurrentBank();s=CurrentBank();active=false;fast=false;
    }

  private:
    bool verify_grid_ = false;
};
inline Result& shared(){static Result a;return a;}
}
#endif
