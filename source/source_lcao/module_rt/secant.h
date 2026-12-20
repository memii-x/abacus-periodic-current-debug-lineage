#ifndef MODULE_RT_SECANT_H
#define MODULE_RT_SECANT_H
#include "source_base/parallel_reduce.h"
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <algorithm>
#include <mpi.h>
namespace trial_mix {
using V=std::vector<double>;
struct Step {
    V y0,y1,y2,estimate,dm1,third;
    double rate=1.,alpha=0.;
    void save(V& a,double* const* p,int n){
        a.resize(4*n);
        for(int j=0;j<4;++j)std::copy_n(p[j],n,a.data()+j*n);
    }
    template<class View>void first(const View& state){
        save(y1,state.rho,state.points);
        dm1.assign(state.dmr,state.dmr+state.elements);
    }
    template<class View>void correct(int q,const View& state,MPI_Comm comm){
        save(y2,state.rho,state.points);
        double sums[5]={};
        for(std::size_t i=0;i<y0.size();i++){
            const double u=y1[i]-y0[i],v=y2[i]-y1[i];
            sums[0]+=u*u;sums[1]+=u*v;sums[2]+=v*v;
            sums[3]+=std::abs(u);sums[4]+=std::abs(v);
        }
        Parallel_Reduce::reduce_comm_in_place(sums, 5, MPI_SUM, comm);
        const double denom=sums[0]-2*sums[1]+sums[2];
        const double cosine=sums[0]*sums[2]>0?sums[1]/std::sqrt(sums[0]*sums[2]):0.;
        rate=sums[3]>0.?sums[4]/sums[3]:1.;
        if(denom>0. && sums[2]<sums[0]){
            const double factor=(sums[1]-sums[2])/denom;
            if(std::isfinite(factor)&&std::abs(factor)<=1.)alpha=factor;
        }
        for(std::size_t j=0;j<state.elements;++j)state.dmr[j]+=alpha*(state.dmr[j]-dm1[j]);
        for(int s=0;s<4;++s)for(int i=0;i<state.points;++i){
            int t=s*state.points+i;
            state.rho[s][i]+=alpha*(y2[t]-y1[t]);
        }
        std::ostringstream r;
        r<<std::scientific<<std::setprecision(13)<<"RT_SECANT q="<<q<<" alpha="<<alpha<<" rate="<<rate
         <<" cosine="<<cosine<<" u2="<<sums[0]<<" v2="<<sums[2]<<" uv="<<sums[1];
        std::cout<<r.str()<<std::endl;
    }
    // For the second candidate, extrapolate the two residuals with
    // the same coefficient as the input density and onsite matrix.
    double predicted_change(bool second, double scale, MPI_Comm comm) const
    {
        double norm = 0.0;
        for (std::size_t i = 0; i < y0.size(); ++i)
        {
            const double u = y1[i] - y0[i];
            const double v = second ? y2[i] - y1[i] : u;
            norm += std::abs(v + alpha * (v - u));
        }
        Parallel_Reduce::reduce_comm_in_place(&norm, 1, MPI_SUM, comm);
        return scale * norm;
    }
    void assess(int q,double* const* rho,int n,double scale,MPI_Comm comm){
        if(estimate.empty() || third.empty())return;
        double err[9]={};
        for(std::size_t i=0;i<estimate.size();i++){
            const double y=rho[i/n][i%n],d=y2[i]-y1[i];
            err[0]+=std::abs(y0[i]-y);err[1]+=std::abs(y1[i]-y);err[2]+=std::abs(y2[i]-y);
            err[3]+=std::abs(estimate[i]-y);err[4]+=d*(y-y2[i]);err[5]+=d*d;
            err[6]+=std::abs(d);
            err[7]+=std::abs(third[i]-y);err[8]+=std::abs(third[i]-estimate[i]);
        }
        Parallel_Reduce::reduce_comm_in_place(err, 9, MPI_SUM, comm);
        std::ostringstream r;
        r<<std::scientific<<std::setprecision(13)<<"RT_SCORE q="<<q<<" e0="<<scale*err[0]<<" e1="<<scale*err[1]
         <<" e2="<<scale*err[2]<<" aa="<<scale*err[3]<<" oracle_l2="<<(err[5]>0?err[4]/err[5]:0.)
         <<" third="<<scale*err[7]<<" corrective="<<scale*err[8]<<" last="<<scale*err[6];
        std::cout<<r.str()<<std::endl;
    }
};
}
#endif
