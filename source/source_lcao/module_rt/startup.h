#ifndef MODULE_RT_STARTUP_H
#define MODULE_RT_STARTUP_H
#include "zone_current.h"
#include "source_base/module_external/blas_connector.h"
#include <chrono>
#include <cmath>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <algorithm>
namespace startup {
using namespace module_rt;
using C=ZoneScalar;
using V=std::vector<C>;
using T=std::vector<V>;
using Time=std::chrono::steady_clock;
inline double seconds(Time::time_point t){return std::chrono::duration<double>(Time::now()-t).count();}
inline bool& enable() {static bool on=true;return on;}
inline bool spin(const ZoneMap& graph, const V& in,V& out){
    if(in.size()!=std::size_t(graph.size())||in.size()%4)return false;
    out.resize(in.size()/4);
    for(const auto& p:graph.pairs()){
        if((p.row|p.col|p.rows|p.cols)%2 || p.offset%4)return false;
        auto* dst=out.data()+p.offset/4;
        const auto* src=in.data()+p.offset;
        for(int i=0;i<p.rows*int(p.images.size());i+=2){
            const auto* row=src+i*p.cols;
            for(int j=0;j<p.cols;j+=2){
                if(row[j]!=row[p.cols+j+1] || row[j+1]!=C{} || row[p.cols+j]!=C{})return false;
                *dst++=row[j];
            }
        }
    }
    return true;
}
inline bool same(const ZoneMap& f,const ZoneMap& g){
    if(f.size()!=g.size()||f.pairs().size()!=g.pairs().size())return false;
    for(std::size_t j=0;j<f.pairs().size();++j){
        const auto& x=f.pairs()[j];const auto& y=g.pairs()[j];
        if(x.row!=y.row||x.col!=y.col||x.rows!=y.rows||x.cols!=y.cols||x.offset!=y.offset||x.images.size()!=y.images.size())return false;
        for(std::size_t t=0;t<x.images.size();++t){
            const auto& a=x.images[t];const auto& b=y.images[t];
            if(a.x!=b.x||a.y!=b.y||a.z!=b.z)return false;
        }
    }
    return true;
}
// mode 0: current S into midpoint (half weight) and arrival. mode 1: add previous S to midpoint only.
inline void metrics(const ZoneMap& g,const V& s,const T& stage,const T* end,int dim,int threads,std::vector<DenseInterval>& data){
    const int nk=data.size();
    const int count=g.pairs().size();
#pragma omp parallel num_threads(threads)
    {
        V tmp;
#pragma omp for schedule(dynamic,1)
        for(int t=0;t<count;t++){
            const auto& p=g.pairs()[t];
            const int m=p.rows/2,n=p.cols/2,area=m*n,nr=p.images.size();
            const int tile=std::min(nk,32);
            tmp.resize(std::size_t(area)*tile);
            for(int base=0;base<nk;base+=tile)for(int field=0;field<(end?2:1);field++){
                const int total=std::min(tile,nk-base);
                const auto& phi=field==0?stage[t]:(*end)[t];
                BlasConnector::gemm_cm('N','N',area,total,nr,C(1),s.data()+p.offset/4,area,phi.data()+base*nr,nr,C(0),tmp.data(),area);
                for(int k=0;k<total;k++){
                    auto& op=data[base+k];
                    auto* v=(field==0?op.midpoint:op.arrival).data()+p.col/2*dim+p.row/2;
                    const auto* y=tmp.data()+area*k;
                    for(int j=0;j<n;j++)for(int i=0;i<m;i++){
                        if(field==1)v[j*dim+i]=y[i*n+j];
                        else v[j*dim+i]+=0.5*y[i*n+j];
                    }
                }
            }
        }
    }
}
inline bool bind(const ZoneDimensions& shape,const ZoneGeometry& graph,const V& s,const V& oldS,const V& oldH,
                 const T& stage,const T& arrival,const T& priorS,const T& priorH,ZonePlane* plane,int threads,std::vector<DenseInterval>& out){
    if(!enable() || !plane || shape.n%2 || !same(graph.old_h,graph.h))return false;
    auto t0=Time::now();
    V a,b;
    if(!spin(graph.s,s,a)||!spin(graph.old_s,oldS,b))return false;
    const int m=shape.n/2,sq=shape.n*shape.n;
    const int nk=shape.points.size();
#pragma omp parallel for schedule(static) num_threads(threads)
    for(int i=0;i<nk;i++){
        out[i].midpoint.resize(m*m);
        out[i].arrival.resize(m*m);
        out[i].h_left.resize(sq);
    }
    const auto t1=Time::now();
    metrics(graph.s,a,stage,&arrival,m,threads,out);
    metrics(graph.old_s,b,priorS,nullptr,m,threads,out);
    const auto t2=Time::now();
    const int width=plane->size();
    for(int left=0;left<nk;left+=width){
        plane->fold(left,oldH,priorH,priorH);
#pragma omp parallel for schedule(static) num_threads(threads)
        for(int k=left;k<left+width;k++)std::copy_n(plane->stage(k),sq,out[k].h_left.data());
    }
    const auto t3=Time::now();
    std::ostringstream log;
    log<<std::scientific<<std::setprecision(12)<<"RT_START first="<<shape.first_k<<" nk="<<nk<<" m="<<m
       <<" old="<<b.size()<<" new="<<a.size()<<" plane="<<width<<" init="<<std::chrono::duration<double>(t1-t0).count()
       <<" S="<<std::chrono::duration<double>(t2-t1).count()<<" H="<<std::chrono::duration<double>(t3-t2).count()
       <<" total="<<std::chrono::duration<double>(t3-t0).count();
    std::cout<<log.str()<<std::endl;
    return true;
}
} // namespace startup
#endif
