#ifndef MODULE_RT_PROJECT_H
#define MODULE_RT_PROJECT_H
#include "source_base/parallel_reduce.h"
#include "source_base/module_external/blas_connector.h"
#include <map>
#include <type_traits>
namespace project_u {
using Real=std::vector<double>;
using Complex=std::complex<double>;
using namespace DFTU_LCAO;
using Dip=hamilt::HContainer<double>;
template<class T> T val(double x,double){return T(x);}
template<> inline Complex val<Complex>(double x,double y){return Complex(x,y);}

struct Slot {int d,h,ld,lh;};
struct Site {
    std::vector<Slot> slots;
    Real t,data,work;
    int calls=0,partners=0;
    double e_occ=0,e_hr=0,elapsed=0,test=0,setup=0;
    template<class R> void form(const UnitCell& cell,const Parallel_Orbitals& pv,const AdjacentAtomInfo& near,
                  int center,const NlmTot& table,const Dip& d,hamilt::HContainer<R>& h){
        std::vector<int> lookup(d.get_nnr(),-1);
        if(!h.get_wrapper()||!d.get_wrapper())throw std::logic_error("unpacked Hubbard matrix");
        for_adj_pair(cell,center,near,table,[&](int i,int j,const ModuleBase::Vector3<int>& r,
            const std::unordered_map<int,Real>& a,const std::unordered_map<int,Real>& b){
            const auto* m=d.find_matrix(i,j,r[0],r[1],r[2]);
            auto* z=h.find_matrix(i,j,r[0],r[1],r[2]);
            if(!m&&!z)return;
            if(!m||!z)throw std::logic_error("Hubbard operator graphs differ");
            const int di=m->get_pointer()-d.get_wrapper(),hi=z->get_pointer()-h.get_wrapper();
            const auto row=pv.get_indexes_row(i),col=pv.get_indexes_col(j);
            const int n=row.size(),k=col.size();
            if((n%2)||(k%2)||di<0||hi<0||std::size_t(di+n*k)>d.get_nnr()||std::size_t(hi+n*k)>h.get_nnr())throw std::logic_error("invalid local Hubbard rectangle");
            for(int x=0;x<n;x+=2){
                const auto& left=a.at(row[x]);
                for(int y=0;y<k;y+=2){
                    const auto& right=b.at(col[y]);
                    const int p=di+x*k+y;
                    int& at=lookup[p];
                    if(at<0){
                        at=slots.size();
                        slots.push_back({p,hi+x*k+y,k,k});
                        t.resize(25*slots.size());
                    }
                    if(slots[at].h!=hi+x*k+y || left.size()!=5 || right.size()!=5)throw std::logic_error("Hubbard map");
                    double* product=t.data()+25*at;
                    for(int l=0;l<5;l++)for(int r2=0;r2<5;r2++)product[l*5+r2]+=left[l]*right[r2];
                    ++partners;
                }
            }
        });
        work.resize(slots.size()*8);
    }
    void project(const Dip& d,Real& occ){
        int n=slots.size();
        const auto* base=d.get_wrapper();
        for(int i=0;i<n;i++){
            const auto& ix=slots[i];const double* r=base+ix.d;
            work[i]=r[0];work[i+n]=r[1];work[i+2*n]=r[ix.ld];work[i+3*n]=r[ix.ld+1];
        }
        if(n)BlasConnector::gemm_cm('N','N',25,4,n,1.,t.data(),25,work.data(),n,0.,occ.data(),25);
        Parallel_Reduce::reduce_all(occ.data(),occ.size());
    }
    template<class R> void apply(hamilt::HContainer<R>& h,const std::vector<R>& pot){
        int n=slots.size();if(!n)return;
        double v[200];
        for(int j=0;j<100;++j){v[j]=std::real(pot[j]);v[100+j]=std::imag(pot[j]);}
        BlasConnector::gemm_cm('T','N',n,8,25,1.,t.data(),25,v,25,0.,work.data(),n);
        R* base=h.get_wrapper();
        for(int i=0;i<n;i++){
            const auto& ix=slots[i];auto* r=base+ix.h;
            r[0]+=val<R>(work[i],work[i+4*n]);r[1]+=val<R>(work[i+n],work[i+5*n]);
            r[ix.lh]+=val<R>(work[i+2*n],work[i+6*n]);r[ix.lh+1]+=val<R>(work[i+3*n],work[i+7*n]);
        }
    }
};
struct Sites { std::map<int,Site> by_atom; };
inline Site& at(int center){
    auto& owner=ac::shared().project;
    if(!owner)owner=std::make_shared<Sites>();
    return owner->by_atom[center];
}
template<class R>void forward(const UnitCell& cell,Plus_U_Base& hub,int center,const AdjacentAtomInfo& near,
                 const Parallel_Orbitals& pv,const NlmTot& table,const Dip& d,hamilt::HContainer<R>& h,Real& occ){
    auto& a=at(center);double start=ac::now();
    if(!a.calls){a.form(cell,pv,near,center,table,d,h);a.setup=ac::now()-start;start=ac::now();}
    a.project(d,occ);
    a.elapsed+=ac::now()-start;
    if(ac::shared().compare_grid()){
        start=ac::now();
        Real reference(100);
        compute_occ_from_dmr(cell,hub,center,2,0,4,near,pv,table,d,reference);
        for(int i=0;i<100;++i)a.e_occ=ac::maximum(a.e_occ,std::abs(occ[i]-reference[i]));
        a.test+=ac::now()-start;
    }
    hub.occmat().set_flat(center,2,0,occ);
}
template<class R>void reverse(const UnitCell& cell,hamilt::HContainer<R>* h,const NlmTot& table,int center,
                             const AdjacentAtomInfo& near,const Parallel_Orbitals& pv,const std::vector<R>& pot){
    auto& a=at(center);
    const bool compare=ac::shared().compare_grid();
    std::vector<R> ref;
    if(compare){
        const auto start=ac::now();
        auto* base=h->get_wrapper();
        std::vector<R> x(base,base+h->get_nnr());
        accumulate_hr_for_iat0<R>(cell,h,table,center,near,pv,pot);
        ref.assign(base,base+h->get_nnr());
        std::copy(x.begin(),x.end(),base);
        a.test+=ac::now()-start;
    }
    const auto start=ac::now();
    a.apply(*h,pot);
    a.elapsed+=ac::now()-start;
    ++a.calls;
    if(compare){
        const auto begin=ac::now();
        for(std::size_t i=0;i<ref.size();++i)a.e_hr=ac::maximum(a.e_hr,std::abs(h->get_wrapper()[i]-ref[i]));
        Parallel_Reduce::reduce_comm_in_place(&a.e_hr, 1, MPI_MAX, pv.comm());
        a.test+=ac::now()-begin;
        if(a.e_hr>1.e-10||a.e_occ>1.e-10)throw std::logic_error("factored Hubbard discrepancy");
    }
    if(ac::shared().accepted){
        std::ostringstream r;
        r<<std::scientific<<std::setprecision(13)<<"RT_PROJECT q="<<ac::shared().q<<" site="<<center
         <<" calls="<<a.calls<<" terms="<<a.partners<<" rows="<<a.slots.size()<<" occ="<<a.e_occ<<" h="<<a.e_hr
         <<" setup_s="<<a.setup<<" run_s="<<a.elapsed<<" verify_s="<<a.test;
        std::cout<<r.str()<<std::endl;
    }
}
}
#endif
