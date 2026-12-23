#ifndef MODULE_RT_ROUTE_H
#define MODULE_RT_ROUTE_H
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include <map>
#include <array>
#include <vector>
#include <stdexcept>
#include <complex>
#include <algorithm>
namespace grid_transfer {
using K=std::array<int,5>;
using V=std::vector<double>;
using C=std::complex<double>;
using D=hamilt::HContainer<double>;
using H=hamilt::HContainer<C>;
struct Block {int n,m,base;};
struct Target {int p,r,offset,n;};
struct Cache {
    std::vector<Target> h;
    std::vector<int> take,send_from,place;
    V values,delta;
    const double* full=nullptr;
    const module_rt::ZoneMap* geometry=nullptr;
    bool density_ready = false;
    int rho_calls=0,h_calls=0,raw=0,checked=0;
    double eh=0.,ed=0.,th=0.,td=0.,control=0.,init=0.;
    void bind(const V& global,const module_rt::ZoneMap& layout,V&& change){
        if(full || int(global.size())!=layout.size() || (!change.empty()&&change.size()!=global.size()))throw std::logic_error("unexpected trial or density extent");
        full=global.data();geometry=&layout;
        delta=std::move(change);
    }
    void prepare_density(const D& grid,const Parallel_Orbitals& pv){
        // A vacuum slab can own FFT points but no orbital pairs.
        if (grid.get_nnr() == 0)
        {
            take.clear();
            return;
        }
        std::map<K,Block> blocks;
        for(const auto& pair:geometry->pairs()){
            int index=pair.offset;
            for(auto& r:pair.images){
                blocks[{pair.row,pair.col,r.x,r.y,r.z}]={pair.rows,pair.cols,index};
                index+=pair.rows*pair.cols;
            }
        }
        take.resize(grid.get_nnr(),-1);
        for(int p=0;p<grid.size_atom_pairs();p++){
            const auto& a=grid.get_atom_pair(p);
            const int u=pv.iat2iwt_[a.get_atom_i()],v=pv.iat2iwt_[a.get_atom_j()];
            for(int ir=0;ir<int(a.get_R_size());++ir){
                auto r=a.get_R_index(ir);
                const auto& b=blocks.at({u,v,r.x,r.y,r.z});
                if(b.n!=a.get_row_size()||b.m!=a.get_col_size())throw std::logic_error("density map size");
                auto start=a.get_pointer(ir)-grid.get_wrapper();
                for(int j=0;j<b.n*b.m;j++)take.at(start+j)=b.base+j;
            }
        }
        if (*std::min_element(take.begin(), take.end()) < 0) { throw std::logic_error("density map hole"); }
    }
    void read(const ac::Result& step, const D& source,D& grid){
        const auto& pv=*source.get_paraV();auto start=ac::now();
        if (!density_ready)
        {
            bool valid = true;
            try { prepare_density(grid, pv); }
            catch (const std::exception&) { valid = false; }
            // All grid owners must finish setup before a verification exchange.
            ac::check(valid, pv.comm(), "Invalid spinor grid density map");
            density_ready = true;
            init += ac::now() - start;
            start = ac::now();
        }
        double* buf=grid.get_wrapper();
        const std::size_t take_size = take.size();
        if(delta.empty()){
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for(std::size_t i=0;i<take_size;i++)buf[i]=full[take[i]];
        }else{
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for(std::size_t i=0;i<take_size;i++)buf[i]=full[take[i]]+delta[take[i]];
        }
        td+=ac::now()-start;rho_calls++;
        if(step.compare_grid()){
            start=ac::now();
            V probe;
            if (!take.empty()) { probe.assign(buf, buf + take.size()); }
            grid.set_zero();
            hamilt::transferParallels2Serials(source,&grid);
            for(std::size_t i=0;i<take.size();i++)ed=ac::maximum(ed,std::abs(buf[i]-probe[i]));
            if (!take.empty()) { std::copy(probe.begin(), probe.end(), buf); }
            Parallel_Reduce::reduce_comm_in_place(&ed, 1, MPI_MAX, pv.comm());
            control+=ac::now()-start;
            if(ed>1.e-12)throw std::logic_error("bad grid density");
        }
        full=nullptr;geometry=nullptr;V{}.swap(delta);
    }
    // The grid owners can have distinct orders and even distinct sets of atom images.
    void prepare_h(const D& grid,const H& dst){
        const auto& pv=*dst.get_paraV();
        const auto comm=pv.comm();
        std::vector<int> mine;
        for(int p=0;p<grid.size_atom_pairs();p++){
            const auto& a=grid.get_atom_pair(p);
            const int i=a.get_atom_i(),j=a.get_atom_j();
            if(i>j)continue;
            for(int ir=0;ir<int(a.get_R_size());ir++){
                const auto& r=a.get_R_index(ir);
                mine.insert(mine.end(),{i,j,r.x,r.y,r.z,a.get_row_size(),a.get_col_size()});
            }
        }
        const auto keys = Parallel_Reduce::allgather_comm(mine, comm);
        const int all = static_cast<int>(keys.size());
        std::map<K,Block> upper;
        for(int j=0;j<all;j+=7){
            const auto* y=keys.data()+j;
            auto& b=upper[{y[0],y[1],y[2],y[3],y[4]}];
            if(b.n && (b.n!=y[5]||b.m!=y[6]))throw std::logic_error("inconsistent shape");
            b={y[5],y[6],0};
        }
        for(auto& z:upper){
            auto& b=z.second;b.base=raw;raw+=b.n*b.m;
        }
        values.resize(4*raw);
        send_from.resize(raw,-1);
        for(int p=0;p<grid.size_atom_pairs();p++){
            const auto& a=grid.get_atom_pair(p);
            const int i=a.get_atom_i(),j=a.get_atom_j();
            if(i>j)continue;
            for(int ir=0;ir<int(a.get_R_size());ir++){
                auto r=a.get_R_index(ir);
                const auto& z=upper.at({i,j,r.x,r.y,r.z});
                const int src=a.get_pointer(ir)-grid.get_wrapper();
                for(int k=0;k<z.n*z.m;k++)send_from[z.base+k]=src+k;
            }
        }
        for(int p=0;p<dst.size_atom_pairs();++p){
            const auto& a=dst.get_atom_pair(p);
            int i=a.get_atom_i(),j=a.get_atom_j();
            auto row=pv.get_indexes_row(i);auto col=pv.get_indexes_col(j);
            const int nr=row.size(),nc=col.size();
            if(!nr||!nc)continue;
            if((nr|nc)%2||nr!=a.get_row_size()||nc!=a.get_col_size())throw std::logic_error("unpaired spin");
            for(int ir=0;ir<int(a.get_R_size());ir++){
                auto r=a.get_R_index(ir);
                K k=i<=j?K{i,j,r.x,r.y,r.z}:K{j,i,-r.x,-r.y,-r.z};
                auto it=upper.find(k);if(it==upper.end())continue;
                const auto& z=it->second;
                h.push_back({p,ir,int(place.size()),nc});
                for(int x=0;x<nr;x+=2)for(int y=0;y<nc;y+=2){
                    if((row[x]|col[y])%2||row[x+1]!=row[x]+1||col[y+1]!=col[y]+1)throw std::logic_error("spin pair split");
                    int l=row[x]/2,m=col[y]/2;
                    if(i>j)std::swap(l,m);
                    if(l<0||l>=z.n||m<0||m>=z.m)throw std::logic_error("local Pauli index");
                    place.push_back(z.base+l*z.m+m);
                }
            }
        }
    }
    void write(const ac::Result& step, const std::vector<D>& parts,H& dst,bool check){
        const auto comm=dst.get_paraV()->comm();
        auto start=ac::now();
        if(values.empty()){prepare_h(parts[0],dst);init+=ac::now()-start;start=ac::now();}
        for(int spin=0;spin<4;++spin){
            const double* src=parts[spin].get_wrapper();
            double* dst_spin = values.data() + static_cast<std::size_t>(spin) * raw;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for(int j=0;j<raw;++j)dst_spin[j]=send_from[j]<0?0.:src[send_from[j]];
        }
        Parallel_Reduce::reduce_comm_in_place(values.data(), 4*raw, MPI_SUM, comm);
        std::vector<C> ref;
        if(check)ref.assign(dst.get_wrapper(),dst.get_wrapper()+dst.get_nnr());
        dst.set_zero();
        const std::size_t block_count = h.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for(std::size_t idx=0;idx<block_count;++idx){
            const Target& b = h[idx];
            auto& a=dst.get_atom_pair(b.p);
            auto* y=a.get_pointer(b.r);
            int p=b.offset;
            const int row_size = a.get_row_size();
            for(int x=0;x<row_size;x+=2)for(int j=0;j<b.n;j+=2){
                int l=place[p++];
                auto* z=y+x*b.n+j;
                z[0]=C(values[l]+values[3*raw+l]);
                z[b.n+1]=C(values[l]-values[3*raw+l]);
                z[1]=C(values[l+raw],-values[l+2*raw]);
                z[b.n]=std::conj(z[1]);
            }
        }
        th+=ac::now()-start;++h_calls;
        if(check){
            start=ac::now();
            for(std::size_t k=0;k<ref.size();k++)eh=ac::maximum(eh,std::abs(ref[k]-dst.get_wrapper()[k]));
            Parallel_Reduce::reduce_comm_in_place(&eh, 1, MPI_MAX, comm);
            control+=ac::now()-start;++checked;
            if(eh>1.e-10)throw std::logic_error("grid potential mismatch");
        }
        if(step.accepted()){
            std::ostringstream r;r<<std::scientific<<std::setprecision(13)<<"RT_ROUTE q="<<step.q<<" nH="<<h_calls
               <<" nD="<<rho_calls<<" grid="<<raw<<" ncheck="<<checked<<" H="<<eh<<" D="<<ed<<" setup_s="<<init
               <<" potential_s="<<th<<" density_s="<<td<<" verify_s="<<control;
            std::cout<<r.str()<<std::endl;
        }
    }
};
inline Cache& cache(ac::Result& step){
    auto& owner=step.transfer;
    if(!owner)owner=std::make_shared<Cache>();
    return *owner;
}
}
#endif
