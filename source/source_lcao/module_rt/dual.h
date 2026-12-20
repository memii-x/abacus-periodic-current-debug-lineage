#ifndef MODULE_RT_DUAL_H
#define MODULE_RT_DUAL_H
#include "zone_sampling.h"
#include "source_base/parallel_reduce.h"
#include "source_hamilt/module_gint/pauli_panel.h"
#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
#include <memory>
#include <utility>
namespace spatial_probe {
using ModuleGint::PanelTile;
using V=std::vector<double>;
static void demand(bool ok){if(!ok)throw std::runtime_error("diagnostic paired interpolation setup");}
struct Dual {
    int n = 0;
    int tiles = 0;
    int kept = 0;
    int global_tiles = 0;
    int layers = 0;
    std::vector<int> global;
    bool compatible = false;
    int idx[27]={};
    double w[125][27]={};
    bool capture=false,active=false;
    int d=0,v=0,cd=0,cv=0;
    const PanelTile* current=nullptr;
    const PanelTile* geometry=nullptr;
    V trial,residual,dm,rho,h,pot;
    V work{0.};
    std::vector<PanelTile> small;
    std::vector<int> exact;
    Dual(){
        const double q[5][3]={{1,0,0},{.375,.75,-.125},{0,1,0},{-.125,.75,.375},{0,0,1}};
        for(int j=0;j<27;j++){
            idx[j]=50*(j/9)+10*((j/3)%3)+2*(j%3);
            for(int i=0;i<125;i++) w[i][j]=q[i/25][j/9]*q[(i/5)%5][(j/3)%3]*q[i%5][j%3];
        }

    }
    void start(double** x,int size){
        demand(!active && !capture);
        n = size;
        work.resize(4 * n);
        pot.resize(4 * n);
        rho.resize(4 * n);
        trial.resize(4 * n);
        residual.resize(4 * n);
        compatible = true;
        capture=true;d=v=cd=cv=0;current=nullptr;
        for(int s=0;s<4;s++)std::copy_n(x[s],n,trial.data()+s*n);
    }
    bool complete(double** y)
    {
        capture = false;
        if (!compatible || d != 1 || v != 1 || !current)
        {
            return false;
        }
        for(int s=0;s<4;s++)for(int j=0;j<n;j++)residual[s*n+j]=y[s][j]-trial[s*n+j];
        return true;
    }

    void remember(const std::vector<PanelTile>& local)
    {
        if (active || current)
        {
            demand(current == local.data());
            return;
        }
        tiles = static_cast<int>(local.size());
        current = local.data();
        compatible = tiles > 0 && n == 125LL * tiles && global.size() == local.size()
            && global_tiles > 0 && layers > 0;
    }
    bool enable(MPI_Comm comm)
    {
        namespace sampling = module_rt::zone_sampling;
        demand(!active && !capture && current);
        // A rebuilt local panel may have a new address on only one rank.
        int limits[] = {global_tiles, -global_tiles, layers, -layers};
        Parallel_Reduce::reduce_comm_in_place(limits, 4, MPI_MAX, comm);
        if (limits[0] != -limits[1] || limits[2] != -limits[3]) { return false; }
        std::vector<int> coverage(global_tiles);
        for (const int id : global)
        {
            ++coverage[id];
        }
        Parallel_Reduce::reduce_comm_in_place(coverage.data(), global_tiles, MPI_SUM, comm);
        for (const int count : coverage)
        {
            if (count != 1) { return false; }
        }
        if (geometry != current)
        {
            geometry = current;
            small.clear();
            for (int i = 0; i < tiles; ++i)
            {
                small.push_back(compress(geometry[i]));
            }
        }
        std::vector<double> scores(global_tiles);
        for (int i = 0; i < tiles; ++i)
        {
            const auto& t=geometry[i];double total=0.;
            for(int s=0;s<4;s++){
                double x[27];
                for(int j=0;j<27;j++)x[j]=residual[s*n+t.index[idx[j]]];
                for(int k=0;k<125;k++){
                    double y=0;
                    for(int j=0;j<27;j++)y+=w[k][j]*x[j];
                    total+=std::abs(y-residual[s*n+t.index[k]]);
                }
            }
            scores[global[i]] = total;
        }
        Parallel_Reduce::reduce_comm_in_place(scores.data(), global_tiles, MPI_SUM, comm);
        const auto flags = sampling::exact_tiles(scores, layers);
        exact.resize(tiles);
        kept = 0;
        for (int i = 0; i < tiles; ++i)
        {
            exact[i] = flags[global[i]];
            kept += exact[i];
        }
        active=true;
        return true;
    }
    void disable(int count){
        demand(active && cd==count && cv==count);
        active=false;
    }
    PanelTile compress(const PanelTile& g)const{
        demand(g.rows==125);
        PanelTile t;
        t.rows=27;t.cols=g.cols;t.atoms=g.atoms;t.density=g.density;t.potential=g.potential;
        t.orbitals.resize(t.cols*27);
        for(int j=0;j<27;j++){
            t.index.push_back(g.index[idx[j]]);
            for(const auto& atom:g.atoms){
                std::copy_n(g.orbitals.data()+atom.start*125+idx[j]*atom.width,atom.width,
                    t.orbitals.data()+atom.start*27+j*atom.width);
            }
        }
        for(auto* list:{&t.density,&t.potential}){
            std::vector<ModuleGint::PanelPair> dst;
            for(auto p:*list){
                int l=std::lower_bound(idx,idx+27,p.first)-idx;
                int r=std::lower_bound(idx,idx+27,p.first+p.rows)-idx;
                if(r>l){p.first=l;p.rows=r-l;dst.push_back(p);}
            }
            list->swap(dst);
        }
        return t;
    }
    const PanelTile& select(const PanelTile& t,int i)const {
        return active && !exact[i]?small[i]:t;
    }
    void lift(const PanelTile& t,int i){
        if (exact[i]) return;
        for(int s=0;s<4;s++){
            double y[27];for(int j=0;j<27;j++) y[j]=work[s*n+t.index[idx[j]]];
            for(int k=0;k<125;k++) {
                double z=0;for(int j=0;j<27;j++)z+=w[k][j]*y[j];
                work[s*n+t.index[k]]=z;
            }
        }
    }
    void project(const PanelTile& t,int i){
        if (exact[i]) return;
        for(int s=0;s<4;s++){
            double y[27]={};
            for(int k=0;k<125;k++)for(int j=0;j<27;j++) y[j]+=w[k][j]*work[s*n+t.index[k]];
            for(int j=0;j<27;j++)work[s*n+t.index[idx[j]]]=y[j];
        }
    }
};
inline Dual& dual(){static Dual value;return value;}
}

#endif
