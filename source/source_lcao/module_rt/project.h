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
    // d shell, four Pauli components. Bound each worker's temporary storage
    // independently of the number of AO pairs. Only a 5x5x4 sum per block
    // survives until the deterministic reduction.
    static constexpr int block_rows = 2048;
    Real t, partial;
    bool aligned_blocks = true;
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
            aligned_blocks = aligned_blocks && di == hi;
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
                    double* product=t.data()+std::size_t(25)*at;
                    for(int l=0;l<5;l++)for(int r2=0;r2<5;r2++)product[l*5+r2]+=left[l]*right[r2];
                    ++partners;
                }
            }
        });
        partial.resize(100 * ((slots.size() + block_rows - 1) / block_rows));
    }
    void project(const Dip& d, Real& occ)
    {
        const int n = static_cast<int>(slots.size());
        const int count = static_cast<int>(partial.size() / 100);
        const auto* base = d.get_wrapper();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(count > 1)
#endif
        for (int block = 0; block < count; ++block)
        {
            const int first = block * block_rows;
            const int length = std::min(int(block_rows), n - first);
            alignas(64) double density[4 * block_rows];
            for (int i = 0; i < length; ++i)
            {
                const auto& ix = slots[first + i];
                const double* r = base + ix.d;
                density[i] = r[0];
                density[i + length] = r[1];
                density[i + 2 * length] = r[ix.ld];
                density[i + 3 * length] = r[ix.ld + 1];
            }
            BlasConnector::gemm_cm('N', 'N', 25, 4, length, 1.0, t.data() + std::size_t(25) * first, 25,
                                   density, length, 0.0, partial.data() + 100 * block, 25);
        }
        std::fill(occ.begin(), occ.end(), 0.0);
        for (int block = 0; block < count; ++block)
        {
            for (int j = 0; j < 100; ++j) { occ[j] += partial[100 * block + j]; }
        }
        Parallel_Reduce::reduce_all(occ.data(),occ.size());
    }
    template<class R>
    void apply(hamilt::HContainer<R>& h, const std::vector<R>& pot) const
    {
        const int n = static_cast<int>(slots.size());
        if (n == 0) { return; }
        double v[200];
        for (int j = 0; j < 100; ++j)
        {
            v[j] = std::real(pot[j]);
            v[100 + j] = std::imag(pot[j]);
        }
        // form() merges every repeated spin pair by its density offset.
        // Matching H offsets thus give disjoint 2x2 output rectangles.
        R* base = h.get_wrapper();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(aligned_blocks && n > block_rows)
#endif
        for (int first = 0; first < n; first += block_rows)
        {
            const int length = std::min(int(block_rows), n - first);
            alignas(64) double work[8 * block_rows];
            BlasConnector::gemm_cm('T', 'N', length, 8, 25, 1.0, t.data() + std::size_t(25) * first, 25,
                                   v, 25, 0.0, work, length);
            for (int i = 0; i < length; ++i)
            {
                const auto& ix = slots[first + i];
                auto* r = base + ix.h;
                r[0] += val<R>(work[i], work[i + 4 * length]);
                r[1] += val<R>(work[i + length], work[i + 5 * length]);
                r[ix.lh] += val<R>(work[i + 2 * length], work[i + 6 * length]);
                r[ix.lh + 1] += val<R>(work[i + 3 * length], work[i + 7 * length]);
            }
        }
    }
};
struct Sites { std::map<int,Site> by_atom; };
inline Site& at(ac::Result& step, int center){
    auto& owner=step.project;
    if(!owner)owner=std::make_shared<Sites>();
    return owner->by_atom[center];
}
template<class R>void forward(ac::Result& step, const UnitCell& cell,Plus_U_Base& hub,int center,const AdjacentAtomInfo& near,
                 const Parallel_Orbitals& pv,const NlmTot& table,const Dip& d,hamilt::HContainer<R>& h,Real& occ){
    auto& a=at(step, center);double start=ac::now();
    if(!a.calls){a.form(cell,pv,near,center,table,d,h);a.setup=ac::now()-start;start=ac::now();}
    a.project(d,occ);
    a.elapsed+=ac::now()-start;
    if(step.compare_grid()){
        start=ac::now();
        Real reference(100);
        compute_occ_from_dmr(cell,hub,center,2,0,4,near,pv,table,d,reference);
        for(int i=0;i<100;++i)a.e_occ=ac::maximum(a.e_occ,std::abs(occ[i]-reference[i]));
        a.test+=ac::now()-start;
    }
    hub.occmat().set_flat(center,2,0,occ);
}
template<class R>void reverse(ac::Result& step, const UnitCell& cell,hamilt::HContainer<R>* h,const NlmTot& table,int center,
                             const AdjacentAtomInfo& near,const Parallel_Orbitals& pv,const std::vector<R>& pot){
    auto& a=at(step, center);
    const bool compare=step.compare_grid();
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
    if(step.accepted()){
        std::ostringstream r;
        r<<std::scientific<<std::setprecision(13)<<"RT_PROJECT q="<<step.q<<" site="<<center
         <<" calls="<<a.calls<<" terms="<<a.partners<<" rows="<<a.slots.size()<<" occ="<<a.e_occ<<" h="<<a.e_hr
         <<" setup_s="<<a.setup<<" run_s="<<a.elapsed<<" verify_s="<<a.test;
        std::cout<<r.str()<<std::endl;
    }
}

struct SpinorSite
{
    int width = 0;
    std::size_t density_nnr = 0;
    std::size_t hr_nnr = 0;
    const Complex* density_base = nullptr;
    const Complex* hr_base = nullptr;
    std::weak_ptr<const DFTU_LCAO::SpinorState> state_owner;
    bool valid = false;
    bool disjoint_h = true;
    std::vector<Slot> slots;
    Real t;
    Real partial;
    static constexpr int block_rows = 2048;

    bool matches(int w,
                 const std::shared_ptr<DFTU_LCAO::SpinorState>& owner,
                 const hamilt::HContainer<Complex>& d,
                 const hamilt::HContainer<Complex>& h) const
    {
        return valid && width == w && !state_owner.expired() && state_owner.lock().get() == owner.get()
            && density_base == d.get_wrapper() && hr_base == h.get_wrapper()
            && density_nnr == d.get_nnr() && hr_nnr == h.get_nnr();
    }

    bool try_form(const UnitCell& cell,
                  const Parallel_Orbitals& pv,
                  const AdjacentAtomInfo& near,
                  int center,
                  int w,
                  const NlmTot& table,
                  const std::shared_ptr<DFTU_LCAO::SpinorState>& owner,
                  const hamilt::HContainer<Complex>& d,
                  const hamilt::HContainer<Complex>& h)
    {
        valid = false;
        disjoint_h = true;
        slots.clear();
        t.clear();
        partial.clear();
        width = w;
        state_owner = owner;
        density_base = d.get_wrapper();
        hr_base = h.get_wrapper();
        density_nnr = d.get_nnr();
        hr_nnr = h.get_nnr();
        const std::size_t max_int = static_cast<std::size_t>(std::numeric_limits<int>::max());
        if (w <= 0 || !owner || density_nnr > max_int || hr_nnr > max_int
            || (density_nnr > 0 && !density_base) || (hr_nnr > 0 && !hr_base))
        {
            return false;
        }
        const int w2 = w * w;
        std::vector<int> lookup(density_nnr, -1);
        std::vector<unsigned char> seen_h(hr_nnr, 0);
        bool ok = true;
        for_adj_pair(cell, center, near, table, [&](int i, int j, const ModuleBase::Vector3<int>& r,
            const std::unordered_map<int, Real>& a, const std::unordered_map<int, Real>& b) {
            if (!ok)
            {
                return;
            }
            const auto* m = d.find_matrix(i, j, r[0], r[1], r[2]);
            const auto* z = h.find_matrix(i, j, r[0], r[1], r[2]);
            if (!m && !z)
            {
                return;
            }
            if (!m || !z)
            {
                ok = false;
                return;
            }
            const std::ptrdiff_t di_raw = m->get_pointer() - density_base;
            const std::ptrdiff_t hi_raw = z->get_pointer() - hr_base;
            const auto row = pv.get_indexes_row(i);
            const auto col = pv.get_indexes_col(j);
            const int n = static_cast<int>(row.size());
            const int k = static_cast<int>(col.size());
            if ((n % 2) != 0 || (k % 2) != 0 || di_raw < 0 || hi_raw < 0
                || static_cast<std::size_t>(di_raw) + static_cast<std::size_t>(n) * k > density_nnr
                || static_cast<std::size_t>(hi_raw) + static_cast<std::size_t>(n) * k > hr_nnr)
            {
                ok = false;
                return;
            }
            const int di = static_cast<int>(di_raw);
            const int hi = static_cast<int>(hi_raw);
            for (int x = 0; x < n && ok; x += 2)
            {
                if ((row[x] % 2) != 0 || row[x + 1] != row[x] + 1)
                {
                    ok = false;
                    return;
                }
                const auto it_left = a.find(row[x]);
                if (it_left == a.end() || static_cast<int>(it_left->second.size()) < w)
                {
                    ok = false;
                    return;
                }
                const auto& left = it_left->second;
                for (int y = 0; y < k; y += 2)
                {
                    if ((col[y] % 2) != 0 || col[y + 1] != col[y] + 1)
                    {
                        ok = false;
                        return;
                    }
                    const auto it_right = b.find(col[y]);
                    if (it_right == b.end() || static_cast<int>(it_right->second.size()) < w)
                    {
                        ok = false;
                        return;
                    }
                    const auto& right = it_right->second;
                    const int p = di + x * k + y;
                    const int q = hi + x * k + y;
                    int& at = lookup[p];
                    if (at < 0)
                    {
                        at = static_cast<int>(slots.size());
                        slots.push_back({p, q, k, k});
                        t.resize(static_cast<std::size_t>(w2) * slots.size(), 0.0);
                        if (seen_h[q])
                        {
                            disjoint_h = false;
                        }
                        else
                        {
                            seen_h[q] = 1;
                        }
                    }
                    else if (slots[at].h != q || slots[at].lh != k)
                    {
                        ok = false;
                        return;
                    }
                    double* product = t.data() + static_cast<std::size_t>(w2) * at;
                    for (int l = 0; l < w; ++l)
                    {
                        for (int r2 = 0; r2 < w; ++r2)
                        {
                            product[l * w + r2] += left[l] * right[r2];
                        }
                    }
                }
            }
        });
        if (!ok)
        {
            slots.clear();
            t.clear();
            return false;
        }
        const std::size_t blocks = (slots.size() + block_rows - 1) / block_rows;
        partial.resize(static_cast<std::size_t>(8 * w2) * blocks);
        valid = true;
        return true;
    }

    void project(const hamilt::HContainer<Complex>& d, std::vector<Complex>& occ)
    {
        const int w2 = width * width;
        const int n = static_cast<int>(slots.size());
        const int count = static_cast<int>(partial.size() / static_cast<std::size_t>(8 * w2));
        const Complex* base = d.get_wrapper();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(count > 1)
#endif
        for (int block = 0; block < count; ++block)
        {
            const int first = block * block_rows;
            const int length = std::min(int(block_rows), n - first);
            alignas(64) double density[8 * block_rows];
            for (int i = 0; i < length; ++i)
            {
                const auto& ix = slots[first + i];
                const Complex* r = base + ix.d;
                density[i] = std::real(r[0]);
                density[i + length] = std::real(r[1]);
                density[i + 2 * length] = std::real(r[ix.ld]);
                density[i + 3 * length] = std::real(r[ix.ld + 1]);
                density[i + 4 * length] = -std::imag(r[0]);
                density[i + 5 * length] = -std::imag(r[1]);
                density[i + 6 * length] = -std::imag(r[ix.ld]);
                density[i + 7 * length] = -std::imag(r[ix.ld + 1]);
            }
            BlasConnector::gemm_cm('N', 'N', w2, 8, length, 1.0, t.data() + static_cast<std::size_t>(w2) * first, w2,
                                   density, length, 0.0, partial.data() + static_cast<std::size_t>(8 * w2) * block, w2);
        }
        std::fill(occ.begin(), occ.end(), Complex(0.0, 0.0));
        for (int block = 0; block < count; ++block)
        {
            const double* p = partial.data() + static_cast<std::size_t>(8 * w2) * block;
            for (int is = 0; is < 4; ++is)
            {
                for (int mn = 0; mn < w2; ++mn)
                {
                    occ[is * w2 + mn] += Complex(p[is * w2 + mn], p[(4 + is) * w2 + mn]);
                }
            }
        }
        Parallel_Reduce::reduce_all(occ.data(), static_cast<int>(occ.size()));
    }

    void apply(hamilt::HContainer<Complex>& h, const std::vector<Complex>& pot) const
    {
        const int n = static_cast<int>(slots.size());
        if (n == 0)
        {
            return;
        }
        const int w2 = width * width;
        std::vector<double> v(static_cast<std::size_t>(8 * w2));
        for (int is = 0; is < 4; ++is)
        {
            for (int mn = 0; mn < w2; ++mn)
            {
                const Complex val_ij = pot[is * w2 + mn];
                v[is * w2 + mn] = std::real(val_ij);
                v[(4 + is) * w2 + mn] = std::imag(val_ij);
            }
        }
        Complex* base = h.get_wrapper();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(disjoint_h && n > block_rows)
#endif
        for (int first = 0; first < n; first += block_rows)
        {
            const int length = std::min(int(block_rows), n - first);
            alignas(64) double work[8 * block_rows];
            BlasConnector::gemm_cm('T', 'N', length, 8, w2, 1.0, t.data() + static_cast<std::size_t>(w2) * first, w2,
                                   v.data(), w2, 0.0, work, length);
            for (int i = 0; i < length; ++i)
            {
                const auto& ix = slots[first + i];
                Complex* r = base + ix.h;
                r[0] += Complex(work[i], work[i + 4 * length]);
                r[1] += Complex(work[i + length], work[i + 5 * length]);
                r[ix.lh] += Complex(work[i + 2 * length], work[i + 6 * length]);
                r[ix.lh + 1] += Complex(work[i + 3 * length], work[i + 7 * length]);
            }
        }
    }
};

struct SpinorSites { std::map<int, SpinorSite> by_atom; };
}
#endif
