#ifndef MODULE_CHARGE_XC_GRID_SHARE_H
#define MODULE_CHARGE_XC_GRID_SHARE_H

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <vector>

class Charge;
class UnitCell;
namespace ModulePW { class PW_Basis; }

namespace module_charge
{
// A synchronous MD force evaluation owns all storage. A thread-local pointer
// connects its legacy virtual potential callbacks without changing their ABI.
// There is no history across force calls, including restart and geometry moves.
// The real and imaginary parts of a complex inverse transform may
// carry independent real fields only for inversion-closed Fourier support.
struct PairedFields
{
    using Complex = std::complex<double>;
    bool enabled = false;
    bool check = false;
    bool z_ready = false;
    int hartree = 0;
    int gradients = 0;
    int divergences = 0;
    int shared_z = 0;
    double errors[3] = {};
    std::vector<Complex> field;
    std::vector<Complex> spectrum;
    std::vector<double> z;

    // A full complex PW layout assigns each entire (x,y) stick to one
    // rank. Each record holds count, lowest z and highest z, in signed
    // coordinates. Count must cover the interval without a hole.
    static bool closed(int nx, int ny, int nz, const std::vector<int>& sticks)
    {
        if (nx <= 0 || ny <= 0 || nz <= 0 || sticks.size() != 3u * std::size_t(nx) * ny) { return false; }
        for (int x = 0; x < nx; ++x)
        {
            for (int y = 0; y < ny; ++y)
            {
                const auto* a = sticks.data() + 3 * (x * ny + y);
                if (!a[0]) { continue; }
                if (2*x == nx || 2*y == ny || 2*a[1] <= -nz || 2*a[2] >= nz
                    || a[2] - a[1] + 1 != a[0]) { return false; }
                const int mx = x ? nx - x : 0;
                const int my = y ? ny - y : 0;
                const auto* b = sticks.data() + 3 * (mx * ny + my);
                if (a[0] != b[0] || a[1] != -b[2] || a[2] != -b[1]) { return false; }
            }
        }
        return true;
    }

    void compare(int kind, double a, double b)
    {
        const double err = std::abs(a-b);
        errors[kind] = std::isfinite(err) ? std::max(errors[kind], err) : std::numeric_limits<double>::infinity();
    }
};

class XCGridScope
{
    using Complex = std::complex<double>;
    static XCGridScope*& slot()
    {
        static thread_local XCGridScope* owner = nullptr;
        return owner;
    }

  public:
    XCGridScope()
    {
        previous_ = slot();
        slot() = this;
    }
    XCGridScope(const XCGridScope&) = delete;
    XCGridScope& operator=(const XCGridScope&) = delete;
    ~XCGridScope()
    {
        slot() = previous_;
        if (paired_.enabled)
        {
            std::fprintf(stderr, "RT_FFT_PAIR check=%d vh=%d grad=%d shared_z=%d div=%d err_vh=%.9g err_grad=%.9g err_div=%.9g\n",
                         int(paired_.check), paired_.hartree, paired_.gradients, paired_.shared_z,
                         paired_.divergences, paired_.errors[0], paired_.errors[1], paired_.errors[2]);
        }
        const char* trace = std::getenv("ABACUS_RT_XC_TRACE");
        if (enabled() && trace && std::strcmp(trace, "1") == 0)
        {
            std::fprintf(stderr, "RT_XC_GRID init=%d valence=%d core=%d captured=%d cc=%d\n",
                         initializations_, valence_hits_, core_hits_, snapshots_, force_hits_);
        }
    }
    static XCGridScope* current() { return slot(); }
    bool enabled() const { return owner_ != nullptr; }

    // Called after set_rho_core, including every electronic substep that
    // rebuilds it. Its original G-space seed is NOT the round-tripped FFT.
    template <typename Density>
    void reset(const Density* chg, const UnitCell* cell, bool enable)
    {
        paired_.enabled = false;
        paired_.z_ready = false;
        owner_ = enable ? chg : nullptr;
        cell_ = cell;
        ready_ = false;
        core_valid_ = false;
        in_potential_ = false;
        final_ = false;
        if (!enable) { return; }
        ++initializations_;
        grid_ = chg->rhopw;
        rho_ = chg->rho[0];
        core_ = chg->rho_core;
        valence_g_ = chg->rhog[0];
        core_g_ = chg->rhog_core;
        nr_ = chg->nrxx;
        ng_ = chg->rhopw->npw;
    }

    void configure_pairs(int size, bool compare)
    {
        paired_.field.resize(size);
        paired_.spectrum.resize(ng_);
        paired_.z.resize(nr_);
        paired_.check = compare;
        paired_.enabled = true;
    }

    PairedFields* hartree_pair(const Complex* valence, const Complex*& core)
    {
        if (!in_potential_ || !paired_.enabled || !valence_valid_ || !core_valid_
            || valence != valence_g_) { return nullptr; }
        core = core_g_;
        return &paired_;
    }

    PairedFields* derivative_pair(const Charge* chg, const ModulePW::PW_Basis* grid, const UnitCell* cell)
    {
        return in_potential_ && prepared_ && paired_.enabled && chg == owner_ && grid == grid_ && cell == cell_
                   ? &paired_ : nullptr;
    }

    void next_is_converged(const Charge* chg)
    {
        final_ = enabled() && chg == owner_;
    }
    void begin(const Charge* chg, const UnitCell* cell)
    {
        paired_.z_ready = false;
        in_potential_ = enabled() && owner_ == chg && cell_ == cell;
        valence_valid_ = false;
        prepared_ = false;
        ready_ = false;
    }
    void end()
    {
        in_potential_ = false;
        final_ = false;
    }

    Complex* hartree_target(const ModulePW::PW_Basis* grid, const UnitCell* cell,
                            const double* rho, int nspin)
    {
        if (!in_potential_ || grid != grid_ || cell != cell_ || rho != rho_ || nspin != 1)
        {
            return nullptr;
        }
        valence_valid_ = true;
        return valence_g_;
    }

    // Both transforms must be consumed inside one calculation of V_eff.
    // Core remains valid until the next set_rho_core, valence is single use.
    bool prepare(const Charge* chg, const ModulePW::PW_Basis* grid, const UnitCell* cell,
                 bool& have_valence, bool& have_core)
    {
        if (!in_potential_ || chg != owner_ || grid != grid_ || cell != cell_) { return false; }
        have_valence = valence_valid_;
        have_core = core_valid_;
        valence_valid_ = false;
        core_valid_ = true;
        prepared_ = true;
        return true;
    }

    void count_hits(bool valence, bool core)
    {
        valence_hits_ += int(valence);
        core_hits_ += int(core);
    }

    // The NLCC force needs just Vxc of the accepted output. Check both
    // real fields AND the writes that a repeat v_xc would make to Charge.
    void capture(const Charge* chg, const UnitCell* cell, const double* vxc, int n,
                 double omega, double tpiba)
    {
        if (!in_potential_ || !final_ || !prepared_ || chg != owner_ || cell != cell_ || n != nr_) { return; }
        ready_ = false;
        try
        {
            rho_copy_.assign(rho_, rho_ + nr_);
            core_copy_.assign(core_, core_ + nr_);
            valence_g_copy_.assign(valence_g_, valence_g_ + ng_);
            core_g_copy_.assign(core_g_, core_g_ + ng_);
            vxc_.assign(vxc, vxc + nr_);
            omega_ = omega;
            tpiba_ = tpiba;
            ready_ = true;
            ++snapshots_;
        }
        catch (const std::bad_alloc&)
        {
            // All ranks will agree on using the original calculation.
        }
    }
    template <typename Density>
    bool matches(const Density* chg, const ModulePW::PW_Basis* grid, const UnitCell* cell,
                 double omega, double tpiba) const
    {
        return ready_ && !in_potential_ && owner_ == chg && grid_ == grid && cell_ == cell
               && chg->rhopw == grid && chg->nrxx == nr_ && chg->rhopw->npw == ng_
               && omega == omega_ && tpiba == tpiba_
               && same(rho_copy_, chg->rho[0]) && same(core_copy_, chg->rho_core)
               && same(valence_g_copy_, chg->rhog[0]) && same(core_g_copy_, chg->rhog_core);
    }
    void restore(double* vxc)
    {
        std::copy(vxc_.begin(), vxc_.end(), vxc);
        ++force_hits_;
        ready_ = false;
    }

  private:
    template <typename T>
    static bool same(const std::vector<T>& saved, const T* data)
    {
        return std::memcmp(saved.data(), data, saved.size() * sizeof(T)) == 0;
    }

    PairedFields paired_;
    XCGridScope* previous_ = nullptr;
    const Charge* owner_ = nullptr;
    const ModulePW::PW_Basis* grid_ = nullptr;
    const UnitCell* cell_ = nullptr;
    const double* rho_ = nullptr;
    const double* core_ = nullptr;
    Complex* valence_g_ = nullptr;
    const Complex* core_g_ = nullptr;
    int nr_ = 0;
    int ng_ = 0;
    bool in_potential_ = false;
    bool valence_valid_ = false;
    bool core_valid_ = false;
    bool prepared_ = false;
    bool final_ = false;
    bool ready_ = false;
    double omega_ = 0.0;
    double tpiba_ = 0.0;
    std::vector<double> rho_copy_;
    std::vector<double> core_copy_;
    std::vector<double> vxc_;
    std::vector<Complex> valence_g_copy_;
    std::vector<Complex> core_g_copy_;
    int initializations_ = 0;
    int valence_hits_ = 0;
    int core_hits_ = 0;
    int snapshots_ = 0;
    int force_hits_ = 0;
};
} // namespace module_charge

#endif
