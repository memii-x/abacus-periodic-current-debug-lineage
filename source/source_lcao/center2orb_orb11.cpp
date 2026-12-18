//=========================================================
// AUTHOR : Peize Lin
// DATE : 2016-01-24
//=========================================================

#include "center2orb_orb11.h"
#include "source_lcao/module_rt/zone_policy.h"

#include "center2orb.h"
#include "source_base/constants.h"
#include "source_base/math_polyint.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_base/ylm.h"

#include <cmath>
#include <cstdlib>
#include <cstring>

namespace
{
// Calls for the same orbital pair sweep over angular components, often
// alternating the ordered pair and its reverse. The radial tables can
// change independently and are never retained here.
struct AngularValues
{
    bool ready = false;
    double displacement[3] = {};
    std::vector<double> y;
    std::vector<double> dy;
    std::vector<double> powers;

    double power(double distance, int order) const
    {
        return powers.empty() ? std::pow(distance, order) : powers[order];
    }

    bool matches(const double* xyz) const
    {
        return ready && std::memcmp(displacement, xyz, sizeof(displacement)) == 0;
    }

    void compute(int degree, const double* xyz, bool derivatives)
    {
        ready = false;
        if (derivatives)
        {
            const auto n = static_cast<std::size_t>(degree + 1) * (degree + 1);
            y.assign(n, 0.0);
            dy.assign(3 * n, 0.0);
            ModuleBase::Ylm::grad_rl_sph_harm(degree, xyz[0], xyz[1], xyz[2], y.data(), dy.data());
        }
        else
        {
            y.clear();
            ModuleBase::Ylm::rl_sph_harm(degree, xyz[0], xyz[1], xyz[2], y);
        }
        // The normalized solid harmonic depends on the same displacement.
        // Do not carry radial interpolants or table identities between calls.
        static const char* const pairs = std::getenv("ABACUS_RT_DIPOLE_PAIRS");
        static const bool cache_powers = module_rt::zone_policy::selected(pairs, "1", module_rt::zone_policy::automatic());
        if (cache_powers)
        {
            const double r = ModuleBase::Vector3<double>(xyz[0], xyz[1], xyz[2]).norm();
            powers.resize(degree + 1);
            for (int k = 0; k <= degree; ++k) { powers[k] = std::pow(r, k); }
        }
        std::memcpy(displacement, xyz, sizeof(displacement));
        ready = true;
    }
};

struct AngularPair
{
    AngularValues entries[2];
    int next = 0;
};

const AngularValues& angular_values(int degree, const ModuleBase::Vector3<double>& displacement,
                                    bool derivatives, AngularValues& temporary)
{
    const double xyz[] = {displacement.x, displacement.y, displacement.z};
    static const char* const option = std::getenv("ABACUS_RT_DIPOLE");
    static const bool enabled = module_rt::zone_policy::selected(option, "angular", module_rt::zone_policy::automatic());
    if (!enabled)
    {
        temporary.compute(degree, xyz, derivatives);
        return temporary;
    }
    static thread_local std::vector<AngularPair> cache[2];
    auto& levels = cache[derivatives ? 1 : 0];
    if (levels.size() <= static_cast<std::size_t>(degree)) { levels.resize(degree + 1); }
    auto& pair = levels[degree];
    for (const auto& entry : pair.entries)
    {
        if (entry.matches(xyz)) { return entry; }
    }
    AngularValues& fresh = pair.entries[pair.next];
    fresh.compute(degree, xyz, derivatives);
    pair.next ^= 1;
    return fresh;
}

double radial_interpolant_gradient(const std::vector<double>& table, const int size,
                                   const double interval, const double radius)
{
    const double position = radius / interval;
    const int index = static_cast<int>(position);
    if (index > size - 4)
    {
        return 0.0;
    }
    const double x = position - index;
    const double first = table[index + 1] - table[index];
    const double next = table[index + 2] - table[index + 1];
    const double last = table[index + 3] - table[index + 2];
    const double second = next - first;
    const double third = last - next - second;
    // Derivative of the same forward four-point cubic as PolyInt.
    return (first + (x - 0.5) * second + (0.5 * x * x - x + 1.0 / 3.0) * third) / interval;
}
} // namespace

Center2_Orb::Orb11::Orb11(const Numerical_Orbital_Lm& nA_in,
                          const Numerical_Orbital_Lm& nB_in,
                          const ModuleBase::Sph_Bessel_Recursive::D2* psb,
                          const ORB_gaunt_table& MGT_in)
    : nA(nA_in), nB(nB_in), psb_(psb), MGT(MGT_in)
{
}

void Center2_Orb::Orb11::init_radial_table()
{
    const int rmesh = Center2_Orb::get_rmesh(this->nA.getRcut(), this->nB.getRcut(), dr_);

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    for (int LAB = std::abs(LA - LB); LAB <= LA + LB; ++LAB)
    {
        if ((LAB - std::abs(LA - LB)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        {
            continue;
        }

        this->Table_r[LAB].resize(rmesh, 0);
        this->Table_dr[LAB].resize(rmesh, 0);

        Center2_Orb::cal_ST_Phi12_R(1,
                                    LAB,
                                    this->nA,
                                    this->nB,
                                    rmesh,
                                    this->Table_r[LAB],
                                    this->Table_dr[LAB],
                                    psb_);
    }
    return;
}

void Center2_Orb::Orb11::prepare_radial_table_tasks(std::vector<Center2_Orb::RadialTableTask>& tasks)
{
    const int rmesh = Center2_Orb::get_rmesh(this->nA.getRcut(), this->nB.getRcut(), dr_);

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    for (int LAB = std::abs(LA - LB); LAB <= LA + LB; ++LAB)
    {
        if ((LAB - std::abs(LA - LB)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        {
            continue;
        }

        std::vector<double>& table_r = this->Table_r[LAB];
        std::vector<double>& table_dr = this->Table_dr[LAB];
        table_r.resize(rmesh, 0.0);
        table_dr.resize(rmesh, 0.0);

        Center2_Orb::RadialTableTask task;
        task.job = 1;
        task.l = LAB;
        task.n1 = &(this->nA);
        task.n2 = &(this->nB);
        task.rmesh = rmesh;
        task.rs = &table_r;
        task.drs = &table_dr;
        tasks.push_back(task);
    }
}

void Center2_Orb::Orb11::init_radial_table(const std::set<size_t>& radials)
{
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();

    const size_t rmesh = Center2_Orb::get_rmesh(this->nA.getRcut(), this->nB.getRcut(), dr_);

    std::set<size_t> radials_used;
    for (const size_t& ir: radials)
    {
        if (ir < rmesh)
        {
            radials_used.insert(ir);
        }
    }

    for (int LAB = std::abs(LA - LB); LAB <= LA + LB; ++LAB)
    {
        if ((LAB - std::abs(LA - LB)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        { 
            continue;
        }

        this->Table_r[LAB].resize(rmesh, 0);
        this->Table_dr[LAB].resize(rmesh, 0);

        Center2_Orb::cal_ST_Phi12_R(1,
                                    LAB,
                                    this->nA,
                                    this->nB,
                                    radials_used,
                                    this->Table_r[LAB],
                                    this->Table_dr[LAB],
                                    psb_);
    }
}

double Center2_Orb::Orb11::cal_overlap(const ModuleBase::Vector3<double>& RA,
                                       const ModuleBase::Vector3<double>& RB,
                                       const int& mA,
                                       const int& mB) const
{
    const double tiny1 = 1e-12; // why 1e-12?
    const double tiny2 = 1e-10; // why 1e-10?

    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = (distance_true >= tiny1) ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > (RcutA + RcutB))
    {
        return 0.0;
    }

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();

    AngularValues temporary;
    const auto& angular = angular_values(LA + LB, delta_R, false, temporary);
    const auto& rly = angular.y;

    double overlap = 0.0;
    const int idx1 = this->MGT.get_lm_index(LA, mA);
    const int idx2 = this->MGT.get_lm_index(LB, mB);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    for (const auto& tb_r: this->Table_r)
    {
        const int LAB = tb_r.first;

        for (int mAB = 0; mAB != 2 * LAB + 1; ++mAB)
        // const int mAB = mA + mB;
        {
            const int idx3 = this->MGT.get_lm_index(LAB, mAB);
            const double Gaunt_real_A_B_AB = *(Gaunt_Coefficients_ptr + idx3);
            if (0 == Gaunt_real_A_B_AB)
            {
                continue;
            }

            const double ylm_solid = rly[idx3];
            if (0 == ylm_solid)
            {
                continue;
            }
            const double ylm_real = (distance > tiny2) ? ylm_solid / angular.power(distance, LAB) : ylm_solid;

            const double i_exp = ((LA - LB - LAB) / 2) % 2 == 0 ? 1.0 : -1.0;

            const double Interp_Tlm
                = (distance > tiny2)
                      ? ModuleBase::PolyInt::Polynomial_Interpolation(tb_r.second.data(),
                                                                      Center2_Orb::get_rmesh(RcutA, RcutB, dr_),
                                                                      dr_,
                                                                      distance)
                      : tb_r.second.at(0);

            overlap +=
                //			pow(2*PI,1.5)
                i_exp * Gaunt_real_A_B_AB * Interp_Tlm * ylm_real;
        }
    }

    return overlap;
}

ModuleBase::Vector3<double> Center2_Orb::Orb11::cal_grad_overlap( // caoyu add 2021-11-19
    const ModuleBase::Vector3<double>& RA,
    const ModuleBase::Vector3<double>& RB,
    const int& mA,
    const int& mB) const
{
    return cal_grad_overlap_impl(RA, RB, mA, mB, false);
}

ModuleBase::Vector3<double> Center2_Orb::Orb11::cal_overlap_interpolant_gradient(
    const ModuleBase::Vector3<double>& RA, const ModuleBase::Vector3<double>& RB,
    const int mA, const int mB) const
{
    return cal_grad_overlap_impl(RA, RB, mA, mB, true);
}

ModuleBase::Vector3<double> Center2_Orb::Orb11::cal_grad_overlap_impl(
    const ModuleBase::Vector3<double>& RA, const ModuleBase::Vector3<double>& RB,
    const int mA, const int mB, const bool differentiate_interpolant) const
{
    const double tiny1 = 1e-12; // same as `cal_overlap`
    const double tiny2 = 1e-10; // same as `cal_overlap`

    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = (distance_true >= tiny1) ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > (RcutA + RcutB))
    {
        return ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    }

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const int idx1 = this->MGT.get_lm_index(LA, mA);
    const int idx2 = this->MGT.get_lm_index(LB, mB);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    AngularValues temporary;
    const auto& angular = angular_values(LA + LB, delta_R, true, temporary);
    const auto& rly = angular.y;

    ModuleBase::Vector3<double> grad_overlap(0.0, 0.0, 0.0);

    for (const auto& tb_r: this->Table_r)
    {
        const int LAB = tb_r.first;
        for (int mAB = 0; mAB != 2 * LAB + 1; ++mAB)
        // const int mAB = mA + mB;
        {
            const int idx3 = this->MGT.get_lm_index(LAB, mAB);
            const double Gaunt_real_A_B_AB = *(Gaunt_Coefficients_ptr + idx3);
            if (0 == Gaunt_real_A_B_AB)
            {
                continue;
            }

            const double ylm_solid = rly[idx3];
            const double ylm_real = (distance > tiny2) ? ylm_solid / angular.power(distance, LAB) : ylm_solid;

            const double* g = angular.dy.data() + 3 * idx3;
            const ModuleBase::Vector3<double> gylm_solid(g[0], g[1], g[2]);
            const ModuleBase::Vector3<double> gylm_real
                = (distance > tiny2) ? gylm_solid / angular.power(distance, LAB) : gylm_solid;

            const double i_exp = ((LA - LB - LAB) / 2) % 2 == 0 ? 1.0 : -1.0;

            const double Interp_Tlm
                = (distance > tiny2)
                      ? ModuleBase::PolyInt::Polynomial_Interpolation(tb_r.second.data(),
                                                                      Center2_Orb::get_rmesh(RcutA, RcutB, dr_),
                                                                      dr_,
                                                                      distance)
                      : tb_r.second.at(0);

            double grad_Interp_Tlm = 0.0;
            if (distance > tiny2)
            {
                const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, dr_);
                const double radial_gradient = differentiate_interpolant
                    ? radial_interpolant_gradient(tb_r.second, rmesh, dr_, distance)
                    : ModuleBase::PolyInt::Polynomial_Interpolation(this->Table_dr.at(LAB).data(), rmesh, dr_, distance);
                grad_Interp_Tlm = radial_gradient - Interp_Tlm * LAB / distance;
            }

            grad_overlap += i_exp //			pow(2*PI,1.5)
                            * Gaunt_real_A_B_AB
                            * (Interp_Tlm * gylm_real + grad_Interp_Tlm * ylm_real * delta_R / distance);
        }
    }

    return grad_overlap;
}
