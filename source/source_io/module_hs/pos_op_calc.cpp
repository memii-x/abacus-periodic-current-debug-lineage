#include "pos_op_calc.h"
#include "source_lcao/module_rt/zone_policy.h"

#include "source_base/timer.h"
#include "source_base/ylm.h"
#include <cstdlib>
#include <cstring>

PosOpCalc::PosOpCalc(const PosOpBasis& basis) : basis_(basis)
{
}

ModuleBase::Vector3<double> PosOpCalc::pos_matrix(const ModuleBase::Vector3<double>& R1,
                                                   int T1, int L1, int m1, int N1,
                                                   const ModuleBase::Vector3<double>& R2,
                                                   int T2, int L2, int m2, int N2) const
{
    ModuleBase::Vector3<double> origin_point(0.0, 0.0, 0.0);
    double factor = sqrt(ModuleBase::FOUR_PI / 3.0);
    const ModuleBase::Vector3<double>& distance = R2 - R1;

    double overlap_o = basis_.get_center2_orb11().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2).cal_overlap(origin_point,
                                                                                                        distance,
                                                                                                        m1,
                                                                                                        m2);

    double overlap_x = -1 * factor * basis_.get_center2_orb21_r().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2).cal_overlap(origin_point,
                                                                                                                        distance,
                                                                                                                        m1,
                                                                                                                        1,
                                                                                                                        m2); // m =  1

    double overlap_y = -1 * factor * basis_.get_center2_orb21_r().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2).cal_overlap(origin_point,
                                                                                                                        distance,
                                                                                                                        m1,
                                                                                                                        2,
                                                                                                                        m2); // m = -1

    double overlap_z = factor * basis_.get_center2_orb21_r().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2).cal_overlap(origin_point,
                                                                                                                  distance,
                                                                                                                  m1,
                                                                                                                  0,
                                                                                                                  m2); // m =  0

    ModuleBase::Vector3<double> temp_prp = ModuleBase::Vector3<double>(overlap_x, overlap_y, overlap_z) + R1 * overlap_o;

    return temp_prp;
}

ModuleBase::Vector3<double> PosOpCalc::pos_grad_matrix(const ModuleBase::Vector3<double>& R1,
                                                        int T1, int L1, int m1, int N1,
                                                        const ModuleBase::Vector3<double>& R2,
                                                        int T2, int L2, int m2, int N2,
                                                        const ModuleBase::Vector3<double>& Efield,
                                                        const ModuleBase::Vector3<double>& dR) const
{
    ModuleBase::Vector3<double> origin_point(0.0, 0.0, 0.0);
    double factor = sqrt(ModuleBase::FOUR_PI / 3.0);
    const ModuleBase::Vector3<double>& distance = R2 - R1;

    static const char* const option = std::getenv("ABACUS_RT_DIPOLE");
    static const bool sparse = module_rt::zone_policy::selected(option, "angular", module_rt::zone_policy::automatic());
    const double multiplier = Efield * (R1 - dR);
    using Vector = ModuleBase::Vector3<double>;
    Vector grad_o(0.0, 0.0, 0.0);
    if (!sparse || multiplier != 0.0)
    {
        const auto& overlap = basis_.get_center2_orb11().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2);
        grad_o = overlap.cal_grad_overlap(origin_point, distance, m1, m2);
    }
    const auto& position = basis_.get_center2_orb21_r().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2);
    // Only an exactly zero field component can suppress a gradient.
    const auto axis = [&](int d, int m, double scale) -> Vector {
        if (sparse && Efield[d] == 0.0) { return Vector(0.0, 0.0, 0.0); }
        return scale * position.cal_grad_overlap(origin_point, distance, m1, m, m2);
    };
    const Vector grad_rx = axis(0, 1, -factor);
    const Vector grad_ry = axis(1, 2, -factor);
    const Vector grad_rz = axis(2, 0, factor);
    const Vector temp_prp = Efield[0] * grad_rx + Efield[1] * grad_ry + Efield[2] * grad_rz + multiplier * grad_o;
    return temp_prp;
}

ModuleBase::Vector3<double> PosOpCalc::pos_interpolant_gradient(const ModuleBase::Vector3<double>& R1,
    const int T1, const int L1, const int m1, const int N1, const ModuleBase::Vector3<double>& R2,
    const int T2, const int L2, const int m2, const int N2, const ModuleBase::Vector3<double>& field,
    const bool move_row, const bool move_column) const
{
    const ModuleBase::Vector3<double> origin;
    const auto distance = R2 - R1;
    const auto& s = basis_.get_center2_orb11().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2);
    const auto& r = basis_.get_center2_orb21_r().at(T1).at(T2).at(L1).at(N1).at(L2).at(N2);
    ModuleBase::Vector3<double> gradient;
    if (move_row)
    {
        gradient = field * s.cal_overlap(origin, distance, m1, m2);
    }
    const int relative = static_cast<int>(move_column) - static_cast<int>(move_row);
    if (relative != 0)
    {
        const auto ds = s.cal_overlap_interpolant_gradient(origin, distance, m1, m2);
        const auto dtx = r.cal_overlap_interpolant_gradient(origin, distance, m1, 1, m2);
        const auto dty = r.cal_overlap_interpolant_gradient(origin, distance, m1, 2, m2);
        const auto dtz = r.cal_overlap_interpolant_gradient(origin, distance, m1, 0, m2);
        const double factor = std::sqrt(ModuleBase::FOUR_PI / 3.0);
        const auto relative_gradient = (field * R1) * ds + factor * (-field.x * dtx - field.y * dty + field.z * dtz);
        gradient += static_cast<double>(relative) * relative_gradient;
    }
    return gradient;
}

void PosOpCalc::pos_beta_matrix(const UnitCell& ucell,
                                 std::vector<std::vector<double>>& nlm,
                                 const ModuleBase::Vector3<double>& R1,
                                 int T1, int L1, int m1, int N1,
                                 const ModuleBase::Vector3<double>& R2,
                                 int T2) const
{
    ModuleBase::Vector3<double> origin_point(0.0, 0.0, 0.0);
    double factor = sqrt(ModuleBase::FOUR_PI / 3.0);
    const ModuleBase::Vector3<double>& distance = R2 - R1;
    const NonlocalInfoBase& infoNL_ = *ucell.infoNL;
    const int nproj = infoNL_.get_nproj(T2);
    nlm.resize(4);
    if (nproj == 0)
    {
        for (int i = 0; i < 4; i++)
        {
            nlm[i].resize(1);
        }
        return;
    }

    int natomwfc = 0;
    for (int ip = 0; ip < nproj; ip++)
    {
        const int L2 = infoNL_.get_proj_L(T2, ip); // mohan add 2021-05-07
        natomwfc += 2 * L2 + 1;
    }
    for (int i = 0; i < 4; i++)
    {
        nlm[i].resize(natomwfc);
    }
    int index = 0;
    for (int ip = 0; ip < nproj; ip++)
    {
        const int L2 = infoNL_.get_proj_L(T2, ip);
        for (int m2 = 0; m2 < 2 * L2 + 1; m2++)
        {
            double overlap_o = basis_.get_center2_orb11_nonlocal().at(T1).at(T2).at(L1).at(N1).at(ip).cal_overlap(origin_point, distance, m1, m2);

            double overlap_x = -1 * factor
                               * basis_.get_center2_orb21_r_nonlocal().at(T1).at(T2).at(L1).at(N1).at(ip).cal_overlap(origin_point,
                                                                                                                      distance,
                                                                                                                      m1,
                                                                                                                      1,
                                                                                                                      m2); // m =  1

            double overlap_y = -1 * factor
                               * basis_.get_center2_orb21_r_nonlocal().at(T1).at(T2).at(L1).at(N1).at(ip).cal_overlap(origin_point,
                                                                                                                      distance,
                                                                                                                      m1,
                                                                                                                      2,
                                                                                                                      m2); // m = -1

            double overlap_z = factor
                               * basis_.get_center2_orb21_r_nonlocal().at(T1).at(T2).at(L1).at(N1).at(ip).cal_overlap(origin_point,
                                                                                                                      distance,
                                                                                                                      m1,
                                                                                                                      0,
                                                                                                                      m2); // m =  0

            nlm[0][index] = overlap_o;
            nlm[1][index] = overlap_x + (R1 * overlap_o).x;
            nlm[2][index] = overlap_y + (R1 * overlap_o).y;
            nlm[3][index] = overlap_z + (R1 * overlap_o).z;
            index++;
        }
    }
}
