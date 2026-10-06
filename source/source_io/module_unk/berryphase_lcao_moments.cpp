#include "berryphase_lcao_moments.h"

#include "source_base/constants.h"

#include <cmath>

namespace berryphase_lcao
{

std::complex<double> link_phase(const double bloch_angle, const double endpoint_field_angle)
{
    const double angle = bloch_angle + endpoint_field_angle;
    return std::complex<double>(std::cos(angle), std::sin(angle));
}

std::complex<double> taylor_link_overlap(const double overlap, const double linear, const double quadratic)
{
    return std::complex<double>(overlap - 0.5 * quadratic, -linear);
}

double second_position_contraction(const ModuleBase::Vector3<double>& q,
                                    const SecondPositionMoment& second)
{
    return q.x * q.x * second[0] + 2.0 * q.x * q.y * second[1]
           + 2.0 * q.x * q.z * second[2] + q.y * q.y * second[3]
           + 2.0 * q.y * q.z * second[4] + q.z * q.z * second[5];
}

SecondPositionMoment cartesian_second_position_moment(const double scalar,
                                                      const double tensor20,
                                                      const double tensor21,
                                                      const double tensor2m1,
                                                      const double tensor22,
                                                      const double tensor2m2)
{
    // The real Y_lm convention implemented by ModuleBase::Ylm gives
    //   scalar   = xx + yy + zz
    //   tensor20 = (3 zz - scalar) / (4 sqrt(pi/5))
    //   tensor22 = (xx - yy) / (4 sqrt(pi/15))
    //   tensor2m2 = xy / (2 sqrt(pi/15))
    //   tensor21 = -xz / (2 sqrt(pi/15))
    //   tensor2m1 = -yz / (2 sqrt(pi/15)).
    const double axial = 4.0 * std::sqrt(ModuleBase::PI / 5.0) * tensor20;
    const double planar = 4.0 * std::sqrt(ModuleBase::PI / 15.0) * tensor22;
    const double off_diagonal = 2.0 * std::sqrt(ModuleBase::PI / 15.0);

    SecondPositionMoment result;
    result[0] = (2.0 * scalar - axial) / 6.0 + planar / 2.0;
    result[1] = off_diagonal * tensor2m2;
    result[2] = -off_diagonal * tensor21;
    result[3] = (2.0 * scalar - axial) / 6.0 - planar / 2.0;
    result[4] = -off_diagonal * tensor2m1;
    result[5] = (scalar + axial) / 3.0;
    return result;
}

} // namespace berryphase_lcao
