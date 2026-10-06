#ifndef BERRYPHASE_LCAO_MOMENTS_H
#define BERRYPHASE_LCAO_MOMENTS_H

#include <array>
#include <complex>
#include "source_base/vector3.h"

namespace berryphase_lcao
{

using SecondPositionMoment = std::array<double, 6>; // xx, xy, xz, yy, yz, zz

std::complex<double> link_phase(double bloch_angle, double endpoint_field_angle);
std::complex<double> taylor_link_overlap(double overlap, double linear, double quadratic);
double second_position_contraction(const ModuleBase::Vector3<double>& q,
                                    const SecondPositionMoment& second);

/**
 * Convert the real spherical-harmonic r^2 channels used by Center2_Orb::Orb21
 * into Cartesian second moments relative to the row orbital centre.
 */
SecondPositionMoment cartesian_second_position_moment(const double scalar,
                                                      const double tensor20,
                                                      const double tensor21,
                                                      const double tensor2m1,
                                                      const double tensor22,
                                                      const double tensor2m2);

} // namespace berryphase_lcao

#endif // BERRYPHASE_LCAO_MOMENTS_H
