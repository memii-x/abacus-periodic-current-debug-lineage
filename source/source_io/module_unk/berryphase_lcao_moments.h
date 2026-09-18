#ifndef BERRYPHASE_LCAO_MOMENTS_H
#define BERRYPHASE_LCAO_MOMENTS_H

#include <array>

namespace berryphase_lcao
{

using SecondPositionMoment = std::array<double, 6>; // xx, xy, xz, yy, yz, zz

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
