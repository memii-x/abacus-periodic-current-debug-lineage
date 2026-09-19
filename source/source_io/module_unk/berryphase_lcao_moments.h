#ifndef BERRYPHASE_LCAO_MOMENTS_H
#define BERRYPHASE_LCAO_MOMENTS_H

#include <array>

namespace berryphase_lcao
{

using SecondPositionMoment = std::array<double, 6>; // xx, xy, xz, yy, yz, zz
using ThirdPositionMoment = std::array<double, 10>; // xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz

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

/**
 * Convert the L=1 and L=3 real spherical-harmonic r^3 channels used by
 * Center2_Orb::Orb21 into Cartesian third moments relative to the row orbital
 * centre. The channel order is (m=0,1,-1) for L=1 and
 * (m=0,1,-1,2,-2,3,-3) for L=3.
 */
ThirdPositionMoment cartesian_third_position_moment(const std::array<double, 3>& vector,
                                                    const std::array<double, 7>& tensor);

} // namespace berryphase_lcao

#endif // BERRYPHASE_LCAO_MOMENTS_H
