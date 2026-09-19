#include "berryphase_lcao_moments.h"

#include "source_base/constants.h"
#include "source_base/ylm.h"

#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace berryphase_lcao
{

namespace
{

using Transform = std::array<std::array<double, 10>, 10>;

Transform invert_transform(const Transform& input)
{
    std::array<std::array<double, 20>, 10> augmented{};
    for (int row = 0; row < 10; ++row)
    {
        for (int column = 0; column < 10; ++column)
        {
            augmented[row][column] = input[row][column];
            augmented[row][column + 10] = row == column ? 1.0 : 0.0;
        }
    }

    for (int column = 0; column < 10; ++column)
    {
        int pivot = column;
        for (int row = column + 1; row < 10; ++row)
        {
            if (std::abs(augmented[row][column]) > std::abs(augmented[pivot][column]))
            {
                pivot = row;
            }
        }
        if (std::abs(augmented[pivot][column]) <= std::numeric_limits<double>::epsilon())
        {
            return Transform{};
        }
        if (pivot != column)
        {
            std::swap(augmented[pivot], augmented[column]);
        }
        const double scale = augmented[column][column];
        for (int entry = 0; entry < 20; ++entry)
        {
            augmented[column][entry] /= scale;
        }
        for (int row = 0; row < 10; ++row)
        {
            if (row == column)
            {
                continue;
            }
            const double factor = augmented[row][column];
            for (int entry = 0; entry < 20; ++entry)
            {
                augmented[row][entry] -= factor * augmented[column][entry];
            }
        }
    }

    Transform inverse{};
    for (int row = 0; row < 10; ++row)
    {
        for (int column = 0; column < 10; ++column)
        {
            inverse[row][column] = augmented[row][column + 10];
        }
    }
    return inverse;
}

const Transform& third_channel_to_cartesian()
{
    static const Transform transform = []() {
        // The rows are ten non-collinear directions on the unit sphere. At
        // unit radius, r^3 Y_lm is exactly a homogeneous cubic polynomial,
        // so these samples determine the spherical-to-Cartesian transform
        // without duplicating ABACUS's normalization constants here.
        const std::array<ModuleBase::Vector3<double>, 10> directions = {
            ModuleBase::Vector3<double>(1.0, 0.0, 0.0),
            ModuleBase::Vector3<double>(0.0, 1.0, 0.0),
            ModuleBase::Vector3<double>(0.0, 0.0, 1.0),
            ModuleBase::Vector3<double>(1.0, 1.0, 1.0),
            ModuleBase::Vector3<double>(1.0, 1.0, -1.0),
            ModuleBase::Vector3<double>(1.0, -1.0, 1.0),
            ModuleBase::Vector3<double>(-1.0, 1.0, 1.0),
            ModuleBase::Vector3<double>(1.0, 2.0, 3.0),
            ModuleBase::Vector3<double>(2.0, -1.0, 3.0),
            ModuleBase::Vector3<double>(3.0, 2.0, -1.0)};
        Transform channel_values{};
        Transform monomial_values{};
        for (int row = 0; row < 10; ++row)
        {
            const double norm = directions[row].norm();
            const double x = directions[row].x / norm;
            const double y = directions[row].y / norm;
            const double z = directions[row].z / norm;
            std::vector<double> harmonics;
            ModuleBase::Ylm::sph_harm(3, x, y, z, harmonics);
            const std::array<int, 10> harmonic_indices = {1, 2, 3, 9, 10, 11, 12, 13, 14, 15};
            for (int channel = 0; channel < 10; ++channel)
            {
                channel_values[row][channel] = harmonics[harmonic_indices[channel]];
            }
            monomial_values[row] = {x * x * x,
                                    x * x * y,
                                    x * x * z,
                                    x * y * y,
                                    x * y * z,
                                    x * z * z,
                                    y * y * y,
                                    y * y * z,
                                    y * z * z,
                                    z * z * z};
        }

        const Transform monomial_inverse = invert_transform(monomial_values);
        // Solve P * A^T = Y, where P contains Cartesian monomials and Y the
        // real spherical harmonics sampled at the same directions. The
        // resulting A maps Cartesian third moments to spherical channels.
        Transform channel_by_monomial{};
        for (int channel = 0; channel < 10; ++channel)
        {
            for (int monomial = 0; monomial < 10; ++monomial)
            {
                for (int point = 0; point < 10; ++point)
                {
                    channel_by_monomial[channel][monomial] += monomial_inverse[monomial][point]
                                                              * channel_values[point][channel];
                }
            }
        }
        return invert_transform(channel_by_monomial);
    }();
    return transform;
}

} // namespace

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

ThirdPositionMoment cartesian_third_position_moment(const std::array<double, 3>& vector,
                                                    const std::array<double, 7>& tensor)
{
    const std::array<double, 10> spherical = {
        vector[0], vector[1], vector[2], tensor[0], tensor[1], tensor[2],
        tensor[3], tensor[4], tensor[5], tensor[6]};
    ThirdPositionMoment result{};
    const Transform& transform = third_channel_to_cartesian();
    for (int component = 0; component < 10; ++component)
    {
        for (int channel = 0; channel < 10; ++channel)
        {
            result[component] += transform[component][channel] * spherical[channel];
        }
    }
    return result;
}

} // namespace berryphase_lcao
