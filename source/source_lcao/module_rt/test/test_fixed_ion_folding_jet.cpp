#include "source_lcao/module_rt/fixed_ion_folding_jet.h"
#include "source_lcao/module_rt/td_folding.h"
#include "source_base/libm/libm.h"
#include "source_base/matrix3.h"

#include <gtest/gtest.h>
#include <limits>

namespace
{
using Complex = std::complex<double>;
using Vector = ModuleBase::Vector3<double>;

template <typename T>
hamilt::HContainer<T> make_blocks(const T& amplitude)
{
    const int row_begins[] = {0, 2};
    const int column_begins[] = {0, 3};
    hamilt::HContainer<T> container(1);
    for (int sign : {-1, 1})
    {
        const int ry = -sign;
        hamilt::AtomPair<T> pair(0, 0, sign, ry, 0, row_begins, column_begins, 1);
        container.insert_pair(pair);
    }
    container.allocate(nullptr, true);
    auto& pair = container.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const auto r = pair.get_R_index(ir);
        auto* values = pair.get_HR_values(r.x, r.y, r.z).get_pointer();
        for (int j = 0; j < 6; ++j)
        {
            values[j] = amplitude * static_cast<double>((ir + 1) * (j + 1));
        }
    }
    return container;
}

template <typename T>
std::vector<Complex> native_fold(const hamilt::HContainer<T>& container,
                                 const Vector& k, const ModuleBase::Matrix3& lattice,
                                 double scale, const Vector& a, int layout)
{
    std::map<ModuleBase::Vector3<int>, Complex> phases;
    const auto& pair = container.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const auto r = pair.get_R_index(ir);
        const Vector direct(r.x, r.y, r.z);
        const Vector cartesian = direct * lattice * scale;
        const double argument = a * cartesian;
        double sine = 0.0;
        double cosine = 0.0;
        ModuleBase::libm::sincos(argument, &sine, &cosine);
        phases.emplace(r, Complex(cosine, sine));
    }
    std::vector<Complex> matrix(6);
    const int leading_dimension = layout == 0 ? 3 : 2;
    module_rt::folding_HR_td(container, matrix.data(), k, a, phases, leading_dimension, layout);
    return matrix;
}

template <typename T>
void check_reference(const T& amplitude)
{
    auto container = make_blocks(amplitude);
    const Vector k(0.17, -0.09, 0.04);
    const ModuleBase::Matrix3 lattice(1.1, 0.2, 0.0, -0.3, 0.9, 0.1, 0.1, 0.0, 1.4);
    const double scale = 2.7;
    const Vector a(0.23, -0.14, 0.08);
    const Vector e(0.18, 0.07, -0.05);
    const Vector ed(0.11, -0.04, 0.03);
    const Vector edd(-0.06, 0.02, 0.01);
    std::vector<T> source_before;
    const auto& pair = container.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const T* pointer = pair.get_pointer(ir);
        source_before.insert(source_before.end(), pointer, pointer + 6);
    }
    const auto original = native_fold(container, k, lattice, scale, a, 0);
    for (int layout : {0, 1})
    {
        const auto jets = module_rt::fixed_ion_folding_jet(container, k, lattice, scale, a, e, ed, edd, 2, 3, layout);
        const auto native = native_fold(container, k, lattice, scale, a, layout);
        for (int j = 0; j < 6; ++j)
        {
            EXPECT_EQ(jets[0][j], native[j]);
        }
        const double h = 0.002;
        std::array<std::vector<Complex>, 5> values;
        for (int n = -2; n <= 2; ++n)
        {
            const double t = n * h;
            const Vector at = a - e * t - ed * (t * t / 2.0) - edd * (t * t * t / 6.0);
            values[n + 2] = native_fold(container, k, lattice, scale, at, layout);
        }
        for (int j = 0; j < 6; ++j)
        {
            const Complex first = (values[0][j] - 8.0 * values[1][j] + 8.0 * values[3][j] - values[4][j]) / (12.0 * h);
            const Complex second = (-values[0][j] + 16.0 * values[1][j] - 30.0 * values[2][j] + 16.0 * values[3][j] - values[4][j]) / (12.0 * h * h);
            const Complex third = (-values[0][j] + 2.0 * values[1][j] - 2.0 * values[3][j] + values[4][j]) / (2.0 * h * h * h);
            EXPECT_NEAR(std::abs(jets[1][j] - first), 0.0, 1e-8);
            EXPECT_NEAR(std::abs(jets[2][j] - second), 0.0, 1e-7);
            EXPECT_NEAR(std::abs(jets[3][j] - third), 0.0, 5e-5);
        }
    }
    EXPECT_EQ(native_fold(container, k, lattice, scale, a, 0), original);
    std::vector<T> source_after;
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const T* pointer = pair.get_pointer(ir);
        source_after.insert(source_after.end(), pointer, pointer + 6);
    }
    EXPECT_EQ(source_after, source_before);
}
}

TEST(FixedIonFoldingJet, ComplexRectangularLayoutsAndTimeDifferences)
{
    check_reference(Complex(0.3, -0.2));
}

TEST(FixedIonFoldingJet, RealRectangularLayoutsAndTimeDifferences)
{
    check_reference(0.7);
}

TEST(FixedIonFoldingJet, ZeroFieldHasZeroTimeJets)
{
    auto container = make_blocks(Complex(0.5, 0.2));
    const Vector zero(0.0, 0.0, 0.0);
    const Vector a(0.13, -0.08, 0.01);
    const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const auto jets = module_rt::fixed_ion_folding_jet(container, zero, lattice, 2.0, a, zero, zero, zero, 2, 3, 0);
    for (int order = 1; order < 4; ++order)
    {
        for (const auto& value : jets[order])
        {
            EXPECT_EQ(value, Complex(0.0, 0.0));
        }
    }
}

TEST(FixedIonFoldingJet, RejectsInvalidInputWithoutChangingSource)
{
    auto container = make_blocks(0.7);
    const Vector zero(0.0, 0.0, 0.0);
    const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const auto before = native_fold(container, zero, lattice, 1.0, zero, 0);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, zero, zero, zero, 1, 3, 0), std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, zero, zero, zero, 2, 3, 2), std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 0.0, zero, zero, zero, zero, 2, 3, 0), std::invalid_argument);
    const double infinity = std::numeric_limits<double>::infinity();
    const Vector bad(infinity, 0.0, 0.0);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, bad, zero, zero, 2, 3, 0), std::invalid_argument);
    EXPECT_EQ(native_fold(container, zero, lattice, 1.0, zero, 0), before);
    double* values = container.get_atom_pair(0).get_pointer(0);
    const double saved = values[0];
    values[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, zero, zero, zero, 2, 3, 0), std::invalid_argument);
    EXPECT_TRUE(std::isnan(values[0]));
    values[0] = saved;
    EXPECT_EQ(native_fold(container, zero, lattice, 1.0, zero, 0), before);
}
