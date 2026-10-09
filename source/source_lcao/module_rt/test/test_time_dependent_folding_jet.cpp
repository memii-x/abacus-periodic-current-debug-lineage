#include "../time_dependent_folding_jet.h"
#include "../td_folding.h"
#include "source_base/matrix3.h"
#include "source_base/libm/libm.h"

#include <gtest/gtest.h>
#include <limits>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using Vector = ModuleBase::Vector3<double>;

template <typename T>
hamilt::HContainer<T> blocks(const T& amplitude, int translation, bool reverse)
{
    const int rows[] = {0,2};
    const int columns[] = {0,3};
    hamilt::HContainer<T> container(1);
    const std::array<int,2> signs = reverse ? std::array<int,2>{{1,-1}} : std::array<int,2>{{-1,1}};
    for (int sign : signs)
    {
        const int rx = sign*translation;
        const int ry = -sign;
        hamilt::AtomPair<T> pair(0,0,rx,ry,0,rows,columns,1);
        container.insert_pair(pair);
    }
    container.allocate(nullptr,true);
    auto& pair = container.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const auto r = pair.get_R_index(ir);
        const double factor = r.x > 0 ? 1.0 : 2.0;
        for (int j = 0; j < 6; ++j)
        {
            pair.get_pointer(ir)[j] = amplitude*factor*static_cast<double>(j+1);
        }
    }
    return container;
}

template <typename T>
Matrix native(const hamilt::HContainer<T>& matrix, const Vector& k,
    const ModuleBase::Matrix3& lattice, double scale, const Vector& a, int layout)
{
    std::map<ModuleBase::Vector3<int>,Complex> phases;
    const auto& pair = matrix.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const auto r = pair.get_R_index(ir);
        const Vector direct(r.x,r.y,r.z);
        const Vector cartesian = direct*lattice*scale;
        const double argument = a*cartesian;
        double sine = 0.0;
        double cosine = 0.0;
        ModuleBase::libm::sincos(argument,&sine,&cosine);
        phases.emplace(r,Complex(cosine,sine));
    }
    Matrix result(6);
    const int leading = layout == 0 ? 3 : 2;
    module_rt::folding_HR_td(matrix,result.data(),k,a,phases,leading,layout);
    return result;
}

template <typename T>
std::vector<T> snapshot(const hamilt::HContainer<T>& matrix)
{
    std::vector<T> values;
    const auto& pair = matrix.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const T* pointer = pair.get_pointer(ir);
        values.insert(values.end(),pointer,pointer+6);
    }
    return values;
}

template <typename T>
void check_product_rule(const T& amp0, const T& amp1, const T& amp2)
{
    const auto h0 = blocks(amp0,1,false);
    const auto h1 = blocks(amp1,1,true);
    const auto h2 = blocks(amp2,1,false);
    const std::array<const hamilt::HContainer<T>*,3> data = {{&h0,&h1,&h2}};
    const auto before0 = snapshot(h0);
    const auto before1 = snapshot(h1);
    const auto before2 = snapshot(h2);
    const Vector k(.17,-.09,.04);
    const ModuleBase::Matrix3 lattice(1.1,.2,0.0,-.3,.9,.1,.1,0.0,1.4);
    const double scale = 2.7;
    const Vector a(.23,-.14,.08);
    const Vector e(.18,.07,-.05);
    const Vector ed(.11,-.04,.03);
    for (int layout : {0,1})
    {
        const auto jet = module_rt::time_dependent_folding_jet(data,k,lattice,scale,a,e,ed,2,3,layout);
        const Matrix value = native(h0,k,lattice,scale,a,layout);
        const Matrix frozen = native(h2,k,lattice,scale,a,layout);
        EXPECT_EQ(jet.total_derivatives[0],value);
        EXPECT_EQ(jet.fixed_phase_second_derivative,frozen);
        const double step = .001;
        std::array<Matrix,5> times;
        std::array<Matrix,5> directions;
        for (int n = -2; n <= 2; ++n)
        {
            const double time = n*step;
            const T amplitude = amp0+time*amp1+time*time*amp2/2.0;
            const auto ht = blocks(amplitude,1,false);
            const Vector at = a-e*time-ed*(time*time/2.0);
            times[n+2] = native(ht,k,lattice,scale,at,layout);
            const Vector shifted = a+ed*time;
            directions[n+2] = native(h0,k,lattice,scale,shifted,layout);
        }
        double mixed_signal = 0.0;
        const Vector zero(0.0,0.0,0.0);
        const T zero_amplitude = T(0.0);
        const auto no_first = blocks(zero_amplitude,1,false);
        const std::array<const hamilt::HContainer<T>*,3> omitted_data = {{&h0,&no_first,&h2}};
        const auto omitted = module_rt::time_dependent_folding_jet(omitted_data,k,lattice,scale,a,e,ed,2,3,layout);
        // A fully frozen phase has no mixed Hdot*phase_dot contribution.
        const auto frozen_phase = module_rt::time_dependent_folding_jet(data,k,lattice,scale,a,zero,zero,2,3,layout);
        for (int j = 0; j < 6; ++j)
        {
            const Complex first = (times[0][j]-8.0*times[1][j]+8.0*times[3][j]-times[4][j])/(12.0*step);
            const Complex second = (-times[0][j]+16.0*times[1][j]-30.0*times[2][j]+16.0*times[3][j]-times[4][j])/(12.0*step*step);
            const Complex shift = (directions[0][j]-8.0*directions[1][j]+8.0*directions[3][j]-directions[4][j])/(12.0*step);
            EXPECT_NEAR(std::abs(jet.total_derivatives[1][j]-first),0.0,2e-9);
            EXPECT_NEAR(std::abs(jet.total_derivatives[2][j]-second),0.0,2e-7);
            EXPECT_NEAR(std::abs(jet.phase_shift[j]-shift),0.0,2e-9);
            EXPECT_EQ(frozen_phase.total_derivatives[2][j],frozen[j]);
            mixed_signal = std::hypot(mixed_signal,std::abs(jet.total_derivatives[2][j]-omitted.total_derivatives[2][j]));
        }
        EXPECT_GT(mixed_signal,.1);
    }
    EXPECT_EQ(snapshot(h0),before0);
    EXPECT_EQ(snapshot(h1),before1);
    EXPECT_EQ(snapshot(h2),before2);
}
}

TEST(TimeDependentFoldingJet, ComplexProductRuleWithNativeTimeDifferences)
{
    check_product_rule(Complex(.3,-.2),Complex(-.08,.05),Complex(.04,.09));
}

TEST(TimeDependentFoldingJet, RealProductRuleWithNativeTimeDifferences)
{
    check_product_rule(.7,.15,-.1);
}

TEST(TimeDependentFoldingJet, RejectsTopologyAndInvalidDataWithoutMutation)
{
    auto h0 = blocks(Complex(.3,.2),1,false);
    auto h1 = blocks(Complex(.1,-.2),1,true);
    auto h2 = blocks(Complex(.05,.01),1,false);
    auto wrong = blocks(Complex(.1,0.0),2,false);
    std::array<const hamilt::HContainer<Complex>*,3> data = {{&h0,&h1,&h2}};
    const auto before = snapshot(h0);
    const Vector zero(0.0,0.0,0.0);
    const ModuleBase::Matrix3 lattice(1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0);
    data[1] = &wrong;
    EXPECT_THROW(module_rt::time_dependent_folding_jet(data,zero,lattice,1.0,zero,zero,zero,2,3,0),std::invalid_argument);
    data[1] = nullptr;
    EXPECT_THROW(module_rt::time_dependent_folding_jet(data,zero,lattice,1.0,zero,zero,zero,2,3,0),std::invalid_argument);
    data[1] = &h1;
    EXPECT_THROW(module_rt::time_dependent_folding_jet(data,zero,lattice,1.0,zero,zero,zero,1,3,0),std::invalid_argument);
    EXPECT_THROW(module_rt::time_dependent_folding_jet(data,zero,lattice,1.0,zero,zero,zero,2,3,2),std::invalid_argument);
    const double infinity = std::numeric_limits<double>::infinity();
    const Vector bad(infinity,0.0,0.0);
    EXPECT_THROW(module_rt::time_dependent_folding_jet(data,zero,lattice,1.0,zero,bad,zero,2,3,0),std::invalid_argument);
    h1.get_atom_pair(0).get_pointer(0)[0] = Complex(infinity,0.0);
    EXPECT_THROW(module_rt::time_dependent_folding_jet(data,zero,lattice,1.0,zero,zero,zero,2,3,0),std::invalid_argument);
    EXPECT_EQ(snapshot(h0),before);
    EXPECT_TRUE(std::isinf(h1.get_atom_pair(0).get_pointer(0)[0].real()));
}
