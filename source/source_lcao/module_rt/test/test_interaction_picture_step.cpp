#include "../interaction_picture_step.h"
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using module_rt::InteractionPictureBasis;
using module_rt::InteractionPictureStep;
using module_rt::InteractionSourceRule;

double distance(const Matrix& a, const Matrix& b)
{
    double total = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        total += std::norm(a[i] - b[i]);
    }
    return std::sqrt(total);
}

TEST(InteractionPictureStep, ComplexConstantSourceArbitraryOccupiedGramAndRetries)
{
    const double h = 0.24;
    const Matrix H = {8., Complex(0, 2), Complex(0, -2), 8.};
    const Matrix q = {Complex(0.8, 0.1), Complex(0.2, -0.4), Complex(0.3, -0.2), Complex(0.7, 0.5)};
    auto basis = std::make_shared<InteractionPictureBasis>(2, h, H, InteractionSourceRule::LinearEndpoints);
    const InteractionPictureStep interval(basis, 2, q, {H});
    Matrix shifted = H;
    shifted[0] -= 3.;
    shifted[3] -= 3.;
    Matrix exact(4);
    for (int j = 0; j < 2; ++j)
    {
        exact[2*j] = std::cos(2*h) * q[2*j] - std::sin(2*h) * q[2*j+1];
        exact[2*j+1] = std::sin(2*h) * q[2*j] + std::cos(2*h) * q[2*j+1];
    }
    EXPECT_LT(distance(exact, interval.apply(shifted)), 2e-14);
    const Matrix first = interval.apply(H);
    shifted[1] += 0.01;
    EXPECT_THROW(interval.apply(shifted), std::invalid_argument);
    shifted[2] += 0.01;
    EXPECT_GT(distance(first,interval.apply(shifted)), 1e-5);
    EXPECT_EQ(first,interval.apply(H));
}

Matrix driven(double gap, double strength, int degree, double t)
{
    const Complex drive = strength * std::pow(t, degree) * Complex(0.4, 0.7);
    return {-gap/2, drive, std::conj(drive), gap/2};
}

Complex exact_moment(double x, int degree)
{
    constexpr int n = 8192;
    Complex sum(0);
    for (int k = 0; k <= n; ++k)
    {
        const double t = static_cast<double>(k) / n;
        const int weight = (k == 0 || k == n) ? 1 : ((k%2) ? 4 : 2);
        sum += static_cast<double>(weight) * std::pow(t, degree) * std::exp(Complex(0,x*t));
    }
    return sum / (3.0*n);
}

TEST(InteractionPictureStep, CubicDriveResponseHasTheAnalyticSignAtExactAndNearDegeneracy)
{
    for (double gap : {0., 1e-14, 0.8, 1., 2.8, 31.})
    {
        const Matrix H = driven(gap, 0., 1, 0.);
        auto basis = std::make_shared<InteractionPictureBasis>(2, 1., H, InteractionSourceRule::CubicHistory);
        for (int p = 0; p <= 3; ++p)
        {
            const double eps = 1e-6;
            const auto apply = [&](double a) {
                const InteractionPictureStep step(basis, 1, {1.,0.},
                    {driven(gap,a,p,-2.),driven(gap,a,p,-1.),driven(gap,a,p,0.)});
                return step.apply(driven(gap,a,p,1.))[1];
            };
            const Complex derivative = (apply(eps)-apply(-eps)) / (2*eps);
            const Complex exact = Complex(0,-1) * std::exp(Complex(0,-gap/2))
                                  * Complex(0.4,0.7) * exact_moment(gap,p);
            EXPECT_NEAR(std::abs(derivative-exact), 0., 4e-12) << gap << " p=" << p;
        }
    }
}

Matrix rotation(double t)
{
    const Complex value = 0.7 * std::exp(Complex(0,1.9*t));
    return {1.15, value, std::conj(value), -1.15};
}

double rotating_error(int nsteps)
{
    const double h = 1.0/nsteps;
    Matrix q = {1.,0.};
    std::shared_ptr<InteractionPictureBasis> basis;
    for (int i = 0; i < nsteps; ++i)
    {
        const double t = i*h;
        if (i<2 || i%4==2)
        {
            InteractionSourceRule rule = InteractionSourceRule::CubicHistory;
            if (i==0)
            {
                rule=InteractionSourceRule::QuadraticWithMidpoint;
            }
            if (i==1)
            {
                rule=InteractionSourceRule::QuadraticHistory;
            }
            basis=std::make_shared<InteractionPictureBasis>(2,h,rotation(t),rule);
        }
        std::vector<Matrix> known;
        if (i==0)
        {
            known={rotation(t),rotation(t+.5*h)};
        }
        else if (i==1)
        {
            known={rotation(t-h),rotation(t)};
        }
        else
        {
            known={rotation(t-2*h),rotation(t-h),rotation(t)};
        }
        const InteractionPictureStep step(basis,1,q,known);
        const double old_norm = std::norm(q[0]) + std::norm(q[1]);
        q=step.apply(rotation(t+h));
        const double new_norm = std::norm(q[0]) + std::norm(q[1]);
        const double roundoff_per_step = 16 * std::numeric_limits<double>::epsilon();
        EXPECT_NEAR(new_norm, old_norm, roundoff_per_step);
        EXPECT_NEAR(new_norm, 1., (i + 1) * roundoff_per_step);
    }
    // V=diag(exp(-i wt/2),exp(i wt/2)); H(t)=V H(0) V†.
    const double detuning=1.15-.95;
    const double energy=std::hypot(detuning,.7);
    const Complex s(0,-std::sin(energy)/energy);
    const Matrix exact={std::exp(Complex(0,-.95))*(std::cos(energy)+s*detuning),
                        std::exp(Complex(0,.95))*s*.7};
    return distance(q,exact);
}

TEST(InteractionPictureStep, NoncommutingRotatingDriveWithFourStepBasisConverges)
{
    const double coarse=rotating_error(32);
    const double medium=rotating_error(64);
    const double fine=rotating_error(128);
    EXPECT_GT(coarse/medium,12.);
    EXPECT_GT(medium/fine,13.);
    EXPECT_LT(medium/fine,20.);
}

TEST(InteractionPictureStep, RejectsWrongSourceCountAndNonHermitianBasis)
{
    const Matrix h = {0.,1.,1.,2.};
    auto basis = std::make_shared<InteractionPictureBasis>(2,0.1,h,InteractionSourceRule::QuadraticHistory);
    EXPECT_THROW(InteractionPictureStep(basis,1,{0.,1.},{h}),std::invalid_argument);
    try
    {
        InteractionPictureBasis invalid(2,0.1,Matrix({0.,1.,2.,2.}),InteractionSourceRule::LinearEndpoints);
        FAIL() << "Expected the non-Hermitian matrix to be rejected";
    }
    catch (const std::invalid_argument& error)
    {
        EXPECT_NE(std::string(error.what()).find("relative_skew=0.5, limit=1e-12"), std::string::npos);
    }
}

TEST(InteractionPictureStep, PredictorReproducesPolynomialStageSourcesDuringHistoryStartup)
{
    const Matrix h = {1.,0.,0.,-1.};
    auto basis = std::make_shared<InteractionPictureBasis>(2,.8,h,InteractionSourceRule::CoupledMidpointEndpoints);
    module_rt::InteractionPictureCoupledStep interval(basis,1,{.3,.7},h);
    for (int degree=0; degree<=3; ++degree)
    {
        const auto source = [&](double t) {
            const double f = degree == 0 ? 0. : .03*std::pow(t,degree);
            return Matrix{1.+f,Complex(f,-f),Complex(f,f),-1.-f};
        };
        std::vector<Matrix> history;
        for (int i=-degree; i<=0; ++i) history.push_back(source(i));
        std::vector<const Matrix*> points;
        for (const auto& m : history) points.push_back(&m);
        const auto trial = interval.predict(points);
        const auto exact = interval.apply(source(.5),source(1.));
        EXPECT_LT(distance(trial.midpoint,exact.midpoint),1e-14);
        EXPECT_LT(distance(trial.endpoint,exact.endpoint),1e-14);
    }
    EXPECT_THROW(interval.predict({}),std::invalid_argument);
    EXPECT_THROW(interval.predict({&h,nullptr}),std::invalid_argument);
}

TEST(InteractionPictureStep, CoupledHalfAndEndIntegrateTheSameQuadraticSource)
{
    const double h = 0.8;
    const Matrix zero(4);
    const Matrix right = {0., Complex(0, 1), Complex(0, -1), 0.};
    const Matrix middle = {0., Complex(0, .25), Complex(0, -.25), 0.};
    const Matrix left = {1., 0., .2, .7};
    auto basis = std::make_shared<InteractionPictureBasis>(2, h, zero, InteractionSourceRule::CoupledMidpointEndpoints);
    const module_rt::InteractionPictureCoupledStep step(basis, 2, left, zero);
    const auto states = step.apply(middle, right);
    const auto exact = [&](double integral) {
        const double angle = 2 * std::atan(integral / 2);
        Matrix result = left;
        for (int j = 0; j < 2; ++j)
        {
            result[2*j] = std::cos(angle)*left[2*j] - std::sin(angle)*left[2*j+1];
            result[2*j+1] = std::sin(angle)*left[2*j] + std::cos(angle)*left[2*j+1];
        }
        return result;
    };
    // For H(t)=(t/h)^2 sigma_y the two integrals are h/24 and h/3.
    EXPECT_LT(distance(exact(h/24), states.midpoint), 2e-14);
    EXPECT_LT(distance(exact(h/3), states.endpoint), 2e-14);
    EXPECT_GT(distance(step.apply(middle, zero).midpoint, states.midpoint), 1e-3);
    EXPECT_EQ(step.apply(middle, right).endpoint, states.endpoint);
    auto single = std::make_shared<InteractionPictureBasis>(2, h, zero, InteractionSourceRule::CubicHistory);
    EXPECT_THROW(module_rt::InteractionPictureCoupledStep(single, 2, left, zero), std::invalid_argument);
}

TEST(InteractionPictureStep, CheckedMovingFrameProjectionMeasuresOnlyTheSkewPart)
{
    const double e = 2e-12;
    Matrix h = {Complex(3, e), Complex(.4, .2), Complex(.4+2*e,-.2), -2.};
    const Matrix unmodified = h;
    EXPECT_THROW(module_rt::project_orbital_hamiltonian(2, h, 1e-14), std::invalid_argument);
    EXPECT_EQ(h, unmodified);
    const double removed = module_rt::project_orbital_hamiltonian(2, h, 1e-10);
    EXPECT_EQ(h[1], std::conj(h[2]));
    EXPECT_EQ(h[0], Complex(3,0));
    EXPECT_NEAR(removed, distance(unmodified,h), 2e-16);
    EXPECT_GT(removed,e);
    EXPECT_EQ(module_rt::project_orbital_hamiltonian(2,h,1e-10),0.);
}
}
