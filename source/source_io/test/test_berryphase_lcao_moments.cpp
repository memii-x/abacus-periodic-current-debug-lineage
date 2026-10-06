#include "source_io/module_unk/berryphase_lcao_moments.h"
#include <gtest/gtest.h>
#include <cmath>
#include <complex>

TEST(BerryLinkKernel, EndpointFieldPhaseMatchesShiftedBlochFoldAtZeroQ)
{
    const double pi = std::acos(-1.0);
    // Oblique lattice translations and a nonzero endpoint A, not the midpoint.
    const double lat0 = 2.3;
    const ModuleBase::Vector3<double> k(0.12, -0.07, 0.03);
    const ModuleBase::Vector3<double> endpoint(0.18, -0.23, 0.05);
    const ModuleBase::Vector3<double> midpoint(0.09, -0.11, 0.02);
    const ModuleBase::Vector3<double> translations[] = {{1.0, .2, -.1}, {-.3, .8, .4}, {0.,0.,0.}};
    for (const auto& translation : translations)
    {
        const double bloch = 2*pi*(k*translation);
        const double field = lat0*(endpoint*translation);
        const auto produced = berryphase_lcao::link_phase(bloch, field);
        // Independent folding oracle: shift Cartesian k by A*lat0/(2*pi).
        const auto shifted = k + endpoint*(lat0/(2*pi));
        const auto expected = std::exp(std::complex<double>(0., 2*pi*(shifted*translation)));
        EXPECT_NEAR(std::abs(produced-expected), 0., 3e-15);
    }
    const double zero_bloch = 0.;
    const double quarter_turn = pi/2;
    EXPECT_NEAR(std::abs(berryphase_lcao::link_phase(zero_bloch, quarter_turn)
                        - std::complex<double>(0.,1.)), 0., 2e-15);
    const double middle_field = lat0*(midpoint*translations[0]);
    const double arrival_field = lat0*(endpoint*translations[0]);
    EXPECT_GT(std::abs(berryphase_lcao::link_phase(zero_bloch, middle_field)
                       - berryphase_lcao::link_phase(zero_bloch, arrival_field)), .05);
}

TEST(BerryLinkKernel, SecondOrderMatchesIndependentGaussianCharacteristicExpansion)
{
    const double overlap = .8;
    const double mean = .7;
    const double variance = .3;
    double errors1[2];
    double errors2[2];
    for (int i=0; i<2; ++i)
    {
        const double q = i==0 ? .04 : .02;
        // Analytic Fourier transform of a Gaussian overlap distribution.
        const auto exact = overlap*std::exp(std::complex<double>(-.5*variance*q*q,-mean*q));
        const double linear = overlap*mean*q;
        const double quadratic = overlap*(mean*mean+variance)*q*q;
        const double no_quadratic = 0.;
        const auto first = berryphase_lcao::taylor_link_overlap(overlap,linear,no_quadratic);
        const auto second = berryphase_lcao::taylor_link_overlap(overlap,linear,quadratic);
        errors1[i] = std::abs(first-exact);
        errors2[i] = std::abs(second-exact);
        EXPECT_LT(errors2[i], errors1[i]);
    }
    EXPECT_NEAR(errors1[0]/errors1[1],4.,.02);
    EXPECT_NEAR(errors2[0]/errors2[1],8.,.02);
}

TEST(BerryLinkKernel, CartesianMomentConversionAndMixedDirectionContraction)
{
    const double pi = std::acos(-1.0);
    const double xx=1.2;
    const double xy=-.4;
    const double xz=.3;
    const double yy=2.1;
    const double yz=-.2;
    const double zz=.8;
    const double scalar=xx+yy+zz;
    const double t20=(3*zz-scalar)/(4*std::sqrt(pi/5));
    const double t21=-xz/(2*std::sqrt(pi/15));
    const double tm1=-yz/(2*std::sqrt(pi/15));
    const double t22=(xx-yy)/(4*std::sqrt(pi/15));
    const double tm2=xy/(2*std::sqrt(pi/15));
    const auto second=berryphase_lcao::cartesian_second_position_moment(scalar,t20,t21,tm1,t22,tm2);
    const ModuleBase::Vector3<double> q(.1,-.3,.2);
    const double dense[3][3]={{xx,xy,xz},{xy,yy,yz},{xz,yz,zz}};
    double expected=0.;
    for(int row=0;row<3;++row) for(int col=0;col<3;++col) expected+=q[row]*dense[row][col]*q[col];
    EXPECT_NEAR(berryphase_lcao::second_position_contraction(q,second),expected,2e-15);
}
