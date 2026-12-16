#ifndef MODULE_XC_PBE_POINT_H
#define MODULE_XC_PBE_POINT_H

#include "source_base/constants.h"
#include <cmath>

namespace ModuleXC
{
namespace PBE
{
// The local and gradient terms can share rho^(1/3) and the PW
// correlation. The two gradient terms also share the gradient norm.
inline void exchange(double rho, double root, double agrho, int iflag,
                     double& sx, double& v1x, double& v2x)
{
    // PBE exchange (without Slater exchange):
    // iflag=0  J.P.Perdew, K.Burke, M.Ernzerhof, PRL 77, 3865 (1996)
    // iflag=1  "revised' PBE: Y. Zhang et al., PRL 80, 890 (1998)

    // input: charge and squared gradient
    // output: energy
    // output: potential
    // (3*pi2*|rho|)^(1/3)
    // |grho|
    // |grho|/(2*kf*|rho|)
    // s^2
    // n*ds/dn
    // n*ds/d(gn)
    // exchange energy LDA part
    // exchange energy gradient part

    // numerical coefficients (NB: c2=(3 pi^2)^(1/3) )
    const double third = 1.0 / 3.0;
    const double c1 = 0.750 / ModuleBase::PI;
    const double c2 = 3.0936677262801360;
    const double c5 = 4.0 * third;
    // parameters of the functional
    double k[3] = { 0.8040, 1.24500, 0.8040 };
    const double mu[3] = {0.2195149727645171, 0.2195149727645171, 0.12345679012345679} ;//modified by zhengdy, to ensure the same parameters with another dft code.

    const double kf = c2 * root;
    const double dsg = 0.50 / kf;
    const double s1 = agrho * dsg / rho;
    const double s2 = s1 * s1;
    const double ds = - c5 * s1;

    // Energy
    const double f1 = s2 * mu[iflag] / k [iflag];
    const double f2 = 1.0 + f1;
    const double f3 = k [iflag] / f2;
    const double fx = k [iflag] - f3;
    const double exunif = - c1 * kf;
    sx = exunif * fx;

    // Potential
    const double dxunif = exunif * third;
    const double dfx1 = f2 * f2;
    const double dfx = 2.0 * mu[iflag] * s1 / dfx1;

    v1x = sx + dxunif * fx + exunif * dfx * ds;
    v2x = exunif * dfx * dsg / agrho;
    sx = sx * rho;

}

inline void correlation(double rho, double rs, double agrho, int iflag, double ec, double vc,
                        double& sc, double& v1c, double& v2c)
{
    const double ga = 0.0310906908696548950;
    const double be[2] = {0.06672455060314922, 0.046};

    const double xkf = 1.9191582926775130;
    const double xks = 1.1283791670955130;

    const double kf = xkf / rs;
    const double ks = xks * sqrt(kf);
    const double t = agrho / (2.0 * ks * rho);
    const double expe = exp(- ec / ga);
    const double af = be[iflag] / ga * (1.0 / (expe - 1.0));
    const double bf = expe * (vc - ec);
    const double y = af * t * t;
    const double xy = (1.0 + y) / (1.0 + y + y * y);

    const double x = 1.0 + y + y * y;
    const double qy = y * y * (2.0 + y) / (x * x);
    const double s1 = 1.0 + be[iflag] / ga * t * t * xy;
    const double h0 = ga * log(s1);
    const double dh0 = be[iflag] * t * t / s1 * (- 7.0 / 3.0 * xy - qy * (af * bf /be[iflag] - 7.0 / 3.0));
    const double ddh0 = be[iflag] / (2.0 * ks * ks * rho) * (xy - qy) / s1;

    sc = rho * h0;
    v1c = h0 + dh0;
    v2c = ddh0;

}
} // namespace PBE
} // namespace ModuleXC
#endif
