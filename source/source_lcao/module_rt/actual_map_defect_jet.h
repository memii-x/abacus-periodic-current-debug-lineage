#ifndef MODULE_RT_ACTUAL_MAP_DEFECT_JET_H
#define MODULE_RT_ACTUAL_MAP_DEFECT_JET_H

#include <array>
#include <complex>
#include <vector>

namespace module_rt
{
struct ActualMapJet
{
    // True-midpoint TIME derivatives, not Taylor coefficients: R, Rdot,
    // Rddot, R''' and F, Fdot, Fddot. Same time unit throughout.
    std::array<std::vector<std::complex<double>>, 4> root_derivatives;
    std::array<std::vector<std::complex<double>>, 3> physical_derivatives;
    std::vector<std::complex<double>> inverse_root;
    std::vector<std::complex<double>> coefficient_generator;
    // L_s(h)=L_0+h^2 L_2+O(h^4); this is L_2, NOT L''.
    std::vector<std::complex<double>> stage_quadratic_coefficient;
};

struct ActualMapJetDefect
{
    std::vector<std::complex<double>> defect;
    std::vector<std::complex<double>> raw_cubic_coefficient;
    double zeroth_residual = 0.0;
    double first_residual = 0.0;
    double second_residual = 0.0;
};

// Pure exploratory dense reference. K=M3-(F^3/6+Fddot/24-[F,Fdot]/12).
// Checks R positivity/Hermitian jets, inverse pair, anti-Hermitian F jets
// and M0=I, M1=F, M2=F^2/2. K itself is NOT forced anti-Hermitian.
// Does not infer derivative provenance, physical SCF response or history.
ActualMapJetDefect actual_map_defect_jet(int basis_size, const ActualMapJet& jet, double tolerance);
}

#endif
