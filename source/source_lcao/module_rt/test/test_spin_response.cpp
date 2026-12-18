#include "../density_secants.h"
#include "source_estate/module_charge/direct_density.h"
#include <cassert>
#include <cmath>
#include <vector>

namespace
{
struct Density
{
    int nrxx = 2;
    int nspin = 2;
    double up[2] = {2.0, 1.0};
    double down[2] = {1.0, 2.0};
    double* rho[2] = {up, down};
    double saved[2][2] = {};
    void save_rho_before_sum_band()
    {
        for (int s = 0; s < 2; ++s) { std::copy_n(rho[s], nrxx, saved[s]); }
    }
};

struct Mixer
{
    int calls = 0;
    void mix_rho(Density* density)
    {
        ++calls;
        // On retirement the mixer sees the new output and the last raw
        // density. The rejected proposal never modifies either array.
        assert(density->up[0] == 2.2);
        assert(density->saved[0][0] == 2.1);
        assert(density->saved[1][1] == 2.1);
    }
};
} // namespace

int main()
{
    module_rt::DensitySecants model;
    std::vector<double> correction;
    using Update = module_charge::DirectDensity;
    Update trial(correction, Update::Progress::Contracting);
    Density d;
    Mixer mixer;
    const double input[] = {1.5, 1.5};
    const double* x[] = {input, input};
    model.begin(1, 4, 4, false);
    model.observe_spin(x, d.rho, 2, true, correction);
    assert(correction.empty());
    trial.update(d, mixer, 1.0);
    const double* last[] = {d.saved[0], d.saved[1]};
    d.up[0] = d.down[1] = 2.1;
    d.up[1] = d.down[0] = 0.9;
    model.observe_spin(last, d.rho, 2, true, correction);
    assert(correction.size() == 4);
    assert(std::abs(correction[0] - 0.025) < 1.e-12);
    for (int s = 0; s < 2; ++s)
    {
        assert(std::abs(correction[2*s] + correction[2*s+1]) < 1.e-14);
    }
    trial.update(d, mixer, 0.2);
    assert(std::abs(d.up[0] - 2.125) < 1.e-12);
    assert(std::abs(d.down[1] - 2.125) < 1.e-12);
    assert(mixer.calls == 0);
    d.up[0] = 2.2;
    trial.update(d, mixer, 0.21);
    assert(trial.fallback() && mixer.calls == 1);
    trial.update(d, mixer, 0.01);
    assert(mixer.calls == 2);
    model.begin(2, 4, 4, false);
    model.observe_spin(x, d.rho, 2, true, correction);
    assert(correction.empty() && model.rank() == 0);
    // A net change in signed spin components must survive charge projection.
    double first[4][2] = {{2.,2.},{0.,0.},{0.,0.},{0.,0.}};
    double second[4][2] = {{2.1,1.9},{0.1,0.1},{-0.1,-0.1},{0.1,0.1}};
    double third[4][2] = {{2.12,1.88},{0.12,0.12},{-0.12,-0.12},{0.12,0.12}};
    const double* a[] = {first[0],first[1],first[2],first[3]};
    const double* b[] = {second[0],second[1],second[2],second[3]};
    const double* c[] = {third[0],third[1],third[2],third[3]};
    model.begin(3, 8, 4, false);
    model.observe_spin(a, b, 4, true, correction);
    assert(correction.empty());
    model.observe_spin(b, c, 4, true, correction);
    assert(correction.size() == 8);
    assert(std::abs(correction[0] + correction[1]) < 1.e-14);
    assert(std::abs(correction[2] - 0.005) < 1.e-14);
    assert(std::abs(correction[4] + 0.005) < 1.e-14);
    assert(std::abs(correction[6] - 0.005) < 1.e-14);
    return 0;
}
