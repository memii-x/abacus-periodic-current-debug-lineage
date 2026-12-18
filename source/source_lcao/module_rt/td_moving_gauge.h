#ifndef TD_MOVING_GAUGE_H
#define TD_MOVING_GAUGE_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"

#include <complex>
#include <stdexcept>
#include <vector>

namespace module_rt
{

// Scratch belongs to one Verlet drift, with a constant half-step velocity.
// Two samples store the integral and its Cartesian ket gradient in bohr.
struct DriftInterval
{
    enum class Mode { Full, Exact, Linear, Hermite };
    struct Sample
    {
        double left[4];
        double right[4];
    };

    DriftInterval(const UnitCell& cell, int count);
    static double interpolate(double x, double start, double finish, double slope0, double slope1);
    bool prepare(const std::vector<int>& shape, std::size_t size, int substep);
    void evaluate(std::size_t index, const ModuleBase::Vector3<double>& delta, double* out);

    Mode mode = Mode::Full;
    int count = 1;
    int step = 0;
    std::vector<int> layout;
    std::vector<Sample> samples;
    std::vector<double> overlap;
};

class TD_MovingGauge
{
  public:
    TD_MovingGauge() = default;
    ~TD_MovingGauge();

    // Initialize the R-space derivative matrices D_R (x, y, z)
    // using the provided sR_template for consistent sparse atomic pair topology
    // D_{K,\mu\nu}(R) = <\phi_{\mu 0}|∂\phi_{\nu R}/∂\tau_K> where tau_K is the position of atom K
    template <typename T_sR>
    void init_DR(const hamilt::HContainer<T_sR>* sR_template,
                 const UnitCell* ucell,
                 const Parallel_Orbitals* paraV,
                 TwoCenterIntegrator* intor,
                 DriftInterval* interval, bool threaded);

    // Update the R-space matrix D_R (x, y, z)
    template <typename T_sR>
    void update_DR(const hamilt::HContainer<T_sR>* sR_template,
                   const UnitCell* ucell,
                   const Parallel_Orbitals* paraV,
                   TwoCenterIntegrator* intor);

    // Fourier transform D(R) to D(k)
    // Note: folding_HR performs an accumulation (+=) operation, need to ensure Dk matrices are zeroed before calling
    // D_{K,\mu\nu}(k) = \sum_R e^{ikR} D_{K,\mu\nu}(R)
    template <typename TK>
    void get_D_k(int K, const ModuleBase::Vector3<double>& kvec_d, TK* Dk_x, TK* Dk_y, TK* Dk_z, int hk_ld) const;

    // Calculate the moving spatial gauge matrix P_k and accumulate it to the input P_k matrix
    // Note: The unit is converted to Rydberg atomic units, and multiplied by 2 internally
    // P_{\mu\nu}(k) = -i \sum_K vel_K \cdot D_{K,\mu\nu}(k) where vel_K is the velocity of atom K
    template <typename TK>
    void get_P_k(const UnitCell* ucell, const ModuleBase::Vector3<double>& kvec_d, TK* P_k, int matrix_size, int hk_ld)
        const;

    // imaginary part of P(R) in Ry, before the common stage fold
    template <class T>
    void connection(const UnitCell& cell, hamilt::HContainer<T>& out) const
    {
        for (int a = 0; a < out.size_atom_pairs(); ++a)
        {
            const auto& pair = out.get_atom_pair(a);
            const int i = pair.get_atom_i();
            const int j = pair.get_atom_j();
            const auto& v = cell.atoms[cell.iat2it[j]].vel[cell.iat2ia[j]];
            for (int m = 0; m < pair.get_R_size(); ++m)
            {
                const auto image = pair.get_R_index(m);
                int index[3] = {image.x, image.y, image.z};
                const auto* x = DR_x_[j]->data(i, j, index);
                const auto* y = DR_y_[j]->data(i, j, index);
                const auto* z = DR_z_[j]->data(i, j, index);
                if (!x || !y || !z) { throw std::logic_error("Missing derivative block for moving basis"); }
                T* values = pair.get_pointer(m);
                for (int b = 0; b < pair.get_size(); ++b)
                {
                    values[b] = -2.0 * (v.x*x[b] + v.y*y[b] + v.z*z[b]);
                }
            }
        }
    }

  private:
    int nat_ = 0;

    std::vector<hamilt::HContainer<double>*> DR_x_;
    std::vector<hamilt::HContainer<double>*> DR_y_;
    std::vector<hamilt::HContainer<double>*> DR_z_;
};

} // namespace module_rt

#endif // TD_MOVING_GAUGE_H
