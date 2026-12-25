#ifndef ABACUS_HG_FFT_IT_H
#define ABACUS_HG_FFT_IT_H
#include <complex>
#include <functional>
#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

namespace hg_fft
{
using Z = std::complex<double>;
using Strings = std::vector<std::vector<int>>;
struct Direction
{
    Strings lines;
    double projected_length;
    std::vector<double> ao_centers; // fractional coordinates along this FFT axis
};
enum class Start
{
    scf,
    direct,
    zero_it,
    scf_only,
    reuse_zero,
    zero_charge
};
enum class Restart
{
    none,
    charge,
    wavefunction
};
struct Options
{
    bool enabled = false;
    double field_va = 0.;
    double tolerance = 0.;
    double step = 0.;
    int limit = 0;
    Start start = Start::scf;
    Restart restart = Restart::none;
    std::string zero_directory;
    std::string system_key;
    std::vector<double> fft_centers;
    bool cold() const { return start == Start::direct || start == Start::zero_it || start == Start::zero_charge; }
    bool skips_scf() const { return cold() || start == Start::reuse_zero; }
};
// One optional file per calculation. All ranks receive the same settings.
Options options(const std::string &init_chg, const std::string &init_wfc);

// Column-major global-address buffers, filled only at locally owned entries.
// Pull returns H (Ry), S and the complete stored orbital block.
using Pull = std::function<void(int, Z *, Z *, Z *)>;
using Push = std::function<void(int, const Z *, const double *)>;
using UpdateDensity = std::function<double()>;

void seed_orbitals(
    int n,
    int bands,
    int nk,
    const Pull &,
    const Push &,
    bool reuse);
void finalize_orbitals(
    int n,
    int bands,
    const std::vector<int> &occupied_per_k,
    const Pull &,
    const Push &,
    bool canonicalize_occ);
struct SweepResult
{
    double residual;
    double orthogonality;
};

struct GradientInfo
{
    double residual = 0.0;
    double slope = 0.0;
    double band_energy = 0.0;
    double step_norm = 0.0;
};

class Sweep
{
  public:
    Sweep(
        const Options &,
        int n,
        int occupied,
        int bands,
        const Strings &,
        double projected_length,
        double field,
        const std::vector<Direction> &,
        std::ostream &);
    ~Sweep();
    void set_step(double step);
    SweepResult step(const Pull &, const Push &, bool update);
    GradientInfo evaluate_gradient(const Pull &, const std::vector<double> &weights, std::vector<double> &ekb_out);
    void commit_initial();
    bool try_propose(double step_size, const Push &, double &max_ortho);
    void commit_accepted_lbfgs(
        const std::vector<double> &weights,
        double &s_dot_s,
        double &s_dot_y,
        double &y_dot_y,
        double &y_dot_my);
    void push_lbfgs_pair(int max_history);
    void lbfgs_clear();
    void lbfgs_init_q();
    double lbfgs_dot_s_q(int idx, const std::vector<double> &weights) const;
    double lbfgs_dot_y_q(int idx, const std::vector<double> &weights) const;
    void lbfgs_axpy_q_y(int idx, double coeff);
    void lbfgs_axpy_q_s(int idx, double coeff);
    void lbfgs_apply_precond(double gamma);
    void lbfgs_finalize_p(
        const std::vector<double> &weights,
        double &slope,
        double &step_norm,
        double &r_norm2,
        double &p_norm2);
    void lbfgs_use_steepest(const std::vector<double> &weights, double &slope, double &step_norm);
    void restore_accepted();

  private:
    struct Data;
    std::unique_ptr<Data> data_;
};

void relax(
    const Options &opt,
    int n,
    int occupied,
    int bands,
    const Strings &strings,
    double az_bohr,
    double field_ry_bohr,
    double density_tol,
    const Pull &pull,
    const Push &push,
    const UpdateDensity &update_density,
    std::ostream &log,
    const std::vector<Direction> &other,
    bool recertify);
} // namespace hg_fft
#endif
