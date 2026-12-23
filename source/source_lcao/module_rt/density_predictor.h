#ifndef MODULE_RT_DENSITY_PREDICTOR_H
#define MODULE_RT_DENSITY_PREDICTOR_H

#include <memory>
#include <vector>

namespace module_rt
{
// Lifetime is one ion interval. All data are local to the fixed real-space layout.
class DensityPredictor
{
  public:
    static std::unique_ptr<DensityPredictor> request(bool compatible);
    static std::unique_ptr<DensityPredictor> request_auto(bool compatible, bool automatic);
    explicit DensityPredictor(bool predict);

    struct View
    {
        double* dmr;
        std::size_t elements;
        double* const* rho;
        int points;
    };

    void first_trial(const View& trial, double* const* initial, double scale, std::vector<double> occupation);
    void report(int step, bool used, const std::vector<double>& occupation) const;
    void accept(int step, const View& state);
    bool apply(int step, const View& guess) const;

  private:
    const bool predict_;
    double residual_[4] = {};
    std::vector<double> first_occupation_;
    int last_ = -1;
    int count_ = 0;
    std::vector<double> frames_[3];
};
} // namespace module_rt
#endif
