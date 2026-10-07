#ifndef MODULE_RT_FIXED_OCCUPIED_SET_H
#define MODULE_RT_FIXED_OCCUPIED_SET_H

#include <vector>

namespace module_rt
{
// Stores accepted initial weights, not a workflow switch. No weighted cutoff.
class FixedOccupiedSet
{
  public:
    bool ready() const;
    void reset();
    void capture(int k_count, int band_count, const double* weights);
    void validate(int k_count, int band_count, const double* weights) const;
    const std::vector<std::vector<int>>& bands() const;
    const std::vector<std::vector<double>>& positive_weights() const;

  private:
    int k_count_ = 0;
    int band_count_ = 0;
    std::vector<double> weights_;
    std::vector<std::vector<int>> bands_;
    std::vector<std::vector<double>> positive_weights_;
};
}
#endif
