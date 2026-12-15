#ifndef MODULE_RT_RESIDENT_K_H
#define MODULE_RT_RESIDENT_K_H

#include <array>
#include <complex>
#include <vector>

namespace module_rt
{
// The full-zone solver holds this for one electronic interval. It owns all
// stored values. No references to trial providers, wavefunctions or MPI state.
class ResidentK
{
  public:
    using Scalar = std::complex<double>;
    using FieldPair = std::array<double, 6>;

    void enter(int step, int iteration, unsigned long long source, const FieldPair& fields);
    bool matches(const std::vector<int>& signature, double dt) const;
    void begin(std::vector<int> signature, double dt, bool hit, int basis, int bands,
               int nk, int width, int rank, int ranks);
    // Gathers are staged per owner. In a check, compare the independently
    // delivered inputs before using the same saved operands as the fast path.
    const Scalar* fixed(int global_k, const Scalar* full, bool checking);
    void seal() { ready_ = true; }
    bool ready() const { return ready_; }
    bool hit() const { return hit_; }

  private:
    int step_ = -1;
    int iteration_ = 0;
    unsigned long long source_ = 0;
    FieldPair fields_{};
    std::vector<int> signature_;
    double dt_ = 0;
    bool ready_ = false;
    bool hit_ = false;
    int square_ = 0;
    int columns_ = 0;
    std::vector<int> slots_;
    std::vector<Scalar> data_;
};
} // namespace module_rt
#endif
