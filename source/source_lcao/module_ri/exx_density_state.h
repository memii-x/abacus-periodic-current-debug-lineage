#ifndef EXX_DENSITY_STATE_H
#define EXX_DENSITY_STATE_H

#include "source_base/vector3.h"

#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector>

// A density carries its own coefficient-frame label. It must not obtain this
// label from the currently requested Hamiltonian's propagation phase.
struct ExxDensityFrame
{
    bool hybrid = false;
    ModuleBase::Vector3<double> source_A_ha;
    int electronic_step = -1;
};

// A source-frame adapter returns full-order, full-weight DMK before RI mixing.
// The supplied frame belongs to the density, never to the requested Hamiltonian.
template <typename T>
using ExxDensityRestorer = std::function<std::vector<std::vector<T>>(
    const std::vector<std::vector<T>>&, const ExxDensityFrame&)>;

template <typename T>
class ExxDensitySnapshot
{
  public:
    void capture(const std::vector<std::vector<T>>& dmk, const ExxDensityFrame& frame)
    {
        if (!frame.hybrid || frame.electronic_step < 0 || dmk.empty())
        {
            throw std::invalid_argument("Invalid accepted RT EXX density snapshot");
        }
        if (frame.electronic_step < frame_.electronic_step)
        {
            throw std::invalid_argument("RT EXX density snapshot moved backwards in time");
        }
        for (int idir = 0; idir < 3; ++idir)
        {
            if (!std::isfinite(frame.source_A_ha[idir]))
            {
                throw std::invalid_argument("Nonfinite source frame in RT EXX density snapshot");
            }
        }
        // vector copies are deep; no DensityMatrix or LibRI storage is borrowed.
        auto copy = dmk;
        dmk_.swap(copy);
        frame_ = frame;
    }

    bool ready() const { return frame_.electronic_step >= 0; }
    const ExxDensityFrame& frame() const { return frame_; }
    const std::vector<std::vector<T>>& dmk() const { return dmk_; }

  private:
    ExxDensityFrame frame_;
    std::vector<std::vector<T>> dmk_;
};

#endif
