#ifndef MODULE_GINT_PANEL_RESPONSE_H
#define MODULE_GINT_PANEL_RESPONSE_H

#include "periodic_trial.h"
#include <cstddef>
#include <vector>

namespace ModuleGint
{
class PauliGrid;

// Private to one electronic step. A predictor may only suggest the next
// input to the true SCF map. Its output is never eligible for acceptance.
struct PanelResponse
{
    struct Mask
    {
        std::vector<double> norms;
        double threshold = 0.0;

        bool omit(int i, int j) const
        {
            return norms[i] * norms[j] < threshold;
        }
    };
    struct Reference
    {
        std::vector<double> input;
        std::vector<double> output;

        void capture(const double* in, std::size_t n, const double* out, std::size_t m)
        {
            input.assign(in, in + n);
            output.assign(out, out + m);
        }

        void finish(const double* out)
        {
            for (std::size_t j = 0; j < output.size(); ++j) { output[j] = out[j] - output[j]; }
        }

        void difference(const double* in, std::vector<double>& work) const
        {
            work.resize(input.size());
            for (std::size_t j = 0; j < input.size(); ++j) { work[j] = in[j] - input[j]; }
        }

        void add(double* out) const
        {
            for (std::size_t j = 0; j < output.size(); ++j) { out[j] += output[j]; }
        }
    };

    static PanelResponse*& active()
    {
        static thread_local PanelResponse* current = nullptr;
        return current;
    }

    struct Scope
    {
        explicit Scope(PanelResponse* now) : prior(active()) { active() = now; }
        ~Scope() { active() = prior; }
        Scope(const Scope&) = delete;
        Scope& operator=(const Scope&) = delete;
      private:
        PanelResponse* prior;
    };

    // Only the solver can opt in after matching the native FFT slab
    // to the current geometry on every process in the pool.
    bool native_slab = false;
    bool sampled = false;
    bool mapped = false;
    PeriodicTrial mesh;
    std::vector<unsigned char> selected;
    std::vector<PanelTile> compact;
    // Only residual products use these columns. The full grid and
    // both input and output references remain in double precision.
    std::vector<std::vector<float>> sampled_orbitals;
    bool predict = false;
    bool residual_products = false;
    bool narrow() const { return residual_products && predict && sampled; }
    const PanelTile& trial_tile(const PanelTile& full, int i) const
    {
        return mesh.refreshing() ? full : compact[i];
    }
    int density_calls = 0;
    int potential_calls = 0;
    double ratio = 0.0;
    const PauliGrid* geometry = nullptr;
    std::vector<Mask> masks;
    Reference density;
    Reference potential;
    std::vector<double> work;
    std::size_t skipped = 0;
    std::size_t possible = 0;

    // Finish each sequence of compact predictions with a full evaluation.
    // A full-grid residual trial may refresh the reference at iteration 3.
    static bool use_increment(int iteration, int limit, bool sequence)
    {
        if (iteration < 2 || iteration > 4 || iteration >= limit) { return false; }
        return sequence || iteration != 3;
    }

    void begin(bool proposal)
    {
        density_calls = 0;
        potential_calls = 0;
        predict = proposal;
    }

    bool complete() const { return (!sampled || (mapped && !compact.empty())) && geometry && potential_calls == 1 && density_calls == 1; }

    // If a scratch allocation misses, an interpolated delta cannot be
    // used as an absolute input to the ordinary grid kernel. Reuse this
    // rank's full anchor with zero increment. No call is counted, so the
    // next collective vote returns all ranks to the complete map.
    bool use_anchor() const { return predict && sampled && mapped && geometry; }

    const Mask* mask(std::size_t tile) const
    {
        return predict ? &masks[tile] : nullptr;
    }
};
} // namespace ModuleGint
#endif
