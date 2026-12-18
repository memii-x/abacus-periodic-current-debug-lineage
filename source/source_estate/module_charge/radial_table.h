#ifndef MODULE_CHARGE_RADIAL_TABLE_H
#define MODULE_CHARGE_RADIAL_TABLE_H
#include "source_base/spatial_kernel_scope.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <utility>
#include <vector>

namespace module_charge
{
namespace radial
{
// Each path keeps the original zero-shell rule, normalization and floating
// point evaluation order. No interpolation, phase or atomic position here.
enum class Path { Atomic, Core, ForceCC, ForceSCC };

struct Input
{
    int species;
    int mesh;
    const double* r;
    const double* rab;
    const double* density;
    bool numeric;
    int shells;
    const double* gg;
    double scale; // tpiba for Atomic/ForceSCC, tpiba2 for Core/ForceCC
    double omega;
};

template <typename Basis>
inline bool requested(const Basis& basis)
{
    const char* option = std::getenv("ABACUS_RT_RADIAL");
    return ModuleBase::SpatialKernelScope::use(option, "species")
           && basis.get_device() == "cpu" && basis.get_precision() == "double";
}

class Table
{
    using Vector = std::vector<double>;
    struct Entry
    {
        Vector radii;
        Vector weights;
        Vector values;
        Vector result;
        bool numeric = false;
    };

    static bool same(const Vector& stored, const double* data, int count)
    {
        return stored.size() == static_cast<std::size_t>(count)
               && std::memcmp(stored.data(), data, sizeof(double) * count) == 0;
    }

    bool same_grid(const Input& in) const
    {
        return std::memcmp(&scale_, &in.scale, sizeof(double)) == 0
               && std::memcmp(&omega_, &in.omega, sizeof(double)) == 0
               && same(shells_, in.gg, in.shells);
    }

  public:
    const Vector* find(const Input& in) const
    {
        if (static_cast<std::size_t>(in.species) >= rows_.size() || !same_grid(in)) { return nullptr; }
        const Entry& e = rows_[in.species];
        if (e.numeric != in.numeric || !same(e.radii, in.r, in.mesh)
            || !same(e.weights, in.rab, in.mesh) || !same(e.values, in.density, in.mesh))
        {
            return nullptr;
        }
        return &e.result;
    }

    void save(const Input& in, const double* result)
    {
        // Allocation failure can cost a hit, but cannot publish a partial key.
        try
        {
            if (!same_grid(in))
            {
                rows_.clear();
                shells_.assign(in.gg, in.gg + in.shells);
                scale_ = in.scale;
                omega_ = in.omega;
            }
            Entry e;
            e.numeric = in.numeric;
            e.radii.assign(in.r, in.r + in.mesh);
            e.weights.assign(in.rab, in.rab + in.mesh);
            e.values.assign(in.density, in.density + in.mesh);
            e.result.assign(result, result + in.shells);
            const auto count = static_cast<std::size_t>(in.species) + 1;
            if (rows_.size() < count) { rows_.resize(count); }
            rows_[in.species] = std::move(e);
        }
        catch (const std::bad_alloc&)
        {
            rows_.clear();
        }
    }

  private:
    double scale_ = 0.0;
    double omega_ = 0.0;
    Vector shells_;
    std::vector<Entry> rows_;
};

inline void restore(std::vector<double>& out, const std::vector<double>& values) { out = values; }
inline void restore(double* out, const std::vector<double>& values) { std::copy(values.begin(), values.end(), out); }
inline const double* data_of(const std::vector<double>& out) { return out.data(); }
inline const double* data_of(const double* out) { return out; }

template <Path path>
inline Table& tables()
{
    // One independent table per calling thread and numerical kernel.
    static thread_local Table cache;
    return cache;
}

template <Path path, typename Output, typename Calculate>
inline void evaluate(bool enabled, const Input& in, Output& out, const Calculate& calculate)
{
    if (!enabled || in.shells <= 0 || in.mesh <= 0 || in.species < 0)
    {
        calculate();
        return;
    }
    const char* option = std::getenv("ABACUS_RT_RADIAL_TRACE");
    const bool trace = option && std::strcmp(option, "1") == 0;
    using Clock = std::chrono::steady_clock;
    Clock::time_point start;
    if (trace) { start = Clock::now(); }
    Table& cache = tables<path>();
    const auto* previous = cache.find(in);
    if (previous)
    {
        restore(out, *previous);
    }
    else
    {
        calculate();
        cache.save(in, data_of(out));
    }
    if (trace)
    {
        const double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
        const char* names[] = {"atomic", "core", "cc", "scc"};
        std::fprintf(stderr, "RT_RADIAL kind=%s species=%d shells=%d hit=%d seconds=%.9f\n",
                     names[static_cast<int>(path)], in.species, in.shells, int(previous != nullptr), elapsed);
    }
}
} // namespace radial
} // namespace module_charge

#endif
