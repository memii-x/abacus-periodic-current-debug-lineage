#ifndef MODULE_BASE_SPATIAL_KERNEL_SCOPE_H
#define MODULE_BASE_SPATIAL_KERNEL_SCOPE_H

#include <cstddef>
#include <cstring>

namespace ModuleBase
{
// The driver chooses kernel defaults before opening a worker team.
// Only the calling thread sees this lifetime. No INPUT or geometry is stored.
class SpatialKernelScope
{
  public:
    enum class Family { Off, Ordinary, FixedScalar, Spinor };

    explicit SpatialKernelScope(bool enable)
        : SpatialKernelScope(enable ? Family::Ordinary : Family::Off)
    {
    }

    explicit SpatialKernelScope(Family family) : previous_(current())
    {
        current() = family;
    }
    ~SpatialKernelScope() { current() = previous_; }
    SpatialKernelScope(const SpatialKernelScope&) = delete;
    SpatialKernelScope& operator=(const SpatialKernelScope&) = delete;

    static bool enabled() { return current() == Family::Ordinary; }

    // Fixed-frame kernels consume restored densities and accepted operators.
    // They must not inherit full-zone defaults (or vice versa).
    static bool fixed() { return current() == Family::FixedScalar; }
    static bool spinor() { return current() == Family::Spinor; }

    static bool use_fixed(const char* option, const char* name)
    {
        return option ? std::strcmp(option, name) == 0 : fixed();
    }

    static bool use(const char* option, const char* name)
    {
        return option ? std::strcmp(option, name) == 0 : enabled();
    }

    // Compare packed work with an equivalent number of full AO matrices.
    // Divide first so the decision does not depend on a large size product.
    static bool covers(std::size_t elements, int orbitals, int copies)
    {
        return orbitals > 0 && copies > 0 && elements / orbitals / orbitals >= std::size_t(copies);
    }

  private:
    static Family& current()
    {
        static thread_local Family enabled = Family::Off;
        return enabled;
    }
    const Family previous_;
};
} // namespace ModuleBase
#endif
