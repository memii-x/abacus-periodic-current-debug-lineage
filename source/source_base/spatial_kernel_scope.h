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
    explicit SpatialKernelScope(bool enable) : previous_(current())
    {
        current() = enable;
    }
    ~SpatialKernelScope() { current() = previous_; }
    SpatialKernelScope(const SpatialKernelScope&) = delete;
    SpatialKernelScope& operator=(const SpatialKernelScope&) = delete;

    static bool enabled() { return current(); }

    static bool use(const char* option, const char* name)
    {
        return option ? std::strcmp(option, name) == 0 : current();
    }

    // Compare packed work with an equivalent number of full AO matrices.
    // Divide first so the decision does not depend on a large size product.
    static bool covers(std::size_t elements, int orbitals, int copies)
    {
        return orbitals > 0 && copies > 0 && elements / orbitals / orbitals >= std::size_t(copies);
    }

  private:
    static bool& current()
    {
        static thread_local bool enabled = false;
        return enabled;
    }
    const bool previous_;
};
} // namespace ModuleBase
#endif
