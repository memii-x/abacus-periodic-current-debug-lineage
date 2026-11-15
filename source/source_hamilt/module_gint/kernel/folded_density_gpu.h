#ifndef MODULE_GINT_FOLDED_DENSITY_GPU_H
#define MODULE_GINT_FOLDED_DENSITY_GPU_H
#include <memory>

namespace ModuleGint
{
class GintInfo;
class GridGpuWorkspaces;
struct GridOrbitals;

class FoldedDensityGpu
{
public:
    FoldedDensityGpu(const GintInfo& info, GridGpuWorkspaces& workspaces);
    ~FoldedDensityGpu();
    void cal_gint(const GridOrbitals& orbitals, double* rho);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
}
#endif
