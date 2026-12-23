#ifndef MODULE_GINT_PAULI_PANEL_H
#define MODULE_GINT_PAULI_PANEL_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace ModuleGint
{
// Compact workspace for the gradient of a 2s2p1d numerical orbital set.
struct SpdGradient
{
    double x;
    double y;
    double z;
    double radial[5];
    double angular[3];

    void prepare(double px, double py, double pz, double r,
                 const double* f, const double* df, double weight, double* phi);
    void add(const double* v, double& fx, double& fy, double& fz) const;
};

struct PanelAtom
{
    int start;
    int width;
};

struct PanelPair
{
    int left;
    int right;
    int first;
    int rows;
    std::size_t offset;
};

struct PanelTile
{
    int rows;
    int cols;
    std::vector<int> index;
    std::vector<double> orbitals;
    std::vector<PanelAtom> atoms;
    std::vector<PanelPair> density;
    std::vector<PanelPair> potential;
};

// Scratch for one worker. Matrix offsets refer to the current grid-owner
// layout, not the originating block-cyclic wavefunction layout.
struct PauliPanel
{
    struct KernelSlot
    {
        using KernelFn = void (*)();
        std::uint64_t key = 0;
        KernelFn fn = nullptr;
    };
    static constexpr std::size_t kernel_cache_size = 256;
    std::array<KernelSlot, kernel_cache_size> kernel_cache{};
    std::vector<double> product;
    std::size_t dispatched = 0;
    static void pack(PanelTile& tile, const double* phi);
    void density(const PanelTile& tile, const double* dm, double* const* rho, bool jit);
    void potential(const PanelTile& tile, const double* const* v, double dr3, double* target, bool jit);
};

// Full row-major scalar tiles. dm uses the packed 13/27 layout. Provide
// 16 * tile.cols scratch doubles. A false return leaves rho untouched.
bool panel_density_13(const PanelTile& tile, const double* dm, double* work, double* rho);

void panel_diagonal(double* block, int n);
// The target pointers start at the native block. Both offsets address the
// packed buffers in spatial elements. A missing reverse equals size.
void panel_merge_block(const std::vector<std::vector<double>>& partial, double* const* target,
                       int rows, int cols, std::size_t offset, std::size_t reverse, std::size_t size);
} // namespace ModuleGint
#endif
