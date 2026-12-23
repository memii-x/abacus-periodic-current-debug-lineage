#ifndef MODULE_GINT_PAULI_GRID_H
#define MODULE_GINT_PAULI_GRID_H

#include "pauli_panel.h"
#include <memory>

namespace hamilt { template<class T> class HContainer; }
namespace ModuleBase { class matrix; }

namespace ModuleGint
{
class GintInfo;
struct PointProducts;
struct MaterialProducts;
void accumulate_force_window(const MaterialProducts& products, int width, int pitch, int rows,
                             const double* dm, const double* weighted_phi, double* result);
void accumulate_points(const PointProducts& ops, int left, int right, const PanelPair& pair,
                       const double* phi, const double* dm, double* y);

// A geometry owns its orbital panels and relative matrix offsets.
// Densities and potentials are supplied anew on each call.
class PauliGrid
{
  public:
    using Bank = hamilt::HContainer<double>;

    static std::shared_ptr<const PauliGrid> create(GintInfo& info, bool automatic);
    // A scalar geometry uses the same panel owner but row-major spatial orbitals.
    static std::shared_ptr<const PauliGrid> create_scalar(GintInfo& info, const Bank& bank, bool automatic);
    bool scalar_density(const Bank& dm, double* rho) const;
    bool scalar_force(GintInfo& info, const Bank& dm, const double* vl, double dr3,
                      ModuleBase::matrix& force) const;
    bool scalar_potential(const double* vl, double dr3, Bank& hr) const;
    void density(Bank& local, double** rho) const;
    void potential(const std::vector<const double*>& v, double dr3, std::vector<Bank>& parts) const;

  private:
    struct Block
    {
        int rows;
        int cols;
        std::size_t offset;
        std::size_t reverse;
    };
    struct Diagonal
    {
        std::size_t offset;
        int orbitals;
    };

    explicit PauliGrid(bool jit) : jit_(jit) {}
    bool prepare(GintInfo& info);
    bool describe(const Bank& spatial, const Bank& spin);
    void merge(const std::vector<std::vector<double>>& partial, std::vector<Bank>& parts) const;
    PauliGrid(bool jit, bool variable) : jit_(jit), variable_(variable) {}
    const bool jit_;
    const bool variable_ = false;
    bool extended_ = false;
    const PointProducts* points_ = nullptr;
    std::shared_ptr<const MaterialProducts> products_;
    std::vector<std::size_t> potential_offsets_;
    std::size_t potential_span_ = 0;
    std::size_t size_ = 0;
    std::size_t density_pairs_ = 0;
    std::size_t potential_pairs_ = 0;
    std::vector<PanelTile> tiles_;
    std::vector<Block> blocks_;
    std::vector<Diagonal> diagonals_;
    mutable std::vector<std::vector<double>> partial_workspace_;
};
}
#endif
