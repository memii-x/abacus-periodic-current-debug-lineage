#include "pauli_grid.h"

#include "gint_info.h"
#include "phi_operator.h"
#include "source_base/timer.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <new>
#include <sstream>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleGint
{
namespace
{
using Bank = PauliGrid::Bank;

void report(const char* kind, std::size_t calls, std::size_t dispatched)
{
    std::ostringstream record;
    record << "RT_GRID " << kind << " pairs=" << calls << " dispatched=" << dispatched << '\n';
    std::cout << record.str();
}

int worker()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

void prepare_tile(const std::shared_ptr<BigGrid>& grid, const Bank& spatial,
                  PhiOperator& op, std::vector<double>& phi, PanelTile& tile)
{
    const int atoms = grid->get_atoms_num();
    if (!atoms)
    {
        return;
    }
    op.set_bgrid(grid);
    tile.rows = op.get_rows();
    tile.cols = op.get_cols();
    grid->set_mgrids_local_idx(tile.index);
    phi.resize(std::size_t(tile.rows) * tile.cols);
    op.set_phi(phi.data());
    int start = 0;
    for (int j = 0; j < atoms; ++j)
    {
        const auto* right = grid->get_atom(j);
        const int ja = right->get_iat();
        tile.atoms.push_back({start, right->get_nw()});
        start += right->get_nw();
        for (int i = 0; i < atoms; ++i)
        {
            const auto* left = grid->get_atom(i);
            const int ia = left->get_iat();
            const auto image = left->get_R() - right->get_R();
            const auto* block = spatial.find_matrix(ia, ja, image);
            if (!block)
            {
                continue;
            }
            const auto offset = static_cast<std::size_t>(block->get_pointer() - spatial.get_wrapper());
            const auto range = op.pair_range(i, j);
            const int rows = range.second - range.first + 1;
            // Density counts image pairs in grid order. The potential
            // reconstructs the opposite orientation in physical atom order.
            if (i == j)
            {
                tile.density.push_back({i, j, 0, tile.rows, offset});
            }
            if (rows <= 0)
            {
                continue;
            }
            const PanelPair pair{i, j, range.first, rows, offset};
            if (i < j)
            {
                tile.density.push_back(pair);
            }
            if (ia < ja || (ia == ja && i <= j))
            {
                tile.potential.push_back(pair);
            }
        }
    }
    PauliPanel::pack(tile, phi.data());
}
} // namespace

std::shared_ptr<const PauliGrid> PauliGrid::create(GintInfo& info)
{
    const char* request = std::getenv("ABACUS_RT_GRID");
    const std::string mode = request ? request : "";
    if (mode != "panel" && mode != "xsmm")
    {
        return {};
    }
    bool jit = false;
#ifdef ABACUS_GINT_XSMM
    jit = mode == "xsmm";
#endif
    std::shared_ptr<PauliGrid> plan(new PauliGrid(jit));
    ModuleBase::timer::start("PauliGrid", "create");
    const bool available = plan->prepare(info);
    ModuleBase::timer::end("PauliGrid", "create");
    if (!available)
    {
        return {};
    }
    std::size_t elements = 0;
    for (const auto& tile : plan->tiles_)
    {
        elements += tile.orbitals.size();
        plan->density_pairs_ += tile.density.size();
        plan->potential_pairs_ += tile.potential.size();
    }
    std::ostringstream record;
    record << "RT_GRID_PLAN mode=" << (jit ? "xsmm" : "panel")
              << " blocks=" << plan->tiles_.size() << " orbitals=" << elements
              << " nnr=" << plan->size_ << '\n';
    std::cout << record.str();
    return plan;
}

bool PauliGrid::describe(const Bank& spatial, const Bank& spin)
{
    size_ = spatial.get_nnr();
    if (spin.get_nnr() != 4 * size_)
    {
        return false;
    }
    for (int p = 0; p < spatial.size_atom_pairs(); ++p)
    {
        const auto& pair = spatial.get_atom_pair(p);
        const int i = pair.get_atom_i();
        const int j = pair.get_atom_j();
        const int ni = pair.get_row_size();
        const int nj = pair.get_col_size();
        for (int r = 0; r < pair.get_R_size(); ++r)
        {
            const auto image = pair.get_R_index(r);
            const auto at = static_cast<std::size_t>(pair.get_pointer(r) - spatial.get_wrapper());
            const auto* native = spin.find_matrix(i, j, image);
            if (!native || native->get_pointer() != spin.get_wrapper() + 4 * at
                || native->get_row_size() != 2 * ni || native->get_col_size() != 2 * nj)
            {
                return false;
            }
            if (i > j)
            {
                continue;
            }
            std::size_t reverse = size_;
            if (i == j)
            {
                if (image.x || image.y || image.z)
                {
                    const auto* opposite = pair.find_matrix(-image);
                    if (!opposite)
                    {
                        return false;
                    }
                    reverse = opposite->get_pointer() - spatial.get_wrapper();
                }
                else
                {
                    diagonals_.push_back({at, ni});
                }
            }
            blocks_.push_back({ni, nj, at, reverse});
        }
    }
    return true;
}

bool PauliGrid::prepare(GintInfo& info)
{
    const auto spatial = info.get_hr<double>();
    if (!describe(spatial, info.get_hr<double>(2)))
    {
        return false;
    }
    tiles_.resize(info.get_bgrids_num());
    int failed = 0;
#pragma omp parallel reduction(| : failed)
    {
        PhiOperator op;
        std::vector<double> phi;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < info.get_bgrids_num(); ++i)
        {
            try
            {
                prepare_tile(info.get_biggrids()[i], spatial, op, phi, tiles_[i]);
            }
            catch (const std::bad_alloc&)
            {
                failed = 1;
            }
        }
    }
    return !failed;
}

void PauliGrid::density(Bank& local, double** rho) const
{
    ModuleBase::timer::start("PauliGrid", "density");
    // Only the disposable gathered copy is modified, never the host DMR.
    for (const auto& block : diagonals_)
    {
        panel_diagonal(local.get_wrapper() + 4 * block.offset, block.orbitals);
    }
    std::size_t dispatched = 0;
#pragma omp parallel reduction(+ : dispatched)
    {
        PauliPanel panel;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
        {
            panel.density(tiles_[i], local.get_wrapper(), rho, jit_);
        }
        dispatched += panel.dispatched;
    }
    report("rho", density_pairs_, dispatched);
    ModuleBase::timer::end("PauliGrid", "density");
}

void PauliGrid::merge(const std::vector<std::vector<double>>& partial, std::vector<Bank>& parts) const
{
    // A thread accumulates each orientation only once. Same-atom images
    // need the transpose of the opposite image, but not at R=0.
#pragma omp parallel for schedule(static)
    for (int p = 0; p < static_cast<int>(blocks_.size()); ++p)
    {
        const auto& b = blocks_[p];
        double* target[] = {parts[0].get_wrapper(), parts[1].get_wrapper(),
                            parts[2].get_wrapper(), parts[3].get_wrapper()};
        panel_merge(partial, target, b.rows, b.cols, b.offset, b.reverse, size_);
    }
}

void PauliGrid::potential(const std::vector<const double*>& v, double dr3, std::vector<Bank>& parts) const
{
    ModuleBase::timer::start("PauliGrid", "potential");
    std::vector<std::vector<double>> partial;
    std::size_t dispatched = 0;
#pragma omp parallel reduction(+ : dispatched)
    {
#pragma omp single
        {
#ifdef _OPENMP
            partial.resize(omp_get_num_threads());
#else
            partial.resize(1);
#endif
        }
        auto& output = partial[worker()];
        output.resize(4 * size_);
        PauliPanel panel;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
        {
            panel.potential(tiles_[i], v.data(), dr3, output.data(), jit_);
        }
        dispatched += panel.dispatched;
    }
    report("vl", potential_pairs_, dispatched);
    merge(partial, parts);
    ModuleBase::timer::end("PauliGrid", "potential");
}
} // namespace ModuleGint
