#include "source_lcao/module_rt/accepted.h"
#include "source_lcao/module_rt/dual.h"
#include "fstream"
#include "pauli_grid.h"

#include "gint_info.h"
#include "phi_operator.h"
#include "source_base/timer.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <new>
#include <sstream>
#include <string>
#include <unordered_map>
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
    if (std::getenv("ABACUS_RT_GRID_TRACE") == nullptr)
    {
        return;
    }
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

// Map private big grids to a fixed physical z slab, independent of the MPI cut.
void identify_tiles(spatial_probe::Dual& trial, const std::vector<PanelTile>& tiles)
{
    if (trial.current || (trial.geometry && trial.geometry == tiles.data()))
    {
        return;
    }
    trial.global.clear();
    const auto cell = BigGrid::get_unitcell_info();
    const auto local = BigGrid::get_localcell_info();
    const auto panel = BigGrid::get_bgrid_info();
    if (!cell || !local || !panel || cell->get_nbx() <= 0 || cell->get_nby() <= 0
        || cell->get_nbz() <= 0 || panel->get_nmx() != 5
        || panel->get_nmy() != 5 || panel->get_nmz() != 5)
    {
        return;
    }
    trial.layers = cell->get_nbz();
    const long long columns = 1LL * cell->get_nbx() * cell->get_nby();
    if (columns > std::numeric_limits<int>::max() / trial.layers) { return; }
    trial.global_tiles = static_cast<int>(columns) * trial.layers;
    for (int i = 0; i < static_cast<int>(tiles.size()); ++i)
    {
        if (tiles[i].rows != 125 || tiles[i].index.size() != 125)
        {
            trial.global.clear();
            return;
        }
        const int global = local->get_bgrid_global_idx_1D(i);
        if (global < 0 || global >= trial.global_tiles)
        {
            trial.global.clear();
            return;
        }
        trial.global.push_back(global);
    }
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

std::shared_ptr<const PauliGrid> PauliGrid::create(GintInfo& info, bool automatic)
{
    const char* request = std::getenv("ABACUS_RT_GRID");
    if (automatic && !request) { request = "xsmm"; }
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
              << " nnr=" << plan->size_ << " partial_nnr=" << plan->potential_span_ << '\n';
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
    if (failed) { return false; }

    // Potential accumulation writes one orientation of different atoms.
    // Pack those destinations once per geometry. Density reads retain
    // their original native offsets, including the opposite orientation.
    std::unordered_map<std::size_t, std::size_t> packed;
    try
    {
        packed.reserve(blocks_.size());
        for (const auto& block : blocks_)
        {
            packed.emplace(block.offset, potential_span_);
            potential_span_ += std::size_t(block.rows) * block.cols;
        }
        potential_offsets_.reserve(2 * blocks_.size());
        for (const auto& block : blocks_)
        {
            potential_offsets_.push_back(packed.at(block.offset));
            const auto opposite = block.reverse == size_ ? potential_span_ : packed.at(block.reverse);
            potential_offsets_.push_back(opposite);
        }
    }
    catch (const std::bad_alloc&)
    {
        return false;
    }
    for (auto& tile : tiles_)
    {
        for (auto& pair : tile.potential)
        {
            pair.offset = packed.at(pair.offset);
        }
    }
    return true;
}

void PauliGrid::density(Bank& local, double** rho) const
{
    ModuleBase::timer::start("PauliGrid", "density");
    ac::OperatorScope::record_pauli_call();
    // Only the disposable gathered copy is modified, never the host DMR.
    for (const auto& block : diagonals_)
    {
        panel_diagonal(local.get_wrapper() + 4 * block.offset, block.orbitals);
    }

    auto* sample = ac::OperatorScope::sample();
    const bool capture = sample && sample->capture;
    const bool active = sample && sample->active;
    const int n = sample ? sample->n : 0;
    auto* ptr=local.get_wrapper();
    if(capture) {
        identify_tiles(*sample, tiles_);
        sample->remember(tiles_);++sample->d;
        sample->dm.assign(ptr,ptr+4*size_);
        for(int s=0;s<4;s++)for(int j=0;j<n;j++)sample->rho[s*n+j]=-rho[s][j];
    }
    if(active){
        sample->remember(tiles_);++sample->cd;
        for(std::size_t j=0;j<4*size_;++j)ptr[j]-=sample->dm[j];
        std::fill(sample->work.begin(),sample->work.end(),0.);
    }
    double* dst[4] = {};
    if (active)
    {
        for (int spin = 0; spin < 4; ++spin) { dst[spin] = sample->work.data() + spin * n; }
    }
    std::size_t dispatched = 0;
#pragma omp parallel reduction(+ : dispatched)
    {
        PauliPanel panel;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
        {
            const auto& tile = active ? sample->select(tiles_[i], i) : tiles_[i];
            panel.density(tile, ptr, active ? dst : rho, jit_);
            if(active)sample->lift(tiles_[i],i);
        }
        dispatched += panel.dispatched;
    }

    if(capture)for(int s=0;s<4;s++)for(int i=0;i<n;i++)sample->rho[s*n+i]+=rho[s][i];
    if(active)for(int s=0;s<4;s++)for(int i=0;i<n;i++)rho[s][i]+=sample->rho[s*n+i]+sample->work[s*n+i];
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
        double* target[] = {parts[0].get_wrapper() + b.offset, parts[1].get_wrapper() + b.offset,
                            parts[2].get_wrapper() + b.offset, parts[3].get_wrapper() + b.offset};
        panel_merge_block(partial, target, b.rows, b.cols,
                          potential_offsets_[2 * p], potential_offsets_[2 * p + 1], potential_span_);
    }
}

void PauliGrid::potential(const std::vector<const double*>& v, double dr3, std::vector<Bank>& parts) const
{
    ModuleBase::timer::start("PauliGrid", "potential");
    ac::OperatorScope::record_pauli_call();

    auto* sample = ac::OperatorScope::sample();
    const bool capture = sample && sample->capture;
    const bool active = sample && sample->active;
    const int n = sample ? sample->n : 0;
    if(capture){
        identify_tiles(*sample, tiles_);
        sample->remember(tiles_);++sample->v;
        for(int s=0;s<4;s++)std::copy_n(v[s],n,sample->pot.data()+s*n);
    }
    if(active){
        sample->remember(tiles_);++sample->cv;
        for(int s=0;s<4;s++)for(int j=0;j<n;++j)sample->work[s*n+j]=v[s][j]-sample->pot[s*n+j];
    }
    const double* src[4] = {};
    if (active)
    {
        for (int spin = 0; spin < 4; ++spin) { src[spin] = sample->work.data() + spin * n; }
    }
    std::vector<std::vector<double>>& partial = partial_workspace_;
    std::size_t dispatched = 0;
#pragma omp parallel reduction(+ : dispatched)
    {
#pragma omp single
        {
            const int thread_count =
#ifdef _OPENMP
                omp_get_num_threads();
#else
                1;
#endif
            if (static_cast<int>(partial.size()) != thread_count)
            {
                partial.resize(thread_count);
            }
        }
        std::vector<double>& output = partial[worker()];
        const std::size_t output_size = 4 * potential_span_;
        if (output.size() != output_size)
        {
            output.resize(output_size);
        }
        std::fill(output.begin(), output.end(), 0.0);
        PauliPanel panel;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
        {

            if(active)sample->project(tiles_[i],i);
            const auto& tile = active ? sample->select(tiles_[i], i) : tiles_[i];
            panel.potential(tile, active ? src : v.data(), dr3, output.data(), jit_);
        }
        dispatched += panel.dispatched;
    }
    report("vl", potential_pairs_, dispatched);
    merge(partial, parts);

    if(capture) {
        sample->h.resize(4*size_);
        for(int s=0;s<4;s++)std::copy_n(parts[s].get_wrapper(),size_,sample->h.data()+s*size_);
    }
    if(active)for(int s=0;s<4;s++)for(std::size_t j=0;j<size_;++j)parts[s].get_wrapper()[j]+=sample->h[s*size_+j];
    ModuleBase::timer::end("PauliGrid", "potential");
}
} // namespace ModuleGint
