#include "batch_biggrid.h"
#include <limits>

namespace ModuleGint
{

int BatchBigGrid::max_batch_size_ = 0;
int BatchBigGrid::max_atoms_num_ = 0;
int BatchBigGrid::max_phi_len_ = 0;
int BatchBigGrid::max_atom_pairs_ = 0;

int BatchBigGrid::short_mesh_size() const
{
    const int mesh = get_bgrid_info()->get_mgrids_num();
    return std::min(mesh, 32 * ((mesh + 63) / 64));
}

// Workspace locking and the outer omp-for give one worker exclusive access
// to this batch. Its atom images and mesh coordinates live for one geometry.
const std::vector<MeshPairWindow>& BatchBigGrid::pair_windows()
{
    if (!pair_windows_.empty()) { return pair_windows_; }
    const auto& points = get_bgrid_info()->get_mgrids_coord();
    const int mesh = static_cast<int>(points.size());
    const int words = (mesh + 63) / 64;
    const int short_size = short_mesh_size();
    for (const auto& grid : biggrids_)
    {
        const int atoms = grid->get_atoms_num();
        std::vector<std::uint64_t> support(static_cast<size_t>(atoms) * words, 0);
        for (int i = 0; i < atoms; ++i)
        {
            const auto* atom = grid->get_atom(i);
            const auto center = grid->get_bgrid_atom_rcoord(atom);
            const double radius = atom->get_rcut();
            // Keep borderline points across host/device norm rounding.
            const double outer = radius + 32 * std::numeric_limits<double>::epsilon() * std::max(1.0, radius);
            for (int p = 0; p < mesh; ++p)
            {
                if ((points[p] - center).norm2() <= outer * outer)
                {
                    support[static_cast<size_t>(i) * words + p / 64] |= std::uint64_t(1) << (p % 64);
                }
            }
        }
        for (int i = 0; i < atoms; ++i)
        {
            for (int j = 0; j < atoms; ++j)
            {
                pair_windows_.push_back(mesh_pair_window(&support[static_cast<size_t>(i) * words],
                                                        &support[static_cast<size_t>(j) * words], mesh, short_size));
            }
        }
    }
    return pair_windows_;
}

BatchBigGrid::BatchBigGrid(std::vector<std::shared_ptr<BigGrid>> biggrids)
{
    biggrids_ = biggrids;
    max_batch_size_ = std::max(max_batch_size_, (int)biggrids_.size());
    int atom_pairs_num = 0;
    for(const auto& biggrid : biggrids_)
    {
        for(const auto& atom: biggrid->get_atoms())
        {
            max_nw_ = std::max(max_nw_, atom->get_nw());
        }
        max_atoms_per_bgrid_ = std::max(max_atoms_per_bgrid_, biggrid->get_atoms_num());
        atoms_num_ += biggrid->get_atoms_num();
        atom_pairs_num += std::pow(biggrid->get_atoms_num(), 2);
        phi_len_ += biggrid->get_phi_len() * biggrid->get_mgrids_num();
    }
    max_atoms_num_ = std::max(max_atoms_num_, atoms_num_);
    max_phi_len_ = std::max(max_phi_len_, phi_len_);
    max_atom_pairs_ = std::max(max_atom_pairs_, atom_pairs_num);
}



}
