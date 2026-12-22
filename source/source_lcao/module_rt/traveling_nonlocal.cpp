#include "traveling_nonlocal.h"
#include "snap_psb_half_tddft.h"
#include "source_lcao/lcao_nonlocal_info.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_io/module_hs/pos_op_mat.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Vector = ModuleBase::Vector3<double>;
using Image = ModuleBase::Vector3<int>;
using Bank = hamilt::HContainer<Complex>;
struct Neighbor
{
    int atom;
    Image image;
    std::vector<int> rows;
    std::vector<int> cols;
    std::vector<std::vector<double>> base;
    std::vector<std::vector<Complex>> delta;
    std::array<std::vector<std::vector<double>>, 3> moment;
    std::array<std::vector<std::vector<Complex>>, 3> delta_moment;
};

void add(const Bank& increment, Bank& target)
{
    for (int p = 0; p < increment.size_atom_pairs(); ++p)
    {
        const auto& pair = increment.get_atom_pair(p);
        for (int r = 0; r < pair.get_R_size(); ++r)
        {
            auto* block = target.find_matrix(pair.get_atom_i(), pair.get_atom_j(), pair.get_R_index(r));
            if (!block) { throw std::runtime_error("Traveling nonlocal support is absent from target"); }
            const auto* values = pair.get_pointer(r);
            for (int j = 0; j < pair.get_size(); ++j) { block->get_pointer()[j] += values[j]; }
        }
    }
}

Complex difference(double a, Complex da, double b, Complex db)
{
    return da * b + a * std::conj(db) + da * std::conj(db);
}
}

TravelingNonlocal::TravelingNonlocal(const UnitCell& cell, const Grid_Driver& grid,
    const Parallel_Orbitals& layout, const LCAO_Orbitals& orbitals,
    const TwoCenterIntegrator& overlap, Position_op& position, int radial, int angular,
    const std::vector<Vector>& velocities, bool orbital_phase)
{
    if (cell.get_npol() != 1) { throw std::invalid_argument("Traveling nonlocal diagnostic requires scalar orbitals"); }
    h_.reset(new Bank(&layout));
    for (auto& bank : v_) { bank.reset(new Bank(&layout)); }
    const auto& nonlocal = static_cast<const LCAONonlocalInfo*>(cell.infoNL.get())->get_nonlocal();
    SnapIntegrationOptions options;
    options.radial_grid_num = radial;
    options.lebedev_grid_points = angular;
    std::vector<std::vector<Neighbor>> groups(cell.nat);
    for (int center = 0; center < cell.nat; ++center)
    {
        const int type = cell.iat2it[center];
        const int index = cell.iat2ia[center];
        const auto origin = cell.get_tau(center);
        const Vector velocity = velocities.at(center);
        if (velocity.norm2() == 0 && !orbital_phase) { continue; }
        AdjacentAtomInfo candidates;
        grid.Find_atom(cell, origin, type, index, &candidates);
        auto& neighbors = groups[center];
        for (int j = 0; j <= candidates.adj_num; ++j)
        {
            const int t = candidates.ntype[j];
            const int a = cell.itia2iat(t, candidates.natom[j]);
            const Vector relative = (candidates.adjacent_tau[j] - origin) * cell.lat0;
            if (relative.norm() >= orbitals.Phi[t].getRcut() + cell.infoNL->get_rcut_max(type)) { continue; }
            Neighbor item;
            item.atom = a;
            item.image = candidates.box[j];
            item.rows = layout.get_indexes_row(a);
            item.cols = layout.get_indexes_col(a);
            const int nw = cell.atoms[t].nw;
            item.base.resize(nw);
            item.delta.resize(nw);
            for (int d = 0; d < 3; ++d)
            {
                item.moment[d].resize(nw);
                item.delta_moment[d].resize(nw);
            }
            std::vector<int> indices = item.rows;
            indices.insert(indices.end(), item.cols.begin(), item.cols.end());
            std::sort(indices.begin(), indices.end());
            indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
            // Separate columns have no shared quadrature state.
#pragma omp parallel for schedule(dynamic)
            for (int q = 0; q < static_cast<int>(indices.size()); ++q)
            {
                const int iw = indices[q];
                const auto& atom = cell.atoms[t];
                const int l = atom.iw2l[iw];
                const int n = atom.iw2n[iw];
                const int m = atom.iw2m[iw];
                const int magnetic = m % 2 == 0 ? -m / 2 : (m + 1) / 2;
                const Vector zero;
                Vector bra_velocity;
                if (orbital_phase) { bra_velocity = velocities.at(a); }
                const Vector momentum = bra_velocity - velocity;
                const double origin_phase = bra_velocity * relative;
                const Complex origin_factor = std::polar(1.0, origin_phase);
                const Vector separation = -relative;
                std::vector<std::vector<double>> reference;
                overlap.snap(t, l, n, magnetic, type, separation, false, reference);
                item.base[iw] = reference[0];
                std::vector<std::vector<double>> moments;
                position.get_psi_r_beta(cell, moments, relative, t, l, m, n, zero, type);
                std::vector<std::vector<Complex>> moving;
                std::vector<std::vector<Complex>> rest;
                snap_psibeta_half_tddft(orbitals, nonlocal, moving, relative, t, l, m, n,
                                        zero, type, momentum, true, options);
                snap_psibeta_half_tddft(orbitals, nonlocal, rest, relative, t, l, m, n,
                                        zero, type, zero, true, options);
                const int projectors = moving[0].size();
                item.delta[iw].resize(projectors);
                for (int d = 0; d < 3; ++d)
                {
                    item.moment[d][iw] = moments[d + 1];
                    item.delta_moment[d][iw].resize(projectors);
                }
                for (int p = 0; p < projectors; ++p)
                {
                    item.delta[iw][p] = origin_factor * moving[0][p] - rest[0][p];
                    for (int d = 0; d < 3; ++d)
                    {
                        item.delta_moment[d][iw][p] = origin_factor * moving[d + 1][p] - rest[d + 1][p];
                    }
                }
            }
            neighbors.push_back(std::move(item));
        }
        for (const auto& left : neighbors)
        {
            for (const auto& right : neighbors)
            {
                if (left.rows.empty() || right.cols.empty()) { continue; }
                const Image image = right.image - left.image;
                hamilt::AtomPair<Complex> pair(left.atom, right.atom, image, &layout);
                h_->insert_pair(pair);
                for (auto& bank : v_) { bank->insert_pair(pair); }
            }
        }
    }
    h_->allocate(nullptr, true);
    for (auto& bank : v_) { bank->allocate(nullptr, true); }
    for (int center = 0; center < cell.nat; ++center)
    {
        const int type = cell.iat2it[center];
        const auto& neighbors = groups[center];
        auto& pp = cell.atoms[type].ncpp;
        for (const auto& left : neighbors)
        {
            for (const auto& right : neighbors)
            {
                if (left.rows.empty() || right.cols.empty()) { continue; }
                const Image image = right.image - left.image;
                auto* h = h_->find_matrix(left.atom, right.atom, image)->get_pointer();
                std::array<Complex*, 3> v;
                for (int d = 0; d < 3; ++d) { v[d] = v_[d]->find_matrix(left.atom, right.atom, image)->get_pointer(); }
                for (int i = 0; i < static_cast<int>(left.rows.size()); ++i)
                {
                    const int iw = left.rows[i];
                    for (int j = 0; j < static_cast<int>(right.cols.size()); ++j)
                    {
                        const int jw = right.cols[j];
                        const int offset = i * right.cols.size() + j;
                        for (int p = 0; p < pp.non_zero_count_soc[0]; ++p)
                        {
                            const int a = pp.index1_soc[0][p];
                            const int b = pp.index2_soc[0][p];
                            const double* coupling = nullptr;
                            pp.get_d(0, a, b, coupling);
                            const double x = left.base[iw][a];
                            const double y = right.base[jw][b];
                            const Complex dx = left.delta[iw][a];
                            const Complex dy = right.delta[jw][b];
                            h[offset] += *coupling * difference(x, dx, y, dy);
                            for (int d = 0; d < 3; ++d)
                            {
                                const auto first = difference(x, dx, right.moment[d][jw][b], right.delta_moment[d][jw][b]);
                                const auto second = difference(left.moment[d][iw][a], left.delta_moment[d][iw][a], y, dy);
                                v[d][offset] += Complex(0.0, 0.5 * *coupling) * (first - second);
                            }
                        }
                    }
                }
            }
        }
    }
}

TravelingNonlocal::~TravelingNonlocal() = default;
const hamilt::HContainer<TravelingNonlocal::Complex>& TravelingNonlocal::hamiltonian() const { return *h_; }
const hamilt::HContainer<TravelingNonlocal::Complex>& TravelingNonlocal::velocity(int direction) const { return *v_.at(direction); }
void TravelingNonlocal::add_hamiltonian(Bank& target) const { add(*h_, target); }
void TravelingNonlocal::add_velocity(Bank& target, int direction) const { add(*v_.at(direction), target); }
}
