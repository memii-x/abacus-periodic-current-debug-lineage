#include "accepted_current_density.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_dm/density_matrix.h"
#include <cmath>
#include <stdexcept>

#ifdef __LCAO
namespace ModuleIO
{
namespace
{
bool same_identity(const ModuleRT::UnitaryStateIdentity& left, const ModuleRT::UnitaryStateIdentity& right)
{
    return left.layer == right.layer && left.electronic_step == right.electronic_step
        && left.scf_iteration == right.scf_iteration && left.source_version == right.source_version
        && left.sewing_generation == right.sewing_generation && left.time == right.time
        && left.a_ha.x == right.a_ha.x && left.a_ha.y == right.a_ha.y && left.a_ha.z == right.a_ha.z;
}

std::vector<int> current_layout_key(const Parallel_Orbitals& layout)
{
    std::vector<int> key = {layout.get_global_row_size(), layout.get_global_col_size(),
        layout.get_row_size(), layout.get_col_size(), layout.get_block_size(),
        layout.get_dim0(), layout.get_dim1(), layout.get_coord_row(), layout.get_coord_col()};
#ifdef __MPI
    key.insert(key.end(), layout.desc, layout.desc + 9);
#endif
    return key;
}

void reject_collectively(const int invalid, const Parallel_Orbitals& layout, const char* message)
{
    int rejected = invalid;
#ifdef __MPI
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, layout.comm());
#endif
    if (rejected) { throw std::invalid_argument(message); }
}
}

AcceptedCurrentDensity::AcceptedCurrentDensity() = default;
AcceptedCurrentDensity::~AcceptedCurrentDensity() = default;

void AcceptedCurrentDensity::invalidate()
{
    density_.clear();
    layout_owner_ = nullptr;
    state_owner_ = nullptr;
    layout_key_.clear();
    shape_key_.clear();
    phase_.clear();
}

std::vector<const hamilt::HContainer<std::complex<double>>*> AcceptedCurrentDensity::prepare(
    const ModuleRT::UnitaryFullState& state, const ModuleRT::UnitaryStateIdentity& expected,
    const ModuleBase::matrix& weights, const K_Vectors& grid, const int channels,
    const Parallel_Orbitals& layout, const hamilt::HContainer<std::complex<double>>& shape,
    const UnitCell& cell, const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
{
    const auto key = current_layout_key(layout);
    const std::size_t nk = state.full_points().size();
    int invalid = expected.layer != ModuleRT::UnitaryStateLayer::Accepted
        || state.identity().layer != ModuleRT::UnitaryStateLayer::Accepted
        || !same_identity(state.identity(), expected) || !std::isfinite(expected.time) || expected.time < 0.0
        || (channels != 1 && channels != 2) || nk == 0
        || grid.get_nks() != static_cast<int>(nk) * channels
        || grid.kvec_d.size() != nk * channels || grid.isk.size() != nk * channels
        || state.dmk().size() != nk * channels || state.ao_layout_key() != key
        || weights.nr != state.weights().nr || weights.nc != state.weights().nc
        || weights.nr != static_cast<int>(nk) * channels || weights.c == nullptr
        || shape.get_paraV() != &layout || !std::isfinite(cell.lat0) || cell.lat0 <= 0.0;
    if (!invalid)
    {
        for (int point = 0; point < weights.nr; ++point)
        {
            const auto& actual = grid.kvec_d[point];
            const auto& wanted = state.full_points()[point % nk];
            invalid |= grid.isk[point] != point / static_cast<int>(nk)
                || actual.x != wanted.x || actual.y != wanted.y || actual.z != wanted.z;
            for (int band = 0; band < weights.nc; ++band)
            {
                invalid |= !std::isfinite(weights(point, band))
                    || weights(point, band) != state.weights()(point, band);
            }
        }
        for (const auto& block : state.dmk())
        {
            invalid |= block.size() != static_cast<std::size_t>(layout.get_local_size());
        }
    }
    for (int axis = 0; axis < 3; ++axis) { invalid |= !std::isfinite(expected.a_ha[axis]); }
    for (const auto& entry : phase)
    {
        const auto& r = entry.first;
        const auto displacement = double(r.x) * cell.a1 + double(r.y) * cell.a2 + double(r.z) * cell.a3;
        const double angle = (expected.a_ha * displacement) * cell.lat0;
        invalid |= !std::isfinite(angle) || !std::isfinite(entry.second.real()) || !std::isfinite(entry.second.imag());
        if (std::isfinite(angle))
        {
            const auto wanted = std::polar(1.0, angle);
            invalid |= std::abs(entry.second - wanted) > 1e-12;
        }
    }
    for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
    {
        const auto& block = shape.get_atom_pair(pair);
        invalid |= block.get_atom_i() < 0 || block.get_atom_j() < 0
            || static_cast<std::size_t>(block.get_atom_i() + 1) >= layout.atom_begin_row.size()
            || static_cast<std::size_t>(block.get_atom_j() + 1) >= layout.atom_begin_col.size()
            || block.get_row_size() != layout.get_nrow_atom(block.get_atom_i())
            || block.get_col_size() != layout.get_ncol_atom(block.get_atom_j());
        for (int ir = 0; ir < block.get_R_size(); ++ir)
        {
            invalid |= phase.count(block.get_R_index(ir)) != 1;
        }
    }
    reject_collectively(invalid, layout, "Standard current requires matching accepted source/grid/weights/phase");
#ifdef __MPI
    const unsigned long long versions[2] = {expected.source_version, expected.sewing_generation};
    unsigned long long versions_min[2];
    unsigned long long versions_max[2];
    Parallel_Reduce::reduce_comm(versions, versions_min, 2, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(versions, versions_max, 2, MPI_MAX, layout.comm());
    invalid |= versions_min[0] != versions_max[0] || versions_min[1] != versions_max[1];
    const double metadata[8] = {double(expected.electronic_step), double(expected.scf_iteration),
        expected.time, expected.a_ha.x, expected.a_ha.y, expected.a_ha.z, double(channels), double(nk)};
    double minimum[8];
    double maximum[8];
    Parallel_Reduce::reduce_comm(metadata, minimum, 8, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(metadata, maximum, 8, MPI_MAX, layout.comm());
    for (int i = 0; i < 8; ++i) { invalid |= minimum[i] != maximum[i]; }
    reject_collectively(invalid, layout, "Standard current source identity differs across ranks");
#endif
    const auto shape_key = shape.get_ijr_info();
    auto cache_key = key;
    cache_key.insert(cache_key.end(), layout.atom_begin_row.begin(), layout.atom_begin_row.end());
    cache_key.insert(cache_key.end(), layout.atom_begin_col.begin(), layout.atom_begin_col.end());
    int hit = !density_.empty() && state_owner_ == &state && layout_owner_ == &layout
        && same_identity(identity_, expected) && layout_key_ == cache_key && shape_key_ == shape_key && phase_ == phase;
#ifdef __MPI
    int collective_hit = 0;
    Parallel_Reduce::reduce_comm(&hit, &collective_hit, 1, MPI_MIN, layout.comm());
    hit = collective_hit;
#endif
    if (!hit)
    {
        // Build off to the side. A failed fold cannot publish a partial owner.
        std::vector<std::unique_ptr<hamilt::HContainer<std::complex<double>>>> next;
        for (int spin = 0; spin < channels; ++spin)
        {
            next.emplace_back(new hamilt::HContainer<std::complex<double>>(shape));
            next.back()->set_zero();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
            for (int pair = 0; pair < next.back()->size_atom_pairs(); ++pair)
            {
                auto& atom_pair = next.back()->get_atom_pair(pair);
                const auto block = module_dm::get_dmr_block(&layout, atom_pair.get_atom_i(), atom_pair.get_atom_j());
                if (block.size() == 0) { continue; }
                std::vector<std::vector<std::complex<double>>> kphase;
                std::vector<std::complex<double>*> targets;
                const int point_count = nk;
                module_dm::build_kphase(atom_pair, state.full_points(), point_count, phase, kphase, targets);
                std::vector<std::complex<double>> row(block.size());
                for (std::size_t point = 0; point < nk; ++point)
                {
                    // Borrow only during this fold. No second full-Q owner,
                    // coefficient contraction or mutation of the accepted Q.
                    const auto& q = state.dmk()[spin * nk + point];
                    const auto* source = q.data() + block.col0 * layout.get_row_size() + block.row0;
                    module_dm::transpose_dmk_block(source, layout.get_row_size(), block, row.data());
                    for (std::size_t ir = 0; ir < targets.size(); ++ir)
                    {
                        module_dm::exp_mul_dmk(kphase[point][ir], row, targets[ir]);
                    }
                }
            }
        }
        density_.swap(next);
        identity_ = expected;
        layout_owner_ = &layout;
        state_owner_ = &state;
        layout_key_ = cache_key;
        shape_key_ = shape_key;
        phase_ = phase;
        ++fold_generation_;
    }
    std::vector<const hamilt::HContainer<std::complex<double>>*> result;
    for (const auto& channel : density_) { result.push_back(channel.get()); }
    return result;
}

ModuleBase::Vector3<double> contract_standard_current_density(
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& density,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& operators,
    const int channels, const Parallel_Orbitals& layout)
{
    int invalid = (channels != 1 && channels != 2) || operators.size() != 3
        || density.size() != static_cast<std::size_t>(channels);
    for (const auto* op : operators) { invalid |= op == nullptr || op->get_paraV() != &layout; }
    for (const auto* channel : density) { invalid |= channel == nullptr || channel->get_paraV() != &layout; }
    reject_collectively(invalid, layout, "Standard current has incompatible complex density/operators");
    for (const auto* container : density)
    {
        for (int pair = 0; pair < container->size_atom_pairs(); ++pair)
        {
            const auto& block = container->get_atom_pair(pair);
            for (int ir = 0; ir < block.get_R_size(); ++ir)
            {
                const auto r = block.get_R_index(ir);
                const auto* first = operators[0]->find_matrix(block.get_atom_i(), block.get_atom_j(), r);
                if (first == nullptr) { continue; }
                for (const auto* term : operators)
                {
                    const auto* op = term->find_matrix(block.get_atom_i(), block.get_atom_j(), r);
                    invalid |= op == nullptr;
                    if (op != nullptr)
                    {
                        invalid |= op->get_row_size() != block.get_row_size()
                            || op->get_col_size() != block.get_col_size();
                    }
                }
            }
        }
    }
    reject_collectively(invalid, layout, "Standard current operator block dimensions disagree with density");
    ModuleBase::Vector3<double> result;
    for (int spin = 1; spin <= channels; ++spin)
    {
        const auto* container = density[spin - 1];
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) reduction(+:x,y,z)
#endif
        for (int pair = 0; pair < container->size_atom_pairs(); ++pair)
        {
            const auto& block = container->get_atom_pair(pair);
            double value[3] = {};
            for (int ir = 0; ir < block.get_R_size(); ++ir)
            {
                const auto r = block.get_R_index(ir);
                const auto* q = block.get_pointer(ir);
                const auto* first = operators[0]->find_matrix(block.get_atom_i(), block.get_atom_j(), r);
                if (first == nullptr) { continue; }
                for (int direction = 0; direction < 3; ++direction)
                {
                    const auto* op = operators[direction]->find_matrix(block.get_atom_i(), block.get_atom_j(), r);
                    if (op == nullptr) { continue; }
                    const int size = block.get_row_size() * block.get_col_size();
                    const auto* v = op->get_pointer();
                    for (int i = 0; i < size; ++i) { value[direction] -= (q[i] * v[i]).real(); }
                }
            }
            x += value[0];
            y += value[1];
            z += value[2];
        }
        result.x += x;
        result.y += y;
        result.z += z;
    }
    return result;
}
}
#endif
