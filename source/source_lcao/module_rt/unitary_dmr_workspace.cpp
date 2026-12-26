#include "unitary_dmr_workspace.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include <algorithm>
#include <new>
#include <stdexcept>
#include <cmath>
#include <utility>
#include <limits>

namespace ModuleRT
{
namespace
{
bool same_dmr_endpoint(const UnitaryStateIdentity& a, const UnitaryStateIdentity& b)
{
    return a.electronic_step == b.electronic_step && a.scf_iteration == b.scf_iteration
        && a.sewing_generation == b.sewing_generation && a.time == b.time
        && a.a_ha.x == b.a_ha.x && a.a_ha.y == b.a_ha.y && a.a_ha.z == b.a_ha.z;
}

template <typename TR>
std::vector<int> dmr_layout_key(std::vector<int> key, const Parallel_Orbitals& layout,
                              const hamilt::HContainer<TR>& shape, const bool stores_dmk)
{
    key.push_back(stores_dmk ? 1 : 0);
    key.push_back(layout.atom_begin_row.size());
    key.insert(key.end(), layout.atom_begin_row.begin(), layout.atom_begin_row.end());
    key.push_back(layout.atom_begin_col.size());
    key.insert(key.end(), layout.atom_begin_col.begin(), layout.atom_begin_col.end());
    const auto ijr = shape.get_ijr_info();
    key.push_back(ijr.size());
    key.insert(key.end(), ijr.begin(), ijr.end());
    for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
    {
        const auto& block = shape.get_atom_pair(pair);
        key.push_back(block.get_row_size());
        key.push_back(block.get_col_size());
        key.push_back(block.get_begin_row());
        key.push_back(block.get_begin_col());
    }
    return key;
}

std::vector<double> dmr_points_key(const std::vector<ModuleBase::Vector3<double>>& full_points)
{
    std::vector<double> points;
    points.reserve(3 * full_points.size());
    for (const auto& point : full_points)
    {
        points.push_back(point.x);
        points.push_back(point.y);
        points.push_back(point.z);
    }
    return points;
}
}

template <typename TR>
struct UnitaryDmrWorkspace<TR>::Retained
{
    K_Vectors::UnitaryStarMap map;
    std::vector<double> weights;
    std::vector<std::vector<std::complex<double>>> representatives;
    std::vector<std::vector<std::complex<double>>> members;
    unsigned long long previous_version = 0;

    bool matches(const Source& source) const
    {
        const auto& live = source.map;
        if (map.star_sizes.empty() || map.star_sizes.size() != representatives.size()
            || map.representative_indices.size() != members.size()
            || source.weights.nr != static_cast<int>(representatives.size())
            || source.weights.nc <= 0 || !source.weights.c
            || weights.size() != representatives.size() * source.weights.nc)
        {
            return false;
        }
        for (const int rep : map.representative_indices)
        {
            if (rep < 0 || rep >= source.weights.nr || map.star_sizes[rep] <= 0) { return false; }
        }
        return map.full_points == live.full_points && map.full_weights == live.full_weights
            && map.representative_points == live.representative_points
            && map.representative_indices == live.representative_indices
            && map.member_operations == live.member_operations && map.star_sizes == live.star_sizes
            && map.restoration_indices == live.restoration_indices
            && map.permitted_operations == live.permitted_operations
            && std::equal(weights.begin(), weights.end(), source.weights.c)
            && representatives == source.dmk;
    }
};

template <typename TR>
UnitaryDmrWorkspace<TR>::UnitaryDmrWorkspace(const UnitaryStateLayer layer, const int nspin)
    : layer_(layer), nspin_(nspin) {}

template <typename TR>
UnitaryDmrWorkspace<TR>::~UnitaryDmrWorkspace() = default;

template <typename TR>
void UnitaryDmrWorkspace<TR>::invalidate()
{
    retained_.reset();
    density_.reset();
    layout_owner_ = nullptr;
    layout_key_.clear();
    points_key_.clear();
    nnr_ = 0;
    channels_ = 0;
    identity_ = UnitaryStateIdentity();
    trial_phase_.clear();
}

template <typename TR>
const UnitaryStateIdentity& UnitaryDmrWorkspace<TR>::identity() const
{
    if (!density_) { throw std::logic_error("Unitary DMR workspace is not initialized"); }
    return identity_;
}

template <typename TR>
bool UnitaryDmrWorkspace<TR>::try_accept_trial(UnitaryDmrWorkspace& trial,
    const unsigned long long trial_version, const UnitaryFullState& accepted,
    const Parallel_Orbitals& layout, const hamilt::HContainer<TR>& shape,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
{
    const auto& endpoint = accepted.identity();
    const auto nk = accepted.full_points().size();
    const auto key = dmr_layout_key(accepted.ao_layout_key(), layout, shape, false);
    int mismatch = layer_ != UnitaryStateLayer::Accepted || endpoint.layer != layer_
        || trial.layer_ != UnitaryStateLayer::Trial || !trial.density_
        || trial.identity_.layer != UnitaryStateLayer::Trial
        || trial_version == 0 || trial.identity_.source_version != trial_version
        || !same_dmr_endpoint(trial.identity_, endpoint)
        || shape.get_paraV() != &layout || trial.layout_owner_ != &layout
        || trial.nspin_ != nspin_ || trial.layout_key_ != key || trial.nnr_ != shape.get_nnr()
        || nk == 0 || accepted.dmk().size() != nk * trial.channels_
        || trial.points_key_ != dmr_points_key(accepted.full_points())
        || trial.trial_phase_ != phase;
#ifdef __MPI
    int collective_mismatch = 0;
    Parallel_Reduce::reduce_comm(&mismatch, &collective_mismatch, 1, MPI_MAX, layout.comm());
    mismatch = collective_mismatch;
#endif
    if (mismatch) { return false; }

    // Exchange buffers so the next trial can reuse the previous allocation.
    std::swap(density_, trial.density_);
    std::swap(layout_owner_, trial.layout_owner_);
    layout_key_.swap(trial.layout_key_);
    points_key_.swap(trial.points_key_);
    std::swap(nnr_, trial.nnr_);
    std::swap(channels_, trial.channels_);
    identity_ = endpoint;
    trial.retained_.reset();
    trial.identity_ = UnitaryStateIdentity();
    trial.trial_phase_.clear();
    return true;
}

template <typename TR>
const module_dm::DensityMatrix<std::complex<double>, TR>& UnitaryDmrWorkspace<TR>::accepted_values(
    const UnitaryStateIdentity& expected) const
{
    if (!density_ || expected.layer != UnitaryStateLayer::Accepted || identity_.layer != expected.layer
        || identity_.source_version != expected.source_version || !same_dmr_endpoint(identity_, expected))
    {
        throw std::logic_error("Accepted DMR is unavailable for the requested endpoint");
    }
    return *density_;
}

template <typename TR>
const module_dm::DensityMatrix<std::complex<double>, TR>& UnitaryDmrWorkspace<TR>::refresh(
    const UnitaryFullState& state, const Parallel_Orbitals& layout,
    const hamilt::HContainer<TR>& shape,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
{
    const int nk = state.full_points().size();
    const int channels = nk > 0 ? state.dmk().size() / nk : 0;
    return this->refresh_impl(&state, state.identity(), state.full_points(), channels,
        layout, shape, phase, MemberProducer());
}

template <typename TR>
const module_dm::DensityMatrix<std::complex<double>, TR>& UnitaryDmrWorkspace<TR>::refresh_retained(
    const UnitaryStateIdentity& identity, const unsigned long long previous_accepted_version,
    const Source& source, const Parallel_Orbitals& layout, const hamilt::HContainer<TR>& shape,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase, const MemberProducer& producer)
{
    // Never retain the visitor's bounded scratch or depend on callback order.
    // The ordinary fold validates every member and collective coverage before publication.
    retained_.reset();
    std::unique_ptr<Retained> next;
    try
    {
        next.reset(new Retained);
        next->map = source.map;
        const int count = source.weights.nr * source.weights.nc;
        next->weights.assign(source.weights.c, source.weights.c + count);
        next->previous_version = previous_accepted_version;
        next->representatives = source.dmk;
        next->members.resize(source.map.full_points.size());
    }
    catch (const std::bad_alloc&)
    {
        next.reset();
    }
    const MemberProducer record = [&](const MemberConsumer& consume) {
        producer([&](int index, const std::vector<std::complex<double>>& block) {
            consume(index, block);
            // A batched consumer can defer rejection until the producer returns.
            // Never index retained storage with an unvalidated member.
            if (next && index >= 0 && static_cast<std::size_t>(index) < next->members.size())
            {
                try { next->members[index] = block; }
                catch (const std::bad_alloc&) { next.reset(); }
            }
        });
    };
    const int channels = 1;
    const auto& values = refresh_stream(identity, source.map.full_points, channels, layout, shape, phase, record);
    retained_ = std::move(next);
    return values;
}

template <typename TR>
std::unique_ptr<UnitaryFullState> UnitaryDmrWorkspace<TR>::try_accept_retained(
    UnitaryDmrWorkspace& trial, const unsigned long long trial_version,
    const UnitaryStateIdentity& endpoint, const Source& source,
    const Parallel_Orbitals& layout, const Parallel_2D& coefficients,
    const hamilt::HContainer<TR>& shape,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
{
    // A candidate is single-use, including mismatches. Never let a rank enter
    // the owning restoration while peers are transferring the streamed state.
    auto saved = std::move(trial.retained_);
    int miss = !saved || (nspin_ != 1 && nspin_ != 4) || endpoint.source_version == 0
        || saved->previous_version != endpoint.source_version - 1
        || source.weights.nc != coefficients.get_global_col_size()
        || coefficients.get_global_row_size() != layout.get_global_row_size()
        || !saved->matches(source);
#ifdef __MPI
    unsigned long long minimum = 0;
    unsigned long long maximum = 0;
    Parallel_Reduce::reduce_comm(&endpoint.source_version, &minimum, 1, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(&endpoint.source_version, &maximum, 1, MPI_MAX, layout.comm());
    miss |= minimum != maximum || coefficients.blacs_ctxt != layout.blacs_ctxt;
    Parallel_Reduce::reduce_comm_in_place(&miss, 1, MPI_MAX, layout.comm());
#endif
    if (miss) { return nullptr; }
    std::unique_ptr<UnitaryFullState> state(new UnitaryFullState);
    state->set_restored_metadata(endpoint, layout, coefficients, source.map, source.weights);
    state->dmk_ = std::move(saved->members);
    // The existing transfer verifies the exact step, iteration, generation,
    // A, translation phases, full order, layout, shape and trial version.
    if (!try_accept_trial(trial, trial_version, *state, layout, shape, phase)) { return nullptr; }
    return state;
}

template <typename TR>
const module_dm::DensityMatrix<std::complex<double>, TR>& UnitaryDmrWorkspace<TR>::refresh_stream(
    const UnitaryStateIdentity& identity, const std::vector<ModuleBase::Vector3<double>>& points,
    const int channels, const Parallel_Orbitals& layout, const hamilt::HContainer<TR>& shape,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase, const MemberProducer& producer)
{
    return this->refresh_impl(nullptr, identity, points, channels, layout, shape, phase, producer);
}

template <typename TR>
const module_dm::DensityMatrix<std::complex<double>, TR>& UnitaryDmrWorkspace<TR>::refresh_impl(
    const UnitaryFullState* state, const UnitaryStateIdentity& identity,
    const std::vector<ModuleBase::Vector3<double>>& full_points, const int channels,
    const Parallel_Orbitals& layout, const hamilt::HContainer<TR>& shape,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase, const MemberProducer& producer)
{
    ModuleBase::timer::start("RTDmrWorkspace", "refresh");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTDmrWorkspace", "refresh"); }
    } finish_timer;
    retained_.reset();
    int oversized = full_points.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 3);
#ifdef __MPI
    int collective_oversized = 0;
    Parallel_Reduce::reduce_comm(&oversized, &collective_oversized, 1, MPI_MAX, layout.comm());
    oversized = collective_oversized;
#endif
    if (oversized) { throw std::invalid_argument("Streamed DMR full-grid size exceeds collective range"); }
    const int nk = full_points.size();
    std::vector<int> ao_key = {layout.get_global_row_size(), layout.get_global_col_size(),
        layout.get_row_size(), layout.get_col_size(), layout.get_block_size(),
        layout.get_dim0(), layout.get_dim1(), layout.get_coord_row(), layout.get_coord_col()};
#ifdef __MPI
    ao_key.insert(ao_key.end(), layout.desc, layout.desc + 9);
#endif
    const int expected_channels = nspin_ == 2 ? 2 : 1;
    int invalid = nk <= 0 || (nspin_ != 1 && nspin_ != 2 && nspin_ != 4) || channels != expected_channels
        || identity.layer != layer_ || shape.get_paraV() != &layout
        || (!state && !producer) || identity.electronic_step < 0 || identity.scf_iteration < 0
        || !std::isfinite(identity.time) || identity.time < 0.0
        || !std::isfinite(identity.a_ha.x) || !std::isfinite(identity.a_ha.y) || !std::isfinite(identity.a_ha.z);
    if (state)
    {
        invalid |= state->dmk().size() != static_cast<std::size_t>(channels * nk)
            || state->ao_layout_key() != ao_key;
        for (const auto& block : state->dmk())
        {
            invalid |= block.size() != static_cast<std::size_t>(layout.get_local_size());
        }
    }
    for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
    {
        const auto& block = shape.get_atom_pair(pair);
        if (block.get_row_size() > 0 && block.get_col_size() > 0)
        {
            invalid |= block.get_begin_row() < 0 || block.get_begin_col() < 0
                || block.get_begin_row() + block.get_row_size() > layout.get_row_size()
                || block.get_begin_col() + block.get_col_size() > layout.get_col_size();
        }
    }
    for (const auto& point : full_points)
    {
        invalid |= !std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z);
    }
    for (const auto& entry : phase)
    {
        invalid |= !std::isfinite(entry.second.real()) || !std::isfinite(entry.second.imag());
    }
    if (!phase.empty())
    {
        for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
        {
            const auto& atom_pair = shape.get_atom_pair(pair);
            for (std::size_t ir = 0; ir < atom_pair.get_R_size(); ++ir)
            {
                const int r_index = ir;
                invalid |= phase.count(atom_pair.get_R_index(r_index)) != 1;
            }
        }
    }
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("Unitary DMR has incompatible layer/layout/source"); }
#ifdef __MPI
    const int dimensions[] = {nk, nspin_};
    int dimension_min[2];
    int dimension_max[2];
    Parallel_Reduce::reduce_comm(dimensions, dimension_min, 2, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(dimensions, dimension_max, 2, MPI_MAX, layout.comm());
    for (int i = 0; i < 2; ++i) { invalid |= dimension_min[i] != dimension_max[i]; }
    if (invalid) { throw std::invalid_argument("Streamed DMR has rank-inconsistent points/channels"); }
    std::vector<double> coordinates;
    for (const auto& point : full_points)
    { coordinates.push_back(point.x); coordinates.push_back(point.y); coordinates.push_back(point.z); }
    std::vector<double> coordinate_min(coordinates.size());
    std::vector<double> coordinate_max(coordinates.size());
    const int coordinate_count = coordinates.size();
    Parallel_Reduce::reduce_comm(coordinates.data(), coordinate_min.data(), coordinate_count, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(coordinates.data(), coordinate_max.data(), coordinate_count, MPI_MAX, layout.comm());
    if (coordinate_min != coordinate_max) { throw std::invalid_argument("Streamed DMR full-grid points differ across ranks"); }
    // The streamed route bypasses UnitaryFullState construction. Preserve its
    // frame/source consensus before entering restoration collectives.
    const double frame[] = {identity.time, identity.a_ha.x, identity.a_ha.y, identity.a_ha.z};
    double frame_min[4];
    double frame_max[4];
    Parallel_Reduce::reduce_comm(frame, frame_min, 4, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(frame, frame_max, 4, MPI_MAX, layout.comm());
    for (int i = 0; i < 4; ++i) { invalid |= frame_min[i] != frame_max[i]; }
    const unsigned long long ids[] = {identity.source_version, identity.sewing_generation,
        static_cast<unsigned long long>(identity.electronic_step),
        static_cast<unsigned long long>(identity.scf_iteration)};
    unsigned long long ids_min[4];
    unsigned long long ids_max[4];
    Parallel_Reduce::reduce_comm(ids, ids_min, 4, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(ids, ids_max, 4, MPI_MAX, layout.comm());
    for (int i = 0; i < 4; ++i) { invalid |= ids_min[i] != ids_max[i]; }
    if (invalid) { throw std::invalid_argument("Streamed DMR has rank-inconsistent source/frame"); }
#endif
    const bool stores_dmk = state != nullptr;
    const auto key = dmr_layout_key(ao_key, layout, shape, stores_dmk);
    const auto points = dmr_points_key(full_points);
    int rebuild = !density_ || layout_owner_ != &layout || key != layout_key_
        || points != points_key_ || nnr_ != shape.get_nnr() || channels_ != channels;
#ifdef __MPI
    int collective_rebuild = 0;
    Parallel_Reduce::reduce_comm(&rebuild, &collective_rebuild, 1, MPI_MAX, layout.comm());
    rebuild = collective_rebuild;
#endif
    if (rebuild)
    {
        this->invalidate();
        std::unique_ptr<module_dm::DensityMatrix<std::complex<double>, TR>> next(
            new module_dm::DensityMatrix<std::complex<double>, TR>(&layout, channels, full_points, nk, nspin_,
                state ? module_dm::DmkAllocation::Full : module_dm::DmkAllocation::None));
        next->init_dmr(shape);
        density_ = std::move(next);
        layout_owner_ = &layout;
        layout_key_ = key;
        points_key_ = points;
        nnr_ = shape.get_nnr();
        channels_ = channels;
        ++allocation_generation_;
    }
    // Always replace current values, even on an allocation hit. There is no
    // density-value cache and no additional k/star/spin/MPI scaling here.
    if (state) { density_->get_dmk_vec() = state->dmk(); }
    const int all_k = -1;
    try
    {
        if (!state) { density_->cal_dmr_from_stream(producer, phase); }
        else if (phase.empty()) { density_->cal_dmr(all_k); }
        else { density_->cal_dmr_td(phase, identity.a_ha, all_k); }
        if (!state) { trial_phase_ = phase; }
    }
    catch (...)
    {
        this->invalidate();
        throw;
    }
    identity_ = identity;
    return *density_;
}
template class UnitaryDmrWorkspace<double>;
template class UnitaryDmrWorkspace<std::complex<double>>;
}
