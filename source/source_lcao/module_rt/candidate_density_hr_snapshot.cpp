#include "candidate_density_hr_snapshot.h"

#include "accepted_curvature_error.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_estate/module_charge/charge.h"
#include "source_hamilt/module_gint/gint.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

namespace module_rt
{
namespace
{
void require_world(const bool valid, const char* message)
{
    int invalid = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(invalid);
    if (invalid != 0) { throw std::invalid_argument(message); }
}

bool finite_charge(const Charge& charge)
{
    if (!charge.get_allocate_rho() || charge.nspin != 1 || charge.meta_gga
        || charge.nrxx <= 0 || charge.rho == nullptr || charge.rho[0] == nullptr
        || charge.rho_core == nullptr || charge.rhopw == nullptr
        || charge.nrxx != charge.rhopw->nrxx || charge.ngmc != charge.rhopw->npw
        || charge.nxyz != charge.rhopw->nxyz)
    {
        return false;
    }
    for (int ir = 0; ir < charge.nrxx; ++ir)
    {
        if (!std::isfinite(charge.rho[0][ir]) || !std::isfinite(charge.rho_core[ir])) { return false; }
    }
    return true;
}

bool matching_grid(const Charge& reference, const Charge& candidate,
                   const UnitCell& cell, const ModuleGint::GintInfo* grid)
{
    if (!finite_charge(reference) || !finite_charge(candidate)
        || reference.rhopw != candidate.rhopw || reference.nrxx != candidate.nrxx
        || grid == nullptr || grid->get_ucell() != &cell || grid->use_gpu()
        || grid->get_nspin() != 1 || grid->get_domag()
        || grid->get_exec_precision() != ModuleGint::GintPrecision::fp64
        || grid->get_local_mgrid_num() != reference.nrxx)
    {
        return false;
    }
    // The established Gint owner must be live before the bridge is entered.
    if (&ModuleGint::Gint::get_gint_info() != grid) { return false; }
    const auto local = ModuleGint::BigGrid::get_localcell_info();
    const auto unit = ModuleGint::BigGrid::get_unitcell_info();
    const auto* pw = reference.rhopw;
    if (!local || !unit || local->get_unitcell_info() != unit
        || local->get_mgrids_num() != reference.nrxx || pw->nplane <= 0
        || pw->nx <= 0 || pw->ny <= 0 || pw->nz <= 0
        || unit->get_nmx() != pw->nx || unit->get_nmy() != pw->ny || unit->get_nmz() != pw->nz
        || pw->nrxx != pw->nx * pw->ny * pw->nplane
        || pw->startz_current < 0 || pw->startz_current + pw->nplane > pw->nz)
    {
        return false;
    }
    const double volume = cell.omega / pw->nxyz;
    if (!std::isfinite(volume) || volume <= 0.0
        || std::abs(grid->get_mgrid_volume() - volume) > 1e-12 * std::max(1.0, volume))
    {
        return false;
    }
    for (int ir = 0; ir < reference.nrxx; ++ir)
    {
        if (reference.rho_core[ir] != candidate.rho_core[ir]) { return false; }
        const int ix = ir / (pw->ny * pw->nplane);
        const int iy = (ir / pw->nplane) % pw->ny;
        const int iz = ir % pw->nplane + pw->startz_current;
        const int pw_global = (ix * pw->ny + iy) * pw->nz + iz;
        if (local->get_mgrid_global_idx_1D(ir) != pw_global) { return false; }
    }
    return true;
}

bool matching_communicators(const Charge& reference, const Parallel_Orbitals* layout)
{
    if (layout == nullptr) { return false; }
#ifdef __MPI
    const auto* pw = reference.rhopw;
    if (POOL_WORLD == MPI_COMM_NULL || pw->pool_world != POOL_WORLD
        || layout->comm() == MPI_COMM_NULL)
    {
        return false;
    }
    int world_size = 0;
    int world_rank = -1;
    int pool_size = 0;
    int pool_rank = -1;
    int layout_size = 0;
    int layout_rank = -1;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, world_size, world_rank);
    Parallel_Reduce::communicator_info(pw->pool_world, pool_size, pool_rank);
    Parallel_Reduce::communicator_info(layout->comm(), layout_size, layout_rank);
    // Since every WORLD rank enters, equal size and per-rank ordering require
    // congruent complete groups, without introducing direct MPI calls here.
    if (pool_size != world_size || pool_rank != world_rank
        || layout_size != world_size || layout_rank != world_rank
        || pw->poolnproc != pool_size || pw->poolrank != pool_rank)
    {
        return false;
    }
#endif
    return true;
}

bool valid_atom_layout(const Parallel_Orbitals& layout, const UnitCell& cell)
{
    if (cell.nat <= 0 || cell.nat == std::numeric_limits<int>::max()
        || layout.iat2iwt_ == nullptr || layout.nrow < 0 || layout.ncol < 0
        || layout.atom_begin_row.size() != static_cast<std::size_t>(cell.nat) + 1
        || layout.atom_begin_col.size() != static_cast<std::size_t>(cell.nat) + 1
        || layout.atom_begin_row.back() != layout.nrow || layout.atom_begin_col.back() != layout.ncol)
    {
        return false;
    }
    long long basis = 0;
    for (int type = 0; type < cell.ntype; ++type)
    {
        if (cell.atoms[type].nw <= 0 || cell.atoms[type].na < 0) { return false; }
        basis += static_cast<long long>(cell.atoms[type].nw) * cell.atoms[type].na;
    }
    if (basis <= 0 || basis > std::numeric_limits<int>::max()
        || layout.get_global_row_size() != basis || layout.get_global_col_size() != basis)
    {
        return false;
    }
    for (int iat = 0; iat < cell.nat; ++iat)
    {
        if (layout.iat2iwt_[iat] != cell.get_iat2iwt()[iat]
            || layout.iat2iwt_[iat] < 0 || layout.iat2iwt_[iat] >= basis
            || (iat > 0 && layout.iat2iwt_[iat] <= layout.iat2iwt_[iat - 1]))
        {
            return false;
        }
    }
    for (int iat = 0; iat < cell.nat; ++iat)
    {
        const int row = layout.atom_begin_row[iat];
        const int col = layout.atom_begin_col[iat];
        if (row < -1 || row >= layout.nrow || col < -1 || col >= layout.ncol) { return false; }
        // Existing Parallel_Orbitals is a valid owner, not arbitrary pointers.
        // Verify its visible atom trace against the actual orbital mapping.
        const int begin = layout.iat2iwt_[iat];
        const int end = iat + 1 == cell.nat ? static_cast<int>(basis) : layout.iat2iwt_[iat + 1];
        int expected_row = -1;
        int expected_col = -1;
        int count_row = 0;
        int count_col = 0;
        for (int global = begin; global < end; ++global)
        {
            const int local_row = layout.global2local_row(global);
            const int local_col = layout.global2local_col(global);
            if (local_row >= 0)
            {
                if (local_row >= layout.nrow) { return false; }
                if (expected_row < 0) { expected_row = local_row; }
                ++count_row;
            }
            if (local_col >= 0)
            {
                if (local_col >= layout.ncol) { return false; }
                if (expected_col < 0) { expected_col = local_col; }
                ++count_col;
            }
        }
        if (row != expected_row || col != expected_col
            || layout.get_nrow_atom(iat) != count_row || layout.get_ncol_atom(iat) != count_col)
        {
            return false;
        }
    }
    return true;
}

template <typename T>
bool covers_ijr(const hamilt::HContainer<T>& reference, const std::vector<int>& packed, const int nat)
{
    const auto* layout = reference.get_paraV();
    const int length = packed[0];
    if (length < 1 || static_cast<std::size_t>(length) >= packed.size()) { return false; }
    const int pairs = packed[1];
    int cursor = 2;
    if (pairs < 0) { return false; }
    for (int ip = 0; ip < pairs; ++ip)
    {
        if (cursor > length - 2) { return false; }
        const int atom_i = packed[cursor++];
        const int atom_j = packed[cursor++];
        const int translations = packed[cursor++];
        if (atom_i < 0 || atom_i >= nat || atom_j < 0 || atom_j >= nat || translations < 0
            || translations > (length + 1 - cursor) / 3)
        {
            return false;
        }
        const int rows = layout->get_nrow_atom(atom_i);
        const int cols = layout->get_ncol_atom(atom_j);
        const auto* pair = reference.find_pair(atom_i, atom_j);
        const bool owns = rows > 0 && cols > 0;
        if (owns && (pair == nullptr || pair->get_row_size() != rows || pair->get_col_size() != cols
            || pair->get_begin_row() != layout->atom_begin_row[atom_i]
            || pair->get_begin_col() != layout->atom_begin_col[atom_j]))
        {
            return false;
        }
        for (int ir = 0; ir < translations; ++ir)
        {
            const ModuleBase::Vector3<int> r(packed[cursor], packed[cursor + 1], packed[cursor + 2]);
            cursor += 3;
            if (owns)
            {
                const int found = pair->find_R(r);
                if (found < 0 || pair->get_HR_values(found).get_pointer() == nullptr) { return false; }
            }
        }
    }
    return cursor == length + 1;
}

template <typename T>
void require_reference_topology(const hamilt::HContainer<T>& reference,
                                const ModuleGint::GintInfo& grid, const UnitCell& cell)
{
    bool valid = true;
    std::vector<int> local_ijr;
    try
    {
        valid = valid_atom_layout(*reference.get_paraV(), cell);
        // Actual integration topology/mode, without constructing or replacing
        // any GintInfo. A different slab may transfer keys absent locally.
        const auto local_hr = grid.get_hr<double>();
        local_ijr = local_hr.get_ijr_info();
        valid = valid && !reference.is_gamma_only() && !local_hr.is_gamma_only();
        (void)local_hcontainer_l2_terms(reference, reference);
    }
    catch (...) { valid = false; }
    require_world(valid && local_ijr.size() < static_cast<std::size_t>(std::numeric_limits<int>::max()),
                  "Candidate Hxc-to-HR bridge requires valid finite reference HR/layout and compatible mode");
    int maximum = static_cast<int>(local_ijr.size());
    Parallel_Reduce::reduce_max(maximum);
    int world_size = 1;
    int world_rank = 0;
#ifdef __MPI
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, world_size, world_rank);
#endif
    std::vector<int> packed;
    try { packed.resize(static_cast<std::size_t>(maximum) + 1, 0); }
    catch (...) { valid = false; }
    require_world(valid, "Cannot allocate collective candidate HR topology check");
    for (int source = 0; source < world_size; ++source)
    {
        std::fill(packed.begin(), packed.end(), 0);
        if (world_rank == source)
        {
            packed[0] = static_cast<int>(local_ijr.size());
            std::copy(local_ijr.begin(), local_ijr.end(), packed.begin() + 1);
        }
        Parallel_Reduce::reduce_all(packed.data(), maximum + 1);
        // Do not throw or skip later collectives on a local missing block.
        try { valid = covers_ijr(reference, packed, cell.nat) && valid; }
        catch (...) { valid = false; }
    }
    require_world(valid, "Candidate reference HR does not cover WORLD Gint IJR blocks");
}

template <typename T>
std::unique_ptr<OutputDensityHProbe> prepare_probe(
    const Input_para& input, const UnitCell& cell, const bool has_exx,
    const Charge& reference_density, const Charge& candidate_density,
    const hamilt::HContainer<T>& full_reference_hr, const ModuleGint::GintInfo* grid)
{
    // Validate the probe's fixed-ion/PBE/single-pool support before any FFT.
    OutputDensityHProbeOptions options;
    options.measurement_enabled = true;
    options.require_supported = true;
    options.write_diagnostics = false;
    auto probe = OutputDensityHProbe::create_collective(input, cell, has_exx, false, "", options);
    require_world(matching_grid(reference_density, candidate_density, cell, grid),
                  "Candidate Hxc-to-HR bridge requires identical finite nonempty PW/Gint slabs and core");
    require_world(matching_communicators(reference_density, full_reference_hr.get_paraV()),
                  "Candidate Hxc-to-HR bridge requires rank-ordered WORLD/pool/orbital communicators");
    require_reference_topology(full_reference_hr, *grid, cell);
    return probe;
}
}

template <typename T>
void validate_candidate_pbe_delta_hr_reference(
    const Input_para& input, const UnitCell& cell, const bool has_exx,
    const Charge& reference_density, const hamilt::HContainer<T>& full_reference_hr,
    const ModuleGint::GintInfo* grid)
{
    (void)prepare_probe(input, cell, has_exx, reference_density, reference_density, full_reference_hr, grid);
}

template <typename T>
CandidateDensityDeltaHrSnapshot evaluate_candidate_pbe_delta_hr(
    const Input_para& input, const UnitCell& cell, const bool has_exx,
    const Charge& reference_density, const Charge& candidate_density,
    const hamilt::HContainer<T>& full_reference_hr, const ModuleGint::GintInfo* grid,
    const elecstate::DensitySnapshotPseudopotential pseudopotential, const int gga_grad,
    const int electronic_step, const int iteration)
{
    auto probe = prepare_probe(input, cell, has_exx, reference_density, candidate_density, full_reference_hr, grid);

    CandidateDensityDeltaHrSnapshot result;
    result.reference_hxc = elecstate::evaluate_pbe_hxc_snapshot(reference_density, cell, pseudopotential, gga_grad);
    result.candidate_hxc = elecstate::evaluate_pbe_hxc_snapshot(candidate_density, cell, pseudopotential, gga_grad);
    probe->capture(result.reference_hxc.hxc_ry, grid, electronic_step, iteration);
    // This is a private integration gate, NOT acceptance of candidate_density
    // by an SCF/propagator. The probe has no file or connection to live history.
    result.delta_hxc_hr = probe->record_with_result(result.candidate_hxc.hxc_ry, full_reference_hr,
                                                   grid, electronic_step, iteration, true);
    return result;
}

template void validate_candidate_pbe_delta_hr_reference<double>(
    const Input_para&, const UnitCell&, bool, const Charge&,
    const hamilt::HContainer<double>&, const ModuleGint::GintInfo*);
template void validate_candidate_pbe_delta_hr_reference<std::complex<double>>(
    const Input_para&, const UnitCell&, bool, const Charge&,
    const hamilt::HContainer<std::complex<double>>&, const ModuleGint::GintInfo*);

template CandidateDensityDeltaHrSnapshot evaluate_candidate_pbe_delta_hr<double>(
    const Input_para&, const UnitCell&, bool, const Charge&, const Charge&,
    const hamilt::HContainer<double>&, const ModuleGint::GintInfo*,
    elecstate::DensitySnapshotPseudopotential, int, int, int);
template CandidateDensityDeltaHrSnapshot evaluate_candidate_pbe_delta_hr<std::complex<double>>(
    const Input_para&, const UnitCell&, bool, const Charge&, const Charge&,
    const hamilt::HContainer<std::complex<double>>&, const ModuleGint::GintInfo*,
    elecstate::DensitySnapshotPseudopotential, int, int, int);
}
