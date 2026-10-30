#include "all_k_candidate_dmk.h"
#include "candidate_density_hr_snapshot.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_cell/unitcell.h"
#include "source_psi/psi.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
AllKCandidateDmk::AllKCandidateDmk() = default;
AllKCandidateDmk::~AllKCandidateDmk() = default;
AllKCandidateDmk::AllKCandidateDmk(AllKCandidateDmk&& other) noexcept = default;
AllKCandidateDmk& AllKCandidateDmk::operator=(AllKCandidateDmk&& other) noexcept = default;
namespace
{
void require_world(const bool valid, const char* message)
{
    int failed = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(failed);
    if (failed) { throw std::invalid_argument(message); }
}
void require_uniform(const std::vector<double>& values)
{
#ifdef __MPI
    std::vector<double> minimum(values.size());
    std::vector<double> maximum(values.size());
    const int count = static_cast<int>(values.size());
    Parallel_Reduce::reduce_comm(values.data(), minimum.data(), count, MPI_MIN, MPI_COMM_WORLD);
    Parallel_Reduce::reduce_comm(values.data(), maximum.data(), count, MPI_MAX, MPI_COMM_WORLD);
    require_world(minimum == maximum, "All-k DMK metadata differs across WORLD");
#endif
}
}
AllKCandidateDmk build_all_k_candidate_dmk(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const std::vector<std::vector<std::complex<double>>>& coefficient_blocks)
{
    validate_candidate_pbe_delta_hr_reference(input, cell, false, reference_charge, reference_hr, grid);
    const int nbands = layout.get_wfc_global_nbands();
    const std::size_t nk = kvec_d.size();
    const long long local_count = static_cast<long long>(layout.ncol_bands) * layout.nrow;
    bool valid = reference_hr.get_paraV() == &layout
        && nk > 0 && nk <= static_cast<std::size_t>(std::numeric_limits<int>::max())
        && nbands > 0 && nbands <= layout.get_global_col_size()
        && layout.get_wfc_global_nbasis() == layout.get_global_row_size()
        && layout.nrow > 0 && layout.ncol_bands > 0 && local_count > 0
        && static_cast<std::size_t>(local_count)
               <= static_cast<std::size_t>(std::numeric_limits<int>::max()) / nk
        && nk <= std::numeric_limits<std::size_t>::max() / sizeof(std::complex<double>)
                      / static_cast<std::size_t>(local_count)
        && layout.nrow_bands == layout.nrow && layout.nbands == nbands
        && layout.nloc_wfc == local_count
        && wg.nr == nk && wg.nc == nbands && coefficient_blocks.size() == nk;
#ifdef __MPI
    valid = valid && layout.desc_wfc[0] == layout.desc[0] && layout.desc_wfc[1] == layout.desc[1]
        && layout.desc_wfc[4] == layout.desc[4] && layout.desc_wfc[5] == layout.desc[5]
        && layout.desc_wfc[6] == layout.desc[6] && layout.desc_wfc[7] == layout.desc[7]
        && layout.desc_wfc[8] == std::max(1, layout.nrow);
#endif
    int counted_bands = 0;
    if (valid)
    {
        for (int ib = 0; ib < nbands; ++ib)
        {
            const int local_band = layout.global2local_col(ib);
            if (local_band >= 0)
            {
                valid = valid && local_band == counted_bands;
                ++counted_bands;
            }
        }
        valid = valid && counted_bands == layout.ncol_bands;
    }
    for (int type = 0; valid && type < cell.ntype; ++type)
    {
        const auto& pp = cell.atoms[type].ncpp;
        valid = !pp.tvanp && (pp.pp_type.empty() || pp.pp_type == "NC");
    }
    for (std::size_t ik = 0; valid && ik < nk; ++ik)
    {
        const auto& k = kvec_d[ik];
        valid = std::isfinite(k.x) && std::isfinite(k.y) && std::isfinite(k.z)
            && coefficient_blocks[ik].size() == static_cast<std::size_t>(local_count);
        for (int ib = 0; valid && ib < nbands; ++ib)
        {
            valid = std::isfinite(wg(ik, ib)) && wg(ik, ib) >= 0.0;
        }
        for (const auto value : coefficient_blocks[ik])
        {
            valid = valid && std::isfinite(value.real()) && std::isfinite(value.imag());
        }
    }
    require_world(valid, "Invalid all-k candidate coefficients/weights/layout or unsupported native-C metadata");
    int nk_min = static_cast<int>(nk);
    int nk_max = nk_min;
    int bands_min = nbands;
    int bands_max = nbands;
    Parallel_Reduce::reduce_min(nk_min);
    Parallel_Reduce::reduce_max(nk_max);
    Parallel_Reduce::reduce_min(bands_min);
    Parallel_Reduce::reduce_max(bands_max);
    const std::size_t metadata_stride = 3 + static_cast<std::size_t>(nbands);
    require_world(nk_min == nk_max && bands_min == bands_max
                  && nk <= (static_cast<std::size_t>(std::numeric_limits<int>::max())) / metadata_stride,
                  "Incompatible all-k candidate metadata shapes");
    const std::size_t metadata_count = nk * metadata_stride;
    std::vector<double> metadata;
    metadata.reserve(metadata_count);
    for (std::size_t ik = 0; ik < nk; ++ik)
    {
        metadata.insert(metadata.end(), {kvec_d[ik].x, kvec_d[ik].y, kvec_d[ik].z});
        for (int ib = 0; ib < nbands; ++ib) { metadata.push_back(wg(ik, ib)); }
    }
    require_uniform(metadata); // C itself is distributed and need not match.

    AllKCandidateDmk result;
    try
    {
        result.orbitals.reset(new psi::Psi<std::complex<double>>(nk, layout.ncol_bands, layout.nrow,
                                                               layout.nrow, true));
        result.density.reset(new module_dm::DensityMatrix<std::complex<double>, double>(
            &layout, 1, kvec_d, nk, 1));
        result.density->init_dmr(reference_hr);
        for (std::size_t ik = 0; ik < nk; ++ik)
        {
            result.orbitals->fix_k(ik);
            std::copy(coefficient_blocks[ik].begin(), coefficient_blocks[ik].end(), result.orbitals->get_pointer());
        }
    }
    catch (...) { valid = false; }
    require_world(valid, "Cannot prepare independent all-k candidate Psi/DM/Charge owners");
    module_dm::dm_from_psi(&layout, wg, *result.orbitals, *result.density);
    return result;
}
}
