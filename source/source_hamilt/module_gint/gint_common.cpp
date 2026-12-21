#include "source_lcao/module_rt/scalar_trial.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <new>
#include <tuple>
#include "source_lcao/module_rt/accepted.h"
#include "source_lcao/module_rt/route.h"
#include "fstream"
#include "gint_common.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_base/tool_quit.h"
#include <cassert>
#include <type_traits>

#ifdef __MPI
#include "source_base/module_external/blacs_connector.h"
#include <mpi.h>
#endif

namespace ModuleGint
{

template<typename Tout, typename Tin>
void cast_hcontainer_values(const HContainer<Tin>& src, HContainer<Tout>& dst)
{
    if (src.get_ijr_info() != dst.get_ijr_info()
        || src.is_gamma_only() != dst.is_gamma_only()
        || src.get_nnr() != dst.get_nnr())
    {
        ModuleBase::WARNING_QUIT("cast_hcontainer_values", "Source and destination HContainer shapes do not match.");
    }

    const Tin* src_values = src.get_wrapper();
    Tout* dst_values = dst.get_wrapper();
    if (src_values == nullptr || dst_values == nullptr)
    {
        ModuleBase::WARNING_QUIT("cast_hcontainer_values", "HContainer data buffer is not allocated.");
    }

    const size_t nnr = src.get_nnr();
    for (size_t i = 0; i < nnr; ++i)
    {
        dst_values[i] = static_cast<Tout>(src_values[i]);
    }
}

template<typename Tout, typename Tin>
HContainer<Tout> make_cast_hcontainer(const HContainer<Tin>& src)
{
    const auto ijr_info = src.get_ijr_info();

    if (src.get_paraV() != nullptr)
    {
        HContainer<Tout> dst(src.get_paraV(), nullptr, &ijr_info);
        if (src.is_gamma_only())
        {
            dst.fix_gamma();
        }
        cast_hcontainer_values(src, dst);
        return dst;
    }

    HContainer<Tout> dst(static_cast<int>(src.get_sparse_ap().size()));
    if (src.is_gamma_only())
    {
        dst.fix_gamma();
    }
    for (int iap = 0; iap < src.size_atom_pairs(); ++iap)
    {
        const auto& src_ap = src.get_atom_pair(iap);
        hamilt::AtomPair<Tout> dst_ap(src_ap.get_atom_i(), src_ap.get_atom_j());
        dst_ap.set_size(src_ap.get_col_size(), src_ap.get_row_size());
        for (int ir = 0; ir < src_ap.get_R_size(); ++ir)
        {
            const auto r_index = src_ap.get_R_index(ir);
            dst_ap.get_HR_values(r_index.x, r_index.y, r_index.z);
        }
        dst.insert_pair(dst_ap);
    }
    dst.allocate(nullptr, false);
    cast_hcontainer_values(src, dst);
    return dst;
}

template<typename T>
void compose_hr_gint(HContainer<T>& hr_gint)
{
    ModuleBase::TITLE("Gint", "compose_hr_gint");
    ModuleBase::timer::start("Gint", "compose_hr_gint");
    for (int iap = 0; iap < hr_gint.size_atom_pairs(); iap++)
    {
        auto& ap = hr_gint.get_atom_pair(iap);
        const int iat1 = ap.get_atom_i();
        const int iat2 = ap.get_atom_j();
        if (iat1 > iat2)
        {
            // fill lower triangle matrix with upper triangle matrix
            // the upper <IJR> is <iat2, iat1>
            const hamilt::AtomPair<T>* upper_ap = hr_gint.find_pair(iat2, iat1);
            const hamilt::AtomPair<T>* lower_ap = hr_gint.find_pair(iat1, iat2);
#ifdef __DEBUG
            assert(upper_ap != nullptr);
#endif
            for (int ir = 0; ir < ap.get_R_size(); ir++)
            {
                auto R_index = ap.get_R_index(ir);
                auto upper_mat = upper_ap->find_matrix(-R_index);
                auto lower_mat = lower_ap->find_matrix(R_index);
                for (int irow = 0; irow < upper_mat->get_row_size(); ++irow)
                {
                    for (int icol = 0; icol < upper_mat->get_col_size(); ++icol)
                    {
                        lower_mat->get_value(icol, irow) = upper_mat->get_value(irow, icol);
                    }
                }
            }
        }
    }
    ModuleBase::timer::end("Gint", "compose_hr_gint");
}

template <typename T>
void hr_gint_to_hR(const HContainer<T>& hr_gint, HContainer<T>& hR)
{
    ModuleBase::TITLE("Gint", "hr_gint_to_hR");
    ModuleBase::timer::start("Gint", "hr_gint_to_hR");
#ifdef __MPI
    int size = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size == 1)
    {
        hR.add(hr_gint);
    }
    else
    {
        hamilt::transferSerials2Parallels(hr_gint, &hR);
    }
#else
    hR.add(hr_gint);
#endif
    ModuleBase::timer::end("Gint", "hr_gint_to_hR");
}


// Spin indices are interleaved inside each atom's orbital block. Form
// H = V0 I + B.sigma once on the grid owner, then transfer the whole block.
void merge_hr_part_to_hR(const std::vector<HContainer<double>>& parts,
                         HContainer<std::complex<double>>* hR,
                         const GintInfo& info)
{
    ModuleBase::TITLE("Gint_k", "transfer_pvpR");
    ModuleBase::timer::start("Gint_k", "transfer_pvpR");

    auto* owner = ac::OperatorScope::current();
    const bool route = owner && info.get_domag();
    if (route && !owner->compare_grid())
    {
        grid_transfer::cache(*owner).write(*owner, parts, *hR, false);
        ModuleBase::timer::end("Gint_k","transfer_pvpR");
        return;
    }
    const auto trial_start=ac::now();
    using Complex = std::complex<double>;
    auto packed = info.get_hr<Complex>(2);
    const bool transverse = info.get_domag();
    for (int pair = 0; pair < packed.size_atom_pairs(); ++pair)
    {
        auto& target = packed.get_atom_pair(pair);
        const int i = target.get_atom_i();
        const int j = target.get_atom_j();
        if (i > j) { continue; }
        for (int image = 0; image < target.get_R_size(); ++image)
        {
            const auto R = target.get_R_index(image);
            auto* upper = target.find_matrix(R);
            const auto* v0 = parts[0].find_matrix(i, j, R);
            const auto* bx = transverse ? parts[1].find_matrix(i, j, R) : nullptr;
            const auto* by = transverse ? parts[2].find_matrix(i, j, R) : nullptr;
            const auto* bz = parts[3].find_matrix(i, j, R);
            for (int row = 0; row < v0->get_row_size(); ++row)
            {
                for (int col = 0; col < v0->get_col_size(); ++col)
                {
                    const double v = v0->get_value(row, col);
                    const double z = bz->get_value(row, col);
                    upper->get_value(2*row, 2*col) = v + z;
                    upper->get_value(2*row+1, 2*col+1) = v - z;
                    if (transverse)
                    {
                        const Complex flip(bx->get_value(row, col), -by->get_value(row, col));
                        upper->get_value(2*row, 2*col+1) = flip;
                        upper->get_value(2*row+1, 2*col) = std::conj(flip);
                    }
                }
            }
            if (i == j) { continue; }
            auto* lower = packed.find_matrix(j, i, -R);
            // The adjoint swaps both orbital and spin indices.
            for (int row = 0; row < upper->get_row_size(); ++row)
            {
                for (int col = 0; col < upper->get_col_size(); ++col)
                {
                    lower->get_value(col, row) = std::conj(upper->get_value(row, col));
                }
            }
        }
    }

    if (transverse) { hR->set_zero(); }
    else
    {
        // Preserve unrelated spin-flip terms when only the two spin diagonals are requested.
        const auto* layout = hR->get_paraV();
        for (int pair = 0; pair < hR->size_atom_pairs(); ++pair)
        {
            auto& ap = hR->get_atom_pair(pair);
            for (int row = 0; row < ap.get_row_size(); ++row)
            {
                const int source = layout ? layout->local2global_row(ap.get_begin_row()+row) : row;
                for (int col = 0; col < ap.get_col_size(); ++col)
                {
                    const int target = layout ? layout->local2global_col(ap.get_begin_col()+col) : col;
                    if ((source % 2) != (target % 2)) { continue; }
                    for (int image = 0; image < ap.get_R_size(); ++image)
                    {
                        ap.get_pointer(image)[row*ap.get_col_size()+col] = 0.0;
                    }
                }
            }
        }
    }
    hr_gint_to_hR(packed, *hR);

    if(route){
        auto& plan = grid_transfer::cache(*owner);
        plan.control += ac::now() - trial_start;
        plan.write(*owner, parts, *hR, true);
    }
    ModuleBase::timer::end("Gint_k", "transfer_pvpR");
}

// C++11-compatible helpers for dm_2d_to_gint:
// SFINAE (enable_if) to select same-type vs cross-type code paths at compile time.

#ifdef __MPI
namespace
{
struct CopyRange
{
    const double* source;
    double* target;
    int count;
};

// The grid may contain only a subset of the images. Resolve every tile
// against the actual row/column starts and its signed lattice translation.
bool scalar_ranges(const module_rt::ScalarTrial& trial, const HContainer<double>& host,
                   HContainer<double>& grid, std::vector<CopyRange>& ranges)
{
    const auto* pv = host.get_paraV();
    if (trial.source != &host || !pv || !pv->iat2iwt_ || host.is_gamma_only() || grid.is_gamma_only()
        || !trial.pairs || !trial.values) { return false; }
    using Key = std::pair<int, int>;
    std::map<Key, const module_rt::ZonePair*> blocks;
    for (const auto& pair : *trial.pairs)
    {
        blocks.emplace(Key(pair.row, pair.col), &pair);
    }
    std::size_t covered = 0;
    for (int p = 0; p < grid.size_atom_pairs(); ++p)
    {
        auto& local = grid.get_atom_pair(p);
        const int row = pv->iat2iwt_[local.get_atom_i()];
        const int col = pv->iat2iwt_[local.get_atom_j()];
        const auto found = blocks.find(Key(row, col));
        if (found == blocks.end()) { return false; }
        const auto& pair = *found->second;
        if (pair.rows != local.get_row_size() || pair.cols != local.get_col_size()) { return false; }
        const int count = pair.rows * pair.cols;
        for (int i = 0; i < local.get_R_size(); ++i)
        {
            const auto r = local.get_R_index(i);
            const auto& images = pair.images;
            const auto it = std::lower_bound(images.begin(), images.end(), r,
                [](const module_rt::ZoneImage& x, const module_rt::ZoneImage& y) {
                    return std::tie(x.x, x.y, x.z) < std::tie(y.x, y.y, y.z);
                });
            if (it == images.end() || it->x != r.x || it->y != r.y || it->z != r.z) { return false; }
            const auto offset = pair.offset + std::size_t(it - images.begin()) * count;
            if (offset + count > trial.values->size() || !local.get_pointer(i)) { return false; }
            ranges.push_back({trial.values->data() + offset, local.get_pointer(i), count});
            covered += count;
        }
    }
    return covered == grid.get_nnr();
}

bool from_scalar_trial(const HContainer<double>& host, HContainer<double>& grid)
{
    auto* view = module_rt::ScalarTrial::active();
    if (!view || !view->source) { return false; }
    const auto start = ac::now();
    std::vector<CopyRange> ranges;
    int failed = 0;
    try
    {
        failed = !scalar_ranges(*view, host, grid, ranges);
    }
    catch (const std::bad_alloc&) { failed = 1; }
    const auto comm = view->source->get_paraV()->comm();
    view->source = nullptr;
    Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, comm);
    if (failed)
    {
        std::cout << "RT_GRID_D active=0" << std::endl;
        return false;
    }
    double error = 0.0;
    if (view->check)
    {
        // Check the actual local image stream and leave the reference in place.
        hamilt::transferParallels2Serials(host, &grid);
        for (const auto& range : ranges)
        {
            for (int i = 0; i < range.count; ++i)
            {
                const double d = std::abs(range.source[i] - range.target[i]);
                error = std::isfinite(d) ? std::max(error, d) : std::numeric_limits<double>::infinity();
            }
        }
        Parallel_Reduce::reduce_comm_in_place(&error, 1, MPI_MAX, comm);
    }
    else
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t i = 0; i < ranges.size(); ++i)
        {
            const auto& range = ranges[i];
            std::copy_n(range.source, range.count, range.target);
        }
    }
    std::cout << "RT_GRID_D active=1 elements=" << grid.get_nnr() << " ranges=" << ranges.size()
              << " elapsed=" << ac::now() - start << " check=" << view->check << " max_abs=" << error << std::endl;
    return true;
}
} // namespace
#endif

// Same-type path (TGint == TDM): transfer directly
template<typename TGint, typename TDM>
typename std::enable_if<std::is_same<TGint, TDM>::value>::type
gather_dm(const HContainer<TDM>& dm_src, HContainer<TGint>& dm_dst,
          const GintInfo& /*gint_info*/)
{
#ifdef __MPI
    hamilt::transferParallels2Serials(dm_src, &dm_dst);
#else
    dm_dst.set_zero();
    dm_dst.add(dm_src);
#endif
}

#ifdef __MPI
void gather_dm(const HContainer<double>& dm_src, HContainer<double>& dm_dst, const GintInfo&)
{
    if (!from_scalar_trial(dm_src, dm_dst)) { hamilt::transferParallels2Serials(dm_src, &dm_dst); }
}
#endif

// Cross-type path (TGint != TDM): gather into a temp of TDM, then cast
template<typename TGint, typename TDM>
typename std::enable_if<!std::is_same<TGint, TDM>::value>::type
gather_dm(const HContainer<TDM>& dm_src, HContainer<TGint>& dm_dst,
          const GintInfo& gint_info)
{
    HContainer<TDM> dm_tmp = gint_info.get_hr<TDM>();
#ifdef __MPI
    hamilt::transferParallels2Serials(dm_src, &dm_tmp);
#else
    dm_tmp.set_zero();
    dm_tmp.add(dm_src);
#endif
    cast_hcontainer_values(dm_tmp, dm_dst);
}

void gather_pauli_dm(const GintInfo& info, const HContainer<double>& source, HContainer<double>& grid)
{

    auto* owner = ac::OperatorScope::current();
    if (owner && owner->transfer && owner->transfer->full) { owner->transfer->read(*owner, source, grid); }
    else { gather_dm(source, grid, info); }
}

// gint_info should not have been a parameter, but it was added to initialize dm_gint_full
// In the future, we might try to remove the gint_info parameter
template<typename TGint, typename TDM>
void dm_2d_to_gint(
    const GintInfo& gint_info,
    const std::vector<HContainer<TDM>*>& dm,
    std::vector<HContainer<TGint>>& dm_gint)
{
    ModuleBase::TITLE("Gint", "dm_2d_to_gint");
    ModuleBase::timer::start("Gint", "dm_2d_to_gint");

    if (gint_info.get_nspin() != 4)
    {
        // dm_gint.size() usually equals to the configured nspin,
        // but there is exception within source_lcao/module_lr
        for (int is = 0; is < dm_gint.size(); is++)
        {
            gather_dm(*dm[is], dm_gint[is], gint_info);
        }
    }
    else
    {
        // Transfer the native tile once. Every grid owner now has both spin
        // rows and columns, independent of how BLACS split them at the source.
        auto packed = gint_info.get_hr<TDM>(2);
        gather_dm(*dm[0], packed, gint_info);
        for (int pair = 0; pair < packed.size_atom_pairs(); ++pair)
        {
            const auto& source = packed.get_atom_pair(pair);
            const int i = source.get_atom_i();
            const int j = source.get_atom_j();
            for (int image = 0; image < source.get_R_size(); ++image)
            {
                const auto R = source.get_R_index(image);
                const auto* in = source.find_matrix(R);
                for (int spin = 0; spin < 4; ++spin)
                {
                    auto* out = dm_gint[spin].find_matrix(i, j, R);
                    for (int row = 0; row < out->get_row_size(); ++row)
                    {
                        for (int col = 0; col < out->get_col_size(); ++col)
                        {
                            out->get_value(row, col) = static_cast<TGint>(in->get_value(2*row+spin/2, 2*col+spin%2));
                        }
                    }
                }
            }
        }
    }
    ModuleBase::timer::end("Gint", "dm_2d_to_gint");
}

int globalIndex(int localindex, int nblk, int nprocs, int myproc)
{
    const int iblock = localindex / nblk;
    const int gIndex = (iblock * nprocs + myproc) * nblk + localindex % nblk;
    return gIndex;
}

int localIndex(int globalindex, int nblk, int nprocs, int& myproc)
{
    myproc = int((globalindex % (nblk * nprocs)) / nblk);
    return int(globalindex / (nblk * nprocs)) * nblk + globalindex % nblk;
}

template <typename T>
void wfc_2d_to_gint(const T* wfc_2d,
                    int nbands,  // needed if MPI is disabled
                    int nlocal,  // needed if MPI is disabled
                    const Parallel_Orbitals& pv,
                    T* wfc_gint,
                    const GintInfo& gint_info)
{
    ModuleBase::TITLE("Gint", "wfc_2d_to_gint");
    ModuleBase::timer::start("Gint", "wfc_2d_to_gint");

    const int requested_nbands = nbands;
#ifdef __MPI
    // dimension related
    nlocal = pv.desc_wfc[2];
    nbands = pv.desc_wfc[3];

    const std::vector<int>& trace_lo = gint_info.get_trace_lo();
    const int lgd = gint_info.get_lgd();

    // MPI and memory related
    const int mem_stride = 1;
    int mpi_info = 0;

    // get the rank of the current process
    int rank = 0;
    MPI_Comm_rank(pv.comm(), &rank);

    // calculate the maximum number of nlocal over all processes in pv.comm() range
    long buf_size = 0;
    mpi_info = MPI_Reduce(&pv.nloc_wfc, &buf_size, 1, MPI_LONG, MPI_MAX, 0, pv.comm());
    mpi_info = MPI_Bcast(&buf_size, 1, MPI_LONG, 0, pv.comm()); // get and then broadcast
    std::vector<T> wfc_block(buf_size);

    // this quantity seems to have the value returned by function numroc_ in ScaLAPACK?
    int naroc[2];

    // for BLACS broadcast
    char scope = 'A';
    char top = ' ';

    // loop over all processors
    for (int iprow = 0; iprow < pv.dim0; ++iprow)
    {
        for (int ipcol = 0; ipcol < pv.dim1; ++ipcol)
        {
            if (pv.blacs_in_this_processor(iprow, ipcol))
            {
                BlasConnector::copy(pv.nloc_wfc, wfc_2d, mem_stride, wfc_block.data(), mem_stride);
                naroc[0] = pv.nrow;
                naroc[1] = pv.ncol_bands;
                Cxgebs2d(pv.blacs_ctxt, &scope, &top, 2, 1, naroc, 2);
                Cxgebs2d(pv.blacs_ctxt, &scope, &top, buf_size, 1, wfc_block.data(), buf_size);
            }
            else
            {
                Cxgebr2d(pv.blacs_ctxt, &scope, &top, 2, 1, naroc, 2, iprow, ipcol);
                Cxgebr2d(pv.blacs_ctxt, &scope, &top, buf_size, 1, wfc_block.data(), buf_size, iprow, ipcol);
            }

            // then use it to set the wfc_grid.
            const int nb = pv.nb;
            const int dim0 = pv.dim0;
            const int dim1 = pv.dim1;
            for (int j = 0; j < naroc[1]; ++j)
            {
                int igcol = globalIndex(j, nb, dim1, ipcol);
                if (igcol >= requested_nbands)
                {
                    continue;
                }
                for (int i = 0; i < naroc[0]; ++i)
                {
                    int igrow = globalIndex(i, nb, dim0, iprow);
                    int mu_local = trace_lo[igrow];
                    if (wfc_gint && mu_local >= 0)
                    {
                        assert(mu_local < lgd);
                        wfc_gint[igcol * lgd + mu_local] = wfc_block[j * naroc[0] + i];
                    }
                }
            }
            // this operation will let all processors have the same wfc_grid
        }
    }
#else
    for (int i = 0; i < nbands; ++i)
    {
        for (int j = 0; j < nlocal; ++j)
        {
            wfc_gint[i * nlocal + j] = wfc_2d[i * nlocal + j];
        }
    }
#endif
    ModuleBase::timer::end("Gint", "wfc_2d_to_gint");
}

template void compose_hr_gint(HContainer<double>& hr_gint);
template void compose_hr_gint(HContainer<float>& hr_gint);
template void hr_gint_to_hR(
    const HContainer<double>& hr_gint,
    HContainer<double>& hR);
template void hr_gint_to_hR(
    const HContainer<std::complex<double>>& hr_gint,
    HContainer<std::complex<double>>& hR);
template void cast_hcontainer_values(
    const HContainer<double>& src,
    HContainer<float>& dst);
template void cast_hcontainer_values(
    const HContainer<float>& src,
    HContainer<double>& dst);
template HContainer<float> make_cast_hcontainer(const HContainer<double>& src);
template HContainer<double> make_cast_hcontainer(const HContainer<float>& src);
template void dm_2d_to_gint(
    const GintInfo& gint_info,
    const std::vector<HContainer<double>*>& dm,
    std::vector<HContainer<double>>& dm_gint);
template void dm_2d_to_gint(
    const GintInfo& gint_info,
    const std::vector<HContainer<double>*>& dm,
    std::vector<HContainer<float>>& dm_gint);
template void dm_2d_to_gint(
    const GintInfo& gint_info,
    const std::vector<HContainer<std::complex<double>>*>& dm,
    std::vector<HContainer<std::complex<double>>>& dm_gint);
template void wfc_2d_to_gint(
    const double* wfc_2d,
    int nbands,
    int nlocal,
    const Parallel_Orbitals& pv,
    double* wfc_grid,
    const GintInfo& gint_info);
template void wfc_2d_to_gint(
    const std::complex<double>* wfc_2d,
    int nbands,
    int nlocal,
    const Parallel_Orbitals& pv,
    std::complex<double>* wfc_grid,
    const GintInfo& gint_info);
}
