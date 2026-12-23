#include "gint_interface.h"
#include "panel_response.h"
#include "local_field_window.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "gint_vl.h"
#include "gint_vl_metagga.h"
#include "gint_vl_nspin4.h"
#include "gint_vl_mgga_n4.h"
#include "gint_fvl.h"
#include "gint_fvl_meta.h"
#include "gint_rho.h"
#include "gint_drho.h"
#include "gint_tau.h"
#include "gint_dvlocal.h"

#ifdef __CUDA
#include "gint_vl_gpu.h"
#include "gint_rho_gpu.h"
#include "gint_fvl_gpu.h"
#include "gint_vl_nspin4_gpu.h"
#include "gint_vl_metagga_gpu.h"
#include "gint_vl_mgga_n4_gpu.h"
#include "gint_tau_gpu.h"
#include "gint_fvl_meta_gpu.h"
#endif

namespace ModuleGint
{

void cal_gint_vl(
    const double* vr_eff,
    HContainer<double>* hR)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_gpu gint_vl(vr_eff, hR);
        gint_vl.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        const auto* split = Gint::get_gint_info().paired_grid();
        auto* trial = PanelResponse::active();
        const auto* layout = trial && trial->sampled ? Gint::get_gint_info().trial_layout(trial->native_slab) : nullptr;
        if (layout)
        {
            if (!trial->mapped)
            {
                const auto local = layout->get_localcell_info();
                const auto cell = local->get_unitcell_info();
                trial->mapped = trial->mesh.init(cell->get_nmx(), cell->get_nmy(), layout->fft_planes());
                trial->selected.resize(local->get_mgrids_num());
                const int nz = cell->get_nmz();
                const int ny = cell->get_nmy();
#pragma omp parallel for schedule(static)
                for (int i = 0; i < local->get_mgrids_num(); ++i)
                {
                    const int index = local->get_mgrid_global_idx_1D(i);
                    const int xy = index / nz;
                    trial->selected[i] = trial->mesh.selected(xy / ny, xy % ny, index % nz);
                }
            }
            if (trial->mapped) { vr_eff = trial->mesh.field(vr_eff, trial->predict); }
        }
        auto* field = Gint::get_gint_info().field_trial();
        if (field)
        {
            // The owner has already required one complete k pool. Decide
            // before the first panel or slab collective on all ranks.
            int use = field->prepare(*hR);
            Parallel_Reduce::reduce_min(use);
            if (use)
            {
                field->apply(hR->get_wrapper());
                return;
            }
            field->before(hR->get_wrapper());
        }
        if (split) { vr_eff = split->import_field(vr_eff); }
#endif
        Gint_vl gint_vl(vr_eff, hR);
        gint_vl.cal_gint();
#ifdef __MPI
        if (field) { field->after(hR->get_wrapper()); }
#endif
    }
}

// nspin == 4 case
void cal_gint_vl(
    std::vector<const double*> vr_eff,
    HContainer<std::complex<double>>* hR)
{
    #ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_nspin4_gpu gint_vl_nspin4(vr_eff, hR);
        gint_vl_nspin4.cal_gint();
    } else
    #endif
    {
#ifdef __MPI
        const auto* split = Gint::get_gint_info().paired_grid();
        if (split)
        {
            const int channels = static_cast<int>(vr_eff.size());
            const int points = split->local_points();
            std::vector<double> local_fields(static_cast<std::size_t>(channels) * points, 0.0);
            std::vector<const double*> mapped_vr(channels, nullptr);
            for (int c = 0; c < channels; ++c)
            {
                if (vr_eff[c] != nullptr)
                {
                    double* dst = local_fields.data() + static_cast<std::size_t>(c) * points;
                    split->import_field(vr_eff[c], dst);
                    mapped_vr[c] = dst;
                }
            }
            Gint_vl_nspin4 gint_vl_nspin4(mapped_vr, hR);
            gint_vl_nspin4.cal_gint();
            return;
        }
#endif
        Gint_vl_nspin4 gint_vl_nspin4(vr_eff, hR);
        gint_vl_nspin4.cal_gint();
    }
}

void cal_gint_vl_metagga(
    const double* vr_eff,
    const double* vfork,
    HContainer<double>* hR)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_metagga_gpu gint_vl_metagga(vr_eff, vfork, hR);
        gint_vl_metagga.cal_gint();
    } else
#endif
    {
        Gint_vl_metagga gint_vl_metagga(vr_eff, vfork, hR);
        gint_vl_metagga.cal_gint();
    }
}

// nspin == 4 case
void cal_gint_vl_metagga(
    std::vector<const double*> vr_eff,
    std::vector<const double*> vofk,
    HContainer<std::complex<double>>* hR)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_vl_metagga_nspin4_gpu gint_vl_metagga_nspin4(vr_eff, vofk, hR);
        gint_vl_metagga_nspin4.cal_gint();
    } else
#endif
    {
        Gint_vl_metagga_nspin4 gint_vl_metagga_nspin4(vr_eff, vofk, hR);
        gint_vl_metagga_nspin4.cal_gint();
    }
}

void cal_gint_rho(
    const std::vector<HContainer<double>*>& dm_vec,
    const int nspin,
    double **rho,
    bool is_dm_symm)
{
    #ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_rho_gpu gint_rho(dm_vec, nspin, rho, is_dm_symm);
        gint_rho.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        const auto* split = Gint::get_gint_info().paired_grid();
        auto* trial = PanelResponse::active();
        const bool sampled = nspin == 1 && trial && trial->sampled && trial->mapped;
        if (sampled)
        {
            double* local = split ? split->begin_density() : trial->mesh.increment();
            Gint_rho mapped(dm_vec, nspin, &local, is_dm_symm);
            mapped.cal_gint();
            if (split) { split->export_density(trial->mesh.increment()); }
            trial->mesh.add_density(rho[0], trial->predict);
            return;
        }
        if (split)
        {
            const int points = split->local_points();
            std::vector<double> local_rho(static_cast<std::size_t>(nspin) * points, 0.0);
            std::vector<double*> mapped_rho(nspin, nullptr);
            for (int is = 0; is < nspin; ++is)
            {
                if (rho[is] != nullptr)
                {
                    mapped_rho[is] = local_rho.data() + static_cast<std::size_t>(is) * points;
                }
            }
            Gint_rho mapped(dm_vec, nspin, mapped_rho.data(), is_dm_symm);
            mapped.cal_gint();
            for (int is = 0; is < nspin; ++is)
            {
                if (rho[is] != nullptr)
                {
                    split->export_density(mapped_rho[is], rho[is]);
                }
            }
            return;
        }
#endif
        Gint_rho gint_rho(dm_vec, nspin, rho, is_dm_symm);
        gint_rho.cal_gint();
    }
}

void cal_gint_drho(
    const std::vector<HContainer<double>*>& dm_vec,
    const int nspin,
    double** drho_x,
    double** drho_y,
    double** drho_z)
{
    // CPU/fp64 only: set_phi_dphi provides double-precision gradients (no GPU/fp32 path).
    Gint_drho gint_drho(dm_vec, nspin, drho_x, drho_y, drho_z);
    gint_drho.cal_gint();
}

void cal_gint_tau(        
    const std::vector<HContainer<double>*>& dm_vec,
    const int nspin,
    double** tau)
{
    #ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_tau_gpu gint_tau(dm_vec, nspin, tau);
        gint_tau.cal_gint();
    } else
    #endif
    {
        Gint_tau gint_tau(dm_vec, nspin, tau);
        gint_tau.cal_gint();
    }
}

void cal_gint_fvl(
    const int nspin,
    const std::vector<const double*>& vr_eff,
    const std::vector<HContainer<double>*>& dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix* fvl,
    ModuleBase::matrix* svl)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_fvl_gpu gint_fvl_gpu(nspin, vr_eff, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_gpu.cal_gint();
    } else
#endif
    {
#ifdef __MPI
        const auto* split = Gint::get_gint_info().paired_grid();
        if (split)
        {
            const int channels = static_cast<int>(vr_eff.size());
            const int points = split->local_points();
            std::vector<double> local_fields(static_cast<std::size_t>(channels) * points, 0.0);
            std::vector<const double*> mapped_vr(channels, nullptr);
            for (int c = 0; c < channels; ++c)
            {
                if (vr_eff[c] != nullptr)
                {
                    double* dst = local_fields.data() + static_cast<std::size_t>(c) * points;
                    split->import_field(vr_eff[c], dst);
                    mapped_vr[c] = dst;
                }
            }
            Gint_fvl mapped(nspin, mapped_vr, dm_vec, isforce, isstress, fvl, svl);
            mapped.cal_gint();
            return;
        }
#endif
        Gint_fvl gint_fvl(nspin, vr_eff, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl.cal_gint();
    }
}

void cal_gint_fvl_meta(
    const int nspin,
    const std::vector<const double*>& vr_eff,
    const std::vector<const double*>& vofk,
    const std::vector<HContainer<double>*>& dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix* fvl,
    ModuleBase::matrix* svl)
{
#ifdef __CUDA
    if(Gint::get_gint_info().use_gpu())
    {
        Gint_fvl_meta_gpu gint_fvl_meta(nspin, vr_eff, vofk, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_meta.cal_gint();
    } else
#endif
    {
        Gint_fvl_meta gint_fvl_meta(nspin, vr_eff, vofk, dm_vec, isforce, isstress, fvl, svl);
        gint_fvl_meta.cal_gint();
    }
}

void cal_dvlocal_R_sparse(
    const int nspin,
    const int npol,
    const int current_spin,
    const int nlocal,
    const double sparse_thr,
    const double* vr_eff,
    const Parallel_Orbitals& pv,
    const UnitCell& ucell,
    const Grid_Driver& gdriver,
    LCAO_HS_Arrays& hs_arrays)
{
    Gint_dvlocal gint_dvlocal(vr_eff, nspin, npol);
    gint_dvlocal.cal_dvlocal();
    gint_dvlocal.cal_dvlocal_R_sparse(
        nspin, current_spin, nlocal, sparse_thr,
        pv, ucell, gdriver, hs_arrays);
}

} // namespace ModuleGint
