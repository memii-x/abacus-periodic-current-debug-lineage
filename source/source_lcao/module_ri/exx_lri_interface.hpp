#ifndef EXX_LRI_INTERFACE_HPP
#define EXX_LRI_INTERFACE_HPP
#include "exx_lri_interface.h"
#include "hybrid_image_domain.h"
#include "native_exx_endpoint.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/unitcell.h"
#include "source_base/formatter.h"
#include "source_base/parallel_common.h"
#include "source_estate/elecstate_lcao.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_hs/hs_sparse_io.h"
#include "source_base/module_out/csr_reader.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_restart/restart.h"
#include "source_io/module_restart/restart_exx_csr.h"
#include "source_lcao/module_operator_lcao/op_exx_lcao.h"
#include "source_lcao/module_ri/exx_abfs_jle.h"

#include <stdexcept>
#include <string>
#include <sys/time.h>
#include <cstdio>
#include <fstream>

namespace RI_2D_Comm
{
inline std::vector<NativeExxKernelSpec> collect_native_exx_kernel_specs(
    const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>& coulomb_param)
{
    std::vector<NativeExxKernelSpec> specs;
    for (const auto& entry : coulomb_param)
    {
        int kernel_type = 0;
        if (entry.first == Conv_Coulomb_Pot_K::Coulomb_Type::Erfc)
        {
            kernel_type = 1;
        }
        else if (entry.first == Conv_Coulomb_Pot_K::Coulomb_Type::Fock)
        {
            kernel_type = 2;
        }
        else
        {
            kernel_type = 3 + static_cast<int>(entry.first);
        }
        for (const auto& param : entry.second)
        {
            NativeExxKernelSpec spec;
            spec.kernel_type = kernel_type;
            const auto sit = param.find("singularity_correction");
            if (sit != param.end())
            {
                spec.singularity = sit->second;
            }
            const auto ait = param.find("alpha");
            if (ait != param.end() && !ait->second.empty())
            {
                spec.alpha = std::stod(ait->second);
            }
            const auto oit = param.find("omega");
            if (oit != param.end() && !oit->second.empty())
            {
                spec.omega = std::stod(oit->second);
            }
            specs.push_back(std::move(spec));
        }
    }
    return specs;
}

inline NativeExxIdentity native_exx_identity(
    const UnitCell& cell, const K_Vectors& grid,
    const Parallel_Orbitals& pv, const ExxDensityFrame& frame,
    const double alpha, const double omega,
    const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>& coulomb_param)
{
    NativeExxIdentity key;
    key.layout = {frame.electronic_step, pv.get_global_row_size(), pv.get_global_col_size(),
                  pv.get_row_size(), pv.get_col_size(), pv.get_block_size(), pv.get_dim0(), pv.get_dim1(),
                  pv.get_coord_row(), pv.get_coord_col(), grid.get_nks(), cell.nat};
    for (int i = 0; i < pv.get_row_size(); ++i) { key.layout.push_back(pv.local2global_row(i)); }
    for (int i = 0; i < pv.get_col_size(); ++i) { key.layout.push_back(pv.local2global_col(i)); }
    key.geometry_field = {frame.source_A_ha.x, frame.source_A_ha.y, frame.source_A_ha.z, alpha, omega, cell.lat0,
        cell.latvec.e11, cell.latvec.e12, cell.latvec.e13,
        cell.latvec.e21, cell.latvec.e22, cell.latvec.e23,
        cell.latvec.e31, cell.latvec.e32, cell.latvec.e33};
    for (const auto& k : grid.kvec_d)
    {
        key.geometry_field.insert(key.geometry_field.end(), {k.x, k.y, k.z});
    }
    for (int it = 0; it < cell.ntype; ++it)
    {
        key.layout.push_back(cell.atoms[it].na);
        key.layout.push_back(cell.atoms[it].nw);
        for (int ia = 0; ia < cell.atoms[it].na; ++ia)
        {
            const auto& tau = cell.atoms[it].tau[ia];
            key.geometry_field.insert(key.geometry_field.end(), {tau.x, tau.y, tau.z});
        }
    }
    append_native_exx_kernel_specs(key, collect_native_exx_kernel_specs(coulomb_param));
    return key;
}

inline std::vector<double> exx_geometry_signature(const UnitCell& cell)
{
    std::vector<double> sig;
    sig.reserve(10 + 3 * static_cast<std::size_t>(cell.nat));
    sig.push_back(cell.lat0);
    sig.push_back(cell.latvec.e11);
    sig.push_back(cell.latvec.e12);
    sig.push_back(cell.latvec.e13);
    sig.push_back(cell.latvec.e21);
    sig.push_back(cell.latvec.e22);
    sig.push_back(cell.latvec.e23);
    sig.push_back(cell.latvec.e31);
    sig.push_back(cell.latvec.e32);
    sig.push_back(cell.latvec.e33);
    for (int it = 0; it < cell.ntype; ++it)
    {
        for (int ia = 0; ia < cell.atoms[it].na; ++ia)
        {
            const auto& tau = cell.atoms[it].tau[ia];
            sig.push_back(tau.x);
            sig.push_back(tau.y);
            sig.push_back(tau.z);
        }
    }
    return sig;
}
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::write_native_endpoint(
    const std::string& directory, const UnitCell& cell, const K_Vectors& grid,
    const Parallel_Orbitals& layout, const ExxDensityFrame& frame,
    const double exchange_energy) const
{
    const std::string path = directory + "/RT_EXX_ENDPOINT_" + std::to_string(frame.electronic_step)
        + "_" + std::to_string(layout.get_coord_row())
        + "_" + std::to_string(layout.get_coord_col()) + ".bin";
    const std::string temporary = path + ".tmp";
    int failed = 0;
    try
    {
        std::ofstream stream(temporary, std::ios::binary | std::ios::trunc);
        stream.exceptions(std::ios::failbit | std::ios::badbit);
        RI_2D_Comm::NativeExxEndpoint<Tdata> endpoint;
        endpoint.identity = RI_2D_Comm::native_exx_identity(cell, grid, layout, frame,
            this->info_global.hybrid_alpha, this->info_global.hse_omega,
            this->info_global.coulomb_param);
        endpoint.energy = exchange_energy / this->info_global.hybrid_alpha;
        // LibRI tensors share immutable storage while the synchronous writer runs.
        endpoint.exchange = this->get_Hexxs();
        endpoint.write(stream);
        stream.close();
        if (std::rename(temporary.c_str(), path.c_str()) != 0) { failed = 1; }
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_all(failed);
    if (failed) { throw std::runtime_error("Cannot write HSE endpoint checkpoint"); }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::read_native_endpoint(
    const std::string& directory, const UnitCell& cell, const K_Vectors& grid,
    const Parallel_Orbitals& layout, const ExxDensityFrame& frame)
{
    const std::string path = directory + "/RT_EXX_ENDPOINT_" + std::to_string(frame.electronic_step)
        + "_" + std::to_string(layout.get_coord_row())
        + "_" + std::to_string(layout.get_coord_col()) + ".bin";
    RI_2D_Comm::NativeExxEndpoint<Tdata> endpoint;
    int failed = 0;
    try
    {
        std::ifstream stream(path, std::ios::binary);
        const auto expected = RI_2D_Comm::native_exx_identity(cell, grid, layout, frame,
            this->info_global.hybrid_alpha, this->info_global.hse_omega,
            this->info_global.coulomb_param);
        endpoint = RI_2D_Comm::NativeExxEndpoint<Tdata>::read(stream, expected);
        const int spin_blocks = cell.get_npol() * cell.get_npol();
        if (endpoint.exchange.size() != static_cast<std::size_t>(spin_blocks)) { failed = 1; }
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_all(failed);
    if (failed)
    {
        throw std::runtime_error("Missing, damaged or mismatched RT_EXX_ENDPOINT checkpoint; use matching HSE files and MPI layout");
    }
    this->get_Hexxs().swap(endpoint.exchange);
    this->exx_ptr->Eexx = endpoint.energy;
    this->native_endpoint_energy_ = endpoint.energy;
    this->native_endpoint_frame_ = frame;
    this->fixed_density_cache_valid_ = false;
    this->fixed_density_cache_dmk_.clear();
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::init(const MPI_Comm &mpi_comm,
                                       const UnitCell &ucell,
                                       const K_Vectors &kv,
                                       const LCAO_Orbitals& orb)
{
    ModuleBase::TITLE("Exx_LRI_Interface","init");
    this->exx_ptr->init(mpi_comm, ucell, kv, orb);
    this->flag_finish.init = true;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_ions(const UnitCell& ucell, const bool write_cv)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_ions");
    if(!this->flag_finish.init)
        { throw std::runtime_error("Exx init unfinished when "+std::string(__FILE__)+" line "+std::to_string(__LINE__)); }
    this->exx_ptr->cal_exx_ions(ucell, write_cv);
    if (this->rt_density_restoration_ && this->exx_ptr->info.exx_symmetry_realspace
        && this->rt_density_restoration_->permitted_operations.size() > 1)
    {
        const auto& period = this->exx_ptr->hybrid_images_period();
        if (this->rt_sector_period_ != period)
        {
            this->symrot_.prepare_unitary_realspace(ucell, period,
                this->rt_density_restoration_->permitted_operations);
            this->rt_sector_period_ = period;
            std::size_t irreducible_count = 0;
            for (const auto& entry : this->symrot_.get_irreducible_sector())
            {
                irreducible_count += entry.second.size();
            }
            int rank_count = 0;
            int rank = 0;
            Parallel_Reduce::communicator_info(this->exx_ptr->mpi_comm, rank_count, rank);
            if (rank == 0)
            {
                const std::size_t atom_pairs = static_cast<std::size_t>(ucell.nat) * ucell.nat;
                const std::size_t full_count = atom_pairs * period[0] * period[1] * period[2];
                std::cout << "RT_EXX_SECTOR operations=" << this->rt_density_restoration_->permitted_operations.size()
                          << " full_objects=" << full_count << " representatives=" << irreducible_count
                          << " image_period=" << period[0] << "," << period[1] << "," << period[2] << std::endl;
            }
        }
    }
    this->flag_finish.ions = true;
    this->static_unitary_sector_active_ = false;
    if (this->fixed_density_cache_valid_)
    {
        const std::vector<double> current_geom = RI_2D_Comm::exx_geometry_signature(ucell);
        if (current_geom != this->fixed_density_cache_geometry_)
        {
            this->fixed_density_cache_valid_ = false;
            this->fixed_density_cache_dmk_.clear();
            this->fixed_density_cache_geometry_.clear();
        }
    }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_elec(const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
                                               const UnitCell& ucell,
                                               const Parallel_Orbitals& pv,
                                               const ModuleSymmetry::Symmetry_rotation* p_symrot)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_elec");
    if(!this->flag_finish.init || !this->flag_finish.ions)
        { throw std::runtime_error("Exx init unfinished when "+std::string(__FILE__)+" line "+std::to_string(__LINE__)); }

    const ModuleSymmetry::Symmetry_rotation* contraction_symmetry = p_symrot;
    if (this->rt_density_restoration_ && this->exx_ptr->info.exx_symmetry_realspace
        && this->rt_density_restoration_->permitted_operations.size() > 1)
    {
        if (this->rt_sector_period_ != this->exx_ptr->hybrid_images_period())
        {
            throw std::logic_error("RT exchange sector does not match the actual image domain");
        }
        contraction_symmetry = &this->symrot_;
    }
    this->exx_ptr->cal_exx_elec(Ds, ucell, pv, contraction_symmetry);
    this->flag_finish.elec = true;
    this->fixed_density_cache_valid_ = false;
    this->fixed_density_cache_dmk_.clear();
}

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::set_static_unitary_sector(const UnitCell& ucell,
                                                            const K_Vectors& kv,
                                                            const std::vector<int>& permitted_operations)
{
    this->static_unitary_sector_active_ = false;
    if (this->exx_spacegroup_symmetry || this->rt_density_restoration_
        || this->exx_ptr->info.unfold_hybrid_images
        || !this->exx_ptr->info.exx_symmetry_realspace || permitted_operations.size() <= 1)
    {
        return;
    }
    const std::array<int, 3>& period = RI_Util::get_Born_vonKarmen_period(kv);
    this->symrot_.prepare_unitary_realspace(ucell, period, permitted_operations);
    this->static_unitary_sector_active_ = true;
}

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::clear_static_unitary_sector()
{
    this->static_unitary_sector_active_ = false;
}

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_fixed_density(const module_dm::DensityMatrix<T, double>& dm,
                                                        const UnitCell& ucell,
                                                        const K_Vectors& kv,
                                                        const Parallel_Orbitals& pv,
                                                        const int nspin)
{
    const std::vector<std::vector<T>>& dmk = dm.get_dmk_vec();
    std::vector<std::vector<T>> restored_storage;
    const std::vector<std::vector<T>>* density_dmk = &dmk;
    const K_Vectors* density_grid = &kv;
    if (this->rt_density_restoration_)
    {
        ExxDensityFrame step0_frame;
        step0_frame.electronic_step = 0;
        step0_frame.hybrid = true;
        restored_storage = this->rt_density_restoration_->restore(dmk, step0_frame);
        density_dmk = &restored_storage;
        density_grid = &this->rt_density_restoration_->full_grid;
        if (density_dmk->size() != static_cast<std::size_t>(density_grid->get_nks()))
        {
            throw std::invalid_argument("RT restored fixed EXX density does not cover the full k grid");
        }
    }
    else if (this->exx_spacegroup_symmetry)
    {
        restored_storage = this->symrot_.restore_dm(kv, dmk, pv);
        density_dmk = &restored_storage;
        density_grid = this->exx_ptr->p_kv;
    }
    std::vector<const std::vector<T>*> raw;
    raw.reserve(density_dmk->size());
    for (const std::vector<T>& block : *density_dmk)
    {
        raw.push_back(&block);
    }
    std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> Ds
        = RI_2D_Comm::split_m2D_ktoR<Tdata>(ucell, *density_grid, raw, pv, nspin, this->exx_spacegroup_symmetry);
    if (this->exx_ptr->get_info_ri().unfold_hybrid_images)
    {
        if (this->exx_spacegroup_symmetry)
        {
            throw std::invalid_argument("Unfolded hybrid RI requires a full k mesh without space-group reconstruction");
        }
        const std::array<int, 3> physical_period{{density_grid->nmp[0], density_grid->nmp[1], density_grid->nmp[2]}};
        const auto& k0 = density_grid->kvec_d.at(0);
        const std::array<double, 3> mesh_origin{{k0.x, k0.y, k0.z}};
        const std::array<double, 3> input_phase{{0.0, 0.0, 0.0}};
        RI_2D_Comm::unfold_hybrid_images(Ds, physical_period,
                                         this->exx_ptr->hybrid_images_period(), mesh_origin, input_phase);
    }
    const bool use_symrot
        = (this->exx_spacegroup_symmetry || this->static_unitary_sector_active_)
          && this->exx_ptr->get_info_ri().exx_symmetry_realspace;
    const ModuleSymmetry::Symmetry_rotation* rotation = use_symrot ? &this->symrot_ : nullptr;
    this->cal_exx_elec(Ds, ucell, pv, rotation);
    if (this->exx_ptr->get_info_ri().unfold_hybrid_images)
    {
        this->fixed_density_cache_dmk_ = dmk;
        this->fixed_density_cache_geometry_ = RI_2D_Comm::exx_geometry_signature(ucell);
        this->fixed_density_cache_energy_ = this->exx_ptr->Eexx;
        this->fixed_density_cache_valid_ = true;
    }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_force(const int& nat)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_force");
    if(!this->flag_finish.init || !this->flag_finish.ions)
        { throw std::runtime_error("Exx init unfinished when "+std::string(__FILE__)+" line "+std::to_string(__LINE__)); }
    if(!this->flag_finish.elec)
        { throw std::runtime_error("Exx Hamiltonian unfinished when "+std::string(__FILE__)+" line "+std::to_string(__LINE__)); }

    this->exx_ptr->cal_exx_force(nat);
    this->flag_finish.force = true;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_stress(const double& omega, const double& lat0)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_stress");
    if(!this->flag_finish.init || !this->flag_finish.ions)
        { throw std::runtime_error("Exx init unfinished when "+std::string(__FILE__)+" line "+std::to_string(__LINE__)); }
    if(!this->flag_finish.elec)
        { throw std::runtime_error("Exx Hamiltonian unfinished when "+std::string(__FILE__)+" line "+std::to_string(__LINE__)); }

    this->exx_ptr->cal_exx_stress(omega, lat0);
    this->flag_finish.stress = true;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_dHs(const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
    const UnitCell& ucell,
    const Parallel_Orbitals& pv)
{
    ModuleBase::TITLE("Exx_LRI_Interface", "cal_exx_dHs");
    if (!this->flag_finish.init || !this->flag_finish.ions)
    {
        throw std::runtime_error("Exx init unfinished when " + std::string(__FILE__) + " line " + std::to_string(__LINE__));
    }

    this->exx_ptr->cal_exx_dHs(Ds, ucell, pv);

    this->flag_finish.dHs = true;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_dHs(const UnitCell& ucell,
    const Parallel_Orbitals& pv,
    const int nspin)
{
    if (this->latest_density_is_common_)
    {
        this->cal_exx_dHs(this->latest_common_density_, ucell, pv);
        return;
    }
    // build D(R) from the current mixed D(k) (mirrors the Ds construction in exx_iter_finish)
    const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> Ds
        = PARAM.globalv.gamma_only_local
        ? RI_2D_Comm::split_m2D_ktoR<Tdata>(ucell, *this->exx_ptr->p_kv, this->mix_DMk_2D.get_DMk_out(), pv, nspin)
        : RI_2D_Comm::split_m2D_ktoR<Tdata>(ucell, *this->exx_ptr->p_kv, this->mix_DMk_2D.get_DMk_out(), pv, nspin, this->exx_spacegroup_symmetry);
    this->cal_exx_dHs(Ds, ucell, pv);
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::mix_common_density(
    RI_2D_Comm::HybridGaugeComplexDensity& density,
    const ExxDensityFrame& frame,
    const UnitCell& ucell,
    const bool restart)
{
    if (this->exx_ptr->get_info_ri().unfold_hybrid_images)
    {
        if (this->exx_spacegroup_symmetry)
        {
            throw std::invalid_argument("Unfolded hybrid RI requires a full k mesh without space-group reconstruction");
        }
        const auto& kv = *this->exx_ptr->p_kv;
        const std::array<int, 3> physical_period{{kv.nmp[0], kv.nmp[1], kv.nmp[2]}};
        const auto& k0 = kv.kvec_d.at(0);
        const std::array<double, 3> mesh_origin{{k0.x, k0.y, k0.z}};
        const auto input_phase = RI_2D_Comm::hybrid_input_phase_per_cell(ucell.latvec, ucell.lat0, frame.source_A_ha);
        RI_2D_Comm::unfold_hybrid_images(density, physical_period,
                                        this->exx_ptr->hybrid_images_period(), mesh_origin, input_phase);
        RI_2D_Comm::mix_common_frame_density(restart, this->mix_common_density_,
                                            this->common_density_layout_, density);
    }
    else
    {
        RI_2D_Comm::mix_hybrid_density(ucell.latvec, ucell.lat0, frame.source_A_ha, restart,
                                     this->mix_common_density_, this->common_density_layout_, density);
    }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::mix_common_density(
    std::vector<std::map<TA, std::map<TAC, RI::Tensor<double>>>>& density,
    const ExxDensityFrame& frame,
    const UnitCell& ucell,
    const bool restart)
{
    throw std::invalid_argument("sHG EXX density requires complex RI tensors (exx_real_number 0)");
}

template<typename T, typename Tdata>
std::vector<std::map<typename Exx_LRI_Interface<T, Tdata>::TA,
    std::map<typename Exx_LRI_Interface<T, Tdata>::TAC, RI::Tensor<Tdata>>>>
Exx_LRI_Interface<T, Tdata>::prepare_exx_density(
    const std::vector<std::vector<T>>& dmk,
    const ExxDensityFrame& frame,
    const UnitCell& ucell,
    const K_Vectors& kv,
    const Parallel_Orbitals& pv,
    const int nspin,
    const bool restart)
{
    ModuleBase::timer::start("Exx_LRI_Interface", "prepare_exx_density");
    std::vector<std::vector<T>> restored_storage;
    const std::vector<std::vector<T>>* density_dmk = &dmk;
    const K_Vectors* density_grid = this->exx_ptr->p_kv;
    if (this->rt_density_restoration_)
    {
        restored_storage = this->rt_density_restoration_->restore(dmk, frame);
        density_dmk = &restored_storage;
        density_grid = &this->rt_density_restoration_->full_grid;
        if (density_dmk->size() != static_cast<std::size_t>(density_grid->get_nks()))
        {
            throw std::invalid_argument("RT restored EXX density does not cover the full k grid");
        }
    }
    else if (this->exx_spacegroup_symmetry)
    {
        restored_storage = this->symrot_.restore_dm(kv, dmk, pv);
        density_dmk = &restored_storage;
    }
    if (!frame.hybrid)
    {
        this->mix_DMk_2D.mix(*density_dmk, restart);
        this->latest_density_is_common_ = false;
        auto density = RI_2D_Comm::split_m2D_ktoR<Tdata>(
            ucell, *density_grid, this->mix_DMk_2D.get_DMk_out(), pv, nspin,
            this->exx_spacegroup_symmetry);
        if (this->exx_ptr->get_info_ri().unfold_hybrid_images)
        {
            if (this->exx_spacegroup_symmetry)
            {
                throw std::invalid_argument("Unfolded hybrid RI requires a full k mesh");
            }
            const std::array<int, 3> physical_period{{kv.nmp[0], kv.nmp[1], kv.nmp[2]}};
            const auto& k0 = density_grid->kvec_d.at(0);
            const std::array<double, 3> mesh_origin{{k0.x, k0.y, k0.z}};
            const std::array<double, 3> input_phase{{0.0, 0.0, 0.0}};
            RI_2D_Comm::unfold_hybrid_images(density, physical_period,
                                            this->exx_ptr->hybrid_images_period(), mesh_origin, input_phase);
        }
        ModuleBase::timer::end("Exx_LRI_Interface", "prepare_exx_density");
        return density;
    }
    std::vector<const std::vector<T>*> raw;
    raw.reserve(density_dmk->size());
    for (const std::vector<T>& block : *density_dmk)
    {
        raw.push_back(&block);
    }
    auto density = RI_2D_Comm::split_m2D_ktoR<Tdata>(
        ucell, *density_grid, raw, pv, nspin, this->exx_spacegroup_symmetry);
    this->mix_common_density(density, frame, ucell, restart);
    this->latest_common_density_ = density;
    this->latest_density_is_common_ = true;
    ModuleBase::timer::end("Exx_LRI_Interface", "prepare_exx_density");
    return density;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_before_all_runners(
    const K_Vectors& kv,
    const UnitCell& ucell,
    const Parallel_2D& pv,
    const bool use_spacegroup_symmetry)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_before_all_runners");
    // initialize the rotation matrix in AO representation
    this->exx_spacegroup_symmetry = use_spacegroup_symmetry;
    if (this->exx_spacegroup_symmetry)
    {
        const std::array<int, 3>& period = RI_Util::get_Born_vonKarmen_period(kv);
        this->symrot_.find_irreducible_sector(
            ucell.symm, ucell.atoms, ucell.st,
            RI_Util::get_Born_von_Karmen_cells(period), period, ucell.lat, PARAM.globalv.global_out_dir);
        this->symrot_.set_abfs_Lmax(Exx_Abfs::Construct_Orbs::get_Lmax(this->exx_ptr->abfs));
        this->symrot_.cal_Ms(kv, ucell, pv, PARAM.inp.nspin);
    }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_beforescf(const int istep,
                                                const K_Vectors& kv,
                                                const Charge_Mixing& chgmix,
                                                const UnitCell& ucell,
                                                const LCAO_Orbitals& orb)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_beforescf");
#ifdef __MPI
    if (this->info_global.cal_exx)
    {
        if ((GlobalC::restart.info_load.load_H_finish && !GlobalC::restart.info_load.restart_exx)
            || (istep > 0)
            || (PARAM.inp.init_wfc == "file"))
        {
            XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
        }
        else
        {
            XC_Functional::set_xc_first_loop(ucell);
        }

        this->cal_exx_ions(ucell,PARAM.inp.out_ri_cv);
    }

    // set initial parameter for mix_DMk_2D
    if(this->info_global.cal_exx)
    {
        if (this->exx_spacegroup_symmetry)
            { this->mix_DMk_2D.set_nks(kv.get_nkstot_nospin() * (PARAM.inp.nspin == 2 ? 2 : 1)); }
        else
            { this->mix_DMk_2D.set_nks(kv.get_nks()); }

        if (this->info_global.separate_loop)
        {
            this->mix_DMk_2D.set_mixing_plain(this->info_global.mixing_beta_for_loop1);
            this->mix_common_density_.set_mixing_plain(this->info_global.mixing_beta_for_loop1);
        }
        else
        {
            this->mix_DMk_2D.set_mixing(chgmix.get_mixing());
            this->mix_common_density_.set_mixing(chgmix.get_mixing());
        }
        this->common_density_layout_.clear();
        this->latest_common_density_.clear();
        this->latest_density_is_common_ = false;

        // remember chgmix so exx_eachiterinit can re-borrow its mixing pointer after
        // mixing_restart's init_mixing() has reallocated it (else use-after-free -> SIGSEGV)
        this->p_chgmix_ = &chgmix;

        // for exx two_level scf
        this->two_level_step = 0;
        if (this->fixed_density_cache_valid_)
        {
            const std::vector<double> current_geom = RI_2D_Comm::exx_geometry_signature(ucell);
            if (current_geom != this->fixed_density_cache_geometry_)
            {
                this->fixed_density_cache_valid_ = false;
                this->fixed_density_cache_dmk_.clear();
                this->fixed_density_cache_geometry_.clear();
            }
        }
    }
#endif // __MPI
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_eachiterinit(const int istep,
                                                   const UnitCell& ucell,
                                                   const module_dm::DensityMatrix<T, double>& dm,
                                                   const K_Vectors& kv,
                                                   const Parallel_Orbitals& pv,
                                                   const int& iter,
                                                   const ExxDensityFrame& density_frame)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_eachiterinit");
    if (density_frame.hybrid && this->native_endpoint_frame_.hybrid
        && istep == this->native_endpoint_frame_.electronic_step)
    {
        // Replay the saved endpoint with its actual K, not K rebuilt from C_out.
        this->exx_ptr->Eexx = this->native_endpoint_energy_;
        return;
    }
    if (this->info_global.cal_exx)
    {
        if (!this->info_global.separate_loop
            && (this->two_level_step
                || istep > 0
                || PARAM.inp.init_wfc == "file") // non separate loop case
            || (this->info_global.separate_loop
                && PARAM.inp.init_wfc == "file"
                && this->two_level_step == 0
                && iter == 1)
           )  // the first iter in separate loop case
        {
            bool flag_restart = (iter == 1) ? true : false;

            // the non-separate-loop DM mixer borrows chgmix's mixing object; mixing_restart may
            // have freed+reallocated it (Charge_Mixing::init_mixing), so re-borrow the live pointer.
            // if it changed, the borrowed engine's history was wiped -> the DM mixer must also
            // restart this iter (reset its per-k mixing_data), else fresh-engine + stale-history is
            // inconsistent and the 2nd SCF diverges.
            if (!this->info_global.separate_loop && this->p_chgmix_ != nullptr)
            {
                const void* cur_mixing = static_cast<const void*>(this->p_chgmix_->get_mixing());
                if (this->last_borrowed_mixing_ != nullptr && cur_mixing != this->last_borrowed_mixing_)
                    { flag_restart = true; }   
                this->last_borrowed_mixing_ = cur_mixing;
                this->mix_DMk_2D.set_mixing(this->p_chgmix_->get_mixing());
                this->mix_common_density_.set_mixing(this->p_chgmix_->get_mixing());
            }

            const int nspin = PARAM.inp.nspin;
            auto cal = [this, &ucell, &kv, &pv, &flag_restart, nspin](
                const std::vector<std::vector<T>>& dmk, const ExxDensityFrame& frame)
            {
                const auto Ds = this->prepare_exx_density(
                    dmk, frame, ucell, kv, pv, nspin, flag_restart);
                if(this->exx_spacegroup_symmetry && this->exx_ptr->info.exx_symmetry_realspace)
                    { this->cal_exx_elec(Ds, ucell, pv, &this->symrot_); }
                else
                    { this->cal_exx_elec(Ds, ucell, pv); }
            };

            if (density_frame.hybrid && istep > 0 && iter == 1)
            {
                if (!this->accepted_rt_density_.ready())
                {
                    throw std::runtime_error("Missing accepted sHG EXX density at the start of propagation");
                }
                const ExxDensityFrame& accepted_frame = this->accepted_rt_density_.frame();
                const bool exact_step0_cache = this->fixed_density_cache_valid_
                    && accepted_frame.electronic_step == 0
                    && accepted_frame.source_A_ha.norm() == 0.0
                    && this->accepted_rt_density_.dmk() == this->fixed_density_cache_dmk_
                    && RI_2D_Comm::exx_geometry_signature(ucell) == this->fixed_density_cache_geometry_;
                int cache_ok = exact_step0_cache ? 1 : 0;
                Parallel_Reduce::reduce_min(cache_ok);
                if (cache_ok != 0)
                {
                    // Seed common-frame mixing history identically while reusing exact step-0 Hexxs.
                    (void)this->prepare_exx_density(
                        this->accepted_rt_density_.dmk(), accepted_frame, ucell, kv, pv, nspin, flag_restart);
                    this->exx_ptr->Eexx = this->fixed_density_cache_energy_;
                    this->flag_finish.elec = true;
                    this->fixed_density_cache_valid_ = false;
                    this->fixed_density_cache_dmk_.clear();
                    this->fixed_density_cache_geometry_.clear();
                    int rank_count = 0;
                    int rank = 0;
                    Parallel_Reduce::communicator_info(this->exx_ptr->mpi_comm, rank_count, rank);
                    if (rank == 0)
                    {
                        std::cout << "RT_EXX_STEP0_CACHE hit=1 step=" << istep << std::endl;
                    }
                }
                else
                {
                    cal(this->accepted_rt_density_.dmk(), accepted_frame);
                }
            }
            else if (!density_frame.hybrid && istep > 0 && flag_restart)
            {
                if (this->dm_last_step == nullptr)
                { throw std::runtime_error("Missing accepted EXX density before propagation"); }
                cal(this->dm_last_step->get_dmk_vec(), density_frame);
            }
            else
                { cal(dm.get_dmk_vec(), density_frame); }
        }
    }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_hamilt2rho(elecstate::ElecState& elec, const Parallel_Orbitals& pv, const  int iter)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_hamilt2density");
    // Peize Lin add 2020.04.04
    if (XC_Functional::get_func_type() == 4 || XC_Functional::get_func_type() == 5)
    {
        // add exx
        // Peize Lin add 2016-12-03
        if (GlobalC::restart.info_load.load_H_finish && !GlobalC::restart.info_load.restart_exx
            && this->two_level_step == 0 && iter == 1)
        {
            if (GlobalV::MY_RANK == 0)
            {
                try
                    { GlobalC::restart.load_disk("Eexx", 0, 1, &this->exx_ptr->Eexx); }
                catch (const std::exception& e)
                    { std::cout << "WARNING: Cannot read Eexx from disk, the energy of the 1st loop will be wrong, sbut it does not influence the subsequent loops." << std::endl; }
            }
            Parallel_Common::bcast_double(this->exx_ptr->Eexx);
            this->exx_ptr->Eexx /= this->info_global.hybrid_alpha;
        }
        bool cal_exx = this->info_global.cal_exx;
        double hybrid_alpha = this->info_global.hybrid_alpha;
        elec.set_exx(this->get_Eexx(), cal_exx, hybrid_alpha);
    }
    else
    {
        elec.f_en.exx = 0.;
    }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_iter_finish(const K_Vectors& kv,
        const UnitCell& ucell,
        hamilt::Hamilt<T>& hamilt,
        elecstate::ElecState& elec,
        module_dm::DensityMatrix<T,double>* dm, // mohan add 2025-11-04
        const Parallel_Orbitals& pv,
        Charge_Mixing& chgmix,
        const double& scf_ene_thr,
        int& iter,
        const int istep,
        bool& conv_esolver,
        const ExxDensityFrame& density_frame)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_iter_finish");
    if (GlobalC::restart.info_save.save_H && (this->two_level_step > 0 || istep > 0)
        && (!this->info_global.separate_loop || iter == 1)) // to avoid saving the same value repeatedly
    {
        ////////// for Add_Hexx_Type::k
        /*
        hamilt::HS_Matrix_K<TK> Hexxk_save(&this->pv, 1);
        for (int ik = 0; ik < this->kv.get_nks(); ++ik) {
            Hexxk_save.set_zero_hk();

            hamilt::OperatorEXX<hamilt::OperatorLCAO<TK, TR>> opexx_save(&Hexxk_save,
                                                                         nullptr,
                                                                         this->kv);

            opexx_save.contributeHk(ik);

            GlobalC::restart.save_disk("Hexx",
                                       ik,
                                       this->pv.get_local_size(),
                                       Hexxk_save.get_hk());
        }*/
        ////////// for Add_Hexx_Type:R
        const std::string& restart_HR_path = GlobalC::restart.folder + "HexxR" + std::to_string(GlobalV::MY_RANK);
        ModuleIO::write_Hexxs_csr(restart_HR_path, ucell, this->get_Hexxs());

        if (GlobalV::MY_RANK == 0)
        {
            GlobalC::restart.save_disk("Eexx", 0, 1, &elec.f_en.exx);
        }
    }

    if (this->info_global.cal_exx && conv_esolver)
    {
        // Kerker mixing does not work for the density matrix.
        // In the separate loop case, it can still work in the subsequent inner loops where Hexx(DM) is fixed.
        // In the non-separate loop case where Hexx(DM) is updated in every iteration of the 2nd loop, it should be
        // closed.
        if (!this->info_global.separate_loop)
        {
            chgmix.close_kerker_gg0();
        }
        // mohan update 2025-11-04
        this->dm_last_step = dm;
        const int two_level_step_before = this->two_level_step;
        conv_esolver = this->exx_after_converge(
            ucell,
            hamilt,
            *dm,
            kv,
            pv,
            PARAM.inp.nspin,
            iter,
            istep,
            elec.f_en.etot,
            scf_ene_thr,
            density_frame);

        // On the 0->1 transition, exx_after_converge switches the XC functional (PBE->hybrid), 
        // but v_eff was already set for this (converged) iteration under the OLD functional. 
        // Without this refresh, the 1st iteration of the EXX loop builds H from the stale GGA v_eff 
        // and then adds Hexx on top of it, double-counting exchange. 
        // Usually only that one iteration is affected and the loop washes it out; 
        // but when the 2nd loop converges immediately (density already exact, e.g. a minimal basis fixed by symmetry) 
        // the polluted H is the final one -- it gets diagonalized and written out by out_mat_hs.
        // cal_converged() is used rather than a bare update_from_charge() so that vnew (used
        // by force_scc) and descf stay consistent with the refreshed v_eff.
        if (!conv_esolver && two_level_step_before == 0 && this->two_level_step == 1)
        {
            elec.cal_converged();
        }
    }
    //else if ( PARAM.inp.rdmft && two_level_step ) { conv_esolver = true; }    // for RDMFT in the future to quit after the first iter of the exx-loop
}

template<typename T, typename Tdata>
bool Exx_LRI_Interface<T, Tdata>::exx_after_converge(
    const UnitCell& ucell,
    hamilt::Hamilt<T>& hamilt,
    const module_dm::DensityMatrix<T, double>& dm,
    const K_Vectors& kv,
    const Parallel_Orbitals& pv,
    const int& nspin,
    int& iter,
    const int& istep,
    const double& etot,
    const double& scf_ene_thr,
    const ExxDensityFrame& density_frame)
{   // only called if (this->info_global.cal_exx)
    ModuleBase::TITLE("Exx_LRI_Interface","exx_after_converge");
    auto restart_reset = [this]()
    { // avoid calling restart related procedure in the subsequent ion steps
        GlobalC::restart.info_load.restart_exx = true;
        this->exx_ptr->Eexx = 0;
    };

    // no separate_loop case
    if (!this->info_global.separate_loop)
    {
        this->hybrid_step_ = 1;

        // in no_separate_loop case, scf loop only did twice
        // in first scf loop, exx updated once in beginning,
        // in second scf loop, exx updated every iter

        if (this->two_level_step || istep > 0)
        {
            restart_reset();
            return true;
        }
        else
        {
            // update exx and redo scf
            XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
            iter = 0;
            std::cout << " Entering 2nd SCF, where EXX is updated" << std::endl;
            this->two_level_step++;
            return false;
        }
    }
    else
    { // has separate_loop case
        const double ediff = std::abs(etot - etot_last_outer_loop) * ModuleBase::Ry_to_eV;
        if (two_level_step)
            { std::cout << FmtCore::format(" deltaE (eV) from outer loop: %.8e \n", ediff); }
        // exx converged or get max exx steps
        if (this->two_level_step == this->hybrid_step_
            || (iter == 1 && this->two_level_step != 0) // density convergence of outer loop
            || (ediff < scf_ene_thr && this->two_level_step != 0))   //energy convergence of outer loop
        {
            restart_reset();
            return true;
        }
        else
        {
            this->etot_last_outer_loop = etot;
            // update exx and redo scf
            if (this->two_level_step == 0)
                { XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func); }

            std::cout << " Updating EXX " << std::flush;
            timeval t_start;       gettimeofday(&t_start, nullptr);

            // if init_wfc == "file", DM is calculated in the 1st iter of the 1st two-level step, so we mix it here
            const bool flag_restart = (this->two_level_step == 0 && PARAM.inp.init_wfc != "file") ? true : false;

            const auto Ds = this->prepare_exx_density(
                dm.get_dmk_vec(), density_frame, ucell, kv, pv, nspin, flag_restart);
            if(this->exx_spacegroup_symmetry && this->exx_ptr->info.exx_symmetry_realspace)
                { this->cal_exx_elec(Ds, ucell, pv, &this->symrot_); }
            else
                { this->cal_exx_elec(Ds, ucell, pv); }    // restore DM but not Hexx

            iter = 0;
            this->two_level_step++;

            timeval t_end;       gettimeofday(&t_end, nullptr);
            std::cout << "and rerun SCF\t"
                << std::setprecision(3) << std::setiosflags(std::ios::scientific)
                << (double)(t_end.tv_sec-t_start.tv_sec) + (double)(t_end.tv_usec-t_start.tv_usec)/1000000.0
                << std::defaultfloat << " (s)" << std::endl;
            return false;
        }
    }   // if(this->info_global.separate_loop)
    restart_reset();
    return true;
}

#endif
