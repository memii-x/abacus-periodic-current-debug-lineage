#include "rt_trial_scc.h"

#include "scc_snapshot.h"
#include "source_base/module_container/ATen/core/tensor.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_psi/psi.h"

#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ModuleRT
{
namespace
{
void word(std::ostream& out, const std::uint64_t value)
{
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

// Length-delimited named blocks make failures localizable and independent
// of compiler padding. The file stores the local physical arrays verbatim.
template <class T>
void block(std::ostream& out, const std::string& name, const T* data, std::size_t count)
{
    if (count && !data) { throw std::invalid_argument("Null RT diagnostic block " + name); }
    word(out, name.size());
    out.write(name.data(), name.size());
    const std::size_t bytes = count * sizeof(T);
    word(out, bytes);
    if (bytes) { out.write(reinterpret_cast<const char*>(data), bytes); }
}

void field_vector(std::ostream& out, const std::string& name, const ModuleBase::Vector3<double>& v)
{
    const double xyz[] = {v.x, v.y, v.z};
    block(out, name, xyz, 3);
}
}

void write_trial_left(const std::string& filename, int step, const K_Vectors& kpoints,
    const Parallel_Orbitals& layout, const psi::Psi<std::complex<double>, base_device::DEVICE_CPU>& previous,
    const container::Tensor& folded_h, const container::Tensor& folded_s, const Charge& charge,
    const ModuleBase::matrix& potential, const ModuleBase::matrix& weights, const elecstate::TDFieldManager& field)
{
    const int nk = kpoints.get_nks();
    const int nr = layout.get_row_size();
    const int nc = layout.get_col_size();
    const int nb = previous.get_nbands();
    if (step < 1 || nk <= 0 || nr < 0 || nc < 0 || nb < 0 || charge.nspin != 1 || !charge.rhopw
        || !previous.get_k_first() || previous.get_nk() != nk || previous.get_nbasis() != nr
        || weights.nr != nk || weights.nc <= 0 || potential.nr != 1 || potential.nc != charge.nrxx)
    { throw std::invalid_argument("Invalid native RT left-state layout"); }
    for (const auto* tensor : {&folded_h, &folded_s})
    {
        if (tensor->device_type() != container::DeviceType::CpuDevice
            || tensor->data_type() != container::DataType::DT_COMPLEX_DOUBLE
            || tensor->shape().ndim() != 2 || tensor->shape().dim_size(0) != nk
            || tensor->shape().dim_size(1) != layout.get_local_size())
        { throw std::invalid_argument("Incompatible folded native RT history"); }
    }
    const int gn = layout.get_global_row_size();
    const auto& mesh = *charge.rhopw;
    const std::int64_t shape[] = {step, nk, kpoints.get_nkstot(), gn, weights.nc, nr, nc, nb,
        layout.get_block_size(), layout.get_dim0(), layout.get_dim1(), layout.get_coord_row(),
        layout.get_coord_col(), mesh.nx, mesh.ny, mesh.nz, mesh.startz_current, mesh.nplane,
        charge.nrxx, field.current_step()};
    std::ofstream out(filename, std::ios::binary | std::ios::trunc);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.write("RTLEFT01", 8);
    word(out, UINT64_C(0x0102030405060708));
    block(out, "layout", shape, sizeof(shape) / sizeof(shape[0]));
    std::vector<std::int64_t> rows(nr);
    std::vector<std::int64_t> cols(nc);
    for (int i = 0; i < nr; ++i) { rows[i] = layout.local2global_row(i); }
    for (int i = 0; i < nc; ++i) { cols[i] = layout.local2global_col(i); }
    block(out, "ao_rows", rows.data(), rows.size());
    block(out, "ao_cols", cols.data(), cols.size());
    std::vector<std::int64_t> k_indices(nk);
    std::vector<double> k_weights(nk);
    std::vector<double> k_coordinates;
    for (int k = 0; k < nk; ++k)
    {
        k_indices[k] = kpoints.ik2iktot.at(k);
        k_weights[k] = kpoints.wk.at(k);
        const auto& kd = kpoints.kvec_d.at(k);
        k_coordinates.insert(k_coordinates.end(), {kd.x, kd.y, kd.z});
    }
    block(out, "global_k", k_indices.data(), k_indices.size());
    block(out, "k_weight", k_weights.data(), k_weights.size());
    block(out, "k_direct", k_coordinates.data(), k_coordinates.size());
    field_vector(out, "A_left_Ha", field.A_left_ha());
    field_vector(out, "A_right_Ha", field.A_right_ha());
    field_vector(out, "A_prop_Ha", field.A_prop_ha());
    field_vector(out, "A_state_Ha", field.A_state_ha());
    field_vector(out, "E_Ha", field.efield_ha());
    const double dt = field.dt_ha();
    block(out, "dt_Ha", &dt, 1);
    const std::size_t psi_size = static_cast<std::size_t>(nk) * nb * nr;
    const auto* first = previous.get_pointer();
    if (psi_size)
    {
        if (!first || previous.size() != psi_size || previous.get_psi_bias() >= psi_size)
        { throw std::invalid_argument("Invalid chronological Psi storage"); }
        first -= previous.get_psi_bias();
    }
    block(out, "psi_last", first, psi_size);
    block(out, "folded_H", folded_h.data<std::complex<double>>(), folded_h.NumElements());
    block(out, "folded_S", folded_s.data<std::complex<double>>(), folded_s.NumElements());
    const std::size_t nw = static_cast<std::size_t>(nk) * weights.nc;
    block(out, "occupations", weights.c, nw);
    block(out, "rho_in", charge.rho[0], charge.nrxx);
    block(out, "V_in", potential.c, potential.nc);
    word(out, 0);
    out.close();
}

void write_trial_scc_grid(std::ostream& out, const UnitCell& cell, const ModulePW::PW_Basis& pw, int nspin)
{
    SccGridSnapshot grid;
    grid.dimensions = {{pw.nx, pw.ny, pw.nz}};
    grid.startz = pw.startz_current;
    grid.nplane = pw.nplane;
    grid.poolrank = pw.poolrank;
    grid.poolsize = pw.poolnproc;
    grid.nspin = nspin;
    grid.total_g = pw.npwtot;
    grid.ig0 = pw.ig_gge0;
    grid.gamma_only = pw.gamma_only;
    grid.tpiba = cell.tpiba;
    for (int ig = 0; ig < pw.npw; ++ig)
    {
        grid.gdirect.push_back({{pw.gdirect[ig].x, pw.gdirect[ig].y, pw.gdirect[ig].z}});
        grid.gcar.push_back({{pw.gcar[ig].x, pw.gcar[ig].y, pw.gcar[ig].z}});
        grid.gsquared.push_back(pw.gg_uniq[pw.ig2igg[ig]]);
    }
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atoms = cell.atoms[type];
        const auto& pp = atoms.ncpp;
        SccRadialSnapshot radial;
        radial.r.assign(pp.r.begin(), pp.r.begin() + pp.msh);
        radial.rab.assign(pp.rab.begin(), pp.rab.begin() + pp.msh);
        radial.rho_at.assign(pp.rho_at.begin(), pp.rho_at.begin() + pp.msh);
        grid.species.push_back(std::move(radial));
        for (int a = 0; a < atoms.na; ++a)
        {
            grid.atom_types.push_back(type);
            grid.tau.push_back({{atoms.tau[a].x, atoms.tau[a].y, atoms.tau[a].z}});
        }
    }
    write_scc_grid_snapshot(out, grid);
}

void write_trial_scc_natural(std::ostream& out, const UnitCell& cell, const ModulePW::PW_Basis& grid,
    int step, int iteration, unsigned long long left_version, double time_fs, const ModuleBase::Vector3<double>& a,
    const ModuleBase::matrix& before, const ModuleBase::matrix& after, const ModuleBase::matrix& vnew,
    const ModuleBase::matrix& rho_in, const ModuleBase::matrix& rho_out)
{
    if (vnew.nc != grid.nrxx) { throw std::invalid_argument("SCC mesh differs from the accepted potential"); }
    write_trial_scc_grid(out, cell, grid, vnew.nr);
    const NativeSccIdentity id = {step, iteration, left_version, time_fs, {{a.x, a.y, a.z}}};
    write_scc_natural_snapshot(out, id, before, after, vnew, rho_in, rho_out);
}

void write_trial_scc_consumer(std::ostream& out, int step, int iteration, unsigned long long left_version,
    double time_fs, const ModuleBase::Vector3<double>& a, const ModuleBase::matrix& vnew)
{
    const NativeSccIdentity id = {step, iteration, left_version, time_fs, {{a.x, a.y, a.z}}};
    write_scc_consumer_snapshot(out, id, vnew);
}
}
