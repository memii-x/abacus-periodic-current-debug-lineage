#include "density_potential_snapshot.h"

#include "h_hartree_pw.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_comm.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_hamilt/module_xc/xc_functional.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace elecstate
{
namespace
{
bool finite_values(const double* values, const int count)
{
    if (values == nullptr) { return false; }
    for (int i = 0; i < count; ++i)
    {
        if (!std::isfinite(values[i])) { return false; }
    }
    return true;
}

bool compatible(const double left, const double right)
{
    const double scale = std::max(1.0, std::max(std::abs(left), std::abs(right)));
    return std::isfinite(left) && std::isfinite(right) && std::abs(left - right) <= 1e-12 * scale;
}

void require_pool(const bool local_ok, const char* message)
{
    int invalid = local_ok ? 0 : 1;
    Parallel_Reduce::reduce_pool(&invalid, 1);
    if (invalid != 0) { throw std::invalid_argument(message); }
}

bool valid_inputs(const Charge& candidate, const UnitCell& cell,
                  const DensitySnapshotPseudopotential pseudopotential, const int gga_grad)
{
    const auto ids = XC_Functional::get_func_id();
    if (pseudopotential != DensitySnapshotPseudopotential::NormConserving || gga_grad != 0
        || candidate.nspin != 1 || candidate.meta_gga || !candidate.get_allocate_rho()
        || XC_Functional::get_func_type() != 2 || XC_Functional::get_ked_flag()
        || XC_Functional::get_need_laplacian() || ids.size() != 2
        || ids[0] != XC_GGA_X_PBE || ids[1] != XC_GGA_C_PBE)
    {
        return false;
    }
    const auto* pw = candidate.rhopw;
    if (pw == nullptr || pw->get_device() != "cpu" || pw->get_precision() != "double" || pw->gamma_only
        || pw->nrxx <= 0 || pw->npw <= 0 || pw->nxyz <= 0 || pw->nmaxgr < pw->nrxx
        || pw->nmaxgr < pw->npw || pw->gg == nullptr || pw->gcar == nullptr
        || candidate.nrxx != pw->nrxx || candidate.nxyz != pw->nxyz || candidate.ngmc != pw->npw
        || candidate.rho == nullptr || !finite_values(candidate.rho[0], candidate.nrxx)
        || !finite_values(candidate.rho_core, candidate.nrxx))
    {
        return false;
    }
    if (!std::isfinite(cell.omega) || cell.omega <= 0.0 || !std::isfinite(cell.tpiba) || cell.tpiba <= 0.0
        || !std::isfinite(cell.tpiba2) || cell.tpiba2 <= 0.0 || cell.ntype < 0
        || (cell.ntype > 0 && cell.atoms == nullptr))
    {
        return false;
    }
    const double scale = std::max(1.0, cell.tpiba2);
    if (std::abs(cell.tpiba * cell.tpiba - cell.tpiba2) > 1e-12 * scale) { return false; }
    if (!compatible(cell.omega, pw->omega) || !compatible(cell.tpiba, pw->tpiba)
        || !compatible(cell.lat0, pw->lat0))
    {
        return false;
    }
    const std::array<double, 9> lattice{{cell.latvec.e11, cell.latvec.e12, cell.latvec.e13,
        cell.latvec.e21, cell.latvec.e22, cell.latvec.e23, cell.latvec.e31, cell.latvec.e32, cell.latvec.e33}};
    const std::array<double, 9> grid_lattice{{pw->latvec.e11, pw->latvec.e12, pw->latvec.e13,
        pw->latvec.e21, pw->latvec.e22, pw->latvec.e23, pw->latvec.e31, pw->latvec.e32, pw->latvec.e33}};
    for (std::size_t i = 0; i < lattice.size(); ++i)
    {
        if (!compatible(lattice[i], grid_lattice[i])) { return false; }
    }
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& pp = cell.atoms[type].ncpp;
        if (pp.tvanp || (!pp.pp_type.empty() && pp.pp_type != "NC")) { return false; }
    }
    return true;
}

bool valid_potential(const ModuleBase::matrix& potential, const int size)
{
    return potential.nr == 1 && potential.nc == size && finite_values(potential.c, size);
}
}

DensityPotentialSnapshot evaluate_pbe_hxc_snapshot(const Charge& candidate, const UnitCell& cell,
    const DensitySnapshotPseudopotential pseudopotential, const int gga_grad)
{
    const bool valid = valid_inputs(candidate, cell, pseudopotential, gga_grad);
    require_pool(valid, "Unsupported or invalid PBE density snapshot input on a pool rank");

    Charge scratch;
    scratch.set_rhopw(candidate.rhopw);
    scratch.allocate(1, false, false, 0);
    scratch.pgrid = candidate.pgrid;
    std::copy(candidate.rho[0], candidate.rho[0] + candidate.nrxx, scratch.rho[0]);
    std::copy(candidate.rho_core, candidate.rho_core + candidate.nrxx, scratch.rho_core);

    DensityPotentialSnapshot result;
    result.valence_electron_count = module_charge::cal_rho2ne(
        scratch.rho[0], scratch.nrxx, cell.omega, scratch.nxyz);
    result.hartree_ry = H_Hartree_pw::evaluate_hartree(
        cell, scratch.rhopw, scratch.nspin, scratch.rho, result.hartree_energy_ry);
    const double hybrid_alpha = XC_Functional::get_hybrid_alpha();
    const double hse_omega = XC_Functional::get_hse_omega();
    auto xc = XC_Functional::v_xc(
        scratch.nrxx, &scratch, &cell, scratch.nspin, false, false, gga_grad, hybrid_alpha, hse_omega);
    result.xc_energy_ry = std::get<0>(xc);
    result.xc_potential_integral_ry = std::get<1>(xc);
    result.xc_ry = std::move(std::get<2>(xc));
    result.hxc_ry = result.hartree_ry;
    result.hxc_ry += result.xc_ry;
    const bool finite = std::isfinite(result.valence_electron_count) && std::isfinite(result.hartree_energy_ry)
        && std::isfinite(result.xc_energy_ry) && std::isfinite(result.xc_potential_integral_ry)
        && valid_potential(result.hartree_ry, candidate.nrxx) && valid_potential(result.xc_ry, candidate.nrxx)
        && valid_potential(result.hxc_ry, candidate.nrxx);
    require_pool(finite, "Nonfinite PBE density snapshot output on a pool rank");
    return result;
}

namespace
{
struct ContextValues
{
    std::vector<int> integers;
    std::vector<double> reals;
    std::vector<const void*> addresses;
};
void append_matrix(std::vector<double>& values, const ModuleBase::Matrix3& matrix)
{
    values.insert(values.end(), {matrix.e11,matrix.e12,matrix.e13,matrix.e21,matrix.e22,
                                matrix.e23,matrix.e31,matrix.e32,matrix.e33});
}
void append_string(std::vector<int>& values, const std::string& text)
{
    if (text.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    {
        throw std::invalid_argument("Input snapshot label is too large");
    }
    values.push_back(static_cast<int>(text.size()));
    for (const unsigned char character : text) { values.push_back(character); }
}
ContextValues public_xc_configuration()
{
    ContextValues result;
    const auto ids = XC_Functional::get_func_id();
    result.integers = {XC_Functional::get_func_type(), XC_Functional::get_ked_flag(),
        XC_Functional::get_need_laplacian(), XC_Functional::is_builtin_pbe()};
    result.integers.insert(result.integers.end(),ids.begin(),ids.end());
    const auto& runtime = XC_Functional::get_runtime_parameters();
    result.reals = {XC_Functional::get_hybrid_alpha(),XC_Functional::get_hse_omega(),runtime.xc_temperature};
    result.reals.push_back(static_cast<double>(runtime.xc_exch_ext.size()));
    result.reals.insert(result.reals.end(),runtime.xc_exch_ext.begin(),runtime.xc_exch_ext.end());
    result.reals.push_back(static_cast<double>(runtime.xc_corr_ext.size()));
    result.reals.insert(result.reals.end(),runtime.xc_corr_ext.begin(),runtime.xc_corr_ext.end());
    result.integers.push_back(static_cast<int>(runtime.exx_fock_alpha.size()));
    for (const auto& text : runtime.exx_fock_alpha) { append_string(result.integers,text); }
    result.integers.push_back(static_cast<int>(runtime.exx_erfc_alpha.size()));
    for (const auto& text : runtime.exx_erfc_alpha) { append_string(result.integers,text); }
    return result;
}
ContextValues visible_context(const Charge& charge, const UnitCell& cell)
{
    ContextValues result = public_xc_configuration();
    const auto& pw = *charge.rhopw;
    result.integers.insert(result.integers.end(), {charge.nspin,charge.nrxx,charge.nxyz,charge.ngmc,
        charge.meta_gga,pw.nx,pw.ny,pw.nz,pw.nxy,pw.nxyz,pw.nrxx,pw.nplane,pw.startz_current,
        pw.npw,pw.npwtot,pw.nst,pw.nstot,pw.nstnz,pw.ngg,pw.nmaxgr,pw.ig_gge0,
        pw.fftnx,pw.fftny,pw.fftnz,pw.fftnxy,pw.fftnxyz,pw.poolrank,pw.poolnproc,
        pw.gamma_only,pw.full_pw,pw.full_pw_dim,pw.distribution_type,pw.xprime});
    result.reals.insert(result.reals.end(), {cell.lat0,cell.omega,cell.tpiba,cell.tpiba2,
        pw.lat0,pw.omega,pw.tpiba,pw.tpiba2,pw.ggecut,pw.gridecut_lat});
    append_matrix(result.reals,cell.latvec);
    append_matrix(result.reals,pw.latvec);
    append_matrix(result.reals,pw.G);
    append_matrix(result.reals,pw.GT);
    append_matrix(result.reals,pw.GGT);
    const auto* pgrid = charge.pgrid;
    result.integers.push_back(pgrid != nullptr);
    if (pgrid)
    {
        result.integers.insert(result.integers.end(), {pgrid->get_nx(),pgrid->get_ny(),pgrid->get_nz(),pgrid->get_nrxx()});
    }
#ifdef __MPI
    // Freeze this local handle representation, not a cross-rank numeric ID.
    // Handle recycling is not a communicator-generation certificate.
    const auto* communicator_bytes = reinterpret_cast<const unsigned char*>(&pw.pool_world);
    for (std::size_t i=0;i<sizeof(pw.pool_world);++i) { result.integers.push_back(communicator_bytes[i]); }
#endif
    result.addresses = {charge.rhopw,pgrid,&pw.fft_bundle,pw.ig2isz,pw.istot2ixy,pw.is2fftixy,
        pw.fftixy2ip,pw.nst_per,pw.npw_per,pw.startz,pw.numz,pw.numg,pw.numr,pw.startg,pw.startr,
        pw.gdirect,pw.gcar,pw.gg,pw.ig2igg,pw.gg_uniq};
    return result;
}
bool context_domain(const Charge& charge)
{
    const auto& pw = *charge.rhopw;
    bool valid = pw.nx > 0 && pw.ny > 0 && pw.nz > 0 && pw.nplane > 0
        && pw.startz_current >= 0 && pw.startz_current <= pw.nz-pw.nplane
        && pw.nst >= 0 && pw.nstot >= 0 && pw.ngg >= 0 && pw.fftnxy >= 0
        && pw.poolnproc > 0 && pw.poolrank >= 0 && pw.poolrank < pw.poolnproc;
#ifdef __MPI
    int pool_size = 0;
    int pool_rank = 0;
    Parallel_Reduce::communicator_info(POOL_WORLD,pool_size,pool_rank);
    valid = valid && pw.pool_world == POOL_WORLD && pw.poolnproc == pool_size && pw.poolrank == pool_rank;
#endif
    const auto* grid = charge.pgrid;
    if (grid)
    {
        valid = valid && grid->get_nx() == pw.nx && grid->get_ny() == pw.ny
            && grid->get_nz() == pw.nz && grid->get_nrxx() == pw.nrxx;
    }
    return valid;
}
void append_mapping(std::vector<int>& output, const int* values, const int count)
{
    output.push_back(values != nullptr);
    if (values) { output.insert(output.end(),values,values+count); }
}
void capture_mappings(const Charge& charge, std::vector<int>& integers, std::vector<double>& reals)
{
    const auto& pw = *charge.rhopw;
    append_mapping(integers,pw.ig2isz,pw.npw);
    append_mapping(integers,pw.ig2igg,pw.npw);
    append_mapping(integers,pw.istot2ixy,pw.nstot);
    append_mapping(integers,pw.is2fftixy,pw.nst);
    append_mapping(integers,pw.fftixy2ip,pw.fftnxy);
    const int* pool_maps[] = {pw.nst_per,pw.npw_per,pw.startz,pw.numz,pw.numg,pw.numr,pw.startg,pw.startr};
    for (const auto* values : pool_maps) { append_mapping(integers,values,pw.poolnproc); }
    for (int ig=0;ig<pw.npw;++ig)
    {
        reals.push_back(pw.gg[ig]);
        if (pw.gdirect) { reals.insert(reals.end(), {pw.gdirect[ig].x,pw.gdirect[ig].y,pw.gdirect[ig].z}); }
        reals.insert(reals.end(), {pw.gcar[ig].x,pw.gcar[ig].y,pw.gcar[ig].z});
    }
    if (pw.gg_uniq) { reals.insert(reals.end(),pw.gg_uniq,pw.gg_uniq+pw.ngg); }
}
bool finite_vector(const std::vector<double>& values)
{
    for (const double value : values) { if (!std::isfinite(value)) { return false; } }
    return true;
}
template<typename T>
void require_uniform_pool(const std::vector<T>& values)
{
    require_pool(values.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
                 "Input snapshot metadata is too large");
#ifdef __MPI
    const int count = static_cast<int>(values.size());
    int smallest = 0;
    int largest = 0;
    const int one = 1;
    Parallel_Reduce::reduce_comm(&count,&smallest,one,MPI_MIN,POOL_WORLD);
    Parallel_Reduce::reduce_comm(&count,&largest,one,MPI_MAX,POOL_WORLD);
    require_pool(smallest == largest,"Input snapshot metadata lengths differ across pool");
    std::vector<T> minimum(values.size());
    std::vector<T> maximum(values.size());
    // Batched exact comparison, including integer string bytes; no per-byte collectives.
    Parallel_Reduce::reduce_comm(values.data(),minimum.data(),count,MPI_MIN,POOL_WORLD);
    Parallel_Reduce::reduce_comm(values.data(),maximum.data(),count,MPI_MAX,POOL_WORLD);
    require_pool(minimum == maximum,"Input snapshot metadata differs across pool");
#endif
}
}
InputDensityPotentialSnapshot::InputDensityPotentialSnapshot() = default;
InputDensityPotentialSnapshot::~InputDensityPotentialSnapshot() = default;
InputDensityPotentialSnapshot::InputDensityPotentialSnapshot(InputDensityPotentialSnapshot&& other) noexcept = default;
InputDensityPotentialSnapshot& InputDensityPotentialSnapshot::operator=(InputDensityPotentialSnapshot&& other) noexcept = default;
bool InputDensityPotentialSnapshot::has_value() const { return static_cast<bool>(charge_); }
void InputDensityPotentialSnapshot::require_value() const
{
    if (!charge_) { throw std::logic_error("Input density-potential snapshot is empty or moved from"); }
}
const Charge& InputDensityPotentialSnapshot::reference_charge() const { require_value(); return *charge_; }
const ModuleBase::matrix& InputDensityPotentialSnapshot::effective_potential_ry() const { require_value(); return effective_ry_; }
const ModuleBase::matrix& InputDensityPotentialSnapshot::fixed_potential_ry() const { require_value(); return fixed_ry_; }
const DensityPotentialSnapshot& InputDensityPotentialSnapshot::rebuilt_hxc() const { require_value(); return hxc_; }
const InputPotentialStamp& InputDensityPotentialSnapshot::stamp() const { require_value(); return stamp_; }
double InputDensityPotentialSnapshot::normalized_hxc_residual() const { require_value(); return residual_; }
void InputDensityPotentialSnapshot::validate_context(const UnitCell& cell) const
{
    require_pool(has_value(),"Input snapshot is missing on a pool rank");
    const bool valid = valid_inputs(*charge_,cell,DensitySnapshotPseudopotential::NormConserving,0)
        && XC_Functional::is_builtin_pbe() && context_domain(*charge_);
    require_pool(valid,"Input snapshot borrowed context is unsupported or changed");
    const auto context = visible_context(*charge_,cell);
    const bool unchanged = context.integers == context_integers_ && context.reals == context_reals_
        && context.addresses == context_addresses_;
    require_pool(unchanged,"Input snapshot borrowed geometry/FFT/XC metadata changed");
    // Compare array values only after their size/address headers are unchanged.
    std::vector<int> mappings;
    std::vector<double> reciprocal;
    capture_mappings(*charge_,mappings,reciprocal);
    require_pool(mappings == context_mappings_ && reciprocal == context_reciprocal_,
                 "Input snapshot borrowed reciprocal or FFT mappings changed");
}
InputDensityPotentialSnapshot capture_pbe_input_potential_snapshot(
    const Charge& rho_in, const ModuleBase::matrix& effective_ry,
    const std::vector<double>& fixed_ry, const UnitCell& cell,
    const DensitySnapshotPseudopotential pseudopotential, const int gga_grad,
    const InputPotentialStamp& stamp, const double relative_l2_tolerance)
{
    const bool supported = valid_inputs(rho_in,cell,pseudopotential,gga_grad)
        && XC_Functional::is_builtin_pbe();
    require_pool(supported,"Unsupported input density-potential snapshot source");
    // Bound both label payloads before their local vector/string packing.
    const std::size_t label_bound = (static_cast<std::size_t>(std::numeric_limits<int>::max())-32)/2;
    const bool label_sizes = stamp.frame.size() <= label_bound && stamp.source_version.size() <= label_bound;
    require_pool(label_sizes,"Input snapshot labels exceed the supported metadata count");
    const bool shape = valid_potential(effective_ry,rho_in.nrxx)
        && fixed_ry.size() == static_cast<std::size_t>(rho_in.nrxx) && finite_vector(fixed_ry)
        && stamp.electronic_step >= 0 && stamp.scf_iteration > 0 && std::isfinite(stamp.time_au)
        && !stamp.frame.empty() && !stamp.source_version.empty()
        && std::isfinite(relative_l2_tolerance) && relative_l2_tolerance >= 0.0 && context_domain(rho_in);
    require_pool(shape,"Invalid input density-potential snapshot shape/value/stamp");
    ContextValues configuration = public_xc_configuration();
    configuration.integers.insert(configuration.integers.end(), {stamp.electronic_step,stamp.scf_iteration,
        rho_in.rhopw->nx,rho_in.rhopw->ny,rho_in.rhopw->nz,rho_in.rhopw->nxyz});
    append_string(configuration.integers,stamp.frame);
    append_string(configuration.integers,stamp.source_version);
    configuration.reals.insert(configuration.reals.end(), {stamp.time_au,relative_l2_tolerance,
        cell.lat0,cell.omega,cell.tpiba,cell.tpiba2});
    append_matrix(configuration.reals,cell.latvec);
    require_pool(finite_vector(configuration.reals),"Nonfinite input snapshot XC/cell configuration");
    require_uniform_pool(configuration.integers);
    require_uniform_pool(configuration.reals);

    InputDensityPotentialSnapshot result;
    result.charge_.reset(new Charge());
    result.charge_->set_rhopw(rho_in.rhopw);
    result.charge_->allocate(1,false,false,0);
    result.charge_->pgrid = rho_in.pgrid;
    std::copy(rho_in.rho[0],rho_in.rho[0]+rho_in.nrxx,result.charge_->rho[0]);
    std::copy(rho_in.rho_core,rho_in.rho_core+rho_in.nrxx,result.charge_->rho_core);
    result.effective_ry_ = effective_ry;
    result.fixed_ry_.create(1,rho_in.nrxx);
    std::copy(fixed_ry.begin(),fixed_ry.end(),result.fixed_ry_.c);
    result.stamp_ = stamp;
    const auto context = visible_context(*result.charge_,cell);
    result.context_integers_ = context.integers;
    result.context_reals_ = context.reals;
    result.context_addresses_ = context.addresses;
    capture_mappings(*result.charge_,result.context_mappings_,result.context_reciprocal_);
    require_pool(finite_vector(result.context_reals_) && finite_vector(result.context_reciprocal_),
                 "Nonfinite input snapshot borrowed reciprocal geometry");
    result.hxc_ = evaluate_pbe_hxc_snapshot(*result.charge_,cell,pseudopotential,gga_grad);
    double squared_error = 0.0;
    double squared_reference = 0.0;
    for (int ir=0;ir<rho_in.nrxx;++ir)
    {
        const double reference = result.hxc_.hxc_ry(0,ir);
        const double difference = result.effective_ry_(0,ir)-result.fixed_ry_(0,ir)-reference;
        squared_error += difference*difference;
        squared_reference += reference*reference;
    }
    Parallel_Reduce::reduce_pool(squared_error);
    Parallel_Reduce::reduce_pool(squared_reference);
    const double denominator = std::max(1.0,std::sqrt(squared_reference));
    result.residual_ = std::sqrt(squared_error)/denominator;
    const bool matched = std::isfinite(result.residual_) && std::isfinite(squared_reference)
        && result.residual_ <= relative_l2_tolerance;
    require_pool(matched,"Input rho and Veff-Vfixed do not match rebuilt PBE Hxc");
    result.validate_context(cell);
    return result;
}
}
