#include "source_lcao/module_rt/imag_time_lcao_symmetry.h"
#include "esolver_ks_lcao_imag_time.h"

#include "source_base/global_function.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_common.h"
#include "source_cell/cal_ux.h"
#include "source_estate/elecstate.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_io/module_hs/pos_op_mat.h"
#include "source_io/module_unk/unk_overlap_lcao.h"
#include "source_io/module_wf/write_wfc_nao.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/module_rt/imag_time_hybrid_force.h"
#include "source_lcao/module_rt/imag_time_lcao_ao.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_base_io.h"

#include <algorithm>
#include <cstdio>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace ModuleESolver
{
namespace
{
using Complex = std::complex<double>;
using Matrix = ModuleBase::ComplexMatrix;
using module_rt::KSpaceMatrices;
using module_rt::MaterialEvaluation;

KSpaceMatrices collect_occupied(const psi::Psi<Complex>& states, const Parallel_Orbitals& layout, const int nocc)
{
    const int nlocal = layout.get_global_row_size();
    const Matrix zero(nlocal, nocc);
    KSpaceMatrices matrices(states.get_nk(), zero);
    for (int ik = 0; ik < states.get_nk(); ++ik)
    {
        for (int band = 0; band < states.get_nbands(); ++band)
        {
            const int index = layout.local2global_col(band);
            if (index >= nocc)
            {
                continue;
            }
            for (int row = 0; row < states.get_nbasis(); ++row)
            {
                const int ao = layout.local2global_row(row);
                matrices[ik](ao, index) = states(ik, band, row);
            }
        }
#ifdef __MPI
        Matrix& matrix = matrices[ik];
        Parallel_Reduce::reduce_comm_in_place(matrix.c, matrix.size, MPI_SUM, layout.comm());
#endif
    }
    return matrices;
}

void distribute_occupied(const KSpaceMatrices& matrices, const Parallel_Orbitals& layout, psi::Psi<Complex>& states)
{
    const int nocc = matrices.front().nc;
    for (int ik = 0; ik < states.get_nk(); ++ik)
    {
        for (int band = 0; band < states.get_nbands(); ++band)
        {
            const int index = layout.local2global_col(band);
            if (index >= nocc)
            {
                continue;
            }
            for (int row = 0; row < states.get_nbasis(); ++row)
            {
                const int ao = layout.local2global_row(row);
                states(ik, band, row) = matrices[ik](ao, index);
            }
        }
    }
}

void set_force_edm(const module_rt::ImagTimeHybridResult& solution, const Parallel_Orbitals& layout,
                   std::vector<Matrix>& edm)
{
    const std::size_t nk = solution.occupied.size();
    edm.resize(nk);
    for (std::size_t ik = 0; ik < nk; ++ik)
    {
        const Matrix& c = solution.occupied[ik];
        const Matrix ct = ModuleBase::transpose(c, true);
        const Matrix weighted = (2.0 / nk) * c * solution.multipliers[ik] * ct;
        edm[ik].create(layout.ncol, layout.nrow);
        // DensityMatrix uses column-major, conjugate-first storage.
        for (int col = 0; col < layout.ncol; ++col)
        {
            const int global_col = layout.local2global_col(col);
            for (int row = 0; row < layout.nrow; ++row)
            {
                const int global_row = layout.local2global_row(row);
                edm[ik](col, row) = std::conj(weighted(global_row, global_col));
            }
        }
    }
}

double relative_antihermitian_norm(const Matrix& matrix)
{
    const Matrix difference = matrix - ModuleBase::transpose(matrix, true);
    double squared_error = 0.0;
    double squared_norm = 0.0;
    for (int i = 0; i < matrix.size; ++i)
    {
        squared_error += std::norm(difference.c[i]);
        squared_norm += std::norm(matrix.c[i]);
    }
    return std::sqrt(squared_error / std::max(1.0, squared_norm));
}

double density_change(const KSpaceMatrices& occupied, const KSpaceMatrices& metric, KSpaceMatrices& previous,
                      const module_rt::ImagTimeExecution& execution)
{
    std::vector<double> norms(occupied.size(), 0.0);
    std::vector<double> changes(occupied.size(), 0.0);
    const bool have_previous = !previous.empty();
    previous.resize(occupied.size());
    execution.for_each(occupied.size(), [&](const int ik) {
        const Matrix& c = occupied[ik];
        const Matrix dual = ModuleBase::transpose(c, true);
        const Matrix density = c * dual;
        const Matrix gram = dual * metric[ik] * c;
        norms[ik] = std::real(ModuleBase::trace(gram * gram));
        if (have_previous)
        {
            const Matrix difference = density - previous[ik];
            const Matrix weighted = metric[ik] * difference;
            changes[ik] = std::real(ModuleBase::trace(weighted * weighted));
        }
        previous[ik] = density;
    });
    const double squared_norm = execution.sum(std::accumulate(norms.begin(), norms.end(), 0.0));
    const double squared_change = execution.sum(std::accumulate(changes.begin(), changes.end(), 0.0));
    if (!have_previous)
    {
        return std::numeric_limits<double>::infinity();
    }
    return std::sqrt(std::max(0.0, squared_change) / std::max(1.0, squared_norm));
}

double hubbard_change(const UnitCell& cell, const Plus_U_Base& dftu, std::vector<std::vector<double>>& previous)
{
    const bool have_previous = !previous.empty();
    previous.resize(cell.nat);
    double max_change = 0.0;
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        const int l = dftu.get_l_channel(cell.iat2it[atom]);
        if (l < 0)
        {
            continue;
        }
        const int dimension = 2 * (2 * l + 1);
        std::vector<double> occupation(dimension * dimension);
        dftu.occmat().get_flat(atom, l, occupation);
        double squared_change = 0.0;
        if (have_previous)
        {
            for (std::size_t i = 0; i < occupation.size(); ++i)
            {
                const double difference = occupation[i] - previous[atom][i];
                squared_change += difference * difference;
            }
        }
        max_change = std::max(max_change, std::sqrt(squared_change));
        previous[atom].swap(occupation);
    }
    return max_change;
}
} // namespace

void ESolver_KS_LCAO_ImagTime::before_scf(UnitCell& cell, const int istep)
{
    if (this->inp_->symmetry == "1" && istep > 0) { this->analyze_cell_symmetry(cell); }
    ESolver_KS_LCAO<Complex, Complex>::before_scf(cell, istep);
}

void ESolver_KS_LCAO_ImagTime::after_scf(UnitCell&, int, bool)
{
    // The bootstrap SCF provides a guess. Only output the accepted finite-field state.
}

void ESolver_KS_LCAO_ImagTime::runner(BaseCell& base, const int istep)
{
    base.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& cell = static_cast<UnitCell&>(base);
    const Input_para& inp = *this->inp_;
    const bool relax = inp.calculation == "relax";
    const bool strict = !relax || istep + 1 == inp.relax_nmax;
    this->scf_nmax_flag = false;
    this->conv_esolver = false;
    this->niter = 0;
    Initialization initialization = Initialization::atomic;
    bool saved_seed = false;
    if (istep == 0 && inp.init_wfc == "file" && inp.init_wfc_file_format == "binary")
    {
        int rank = 0;
#ifdef __MPI
        int ranks = 0;
        Parallel_Reduce::communicator_info(this->pv.comm(), ranks, rank);
#endif
        std::string error;
        if (rank == 0)
        {
            try
            {
                saved_seed = module_rt::imag_time_wfc_step(inp.read_file_dir) >= 0;
                if (saved_seed)
                {
                    const int orbitals = this->pv.get_global_row_size();
                    this->ionic_phases_ = module_rt::read_imag_time_phases(inp.read_file_dir, cell, this->kv,
                                                                          inp, orbitals, this->images_);
                }
            }
            catch (const std::exception& exception)
            {
                error = exception.what();
            }
        }
#ifdef __MPI
        Parallel_Common::bcast_bool(saved_seed);
        Parallel_Common::bcast_string(error);
        int count = this->ionic_phases_.size();
        Parallel_Common::bcast_int(count);
        this->ionic_phases_.resize(count);
        if (count > 0) { Parallel_Common::bcast_double(this->ionic_phases_.data(), count); }
        if (saved_seed && error.empty())
        {
            const int size = 3 * cell.nat;
            this->images_.positions.resize(size);
            this->images_.offsets.resize(size);
            Parallel_Common::bcast_double(this->images_.positions.data(), size);
            Parallel_Common::bcast_int(this->images_.offsets.data(), size);
        }
#endif
        if (!error.empty()) { throw std::invalid_argument(error); }
        if (rank == 0 && saved_seed)
        {
            std::cout << "SHG_IMAG_RESTART wilson_phases=" << this->ionic_phases_.size() << std::endl;
            if (this->ionic_phases_.empty() && module_rt::imaginary_time_field_ha(inp) != std::array<double, 3>{})
            {
                std::cout << "WARNING: legacy sHG seed lacks Wilson phases; initializing a new polarization branch."
                          << std::endl;
            }
        }
    }
    if (istep == 0 && !saved_seed && !inp.shg_imag_skip_init_scf)
    {
        const int nocc = static_cast<int>(std::round(inp.nelec));
        if (nocc < 1 || nocc != inp.nelec || nocc >= inp.nbands)
        {
            throw std::invalid_argument("sHG imaginary time requires an integer spinor occupation and empty bands");
        }
        ESolver_KS::runner(base, istep);
        double valence_max_ry = -std::numeric_limits<double>::infinity();
        double conduction_min_ry = std::numeric_limits<double>::infinity();
        for (int ik = 0; ik < this->kv.get_nks(); ++ik)
        {
            valence_max_ry = std::max(valence_max_ry, this->pelec->ekb(ik, nocc - 1));
            conduction_min_ry = std::min(conduction_min_ry, this->pelec->ekb(ik, nocc));
        }
        const double gap_ha = 0.5 * (conduction_min_ry - valence_max_ry);
        const bool reached_limit = this->scf_nmax_flag && this->niter == inp.scf_nmax;
        const bool loose_density = reached_limit && this->drho >= 0.0 && this->drho < 1e-4;
        std::cout << "SHG_IMAG_INIT_SCF ionic_step=" << istep << " iterations=" << this->niter
                  << " drho=" << this->drho << " gap_ha=" << gap_ha
                  << " converged=" << this->conv_esolver << std::endl;
        if (!std::isfinite(gap_ha) || gap_ha <= 0.0 || (!this->conv_esolver && !loose_density))
        {
            throw std::runtime_error("sHG initial zero-field SCF needs a positive indirect gap and either convergence "
                                     "or drho < 1e-4 at scf_nmax; see SHG_IMAG_INIT_SCF");
        }
        if (!this->conv_esolver)
        {
            std::cout << "SHG_IMAG_INIT_SCF_LOOSE accepting gapped bootstrap at scf_nmax" << std::endl;
        }
        initialization = Initialization::zero_field_scf;
        this->scf_nmax_flag = false;
        this->conv_esolver = false;
    }
    else
    {
        this->before_scf(cell, istep);
        if (saved_seed) { initialization = Initialization::saved_seed; }
        else if (istep > 0) { initialization = Initialization::finite_field_restart; }
    }
    // Rephase the incoming coefficients once, before the new-metric
    // orthogonalization. The strict recheck is already in this AO frame.
    const bool continuing = saved_seed || (relax && istep > 0);
    const auto changes = this->images_.advance(cell, continuing);
    for (int row = 0; !changes.empty() && row < this->psi->get_nbasis(); ++row)
    {
        const int ao = this->pv.local2global_row(row);
        const auto& translation = changes[cell.iwt2iat[ao]];
        if (translation.norm2() == 0.0) { continue; }
        for (int ik = 0; ik < this->psi->get_nk(); ++ik)
        {
            const double angle = ModuleBase::TWO_PI * (this->kv.kvec_d[ik] * translation);
            const auto phase = std::polar(1.0, angle);
            for (int band = 0; band < this->psi->get_nbands(); ++band) { (*this->psi)(ik, band, row) *= phase; }
        }
    }
    auto convergence = this->propagate(cell, istep, strict, initialization);
    if (inp.cal_force)
    {
        this->accepted_force_ = this->evaluate_force(base);
        // Recheck a geometry that can end relaxation early. The maximum
        // movable force is tested in the same Ry/bohr units as the driver.
        if (relax && !strict)
        {
            double max_movable = 0.0;
            for (int atom = 0; atom < cell.nat; ++atom)
            {
                const auto& mobility = cell.atoms[cell.iat2it[atom]].mbl[cell.iat2ia[atom]];
                for (int axis = 0; axis < 3; ++axis)
                {
                    if (mobility[axis])
                    {
                        const double component = std::abs(this->accepted_force_(atom, axis));
                        max_movable = std::max(max_movable, component);
                    }
                }
            }
            if (max_movable <= inp.force_thr)
            {
                std::cout << "SHG_IMAG_FINAL_RECHECK ionic_step=" << istep << std::endl;
                convergence = this->propagate(cell, istep, true, Initialization::finite_field_restart);
                this->RA.for_2d(cell, this->gd, this->pv, false, cell.get_npol(), this->orb_.cutoffs());
                this->accepted_force_ = this->evaluate_force(base);
            }
        }
    }
    this->conv_esolver = convergence != ElectronicConvergence::approximate;
    if (inp.uses_imag_time_bfgs())
    {
        this->trial_convergence_ = convergence;
        return;
    }
    const bool seed_ready = convergence == ElectronicConvergence::strict;
    this->output_electronic_state(cell, istep, seed_ready);
}

void ESolver_KS_LCAO_ImagTime::finish_ionic_trial(UnitCell& cell, const int istep, const bool accepted)
{
    // BFGS can try several different displacements from one geometry. The
    // coefficients are rank-local. Only the small phase table is replicated.
    auto* const coefficients = this->psi->get_pointer() - this->psi->get_psi_bias();
    const auto count = this->psi->size();
    if (accepted)
    {
        this->base_coefficients_.assign(coefficients, coefficients + count);
        this->base_phases_ = this->ionic_phases_;
        this->base_images_ = this->images_;
        const bool seed_ready = this->trial_convergence_ == ElectronicConvergence::strict;
        this->output_electronic_state(cell, istep, seed_ready);
        return;
    }
    if (this->base_coefficients_.size() != count)
    {
        throw std::logic_error("Cannot restore the accepted ionic wavefunctions after a layout change");
    }
    std::copy(this->base_coefficients_.begin(), this->base_coefficients_.end(), coefficients);
    this->ionic_phases_ = this->base_phases_;
    this->images_ = this->base_images_;
    module_dm::dm_from_psi(&this->pv, this->pelec->wg, *this->psi, *this->dmat.dm);
    if (this->inp_->dft_plus_u == 1) { this->dftu_->set_occmat_stale(); }
    this->conv_esolver = false;
    std::cout << "SHG_IMAG_IONIC_ROLLBACK ionic_step=" << istep
              << " restored_phases=" << this->ionic_phases_.size() << std::endl;
}

ESolver_KS_LCAO_ImagTime::ElectronicConvergence ESolver_KS_LCAO_ImagTime::propagate(UnitCell& cell, const int istep, const bool strict,
                                       const Initialization initialization)
{
    const Input_para& inp = *this->inp_;
    const bool reuse_occupied = initialization != Initialization::atomic;
    module_rt::ImagTimeExecution execution;
    execution.wide_initial_wilson_branch = inp.shg_imag_wide_branch;
    execution.threads = true;
#ifdef __MPI
    const auto communicator = this->pv.comm();
    Parallel_Reduce::communicator_info(communicator, execution.ranks, execution.rank);
    execution.sum_real = [communicator](double* values, const int count) {
        Parallel_Reduce::reduce_comm_in_place(values, count, MPI_SUM, communicator);
    };
    execution.sum_complex = [communicator](Complex* values, const int count) {
        Parallel_Reduce::reduce_comm_in_place(values, count, MPI_SUM, communicator);
    };
    execution.maximum = [communicator](int& value) {
        Parallel_Reduce::reduce_comm_in_place(&value, 1, MPI_MAX, communicator);
    };
#endif

    const int nocc = static_cast<int>(std::round(inp.nelec));
    if (nocc < 1 || nocc != inp.nelec || nocc >= inp.nbands)
    {
        throw std::invalid_argument("sHG imaginary time requires an integer spinor occupation and empty bands");
    }
    const auto mesh = module_rt::full_lcao_mp_mesh(this->kv);
    const int nk = this->kv.get_nks();
    for (int ik = 0; ik < nk; ++ik)
    {
        if (std::abs(this->kv.wk[ik] - 1.0 / nk) > 1e-9)
        {
            throw std::invalid_argument("sHG imaginary time requires uniform k weights");
        }
        for (int ib = 0; ib < inp.nbands; ++ib)
        {
            this->pelec->wg(ik, ib) = ib < nocc ? 1.0 / nk : 0.0;
        }
    }
    const std::array<double, 3> electric = module_rt::imaginary_time_field_ha(inp);
    const std::array<ModuleBase::Vector3<double>, 3> lattice = {{cell.a1, cell.a2, cell.a3}};
    std::array<std::array<double, 3>, 3> lattice_bohr;
    for (int axis = 0; axis < 3; ++axis)
    {
        for (int cart = 0; cart < 3; ++cart)
        {
            lattice_bohr[axis][cart] = lattice[axis][cart] * cell.lat0;
        }
    }
    auto& hamilt = dynamic_cast<hamilt::HamiltLCAO<Complex, Complex>&>(*this->p_hamilt);
    const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(inp.ks_solver);
    module_rt::HybridFieldGeometry geometry;
    geometry.ao_images = this->images_.ao_images(cell, this->pv.get_global_row_size());
    const auto material_hamiltonian = [&](const bool complete) {
        KSpaceMatrices result(nk);
        for (int ik = 0; ik < nk; ++ik)
        {
            hamilt.updateHk(ik);
            if (complete)
            {
                result[ik] = module_rt::gather_lcao_square(this->pv, hamilt.getHk(), column_major);
            }
            else
            {
                const int owner = ik % execution.ranks;
                result[ik] = module_rt::gather_lcao_square_owner(this->pv, hamilt.getHk(), column_major, owner);
            }
            if (result[ik].size != 0)
            {
                result[ik] *= 0.5;
            }
        }
        return result;
    };
    const auto rebuild_material = [&](const KSpaceMatrices& orbitals) {
        distribute_occupied(orbitals, this->pv, *this->psi);
        module_dm::dm_from_psi(&this->pv, this->pelec->wg, *this->psi, *this->dmat.dm);
        this->dmat.dm->cal_dmr(-1);
        LCAO_domain::dm2rho(this->dmat.dm->get_dmr_vec(), inp.nspin, &this->chr, inp.nelec, cell.omega, false);
        unitcell::cal_ux(cell, inp.nspin);
        this->pelec->pot->update_from_charge(&this->chr, &cell);
        if (inp.dft_plus_u == 1)
        {
            this->dftu_->set_occmat_stale();
        }
        hamilt.refresh(true);
    };
    KSpaceMatrices initial_hamiltonian(nk);
    for (int ik = 0; ik < nk; ++ik)
    {
        hamilt.updateHk(ik);
        geometry.metric.push_back(module_rt::gather_lcao_square(this->pv, hamilt.getSk(), column_major));
        if (!reuse_occupied)
        {
            const int owner = ik % execution.ranks;
            initial_hamiltonian[ik] = module_rt::gather_lcao_square_owner(this->pv, hamilt.getHk(), column_major, owner);
            if (execution.rank == owner)
            {
                initial_hamiltonian[ik] *= 0.5;
            }
        }
    }
    KSpaceMatrices initial;
    if (reuse_occupied)
    {
        const auto previous = collect_occupied(*this->psi, this->pv, nocc);
        initial = module_rt::normalize_imag_time_occupied(previous, geometry.metric, execution);
        rebuild_material(initial);
        initial_hamiltonian = material_hamiltonian(false);
    }
    const auto bands = module_rt::imag_time_bands(geometry.metric, initial_hamiltonian, nocc, inp.nbands, true, execution);
    if (!reuse_occupied)
    {
        distribute_occupied(bands.vectors, this->pv, *this->psi);
        initial = collect_occupied(*this->psi, this->pv, nocc);
    }
    for (int ik = 0; ik < nk; ++ik)
    {
        for (int band = 0; band < inp.nbands; ++band)
        {
            this->pelec->ekb(ik, band) = 2.0 * bands.energies_ha[ik][band];
        }
    }
    const double gap_ha = bands.conduction_min_ha - bands.valence_max_ha;
    if (execution.rank == 0)
    {
        const char* mode = reuse_occupied ? "finite_field_restart" : "atomic_generalized_eigensolve";
        if (initialization == Initialization::saved_seed) { mode = "saved_finite_field_seed"; }
        int mother_scf_iterations = 0;
        if (initialization == Initialization::zero_field_scf)
        {
            mode = "zero_field_scf";
            mother_scf_iterations = this->niter;
        }
        std::cout << "SHG_IMAG_INITIAL ionic_step=" << istep << " mode=" << mode
                  << " mother_scf_iterations=" << mother_scf_iterations << " gap_ha=" << gap_ha
                  << " gap_floor_ha=" << bands.preconditioner_floor_ha << std::endl;
    }
    module_rt::StaticLcaoMagneticReduction magnetic;
    double assembled_hermiticity = 0.0;
    int material_evaluations = 0;
    const auto evaluate_material = [&](const KSpaceMatrices& orbitals, const bool representatives_only) {
        ++material_evaluations;
        rebuild_material(orbitals);
        MaterialEvaluation evaluation;
        double band_energy_ry = 0.0;
        assembled_hermiticity = 0.0;
        KSpaceMatrices hamiltonians(nk);
        std::vector<int> tasks(nk);
        std::iota(tasks.begin(), tasks.end(), 0);
        if (representatives_only) { tasks = magnetic.plan.point_representatives; }
        for (int index = 0; index < static_cast<int>(tasks.size()); ++index)
        {
            const int ik = tasks[index];
            // All AO-distributed ranks contribute their tile for each owned k.
            hamilt.updateHk(ik);
            const int owner = index % execution.ranks;
            hamiltonians[ik] = module_rt::gather_lcao_square_owner(this->pv, hamilt.getHk(), column_major, owner);
        }
        const Matrix zero_gradient(orbitals.front().nr, nocc);
        evaluation.gradient.resize(nk, zero_gradient);
        std::vector<double> energies(nk, 0.0);
        std::vector<double> hermiticity(nk, 0.0);
        execution.for_each(tasks.size(), [&](const int index) {
            const int ik = tasks[index];
            const double weight = representatives_only ? magnetic.plan.point_multiplicity[ik] : 1.0;
            const Matrix& hamiltonian = hamiltonians[ik];
            if (inp.shg_imag_debug)
            {
                hermiticity[ik] = relative_antihermitian_norm(hamiltonian);
            }
            const Matrix hc = hamiltonian * orbitals[ik];
            const Matrix dual = ModuleBase::transpose(orbitals[ik], true);
            energies[ik] = weight * std::real(ModuleBase::trace(dual * hc)) / nk;
            evaluation.gradient[ik] = 0.5 * hc;
        });
        execution.sum(evaluation.gradient);
        if (representatives_only)
        { evaluation.gradient = magnetic.points->restore_covectors(evaluation.gradient, execution); }
        band_energy_ry = execution.sum(std::accumulate(energies.begin(), energies.end(), 0.0));
        if (inp.shg_imag_debug && execution.sum_real)
        {
            execution.sum_real(hermiticity.data(), nk);
        }
        assembled_hermiticity = *std::max_element(hermiticity.begin(), hermiticity.end());
        this->pelec->f_en.eband = band_energy_ry;
        this->pelec->f_en.deband = this->pelec->cal_delta_eband(cell);
        this->pelec->f_en.descf = 0.0;
        this->pelec->f_en.demet = 0.0;
        if (inp.dft_plus_u == 1)
        {
            this->pelec->set_dftu_energy(this->dftu_->get_energy());
        }
        this->pelec->cal_energies(2, inp.imp_sol, inp.sc_mag_switch, inp.dft_plus_u, inp.assume_isolated);
        evaluation.energy = 0.5 * this->pelec->f_en.etot;
        return evaluation;
    };
    const module_rt::MaterialObjective full_material = [&](const KSpaceMatrices& orbitals) {
        return evaluate_material(orbitals, false);
    };
    const module_rt::MaterialObjective material = [&](const KSpaceMatrices& orbitals) {
        const bool representatives_only = magnetic.points != nullptr;
        return evaluate_material(orbitals, representatives_only);
    };
    const auto links = module_rt::static_lcao_links(cell, this->kv, electric);
    Position_op position;
    unkOverlap_lcao moments;
    if (!links.empty())
    {
        module_rt::prepare_static_lcao_moments(moments, cell, this->kv, this->gd, this->orb_, this->pv);
        geometry.cross_overlap = module_rt::gather_static_lcao_links(moments, cell, this->kv, this->pv, links);
        const int orbitals = this->pv.get_global_row_size();
        position.init(cell, this->pv, this->orb_, false, orbitals);
    }
    geometry.source_dipole = module_rt::gather_static_lcao_dipole(cell, this->kv, this->pv, *hamilt.getSR(),
                                                                position, electric);
    if (inp.symmetry == "1")
    {
        const auto full_hamiltonian = material_hamiltonian(true);
        const std::array<int, 3> fft = {{this->pw_rho->nx, this->pw_rho->ny, this->pw_rho->nz}};
        const auto strings = module_rt::spectral_k_strings(mesh, lattice_bohr, electric);
        const Plus_U_Base* hubbard = inp.dft_plus_u == 1 ? this->dftu_.get() : nullptr;
        magnetic = module_rt::make_static_lcao_magnetic_reduction(cell, this->kv, this->pv, fft, electric,
            strings, geometry.metric, full_hamiltonian, initial, geometry.cross_overlap, geometry.source_dipole, hubbard, 1e-6);
        if (execution.rank == 0)
        {
            std::cout << "SHG_IMAG_SYMMETRY full_k=" << nk
                      << " representative_k=" << magnetic.plan.point_representatives.size()
                      << " compatible_operations=" << magnetic.plan.maps.size()
                      << " metric_error=" << magnetic.metric_error
                      << " hamiltonian_error=" << magnetic.hamiltonian_error
                      << " occupied_error=" << magnetic.occupied_error
                      << " full_fallback=" << (magnetic.points == nullptr) << std::endl;
            for (const auto& reason : magnetic.plan.rejected)
            { std::cout << "SHG_IMAG_SYMMETRY_REJECT " << reason << std::endl; }
        }
    }
    const module_rt::HybridFiniteFieldOperator field = [&]() {
        if (magnetic.points)
        {
            return module_rt::HybridFiniteFieldOperator(mesh, lattice_bohr, electric, std::move(geometry),
                                                         execution, initial, magnetic.strings);
        }
        return module_rt::HybridFiniteFieldOperator(mesh, lattice_bohr, electric, std::move(geometry), execution);
    }();
    if (inp.symmetry == "1" && execution.rank == 0)
    {
        std::cout << "SHG_IMAG_STRING_REDUCTION full=" << magnetic.plan.strings.size()
                  << " independent=" << field.independent_strings() << std::endl;
    }
    initial_hamiltonian.clear();
    int rank = 0;
#ifdef __MPI
    int ranks = 0;
    Parallel_Reduce::communicator_info(this->pv.comm(), ranks, rank);
#endif
    module_rt::HybridFieldEvaluation ionic_chart;
    const module_rt::HybridFieldEvaluation* branch = nullptr;
    if (!this->ionic_phases_.empty())
    {
        ionic_chart = field.continue_ionic_branch(initial, this->ionic_phases_);
        branch = &ionic_chart;
    }
    if (inp.shg_imag_debug && !links.empty())
    {
        const double step = 1e-5;
        const auto derivative = module_rt::audit_imag_time_direction(field, full_material, initial, step, branch);
        if (rank == 0)
        {
            std::cout << std::setprecision(16) << "SHG_IMAG_GRADIENT_AUDIT displacement=" << step
                      << " analytical_ha=" << derivative.analytical << " fd_ha=" << derivative.numerical
                      << " material_analytical_ha=" << derivative.material_analytical
                      << " material_fd_ha=" << derivative.material_numerical
                      << " field_analytical_ha=" << derivative.field_analytical
                      << " field_fd_ha=" << derivative.field_numerical
                      << " repeat_delta_energy_ha=" << derivative.repeat_energy_change
                      << " repeat_delta_material_ha=" << derivative.repeat_material_change
                      << " repeat_delta_field_ha=" << derivative.repeat_field_change
                      << " repeat_residual_ha=" << derivative.repeat_residual
                      << std::endl;
        }
    }
    const double orbital_tolerance = strict || inp.shg_imag_orbital_thr_explicit
        ? inp.shg_imag_orbital_thr : 3e-6;
    const ModuleBase::Vector3<double> electric_vector(electric[0], electric[1], electric[2]);
    const double field_strength = electric_vector.norm();
    KSpaceMatrices previous_density;
    std::vector<std::vector<double>> previous_occupation;
    std::array<double, 3> previous_magnetization = {{0.0, 0.0, 0.0}};
    double previous_dipole = 0.0;
    const int confirmations = strict || inp.shg_imag_consecutive_explicit ? inp.shg_imag_consecutive : 1;
    int consecutive = 0;
    double latest_density = std::numeric_limits<double>::infinity();
    double latest_hubbard = std::numeric_limits<double>::infinity();
    const auto check_convergence = [&](const module_rt::ImagTimeHybridResult& state) {
        if (magnetic.points)
        {
            const double density_covariance = module_rt::static_lcao_density_error(magnetic.plan, this->chr);
            double hubbard_covariance = 0.0;
            if (inp.dft_plus_u == 1)
            { hubbard_covariance = module_rt::static_lcao_hubbard_error(magnetic, *this->dftu_); }
            if (density_covariance > 1e-6 || hubbard_covariance > 1e-6)
            { throw std::domain_error("sHG accepted density or Hubbard matrix violates magnetic covariance; use symmetry=-1"); }
        }
        const double density = density_change(state.occupied, field.metric(), previous_density, execution);
        const double hubbard = inp.dft_plus_u == 1 ? hubbard_change(cell, *this->dftu_, previous_occupation) : 0.0;
        latest_density = density;
        latest_hubbard = hubbard;
        // The field energy is linear in E for a fixed occupied state. This is
        // its projected electronic dipole per cell (e bohr); ions are fixed.
        const double dipole = field_strength > 0.0 ? state.field.energy / field_strength : 0.0;
        const double dipole_change = std::abs(dipole - previous_dipole);
        previous_dipole = dipole;
        double squared_magnetization_change = 0.0;
        for (int spin = 0; spin < 3; ++spin)
        {
            const double* rho = this->chr.rho[spin + 1];
            double magnetization = std::accumulate(rho, rho + this->chr.nrxx, 0.0);
#ifdef __MPI
            Parallel_Reduce::reduce_pool(magnetization);
#endif
            magnetization *= cell.omega / this->chr.nxyz;
            const double change = magnetization - previous_magnetization[spin];
            squared_magnetization_change += change * change;
            previous_magnetization[spin] = magnetization;
        }
        const double magnetization = std::sqrt(squared_magnetization_change);
        const bool report = state.iterations % 10 == 0 || state.residual < orbital_tolerance;
        if (!report && !inp.shg_imag_debug)
        {
            consecutive = 0;
            return false;
        }
        std::vector<double> electron_counts(nk, 0.0);
        std::vector<double> projected_errors(nk, 0.0);
        execution.for_each(nk, [&](const int ik) {
            const Matrix& c = state.occupied[ik];
            const Matrix dual = ModuleBase::transpose(c, true);
            electron_counts[ik] = std::real(ModuleBase::trace(dual * field.metric()[ik] * c)) / nk;
            if (inp.shg_imag_debug)
            {
                const Matrix projected_field = dual * state.field.gradient[ik];
                projected_errors[ik] = relative_antihermitian_norm(projected_field);
            }
        });
        const double local_electrons = std::accumulate(electron_counts.begin(), electron_counts.end(), 0.0);
        const double electrons = execution.sum(local_electrons);
        if (inp.shg_imag_debug && execution.sum_real) { execution.sum_real(projected_errors.data(), nk); }
        const double projected_error = *std::max_element(projected_errors.begin(), projected_errors.end());
        const double hermiticity = std::max(assembled_hermiticity, projected_error);
        const double charge_error = std::abs(electrons - inp.nelec);
        const bool diagnostics_pass = dipole_change < inp.shg_imag_dipole_thr
                                      && charge_error < 1e-10 && magnetization < 1e-8 && hermiticity < 1e-10;
        const bool stable = state.residual < orbital_tolerance && density < inp.shg_imag_density_thr
                            && (inp.dft_plus_u != 1 || hubbard < inp.shg_imag_hubbard_thr)
                            && (!inp.shg_imag_debug || diagnostics_pass);
        consecutive = stable ? consecutive + 1 : 0;
        if (rank == 0 && report)
        {
            std::cout << std::setprecision(16) << "SHG_IMAG_ITER step=" << state.iterations
                      << " energy_ha=" << state.energy << " residual_ha=" << state.residual
                      << " density=" << density << " hubbard=" << hubbard << " charge_e=" << charge_error
                      << " dipole_e_bohr=" << dipole_change << " magnetization_mub=" << magnetization
                      << " material_evaluations=" << material_evaluations
                      << " debug=" << inp.shg_imag_debug << " h_hermiticity=" << hermiticity << " consecutive=" << consecutive << std::endl;
        }
        if (inp.shg_imag_debug && state.iterations > 0 && state.iterations % 10 == 0)
        {
            for (const double step : {1e-4, 1e-5, 1e-6})
            {
                const auto audit = module_rt::audit_imag_time_direction(field, full_material, state.occupied, step, &state.field);
                if (rank == 0)
                {
                    std::cout << std::setprecision(16) << "SHG_IMAG_GRADIENT_AUDIT accepted_step=" << state.iterations
                              << " displacement=" << step << " analytical_ha=" << audit.analytical
                              << " fd_ha=" << audit.numerical
                      << " material_analytical_ha=" << audit.material_analytical
                      << " material_fd_ha=" << audit.material_numerical
                      << " field_analytical_ha=" << audit.field_analytical
                      << " field_fd_ha=" << audit.field_numerical
                      << " repeat_delta_energy_ha=" << audit.repeat_energy_change
                      << " repeat_delta_material_ha=" << audit.repeat_material_change
                      << " repeat_delta_field_ha=" << audit.repeat_field_change
                      << " repeat_residual_ha=" << audit.repeat_residual
                      << std::endl;
                }
            }
            // Audit trials mutate the material density and +U occupations.
            // Restore the accepted state before the optimizer continues.
            material(state.occupied);
        }
        return consecutive >= confirmations;
    };
    module_rt::ImagTimeContinuation continuation;
    continuation.branch = branch;
    if (inp.calculation == "relax")
    {
        continuation.accept_stalled = [&](const module_rt::ImagTimeHybridResult& accepted, const int domain_rejections) {
            return domain_rejections == 0 && accepted.residual < 1e-5
                   && latest_density < std::min(1e-7, inp.shg_imag_density_thr)
                   && latest_hubbard < inp.shg_imag_hubbard_thr;
        };
    }
    const auto solution = module_rt::solve_imag_time_hybrid(field, material, initial, bands.inverse_preconditioner,
                                                           orbital_tolerance, inp.scf_nmax, check_convergence,
                                                           magnetic.points.get(), full_material, continuation);
    const auto accepted_material = full_material(solution.occupied);
    cell.magnet.compute_mag(cell.omega, this->chr.nrxx, this->chr.nxyz, this->chr.rho, inp.nspin,
                            false, inp.nelec, this->pelec->nelec_spin.data());
    this->ionic_phases_ = field.ionic_phases(solution.field, nocc);
    // The energy and forces here come from the rebuilt variational state.
    // The last Broyden potential difference belongs to the bootstrap only.
    this->pelec->vnew_exist = false;
    const bool seed_ready = strict && !solution.approximate;
    if (solution.approximate && rank == 0)
    {
        std::cout << "[APPROX_CONVERGED] ionic_step=" << istep << " residual_ha=" << solution.residual
                  << " density=" << latest_density << " hubbard=" << latest_hubbard
                  << " domain_rejections=0" << std::endl;
    }
    if (seed_ready)
    {
        const auto final_hamiltonian = material_hamiltonian(false);
        const auto final_bands = module_rt::imag_time_bands(field.metric(), final_hamiltonian, nocc, inp.nbands, false, execution);
        const double final_gap_ha = final_bands.conduction_min_ha - final_bands.valence_max_ha;
        if (rank == 0)
        {
            std::cout << "SHG_IMAG_FINAL_GAP ionic_step=" << istep << " gap_ha=" << final_gap_ha << std::endl;
        }
        if (!(final_gap_ha > 0.0))
        {
            throw std::domain_error("sHG final material Hamiltonian does not have a positive indirect spinor band gap");
        }
        for (int ik = 0; ik < nk; ++ik)
        {
            for (int band = 0; band < inp.nbands; ++band)
            {
                this->pelec->ekb(ik, band) = 2.0 * final_bands.energies_ha[ik][band];
            }
        }
        if (inp.out_wfc_lcao == 2)
        {
            const auto completed = module_rt::complete_s_metric_columns(solution.occupied, final_bands.vectors,
                                                                        field.metric());
            distribute_occupied(completed, this->pv, *this->psi);
        }
    }
    if (inp.symmetry == "1")
    {
        this->magnetic_force_plan_ = std::make_shared<const ModuleSymmetry::StaticMagneticPlan>(magnetic.plan);
    }
    // The common SCF writer reads the saved snapshot, which still holds the
    // zero-field initial state until the accepted finite-field density is copied.
    this->chr.save_rho_before_sum_band();
    double ionic_field_energy = 0.0;
    if (inp.cal_force)
    {
        set_force_edm(solution, this->pv, this->dmat.dm->edmk);
        this->field_force_ry_.create(cell.nat, 3);
    }
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        const int type = cell.iat2it[atom];
        const double position_dot_field = cell.lat0 * (electric_vector * this->images_.position(atom));
        const double ionic_charge = cell.atoms[type].ncpp.zv;
        ionic_field_energy -= ionic_charge * position_dot_field;
        if (!inp.cal_force || links.empty())
        {
            continue;
        }
        const auto force = module_rt::static_lcao_field_force(cell, this->kv, this->pv, *hamilt.getSR(),
            *this->two_center_bundle_.overlap_orb, position, moments, links, electric,
            solution.field.geometry_adjoint, atom, execution);
        for (int cart = 0; cart < 3; ++cart)
        {
            // Native overlap force already uses the replacement EDM set above.
            this->field_force_ry_(atom, cart) = 2.0 * (force[cart] + ionic_charge * electric[cart]);
            if (inp.shg_imag_debug)
            {
                auto derivatives = module_rt::gather_static_lcao_ao_derivatives(cell, this->kv, this->pv, *hamilt.getSR(),
                    *this->two_center_bundle_.overlap_orb, position, electric, atom, cart);
                derivatives.cross_overlap = module_rt::gather_static_lcao_link_derivatives(moments, cell, this->kv,
                    this->pv, links, atom, cart);
                const auto reference = module_rt::imag_time_hybrid_force(solution, derivatives, 0.0, 0.0);
                const double difference = force[cart] - reference.source_dipole - reference.field_metric - reference.field_link;
                if (rank == 0)
                {
                    std::cout << "SHG_IMAG_FORCE_AUDIT atom=" << atom << " cart=" << cart
                              << " difference_ha_bohr=" << difference << std::endl;
                }
                if (std::abs(difference) > 1e-10 * (1.0 + std::abs(force[cart])))
                {
                    throw std::runtime_error("sHG direct force contraction differs from matrix derivative reference");
                }
            }
        }
    }
    this->pelec->f_en.efield = 2.0 * (solution.field.energy + ionic_field_energy);
    this->pelec->f_en.calculate_etot();
    std::cout << std::setprecision(16) << "SHG_IMAG_TIME energy_ha=" << accepted_material.energy + solution.field.energy + ionic_field_energy
              << " field_ha=" << solution.field.energy << " residual_ha=" << solution.residual
              << " ionic_step=" << istep
              << " amag_mub=" << cell.magnet.abs_mag
              << " magnetization_x_mub=" << cell.magnet.tot_mag_nc[0]
              << " magnetization_y_mub=" << cell.magnet.tot_mag_nc[1]
              << " magnetization_z_mub=" << cell.magnet.tot_mag_nc[2]
              << " accepted_iterations=" << solution.iterations
              << " material_evaluations=" << material_evaluations
              << " tail_iterations=" << solution.tail_iterations
              << " tail_evaluations=" << solution.tail_evaluations
              << " wide_initial_branch=" << inp.shg_imag_wide_branch
              << " material_ha=" << accepted_material.energy
              << " ionic_field_ha=" << ionic_field_energy << std::endl;
    this->niter = solution.iterations;
    if (solution.approximate)
    {
        return ElectronicConvergence::approximate;
    }
    return strict ? ElectronicConvergence::strict : ElectronicConvergence::intermediate;
}

void ESolver_KS_LCAO_ImagTime::output_electronic_state(UnitCell& cell, const int istep, const bool seed_ready)
{
    const Input_para& inp = *this->inp_;
    const std::string output_directory = "OUT." + inp.suffix + "/";
    if (inp.dft_plus_u == 1 && inp.out_chg[0])
    {
        DFTU_BASE::output(*this->dftu_, cell, true, output_directory, inp.nspin, cell.get_npol(),
                          DFTU_BASE::SOC_LAYOUT_PAULI);
    }
    ESolver_KS_LCAO<Complex, Complex>::after_scf(cell, istep, this->conv_esolver);
    if (inp.out_wfc_lcao == 2)
    {
        int rank = 0;
#ifdef __MPI
        int ranks = 0;
        Parallel_Reduce::communicator_info(this->pv.comm(), ranks, rank);
#endif
        // Only advertise an intermediate geometry when the native writer
        // actually produced its numbered WFC. RT always reads the strict g1.
        const bool numbered = inp.out_freq_ion > 0 ? istep % inp.out_freq_ion == 0 : this->conv_esolver;
        if (!seed_ready && !numbered) { return; }
        if (seed_ready && (istep != 0 || !numbered))
        {
            const std::string wavefunction_directory = output_directory + "WFC/";
            ModuleIO::write_wfc_nao_to_dir(wavefunction_directory, 2, false, *this->psi,
                this->pelec->ekb, this->pelec->wg, this->kv.kvec_c, this->kv.ik2iktot,
                this->kv.get_nkstot(), this->pv, inp.nspin, 0);
        }
        int publication_failure = 0;
        if (rank == 0)
        {
            try
            {
                const int orbitals = this->pv.get_global_row_size();
                const std::string structure_path = output_directory + "STRU_RE";
                module_rt::write_imag_time_structure(structure_path, cell);
                const int step = seed_ready ? -1 : istep;
                module_rt::write_imag_time_restart(output_directory, cell, this->kv, inp, orbitals,
                                                   this->ionic_phases_, step, this->images_);
                const std::string stale = output_directory + (seed_ready ? "SHG_IMAG_RESTART" : "SHG_IMAG_SEED");
                std::remove(stale.c_str());
            }
            catch (const std::exception&)
            {
                publication_failure = 1;
            }
        }
#ifdef __MPI
        int collective_failure = 0;
        Parallel_Reduce::reduce_comm(&publication_failure, &collective_failure, 1, MPI_MAX, this->pv.comm());
        publication_failure = collective_failure;
#endif
        if (publication_failure)
        {
            throw std::runtime_error("Could not publish sHG wavefunction seed metadata");
        }
    }
}

ModuleBase::matrix ESolver_KS_LCAO_ImagTime::evaluate_force(BaseCell& base)
{
    base.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell& cell = static_cast<UnitCell&>(base);
    if (this->field_force_ry_.nr != cell.nat)
    {
        throw std::logic_error("sHG imaginary-time force needs a completed stationary electronic state");
    }
    ModuleBase::matrix force;
    ModuleBase::matrix raw;
    const auto observer = [&raw](const LCAOForceParts&, const ModuleBase::matrix& assembled) { raw = assembled; };
    auto* hamilt = static_cast<hamilt::Hamilt<Complex>*>(this->p_hamilt);
    this->cal_force_with_views(base, force, this->dmat, this->psi, this->kv, hamilt, nullptr, observer, {});
    force = raw + this->field_force_ry_;
    if (this->inp_->symmetry == "1")
    {
        if (!this->magnetic_force_plan_) { throw std::logic_error("missing stationary magnetic force plan"); }
        std::vector<ModuleBase::Vector3<double>> raw_forces;
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            raw_forces.emplace_back(force(atom, 0), force(atom, 1), force(atom, 2));
        }
        const auto averaged = ModuleSymmetry::static_magnetic_force_average(*this->magnetic_force_plan_, raw_forces);
        double error = 0.0;
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            for (int cart = 0; cart < 3; ++cart)
            { error = std::max(error, std::abs(raw_forces[atom][cart] - averaged[atom][cart])); }
        }
        std::cout << "SHG_IMAG_FORCE_COVARIANCE raw_error_ry_bohr=" << error << std::endl;
        if (error > 1e-6)
        { throw std::domain_error("sHG raw stationary forces violate magnetic covariance; use symmetry=-1"); }
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            for (int cart = 0; cart < 3; ++cart) { force(atom, cart) = averaged[atom][cart]; }
        }
    }
    return force;
}

void ESolver_KS_LCAO_ImagTime::cal_force(BaseCell& base, ModuleBase::matrix& force)
{
    base.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    force = this->accepted_force_;
    this->print_force(force);
}

void ESolver_KS_LCAO_ImagTime::print_force(const ModuleBase::matrix& force) const
{
    for (int atom = 0; atom < force.nr; ++atom)
    {
        std::cout << std::setprecision(16) << "SHG_IMAG_FORCE_RY_BOHR atom=" << atom
                  << " x=" << force(atom, 0) << " y=" << force(atom, 1) << " z=" << force(atom, 2) << std::endl;
    }
}
} // namespace ModuleESolver
