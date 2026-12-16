#include "force_rt_overlap_kernel.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/klist.h"
#include "source_hamilt/hamilt.h"
#include "source_estate/module_dm/dm_holder.h"
#include "source_estate/module_dm/density_matrix.h"
#include "td_folding.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>

namespace module_rt
{
namespace
{
// Observe changes to the original accumulated diagonal. A slot belongs
// to just one rank. The original result and its reduction stay untouched.
struct Slot
{
    int atom;
    long index;
    double prior[3];
};

std::vector<Slot> diagonal_slots(const Parallel_Orbitals& layout, int atoms)
{
    std::vector<Slot> slots;
    const auto rows = layout.get_indexes_row();
    const auto cols = layout.get_indexes_col();
    for (int a = 0; a < atoms; ++a)
    {
        for (int i = 0; i < layout.get_nrow_atom(a); ++i)
        {
            const int row = layout.atom_begin_row[a] + i;
            for (int j = 0; j < layout.get_ncol_atom(a); ++j)
            {
                const int col = layout.atom_begin_col[a] + j;
                if (rows[row] == cols[col])
                {
                    const long index = row + static_cast<long>(col) * layout.get_row_size();
                    slots.push_back({a, index, {0.0, 0.0, 0.0}});
                }
            }
        }
    }
    return slots;
}

void observe_diagonal(std::vector<Slot>& slots, const std::vector<std::vector<std::complex<double>>>& out,
                      int ik, int atoms, std::vector<double>& terms)
{
    for (auto& slot : slots)
    {
        for (int d = 0; d < 3; ++d)
        {
            const double value = out[d][slot.index].real();
            const std::size_t pos = (std::size_t(ik) * atoms + slot.atom) * 3 + d;
            terms[pos] += value - slot.prior[d];
            slot.prior[d] = value;
        }
    }
}

void require_force_factorization(const int info, const Parallel_Orbitals& layout)
{
    const int invalid = info != 0;
    int rejected = invalid;
#ifdef __MPI
    Parallel_Reduce::reduce_comm(&invalid,&rejected,1,MPI_MAX,layout.comm());
#endif
    if (rejected) { throw std::runtime_error("sHG overlap-force endpoint overlap factorization failed"); }
}
}

void force_rt_overlap_kernel(ModuleBase::matrix& force,
    const module_dm::Setup_DM<std::complex<double>>& density,
    hamilt::Hamilt<std::complex<double>,base_device::DEVICE_CPU>& endpoint, const K_Vectors& points,
    Parallel_Orbitals& layout, const UnitCell& cell,
    const std::vector<hamilt::HContainer<double>*>& derivatives,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    const ModuleBase::Vector3<double>& a_ha,
    const ModuleBase::Vector3<double>& electric_field_ry,
    const OverlapForceObserver& observer)
{
    const OverlapForcePath ordinary;
    force_rt_overlap_kernel(force, density, endpoint, points, layout, cell,
                            derivatives, phase, a_ha, electric_field_ry, observer, ordinary);
}

void force_rt_overlap_kernel(ModuleBase::matrix& force,
    const module_dm::Setup_DM<std::complex<double>>& density,
    hamilt::Hamilt<std::complex<double>,base_device::DEVICE_CPU>& endpoint, const K_Vectors& points,
    Parallel_Orbitals& layout, const UnitCell& cell,
    const std::vector<hamilt::HContainer<double>*>& derivatives,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    const ModuleBase::Vector3<double>& a_ha,
    const ModuleBase::Vector3<double>& electric_field_ry,
    const OverlapForceObserver& observer, const OverlapForcePath& operation)
{
#ifdef __MPI
    int invalid = density.dm == nullptr || derivatives.size() != 3
        || force.nr != cell.nat || force.nc != 3 || layout.get_global_row_size() <= 0
        || !std::isfinite(cell.lat0) || cell.lat0 <= 0.0;
    if (!invalid)
    {
        invalid = density.dm->get_dmk_vec().size() != static_cast<std::size_t>(points.get_nks());
        if (observer) { invalid |= points.isk.size() != static_cast<std::size_t>(points.get_nks()); }
        for (const auto* derivative : derivatives) { invalid |= derivative == nullptr; }
    }
    for (int direction = 0; direction < 3; ++direction)
    {
        invalid |= !std::isfinite(a_ha[direction]) || !std::isfinite(electric_field_ry[direction]);
    }
    if (!invalid)
    {
        for (const auto& block : density.dm->get_dmk_vec())
        { invalid |= block.size() != static_cast<std::size_t>(layout.get_local_size()); }
        for (const auto* derivative : derivatives)
        {
            for (int pair = 0; pair < derivative->size_atom_pairs(); ++pair)
            {
                const auto& block = derivative->get_atom_pair(pair);
                for (int ir = 0; ir < block.get_R_size(); ++ir)
                {
                    const auto r = block.get_R_index(ir);
                    const auto found = phase.find(r);
                    invalid |= found == phase.end();
                    if (found != phase.end())
                    {
                        invalid |= !std::isfinite(found->second.real()) || !std::isfinite(found->second.imag());
                        const auto displacement = double(r.x)*cell.a1+double(r.y)*cell.a2+double(r.z)*cell.a3;
                        const double argument = (a_ha*displacement)*cell.lat0;
                        invalid |= !std::isfinite(argument);
                        if (std::isfinite(argument))
                        {
                            const auto expected = std::polar(1.0,argument);
                            invalid |= std::abs(found->second-expected) > 1e-12;
                        }
                    }
                }
            }
        }
    }
    const char* mode = std::getenv("ABACUS_RT_FORCE");
    const bool diagonal = mode && std::strcmp(mode, "diagonal") == 0;
    const std::size_t per_k = static_cast<std::size_t>(cell.nat) * 3;
    if (operation.increments)
    {
        invalid |= operation.increments->size() < per_k * points.get_nks();
    }
    int flags[] = {invalid, diagonal, !diagonal};
    Parallel_Reduce::reduce_comm_in_place(flags, 3, MPI_MAX, layout.comm());
    if (flags[0] || (flags[1] && flags[2]))
    {
        throw std::invalid_argument("Invalid sHG overlap-force inputs or inconsistent force mode");
    }
    if (operation.occupied && !observer)
    {
        operation.occupied();
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    const int nlocal = layout.get_global_row_size();
    assert(nlocal >= 0);

    // allocate matrix
    const long nloc = layout.nloc;
    const int nrow = std::max(1,layout.nrow);
    const std::size_t buffer_size = std::max<std::size_t>(1,nloc);
    std::vector<std::complex<double>> Htmp(buffer_size);
    std::vector<std::complex<double>> Sinv(buffer_size);
    std::vector<std::complex<double>> dsxk(buffer_size);
    std::vector<std::complex<double>> pdsxk(buffer_size);
    std::vector<std::complex<double>> tmp1(buffer_size);
    std::vector<std::complex<double>> tmp2(buffer_size);
    std::vector<std::complex<double>> tmp3(buffer_size);
    std::vector<std::vector<std::complex<double>>> tmp_out;
    std::vector<double> atom_terms;
    if (diagonal)
    {
        atom_terms.resize(per_k, 0.0);
    }
    else
    {
        tmp_out.assign(3, std::vector<std::complex<double>>(buffer_size, 0.0));
    }
    std::vector<Slot> slots;
    if (!diagonal && operation.increments)
    {
        slots = diagonal_slots(layout, cell.nat);
    }
    for (int ik = 0; ik < points.get_nks(); ++ik)
    {
        endpoint.updateHk(ik);
        // get dmk
        std::complex<double> empty_block = 0.0;
        std::complex<double>* tmp_dmk = nloc ? density.dm->get_dmk_ptr(ik) : &empty_block;

        ModuleBase::GlobalFunc::ZEROS(Htmp.data(), nloc);
        ModuleBase::GlobalFunc::ZEROS(Sinv.data(), nloc);
        ModuleBase::GlobalFunc::ZEROS(tmp1.data(), nloc);
        ModuleBase::GlobalFunc::ZEROS(tmp2.data(), nloc);

        const int inc = 1;

        hamilt::MatrixBlock<std::complex<double>> h_mat;
        hamilt::MatrixBlock<std::complex<double>> s_mat;
        // get Hk Sk
        endpoint.matrix(h_mat, s_mat);
        BlasConnector::copy(nloc, h_mat.p, inc, Htmp.data(), inc);
        BlasConnector::copy(nloc, s_mat.p, inc, Sinv.data(), inc);

        const std::size_t pivot_count = static_cast<std::size_t>(layout.nrow)+layout.desc[4];
        std::vector<int> ipiv(pivot_count, 0);
        int info = 0;
        const int one_int = 1;
        const std::complex<double> one_complex = {1.0, 0.0};
        const std::complex<double> two_complex = {2.0, 0.0};
        const std::complex<double> mone_complex = {-1.0, 0.0};
        const std::complex<double> zero_complex = {0.0, 0.0};

        const char N_char = 'N';
        const char T_char = 'T';
        const char C_char = 'C';

        if (diagonal)
        {
            // X = (D^T H^H S^{-1})^T. Transpose S without conjugation.
            // Leave H, S and D intact for the physical endpoint observer.
            for (long i = 0; i < nloc; ++i)
            {
                tmp3[i] = std::conj(Htmp[i]);
            }
            ScalapackConnector::tranu(nlocal, nlocal, one_complex,
                                     Sinv.data(), 1, 1, layout.desc,
                                     zero_complex, tmp1.data(), 1, 1, layout.desc);
            ScalapackConnector::gemm(N_char, N_char, nlocal, nlocal, nlocal, one_complex,
                                    tmp3.data(), 1, 1, layout.desc, tmp_dmk, 1, 1, layout.desc,
                                    zero_complex, tmp2.data(), 1, 1, layout.desc);
            ScalapackConnector::gesv(nlocal, nlocal, tmp1.data(), 1, 1, layout.desc, ipiv.data(),
                                    tmp2.data(), 1, 1, layout.desc, &info);
            require_force_factorization(info, layout);
        }
        else
        {
            ScalapackConnector::getrf(nlocal, nlocal, Sinv.data(), one_int, one_int, layout.desc, ipiv.data(), &info);
            require_force_factorization(info,layout);

            int lwork = -1;
            int liwork = -1;

            // if lwork == -1, then the size of work is (at least) of length 1.
            std::vector<std::complex<double>> work(1, 0);

            // if liwork = -1, then the size of iwork is (at least) of length 1.
            std::vector<int> iwork(1, 0);

            ScalapackConnector::getri(nlocal, Sinv.data(), one_int, one_int, layout.desc, ipiv.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
            require_force_factorization(info,layout);

            lwork = work[0].real();
            work.resize(std::max(lwork,1), 0);
            liwork = iwork[0];
            iwork.resize(std::max(liwork,1), 0);

            ScalapackConnector::getri(nlocal, Sinv.data(), one_int, one_int, layout.desc, ipiv.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
            require_force_factorization(info,layout);

            ScalapackConnector::gemm(T_char,
                                     C_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_complex,
                                     tmp_dmk,
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     Htmp.data(),
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     zero_complex,
                                     tmp1.data(),
                                     one_int,
                                     one_int,
                                     layout.desc);

            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_complex,
                                     tmp1.data(),
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     Sinv.data(),
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     zero_complex,
                                     tmp2.data(),
                                     one_int,
                                     one_int,
                                     layout.desc);
        }
        for (int dir = 0; dir < 3; dir++)
        {
            ModuleBase::GlobalFunc::ZEROS(dsxk.data(), nloc);
            ModuleBase::GlobalFunc::ZEROS(pdsxk.data(), nloc);
            ModuleBase::GlobalFunc::ZEROS(tmp3.data(), nloc);
            module_rt::folding_HR_td(*derivatives[dir], dsxk.data(), points.kvec_d[ik], a_ha, phase, nrow, 1);
            module_rt::folding_partial_dot(*derivatives[dir],
                                           pdsxk.data(),
                                           points.kvec_d[ik],
                                           nrow,
                                           1,
                                           &cell,
                                           phase,
                                           a_ha,
                                           electric_field_ry);
            if (observer)
            {
                const OverlapForceView view{ik, points.get_nks(), points.isk[ik], dir,
                    layout, points.kvec_d[ik], a_ha, electric_field_ry,
                    static_cast<std::size_t>(nloc), Htmp.data(), s_mat.p, tmp_dmk,
                    dsxk.data(), pdsxk.data()};
                int callback_failed = 0;
                try { observer(view); }
                catch (...) { callback_failed = 1; }
                int any_callback_failed = 0;
                Parallel_Reduce::reduce_comm(&callback_failed, &any_callback_failed, 1, MPI_MAX, layout.comm());
                if (any_callback_failed)
                { throw std::runtime_error("Cannot capture actual overlap-force inputs"); }
            }
            if (diagonal)
            {
                // Entries (j,i) of all four matrices have the same BLACS owner.
                // Column i selects the atom, including both rows of a spinor pair.
                for (int atom = 0; atom < cell.nat; ++atom)
                {
                    const int first = layout.atom_begin_col[atom];
                    const int cols = layout.get_ncol_atom(atom);
                    double partial = 0.0;
                    for (int col = first; col < first + cols; ++col)
                    {
                        const std::size_t offset = static_cast<std::size_t>(col) * nrow;
                        for (int row = 0; row < layout.nrow; ++row)
                        {
                            const std::size_t index = offset + row;
                            partial += std::real(2.0 * tmp2[index] * dsxk[index]
                                                 - tmp_dmk[index] * pdsxk[index]);
                        }
                    }
                    const std::size_t slot = 3 * atom + dir;
                    atom_terms[slot] += partial;
                    if (operation.increments)
                    {
                        (*operation.increments)[per_k * ik + slot] += partial;
                    }
                }
                continue;
            }
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     two_complex,
                                     tmp2.data(),
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     dsxk.data(),
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     one_complex,
                                     tmp_out[dir].data(),
                                     one_int,
                                     one_int,
                                     layout.desc);

            ScalapackConnector::gemm(T_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     mone_complex,
                                     tmp_dmk,
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     pdsxk.data(),
                                     one_int,
                                     one_int,
                                     layout.desc,
                                     one_complex,
                                     tmp3.data(),
                                     one_int,
                                     one_int,
                                     layout.desc);

            ScalapackConnector::geadd(N_char,
                                      nlocal,
                                      nlocal,
                                      one_complex,
                                      tmp3.data(),
                                      one_int,
                                      one_int,
                                      layout.desc,
                                      one_complex,
                                      tmp_out[dir].data(),
                                      one_int,
                                      one_int,
                                      layout.desc);
        }
        if (!diagonal && operation.increments)
        {
            observe_diagonal(slots, tmp_out, ik, cell.nat, *operation.increments);
        }
    }
    if (diagonal)
    {
        const int count = force.nr * force.nc;
        Parallel_Reduce::reduce_comm_in_place(atom_terms.data(), count, MPI_SUM, layout.comm());
        for (double value : atom_terms)
        {
            if (!std::isfinite(value))
            {
                throw std::runtime_error("Nonfinite diagonal overlap force");
            }
        }
        std::copy(atom_terms.begin(), atom_terms.end(), force.c);
        const char* trace = std::getenv("ABACUS_RT_FORCE_TRACE");
        if (trace && std::strcmp(trace, "1") == 0)
        {
            const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
            int ranks = 0;
            int rank = 0;
            Parallel_Reduce::communicator_info(layout.comm(), ranks, rank);
            if (rank == 0)
            {
                std::cout << "RT_OVERLAP_DIAGONAL nk=" << points.get_nks() << " atoms=" << cell.nat
                          << " seconds_local=" << seconds << std::endl;
            }
        }
        return;
    }
    auto row_indexes = layout.get_indexes_row();
    auto col_indexes = layout.get_indexes_col();
#pragma omp parallel for
    for (int iat = 0; iat < cell.nat; iat++)
    {

        double* force_tmp1 = &force(iat, 0);
        int row0 = layout.atom_begin_row[iat];
        int col0 = layout.atom_begin_col[iat];
        const int row_size = layout.get_row_size();
        std::vector<std::complex<double>*> p_diag = {tmp_out[0].data(), tmp_out[1].data(), tmp_out[2].data()};
        for (int mu = 0; mu < layout.get_nrow_atom(iat); ++mu)
        {
            for (int nu = 0; nu < layout.get_ncol_atom(iat); ++nu)
            {
                if (row_indexes[row0 + mu] == col_indexes[col0 + nu])
                {
                    const long index = (row0 + mu) + (col0 + nu) * row_size;
                    for (int dir = 0; dir < 3; dir++)
                    {
                        force_tmp1[dir] += (tmp_out[dir][index]).real();
                    }
                }
            }
        }
    }
    const int force_count = force.nr*force.nc;
    std::vector<double> total(force_count,0.0);
    Parallel_Reduce::reduce_comm(force.c,total.data(),force_count,MPI_SUM,layout.comm());
    std::copy(total.begin(),total.end(),force.c);
    return;
#endif
}
}
