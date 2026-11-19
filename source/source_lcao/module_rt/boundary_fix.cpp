#include "boundary_fix.h"
#include "source_base/parallel_cell.h"
#include "source_base/libm/libm.h"
#include "source_base/constants.h"
#include "source_base/vector3.h"

namespace module_rt{

void reset_matrix_boundary(const UnitCell& ucell,
                           const K_Vectors& kv,
                           const Parallel_Orbitals* pv,
                           ct::Tensor& hk_last,
                           ct::Tensor& sk_last,
                           psi::Psi<std::complex<double>>* psi_last,
                           const size_t len_hs,
                           const bool gathered_on_root)
{
    ModuleBase::TITLE("module_rt", "reset_matrix_boundary");
    ModuleBase::timer::start("module_rt", "reset_matrix_boundary");
    // Tensor-LAPACK keeps full H/S matrices on rank zero, while psi stays distributed.
    const bool gathered_matrices = gathered_on_root;
    Parallel_Orbitals full_distribution;
    const Parallel_Orbitals* matrix_distribution = pv;
    bool update_matrices = true;
    if (gathered_matrices)
    {
        const int basis_size = pv->get_global_row_size();
        full_distribution.set_serial(basis_size, basis_size);
        full_distribution.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, basis_size);
        matrix_distribution = &full_distribution;
        const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
        update_matrices = domain.rank() == 0;
    }
    const ModuleBase::Vector3<int> zero = {0, 0, 0};
    for(size_t iat = 0; iat < ucell.nat; iat++)
    {
        const size_t it = ucell.iat2it[iat];
        const size_t ia = ucell.iat2ia[iat];
        if(ucell.atoms[it].boundary_shift[ia]!=zero)
        {
            const auto& rshift = ucell.atoms[it].boundary_shift[ia];
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
            for(int ik = 0; ik < kv.get_nks(); ik++)
            {
                const ModuleBase::Vector3<double> tmp_rshift(rshift.x, rshift.y, rshift.z);
                const double arg = -kv.kvec_d[ik] * tmp_rshift * ModuleBase::TWO_PI;
                //skip unrelevent ik
                if(arg==0)continue;
                //calculate correction phase
                double sinp = 0.0, cosp = 0.0;
                ModuleBase::libm::sincos(arg, &sinp, &cosp);
                const std::complex<double> phase = std::complex<double>(cosp, sinp);
                //phase correction for Hamiltionian, overlap matrix and c vec.
                if (update_matrices)
                {
                    std::complex<double>* h = hk_last.template data<std::complex<double>>() + ik * len_hs;
                    std::complex<double>* s = sk_last.template data<std::complex<double>>() + ik * len_hs;
                    module_rt::boundary_shift_mat(phase, h, matrix_distribution, iat);
                    module_rt::boundary_shift_mat(phase, s, matrix_distribution, iat);
                }
                if (pv->nrow > 0 && pv->ncol_bands > 0)
                {
                    // Saved LCAO coefficients use k-first storage. Index it without
                    // changing the shared Psi cursor in this OpenMP loop.
                    std::complex<double>* psi_k = &(*psi_last)(ik, 0, 0);
                    module_rt::boundary_shift_c(phase, psi_k, pv, iat);
                }
            }
        }
    }
    ModuleBase::timer::end("module_rt", "reset_matrix_boundary");
    return;
}

void boundary_shift_mat(const std::complex<double>& phase,
                        std::complex<double>* matk,
                        const Parallel_Orbitals* pv,
                        const size_t iat)
{
    const std::complex<double> phase_conj = std::conj(phase);
    const int rows = pv->get_row_size();
    const int columns = pv->get_col_size();
    const int atom_columns = pv->get_ncol_atom(iat);
    const int atom_rows = pv->get_nrow_atom(iat);
    for (int index = 0; index < atom_columns; ++index)
    {
        const auto column = static_cast<size_t>(pv->atom_begin_col[iat] + index);
        BlasConnector::scal(rows, phase, matk + column * rows, 1);
    }
    for (int index = 0; index < atom_rows; ++index)
    {
        const int row = pv->atom_begin_row[iat] + index;
        BlasConnector::scal(columns, phase_conj, matk + row, rows);
    }
    return;
}

void boundary_shift_c(const std::complex<double>& phase,
                      std::complex<double>* psi_k_last,
                      const Parallel_Orbitals* pv,
                      const size_t iat)
{
    const std::complex<double> phase_conj = std::conj(phase);
    const int atom_rows = pv->get_nrow_atom(iat);
    for (int index = 0; index < atom_rows; ++index)
    {
        const int row = pv->atom_begin_row[iat] + index;
        BlasConnector::scal(pv->ncol_bands, phase_conj, psi_k_last + row, pv->get_row_size());
    }
    return;
}
} //namespace module_rt