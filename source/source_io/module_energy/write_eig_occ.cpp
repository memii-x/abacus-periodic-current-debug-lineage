#include "write_eig_occ.h"
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "source_io/module_energy/rt_eig_stream.h"
#include "source_base/parallel_reduce.h"

#include "source_base/module_parallel/para_bridge.h"
#include "source_base/module_parallel/para_band_output.h"
#include "source_io/module_parameter/parameter.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/timer.h"
#include "source_base/parallel_comm.h" // use POOL_WORLD

#ifdef __MPI
#include <mpi.h> // use MPI_Barrier
#endif

void ModuleIO::write_eig_iter(const ModuleBase::matrix &ekb,
        const ModuleBase::matrix &wg,
        const K_Vectors& kv,
        const int nbands,
        const int nspin)
{
    std::ostream& eig_log = GlobalV::ofs_running;
    ModuleBase::TITLE("ModuleIO","write_eig_iter");
    ModuleBase::timer::start("ModuleIO", "write_eig_iter");

    eig_log << "\n PRINT #EIGENVALUES# AND #OCCUPATIONS#" << '\n';

    // Taoni fix bndpar on 2026-08-21
    const Parallel::ParaBandOutput band_output(ekb.nc, nbands, Parallel::make_band_world());
    const ModuleBase::matrix global_ekb = band_output.gather_matrix(ekb);
    const ModuleBase::matrix global_wg = band_output.gather_matrix(wg);

    const int nks = kv.get_nks();
    const int nkstot = kv.get_nkstot();
    const int nk_fac = nspin == 2 ? 2 : 1;
    const int nks_np = nks / nk_fac;
    const int nkstot_np = nkstot / nk_fac;
    const int kpar = GlobalV::KPAR;

    for (int is = 0; is < nk_fac; ++is)
    {
        for (int ip = 0; ip < kpar; ++ip)
        {
#ifdef __MPI
            MPI_Barrier(MPI_COMM_WORLD);
#endif

            bool ip_flag = PARAM.inp.out_alllog || (GlobalV::RANK_IN_POOL == 0 && GlobalV::MY_BNDGROUP == 0);

            if (GlobalV::MY_POOL == ip && ip_flag)
            {
                eig_log << std::setprecision(8);
//              ofs_eig << std::setiosflags(std::ios::showpoint);

                const int start_ik = nks_np * is;
                const int end_ik = nks_np * (is + 1);
                for (int ik = start_ik; ik < end_ik; ++ik)
                {
                    eig_log << " spin=" << is+1 << " k-point="
                            << kv.ik2iktot[ik] + 1 - is * nkstot_np << '\n';

                    eig_log << std::setw(8) << "Index"
                    << std::setw(18) << "Eigenvalues(eV)"
                    << std::setw(18) << "Occupations" << '\n';

                    for (int ib = 0; ib < global_ekb.nc; ib++)
                    {
                        eig_log << std::setw(8) << ib + 1
                                << std::setw(18) << global_ekb(ik, ib) * ModuleBase::Ry_to_eV
                                << std::setw(18) << global_wg(ik, ib) << '\n';
                    }
                    eig_log << '\n';
                }
            }

        
// =============================================================
// MPI communication: 
// RANK 0 collect and print out #EIGENVALUES# AND #OCCUPATIONS# for all k-points
// =============================================================
#ifdef __MPI
            MPI_Barrier(MPI_COMM_WORLD);

            if (kpar > 1 && ip > 0 && PARAM.inp.out_alllog == 0)
            {
                        
                if (GlobalV::MY_RANK == 0 )
                {
                    
                    // for the current spin channel [is] and pool [ip] 
                    // MPI_Recv the size of matrix, ik2iktot, ekb and wg from RANK_IN_POOL=0
                    MPI_Status status;
                    int recv_nks_np, recv_nbands;
                    MPI_Recv(&recv_nks_np, 1, MPI_INT, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
                    int source_rank = status.MPI_SOURCE;
                    MPI_Recv(&recv_nbands, 1, MPI_INT, source_rank, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    int* recv_ik2iktot = new int[recv_nks_np]; 
                    MPI_Recv(recv_ik2iktot, recv_nks_np, MPI_INT, source_rank, 
                             2, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    ModuleBase::matrix recv_ekb(recv_nks_np, recv_nbands);
                    MPI_Recv(recv_ekb.c, recv_nks_np * recv_nbands, MPI_DOUBLE, 
                             source_rank, 3, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    ModuleBase::matrix recv_wg(recv_nks_np, recv_nbands);
                    MPI_Recv(recv_wg.c, recv_nks_np * recv_nbands, MPI_DOUBLE, source_rank, 4, 
                             MPI_COMM_WORLD, MPI_STATUS_IGNORE); 
                    
                    // print EIGENVALUES and OCCUPATIONS of received k-points
                    for (int ik = 0; ik < recv_nks_np; ++ik)
                    {
                        eig_log << " spin=" << is+1 << " k-point="
                                << recv_ik2iktot[ik] + 1 - is * nkstot_np  << '\n';

                        eig_log << std::setw(8) << "Index"
                        << std::setw(18) << "Eigenvalues(eV)"
                        << std::setw(18) << "Occupations" << '\n';

                        for (int ib = 0; ib < recv_nbands; ib++)
                        {
                            eig_log << std::setw(8) << ib + 1
                                    << std::setw(18) << recv_ekb(ik, ib) * ModuleBase::Ry_to_eV
                                    << std::setw(18) << recv_wg(ik, ib) << '\n';
                        }
                        eig_log << '\n';
                    }
                            
                    delete[] recv_ik2iktot;
                }
                else if (GlobalV::MY_POOL == ip  && GlobalV::RANK_IN_POOL == 0 && GlobalV::MY_BNDGROUP == 0)
                {
                    // for the current spin channel [is] and pool [ip] 
                    // MPI_Send the size of matrix, ik2iktot, ekb and wg to RANK=0
                    const int send_nks_np = nks_np;          
                    const int send_nbands = global_ekb.nc;
                    const int is_offset = is * nks_np;     
                    int* send_ik2iktot = new int[send_nks_np];
                    for (int ik = 0; ik < send_nks_np; ++ik)
                    {     
                        send_ik2iktot[ik] = kv.ik2iktot[is_offset + ik];    
                    }
                    MPI_Send(&send_nks_np, 1, MPI_INT, 0, 0, MPI_COMM_WORLD);    
                    MPI_Send(&send_nbands, 1, MPI_INT, 0, 1, MPI_COMM_WORLD);    
                    MPI_Send(send_ik2iktot, send_nks_np, MPI_INT, 0, 2, MPI_COMM_WORLD); 
                    MPI_Send(global_ekb.c + is_offset * send_nbands,
                            send_nks_np * send_nbands,           
                            MPI_DOUBLE, 0, 3, MPI_COMM_WORLD);   
                    MPI_Send(global_wg.c + is_offset * send_nbands,
                            send_nks_np * send_nbands,
                            MPI_DOUBLE, 0, 4, MPI_COMM_WORLD);   

                    delete[] send_ik2iktot;
                }

            MPI_Barrier(MPI_COMM_WORLD);
            }
// =============================================================
// End of MPI Communication
// =============================================================
#endif
        }
#ifdef __MPI
        MPI_Barrier(MPI_COMM_WORLD);
#endif
    }

    
    // Preserve live-log visibility at function completion, without per-band flushes.
    eig_log.flush();
    ModuleBase::timer::end("ModuleIO", "write_eig_iter");
}

void ModuleIO::write_eig_file(const ModuleBase::matrix &ekb,
        const ModuleBase::matrix &wg,
        const K_Vectors& kv,
        const int nbands,
        const int nspin,
        const std::string& out_dir,
        const int istep)
{
    ModuleBase::TITLE("ModuleIO","write_eig_file");
    ModuleBase::timer::start("ModuleIO", "write_eig_file");

/*
    GlobalV::ofs_running << "\n";
    GlobalV::ofs_running << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << '\n';
    GlobalV::ofs_running << " |                                                                    |" << '\n';
    GlobalV::ofs_running << " |            #Print out the eigenvalues and occupations#             |" << '\n';
    GlobalV::ofs_running << " |                                                                    |" << '\n';
    GlobalV::ofs_running << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << '\n';
    GlobalV::ofs_running << "\n";
*/

    // Taoni fix bndpar on 2026-08-21
    const Parallel::ParaBandOutput band_output(ekb.nc, nbands, Parallel::make_band_world());
    const ModuleBase::matrix global_ekb = band_output.gather_matrix(ekb);
    const ModuleBase::matrix global_wg = band_output.gather_matrix(wg);
    const int nks = kv.get_nks();
    const int nkstot = kv.get_nkstot();

    bool wrong = false;

    for (int ik = 0; ik < nks; ++ik)
    {
        for (int ib = 0; ib < ekb.nc; ++ib)
        {
            if (std::abs(ekb(ik, ib)) > 1.0e10)
            {
                GlobalV::ofs_warning << " ik=" << ik + 1 << " ib=" << ib + 1
                    << " " << ekb(ik, ib) << " Ry" << '\n';
                wrong = true;
            }
        }
    }

#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &wrong, 1, MPI_C_BOOL, MPI_LOR, MPI_COMM_WORLD);
#endif
    if (wrong)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_eig_file", "Eigenvalues are too large!");
    }
    std::vector<int> ngk_tot = kv.ngk;
#ifdef __MPI
    std::vector<int> send_ngk_tot = kv.ngk;
    MPI_Allreduce(send_ngk_tot.data(), ngk_tot.data(), nks, MPI_INT, MPI_SUM, POOL_WORLD);
#endif    

    // file name to store eigenvalues
    std::string filename = out_dir + "eig_occ.txt";

    GlobalV::ofs_running << " Write eigenvalues and occupations to file: " << filename << '\n';

    auto* session = RtEigStream::current();
    if (GlobalV::MY_RANK == 0)
    {
        std::ofstream local;
        const auto& inp = PARAM.inp;
        const bool append = istep > 0
                            || (inp.calculation == "md" && inp.mdp.md_restart);

        if (!session)
        {
            local.open(filename.c_str(), append ? std::ios::app : std::ios::trunc);
        }
        auto& ofs_eig0 = session ? session->begin(filename, append) : local;
       
        ofs_eig0 << istep+1 << "     # ionic step" << '\n';
        ofs_eig0 << " Electronic state energy (eV) and occupations" << '\n';
        ofs_eig0 << " Spin number " << nspin << '\n';
    }

    const int nk_fac = (nspin == 2) ? 2 : 1;
    const int nks_np = nks / nk_fac;
    const int nkstot_np = nkstot / nk_fac;
    const int kpar = GlobalV::KPAR;

    for (int is = 0; is < nk_fac; ++is)
    {
        for (int ip = 0; ip < kpar; ++ip)
        {
#ifdef __MPI
            MPI_Barrier(MPI_COMM_WORLD);
#endif

            const bool ip_flag = GlobalV::RANK_IN_POOL == 0 && GlobalV::MY_BNDGROUP == 0;

            if (GlobalV::MY_POOL == ip && ip_flag)
            {
                std::ofstream local;
                if (!session)
                {
                    local.open(filename.c_str(), std::ios::app);
                }
                auto& ofs_eig = session ? session->stream() : local;
                ofs_eig << std::setprecision(8);
                ofs_eig << std::setiosflags(std::ios::showpoint);

                const int start_ik = nks_np * is;
                const int end_ik = nks_np * (is + 1);
                int workers = 1;
#ifdef _OPENMP
                if (session && !omp_in_parallel() && 1LL * nks_np * global_ekb.nc >= 1024)
                {
                    workers = std::min(omp_get_max_threads(), nks_np);
                }
#endif
                const auto emit = [&](std::ostream& out, int first, int last)
                {
                    // The first k header of each spin block historically
                    // uses 8 digits. All subsequent headers inherit 16.
                    out << std::setprecision(first == start_ik ? 8 : 16) << std::showpoint;
                    for (int ik = first; ik < last; ++ik)
                    {
                        out << " spin=" << is+1 << " k-point="
                                << kv.ik2iktot[ik] + 1 - is * nkstot_np << "/" << nkstot_np
                                << " Cartesian=" << kv.kvec_c[ik].x << " " << kv.kvec_c[ik].y
                                << " " << kv.kvec_c[ik].z << " (" << ngk_tot[ik] << " plane wave)" << '\n';

                        out << std::setprecision(16);
                        out << std::setiosflags(std::ios::showpoint);
                        for (int ib = 0; ib < global_ekb.nc; ib++)
                        {
                            double occupation = global_wg(ik, ib);
                            if (std::abs(occupation) < 1.0e-15)
                            {
                                occupation = 0.0;
                            }
                            out << " " << ib + 1 << " " << global_ekb(ik, ib) * ModuleBase::Ry_to_eV
                                    << " " << occupation << '\n';
                        }
                        out << '\n';
                    }
                };
                RtEigStream::write_ranges(ofs_eig, start_ik, end_ik, workers, emit);
                if (end_ik > start_ik) { ofs_eig << std::setprecision(16); }

                if (session) { ofs_eig.flush(); }
            }
        }
#ifdef __MPI
        MPI_Barrier(MPI_COMM_WORLD);
#endif
    }

    if (session)
    {
        int failed = session->stream().fail();
        Parallel_Reduce::reduce_max(failed);
        if (failed) { ModuleBase::WARNING_QUIT("ModuleIO::write_eig_file", "Cannot write eig_occ.txt"); }
    }
    ModuleBase::timer::end("ModuleIO", "write_eig_file");
    return;
}
