//==========================================================
// AUTHOR : mohan
// DATE : 2008-11-10
//==========================================================

#include "source_main/driver.h"
#include "fftw3.h"
#include "source_base/parallel_global.h"
#include "source_io/parse_args.h"
#include "source_io/module_parameter/parameter.h"
#include "source_main/version.h"
#include "source_pw/module_pwdft/rt_grid_setup.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#include <ctime>
#include <iostream>

namespace
{
void print_welcome_banner()
{
#ifdef VERSION
    const char* version = VERSION;
#else
    const char* version = "unknown";
#endif
#ifdef COMMIT_INFO
#include "commit.h"
    const char* commit = COMMIT;
#else
    const char* commit = "unknown";
#endif
    std::cout << std::endl
              << "                     ▄████▄ █████▄ ▄████▄ ▄█████ ██  ██ ▄█████ " << std::endl
              << "                     ██▄▄██ ██▄▄██ ██▄▄██ ██     ██  ██ ▀▀▀▄▄▄ " << std::endl
              << "                     ██  ██ ██▄▄█▀ ██  ██ ▀█████ ▀████▀ █████▀ " << std::endl
              << std::endl;
    std::cout << "                                                                                     "
              << std::endl
              << "                                " << version << std::endl
              << std::endl
              << "               Atomic-orbital Based Ab-initio Computation at UStc                    "
              << std::endl
              << std::endl
              << "                     Website: http://abacus.ustc.edu.cn/                             "
              << std::endl
              << "               Documentation: https://abacus.deepmodeling.com/                       "
              << std::endl
              << "                  Repository: https://github.com/abacusmodeling/abacus-develop       "
              << std::endl
              << "                              https://github.com/deepmodeling/abacus-develop         "
              << std::endl
              << "                      Commit: " << commit << std::endl
              << std::endl;
    time_t time_now = time(nullptr);
    std::cout << " " << ctime(&time_now);
}
} // namespace

int main(int argc, char** argv)
{
    /*
    read the arguement in the command-line,
    with "abacus -v", the program exit and returns version info,
    with no arguments, the program continues.
    */
    const bool check_rt_grid = ModuleIO::parse_args(argc, argv);

    /*
    read the mpi parameters in the command-line,
    initialize the mpi environment.
    */
    int nproc = 1;
    int my_rank = 0;
    int nthread_per_proc = 1;
    Parallel_Global::read_pal_param(argc, argv, nproc, nthread_per_proc, my_rank);
    if (my_rank == 0 && !check_rt_grid)
    {
        print_welcome_banner();
    }
#ifdef _OPENMP
    // ref: https://www.fftw.org/fftw3_doc/Usage-of-Multi_002dthreaded-FFTW.html
    fftw_init_threads();
    fftw_plan_with_nthreads(omp_get_max_threads());
#endif
    PARAM.set_pal_param(my_rank, nproc, nthread_per_proc);

    /*
    main program for doing electronic structure calculations.
    */
    Driver DD;
    int return_code = 0;
    try
    {
        if (check_rt_grid) { DD.check_rt_grid(); }
        else { DD.init(); }
    }
    catch (const pw::RtGridError& error)
    {
        if (my_rank == 0) { std::cerr << error.what() << '\n'; }
        return_code = 1;
    }

    /*
    After running mpi version of abacus, release the mpi resources.
    */
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
#ifdef _OPENMP
    fftw_cleanup_threads();
#endif

    return return_code;
}
