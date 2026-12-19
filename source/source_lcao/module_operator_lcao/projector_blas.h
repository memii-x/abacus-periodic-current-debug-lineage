#ifndef MODULE_OPERATOR_LCAO_PROJECTOR_BLAS_H
#define MODULE_OPERATOR_LCAO_PROJECTOR_BLAS_H

#if defined(__MKL) && defined(_OPENMP)
#include <mkl_service.h>
#endif

namespace hamilt
{
// Projection centers or AO rows are already parallel. Limit the calling
// worker only, including when it has a local override or uses a manual
// projector path. A zero return value restores inheritance from the caller.
class ProjectorBlasScope
{
  public:
    ProjectorBlasScope()
    {
#if defined(__MKL) && defined(_OPENMP)
        previous_ = mkl_set_num_threads_local(1);
#endif
    }

    ~ProjectorBlasScope()
    {
#if defined(__MKL) && defined(_OPENMP)
        mkl_set_num_threads_local(previous_);
#endif
    }

    ProjectorBlasScope(const ProjectorBlasScope&) = delete;
    ProjectorBlasScope& operator=(const ProjectorBlasScope&) = delete;

  private:
#if defined(__MKL) && defined(_OPENMP)
    int previous_ = 0;
#endif
};
} // namespace hamilt
#endif
