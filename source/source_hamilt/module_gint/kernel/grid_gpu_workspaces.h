#pragma once

#include "phi_operator_gpu.h"
#include "folded_density_gpu.h"
#include <mutex>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleGint
{
// All grid operators for one geometry share the same worker slots. A slot
// owns its stream, pinned upload buffers, event and orbital scratch together.
class GridGpuWorkspaces
{
    struct Stream
    {
        cudaStream_t stream;
        Stream() { CHECK_CUDA(cudaStreamCreate(&stream)); }
        virtual ~Stream() { CHECK_CUDA(cudaStreamDestroy(stream)); }
        Stream(const Stream&) = delete;
        Stream& operator=(const Stream&) = delete;
    };

    template<typename Real>
    struct Workspace : Stream
    {
        explicit Workspace(const std::shared_ptr<const GintGpuVars>& vars)
            : phi_op(vars, stream), phi(BatchBigGrid::get_max_phi_len(), stream, false)
        {}
        PhiOperatorGpu<Real> phi_op;
        CudaMemWrapper<Real> phi;
    };

public:
    GridGpuWorkspaces(std::shared_ptr<const GintGpuVars> vars, int streams)
        : vars_(std::move(vars)), slots_(streams)
    {}

    ~GridGpuWorkspaces()
    {
        int previous_device;
        CHECK_CUDA(cudaGetDevice(&previous_device));
        CHECK_CUDA(cudaSetDevice(vars_->dev_id_));
        folded_density_.reset();
        slots_.clear();
        CHECK_CUDA(cudaSetDevice(previous_device));
    }

    // Hold this lock outside the OpenMP region until all streams have
    // completed. Concurrent callers may use different OpenMP teams.
    std::unique_lock<std::mutex> lock() { return std::unique_lock<std::mutex>(mutex_); }

    FoldedDensityGpu& folded_density(const GintInfo& info)
    {
        if (!folded_density_)
        {
            folded_density_.reset(new FoldedDensityGpu(info, *this));
        }
        return *folded_density_;
    }

    template<typename Real>
    Workspace<Real>& local()
    {
#ifdef _OPENMP
        auto& slot = slots_[omp_get_thread_num()];
#else
        auto& slot = slots_[0];
#endif
        auto* workspace = dynamic_cast<Workspace<Real>*>(slot.get());
        if (!workspace)
        {
            // Release the old precision before allocating its replacement.
            slot.reset();
            workspace = new Workspace<Real>(vars_);
            slot.reset(workspace);
        }
        return *workspace;
    }

private:
    std::shared_ptr<const GintGpuVars> vars_;
    std::vector<std::unique_ptr<Stream>> slots_;
    std::mutex mutex_;
    std::unique_ptr<FoldedDensityGpu> folded_density_;
};
}
