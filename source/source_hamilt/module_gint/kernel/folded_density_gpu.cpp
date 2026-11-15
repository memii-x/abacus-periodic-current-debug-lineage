#include "folded_density_gpu.h"
#include "folded_density_kernel.h"
#include "grid_gpu_workspaces.h"
#include "../grid_orbitals.h"
#include "../gint_info.h"
#include "source_base/timer.h"
#include <cublas_v2.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ModuleGint
{
namespace
{
template<typename T>
void upload(const std::vector<T>& host, CudaMemWrapper<T>& device)
{
    device = CudaMemWrapper<T>(host.size(), 0, false);
    CHECK_CUDA(cudaMemcpy(device.get_device_ptr(), host.data(), host.size() * sizeof(T), cudaMemcpyHostToDevice));
}

struct GridMapping
{
    CudaMemWrapper<int> offsets;
    CudaMemWrapper<int> phi_indices;
    CudaMemWrapper<int> phase_indices;
    CudaMemWrapper<int> strides;
    CudaMemWrapper<int> mesh_indices;
    CudaMemWrapper<cuDoubleComplex> phases;
    std::vector<Vec3i> images;
    int rows = 0;
    int nk = 0;

    GridMapping(const std::shared_ptr<BatchBigGrid>& batch, int basis)
    {
        struct Entry { int key; int phi; int image; };
        std::vector<Entry> entries;
        const int grids = batch->get_batch_size();
        const int mesh = BatchBigGrid::get_bgrid_info()->get_mgrids_num();
        std::vector<int> counts(grids * basis + 1, 0);
        std::vector<int> host_strides;
        std::vector<int> host_mesh;
        int phi_start = 0;
        for (int b = 0; b < grids; ++b)
        {
            const auto& grid = batch->get_bgrids()[b];
            const int stride = grid->get_phi_len();
            host_strides.push_back(stride);
            std::vector<int> local_indices;
            grid->set_mgrids_local_idx(local_indices);
            host_mesh.insert(host_mesh.end(), local_indices.begin(), local_indices.end());
            int atom_start = phi_start;
            for (const auto* atom : grid->get_atoms())
            {
                const int image = images.size();
                images.push_back(atom->get_R());
                const int first = atom->get_start_iw();
                if (first < 0 || first + atom->get_nw() > basis)
                {
                    throw std::invalid_argument("Folded density orbital layout does not match the grid");
                }
                for (int iw = 0; iw < atom->get_nw(); ++iw)
                {
                    const int key = b * basis + first + iw;
                    entries.push_back({key, atom_start + iw, image});
                    ++counts[key + 1];
                }
                atom_start += atom->get_nw();
            }
            phi_start += stride * mesh;
        }
        for (size_t i = 1; i < counts.size(); ++i) { counts[i] += counts[i - 1]; }
        std::vector<int> cursor = counts;
        std::vector<int> host_phi(entries.size());
        std::vector<int> host_phase(entries.size());
        for (const auto& entry : entries)
        {
            const int index = cursor[entry.key]++;
            host_phi[index] = entry.phi;
            host_phase[index] = entry.image;
        }
        rows = grids * mesh;
        upload(counts, offsets);
        upload(host_phi, phi_indices);
        upload(host_phase, phase_indices);
        upload(host_strides, strides);
        upload(host_mesh, mesh_indices);
    }

    void set_phases(const std::vector<Vec3d>& vectors)
    {
        std::vector<cuDoubleComplex> values(vectors.size() * images.size());
        for (size_t k = 0; k < vectors.size(); ++k)
        {
            for (size_t i = 0; i < images.size(); ++i)
            {
                const auto& r = images[i];
                const double angle = vectors[k].x * r.x + vectors[k].y * r.y + vectors[k].z * r.z;
                values[k * images.size() + i] = make_cuDoubleComplex(std::cos(angle), std::sin(angle));
            }
        }
        const size_t bytes = values.size() * sizeof(cuDoubleComplex);
        if (nk != static_cast<int>(vectors.size()))
        {
            phases = CudaMemWrapper<cuDoubleComplex>(values.size(), 0, false);
            nk = vectors.size();
        }
        CHECK_CUDA(cudaMemcpy(phases.get_device_ptr(), values.data(), bytes, cudaMemcpyHostToDevice));
    }
};

struct DensityWorker
{
    cublasHandle_t handle;
    CudaMemWrapper<cuDoubleComplex> folded;
    CudaMemWrapper<cuDoubleComplex> projected;
    size_t folded_capacity = 0;
    size_t projected_capacity = 0;

    explicit DensityWorker(cudaStream_t stream)
    {
        CHECK_CUBLAS(cublasCreate(&handle));
        CHECK_CUBLAS(cublasSetStream(handle, stream));
        CHECK_CUBLAS(cublasSetMathMode(handle, CUBLAS_PEDANTIC_MATH));
    }
    ~DensityWorker() { CHECK_CUBLAS(cublasDestroy(handle)); }

    void reserve(int rows, int basis, int bands, int nk, cudaStream_t stream)
    {
        const size_t folded_size = static_cast<size_t>(rows) * basis * nk;
        const size_t projected_size = static_cast<size_t>(rows) * bands * nk;
        if (folded_size > folded_capacity)
        {
            folded = CudaMemWrapper<cuDoubleComplex>(folded_size, stream, false);
            folded_capacity = folded_size;
        }
        if (projected_size > projected_capacity)
        {
            projected = CudaMemWrapper<cuDoubleComplex>(projected_size, stream, false);
            projected_capacity = projected_size;
        }
        CHECK_CUBLAS(cublasSetStream(handle, stream));
    }
};
}

struct FoldedDensityGpu::Impl
{
    const GintInfo& info;
    GridGpuWorkspaces& workspaces;
    std::vector<std::unique_ptr<GridMapping>> mappings;
    std::vector<std::unique_ptr<DensityWorker>> workers;
    std::vector<Vec3d> previous_phases;
    int basis = 0;

    Impl(const GintInfo& grid_info, GridGpuWorkspaces& grid_workspaces)
        : info(grid_info), workspaces(grid_workspaces)
    {}

    void prepare(const GridOrbitals& orbitals)
    {
        if (basis != orbitals.basis)
        {
            mappings.clear();
            for (const auto& batch : info.get_bgrid_batches())
            {
                std::unique_ptr<GridMapping> mapping;
                if (!batch->empty()) { mapping.reset(new GridMapping(batch, orbitals.basis)); }
                mappings.push_back(std::move(mapping));
            }
            basis = orbitals.basis;
            previous_phases.clear();
        }
        bool same = previous_phases.size() == orbitals.phases.size();
        for (size_t k = 0; same && k < orbitals.phases.size(); ++k)
        {
            same = previous_phases[k] == orbitals.phases[k];
        }
        if (!same)
        {
            for (auto& mapping : mappings)
            {
                if (mapping) { mapping->set_phases(orbitals.phases); }
            }
            previous_phases = orbitals.phases;
        }
        workers.resize(info.get_streams_num());
    }
};

FoldedDensityGpu::FoldedDensityGpu(const GintInfo& info, GridGpuWorkspaces& workspaces)
{
    impl_.reset(new Impl(info, workspaces));
}

FoldedDensityGpu::~FoldedDensityGpu() = default;

void FoldedDensityGpu::cal_gint(const GridOrbitals& orbitals, double* rho)
{
    ModuleBase::timer::start("Gint", "cal_gint_rho_orbitals");
    auto& state = *impl_;
    CHECK_CUDA(cudaSetDevice(state.info.get_dev_id()));
    state.prepare(orbitals);
    const int nk = orbitals.phases.size();
    const int mesh = BatchBigGrid::get_bgrid_info()->get_mgrids_num();
    const int local_mesh = state.info.get_local_mgrid_num();
    CudaMemWrapper<cuDoubleComplex> coefficients(orbitals.coefficients.size(), 0, false);
    CudaMemWrapper<double> weights(orbitals.weights.size(), 0, false);
    CudaMemWrapper<double> density(local_mesh, 0, false);
    static_assert(sizeof(std::complex<double>) == sizeof(cuDoubleComplex), "Complex storage mismatch");
    CHECK_CUDA(cudaMemcpy(coefficients.get_device_ptr(), orbitals.coefficients.data(),
                          orbitals.coefficients.size() * sizeof(cuDoubleComplex), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(weights.get_device_ptr(), orbitals.weights.data(),
                          orbitals.weights.size() * sizeof(double), cudaMemcpyHostToDevice));
#pragma omp parallel num_threads(state.info.get_streams_num())
    {
        CHECK_CUDA(cudaSetDevice(state.info.get_dev_id()));
        auto& workspace = state.workspaces.local<double>();
        int worker_index = 0;
#ifdef _OPENMP
        worker_index = omp_get_thread_num();
#endif
        auto& worker = state.workers[worker_index];
        if (!worker) { worker.reset(new DensityWorker(workspace.stream)); }
#pragma omp for schedule(dynamic)
        for (int i = 0; i < state.info.get_bgrid_batches_num(); ++i)
        {
            auto& mapping = state.mappings[i];
            if (!mapping) { continue; }
            const int rows = mapping->rows;
            worker->reserve(rows, orbitals.basis, orbitals.bands, nk, workspace.stream);
            const auto& batch = state.info.get_bgrid_batches()[i];
            workspace.phi_op.set_bgrid_batch(batch);
            workspace.phi_op.set_phi(workspace.phi.get_device_ptr());
            FoldedGridPointers pointers{mapping->offsets.get_device_ptr(), mapping->phi_indices.get_device_ptr(),
                                        mapping->phase_indices.get_device_ptr(), mapping->strides.get_device_ptr()};
            const int images = mapping->images.size();
            fold_orbital_grid(pointers, workspace.phi.get_device_ptr(), mapping->phases.get_device_ptr(),
                              rows, orbitals.basis, mesh, images, nk, worker->folded.get_device_ptr(), workspace.stream);
            const auto one = make_cuDoubleComplex(1, 0);
            const auto zero = make_cuDoubleComplex(0, 0);
            const long long folded_stride = static_cast<long long>(rows) * orbitals.basis;
            const long long coefficient_stride = static_cast<long long>(orbitals.basis) * orbitals.bands;
            const long long projected_stride = static_cast<long long>(rows) * orbitals.bands;
            CHECK_CUBLAS(cublasZgemmStridedBatched(worker->handle, CUBLAS_OP_N, CUBLAS_OP_N,
                rows, orbitals.bands, orbitals.basis, &one, worker->folded.get_device_ptr(), rows, folded_stride,
                coefficients.get_device_ptr(), orbitals.basis, coefficient_stride, &zero,
                worker->projected.get_device_ptr(), rows, projected_stride, nk));
            sum_orbital_density(worker->projected.get_device_ptr(), weights.get_device_ptr(),
                mapping->mesh_indices.get_device_ptr(), rows, orbitals.bands, nk,
                density.get_device_ptr(), workspace.stream);
        }
        CHECK_CUDA(cudaStreamSynchronize(workspace.stream));
    }
    CHECK_CUDA(cudaMemcpy(rho, density.get_device_ptr(), local_mesh * sizeof(double), cudaMemcpyDeviceToHost));
    ModuleBase::timer::end("Gint", "cal_gint_rho_orbitals");
}
}
