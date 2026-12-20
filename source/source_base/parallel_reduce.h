#ifndef PARALLEL_REDUCE_H
#define PARALLEL_REDUCE_H

#ifdef __MPI
#include <mpi.h>
#endif

#include <cassert>
#include <complex>
#include <vector>

namespace Parallel_Reduce
{

#ifdef __MPI
template <typename T>
struct MPI_Type;

template <>
struct MPI_Type<int>
{
    static const MPI_Datatype value;
};

template <>
struct MPI_Type<double>
{
    static const MPI_Datatype value;
};

template <>
struct MPI_Type<float>
{
    static const MPI_Datatype value;
};

template <>
struct MPI_Type<std::complex<double>>
{
    static const MPI_Datatype value;
};

template <>
struct MPI_Type<std::complex<float>>
{
    static const MPI_Datatype value;
};

template <>
struct MPI_Type<long long>
{
    static const MPI_Datatype value;
};

template <>
struct MPI_Type<unsigned long long>
{
    static const MPI_Datatype value;
};

template <typename T>
void reduce_comm(const T* send, T* receive, int count, MPI_Op operation, MPI_Comm communicator);
template <typename T>
void reduce_root(const T* send, T* receive, int count, MPI_Op operation, int root, MPI_Comm communicator);
void communicator_info(MPI_Comm communicator, int& size, int& rank);
// Rank-ordered variable-size exchange, with collective MPI count overflow rejection.
template <typename T>
std::vector<T> allgather_comm(const std::vector<T>& local, MPI_Comm communicator);
// All entries are replaced. The receive buffer must be distinct from local.
template <typename T>
void allgather_into(const std::vector<T>& local, MPI_Comm communicator, std::vector<T>& gathered);
// Like reduce_comm, all participants supply the same nonnegative count.
template <typename T>
void reduce_comm_in_place(T* values, int count, MPI_Op operation, MPI_Comm communicator);
#endif

/// reduce in all process
template <typename T>
void reduce_all(T& object);
template <typename T>
void reduce_all(T* object, const int n);
template <typename T>
void reduce_pool(T& object);
template <typename T>
void reduce_pool(T* object, const int n);
template <typename T>
void reduce_min(T& v);
template <typename T>
void reduce_max(T& v);
template <typename T>
void reduce_min_pool(const int& nproc_in_pool, T& v);
template <typename T>
void reduce_max_pool(const int& nproc_in_pool, T& v);

// reduce double only in this pool
// (each pool contain different k points)
void reduce_double_grid(double* object, const int n);
void reduce_double_diag(double* object, const int n);

void reduce_double_allpool(const int& npool, const int& nproc_in_pool, double& object);
void reduce_double_allpool(const int& npool, const int& nproc_in_pool, double* object, const int n);

void gather_int_all(int& v, int* all);

} // namespace Parallel_Reduce

#endif
