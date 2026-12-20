#include "parallel_reduce.h"

#include "parallel_comm.h"

#include <vector>
#include <limits>
#include <stdexcept>

#ifdef __MPI
const MPI_Datatype Parallel_Reduce::MPI_Type<int>::value = MPI_INT;
const MPI_Datatype Parallel_Reduce::MPI_Type<double>::value = MPI_DOUBLE;
const MPI_Datatype Parallel_Reduce::MPI_Type<float>::value = MPI_FLOAT;
const MPI_Datatype Parallel_Reduce::MPI_Type<std::complex<double>>::value = MPI_DOUBLE_COMPLEX;
const MPI_Datatype Parallel_Reduce::MPI_Type<std::complex<float>>::value = MPI_C_FLOAT_COMPLEX;
const MPI_Datatype Parallel_Reduce::MPI_Type<long long>::value = MPI_LONG_LONG;
const MPI_Datatype Parallel_Reduce::MPI_Type<unsigned long long>::value = MPI_UNSIGNED_LONG_LONG;

template <typename T>
void Parallel_Reduce::reduce_comm(const T* send, T* receive, const int count,
                                  const MPI_Op operation, const MPI_Comm communicator)
{
    MPI_Allreduce(send, receive, count, MPI_Type<T>::value, operation, communicator);
}

template <typename T>
void Parallel_Reduce::reduce_root(const T* send, T* receive, const int count,
                                  const MPI_Op operation, const int root,
                                  const MPI_Comm communicator)
{
    MPI_Reduce(send, receive, count, MPI_Type<T>::value, operation, root, communicator);
}

void Parallel_Reduce::communicator_info(const MPI_Comm communicator, int& size, int& rank)
{
    MPI_Comm_size(communicator, &size);
    MPI_Comm_rank(communicator, &rank);
}

template <typename T>
std::vector<T> Parallel_Reduce::allgather_comm(const std::vector<T>& local, const MPI_Comm communicator)
{
    std::vector<T> gathered;
    allgather_into(local, communicator, gathered);
    return gathered;
}

template <typename T>
void Parallel_Reduce::allgather_into(const std::vector<T>& local, const MPI_Comm communicator, std::vector<T>& gathered)
{
    const std::size_t maximum = std::numeric_limits<int>::max();
    const int invalid = local.size() > maximum || &local == &gathered;
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, communicator);
    if (rejected) { throw std::overflow_error("Invalid count or overlapping buffers for variable MPI exchange"); }
    int ranks = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(communicator, ranks, rank);
    const int count = local.size();
    std::vector<int> counts(ranks);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, communicator);
    std::vector<int> offsets(ranks);
    std::size_t total = 0;
    for (int peer = 0; peer < ranks; ++peer)
    {
        if (counts[peer] < 0 || total > maximum - static_cast<std::size_t>(counts[peer]))
        {
            throw std::overflow_error("Variable MPI exchange exceeds displacement range");
        }
        offsets[peer] = total;
        total += counts[peer];
    }
    gathered.resize(total);
    const T dummy = T();
    T receive_dummy = T();
    const T* source = local.empty() ? &dummy : local.data();
    T* target = gathered.empty() ? &receive_dummy : gathered.data();
    MPI_Allgatherv(source, count, MPI_Type<T>::value, target, counts.data(), offsets.data(),
                   MPI_Type<T>::value, communicator);
}

template <typename T>
void Parallel_Reduce::reduce_comm_in_place(T* values, const int count,
    const MPI_Op operation, const MPI_Comm communicator)
{
    MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_Type<T>::value, operation, communicator);
}

template std::vector<double> Parallel_Reduce::allgather_comm(const std::vector<double>&, MPI_Comm);
template std::vector<int> Parallel_Reduce::allgather_comm(const std::vector<int>&, MPI_Comm);
template std::vector<std::complex<double>> Parallel_Reduce::allgather_comm(
    const std::vector<std::complex<double>>&, MPI_Comm);
template void Parallel_Reduce::allgather_into(const std::vector<double>&, MPI_Comm, std::vector<double>&);
template void Parallel_Reduce::allgather_into(const std::vector<int>&, MPI_Comm, std::vector<int>&);
template void Parallel_Reduce::allgather_into(
    const std::vector<std::complex<double>>&, MPI_Comm, std::vector<std::complex<double>>&);
template void Parallel_Reduce::reduce_comm_in_place(std::complex<double>*, int, MPI_Op, MPI_Comm);
template void Parallel_Reduce::reduce_comm_in_place(double*, int, MPI_Op, MPI_Comm);
template void Parallel_Reduce::reduce_comm_in_place(int*, int, MPI_Op, MPI_Comm);

template void Parallel_Reduce::reduce_comm<double>(const double*, double*, int, MPI_Op, MPI_Comm);
template void Parallel_Reduce::reduce_comm<int>(const int*, int*, int, MPI_Op, MPI_Comm);
template void Parallel_Reduce::reduce_comm<unsigned long long>(const unsigned long long*, unsigned long long*, int, MPI_Op, MPI_Comm);
template void Parallel_Reduce::reduce_comm<std::complex<double>>(const std::complex<double>*, std::complex<double>*, int, MPI_Op, MPI_Comm);
template void Parallel_Reduce::reduce_root<double>(const double*, double*, int, MPI_Op, int, MPI_Comm);
template void Parallel_Reduce::reduce_root<std::complex<double>>(const std::complex<double>*, std::complex<double>*, int, MPI_Op, int, MPI_Comm);
template void Parallel_Reduce::reduce_root<int>(const int*, int*, int, MPI_Op, int, MPI_Comm);
template void Parallel_Reduce::reduce_root<unsigned long long>(const unsigned long long*, unsigned long long*, int, MPI_Op, int, MPI_Comm);
#endif

template <typename T>
void Parallel_Reduce::reduce_all(T& object)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &object, 1, MPI_Type<T>::value, MPI_SUM, MPI_COMM_WORLD);
#endif
}

template <typename T>
void Parallel_Reduce::reduce_all(T* object, const int n)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, object, n, MPI_Type<T>::value, MPI_SUM, MPI_COMM_WORLD);
#endif
}

template <typename T>
void Parallel_Reduce::reduce_pool(T& object)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &object, 1, MPI_Type<T>::value, MPI_SUM, POOL_WORLD);
#endif
}

template <typename T>
void Parallel_Reduce::reduce_pool(T* object, const int n)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, object, n, MPI_Type<T>::value, MPI_SUM, POOL_WORLD);
#endif
}

template <typename T>
void Parallel_Reduce::reduce_min(T& v)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_Type<T>::value, MPI_MIN, MPI_COMM_WORLD);
#endif
}

template <typename T>
void Parallel_Reduce::reduce_max(T& v)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_Type<T>::value, MPI_MAX, MPI_COMM_WORLD);
#endif
}

template <typename T>
void Parallel_Reduce::reduce_min_pool(const int& nproc_in_pool, T& v)
{
    if (nproc_in_pool == 1)
    {
        return;
    }
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_Type<T>::value, MPI_MIN, POOL_WORLD);
#endif
}

template <typename T>
void Parallel_Reduce::reduce_max_pool(const int& nproc_in_pool, T& v)
{
    if (nproc_in_pool == 1)
    {
        return;
    }
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_Type<T>::value, MPI_MAX, POOL_WORLD);
#endif
}

template void Parallel_Reduce::reduce_all<int>(int&);
template void Parallel_Reduce::reduce_all<double>(double&);
template void Parallel_Reduce::reduce_all<float>(float&);
template void Parallel_Reduce::reduce_all<std::complex<double>>(std::complex<double>&);
template void Parallel_Reduce::reduce_all<std::complex<float>>(std::complex<float>&);
template void Parallel_Reduce::reduce_all<long long>(long long&);

template void Parallel_Reduce::reduce_all<int>(int*, const int);
template void Parallel_Reduce::reduce_all<double>(double*, const int);
template void Parallel_Reduce::reduce_all<float>(float*, const int);
template void Parallel_Reduce::reduce_all<std::complex<double>>(std::complex<double>*, const int);
template void Parallel_Reduce::reduce_all<std::complex<float>>(std::complex<float>*, const int);
template void Parallel_Reduce::reduce_all<long long>(long long*, const int);

template void Parallel_Reduce::reduce_pool<float>(float&);
template void Parallel_Reduce::reduce_pool<double>(double&);
template void Parallel_Reduce::reduce_pool<std::complex<double>>(std::complex<double>&);

template void Parallel_Reduce::reduce_pool<int>(int*, const int);
template void Parallel_Reduce::reduce_pool<double>(double*, const int);
template void Parallel_Reduce::reduce_pool<std::complex<float>>(std::complex<float>*, const int);
template void Parallel_Reduce::reduce_pool<std::complex<double>>(std::complex<double>*, const int);

template void Parallel_Reduce::reduce_min<int>(int&);
template void Parallel_Reduce::reduce_min<float>(float&);
template void Parallel_Reduce::reduce_min<double>(double&);

template void Parallel_Reduce::reduce_max<int>(int&);
template void Parallel_Reduce::reduce_max<float>(float&);
template void Parallel_Reduce::reduce_max<double>(double&);

template void Parallel_Reduce::reduce_min_pool<double>(const int&, double&);
template void Parallel_Reduce::reduce_max_pool<double>(const int&, double&);

void Parallel_Reduce::reduce_double_grid(double* object, const int n)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, object, n, MPI_DOUBLE, MPI_SUM, GRID_WORLD);
#endif
    return;
}

void Parallel_Reduce::reduce_double_diag(double* object, const int n)
{
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, object, n, MPI_DOUBLE, MPI_SUM, DIAG_WORLD);
#endif
    return;
}

void Parallel_Reduce::reduce_double_allpool(const int& npool, const int& nproc_in_pool, double& object)
{
    if (npool == 1)
    {
        return;
    }
#ifdef __MPI
    double swap = object / nproc_in_pool;
    MPI_Allreduce(&swap, &object, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
}

void Parallel_Reduce::reduce_double_allpool(const int& npool, const int& nproc_in_pool, double* object, const int n)
{
    if (npool == 1)
    {
        return;
    }
#ifdef __MPI
    std::vector<double> swap(n, 0.0);
    for (int i = 0; i < n; i++)
    {
        swap[i] = object[i] / nproc_in_pool;
    }
    MPI_Allreduce(swap.data(), object, n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
}

void Parallel_Reduce::gather_int_all(int& v, int* all)
{
#ifdef __MPI
    assert(all != nullptr);
    MPI_Allgather(&v, 1, MPI_INT, all, 1, MPI_INT, MPI_COMM_WORLD);
#endif
    return;
}
