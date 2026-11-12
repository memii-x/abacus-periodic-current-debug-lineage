# MKL integer interface

Select the MKL integer ABI explicitly when configuring a fresh build directory:

```sh
cmake -S . -B build-ilp64 \
  -DMKL_INTERFACE=ilp64 -DMKL_MPI=intelmpi \
  -DENABLE_ELPA=OFF -DENABLE_LIBRI=ON -DENABLE_LIBXC=ON
cmake --build build-ilp64 -j4
```

Keep the usual site-specific compiler, dependency and MPI settings. `lp64` is the
default for compatibility. Use a separate build directory for each ABI; the
BLAS/LAPACK, ScaLAPACK and BLACS libraries must all use the selected interface.

ILP64 uses 64-bit integers inside MKL. The ABACUS interfaces still take `int`
dimensions and descriptors; the connector converts scalar arguments, integer
arrays and returned values at the library boundary. Floating-point precision and
pointer width are unchanged. The application still has its existing `int` size
limits, even though MKL can use 64-bit internal array offsets.

The adapters cover BLAS, LAPACK, ScaLAPACK and BLACS, including integer broadcasts,
reductions and matrix redistribution. Integer workspace queries are returned to
the caller. Distributed pivot buffers use `LOCr(M) + MB`, independently of padded
matrix leading dimensions. Implementations live in `.cpp` files; declaration
headers retain the legacy symbol mappings used by ABACUS and LibRI.

An existing ELPA linked against LP64 MKL must not be combined with this ILP64
library closure. The command above disables ELPA and uses ScaLAPACK. GPU and KML
backends retain their existing configurations.

## Focused regression

The same test source runs with either ABI, on one and four MPI ranks:

```sh
cmake -S source/source_base/module_external/test -B interface-ilp64 \
  -DMKL_INTERFACE=ilp64 -DMKL_MPI=intelmpi -DMKL_LINK=dynamic
cmake --build interface-ilp64 -j4
ctest --test-dir interface-ilp64 --output-on-failure
```

It checks matrix products, generalized eigenvalues and workspace queries,
distributed Hermitian eigenvalues, singular values and inversion, integer
broadcast/reduction payloads and coordinates, redistribution, and storage padding.

## Source

Adapted from [ESROAMER/abacus-develop, codex/ilp64-mkl-interface](https://github.com/ESROAMER/abacus-develop/tree/cb625be12810cd00acd6f565bc2e8bd1082335ad),
commits `0258cf62`, `2dac570b`, `3e78cd40` and `cb625be1`. The port preserves private
RT solver interfaces and the SDFT index-stride fixes already present in `main`;
reference test-data refreshes were not imported.
