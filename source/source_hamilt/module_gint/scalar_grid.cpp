#include "source_hamilt/module_gint/panel_response.h"
#include "gint_info.h"
#include "pauli_grid.h"
#include "source_base/spatial_kernel_scope.h"
#include "panel_support.h"
#include "phi_operator.h"
#include "source_base/timer.h"

#ifdef ABACUS_GINT_XSMM
#include <libxsmm.h>
#endif
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <new>
#include <sstream>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleGint
{
// The table belongs to a single geometry. Populate it serially before
// any worker can consume it. Unsupported shapes stay on the BLAS path.
struct MaterialProducts
{
#ifdef ABACUS_GINT_XSMM
    struct Lengths
    {
        libxsmm_gemmfunction fn[126] = {};
        bool requested[126] = {};
    };
    std::unique_ptr<Lengths> by_shape[2][41][41];

    void include(bool potential, int w, int ld, int rows)
    {
        auto& table = by_shape[potential][w][ld];
        if (!table) { table.reset(new Lengths()); }
        if (table->requested[rows]) { return; }
        table->requested[rows] = true;
        const int n = potential ? w : rows;
        const int k = potential ? rows : w;
        const auto flags = potential ? LIBXSMM_GEMM_FLAG_TRANS_B : LIBXSMM_GEMM_FLAG_NONE;
        const auto type = LIBXSMM_DATATYPE_F64;
        const auto shape = libxsmm_create_gemm_shape(ld, n, k, ld, w, ld, type, type, type, type);
        table->fn[rows] = libxsmm_dispatch_gemm(shape, flags, LIBXSMM_GEMM_PREFETCH_NONE);
    }
#endif

    bool apply(bool potential, int w, int ld, int rows,
               const double* a, const double* b, double* c) const
    {
#ifdef ABACUS_GINT_XSMM
        const auto& table = by_shape[potential][w][ld];
        if (table && table->fn[rows])
        {
            libxsmm_gemm_param args{};
            args.a.primary = const_cast<double*>(a);
            args.b.primary = const_cast<double*>(b);
            args.c.primary = c;
            table->fn[rows](&args);
            return true;
        }
#endif
        return false;
    }
};

// Multiplication along the spatial dimension uses all lanes for most
// of each mesh window. Only the matrix view changes. D is packed once
// per image, and all column strides refer to the current tile's mesh.
struct PointProducts
{
    const int rows;
    int density_count = 0;
    int potential_count = 0;
#ifdef ABACUS_GINT_XSMM
    libxsmm_gemmfunction density[2][2][126] = {};
    libxsmm_gemmfunction potential[2][2][126] = {};
#endif

    explicit PointProducts(int count) : rows(count)
    {
#ifdef ABACUS_GINT_XSMM
        for (int a = 0; a < 2; ++a)
        {
            const int left = a ? 27 : 13;
            for (int b = 0; b < 2; ++b)
            {
                const int right = b ? 27 : 13;
                const int ld = b ? 32 : 16;
                for (int n = 1; n <= rows; ++n)
                {
                    // Y(mesh,right) += phi(mesh,left) D(left,right)
                    density[a][b][n] = dispatch(n, right, left, rows, left, rows);
                    if (density[a][b][n]) { ++density_count; }
                    // H(right,left) += weighted(right,mesh) phi(mesh,left)
                    potential[a][b][n] = dispatch(ld, left, n, ld, rows, ld);
                    if (potential[a][b][n]) { ++potential_count; }
                }
            }
        }
#endif
    }

#ifdef ABACUS_GINT_XSMM
    static libxsmm_gemmfunction dispatch(int m, int n, int k, int lda, int ldb, int ldc)
    {
        const auto shape = libxsmm_create_gemm_shape(m, n, k, lda, ldb, ldc,
            LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64);
        return libxsmm_dispatch_gemm(shape, LIBXSMM_GEMM_FLAG_NONE, LIBXSMM_GEMM_PREFETCH_NONE);
    }

    static void multiply(libxsmm_gemmfunction kernel, const double* a, const double* b, double* c)
    {
        libxsmm_gemm_param args{};
        args.a.primary = const_cast<double*>(a);
        args.b.primary = const_cast<double*>(b);
        args.c.primary = c;
        kernel(&args);
    }
#endif

    void integrate(int left, int ld, int n, const double* weighted, const double* phi, double* block) const
    {
#ifdef ABACUS_GINT_XSMM
        const auto kernel = potential[left == 27][ld == 32][n];
        if (kernel) { multiply(kernel, weighted, phi, block); return; }
#endif
        BlasConnector::gemm_cm('N', 'N', ld, left, n, 1.0, weighted, ld, phi, rows, 1.0, block, ld);
    }
};

void accumulate_points(const PointProducts& ops, int left, int right, const PanelPair& pair,
                       const double* phi, const double* dm, double* y)
{
    const int n = pair.rows;
    phi += pair.first;
    y += pair.first;
#ifdef ABACUS_GINT_XSMM
    const auto kernel = ops.density[left == 27][right == 27][n];
    if (kernel) { PointProducts::multiply(kernel, phi, dm, y); return; }
#endif
    BlasConnector::gemm_cm('N', 'N', n, right, left, 1.0, phi, ops.rows, dm, left, 1.0, y, ops.rows);
}

namespace
{
const PointProducts* point_table(int rows)
{
    const auto* mode = std::getenv("ABACUS_RT_PANEL");
    if (!mode || std::strcmp(mode, "points") != 0) { return nullptr; }
    if (rows == 125)
    {
        static const PointProducts bulk(125);
        return &bulk;
    }
    if (rows == 64)
    {
        static const PointProducts slab(64);
        return &slab;
    }
    return nullptr;
}

using ScalarBank = PauliGrid::Bank;

int teamsize()
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

int worker_id()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

// With real orbitals and a scalar multiplicative potential, V_aa(-R)=V_aa(R)^T.
// Use a single canonical image for this same-atom case. Cross-atom partners
// are completed later by the original compose_hr_gint.
bool forward_image(const Vec3i& r)
{
    if (r.x) return r.x > 0;
    if (r.y) return r.y > 0;
    return r.z >= 0;
}


namespace mixed
{
std::size_t padded(std::size_t position);
}

// Sum consecutive D_ij^T Phi_i^T terms into the same padded Y_j. An ordinary
// batch of independent GEMMs cannot write a shared output. The offset BRGEMM
// interface keeps the product order and reuses the existing packed buffers.
struct RhoCluster
{
    int ready = 0;
    std::size_t reductions = 0;
    std::size_t terms = 0;
#ifdef ABACUS_GINT_XSMM
    libxsmm_gemmfunction functions[2][2] = {};

    void bind(int rows, bool variable)
    {
        const auto config = libxsmm_create_gemm_batch_reduce_config(
            LIBXSMM_GEMM_BATCH_REDUCE_OFFSET, 0, 0, 0);
        const int types = variable ? 2 : 1;
        for (int a = 0; a < types; ++a)
        {
            const int pitch = a == 0 ? 16 : 32;
            for (int b = 0; b < types; ++b)
            {
                const int inner = b == 0 ? 13 : 27;
                const auto shape = libxsmm_create_gemm_shape(pitch, rows, inner, pitch, inner, pitch,
                    LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64);
                functions[a][b] = libxsmm_dispatch_brgemm(shape, LIBXSMM_GEMM_FLAG_NONE,
                                                        LIBXSMM_GEMM_PREFETCH_NONE, config);
                if (functions[a][b]) { ++ready; }
            }
        }
    }

    template<bool Variable>
    bool add(const PanelTile& tile, int j, int pitch, const double* dm, double* y, std::size_t& next)
    {
        const auto& pairs = tile.density;
        if (next + 2 >= pairs.size() || pairs[next + 2].right != j) { return false; }
        const auto& first = pairs[next];
        if (first.first != 0 || first.rows != tile.rows) { return false; }
        const int inner = tile.atoms[first.left].width;
        const auto kernel = functions[pitch == 32][inner == 27];
        if (!kernel) { return false; }

        // The pinned LIBXSMM API uses signed 64-bit byte offsets and an
        // unsigned 64-bit count independently of the BLAS integer ABI.
        constexpr int capacity = 32;
        long long matrix[capacity];
        long long orbital[capacity];
        unsigned long long count = 0;
        while (count < capacity && next + count < pairs.size())
        {
            const auto& pair = pairs[next + count];
            if (pair.right != j || pair.first != 0 || pair.rows != tile.rows) { break; }
            const auto& left = tile.atoms[pair.left];
            if (left.width != inner) { break; }
            const std::size_t a = Variable ? mixed::padded(pair.offset) : (pair.offset / 13) * 16;
            const std::size_t b = std::size_t(left.start) * tile.rows;
            matrix[count] = static_cast<long long>(a * sizeof(double));
            orbital[count] = static_cast<long long>(b * sizeof(double));
            ++count;
        }
        if (count < 3) { return false; }
        libxsmm_gemm_param args{};
        args.op.tertiary = &count;
        args.a.primary = const_cast<double*>(dm);
        args.a.secondary = matrix;
        args.b.primary = const_cast<double*>(tile.orbitals.data());
        args.b.secondary = orbital;
        args.c.primary = y;
        kernel(&args);
        next += count;
        ++reductions;
        terms += count;
        return true;
    }
#else
    void bind(int, bool) {}

    template<bool Variable>
    bool add(const PanelTile&, int, int, const double*, double*, std::size_t&)
    {
        return false;
    }
#endif
};

// One Si-like image is [mesh][13]. Only private outputs and the input
// density bank have three padding lanes; no padding reaches the host.
namespace panel13
{
constexpr int w = 13;
constexpr int ld = 16;

bool supported(GintInfo& info, const ScalarBank& bank, bool automatic)
{
    const char* request = std::getenv("ABACUS_RT_GRID");
    if ((!automatic && (!request || std::strcmp(request, "scalar13") != 0)) || bank.get_nnr() % (w*w)) return false;
    for (std::size_t k = 0; k < bank.size_atom_pairs(); ++k)
    {
        const auto& pair = bank.get_atom_pair(static_cast<int>(k));
        if (pair.get_row_size() != w || pair.get_col_size() != w) return false;
    }
    const auto& grids = info.get_biggrids();
    if (grids.empty()) return false;
    const int rows = grids.front()->get_mgrids_num();
    for (const auto& g : grids)
    {
        if (g->get_mgrids_num() != rows) return false;
        for (const auto* a : g->get_atoms()) if (a->get_nw() != w) return false;
    }
    return true;
}

template<int rows, int inner, int stride, class Real = double>
struct Kernels
{
    int ready = 0;
#ifdef ABACUS_GINT_XSMM
    libxsmm_gemmfunction fn[rows+1] = {};
#endif
    explicit Kernels(bool potential)
    {
#ifdef ABACUS_GINT_XSMM
        const auto flags = potential ? LIBXSMM_GEMM_FLAG_TRANS_B : LIBXSMM_GEMM_FLAG_NONE;
        for (int length = 1; length <= rows; ++length)
        {
            const int n = potential ? inner : length;
            const int k = potential ? length : inner;
            const auto type = sizeof(Real) == sizeof(float) ? LIBXSMM_DATATYPE_F32 : LIBXSMM_DATATYPE_F64;
            const auto shape = libxsmm_create_gemm_shape(stride, n, k, stride, inner, stride, type, type, type, type);
            fn[length] = libxsmm_dispatch_gemm(shape, flags, LIBXSMM_GEMM_PREFETCH_NONE);
            if (fn[length]) ++ready;
        }
#else
        (void)potential;
#endif
    }
    template<bool Potential>
    void add(int length, const Real* a, const Real* b, Real* c) const
    {
#ifdef ABACUS_GINT_XSMM
        const auto kernel = fn[length];
        if (kernel)
        {
            libxsmm_gemm_param args{};
            args.a.primary = const_cast<Real*>(a);
            args.b.primary = const_cast<Real*>(b);
            args.c.primary = c;
            kernel(&args);
            return;
        }
#endif
        const char trans = Potential ? 'T' : 'N';
        const int n = Potential ? inner : length;
        const int k = Potential ? length : inner;
        BlasConnector::gemm_cm('N', trans, stride, n, k, Real(1), a, stride, b, inner, Real(1), c, stride);
    }
};

// Function pointers only. No geometry, state or MPI layout lives here.
template<int rows>
const Kernels<rows,w,ld>& density_kernels()
{
    static const Kernels<rows,w,ld> table(false);
    return table;
}

template<int rows>
const Kernels<rows,w,ld>& potential_kernels()
{
    static const Kernels<rows,w,ld> table(true);
    return table;
}

template<int rows>
void density(const PanelTile& t, const double* d, double* y, double* rho, RhoCluster* cluster)
{
    if (t.orbitals.empty()) return;
    const auto& kernels = density_kernels<rows>();
    double total[rows] = {};
    std::size_t next = 0;
    for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
    {
        std::fill_n(y, ld * rows, 0.0);
        while (next < t.density.size() && t.density[next].right == j)
        {
            if (cluster && cluster->add<false>(t, j, ld, d, y, next)) { continue; }
            const auto& p = t.density[next++];
            const double* xi = t.orbitals.data() + t.atoms[p.left].start * rows;
            // Y_j = sum_i D_ij^T Phi_i^T, in the native left-index order.
            kernels.template add<false>(p.rows, d + (p.offset/w)*ld, xi + p.first*w, y + p.first*ld);
        }
        const double* xj = t.orbitals.data() + t.atoms[j].start * rows;
        for (int m = 0; m < rows; ++m)
        {
            double dot = 0;
            for (int u = 0; u < w; ++u) dot += xj[m*w+u]*y[m*ld+u];
            total[m] += dot;
        }
    }
    for (int m = 0; m < rows; ++m) rho[t.index[m]] += total[m];
}

template<int rows>
void potential(const PanelTile& t, const double* v, double dr3, double* weighted, double* out)
{
    if (t.orbitals.empty()) return;
    const auto& kernels = potential_kernels<rows>();
    double weight[rows];
    for (int m = 0; m < rows; ++m) weight[m] = v[t.index[m]] * dr3;
    std::fill_n(weighted, rows * ld, 0.0);
    std::size_t next = 0;
    for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
    {
        if (next == t.potential.size() || t.potential[next].right != j) continue;
        const double* xj = t.orbitals.data() + t.atoms[j].start * rows;
        for (int m = 0; m < rows; ++m)
        {
            for (int u = 0; u < w; ++u) weighted[m*ld+u] = xj[m*w+u] * weight[m];
        }
        while (next < t.potential.size() && t.potential[next].right == j)
        {
            const auto& p = t.potential[next++];
            const double* xi = t.orbitals.data() + t.atoms[p.left].start * rows;
            // Native row-major H_ij is column-major H_ij^T.
            kernels.template add<true>(p.rows, weighted + p.first*ld, xi + p.first*w, out + (p.offset/w)*ld);
        }
    }
}
// PauliPanel::pack stores each atom at start * rows. Keep the physical
// row count in both kernels and the per-worker stride. Only the AO width
// is padded. Dispatch once per grid call, outside the worker loop.
struct Shape
{
    int points;
    int rho_jit;
    int vl_jit;
    void (*density)(const PanelTile&, const double*, double*, double*, RhoCluster*);
    void (*potential)(const PanelTile&, const double*, double, double*, double*);
};

template<int rows>
const Shape* shape()
{
    static const Shape entry{rows, density_kernels<rows>().ready, potential_kernels<rows>().ready,
                             &density<rows>, &potential<rows>};
    return &entry;
}

const Shape* select(int rows)
{
    switch (rows)
    {
    case 27: return shape<27>();
    case 36: return shape<36>();
    case 60: return shape<60>();
    case 64: return shape<64>();
    case 75: return shape<75>();
    case 125: return shape<125>();
    default: return nullptr;
    }
}
} // namespace panel13

// Each entry is a tightly packed left panel and a SIMD-aligned right
// panel. The right-hand width supplies the leading dimension of D^T and
// of the thread-local H^T. The user-facing matrices remain unpadded.
namespace mixed
{
constexpr int limit = 125;
constexpr int widest = 40;
constexpr int minimum_width = 7;
constexpr int minimum_block = minimum_width * minimum_width;

bool eligible(int n)
{
    return n >= minimum_width && n <= widest;
}

int pitch(int columns)
{
    return PanelLayout::pitch(columns);
}

// Both 16/13 and 32/27 are below 5/4. This monotone map gives every
// native block space for all its padded rows, without a per-pair map.
std::size_t padded(std::size_t position)
{
    return PanelLayout::offset(position);
}

bool supported(GintInfo& info, const ScalarBank& bank, bool& extended, bool automatic)
{
    const char* request = std::getenv("ABACUS_RT_GRID");
    if (!automatic && (!request || std::strcmp(request, "scalar_mixed") != 0)) return false;
    for (std::size_t k = 0; k < bank.size_atom_pairs(); ++k)
    {
        const auto& pair = bank.get_atom_pair(static_cast<int>(k));
        if (!eligible(pair.get_row_size()) || !eligible(pair.get_col_size())) return false;
        for (int w : {pair.get_row_size(), pair.get_col_size()})
        {
            if (w != 13 && w != 27) { extended = true; }
        }
    }
    const auto& grids = info.get_biggrids();
    if (grids.empty()) return false;
    const int points = grids.front()->get_mgrids_num();
    if (points <= 0 || points > limit) return false;
    for (const auto& g : grids)
    {
        if (g->get_mgrids_num() != points) return false;
        for (const auto* a : g->get_atoms())
        {
            const int w = a->get_nw();
            if (!eligible(w)) return false;
            if (w != 13 && w != 27) { extended = true; }
        }
    }
    return true;
}

template<class Real>
struct Products
{
    panel13::Kernels<limit,13,16,Real> a;
    panel13::Kernels<limit,27,16,Real> b;
    panel13::Kernels<limit,13,32,Real> c;
    panel13::Kernels<limit,27,32,Real> d;

    explicit Products(bool potential) : a(potential), b(potential), c(potential), d(potential) {}

    int count() const { return a.ready + b.ready + c.ready + d.ready; }

    template<bool Potential, int W, int LD>
    static void extra(int n, const Real* left, const Real* right, Real* out)
    {
        static const panel13::Kernels<limit,W,LD,Real> table(Potential);
        table.template add<Potential>(n, left, right, out);
    }

    template<bool potential>
    void add(int w, int ld, int n, const Real* left, const Real* right, Real* out) const
    {
        if ((w != 13 && w != 27) || (ld != 16 && ld != 32))
        {
            // A 7-orbital species is common in mixed oxides. Instantiate
            // only the extra shapes actually requested by the material.
            if (w == 22 && ld == 24) return extra<potential,22,24>(n, left, right, out);
            if (w == 22 && ld == 40) return extra<potential,22,40>(n, left, right, out);
            if (w == 34 && ld == 24) return extra<potential,34,24>(n, left, right, out);
            if (w == 34 && ld == 40) return extra<potential,34,40>(n, left, right, out);
            if (w == 7 && ld == 8) return extra<potential,7,8>(n, left, right, out);
            if (w == 7 && ld == 16) return extra<potential,7,16>(n, left, right, out);
            if (w == 7 && ld == 32) return extra<potential,7,32>(n, left, right, out);
            if (w == 13 && ld == 8) return extra<potential,13,8>(n, left, right, out);
            if (w == 27 && ld == 8) return extra<potential,27,8>(n, left, right, out);
            BlasConnector::gemm_cm('N', potential ? 'T' : 'N', ld, potential ? w : n,
                                   potential ? n : w, Real(1), left, ld, right, w, Real(1), out, ld);
            return;
        }
        if (ld == 16)
        {
            if (w == 13) a.template add<potential>(n, left, right, out);
            else b.template add<potential>(n, left, right, out);
        }
        else
        {
            if (w == 13) c.template add<potential>(n, left, right, out);
            else d.template add<potential>(n, left, right, out);
        }
    }
};

template<bool potential, class Real = double>
const Products<Real>& kernels()
{
    static const Products<Real> table(potential);
    return table;
}

template<class Real>
void pack(const ScalarBank& dm, Real* dst, int workers, bool points, const double* difference, bool extended)
{
    const int count = static_cast<int>(dm.size_atom_pairs());
    const double* src = dm.get_wrapper();
#pragma omp parallel for schedule(static) num_threads(workers)
    for (int k = 0; k < count; ++k)
    {
        const auto& pair = dm.get_atom_pair(k);
        const int rows = pair.get_row_size();
        const int cols = pair.get_col_size();
        const int ld = pitch(cols);
        for (int image = 0; image < static_cast<int>(pair.get_R_size()); ++image)
        {
            const double* in = pair.get_pointer(image);
            Real* out = dst + PanelLayout::offset(in - src, extended);
            if (difference) { in = difference + (in - src); }
            const auto r = pair.get_R_index(image);
            const bool self = pair.get_atom_i() == pair.get_atom_j() && !r.x && !r.y && !r.z;
            for (int i = 0; i < rows; ++i)
            {
                if (points)
                {
                    for (int j = 0; j < cols; ++j)
                    {
                        out[j * rows + i] = self ? in[std::max(i,j) * cols + std::min(i,j)]
                                                  : 2.0 * in[i * cols + j];
                    }
                    continue;
                }
                Real* row = out + i * ld;
                if (self)
                {
                    // Match SYMM's choice of the lower row-major triangle.
                    for (int j = 0; j < cols; ++j)
                    {
                        row[j] = i >= j ? in[i * cols + j] : in[j * cols + i];
                    }
                }
                else
                {
                    for (int j = 0; j < cols; ++j) row[j] = 2.0 * in[i * cols + j];
                }
                std::fill(row + cols, row + ld, 0.0);
            }
        }
    }
}

void point_density(const PanelTile& t, const double* dm, double* y, double* rho, const PointProducts& ops,
                   const PanelResponse::Mask* mask)
{
    if (t.orbitals.empty()) { return; }
    double sum[limit] = {};
    std::size_t next = 0;
    for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
    {
        const auto& right = t.atoms[j];
        std::fill_n(y, t.rows * right.width, 0.0);
        while (next < t.density.size() && t.density[next].right == j)
        {
            const auto& pair = t.density[next++];
            if (mask && mask->omit(pair.left, pair.right)) { continue; }
            const auto& left = t.atoms[pair.left];
            accumulate_points(ops, left.width, right.width, pair, t.orbitals.data() + left.start * t.rows,
                              dm + padded(pair.offset), y);
        }
        const double* x = t.orbitals.data() + right.start * t.rows;
        for (int u = 0; u < right.width; ++u)
        {
            for (int m = 0; m < t.rows; ++m)
            {
                const int k = u * t.rows + m;
                sum[m] += x[k] * y[k];
            }
        }
    }
    for (int m = 0; m < t.rows; ++m) { rho[t.index[m]] += sum[m]; }
}

void density(const PanelTile& t, const double* dm, double* y, double* rho, RhoCluster* cluster,
             const PanelResponse::Mask* mask, bool extended, const MaterialProducts* products, std::size_t& hits)
{
    if (t.orbitals.empty()) return;
    const auto& table = kernels<false>();
    double sum[limit] = {};
    std::size_t next = 0;
    for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
    {
        const auto& right = t.atoms[j];
        const int ld = pitch(right.width);
        std::fill_n(y, t.rows * ld, 0.0);
        while (next < t.density.size() && t.density[next].right == j)
        {
            if (cluster && cluster->add<true>(t, j, ld, dm, y, next)) { continue; }
            const auto& pair = t.density[next++];
            if (mask && mask->omit(pair.left, pair.right)) { continue; }
            const auto& left = t.atoms[pair.left];
            const double* phi = t.orbitals.data() + left.start * t.rows + pair.first * left.width;
            const double* block = dm + PanelLayout::offset(pair.offset, extended);
            double* result = y + pair.first * ld;
            if (products && products->apply(false, left.width, ld, pair.rows, block, phi, result))
            {
                ++hits;
            }
            else { table.add<false>(left.width, ld, pair.rows, block, phi, result); }
        }
        const double* x = t.orbitals.data() + right.start * t.rows;
        for (int m = 0; m < t.rows; ++m)
        {
            double value = 0;
            for (int i = 0; i < right.width; ++i) value += x[m * right.width + i] * y[m * ld + i];
            sum[m] += value;
        }
    }
    for (int m = 0; m < t.rows; ++m) rho[t.index[m]] += sum[m];
}

void potential(const PanelTile& t, const double* v, double dr3, double* weighted, double* out,
               const PointProducts* points, const PanelResponse::Mask* mask, bool extended,
               const MaterialProducts* products, std::size_t& hits, const std::size_t* offsets)
{
    if (t.orbitals.empty()) return;
    double scale[limit];
    for (int m = 0; m < t.rows; ++m) scale[m] = v[t.index[m]] * dr3;
    std::size_t next = 0;
    for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
    {
        if (next == t.potential.size() || t.potential[next].right != j) continue;
        const auto& right = t.atoms[j];
        const int ld = pitch(right.width);
        const double* x = t.orbitals.data() + right.start * t.rows;
        for (int m = 0; m < t.rows; ++m)
        {
            double* row = weighted + m * ld;
            if (points)
            {
                for (int i = 0; i < right.width; ++i) { row[i] = x[i * t.rows + m] * scale[m]; }
            }
            else
            {
                for (int i = 0; i < right.width; ++i) { row[i] = x[m * right.width + i] * scale[m]; }
            }
            std::fill(row + right.width, row + ld, 0.0);
        }
        while (next < t.potential.size() && t.potential[next].right == j)
        {
            const auto& pair = t.potential[next++];
            if (mask && mask->omit(pair.left, pair.right)) { continue; }
            const auto& left = t.atoms[pair.left];
            const double* phi = t.orbitals.data() + left.start * t.rows;
            const double* panel = weighted + pair.first * ld;
            double* block = out + (offsets ? offsets[pair.offset / minimum_block]
                                           : PanelLayout::offset(pair.offset, extended));
            if (points) { points->integrate(left.width, ld, pair.rows, panel, phi + pair.first, block); }
            else if (products && products->apply(true, left.width, ld, pair.rows, panel,
                                                phi + pair.first * left.width, block))
            {
                ++hits;
            }
            else { kernels<true>().add<true>(left.width, ld, pair.rows, panel, phi + pair.first * left.width, block); }
        }
    }
}

// Only increments enter the float products. The reference and its inputs
// remain double. Only full-grid refreshes need a private conversion.
struct ResidualPanel
{
    alignas(64) float buffer[limit * widest];

    static void convert(const PanelTile& t, bool points, float* x)
    {
        if (!points)
        {
            std::copy(t.orbitals.begin(), t.orbitals.end(), x);
            return;
        }
        for (const auto& a : t.atoms)
        {
            for (int i = 0; i < t.rows; ++i)
            {
                for (int j = 0; j < a.width; ++j)
                {
                    x[a.start*t.rows+i*a.width+j] = t.orbitals[(a.start+j)*t.rows+i];
                }
            }
        }
    }

    void deposit(const PanelTile& t, const float* x, const float* dm, double* rho,
                 const Products<float>& ops, bool extended)
    {
        double sum[limit] = {};
        std::size_t next = 0;
        for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
        {
            const auto& b = t.atoms[j];
            const int ld = pitch(b.width);
            std::fill_n(buffer, ld*t.rows, 0.f);
            while (next < t.density.size() && t.density[next].right == j)
            {
                const auto& pair = t.density[next++];
                const auto& a = t.atoms[pair.left];
                ops.add<false>(a.width, ld, pair.rows, dm + PanelLayout::offset(pair.offset, extended),
                               x + a.start*t.rows + pair.first*a.width, buffer + pair.first*ld);
            }
            const float* phi = x + b.start*t.rows;
            for (int m = 0; m < t.rows; ++m)
            {
                float local = 0.f;
                for (int u = 0; u < b.width; ++u) { local += phi[m*b.width+u] * buffer[m*ld+u]; }
                sum[m] += local;
            }
        }
        for (int m = 0; m < t.rows; ++m) { rho[t.index[m]] += sum[m]; }
    }

    void project(const PanelTile& t, const float* x, const double* dv, double dr3, float* out,
                 const Products<float>& ops, bool extended)
    {
        float scale[limit];
        for (int m = 0; m < t.rows; ++m) { scale[m] = dv[t.index[m]] * dr3; }
        std::size_t next = 0;
        for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
        {
            if (next == t.potential.size() || t.potential[next].right != j) { continue; }
            const auto& b = t.atoms[j];
            const int ld = pitch(b.width);
            const float* phi = x + b.start*t.rows;
            for (int m = 0; m < t.rows; ++m)
            {
                float* row = buffer + m*ld;
                for (int u = 0; u < b.width; ++u) { row[u] = scale[m] * phi[m*b.width+u]; }
                std::fill(row+b.width, row+ld, 0.f);
            }
            while (next < t.potential.size() && t.potential[next].right == j)
            {
                const auto& pair = t.potential[next++];
                const auto& a = t.atoms[pair.left];
                ops.add<true>(a.width, ld, pair.rows, buffer+pair.first*ld,
                              x + a.start*t.rows + pair.first*a.width, out+PanelLayout::offset(pair.offset, extended));
            }
        }
    }
};

// Normalized squared AO amplitudes give the same decision for both
// orientations of a pair and for both directions of the grid mapping.
void prepare_masks(const std::vector<PanelTile>& tiles, PanelResponse& response, bool points)
{
    if (response.sampled)
    {
        response.compact.clear();
        response.compact.resize(tiles.size());
        response.sampled_orbitals.clear();
        if (response.residual_products) { response.sampled_orbitals.resize(tiles.size()); }
        std::size_t full = 0;
        std::size_t sampled = 0;
        const auto select = [&](int index) { return response.selected[index] != 0; };
        const auto cost = [](const PanelTile& tile) {
            std::size_t n = 0;
            for (const auto& pair : tile.density)
            {
                n += pair.rows * tile.atoms[pair.left].width * tile.atoms[pair.right].width;
            }
            return n;
        };
#pragma omp parallel for schedule(dynamic) reduction(+:full,sampled)
        for (int i = 0; i < static_cast<int>(tiles.size()); ++i)
        {
            if (response.residual_products)
            {
                compact_panel(tiles[i], response.compact[i], points, select, response.sampled_orbitals[i]);
            }
            else { compact_panel(tiles[i], response.compact[i], points, select); }
            full += cost(tiles[i]);
            sampled += cost(response.compact[i]);
        }
        response.possible = full;
        response.skipped = full - sampled;
        return;
    }
    response.masks.resize(tiles.size());
    std::size_t possible = 0;
    std::size_t skipped = 0;
    for (std::size_t i = 0; i < tiles.size(); ++i)
    {
        response.masks[i].norms.resize(tiles[i].atoms.size());
    }
#pragma omp parallel for schedule(dynamic) reduction(+:skipped,possible)
    for (int i = 0; i < static_cast<int>(tiles.size()); ++i)
    {
        const auto& t = tiles[i];
        auto& mask = response.masks[i];
        double peak = 0.0;
        for (int j = 0; j < static_cast<int>(t.atoms.size()); ++j)
        {
            const auto& atom = t.atoms[j];
            const double* x = t.orbitals.data() + atom.start * t.rows;
            double value = 0.0;
            for (int k = 0; k < atom.width * t.rows; ++k) { value += x[k] * x[k]; }
            mask.norms[j] = value;
            peak = std::max(peak, value);
        }
        const double cutoff = response.ratio * peak;
        mask.threshold = cutoff * cutoff;
        for (const auto& pair : t.density)
        {
            const auto cost = pair.rows * t.atoms[pair.left].width * t.atoms[pair.right].width;
            possible += cost;
            if (mask.omit(pair.left, pair.right)) { skipped += cost; }
        }
    }
    response.possible = possible;
    response.skipped = skipped;
}
} // namespace mixed

#ifdef ABACUS_GINT_XSMM
namespace vl_panel
{
// Process a short strip of neighboring tiles, one right atom at a time.
// Each worker retains at most eight weighted images. Matrix outputs are
// shared across tiles only within a worker, never across threads.
constexpr int width = 8;
constexpr std::size_t none = std::numeric_limits<std::size_t>::max();

struct Kernels
{
    libxsmm_gemmfunction fn[2][2] = {};
    int ready = 0;

    void bind(int rows, bool variable)
    {
        const auto config = libxsmm_create_gemm_batch_reduce_config(
            LIBXSMM_GEMM_BATCH_REDUCE_ADDRESS, 0, 0, 0);
        const int types = variable ? 2 : 1;
        for (int a = 0; a < types; ++a)
        {
            const int ld = a == 0 ? 16 : 32;
            for (int b = 0; b < types; ++b)
            {
                const int inner = b == 0 ? 13 : 27;
                const auto shape = libxsmm_create_gemm_shape(ld, inner, rows, ld, inner, ld,
                    LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64);
                fn[a][b] = libxsmm_dispatch_brgemm(shape, LIBXSMM_GEMM_FLAG_TRANS_B,
                                                   LIBXSMM_GEMM_PREFETCH_NONE, config);
                if (fn[a][b]) { ++ready; }
            }
        }
    }
};

struct Cursor
{
    const PanelTile* tile;
    double scale[mixed::limit];
    std::size_t begin = 0;
    std::size_t end = 0;
    std::size_t key = none;

    void advance()
    {
        const auto& pairs = tile->potential;
        begin = end;
        key = none;
        if (begin == pairs.size()) { return; }
        const int right = pairs[begin].right;
        // The diagonal offset is the identity of this atom, independent of
        // the tile's ordering of its periodic images. It is a scheduling hint.
        key = pairs[begin].offset;
        while (end < pairs.size() && pairs[end].right == right)
        {
            if (pairs[end].left == right) { key = pairs[end].offset; }
            ++end;
        }
    }
};

struct Destination
{
    std::size_t offset = none;
    int id = -1;
    int inner = 0;
    int ld = 0;
};

struct Pending
{
    const double* a[width];
    const double* b[width];
    unsigned long long count = 0;
    bool listed = false;
};

// Each distinct H block has at least 13*13 elements, so shifting a native
// offset by seven bits is collision-free for the two selected layouts.
std::size_t slot(std::size_t offset)
{
    return offset >> 7;
}

struct Worker
{
    std::vector<double> weighted;
    std::vector<Pending> pending;
    std::vector<std::size_t> active;
    std::size_t terms = 0;
    std::size_t batches = 0;

    void flush(Pending& p, const Destination& dest, double* out, const Kernels& kernels, int rows)
    {
        if (!p.count) { return; }
        const auto fn = kernels.fn[dest.ld == 32][dest.inner == 27];
        double* target = out + dest.offset;
        if (p.count >= 3 && fn)
        {
            libxsmm_gemm_param args{};
            args.op.tertiary = &p.count;
            args.a.primary = p.a;
            args.b.primary = p.b;
            args.c.primary = target;
            fn(&args);
            terms += p.count;
            ++batches;
        }
        else
        {
            const auto& table = mixed::kernels<true>();
            for (unsigned long long i = 0; i < p.count; ++i)
            {
                table.add<true>(dest.inner, dest.ld, rows, p.a[i], p.b[i], target);
            }
        }
        p.count = 0;
    }

    void drain(const std::vector<Destination>& map, double* out, const Kernels& kernels, int rows)
    {
        for (const auto index : active)
        {
            const auto& dest = map[index];
            auto& p = pending[dest.id];
            flush(p, dest, out, kernels, rows);
            p.listed = false;
        }
        active.clear();
    }

    void strip(const PanelTile* tiles, int count, const double* v, double dr3, double* out,
               const std::vector<Destination>& map, const Kernels& kernels)
    {
        const int rows = tiles->rows;
        const auto& singles = mixed::kernels<true>();
        Cursor cursor[width];
        for (int t = 0; t < count; ++t)
        {
            auto& c = cursor[t];
            c.tile = &tiles[t];
            c.advance();
            if (c.key == none) { continue; }
            for (int m = 0; m < rows; ++m) { c.scale[m] = v[tiles[t].index[m]] * dr3; }
        }
        for (;;)
        {
            std::size_t key = none;
            for (int i = 0; i < count; ++i) { key = std::min(key, cursor[i].key); }
            if (key == none) { break; }
            int used = 0;
            for (int i = 0; i < count; ++i)
            {
                auto& c = cursor[i];
                while (c.key == key)
                {
                    if (used == width)
                    {
                        drain(map, out, kernels, rows);
                        used = 0;
                    }
                    const auto& t = *c.tile;
                    const auto& right = t.atoms[t.potential[c.begin].right];
                    const int ld = mixed::pitch(right.width);
                    const double* x = t.orbitals.data() + right.start * rows;
                    double* a = weighted.data() + used * rows * mixed::widest;
                    for (int m = 0; m < rows; ++m)
                    {
                        double* row = a + m * ld;
                        for (int j = 0; j < right.width; ++j) { row[j] = x[m*right.width + j] * c.scale[m]; }
                        std::fill(row + right.width, row + ld, 0.0);
                    }
                    ++used;
                    for (std::size_t k = c.begin; k < c.end; ++k)
                    {
                        const auto& pair = t.potential[k];
                        const auto& left = t.atoms[pair.left];
                        const auto index = slot(pair.offset);
                        const auto& dest = map[index];
                        auto& p = pending[dest.id];
                        const double* b = t.orbitals.data() + left.start * rows;
                        if (pair.first || pair.rows != rows)
                        {
                            flush(p, dest, out, kernels, rows);
                            singles.add<true>(left.width, ld, pair.rows, a + pair.first * ld,
                                              b + pair.first * left.width, out + dest.offset);
                            continue;
                        }
                        if (!p.listed)
                        {
                            active.push_back(index);
                            p.listed = true;
                        }
                        // One image can contribute repeatedly to the same key.
                        if (p.count == width) { flush(p, dest, out, kernels, rows); }
                        p.a[p.count] = a;
                        p.b[p.count] = b;
                        ++p.count;
                    }
                    c.advance();
                }
            }
            drain(map, out, kernels, rows);
        }
    }
};

struct Stats
{
    int kernels = 0;
    std::size_t terms = 0;
    std::size_t batches = 0;
    std::size_t span = 0;
};

template<class Blocks>
bool run(const std::vector<PanelTile>& tiles, const Blocks& blocks, std::size_t nnr,
         const double* v, double dr3, double* hr, bool variable, Stats& stats)
{
    const int rows = tiles.front().rows;
    Kernels kernels;
    kernels.bind(rows, variable);
    if (!kernels.ready) { return false; }
    // Use the existing transpose kernels for singleton products and all edges.
    mixed::kernels<true>();
    const int workers = teamsize();
    std::vector<Destination> map(slot(nnr) + 1);
    std::size_t span = 0;
    int targets = 0;
    for (const auto& block : blocks)
    {
        auto& dest = map[slot(block.offset)];
        if (dest.id != -1) { return false; }
        dest.id = targets++;
        dest.offset = span;
        dest.inner = block.rows;
        dest.ld = mixed::pitch(block.cols);
        span += std::size_t(dest.inner) * dest.ld;
    }
    if (!span) { return false; }
    std::vector<Worker> team(workers);
    for (auto& w : team)
    {
        w.weighted.resize(width * mixed::widest * rows);
        w.pending.resize(targets);
        w.active.reserve(targets);
    }
    std::unique_ptr<double[]> partial(new (std::nothrow) double[span * workers]);
    if (!partial) { return false; }
    std::size_t terms = 0;
    std::size_t batches = 0;
    const int size = tiles.size();
    const int strip_size = rows > 64 ? 4 : width;
#pragma omp parallel num_threads(workers) reduction(+ : terms, batches)
    {
        const int me = worker_id();
        int active = 1;
#ifdef _OPENMP
        active = omp_get_num_threads();
#endif
        auto& worker = team[me];
        double* out = partial.get() + me * span;
        std::fill_n(out, span, 0.0);
#pragma omp for schedule(dynamic)
        for (int t = 0; t < size; t += strip_size)
        {
            const int count = std::min(strip_size, size - t);
            worker.strip(tiles.data() + t, count, v, dr3, out, map, kernels);
        }
        terms += worker.terms;
        batches += worker.batches;
#pragma omp for schedule(static)
        for (int i = 0; i < static_cast<int>(blocks.size()); ++i)
        {
            const auto& b = blocks[i];
            const auto& dest = map[slot(b.offset)];
            for (int r = 0; r < b.rows; ++r)
            {
                for (int c = 0; c < b.cols; ++c)
                {
                    const auto index = dest.offset + r * dest.ld + c;
                    double sum = 0.0;
                    for (int j = 0; j < active; ++j) { sum += partial[j * span + index]; }
                    hr[b.offset + r * b.cols + c] += sum;
                    if (b.reverse != nnr) { hr[b.reverse + c * b.rows + r] += sum; }
                }
            }
        }
    }
    stats.kernels = kernels.ready;
    stats.terms = terms;
    stats.batches = batches;
    stats.span = span;
    return true;
}
} // namespace vl_panel
#endif

// Build directly in the destination layout, without writing a full
// [point][all orbitals] table and packing it a second time.
struct DirectPanel
{
    std::vector<PanelSupport> support;
    std::vector<Vec3d> coordinates;
    std::vector<double> transpose;

    void fill(const BigGrid& grid, PanelTile& tile, bool points)
    {
        static_assert(mixed::limit <= 128, "panel exceeds support capacity");
        const int images = grid.get_atoms_num();
        const int rows = tile.rows;
        support.assign(images, PanelSupport{});
        int start = 0;
        for (int i = 0; i < images; ++i)
        {
            const auto* atom = grid.get_atom(i);
            grid.set_atom_relative_coords(atom, coordinates);
            const double radius = atom->get_rcut();
            for (int m = 0; m < rows; ++m)
            {
                if (coordinates[m].norm() <= radius) { support[i].insert(m); }
            }
            const int width = atom->get_nw();
            double* dest = tile.orbitals.data() + start * rows;
            if (points)
            {
                transpose.resize(rows * width);
                atom->set_phi(coordinates, width, transpose.data());
                for (int u = 0; u < width; ++u)
                {
                    for (int m = 0; m < rows; ++m) { dest[u * rows + m] = transpose[m * width + u]; }
                }
            }
            else { atom->set_phi(coordinates, width, dest); }
            start += width;
        }
        const std::size_t half = std::size_t(images) * (images + 1) / 2;
        tile.density.reserve(half);
        tile.potential.reserve(half);
    }
};

bool scalar_tile(const std::shared_ptr<BigGrid>& grid, const ScalarBank& bank,
                 std::size_t nnr, PhiOperator& op, PanelTile& tile, bool panel, bool points,
                 DirectPanel* direct)
{
    // The first local tile may be empty. Keep its grid extent for dispatch.
    tile.rows = grid->get_mgrids_num();
    const int na = grid->get_atoms_num();
    if (!na) return true;
    tile.cols = grid->get_phi_len();
    grid->set_mgrids_local_idx(tile.index);
    tile.orbitals.resize(std::size_t(tile.rows) * tile.cols);
    if (direct) { direct->fill(*grid, tile, points); }
    else
    {
        op.set_bgrid(grid);
        op.set_phi(tile.orbitals.data());
    }
    tile.atoms.reserve(na);
    int start = 0;
    for (int outer = 0; outer < na; ++outer)
    {
        const int width = grid->get_atom(outer)->get_nw();
        tile.atoms.push_back({start, width});
        start += width;
        for (int inner = 0; inner < na; ++inner)
        {
            const int i = panel ? inner : outer;
            const int j = panel ? outer : inner;
            const auto* a = grid->get_atom(i);
            const int ia = a->get_iat();
            const auto* b = grid->get_atom(j);
            const int ib = b->get_iat();
            const auto image = a->get_R() - b->get_R();
            const bool upper = ia < ib || (ia == ib && forward_image(image));
            if (i > j && !upper) continue;
            int first = 0;
            int count = 0;
            if (direct) { direct->support[i].overlap(direct->support[j], first, count); }
            else
            {
                const auto span = op.pair_range(i, j);
                first = span.first;
                count = span.second - first + 1;
            }
            if (i != j && count <= 0) continue;
            const auto* block = bank.find_matrix(ia, ib, image);
            if (!block)
            {
                if (i == j) return false;
                continue;
            }
            const auto offset = static_cast<std::size_t>(block->get_pointer() - bank.get_wrapper());
            if (block->get_row_size() != a->get_nw() || block->get_col_size() != b->get_nw()
                || offset >= nnr || std::size_t(a->get_nw())*b->get_nw() > nnr-offset) return false;
            // Follow the native image ordering, not physical iat ordering, for D.
            if (i == j) tile.density.push_back({i, j, 0, tile.rows, offset});
            if (count <= 0) continue;
            const PanelPair pair{i, j, first, count, offset};
            if (i < j) tile.density.push_back(pair);
            if (upper) tile.potential.push_back(pair);
        }
    }
    if (panel && !direct)
    {
        std::vector<double> raw;
        raw.swap(tile.orbitals);
        if (points)
        {
            tile.orbitals.resize(raw.size());
            for (int m = 0; m < tile.rows; ++m)
            {
                for (int j = 0; j < tile.cols; ++j) { tile.orbitals[j * tile.rows + m] = raw[m * tile.cols + j]; }
            }
        }
        else { PauliPanel::pack(tile, raw.data()); }
    }
    return true;
}

void rho_tile(const PanelTile& t, const double* dm, double* work, double* rho)
{
    if (t.orbitals.empty()) return;
    const int ld = t.cols;
    const double* phi = t.orbitals.data();
    std::fill_n(work, t.orbitals.size(), 0.0);
    for (const auto& pair : t.density)
    {
        const auto& left = t.atoms[pair.left];
        const auto& right = t.atoms[pair.right];
        const int shift = pair.first * ld;
        if (pair.left == pair.right)
        {
            BlasConnector::symm_cm('L', 'U', left.width, t.rows, 1.0, dm + pair.offset, left.width,
                                   phi + left.start, ld, 1.0, work + left.start, ld);
        }
        else
        {
            BlasConnector::gemm('N', 'N', pair.rows, right.width, left.width, 2.0,
                                phi + shift + left.start, ld, dm + pair.offset, right.width,
                                1.0, work + shift + right.start, ld);
        }
    }
    for (int i = 0; i < t.rows; ++i)
    {
        rho[t.index[i]] += BlasConnector::dotc(ld, work + i * ld, 1, phi + i * ld, 1);
    }
}

void vl_tile(const PanelTile& t, const double* v, double dr3, double* work, double* partial)
{
    if (t.orbitals.empty()) return;
    const int ld = t.cols;
    const double* phi = t.orbitals.data();
    for (int i = 0; i < t.rows; ++i)
    {
        const double weight = v[t.index[i]] * dr3;
        for (int j = 0; j < ld; ++j) work[i * ld + j] = phi[i * ld + j] * weight;
    }
    for (const auto& pair : t.potential)
    {
        const auto& left = t.atoms[pair.left];
        const auto& right = t.atoms[pair.right];
        const int shift = pair.first * ld;
        BlasConnector::gemm('T', 'N', left.width, right.width, pair.rows, 1.0,
                            phi + shift + left.start, ld, work + shift + right.start, ld,
                            1.0, partial + pair.offset, right.width, base_device::AbacusDevice_t::CpuDevice);
    }
}

std::size_t max_tile(const std::vector<PanelTile>& tiles)
{
    std::size_t n = 0;
    for (const auto& t : tiles) n = std::max(n, t.orbitals.size());
    return n;
}
} // namespace

// Force uses the same untransposed product as density, but with its own
// directed DM and weighted force orbitals. A reverse window may not occur
// in the density triangle. The mixed table also handles those shapes.
void accumulate_force_window(const MaterialProducts& products, int width, int pitch, int rows,
                             const double* dm, const double* weighted_phi, double* result)
{
    if (!products.apply(false, width, pitch, rows, dm, weighted_phi, result))
    {
        const auto& table = mixed::kernels<false>();
        table.add<false>(width, pitch, rows, dm, weighted_phi, result);
    }
}

// Same lifetime as the existing spinor plan. A GintInfo has one immutable spin
// layout and one ijr_info_; both scalar banks are constructed by get_hr<double>().
const PauliGrid* GintInfo::scalar_grid(const HContainer<double>& bank)
{
    if ((nspin_ != 1 && nspin_ != 2) || gamma_only_ || use_gpu_ || exec_precision_ != GintPrecision::fp64
        || !bank.get_wrapper() || bank.is_gamma_only()) return nullptr;
    const char* mode = std::getenv("ABACUS_RT_GRID");
    if (!mode && ModuleBase::SpatialKernelScope::fixed()) { mode = "scalar"; }
    const bool automatic = automatic_scalar_ && !mode;
    if (!automatic && (nspin_ != 1 || !mode || (std::strcmp(mode, "scalar") != 0
        && std::strcmp(mode, "scalar13") != 0 && std::strcmp(mode, "scalar_mixed") != 0))) return nullptr;
    // Only unmodified, serial, spatial banks from this geometry are eligible.
    // The wrapper pointer can change, but the ordered layout cannot.
    if (!bank.get_nnr() || bank.get_ijr_info() != ijr_info_) return nullptr;
    if (!panels_) panels_ = PauliGrid::create_scalar(*this, bank, automatic);
    return panels_.get();
}

std::shared_ptr<const PauliGrid> PauliGrid::create_scalar(GintInfo& info, const Bank& bank, bool automatic)
{
    const auto start = std::chrono::steady_clock::now();
    const panel13::Shape* shape = nullptr;
    // For sparse spatial banks use the direct mixed-width packing path.
    // The crossover at eight dense equivalents is a tuning heuristic.
    const bool sparse = automatic && info.get_nspin() == 1
        && !ModuleBase::SpatialKernelScope::covers(bank.get_nnr(), info.get_lgd(), 8);
    if (!sparse && panel13::supported(info, bank, automatic))
    {
        const int rows = info.get_biggrids().front()->get_mgrids_num();
        shape = panel13::select(rows);
    }
    const bool panel = shape != nullptr;
    bool extended = false;
    const bool variable = !panel && mixed::supported(info, bank, extended, automatic);
    if (automatic && !panel && !variable) return {};
    std::shared_ptr<PauliGrid> plan;
    try
    {
        plan.reset(new PauliGrid(panel, variable));
        plan->extended_ = variable && extended;
        if (variable && !extended) { plan->points_ = point_table(info.get_biggrids().front()->get_mgrids_num()); }
        plan->size_ = bank.get_nnr();
        for (std::size_t p = 0; p < bank.size_atom_pairs(); ++p)
        {
            const auto& pair = bank.get_atom_pair(static_cast<int>(p));
            const int i = pair.get_atom_i();
            const int j = pair.get_atom_j();
            if (i > j) continue;
            for (int k = 0; k < static_cast<int>(pair.get_R_size()); ++k)
            {
                const auto image = pair.get_R_index(k);
                const auto at = static_cast<std::size_t>(pair.get_pointer(k) - bank.get_wrapper());
                std::size_t reverse = plan->size_;
                if (i == j && (image.x || image.y || image.z))
                {
                    const auto* opposite = pair.find_matrix(-image);
                    if (!opposite) return {};
                    if (!forward_image(image)) continue;
                    reverse = static_cast<std::size_t>(opposite->get_pointer() - bank.get_wrapper());
                }
                else if (panel && i == j)
                {
                    plan->diagonals_.push_back({at, panel13::w});
                }
                plan->blocks_.push_back({pair.get_row_size(), pair.get_col_size(), at, reverse});
            }
        }
        plan->tiles_.resize(info.get_bgrids_num());
    }
    catch (const std::bad_alloc&) { return {}; }
    const char* support = std::getenv("ABACUS_RT_SUPPORT");
    const bool direct = variable && (support ? std::strcmp(support, "direct") == 0 : automatic);
    int bad = 0;
#pragma omp parallel reduction(| : bad)
    {
        PhiOperator op;
        DirectPanel workspace;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < info.get_bgrids_num(); ++i)
        {
            try
            {
                const bool packed = panel || variable;
                if (!scalar_tile(info.get_biggrids()[i], bank, plan->size_, op, plan->tiles_[i], packed,
                                 plan->points_ != nullptr, direct ? &workspace : nullptr)) { bad = 1; }
            }
            catch (const std::bad_alloc&) { bad = 1; }
        }
    }
    if (bad || !max_tile(plan->tiles_)) return {};
    // Only upper image blocks need private accumulation. The intact
    // native offsets still identify both destinations at final scatter.
    // Every admitted block contains at least minimum_block AO pairs,
    // so integer division maps distinct starts to distinct slots.
    const char* compact = std::getenv("ABACUS_RT_GRID_COMPACT");
    if (variable && !plan->blocks_.empty()
        && (compact ? std::strcmp(compact, "on") == 0 : automatic))
    {
        try
        {
            std::vector<std::size_t> offsets(plan->size_ / mixed::minimum_block + 1);
            std::size_t span = 0;
            for (const auto& block : plan->blocks_)
            {
                offsets[block.offset / mixed::minimum_block] = span;
                span += block.rows * mixed::pitch(block.cols);
            }
            span = (span + 7) & ~std::size_t(7);
            if (span < PanelLayout::offset(plan->size_, plan->extended_))
            {
                plan->potential_offsets_.swap(offsets);
                plan->potential_span_ = span;
            }
        }
        catch (const std::bad_alloc&) { plan->potential_span_ = 0; }
    }
#ifdef ABACUS_GINT_XSMM
    const char* shapes = std::getenv("ABACUS_RT_GRID_SHAPES");
    const auto covered = [](int width) { return width == 7 || width == 13 || width == 27; };
    const bool generic = plan->extended_ && std::any_of(plan->blocks_.begin(), plan->blocks_.end(),
        [&](const Block& block) { return !covered(block.rows) || !covered(block.cols); });
    if (plan->extended_ && (shapes ? std::strcmp(shapes, "material") == 0 : automatic && generic))
    {
        try
        {
            auto products = std::make_shared<MaterialProducts>();
            for (const auto& tile : plan->tiles_)
            {
                for (bool potential : {false, true})
                {
                    for (const auto& pair : potential ? tile.potential : tile.density)
                    {
                        const int w = tile.atoms[pair.left].width;
                        const int ld = mixed::pitch(tile.atoms[pair.right].width);
                        products->include(potential, w, ld, pair.rows);
                    }
                }
            }
            plan->products_ = products;
        }
        catch (const std::bad_alloc&) { plan->products_.reset(); }
    }
#endif
    std::size_t values = 0;
    std::size_t bytes = 0;
    for (const auto& tile : plan->tiles_)
    {
        values += tile.orbitals.size();
        bytes += tile.orbitals.capacity()*sizeof(double) + tile.index.capacity()*sizeof(int)
                 + tile.atoms.capacity()*sizeof(PanelAtom)
                 + (tile.density.capacity()+tile.potential.capacity())*sizeof(PanelPair);
        plan->density_pairs_ += tile.density.size();
        plan->potential_pairs_ += tile.potential.size();
    }
    const int rho_jit = plan->points_ ? plan->points_->density_count : panel ? shape->rho_jit : variable ? mixed::kernels<false>().count() : 0;
    const int vl_jit = plan->points_ ? plan->points_->potential_count : panel ? shape->vl_jit : variable ? mixed::kernels<true>().count() : 0;
    const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::ostringstream line;
    line << "RT_GRID_PLAN mode=" << (panel ? "scalar13" : variable ? "scalar_mixed" : "scalar")
         << " extended=" << plan->extended_ << " points=" << (plan->points_ != nullptr) << " blocks=" << plan->tiles_.size() << " orbitals=" << values
         << " rho_jit_shapes=" << rho_jit << " vl_jit_shapes=" << vl_jit
         << " nnr=" << plan->size_ << " payload_bytes=" << bytes << " rho_pairs=" << plan->density_pairs_
         << " vl_pairs=" << plan->potential_pairs_ << " build_s=" << elapsed
         << " direct=" << direct << " mesh_rows=" << plan->tiles_.front().rows << '\n';
    std::cout << line.str();
    return plan;
}

bool PauliGrid::scalar_density(const Bank& dm, double* rho, const unsigned char* selected) const
{
    if (dm.get_nnr() != size_) return false;
    const auto* shape = jit_ ? panel13::select(tiles_.front().rows) : nullptr;
    const auto stride = shape ? std::size_t(panel13::ld * shape->points)
                             : variable_ ? std::size_t(mixed::widest * tiles_.front().rows) : max_tile(tiles_);
    const int workers = teamsize();
    std::unique_ptr<double[]> scratch(new (std::nothrow) double[stride * workers + 15]);
    if (!scratch) return false;
    std::unique_ptr<double[]> packed;
    if (jit_ || variable_)
    {
        const auto count = variable_ ? PanelLayout::offset(size_, extended_) : (size_/panel13::w)*panel13::ld;
        packed.reset(new (std::nothrow) double[count + 15]);
        if (!packed) return false;
    }
    double* const aligned_dm = packed ? PanelLayout::start(packed.get()) : nullptr;
    ModuleBase::timer::start("PauliGrid","scalar_density");
    auto* response = variable_ ? PanelResponse::active() : nullptr;
    if (response && response->geometry != this) { response = nullptr; }
    const bool delta = response && response->predict;
    const bool sampled = delta && response->sampled;
    if (response)
    {
        const auto extent = std::size_t(tiles_.front().rows) * tiles_.size();
        if (delta) { response->density.difference(dm.get_wrapper(), response->work); }
        else { response->density.capture(dm.get_wrapper(), size_, rho, extent); }
    }
    if (sampled && response->narrow())
    {
        const auto& ops = mixed::kernels<false, float>();
        const bool full = response->mesh.refreshing();
        const auto width = full ? max_tile(tiles_) : 0;
        std::unique_ptr<float[]> phi(full ? new float[workers * width] : nullptr);
        std::unique_ptr<float[]> matrix(new float[PanelLayout::offset(size_, extended_) + 15]);
        mixed::pack(dm, PanelLayout::start(matrix.get()), workers, false, response->work.data(), extended_);
        if (full) { std::copy_n(dm.get_wrapper(), size_, response->density.input.begin()); }
#pragma omp parallel num_threads(workers)
        {
            mixed::ResidualPanel worker;
            float* scratch_tile = full ? phi.get() + width * worker_id() : nullptr;
#pragma omp for schedule(dynamic)
            for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
            {
                const auto& t = response->trial_tile(tiles_[i], i);
                if (t.atoms.empty()) { continue; }
                if (full) { worker.convert(t, points_ != nullptr, scratch_tile); }
                const float* columns = full ? scratch_tile : response->sampled_orbitals[i].data();
                worker.deposit(t, columns, PanelLayout::start(matrix.get()), rho, ops, extended_);
            }
        }
        ++response->density_calls;
        ModuleBase::timer::end("PauliGrid","scalar_density");
        return true;
    }
    if (variable_)
    {
        mixed::pack(dm, aligned_dm, workers, !sampled && points_ != nullptr, delta ? response->work.data() : nullptr, extended_);
    }
    else if (jit_)
    {
        const int w = panel13::w;
        const int ld = panel13::ld;
        const double* src = dm.get_wrapper();
        const auto nrows = static_cast<int>(size_/w);
#pragma omp parallel for schedule(static) num_threads(workers)
        for (int i = 0; i < nrows; ++i)
        {
            double* dst = aligned_dm + i*ld;
            for (int j = 0; j < w; ++j) dst[j] = 2.0*src[i*w+j];
            std::fill_n(dst+w,ld-w,0.0);
        }
        // SYMM('L','U') reads the row-major lower half for the complete
        // self block at R=0. Repeated images with R!=0 keep their factor two.
        for (const auto& d : diagonals_)
        {
            double* dst = aligned_dm + (d.offset/w)*ld;
            for (int i = 0; i < w; ++i)
            {
                for (int j = 0; j <= i; ++j)
                {
                    const double value = src[d.offset+i*w+j];
                    dst[i*ld+j] = value;
                    dst[j*ld+i] = value;
                }
            }
        }
    }
    if (selected && variable_ && !points_ && !response)
    {
        // The mask is shared read-only. Never look up the calling
        // thread's field or trial scope from a worker.
#pragma omp parallel num_threads(workers) firstprivate(selected)
        {
            double* work = PanelLayout::start(scratch.get()) + stride * worker_id();
            std::size_t hits = 0;
#pragma omp for schedule(dynamic)
            for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
            {
                PanelTile compact;
                const PanelTile* tile = &tiles_[i];
                try
                {
                    compact_panel(*tile, compact, false, [selected](int k) { return selected[k] != 0; });
                    tile = &compact;
                }
                catch (const std::bad_alloc&)
                {
                    // Full rows include every requested sample.
                }
                mixed::density(*tile, aligned_dm, work, rho, nullptr, nullptr, extended_, products_.get(), hits);
            }
        }
        ModuleBase::timer::end("PauliGrid","scalar_density");
        return true;
    }
    const char* option = std::getenv("ABACUS_RT_RHO");
    const bool requested = !delta && !extended_ && !points_ && (jit_ || variable_) && option && std::strcmp(option, "cluster") == 0;
    // Use temporary strips only for the full spatial density. The mesh
    // and orbital storage used by the potential and the force stay intact.
    std::size_t strip_size = 0;
    std::unique_ptr<double[]> strips;
#if defined(__AVX512F__)
    if (!option && variable_ && !points_ && !extended_ && !delta && tiles_.front().rows == 64)
    {
        strip_size = max_tile(tiles_) / 4;
        strips.reset(new (std::nothrow) double[strip_size * workers + 15]);
    }
#endif
    RhoCluster table;
    if (requested)
    {
        const int rows = tiles_.front().rows;
        table.bind(rows, variable_);
    }
    std::size_t reductions = 0;
    std::size_t terms = 0;
    std::size_t hits = 0;
#pragma omp parallel num_threads(workers) reduction(+ : reductions, terms, hits)
    {
        // Dispatch is serial. Workers own both their scratch and their counters.
        double* const strip = strips ? PanelLayout::start(strips.get()) + strip_size * worker_id() : nullptr;
        RhoCluster local = table;
        RhoCluster* cluster = local.ready ? &local : nullptr;
        double* work = PanelLayout::start(scratch.get()) + stride * worker_id();
#pragma omp for schedule(dynamic)
        for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
        {
            if (strip && panel_density_13(tiles_[i], aligned_dm, strip, rho))
            {
                ++terms;
                continue;
            }
            if (jit_) shape->density(tiles_[i], aligned_dm, work, rho, cluster);
            else if (sampled) mixed::density(response->compact[i], aligned_dm, work, rho, nullptr, nullptr,
                                              extended_, nullptr, hits);
            else if (points_) mixed::point_density(tiles_[i], aligned_dm, work, rho, *points_,
                                                  delta ? response->mask(i) : nullptr);
            else if (variable_) mixed::density(tiles_[i], aligned_dm, work, rho, cluster,
                                             delta ? response->mask(i) : nullptr, extended_, products_.get(), hits);
            else rho_tile(tiles_[i], dm.get_wrapper(), work, rho);
        }
        reductions += local.reductions;
        terms += local.terms;
    }
    if (products_ && std::getenv("ABACUS_RT_GRID_TRACE"))
    {
        std::printf("RT_MATERIAL_JIT density=%zu pairs=%zu\n", hits, density_pairs_);
    }
    if (strips && std::getenv("ABACUS_RT_GRID_TRACE"))
    {
        std::printf("RT_RHO_STRIPS tiles=%zu scratch_per_worker=%zu\n", terms, strip_size * sizeof(double));
    }
    if (requested)
    {
        std::ostringstream line;
        line << "RT_RHO_CLUSTER mesh_rows=" << tiles_.front().rows << " kernels=" << table.ready
             << " pairs=" << density_pairs_ << " clustered=" << terms << " batches=" << reductions
             << " calls=" << density_pairs_ - terms + reductions << '\n';
        std::cout << line.str();
    }
    if (response)
    {
        if (delta && !sampled) { response->density.add(rho); }
        else if (!delta) { response->density.finish(rho); }
        ++response->density_calls;
    }
    ModuleBase::timer::end("PauliGrid","scalar_density");
    return true;
}

bool PauliGrid::scalar_potential(const double* vl, double dr3, Bank& hr) const
{
    if (hr.get_nnr() != size_) return false;
    ModuleBase::timer::start("PauliGrid", "scalar_potential");
    struct FinishPotential
    {
        ~FinishPotential() { ModuleBase::timer::end("PauliGrid", "scalar_potential"); }
    } finish;
#ifdef ABACUS_GINT_XSMM
    const char* option = std::getenv("ABACUS_RT_VL");
    if (!extended_ && !points_ && (jit_ || variable_) && option && std::strcmp(option, "panel") == 0)
    {
        vl_panel::Stats stats;
        bool done = false;
        try
        {
            done = vl_panel::run(tiles_, blocks_, size_, vl, dr3, hr.get_wrapper(), variable_, stats);
        }
        catch (const std::bad_alloc&) { done = false; }
        if (done)
        {
            // The compact result is now committed. No fallback after this point.
            const auto calls = potential_pairs_ - stats.terms + stats.batches;
            std::ostringstream line;
            line << "RT_VL_PANEL rows=" << tiles_.front().rows << " kernels=" << stats.kernels
                 << " pairs=" << potential_pairs_ << " clustered=" << stats.terms
                 << " batches=" << stats.batches << " calls=" << calls
                 << " private_elements=" << stats.span << '\n';
            std::cout << line.str();
            return true;
        }
    }
#endif
    const auto* shape = jit_ ? panel13::select(tiles_.front().rows) : nullptr;
    const auto stride = shape ? std::size_t(panel13::ld * shape->points)
                             : variable_ ? std::size_t(mixed::widest * tiles_.front().rows) : max_tile(tiles_);
    const int workers = teamsize();
    std::unique_ptr<double[]> scratch(new (std::nothrow) double[stride * workers + 15]);
    // Sampled or differential trials retain their original response layout.
    const auto* offsets = potential_span_ && !PanelResponse::active() ? potential_offsets_.data() : nullptr;
    const auto span = offsets ? potential_span_ : jit_ ? (size_/panel13::w)*panel13::ld
                          : variable_ ? PanelLayout::offset(size_, extended_) : size_;
    std::unique_ptr<double[]> partial(new (std::nothrow) double[span * workers + 15]);
    if (!scratch || !partial) return false;
    auto* response = variable_ ? PanelResponse::active() : nullptr;
    if (response && response->sampled && !response->mapped) { response = nullptr; }
    if (response && response->predict && response->geometry != this) { response = nullptr; }
    const bool delta = response && response->predict;
    const bool sampled = delta && response->sampled;
    if (response)
    {
        if (delta && !sampled)
        {
            response->potential.difference(vl, response->work);
            vl = response->work.data();
        }
        else if (!delta)
        {
            if (response->geometry != this)
            {
                mixed::prepare_masks(tiles_, *response, points_ != nullptr);
                response->geometry = this;
            }
            const auto extent = std::size_t(tiles_.front().rows) * tiles_.size();
            response->potential.capture(vl, extent, hr.get_wrapper(), size_);
        }
    }
    const bool narrow = sampled && response->narrow();
    const bool full = narrow && response->mesh.refreshing();
    const auto width = full ? max_tile(tiles_) : 0;
    const auto* ops = narrow ? &mixed::kernels<true, float>() : nullptr;
    std::unique_ptr<float[]> phi(full ? new float[width * workers] : nullptr);
    std::unique_ptr<float[]> contributions(narrow ? new float[span*workers + 15] : nullptr);
    double* const totals = PanelLayout::start(partial.get());
    float* const increments = narrow ? PanelLayout::start(contributions.get()) : nullptr;
    std::size_t hits = 0;
#pragma omp parallel num_threads(workers) reduction(+ : hits)
    {
        mixed::ResidualPanel worker;
        const int me = worker_id();
        int active = 1;
#ifdef _OPENMP
        active = omp_get_num_threads();
#endif
        double* out = totals + me * span;
        float* change = narrow ? increments + me*span : nullptr;
        if (narrow) { std::fill_n(change, span, 0.f); }
        else { std::fill_n(out, span, 0.0); }
#pragma omp for schedule(dynamic)
        for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
        {
            double* work = PanelLayout::start(scratch.get()) + me * stride;
            if (narrow)
            {
                const auto& t = response->trial_tile(tiles_[i], i);
                if (t.atoms.empty()) { continue; }
                float* scratch_tile = full ? phi.get() + me * width : nullptr;
                if (full) { worker.convert(t, points_ != nullptr, scratch_tile); }
                const float* columns = full ? scratch_tile : response->sampled_orbitals[i].data();
                worker.project(t, columns, vl, dr3, change, *ops, extended_);
            }
            else if (jit_) shape->potential(tiles_[i], vl, dr3, work, out);
            else if (sampled) mixed::potential(response->compact[i], vl, dr3, work, out, nullptr, nullptr,
                                                extended_, nullptr, hits, nullptr);
            else if (variable_) mixed::potential(tiles_[i], vl, dr3, work, out, points_,
                                                delta ? response->mask(i) : nullptr, extended_, products_.get(), hits, offsets);
            else vl_tile(tiles_[i], vl, dr3, work, out);
        }
        // Only contributors from this live team have been initialized.
#pragma omp for schedule(static)
        for (int i = 0; i < static_cast<int>(blocks_.size()); ++i)
        {
            const auto& b = blocks_[i];
            for (int r = 0; r < b.rows; ++r)
            {
                for (int c = 0; c < b.cols; ++c)
                {
                    const auto k = b.offset + r * b.cols + c;
                    double sum = 0.0;
                    const auto index = offsets ? offsets[b.offset / mixed::minimum_block] + r * mixed::pitch(b.cols) + c
                                     : jit_ ? ((b.offset/panel13::w)+r)*panel13::ld+c
                                     : variable_ ? PanelLayout::offset(b.offset, extended_) + r * mixed::pitch(b.cols) + c : k;
                    for (int t = 0; t < active; ++t)
                    {
                        sum += narrow ? increments[t*span+index] : totals[t*span+index];
                    }
                    if (full)
                    {
                        response->potential.output[k] += sum;
                        sum = response->potential.output[k];
                        if (b.reverse != size_) { response->potential.output[b.reverse+c*b.rows+r] = sum; }
                    }
                    hr.get_wrapper()[k] += sum;
                    if (b.reverse != size_) hr.get_wrapper()[b.reverse + c*b.rows + r] += sum;
                }
            }
        }
    }
    if (extended_ && std::getenv("ABACUS_RT_GRID_TRACE"))
    {
        std::printf("RT_MATERIAL_JIT potential=%zu pairs=%zu private_bytes=%zu compact=%d\n",
                    hits, potential_pairs_, span * workers * sizeof(double), int(offsets != nullptr));
    }
    if (response)
    {
        if (delta && !full) { response->potential.add(hr.get_wrapper()); }
        if (!delta) { response->potential.finish(hr.get_wrapper()); }
        ++response->potential_calls;
    }
    return true;
}
} // namespace ModuleGint
