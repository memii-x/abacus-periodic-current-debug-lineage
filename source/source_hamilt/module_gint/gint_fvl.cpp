#include "source_base/global_function.h"
#include "gint_fvl.h"
#include "gint_common.h"
#include "phi_operator.h"
#include "pauli_grid.h"
#include "panel_support.h"
#include "source_base/module_external/blas_connector.h"
#ifdef ABACUS_GINT_XSMM
#include <libxsmm.h>
#endif
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>

namespace ModuleGint
{

namespace
{
// The force needs both directed matrix blocks, not twice the rho triangle.
// Use the actual reverse entry even if the density is not exactly symmetric.
void fill_block(const PanelAtom& from, const PanelAtom& to, const double* source,
                const int ld, double* dense)
{
    for (int i = 0; i < from.width; ++i)
    {
        double* row = dense + std::size_t(from.start + i) * ld + to.start;
        std::copy_n(source + i * to.width, to.width, row);
    }
}

bool shell_mode(const char* mode)
{
    return mode && (std::strcmp(mode, "shell") == 0 || std::strcmp(mode, "shell_check") == 0);
}


namespace window
{
constexpr int max_rows = 125;

const char* request(const GintInfo& info)
{
    const char* mode = std::getenv("ABACUS_RT_FVL");
    return !mode && info.automatic_scalar() ? "window" : mode;
}

bool selected(const char* mode)
{
    return mode && (std::strcmp(mode, "window") == 0 || std::strcmp(mode, "window_check") == 0);
}

int pitch(int width)
{
    return PanelLayout::pitch(width);
}

struct Products
{
    const MaterialProducts* material = nullptr;
#ifdef ABACUS_GINT_XSMM
    libxsmm_gemmfunction kernel[2][2][max_rows + 1] = {};
#endif
    void prepare(int rows, bool mixed)
    {
#ifdef ABACUS_GINT_XSMM
        // Same shapes as the scalar density kernels, usually already JITed.
        for (int i = 0; i <= int(mixed); ++i)
        {
            const int w = i == 0 ? 13 : 27;
            for (int j = 0; j <= int(mixed); ++j)
            {
                const int ld = j == 0 ? 16 : 32;
                for (int n = 1; n <= rows; ++n)
                {
                    const auto shape = libxsmm_create_gemm_shape(ld, n, w, ld, w, ld,
                        LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64, LIBXSMM_DATATYPE_F64);
                    kernel[i][j][n] = libxsmm_dispatch_gemm(shape, LIBXSMM_GEMM_FLAG_NONE, LIBXSMM_GEMM_PREFETCH_NONE);
                }
            }
        }
#else
        (void)rows;
        (void)mixed;
#endif
    }

    void add(int w, int ld, int n, const double* dm, const double* phi, double* y) const
    {
        if (material)
        {
            accumulate_force_window(*material, w, ld, n, dm, phi, y);
            return;
        }
#ifdef ABACUS_GINT_XSMM
        const auto multiply = (w == 13 || w == 27) && (ld == 16 || ld == 32)
            ? kernel[w == 27][ld == 32][n] : nullptr;
        if (multiply)
        {
            libxsmm_gemm_param args{};
            args.a.primary = const_cast<double*>(dm);
            args.b.primary = const_cast<double*>(phi);
            args.c.primary = y;
            multiply(&args);
            return;
        }
#endif
        BlasConnector::gemm_cm('N', 'N', ld, n, w, 1.0, dm, ld, phi, w, 1.0, y, ld);
    }
};

struct Worker
{
    using Clock = std::chrono::steady_clock;
    bool trace = false;
    double orbitals = 0.0;
    double contraction = 0.0;
    std::vector<SpdGradient> gradients;
    std::vector<const PanelPair*> links;
    std::vector<Vec3d> coords;
    std::vector<double> work;

    void contract(const PanelTile& tile, const BigGrid& grid, const Products& ops, const PointProducts* points,
                  bool compact,
                  const double* dm, bool extended,
                  const std::vector<std::size_t>& opposite, const double* vl, double dr3, double* result)
    {
        if (tile.orbitals.empty()) { return; }
        const auto start = trace ? Clock::now() : Clock::time_point();
        const int atoms = grid.get_atoms_num();
        const int rows = tile.rows;
        const std::size_t area = tile.orbitals.size();
        for (int i = 0; compact && i < atoms; ++i)
        {
            compact = tile.atoms[i].width == 13 && grid.get_atom(i)->has_spd_force_shells();
        }
        if (compact && gradients.size() < std::size_t(atoms) * rows)
        {
            gradients.resize(std::size_t(atoms) * rows);
        }
        const std::size_t needed = (compact ? 1 : 4) * area + rows * (points ? 64 : 40) + 15;
        if (work.size() < needed) { work.resize(needed); }
        double* phi = work.data();
        double* dx = compact ? nullptr : phi + area;
        double* dy = compact ? nullptr : dx + area;
        double* dz = compact ? nullptr : dy + area;
        double* y = PanelLayout::start(compact ? phi + area : dz + area);
        double weight[max_rows];
        for (int m = 0; m < rows; ++m) { weight[m] = vl[tile.index[m]] * dr3; }

        // Force uses its own radial interpolation. Store [image][mesh][AO]
        // so each input to the small GEMM and each derivative is contiguous.
        for (int i = 0; i < atoms; ++i)
        {
            const auto* image = grid.get_atom(i);
            const auto& a = tile.atoms[i];
            const std::size_t offset = std::size_t(a.start) * rows;
            grid.set_atom_relative_coords(image, coords);
            if (compact)
            {
                image->set_spd_force(coords, weight, phi + offset, gradients.data() + i * rows);
                continue;
            }
            double* values = points ? y + rows * 32 : phi + offset;
            image->set_phi_dphi_shells(coords, a.width, values, dx + offset, dy + offset, dz + offset);
            if (points)
            {
                for (int m = 0; m < rows; ++m)
                {
                    for (int u = 0; u < a.width; ++u)
                    {
                        phi[offset + u * rows + m] = values[m * a.width + u] * weight[m];
                    }
                }
                continue;
            }
            for (int m = 0; m < rows; ++m)
            {
                double* row = phi + offset + m * a.width;
                for (int u = 0; u < a.width; ++u) { row[u] *= weight[m]; }
            }
        }

        const auto built = trace ? Clock::now() : Clock::time_point();
        // The first/last nonzero mesh rows are shared by both directions.
        // The actual reverse matrix is independent, including periodic images.
        links.assign(std::size_t(atoms) * atoms, nullptr);
        for (const auto& pair : tile.density)
        {
            links[pair.right * atoms + pair.left] = &pair;
            links[pair.left * atoms + pair.right] = &pair;
        }
        for (int j = 0; j < atoms; ++j)
        {
            const auto& b = tile.atoms[j];
            const int ld = pitch(b.width);
            std::fill_n(y, rows * ld, 0.0);
            for (int i = 0; i < atoms; ++i)
            {
                const auto* pair = links[j * atoms + i];
                if (!pair) { continue; }
                const auto& a = tile.atoms[i];
                const auto index = pair->left == i ? pair->offset : opposite[pair->offset];
                const double* d = dm + PanelLayout::offset(index, extended);
                if (points)
                {
                    accumulate_points(*points, a.width, b.width, *pair, phi + std::size_t(a.start) * rows, d, y);
                    continue;
                }
                const double* x = phi + std::size_t(a.start) * rows + pair->first * a.width;
                double* target = y + pair->first * ld;
                ops.add(a.width, ld, pair->rows, d, x, target);
            }
            double x = 0.0;
            double ysum = 0.0;
            double z = 0.0;
            for (int m = 0; m < rows; ++m)
            {
                if (compact)
                {
                    gradients[j * rows + m].add(y + m * ld, x, ysum, z);
                    continue;
                }
                const std::size_t start = std::size_t(b.start) * rows + m * b.width;
                for (int u = 0; u < b.width; ++u)
                {
                    const double product = points ? y[u * rows + m] : y[m * ld + u];
                    x += product * dx[start + u];
                    ysum += product * dy[start + u];
                    z += product * dz[start + u];
                }
            }
            const int at = 3 * grid.get_atom(j)->get_iat();
            result[at] += 2.0 * x;
            result[at + 1] += 2.0 * ysum;
            result[at + 2] += 2.0 * z;
        }
        if (trace)
        {
            orbitals += std::chrono::duration<double>(built - start).count();
            contraction += std::chrono::duration<double>(Clock::now() - built).count();
        }
    }
};
} // namespace window

void force_tile(const PanelTile& tile, const BigGrid& grid, const double* dm, const bool by_shell,
                const std::vector<std::size_t>& opposite, const double* vl, const double dr3,
                std::vector<Vec3d>& coords, std::vector<double>& scratch, double* result)
{
    if (tile.orbitals.empty()) { return; }
    const int ld = tile.cols;
    const std::size_t area = tile.orbitals.size();
    const std::size_t square = std::size_t(ld) * ld;
    const std::size_t needed = 5 * area + square;
    if (scratch.size() < needed) { scratch.resize(needed); }
    double* phi = scratch.data();
    double* dx = phi + area;
    double* dy = dx + area;
    double* dz = dy + area;
    double* product = dz + area;
    double* dense = product + area;

    // The scalar panel contains set_phi values. The native force can use
    // different radial interpolation. Reuse only geometry and pair support.
    for (int i = 0; i < grid.get_atoms_num(); ++i)
    {
        const auto* atom = grid.get_atom(i);
        const int at = tile.atoms[i].start;
        grid.set_atom_relative_coords(atom, coords);
        if (by_shell)
        {
            atom->set_phi_dphi_shells(coords, ld, phi + at, dx + at, dy + at, dz + at);
        }
        else
        {
            atom->set_phi_dphi(coords, ld, phi + at, dx + at, dy + at, dz + at);
        }
    }
    for (int row = 0; row < tile.rows; ++row)
    {
        const double weight = vl[tile.index[row]] * dr3;
        for (int j = 0; j < ld; ++j) { phi[row * ld + j] *= weight; }
    }
    std::fill_n(dense, square, 0.0);
    for (const auto& pair : tile.density)
    {
        const auto& a = tile.atoms[pair.left];
        const auto& b = tile.atoms[pair.right];
        fill_block(a, b, dm + pair.offset, ld, dense);
        if (pair.left != pair.right)
        {
            fill_block(b, a, dm + opposite[pair.offset], ld, dense);
        }
    }
    // Outside a pair's row window either phi_i or grad(phi_j) vanishes.
    // Multiplying the full tile leaves its contracted force unchanged.
    BlasConnector::gemm('N', 'N', tile.rows, ld, ld, 1.0, phi, ld, dense, ld, 0.0, product, ld);
    for (int i = 0; i < grid.get_atoms_num(); ++i)
    {
        const auto& a = tile.atoms[i];
        const int at = 3 * grid.get_atom(i)->get_iat();
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        for (int row = 0; row < tile.rows; ++row)
        {
            for (int j = 0; j < a.width; ++j)
            {
                const int p = row * ld + a.start + j;
                x += product[p] * dx[p];
                y += product[p] * dy[p];
                z += product[p] * dz[p];
            }
        }
        result[at] += 2.0 * x;
        result[at + 1] += 2.0 * y;
        result[at + 2] += 2.0 * z;
    }
}
} // namespace

bool PauliGrid::scalar_force(GintInfo& info, const Bank& dm, const double* vl, double dr3,
                             ModuleBase::matrix& force) const
{
    const int nt = info.get_bgrids_num();
    const int stride = 3 * info.get_nat();
    if (tiles_.size() != std::size_t(nt) || dm.get_nnr() != size_
        || force.nr != info.get_nat() || force.nc != 3) { return false; }

    const char* mode = window::request(info);
    const bool by_window = window::selected(mode);
    const char* probe = std::getenv("ABACUS_RT_FORCE_TRACE");
    const bool trace = by_window && probe && std::strcmp(probe, "1") == 0;
    const auto start = std::chrono::steady_clock::now();
    if (by_window && !jit_ && !variable_) { return false; }
    std::vector<double> packed;
    std::vector<std::size_t> opposite;
    std::vector<double> partial;
    try
    {
        if (by_window) { packed.resize(PanelLayout::offset(size_, extended_) + 15); }
        opposite.resize(size_);
        partial.resize(std::size_t(nt) * stride);
    }
    catch (const std::exception&) { return false; }
    for (int p = 0; p < dm.size_atom_pairs(); ++p)
    {
        const auto& pair = dm.get_atom_pair(p);
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto r = -pair.get_R_index(ir);
            const auto* back = dm.find_matrix(pair.get_atom_j(), pair.get_atom_i(), r);
            if (!back || back->get_row_size() != pair.get_col_size()
                || back->get_col_size() != pair.get_row_size()) { return false; }
            const auto index = pair.get_pointer(ir) - dm.get_wrapper();
            opposite[index] = back->get_pointer() - dm.get_wrapper();
            if (by_window)
            {
                // Never symmetrize a diagonal block or double an off-diagonal.
                const int width = pair.get_col_size();
                const int ld = window::pitch(width);
                const double* src = pair.get_pointer(ir);
                double* dst = PanelLayout::start(packed.data()) + PanelLayout::offset(index, extended_);
                for (int row = 0; row < pair.get_row_size(); ++row)
                {
                    if (points_)
                    {
                        for (int col = 0; col < width; ++col)
                        {
                            dst[col * pair.get_row_size() + row] = src[row * width + col];
                        }
                    }
                    else { std::copy_n(src + row * width, width, dst + row * ld); }
                }
            }
        }
    }
    window::Products ops;
    if (by_window && nt > 0)
    {
        const int rows = tiles_.front().rows;
        if (rows < 1 || rows > window::max_rows) { return false; }
        ops.material = products_.get();
        if (!points_ && !ops.material) { ops.prepare(rows, variable_); }
    }
    const bool by_shell = shell_mode(mode);
    // Explicit derivative overrides retain their original implementation.
    const bool compact = !points_ && info.automatic_scalar() && !std::getenv("ABACUS_RT_DPHI");
    int failed = 0;
    double orbital_seconds = 0.0;
    double product_seconds = 0.0;
    int workers = 0;
    const auto packed_at = std::chrono::steady_clock::now();
#pragma omp parallel reduction(|:failed) reduction(+:orbital_seconds,product_seconds,workers)
    {
        window::Worker worker;
        worker.trace = trace;
        std::vector<Vec3d> coords;
        std::vector<double> scratch;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < nt; ++i)
        {
            if (failed) { continue; }
            double* result = partial.data() + std::size_t(i) * stride;
            try
            {
                const auto& grid = *info.get_biggrids()[i];
                if (by_window)
                {
                    worker.contract(tiles_[i], grid, ops, points_, compact, PanelLayout::start(packed.data()),
                                    extended_, opposite, vl, dr3, result);
                }
                else
                {
                    force_tile(tiles_[i], grid, dm.get_wrapper(), by_shell, opposite, vl, dr3, coords, scratch, result);
                }
            }
            catch (const std::exception&) { failed = 1; }
        }
        orbital_seconds += worker.orbitals;
        product_seconds += worker.contraction;
        ++workers;
    }
    if (trace)
    {
        std::ostringstream line;
        line << "RT_FVL_SPLIT threads=" << workers
             << " pack=" << std::chrono::duration<double>(packed_at - start).count()
             << " orbitals_mean=" << orbital_seconds / workers
             << " product_mean=" << product_seconds / workers << '\n';
        std::cout << line.str();
    }
    if (failed) { return false; }
    // Commit only after the entire local force completed. A failed plan can
    // always fall back to the original path without double accumulation.
    for (int j = 0; j < stride; ++j)
    {
        double sum = 0.0;
        for (int i = 0; i < nt; ++i) { sum += partial[std::size_t(i) * stride + j]; }
        force.c[j] += sum;
    }
    return true;
}

void Gint_fvl::cal_gint()
{
    ModuleBase::TITLE("Gint", "cal_gint_fvl");
    ModuleBase::timer::start("Gint", "cal_gint_fvl");
    init_dm_gint_();
    dm_2d_to_gint(*gint_info_, dm_vec_, dm_gint_vec_);
    const char* mode = window::request(*gint_info_);
    const bool check = mode && (std::strcmp(mode, "check") == 0 || std::strcmp(mode, "shell_check") == 0
                                || std::strcmp(mode, "window_check") == 0);
    const bool dense = mode && (std::strcmp(mode, "dense") == 0 || shell_mode(mode) || window::selected(mode));
    const PauliGrid* plan = nullptr;
    if ((check || dense) && nspin_ == 1 && isforce_ && !isstress_)
    {
        plan = gint_info_->scalar_grid(dm_gint_vec_[0]);
    }
    if (plan)
    {
        using Clock = std::chrono::steady_clock;
        ModuleBase::matrix candidate(*fvl_);
        const auto start = Clock::now();
        const bool ready = plan->scalar_force(*gint_info_, dm_gint_vec_[0], vr_eff_[0], dr3_, candidate);
        const auto end = Clock::now();
        if (!ready || check) { cal_fvl_svl_(); }
        else
        {
            const int elements = candidate.nr * candidate.nc;
            std::copy_n(candidate.c, elements, fvl_->c);
        }
        std::ostringstream row;
        row << "RT_FVL mode=" << mode << " active=" << ready
            << " dense_local=" << std::chrono::duration<double>(end - start).count();
        if (check && ready)
        {
            const auto done = Clock::now();
            double maximum = 0.0;
            for (int j = 0; j < candidate.nr * candidate.nc; ++j)
            {
                const double delta = std::abs(candidate.c[j] - fvl_->c[j]);
                if (!std::isfinite(delta)) { maximum = std::numeric_limits<double>::infinity(); }
                else { maximum = std::max(maximum, delta); }
            }
            row << " native_local=" << std::chrono::duration<double>(done - end).count()
                << " max_abs_local=" << maximum;
        }
        row << '\n';
        std::cout << row.str();
    }
    else { cal_fvl_svl_(); }
    ModuleBase::timer::end("Gint", "cal_gint_fvl");
}

void Gint_fvl::init_dm_gint_()
{
    dm_gint_vec_.resize(nspin_);
    for (int is = 0; is < nspin_; is++)
    {
        dm_gint_vec_[is] = gint_info_->get_hr<double>();
    }
}

void Gint_fvl::cal_fvl_svl_()
{
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<double> phi;
        std::vector<double> phi_vldr3;
        std::vector<double> phi_vldr3_dm;
        std::vector<double> dphi_x;
        std::vector<double> dphi_y;
        std::vector<double> dphi_z;
        ModuleBase::matrix* fvl_thread = nullptr;
        ModuleBase::matrix* svl_thread = nullptr;
        if(isforce_)
        {
            fvl_thread = new ModuleBase::matrix(*fvl_);
            fvl_thread->zero_out();
        }
        if(isstress_)
        {
            svl_thread = new ModuleBase::matrix(*svl_);
            svl_thread->zero_out();
        }
#pragma omp for schedule(dynamic)
        for (int i = 0; i < gint_info_->get_bgrids_num(); i++)
        {
            const auto& biggrid = gint_info_->get_biggrids()[i];
            if(biggrid->get_atoms().size() == 0)
            {
                continue;
            }
            phi_op.set_bgrid(biggrid);
            const int phi_len = phi_op.get_rows() * phi_op.get_cols();
            phi.resize(phi_len);
            phi_vldr3.resize(phi_len);
            phi_vldr3_dm.resize(phi_len);
            dphi_x.resize(phi_len);
            dphi_y.resize(phi_len);
            dphi_z.resize(phi_len);
            phi_op.set_phi_dphi(phi.data(), dphi_x.data(), dphi_y.data(), dphi_z.data());
            for (int is = 0; is < nspin_; is++)
            {
                phi_op.phi_mul_vldr3(vr_eff_[is], dr3_, phi.data(), phi_vldr3.data());
                phi_op.phi_mul_dm(phi_vldr3.data(), dm_gint_vec_[is], false, phi_vldr3_dm.data());
                if(isforce_)
                {
                    phi_op.phi_dot_dphi(phi_vldr3_dm.data(), dphi_x.data(), dphi_y.data(), dphi_z.data(), fvl_thread);
                }
                if(isstress_)
                {
                    phi_op.phi_dot_dphi_r(phi_vldr3_dm.data(), dphi_x.data(), dphi_y.data(), dphi_z.data(), svl_thread);
                }
            }
        }
#pragma omp critical
        {
            if(isforce_)
            {
                fvl_[0] += fvl_thread[0];
                delete fvl_thread;
            }
            if(isstress_)
            {
                svl_[0] += svl_thread[0];
                delete svl_thread;
            }
        }
    }
}


}
