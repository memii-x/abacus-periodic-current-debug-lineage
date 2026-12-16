#include "gint_info.h"
#include "pauli_grid.h"
#include "phi_operator.h"
#include "source_base/timer.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <new>
#include <sstream>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleGint
{
namespace
{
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

bool scalar_tile(const std::shared_ptr<BigGrid>& grid, const ScalarBank& bank,
                 std::size_t nnr, PhiOperator& op, PanelTile& tile)
{
    const int na = grid->get_atoms_num();
    if (!na) return true;
    op.set_bgrid(grid);
    tile.rows = op.get_rows();
    tile.cols = op.get_cols();
    grid->set_mgrids_local_idx(tile.index);
    tile.orbitals.resize(std::size_t(tile.rows) * tile.cols);
    op.set_phi(tile.orbitals.data());
    tile.atoms.reserve(na);
    int start = 0;
    for (int i = 0; i < na; ++i)
    {
        const auto* a = grid->get_atom(i);
        const int ia = a->get_iat();
        tile.atoms.push_back({start, a->get_nw()});
        start += a->get_nw();
        for (int j = 0; j < na; ++j)
        {
            const auto* b = grid->get_atom(j);
            const int ib = b->get_iat();
            const auto image = a->get_R() - b->get_R();
            const bool upper = ia < ib || (ia == ib && forward_image(image));
            if (i > j && !upper) continue;
            const auto span = op.pair_range(i, j);
            const int count = span.second - span.first + 1;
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
            const PanelPair pair{i, j, span.first, count, offset};
            if (i < j) tile.density.push_back(pair);
            if (upper) tile.potential.push_back(pair);
        }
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

// Same lifetime as the existing spinor plan. A GintInfo has one immutable spin
// layout and one ijr_info_; both scalar banks are constructed by get_hr<double>().
const PauliGrid* GintInfo::scalar_grid(const HContainer<double>& bank)
{
    if (nspin_ != 1 || gamma_only_ || use_gpu_ || exec_precision_ != GintPrecision::fp64
        || !bank.get_wrapper() || bank.is_gamma_only()) return nullptr;
    const char* mode = std::getenv("ABACUS_RT_GRID");
    if (!mode || std::strcmp(mode, "scalar") != 0) return nullptr;
    // Only unmodified, serial, spatial banks from this geometry are eligible.
    // The wrapper pointer can change, but the ordered layout cannot.
    if (!bank.get_nnr() || bank.get_ijr_info() != ijr_info_) return nullptr;
    if (!panels_) panels_ = PauliGrid::create_scalar(*this, bank);
    return panels_.get();
}

std::shared_ptr<const PauliGrid> PauliGrid::create_scalar(GintInfo& info, const Bank& bank)
{
    const auto start = std::chrono::steady_clock::now();
    std::shared_ptr<PauliGrid> plan;
    try
    {
        plan.reset(new PauliGrid(false));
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
                plan->blocks_.push_back({pair.get_row_size(), pair.get_col_size(), at, reverse});
            }
        }
        plan->tiles_.resize(info.get_bgrids_num());
    }
    catch (const std::bad_alloc&) { return {}; }
    int bad = 0;
#pragma omp parallel reduction(| : bad)
    {
        PhiOperator op;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < info.get_bgrids_num(); ++i)
        {
            try
            {
                if (!scalar_tile(info.get_biggrids()[i], bank, plan->size_, op, plan->tiles_[i])) bad = 1;
            }
            catch (const std::bad_alloc&) { bad = 1; }
        }
    }
    if (bad || !max_tile(plan->tiles_)) return {};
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
    const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::ostringstream line;
    line << "RT_GRID_PLAN mode=scalar blocks=" << plan->tiles_.size() << " orbitals=" << values
         << " nnr=" << plan->size_ << " payload_bytes=" << bytes << " rho_pairs=" << plan->density_pairs_
         << " vl_pairs=" << plan->potential_pairs_ << " build_s=" << elapsed << '\n';
    std::cout << line.str();
    return plan;
}

bool PauliGrid::scalar_density(const Bank& dm, double* rho) const
{
    if (dm.get_nnr() != size_) return false;
    const auto stride = max_tile(tiles_);
    const int workers = teamsize();
    std::unique_ptr<double[]> scratch(new (std::nothrow) double[stride * workers]);
    if (!scratch) return false;
    ModuleBase::timer::start("PauliGrid","scalar_density");
#pragma omp parallel for schedule(dynamic) num_threads(workers)
    for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
    {
        rho_tile(tiles_[i], dm.get_wrapper(), scratch.get() + stride * worker_id(), rho);
    }
    ModuleBase::timer::end("PauliGrid","scalar_density");
    return true;
}

bool PauliGrid::scalar_potential(const double* vl, double dr3, Bank& hr) const
{
    if (hr.get_nnr() != size_) return false;
    const auto stride = max_tile(tiles_);
    const int workers = teamsize();
    std::unique_ptr<double[]> scratch(new (std::nothrow) double[stride * workers]);
    std::unique_ptr<double[]> partial(new (std::nothrow) double[size_ * workers]);
    if (!scratch || !partial) return false;
    ModuleBase::timer::start("PauliGrid","scalar_potential");
#pragma omp parallel num_threads(workers)
    {
        const int me = worker_id();
        int active = 1;
#ifdef _OPENMP
        active = omp_get_num_threads();
#endif
        double* out = partial.get() + me * size_;
        std::fill_n(out, size_, 0.0);
#pragma omp for schedule(dynamic)
        for (int i = 0; i < static_cast<int>(tiles_.size()); ++i)
        {
            vl_tile(tiles_[i], vl, dr3, scratch.get() + me * stride, out);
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
                    for (int t = 0; t < active; ++t) sum += partial[t*size_ + k];
                    hr.get_wrapper()[k] += sum;
                    if (b.reverse != size_) hr.get_wrapper()[b.reverse + c*b.rows + r] += sum;
                }
            }
        }
    }
    ModuleBase::timer::end("PauliGrid","scalar_potential");
    return true;
}
} // namespace ModuleGint
