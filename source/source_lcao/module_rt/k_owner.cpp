#include "k_owner.h"
#include "k_owner_dense.h"
#include "resident_k.h"
#include <utility>
#include "source_base/constants.h"

#ifdef __MPI
#include "band_energy.h"
#include "evolve_psi.h"
#include "occupied_lowdin_parallel.h"
#include "source_base/module_parallel/para_mpi_func.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <exception>
#include <iostream>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace module_rt
{
using Complex = std::complex<double>;

KOwnerMode k_owner_mode(const char* request)
{
    if (!request || std::strcmp(request, "off") == 0)
    {
        return KOwnerMode::Off;
    }
    if (std::strcmp(request, "whole") == 0)
    {
        return KOwnerMode::Whole;
    }
    if (std::strcmp(request, "check") == 0)
    {
        return KOwnerMode::Check;
    }
    if (std::strcmp(request, "dense") == 0)
    {
        return KOwnerMode::Dense;
    }
    if (std::strcmp(request, "dense_check") == 0)
    {
        return KOwnerMode::DenseCheck;
    }
    return KOwnerMode::Invalid;
}

namespace
{
// Keep the stage, preceding and endpoint H/S pairs distinct. The native
// evolve_psi path owns midpoint formation, CN, Lowdin and the energy frame.
constexpr int matrix_count = 6;
constexpr int points_per_owner = 8;

struct BlockMap
{
    std::vector<int> square;
    std::vector<int> occupied;

    int width() const
    {
        return matrix_count * square.size() + occupied.size();
    }
};

struct Segments
{
    std::vector<int> counts;
    std::vector<int> offsets;

    void reserve(int ranks)
    {
        counts.reserve(ranks);
        offsets.reserve(ranks);
    }

    void reset()
    {
        counts.clear();
        offsets.clear();
    }

    void add(int n)
    {
        const int offset = counts.empty() ? 0 : counts.back() + offsets.back();
        offsets.push_back(offset);
        counts.push_back(n);
    }
};

class Stage final : public hamilt::Hamilt<Complex>
{
  public:
    EndpointMatrices blocks;
    void matrix(hamilt::MatrixBlock<Complex>& h, hamilt::MatrixBlock<Complex>& s) override
    {
        h = blocks.h;
        s = blocks.s;
    }
};

EndpointMatrices view(Complex* pair, const Parallel_Orbitals& pv)
{
    const std::size_t n = static_cast<std::size_t>(pv.nrow);
    return {{pair, n, n, pv.desc}, {pair + n * n, n, n, pv.desc}};
}

bool valid_block(const ModuleBase::MatrixBlock<Complex>& block, const Parallel_Orbitals& pv)
{
    return block.p && block.desc && block.row == static_cast<std::size_t>(pv.nrow)
        && block.col == static_cast<std::size_t>(pv.ncol)
        && std::equal(block.desc, block.desc + 9, pv.desc);
}

bool valid_descriptor(const int* desc, int basis, int columns, const Parallel_Orbitals& layout)
{
    const bool square_tiles = desc[4] == layout.nb && desc[5] == layout.nb;
    return square_tiles && desc[1] == layout.desc[1] && desc[2] == basis && desc[3] == columns
        && desc[6] == 0 && desc[7] == 0 && desc[8] == layout.nrow;
}

bool valid_layout(const Parallel_Orbitals& layout, int basis, int bands, int ranks)
{
    // MPI counts and offsets refer to complex elements, even with ILP64 math.
    const int max_extent = std::numeric_limits<int>::max() / (matrix_count + 1);
    if (basis <= 0 || basis > max_extent / basis || bands <= 0 || bands > basis || layout.nb <= 0)
    {
        return false;
    }
    return layout.get_dim0() * layout.get_dim1() == ranks
        && valid_descriptor(layout.desc, basis, basis, layout)
        && valid_descriptor(layout.desc_wfc, basis, bands, layout);
}

bool valid_set(const std::vector<int>& bands, const std::vector<double>& weights, int occupied)
{
    if (bands.size() != static_cast<std::size_t>(occupied) || weights.size() != bands.size())
    {
        return false;
    }
    for (int j = 0; j < occupied; ++j)
    {
        if (bands[j] != j || !std::isfinite(weights[j]) || weights[j] <= 0 || weights[j] != weights[0])
        {
            return false;
        }
    }
    return true;
}

void check_all(bool condition, const char* reason, const Parallel::ParaWorld& world)
{
    int fail = !condition;
    Parallel::reduce_max(fail, world);
    if (fail)
    {
        throw std::runtime_error(reason);
    }
}

void check_count(int value, const Parallel::ParaWorld& world)
{
    int low = value;
    int high = value;
    Parallel::reduce_min(low, world);
    Parallel::reduce_max(high, world);
    if (low != high)
    {
        throw std::invalid_argument("Inconsistent RT k owner dimensions");
    }
}
} // namespace

struct KOwnerBatch::Storage
{
    const Parallel_Orbitals& layout;
    const int n;
    const int nk;
    const int occupied;
    const std::vector<std::vector<double>>& weights;
    const bool compare;
    const bool use_dense;
    const double dt_au;
    std::vector<DenseKWorkspace> workers;
    std::vector<std::exception_ptr> errors;
    std::vector<Complex> staged_c;
    std::vector<double> staged_e;
    std::vector<Complex*> destinations;
    std::vector<double*> band_outputs;
    std::ofstream& log;
    Parallel::ParaWorld world;
    Parallel_Orbitals local;
    OccupiedLowdinWorkspace workspace;
    std::vector<BlockMap> maps;
    std::vector<int> order;
    ResidentK* resident = nullptr;
    bool shortened = false;
    double sent[2] = {0.0, 0.0};

    int wire(const BlockMap& map) const
    {
        return shortened ? static_cast<int>(2 * map.square.size()) : map.width();
    }
    std::vector<int> columns;
    std::vector<Complex> packed;
    std::vector<Complex> received;
    std::vector<double> batch_values;
    std::vector<Complex> batch_result;
    Segments send_map;
    Segments from_map;
    Segments scatter_map;
    Segments back_map;
    std::vector<Complex> dense;
    std::vector<Complex> solution;
    std::vector<Complex*> outputs;
    std::vector<double*> energies;
    int first = 0;
    int width = 0;
    bool valid = true;
    double coefficient_error = 0;
    double energy_error = 0;

    Storage(Parallel_Orbitals& ao, const KOwnerGrid& grid, int rhs, KOwnerMode mode, double time_step,
            std::ofstream& stream, const Parallel::ParaWorld& domain)
        : layout(ao), n(grid.basis), nk(grid.nk), occupied(rhs), weights(grid.weights),
          compare(mode == KOwnerMode::Check || mode == KOwnerMode::DenseCheck),
          use_dense(mode == KOwnerMode::Dense || mode == KOwnerMode::DenseCheck),
          dt_au(time_step), log(stream), world(domain)
    {
    }

    void build_maps()
    {
        const int ranks = world.size();
        const int me = world.rank();
        const int dim1 = layout.get_dim1();
        int coord = layout.get_coord_row() * dim1 + layout.get_coord_col();
        order.resize(ranks);
        Parallel::allgather_int(coord, order.data(), world);
        std::vector<int> index(ranks, -1);
        for (int r = 0; r < ranks; ++r)
        {
            if (order[r] < 0 || order[r] >= ranks || index[order[r]] >= 0)
            {
                throw std::invalid_argument("Invalid BLACS to communicator rank mapping");
            }
            index[order[r]] = r;
        }
        maps.resize(ranks);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                const int owner = layout.owner_processor(i, j);
                BlockMap& map = maps[index[owner]];
                map.square.push_back(i + n * j);
                if (j < occupied)
                {
                    map.occupied.push_back(i + n * j);
                }
            }
        }
        const BlockMap& mine = maps[me];
        const bool match = mine.square.size() == static_cast<std::size_t>(layout.nloc)
                        && mine.occupied.size() <= static_cast<std::size_t>(layout.nloc_wfc);
        check_all(match, "Unexpected block-cyclic H/S or WFC extent", world);
    }

    void initialize()
    {
        build_maps();
        const int ranks = world.size();
        const BlockMap& mine = maps[world.rank()];
        if (!use_dense)
        {
            const Parallel::ParaWorld serial = Parallel::ParaWorld::serial("rt_k_owner");
            const MPI_Comm comm = serial.comm();
            local.init(n, n, layout.nb, comm);
            local.nbands = occupied;
            local.ncol_bands = occupied;
            local.nrow_bands = occupied;
            local.nloc_wfc = static_cast<long>(n) * occupied;
            local.nloc_Eij = local.nloc;
            local.set_desc_wfc_Eij(n, occupied, n);
            columns.resize(occupied);
            std::iota(columns.begin(), columns.end(), 0);
        }
        const int full = matrix_count * n * n + n * occupied;
        int max_piece = 0;
        for (const BlockMap& map : maps)
        {
            max_piece = std::max(max_piece, map.width());
        }
        const int slots = std::min(points_per_owner, std::numeric_limits<int>::max() / full);
        const int widest = std::max(max_piece, occupied);
        width = std::min(nk, std::numeric_limits<int>::max() / widest);
        const long long capacity = static_cast<long long>(slots) * ranks;
        if (capacity < width)
        {
            width = static_cast<int>(capacity);
        }
        const int owned = 1 + (width - 1) / ranks;
        // Allocate the owner workspaces before any batch exchange, so a
        // rank-local allocation failure cannot strand peers in Alltoallv.
        bool ready = true;
        try
        {
            send_map.reserve(ranks);
            from_map.reserve(ranks);
            scatter_map.reserve(ranks);
            back_map.reserve(ranks);
            batch_values.resize(static_cast<std::size_t>(width) * occupied);
            batch_result.resize(static_cast<std::size_t>(owned) * n * occupied + 1);
            packed.resize(width * mine.width());
            received.resize(owned * full);
            if (use_dense)
            {
                workers.reserve(owned);
                errors.resize(owned);
                for (int i = 0; i < owned; ++i)
                {
                    workers.emplace_back(n, occupied);
                }
                if (!compare)
                {
                    staged_c.resize(mine.occupied.size() * nk);
                    staged_e.resize(static_cast<std::size_t>(occupied) * nk);
                    destinations.resize(nk);
                    band_outputs.resize(nk);
                }
            }
            else
            {
                dense.resize(full);
                solution.resize(n * occupied);
            }
            outputs.reserve(width);
            energies.reserve(width);
        }
        catch (const std::exception&)
        {
            ready = false;
        }
        check_all(ready, "RT k owner workspace allocation failed", world);
    }

    void pack(const EndpointMatrices& stage, const EndpointMatrices& endpoint,
              const Complex* old_h, const Complex* old_s, const Complex* previous,
              Complex* current, double* energy)
    {
        const BlockMap& mine = maps[world.rank()];
        Complex* p = packed.data() + outputs.size() * wire(mine);
        outputs.push_back(current);
        energies.push_back(energy);
        valid = valid && valid_block(stage.h, layout) && valid_block(stage.s, layout)
            && valid_block(endpoint.h, layout) && valid_block(endpoint.s, layout)
            && old_h && old_s && previous && current && energy;
        if (!valid)
        {
            return;
        }
        // Copy before the next prepare() recycles the endpoint matrix blocks.
        if (shortened)
        {
            p = std::copy_n(stage.h.p, mine.square.size(), p);
            std::copy_n(endpoint.h.p, mine.square.size(), p);
            return;
        }
        for (const Complex* a : {stage.h.p, stage.s.p, endpoint.h.p, endpoint.s.p})
        {
            p = std::copy_n(a, mine.square.size(), p);
        }
        p = std::copy_n(old_h, mine.square.size(), p);
        p = std::copy_n(old_s, mine.square.size(), p);
        std::copy_n(previous, mine.occupied.size(), p);
    }

    void reconstruct(int point, const Segments& from, Complex* matrices) const
    {
        for (int r = 0; r < static_cast<int>(maps.size()); ++r)
        {
            const BlockMap& map = maps[r];
            const Complex* p = received.data() + from.offsets[r] + point * wire(map);
            if (shortened)
            {
                for (int a : {0, 2})
                {
                    Complex* out = matrices + a * n * n;
                    for (int i : map.square)
                    {
                        out[i] = *p++;
                    }
                }
                continue;
            }
            for (int a = 0; a < matrix_count; ++a)
            {
                Complex* out = matrices + a * n * n;
                for (int i : map.square)
                {
                    out[i] = *p++;
                }
            }
            Complex* previous = matrices + matrix_count * n * n;
            for (int i : map.occupied)
            {
                previous[i] = *p++;
            }
        }
    }

    void propagate(int ik, double* energy)
    {
        Stage stage;
        Complex* data = dense.data();
        stage.blocks = view(data, local);
        Complex* end = data + 2 * n * n;
        const EndpointMatrices endpoint = view(end, local);
        Complex* old_h = data + 4 * n * n;
        Complex* old_s = data + 5 * n * n;
        Complex* previous = data + matrix_count * n * n;
        OccupiedOrthSettings settings;
        settings.weights = weights[ik];
        settings.workspace = &workspace;
        settings.k_index = ik;
        evolve_psi(occupied, n, &local, &stage, solution.data(), previous, old_h, old_s,
                   nullptr, false, energy, 3, log, 0, true, columns, &endpoint, settings);
    }

    // No MPI calls or shared solver workspaces within a dense-k worker.
    // Each k has disjoint result slots in every destination rank segment.
    void solve_point(int i, int k, const Segments& from, const Segments& scatter,
                     std::vector<double>& values, std::vector<Complex>& result)
    {
        double* energy = values.data() + k * occupied;
        const Complex* computed = nullptr;
        if (use_dense)
        {
            DenseKWorkspace& worker = workers[i];
            reconstruct(i, from, worker.input.data());
            const Complex* fixed = resident ? resident->fixed(first + k, worker.input.data(), compare) : nullptr;
            worker.propagate_bound(dt_au, energy, fixed);
            computed = worker.result.data();
        }
        else
        {
            reconstruct(i, from, dense.data());
            propagate(first + k, energy);
            computed = solution.data();
        }
        for (std::size_t r = 0; r < maps.size(); ++r)
        {
            const std::vector<int>& indices = maps[r].occupied;
            Complex* out = result.data() + scatter.offsets[r] + i * indices.size();
            for (int j : indices)
            {
                *out++ = computed[j];
            }
        }
    }

    void flush()
    {
        check_all(valid, "Invalid local RT stage or endpoint blocks", world);
        const int ranks = world.size();
        const int me = world.rank();
        const int count = outputs.size();
        const int per_rank = 1 + (count - 1) / ranks;
        const int owned = std::max(0, std::min(per_rank, count - me * per_rank));
        Segments& send = send_map;
        Segments& from = from_map;
        Segments& scatter = scatter_map;
        Segments& back = back_map;
        send.reset();
        from.reset();
        scatter.reset();
        back.reset();
        for (int r = 0; r < ranks; ++r)
        {
            const int points = std::max(0, std::min(per_rank, count - r * per_rank));
            send.add(points * wire(maps[me]));
            from.add(owned * wire(maps[r]));
            scatter.add(owned * maps[r].occupied.size());
            back.add(points * maps[me].occupied.size());
        }
        // Count the actual complex entries in the local exchange segments,
        // including the segment to this rank. Energy reductions are separate.
        sent[0] += send.offsets.back() + send.counts.back();
        sent[1] += scatter.offsets.back() + scatter.counts.back();
        Parallel::alltoallv_complex(packed.data(), send.counts.data(), send.offsets.data(),
                                    received.data(), from.counts.data(), from.offsets.data(), world);
        std::vector<double>& values = batch_values;
        std::vector<Complex>& result = batch_result;
        const int entries = count * occupied;
        std::fill_n(values.data(), entries, 0.0);
        int failed = 0;
        if (use_dense)
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:failed) if(owned > 1)
#endif
            for (int i = 0; i < owned; ++i)
            {
                try
                {
                    const int k = me * per_rank + i;
                    solve_point(i, k, from, scatter, values, result);
                }
                catch (...)
                {
                    errors[i] = std::current_exception();
                    failed = 1;
                }
            }
            if (failed)
            {
                for (int i = 0; i < owned; ++i)
                {
                    if (!errors[i])
                    {
                        continue;
                    }
                    const int global_k = first + me * per_rank + i;
                    try
                    {
                        std::rethrow_exception(errors[i]);
                    }
                    catch (const std::exception& e)
                    {
                        std::cerr << "RT dense k=" << global_k << " failed: " << e.what() << std::endl;
                    }
                    catch (...)
                    {
                        std::cerr << "RT dense k=" << global_k << " failed" << std::endl;
                    }
                }
            }
        }
        else
        {
            try
            {
                for (int i = 0; i < owned; ++i)
                {
                    const int k = me * per_rank + i;
                    solve_point(i, k, from, scatter, values, result);
                }
            }
            catch (const std::exception& error)
            {
                log << "RT_K_OWNER failure " << error.what() << std::endl;
                failed = 1;
            }
        }
        check_all(failed == 0, "RT complete-k solve failed on an owner", world);
        Parallel::alltoallv_complex(result.data(), scatter.counts.data(), scatter.offsets.data(),
                                    packed.data(), back.counts.data(), back.offsets.data(), world);
        Parallel::reduce_all(values.data(), entries, world);
        accept(values);
        first += count;
        outputs.clear();
        energies.clear();
    }

    void accept(const std::vector<double>& values)
    {
        const std::size_t size = maps[world.rank()].occupied.size();
        bool finite = true;
        for (std::size_t k = 0; k < outputs.size(); ++k)
        {
            const Complex* p = packed.data() + k * size;
            for (std::size_t i = 0; i < size; ++i)
            {
                finite = finite && std::isfinite(p[i].real()) && std::isfinite(p[i].imag());
                if (compare)
                {
                    const double err = std::abs(outputs[k][i] - p[i]);
                    finite = finite && std::isfinite(err);
                    coefficient_error = std::max(coefficient_error, err);
                }
            }
            for (int j = 0; j < occupied; ++j)
            {
                const double e = values[k * occupied + j];
                finite = finite && std::isfinite(e);
                if (compare)
                {
                    const double err = std::abs(energies[k][j] - e);
                    finite = finite && std::isfinite(err);
                    energy_error = std::max(energy_error, err);
                }
            }
        }
        check_all(finite, "Nonfinite complete-k result", world);
        if (!compare)
        {
            for (std::size_t k = 0; k < outputs.size(); ++k)
            {
                if (use_dense)
                {
                    const std::size_t global = first + k;
                    destinations[global] = outputs[k];
                    band_outputs[global] = energies[k];
                    if (size > 0)
                    {
                        std::copy_n(packed.data() + k * size, size, staged_c.data() + global * size);
                    }
                    std::copy_n(values.data() + k * occupied, occupied, staged_e.data() + global * occupied);
                }
                else
                {
                    std::copy_n(packed.data() + k * size, size, outputs[k]);
                    std::copy_n(values.data() + k * occupied, occupied, energies[k]);
                }
            }
        }
    }
};

KOwnerBatch::KOwnerBatch(Parallel_Orbitals& layout, const KOwnerGrid& grid,
                         KOwnerMode mode, double dt_fs, bool eligible, std::ofstream& log)
{
    const int basis = grid.basis;
    const int bands = grid.bands;
    const int nk = grid.nk;
    const std::vector<std::vector<int>>& selected = grid.selected;
    const std::vector<std::vector<double>>& weights = grid.weights;
    const MPI_Comm comm = layout.comm();
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("rt_k_owners", comm);
    const int occupied = selected.empty() ? 0 : static_cast<int>(selected.front().size());
    check_count(basis, world);
    check_count(bands, world);
    check_count(layout.nb, world);
    check_count(occupied, world);
    check_count(nk, world);
    const bool threaded = mode == KOwnerMode::Dense || mode == KOwnerMode::DenseCheck;
#ifdef MKL_ILP64
    check_all(!threaded, "Dense k propagation requires LP64 LAPACK", world);
#endif
    const bool valid_dt = !threaded || (std::isfinite(dt_fs) && dt_fs > 0.0);
    const bool backend = eligible && !prints_band_energy_matrix() && valid_dt
        && (mode == KOwnerMode::Whole || mode == KOwnerMode::Check || threaded);
    check_all(backend, "RT k owner requires CPU endpoint CN with occupied Lowdin and no Eij/Gram dump", world);
    const int ranks = world.size();
    bool ok = valid_layout(layout, basis, bands, ranks)
        && nk > 0 && occupied > 0 && occupied <= bands
        && selected.size() == static_cast<std::size_t>(nk) && weights.size() == selected.size();
    for (int k = 0; ok && k < nk; ++k)
    {
        ok = valid_set(selected[k], weights[k], occupied);
    }
    check_all(ok, "RT k owner requires a consistent AO layout and equal-weight occupied prefix", world);
    const double dt_au = dt_fs / ModuleBase::AU_to_FS;
    storage_.reset(new Storage(layout, grid, occupied, mode, dt_au, log, world));
    storage_->initialize();
}

KOwnerBatch::~KOwnerBatch() = default;

void KOwnerBatch::use_resident(ResidentK& state)
{
    Storage& s = *storage_;
    check_all(s.use_dense && !s.resident && !s.first && s.outputs.empty(),
              "Resident operands require a new dense owner sweep", s.world);
    const int me = s.world.rank();
    const int ranks = s.world.size();
    std::vector<int> signature;
    bool mapped = true;
    try
    {
        signature = {s.n, s.nk, s.occupied, s.width, s.layout.nb, s.layout.get_dim0(),
                     s.layout.get_dim1(), s.compare, me, ranks};
        signature.insert(signature.end(), s.order.begin(), s.order.end());
    }
    catch (const std::exception&)
    {
        mapped = false;
    }
    check_all(mapped, "Unable to map resident k operands", s.world);
    int cold = !state.matches(signature, s.dt_au);
    Parallel::reduce_max(cold, s.world);
    bool allocated = true;
    try
    {
        state.begin(std::move(signature), s.dt_au, !cold, s.n, s.occupied, s.nk, s.width, me, ranks);
    }
    catch (const std::exception&)
    {
        allocated = false;
    }
    check_all(allocated, "Unable to initialize resident k operands", s.world);
    s.resident = &state;
    s.shortened = !cold && !s.compare;
}

void KOwnerBatch::push(int ik, const EndpointMatrices& stage, const EndpointMatrices& endpoint,
                       const Complex* old_h, const Complex* old_s, const Complex* previous,
                       Complex* current, double* energy)
{
    Storage& s = *storage_;
    s.valid = s.valid && ik == s.first + static_cast<int>(s.outputs.size());
    s.pack(stage, endpoint, old_h, old_s, previous, current, energy);
    if (static_cast<int>(s.outputs.size()) == s.width || ik + 1 == s.nk)
    {
        s.flush();
    }
}

void KOwnerBatch::report(int step, int iteration) const
{
    Storage& s = *storage_;
    const bool finished = s.first == s.nk && s.outputs.empty();
    check_all(finished, "Incomplete RT k owner sweep", s.world);
    Parallel::reduce_max(s.coefficient_error, s.world);
    Parallel::reduce_max(s.energy_error, s.world);
    // Delay publication until even the shortest tail batch has succeeded.
    if (s.use_dense && !s.compare)
    {
        const std::size_t size = s.maps[s.world.rank()].occupied.size();
        for (int k = 0; k < s.nk; ++k)
        {
            if (size > 0)
            {
                std::copy_n(s.staged_c.data() + k * size, size, s.destinations[k]);
            }
            const std::size_t offset = static_cast<std::size_t>(k) * s.occupied;
            std::copy_n(s.staged_e.data() + offset, s.occupied, s.band_outputs[k]);
        }
    }
    const char* label = s.compare ? "check" : "whole";
    if (s.use_dense)
    {
        label = s.compare ? "dense_check" : "dense";
    }
    std::ostringstream line;
    line << "RT_K_OWNER step=" << step << " iter=" << iteration << " k=" << s.nk
          << " ranks=" << s.world.size() << " batch=" << s.width
          << " mode=" << label;
    if (s.compare)
    {
        line.precision(16);
        line << std::scientific << " max_dC=" << s.coefficient_error << " max_dE_Ry=" << s.energy_error;
    }
    s.log << line.str() << std::endl;
    if (s.coefficient_error > 1e-9 || s.energy_error > 1e-10)
    {
        throw std::runtime_error("RT k owner check disagrees with the distributed reference");
    }
    if (s.resident)
    {
        Parallel::reduce_all(s.sent, 2, s.world);
        s.resident->seal();
        s.log << "RT_RESIDENT step=" << step << " iter=" << iteration
              << " hit=" << s.resident->hit() << " short=" << s.shortened
              << " input_elements=" << static_cast<long long>(s.sent[0])
              << " return_elements=" << static_cast<long long>(s.sent[1]) << std::endl;
    }
}
} // namespace module_rt
#endif
