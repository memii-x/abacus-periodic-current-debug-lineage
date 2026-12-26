#include "endpoint_banks.h"
#include "accepted.h"
#include "fstream"
#include "zone_readout.h"

#ifdef __MPI
#include "zone_current.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace module_rt
{
int zone_occupied_count(const ModuleBase::matrix& weights, const Parallel_Orbitals& layout)
{
    int occupied = 0;
    for (int k = 0; k < weights.nr; ++k)
    {
        for (int j = 0; j < weights.nc; ++j)
        {
            if (weights(k, j) != 0)
            {
                occupied = std::max(occupied, j + 1);
            }
        }
    }
    Parallel_Reduce::reduce_comm_in_place(&occupied, 1, MPI_MAX, layout.comm());
    return occupied;
}

template<class T>
void import_bank(const hamilt::HContainer<T>& local, const Parallel_Orbitals& layout, CurrentBank& bank)
{
    ZoneLayout<T> mapping(local, layout);
    mapping.gather(local, bank.values);
    bank.pairs = mapping.graph().pairs();
}

void gather_zone_frame(const ZoneReadout& endpoint, const ZoneWave& wave, CurrentFrame& frame)
{
    const auto& cell = endpoint.cell;
    frame.field = endpoint.field;
    frame.lattice = {{cell.a1, cell.a2, cell.a3}};
    frame.lat0 = cell.lat0;
    frame.n = endpoint.layout.get_global_row_size();

    auto* a = endpoint.handoff;
    const double start=ac::now();
    const auto comm=endpoint.layout.comm();
    const bool transfer=a && a->fast() && a->pending_current();
    if(a && a->active()){
        ac::check(a->pending_current() && a->count==wave.count()&&a->first==wave.first()&&a->bands==frame.bands,
            comm,"unbound accepted columns");
    }
    if(transfer)
    {
        a->mark_current_borrowed();
        frame.coefficients=std::move(a->c);
    }
    else
    {
        frame.coefficients = wave.gather(endpoint.wave);
        if (a) { ++a->counters.wave_gather; }
    }
    for (int i = 0; i < wave.count(); ++i)
    {
        const int k = wave.first() + i;
        frame.points.push_back(endpoint.points[k]);
        for (int b = 0; b < frame.bands; ++b)
        {
            frame.weights.push_back(endpoint.weights(k, b));
        }
    }
    if(transfer){
        frame.banks[0]=std::move(a->h);
        frame.banks[1]=std::move(a->s);
    }else{
        import_bank(endpoint.h, endpoint.layout, frame.banks[0]);
        import_bank(endpoint.s, endpoint.layout, frame.banks[1]);
    }
    for(int d=0;d<3;++d){
        if(transfer&&a->axes_set) frame.banks[2+d]=std::move(a->axes[d]);
        else import_bank(*endpoint.axes[d],endpoint.layout,frame.banks[2+d]);
    }
    if (a) { a->obs = ac::now() - start; }
    if(a && a->active()&&!a->fast()){
        const auto verify=ac::now();
        ac::check(frame.coefficients==a->c&&frame.banks[1].values==a->s.values&&ac::same(frame.banks[1].pairs,a->s.pairs),comm,"changed S or C");
        for(int d=0;d<3&&a->axes_set;d++) ac::check(a->axes[d].values==frame.banks[2+d].values&&ac::same(a->axes[d].pairs,frame.banks[2+d].pairs),comm,"changed X");
        a->new_energy=a->energy(frame.banks[0],comm);
        a->error=std::abs(a->new_energy-a->old_energy);
        a->check_time=ac::now()-verify;
    }
}

namespace
{
using Clock = std::chrono::steady_clock;

template<class T> void write(std::ostream& file, const T* data, std::size_t n)
{
    file.write(reinterpret_cast<const char*>(data), sizeof(T) * n);
}

void save_frame(const CurrentFrame& frame, int first, const std::vector<ZoneVector>& reference, double volume)
{
    if (frame.points.empty())
    {
        return;
    }
    // Native LP64 replay fixture. Only the first k group writes the shared
    // real-space operators. Each group stores its own occupied columns.
    const std::string path = "zone-current-" + std::to_string(first) + ".bin";
    if (std::ifstream(path))
    {
        throw std::runtime_error("Current replay sample already exists");
    }
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open(path, std::ios::binary);
    file.write("RTZONEJ1", 8);
    const int count = static_cast<int>(frame.points.size());
    const int header[] = {frame.n, frame.bands, first, count};
    write(file, header, 4);
    write(file, &volume, 1);
    write(file, &frame.lat0, 1);
    write(file, &frame.field, 1);
    write(file, frame.lattice.data(), 3);
    write(file, frame.points.data(), count);
    write(file, reference.data() + first, count);
    write(file, frame.weights.data(), frame.weights.size());
    write(file, frame.coefficients.data(), frame.coefficients.size());
    if (first == 0)
    {
        for (const auto& bank : frame.banks)
        {
            const int sizes[] = {static_cast<int>(bank.pairs.size()), static_cast<int>(bank.values.size())};
            write(file, sizes, 2);
            for (const auto& p : bank.pairs)
            {
                const int span[] = {p.row, p.col, p.rows, p.cols, p.offset, static_cast<int>(p.images.size())};
                write(file, span, 6);
                write(file, p.images.data(), p.images.size());
            }
            write(file, bank.values.data(), bank.values.size());
        }
    }
    file.close();
}

void publish(const Parallel_Orbitals& layout, const ZoneWave& wave, const std::vector<ZoneVector>& mine,
             std::vector<ZoneVector>& output)
{
    std::vector<double> axes(3 * output.size(), 0.0);
    for (int i = 0; i < wave.count(); ++i)
    {
        for (int d = 0; d < 3; ++d)
        {
            axes[3 * (wave.first() + i) + d] = mine[i][d];
        }
    }
    const int length = axes.size();
    Parallel_Reduce::reduce_comm_in_place(axes.data(), length, MPI_SUM, layout.comm());
    for (std::size_t k = 0; k < output.size(); ++k)
    {
        output[k] = ZoneVector(axes[k * 3], axes[k * 3 + 1], axes[k * 3 + 2]);
    }
}

template<class T>
void import_scalar(const hamilt::HContainer<T>& local, const Parallel_Orbitals& layout, CurrentBank& bank)
{
    ZoneLayout<T> mapping(local, layout, ZoneBasis::Scalar);
    mapping.gather(local, bank.values);
    bank.pairs = mapping.graph().pairs();
}

// In sHG (td_stype=2), H(R) carries the non-periodic evolution generator
// H_hyb(R) = E_Ry . (<r> - R_bohr S). Remove H_hyb so the periodic-operator
// velocity commutator acts solely on the physical lattice-periodic H_0(R).
void strip_hybrid_bank(CurrentBank& h_bank,
                       const CurrentBank& s_bank,
                       const std::array<const CurrentBank*, 3>& r_banks,
                       const std::array<ZoneVector, 3>& lattice,
                       const double lat0,
                       const ZoneVector& electric_field_ry)
{
    if (electric_field_ry.norm2() == 0.0)
    {
        return;
    }
    const auto pair_key = [](const int row, const int col) -> std::uint64_t {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(row)) << 32)
            | static_cast<std::uint64_t>(static_cast<std::uint32_t>(col));
    };
    std::unordered_map<std::uint64_t, std::size_t> h_index;
    h_index.reserve(h_bank.pairs.size());
    for (std::size_t i = 0; i < h_bank.pairs.size(); ++i)
    {
        h_index.emplace(pair_key(h_bank.pairs[i].row, h_bank.pairs[i].col), i);
    }
    const auto find_image = [](const ZonePair& target, const std::size_t hint,
                               const ModuleBase::Vector3<int>& image) -> std::size_t {
        if (hint < target.images.size() && target.images[hint].x == image.x
            && target.images[hint].y == image.y && target.images[hint].z == image.z)
        {
            return hint;
        }
        for (std::size_t i = 0; i < target.images.size(); ++i)
        {
            if (target.images[i].x == image.x && target.images[i].y == image.y && target.images[i].z == image.z)
            {
                return i;
            }
        }
        return target.images.size();
    };
    const auto accumulate = [&](const CurrentBank& source, const double scale, const bool use_lattice_dot) {
        for (const auto& sp : source.pairs)
        {
            const auto found = h_index.find(pair_key(sp.row, sp.col));
            if (found == h_index.end())
            {
                continue;
            }
            const auto& hp = h_bank.pairs[found->second];
            if (hp.rows != sp.rows || hp.cols != sp.cols)
            {
                continue;
            }
            const std::size_t area = static_cast<std::size_t>(sp.rows) * static_cast<std::size_t>(sp.cols);
            for (std::size_t ir = 0; ir < sp.images.size(); ++ir)
            {
                const auto& image = sp.images[ir];
                double factor = scale;
                if (use_lattice_dot)
                {
                    const ZoneVector cart = double(image.x) * lattice[0]
                        + double(image.y) * lattice[1] + double(image.z) * lattice[2];
                    factor = (electric_field_ry * cart) * lat0;
                }
                if (factor == 0.0)
                {
                    continue;
                }
                const std::size_t hir = find_image(hp, ir, image);
                if (hir == hp.images.size())
                {
                    continue;
                }
                ZoneScalar* dst = h_bank.values.data() + hp.offset + hir * area;
                const ZoneScalar* src = source.values.data() + sp.offset + ir * area;
                for (std::size_t idx = 0; idx < area; ++idx)
                {
                    dst[idx] += factor * src[idx];
                }
            }
        }
    };
    for (int d = 0; d < 3; ++d)
    {
        if (electric_field_ry[d] != 0.0 && r_banks[d] != nullptr)
        {
            accumulate(*r_banks[d], -electric_field_ry[d], false);
        }
    }
    accumulate(s_bank, 0.0, true);
}
} // namespace

void gather_scalar_bank(const hamilt::HContainer<double>& local, const Parallel_Orbitals& layout, CurrentBank& bank)
{
    import_scalar(local, layout, bank);
}

template<class T>
static bool matches_columns(const CollinearReadout<T>& endpoint, const ZoneWave& wave,
                            const CurrentFrame& frame)
{
    const auto* accepted = endpoint.accepted;
    if (!accepted || endpoint.h.size() != 1 || accepted->layout != &endpoint.layout
        || accepted->first != wave.first() || accepted->bands != frame.bands
        || !(accepted->arrival == frame.field) || accepted->points.size() != std::size_t(wave.count())
        || accepted->values.size() != std::size_t(wave.count()) * frame.n * frame.bands)
    {
        return false;
    }
    for (int i = 0; i < wave.count(); ++i)
    {
        const int k = wave.first() + i;
        if (endpoint.spin[k] != 0 || !(accepted->points[i] == endpoint.points[k])) { return false; }
        for (int b = 0; b < frame.bands; ++b)
        {
            if (!(endpoint.weights(k, b) > 0.0)) { return false; }
        }
    }
    return true;
}

template<class T>
std::string collinear_readout(const CollinearReadout<T>& endpoint, std::vector<ZoneVector>& result)
{
    const auto start = Clock::now();
    const auto& layout = endpoint.layout;
    const auto& weights = endpoint.weights;
    result.assign(weights.nr, ZoneVector{});
    CurrentFrame frame;
    frame.n = layout.get_global_row_size();
    frame.bands = zone_occupied_count(weights, layout);
    if (!frame.bands) { return " bands=0"; }
    frame.field = endpoint.field;
    frame.lat0 = endpoint.cell.lat0;
    frame.lattice = {{endpoint.cell.a1, endpoint.cell.a2, endpoint.cell.a3}};
    const ZoneWave wave(layout, weights.nr, weights.nc, frame.bands);
    // Even an empty k owner contributes AO rows to the fallback exchange.
    int borrow = matches_columns(endpoint, wave, frame);
    Parallel_Reduce::reduce_comm_in_place(&borrow, 1, MPI_MIN, layout.comm());
    std::vector<ZoneScalar> columns;
    if (!borrow) { columns = wave.gather(endpoint.wave); }
    const bool reuse_s = EndpointBanks::take(EndpointBanks::Kind::S, EndpointBanks::Use::Current,
                                             endpoint.s, layout, frame.banks[1]);
    if (!reuse_s) { import_scalar(endpoint.s, layout, frame.banks[1]); }
    for (int d = 0; d < 3; ++d)
    {
        import_scalar(*endpoint.axes[d], layout, frame.banks[2 + d]);
    }
    // Every rank imports both operators even when its k slice has only one spin.
    std::vector<CurrentBank> h(endpoint.h.size());
    const bool reuse_h = h.size() == 1 && EndpointBanks::take(EndpointBanks::Kind::H,
        EndpointBanks::Use::Current, *endpoint.h.front(), layout, h.front());
    if (!reuse_h)
    {
        for (std::size_t s = 0; s < h.size(); ++s)
        {
            import_scalar(*endpoint.h[s], layout, h[s]);
        }
    }
    const auto assembled = Clock::now();
    CurrentTimes timing;
    std::vector<ZoneVector> mine(wave.count());
    int failed = 0;
    const bool strip_hybrid = endpoint.electric_field_ry.norm2() > 0.0;
    const bool keep_cached_h = reuse_h && strip_hybrid;
    try
    {
        const std::size_t extent = std::size_t(frame.n) * frame.bands;
        const std::array<const CurrentBank*, 3> r_banks = {&frame.banks[2], &frame.banks[3], &frame.banks[4]};
        for (int s = 0; s < static_cast<int>(h.size()); ++s)
        {
            std::vector<int> rows;
            frame.points.clear();
            frame.weights.clear();
            for (int i = 0; i < wave.count(); ++i)
            {
                const int k = wave.first() + i;
                if (endpoint.spin[k] != s) { continue; }
                rows.push_back(i);
                frame.points.push_back(endpoint.points[k]);
                for (int b = 0; b < frame.bands; ++b)
                {
                    frame.weights.push_back(weights(k, b));
                    // A rectangular transfer can include an unpropagated tail.
                    // Clear it only in this scratch copy before the H/S solves.
                    if (!borrow && weights(k, b) == 0.0)
                    {
                        const std::size_t offset = i * extent + std::size_t(b) * frame.n;
                        std::fill_n(columns.data() + offset, frame.n, ZoneScalar{});
                    }
                }
            }
            if (rows.empty()) { continue; }
            if (keep_cached_h)
            {
                frame.banks[0] = h[s];
            }
            else
            {
                frame.banks[0] = std::move(h[s]);
            }
            if (strip_hybrid)
            {
                strip_hybrid_bank(frame.banks[0], frame.banks[1], r_banks,
                                  frame.lattice, frame.lat0, endpoint.electric_field_ry);
            }
            if (static_cast<int>(rows.size()) == wave.count())
            {
                frame.coefficients = std::move(columns);
            }
            else
            {
                const std::size_t length = rows.size() * extent;
                frame.coefficients.resize(length);
                for (std::size_t i = 0; i < rows.size(); ++i)
                {
                    const auto* source = columns.data() + rows[i] * extent;
                    auto* target = frame.coefficients.data() + i * extent;
                    std::copy_n(source, extent, target);
                }
            }
            const auto& physical = borrow ? endpoint.accepted->values : frame.coefficients;
            const auto current = scalar_current(frame, timing, physical);
            for (std::size_t i = 0; i < rows.size(); ++i)
            {
                mine[rows[i]] = current[i];
            }
        }
    }
    catch (const std::exception& error)
    {
        failed = 1;
        std::cerr << "Collinear current at k group " << wave.first() << ": " << error.what() << std::endl;
    }
    Parallel_Reduce::reduce_all(failed);
    if (failed) { throw std::runtime_error("Collinear zone current calculation failed"); }
    if (reuse_s) { EndpointBanks::restore(EndpointBanks::Kind::S, frame.banks[1]); }
    if (reuse_h)
    {
        EndpointBanks::restore(EndpointBanks::Kind::H,
                               (keep_cached_h || wave.count() == 0) ? h.front() : frame.banks[0]);
    }
    const auto ready = Clock::now();
    publish(layout, wave, mine, result);
    const auto end = Clock::now();
    std::ostringstream log;
    log << std::scientific << std::setprecision(8) << " bands=" << frame.bands
        << " channels=" << h.size() << " wave_gather=" << !borrow
        << " import_s=" << std::chrono::duration<double>(assembled - start).count()
        << " fold_s=" << timing.fold << " trace_s=" << timing.trace
        << " publish_s=" << std::chrono::duration<double>(end - ready).count()
        << " local_s=" << std::chrono::duration<double>(end - start).count();
    return log.str();
}

template std::string collinear_readout(const CollinearReadout<double>&, std::vector<ZoneVector>&);
template std::string collinear_readout(const CollinearReadout<ZoneScalar>&, std::vector<ZoneVector>&);

std::string zone_readout(const ZoneReadout& endpoint, std::vector<ZoneVector>& result,
                         const std::vector<ZoneVector>* snapshot_reference)
{
    const auto start = Clock::now();
    result.resize(endpoint.weights.nr);
    CurrentFrame frame;
    frame.bands = zone_occupied_count(endpoint.weights, endpoint.layout);
    ZoneWave::Map* map = endpoint.handoff ? &endpoint.handoff->column_maps[0] : nullptr;
    const ZoneWave wave(endpoint.layout, endpoint.weights.nr, endpoint.weights.nc, frame.bands,
                        0, endpoint.weights.nr, map);
    gather_zone_frame(endpoint, wave, frame);
    // ac::Result::h strictly owns H_eff for propagation/force history.
    // Strip H_hyb into frame.banks[0] (H_phys) for commutator velocity only,
    // and restore H_eff before returning the borrowed bank to the owner.
    const bool strip_hybrid = endpoint.electric_field_ry.norm2() > 0.0;
    const bool keep_h_eff = endpoint.handoff && endpoint.handoff->fast()
        && (endpoint.handoff->save_next || endpoint.handoff->columns[0].step == endpoint.handoff->q);
    const bool preserve_h_eff = strip_hybrid && keep_h_eff;
    std::vector<ZoneScalar> h_eff_values;
    if (preserve_h_eff)
    {
        h_eff_values = frame.banks[0].values;
        ++endpoint.handoff->counters.bank_copies;
    }
    if (strip_hybrid)
    {
        const std::array<const CurrentBank*, 3> r_banks = {&frame.banks[2], &frame.banks[3], &frame.banks[4]};
        strip_hybrid_bank(frame.banks[0], frame.banks[1], r_banks,
                          frame.lattice, frame.lat0, endpoint.electric_field_ry);
    }
    const auto assembled = Clock::now();
    CurrentTimes timing;
    std::vector<ZoneVector> mine;
    int failed = 0;
    try
    {
        mine = dual_current(frame, timing);
    }
    catch (const std::exception& e)
    {
        failed = 1;
        std::cerr << "Current k group at " << wave.first() << ": " << e.what() << std::endl;
    }
    Parallel_Reduce::reduce_all(failed);
    if (failed)
    {
        throw std::runtime_error("Zone current calculation failed");
    }
    const auto ready = Clock::now();
    publish(endpoint.layout, wave, mine, result);
    const auto end = Clock::now();
    // Sampling cannot make an otherwise valid current fail. The ordinary
    // readout has finished before any optional snapshot I/O.
    int sample = snapshot_reference != nullptr;
    Parallel_Reduce::reduce_max(sample);
    int missing = 0;
    if (sample)
    {
        if (snapshot_reference && snapshot_reference->size() == result.size())
        {
            try
            {
                save_frame(frame, wave.first(), *snapshot_reference, endpoint.cell.omega);
            }
            catch (const std::exception& e)
            {
                std::cerr << "Current sample: " << e.what() << std::endl;
                missing = 1;
            }
        }
        else
        {
            missing = 1;
        }
        Parallel_Reduce::reduce_all(missing);
    }
    auto* owner = endpoint.handoff;
    if (preserve_h_eff)
    {
        frame.banks[0].values.swap(h_eff_values);
    }
    if (owner && owner->active()) { owner->return_current(frame); }
    std::ostringstream log;
    log << std::scientific << std::setprecision(8) << " bands=" << frame.bands
        << " spin_group=" << timing.spin << " import_s=" << std::chrono::duration<double>(assembled - start).count()
        << " fold_s=" << timing.fold << " trace_s=" << timing.trace
        << " publish_s=" << std::chrono::duration<double>(end - ready).count()
        << " local_s=" << std::chrono::duration<double>(end - start).count();
    if (sample)
    {
        log << " sample=" << (missing ? "incomplete" : "saved");
    }
    return log.str();
}
} // namespace module_rt
#endif
