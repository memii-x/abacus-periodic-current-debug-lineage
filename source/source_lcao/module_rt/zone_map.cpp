#include "endpoint_banks.h"
#include "zone_map.h"
#include "zone_policy.h"
#include <iostream>
#include <sstream>

#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace
{
using Key = std::pair<int, int>;
using Image = std::array<int, 3>;

struct Extent
{
    int low = std::numeric_limits<int>::max();
    int high = -1;
    void add(int value, int basis)
    {
        if (value < 0 || value >= basis)
        {
            throw std::invalid_argument("Zone AO index outside basis");
        }
        low = std::min(low, value);
        high = std::max(high, value);
    }
};

struct Rectangle
{
    Key key;
    std::vector<int> rows;
    std::vector<int> cols;
    std::vector<Image> images;
};

struct GraphEntry
{
    Extent rows;
    Extent cols;
    std::map<Image, int> offsets;
};

std::vector<int> indices(const std::vector<int>& records, std::size_t& pos,
                         int count, int basis, Extent& extent)
{
    if (count <= 0 || count > basis)
    {
        throw std::invalid_argument("Invalid zone AO count");
    }
    std::vector<int> out;
    for (int i = 0; i < count; ++i)
    {
        const int ao = records.at(pos++);
        extent.add(ao, basis);
        out.push_back(ao);
    }
    return out;
}

void decode(int basis, const std::vector<int>& records, std::size_t& pos,
            std::map<Key, GraphEntry>& graph, std::vector<Rectangle>& tiles)
{
    const int npair = records.at(pos++);
    if (npair < 0)
    {
        throw std::invalid_argument("Invalid zone pair count");
    }
    for (int p = 0; p < npair; ++p)
    {
        Rectangle tile;
        tile.key.first = records.at(pos++);
        tile.key.second = records.at(pos++);
        GraphEntry& entry = graph[tile.key];
        const int rows = records.at(pos++);
        const int cols = records.at(pos++);
        const int nr = records.at(pos++);
        tile.rows = indices(records, pos, rows, basis, entry.rows);
        tile.cols = indices(records, pos, cols, basis, entry.cols);
        for (int r = 0; r < nr; ++r)
        {
            Image image;
            for (int& x : image)
            {
                x = records.at(pos++);
            }
            entry.offsets[image] = 0;
            tile.images.push_back(image);
        }
        tiles.push_back(std::move(tile));
    }
}

std::vector<ZonePair> assign_blocks(std::map<Key, GraphEntry>& graph, int basis, int& size, ZoneBasis kind)
{
    std::vector<ZonePair> blocks;
    std::map<int, std::pair<int,int>> ownership;
    for (auto& item : graph)
    {
        GraphEntry& entry = item.second;
        ZonePair block;
        block.row = entry.rows.low;
        block.col = entry.cols.low;
        block.rows = entry.rows.high - block.row + 1;
        block.cols = entry.cols.high - block.col + 1;
        const bool unpaired = (block.row | block.col | block.rows | block.cols) % 2 != 0;
        if ((kind == ZoneBasis::Spinor && unpaired) || entry.offsets.empty())
        {
            throw std::invalid_argument("Missing zone spin partner or translation");
        }
        for (int axis = 0; axis < 2; ++axis)
        {
            const int atom = axis ? item.first.second : item.first.first;
            const int start = axis ? block.col : block.row;
            const int length = axis ? block.cols : block.rows;
            const std::pair<int,int> span{start, length};
            if (ownership.count(atom) && ownership[atom] != span)
            {
                throw std::invalid_argument("Inconsistent zone atom ranges");
            }
            ownership[atom] = span;
        }
        block.offset = size;
        for (auto& row : entry.offsets)
        {
            if (block.rows > (std::numeric_limits<int>::max() - size) / block.cols)
            {
                throw std::overflow_error("Zone graph exceeds MPI element count");
            }
            row.second = size;
            size += block.rows * block.cols;
            const Image& r = row.first;
            block.images.emplace_back(r[0], r[1], r[2]);
        }
        blocks.push_back(std::move(block));
    }
    std::vector<int> used(basis);
    for (const auto& item : ownership)
    {
        const auto& span = item.second;
        for (int j = 0; j < span.second; ++j)
        {
            if (++used[span.first + j] != 1)
            {
                throw std::invalid_argument("Overlapping zone atom ranges");
            }
        }
    }
    return blocks;
}
} // namespace

ZoneMap::ZoneMap(int basis, const std::vector<int>& records, int rank)
    : ZoneMap(basis, records, rank, ZoneBasis::Spinor)
{
}

ZoneMap::ZoneMap(int basis, const std::vector<int>& records, int rank, ZoneBasis kind)
    : kind_(kind)
{
    std::map<Key, GraphEntry> graph;
    std::vector<Rectangle> tiles;
    std::vector<int> counts;
    std::size_t pos = 0;
    while (pos < records.size())
    {
        counts.push_back(records.at(pos++));
        decode(basis, records, pos, graph, tiles);
    }
    if (rank < 0 || rank >= static_cast<int>(counts.size()))
    {
        throw std::invalid_argument("Missing zone rank");
    }
    int total = 0;
    pairs_ = assign_blocks(graph, basis, total, kind);
    std::vector<unsigned char> seen(total);
    permutation_.reserve(total);
    for (const Rectangle& tile : tiles)
    {
        const GraphEntry& entry = graph.at(tile.key);
        const int stride = entry.cols.high - entry.cols.low + 1;
        for (const Image& image : tile.images)
        {
            const int offset = entry.offsets.at(image);
            for (int i : tile.rows)
            {
                for (int j : tile.cols)
                {
                    const int index = offset + (i - entry.rows.low) * stride + (j - entry.cols.low);
                    if (seen[index]++)
                    {
                        throw std::invalid_argument("Duplicate zone AO coefficient");
                    }
                    permutation_.push_back(index);
                }
            }
        }
    }
    long long sum = 0;
    for (int i = 0; i < static_cast<int>(counts.size()); ++i)
    {
        if (counts[i] < 0 || sum + counts[i] > total)
        {
            throw std::invalid_argument("Invalid zone segment");
        }
        if (i == rank)
        {
            begin_ = static_cast<int>(sum);
            length_ = counts[i];
        }
        sum += counts[i];
    }
    if (sum != total || static_cast<int>(permutation_.size()) != total)
    {
        throw std::invalid_argument("Incomplete zone graph");
    }
}

int ZoneMap::size() const
{
    return static_cast<int>(permutation_.size());
}

void ZoneMap::unpack(const std::vector<ZoneScalar>& values, std::vector<ZoneScalar>& out) const
{
    if (values.size() != permutation_.size())
    {
        throw std::invalid_argument("Zone operator length");
    }
    out.resize(values.size());
    // The checked AO permutation gives each destination exactly one writer.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(values.size() >= 65536)
#endif
    for (int i = 0; i < static_cast<int>(values.size()); ++i)
    {
        out[permutation_[i]] = values[i];
    }
}

void ZoneMap::unpack_real(const std::vector<double>& values, std::vector<ZoneScalar>& out) const
{
    if (values.size() != permutation_.size())
    {
        throw std::invalid_argument("Real zone operator length");
    }
    out.resize(values.size());
    // The constructor verifies that every destination occurs exactly once.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(values.size() >= 65536)
#endif
    for (int i = 0; i < static_cast<int>(values.size()); ++i)
    {
        out[permutation_[i]] = ZoneScalar(values[i], 0.0);
    }
}

bool ZoneMap::collect_changes(const std::vector<double>& previous, const std::vector<double>& current,
                              ZoneChanges& changes) const
{
    changes.spans.clear();
    changes.values.clear();
    if (previous.size() != current.size() || current.size() != static_cast<std::size_t>(length_)) { return false; }

    // Compare bit patterns, including signed zeros. Merge adjacent changed
    // chunks, but keep tasks short enough to distribute the final scatter.
    constexpr int width = 16;
    constexpr int limit = 1024;
    int run = 0;
    for (int first = 0; first < length_; )
    {
        const int count = std::min(width, length_ - first);
        const int end = first + count;
        const auto* source = current.data() + first;
        const auto* old = previous.data() + first;
        const auto bytes = count * sizeof(double);
        if (std::memcmp(source, old, bytes) == 0)
        {
            run = 0;
        }
        else
        {
            if (run == 0 || run >= limit)
            {
                const int offset = begin_ + first;
                changes.spans.push_back(offset);
                changes.spans.push_back(0);
                run = 0;
            }
            run += count;
            changes.spans.back() = run;
            const auto* last = current.data() + end;
            changes.values.insert(changes.values.end(), source, last);
        }
        first = end;
    }
    return true;
}

void ZoneMap::apply_changes(ZoneChanges changes, std::vector<ZoneScalar>& out) const
{
    auto& ranges = changes.spans;
    if (ranges.size() % 2 || out.size() != permutation_.size())
    {
        throw std::invalid_argument("Invalid real operator update shape");
    }
    // Ascending, disjoint sources also imply disjoint destinations. Validate
    // the entire stream before changing any part of the previous operator.
    const std::size_t count = ranges.size() / 2;
    // Store cumulative ends in the consumed headers. No allocation between
    // the final collective and the sweep.
    int total = 0;
    int end = 0;
    for (std::size_t j = 0; j < count; ++j)
    {
        const int first = ranges[2 * j];
        const int n = ranges[2 * j + 1];
        if (first < end || n < 1 || n > size() - first)
        {
            throw std::invalid_argument("Overlapping or invalid real operator update");
        }
        end = first + n;
        total += n;
        ranges[2 * j + 1] = total;
    }
    if (static_cast<std::size_t>(total) != changes.values.size())
    {
        throw std::invalid_argument("Incomplete real operator update");
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(changes.values.size() >= 65536)
#endif
    for (std::size_t j = 0; j < count; ++j)
    {
        const int first = ranges[2 * j];
        const int offset = j ? ranges[2 * j - 1] : 0;
        const int n = ranges[2 * j + 1] - offset;
        for (int i = 0; i < n; ++i)
        {
            out[permutation_[first + i]] = ZoneScalar(changes.values[offset + i], 0.0);
        }
    }
}

bool ZoneMap::matches_local(const std::vector<ZoneScalar>& global, const std::vector<ZoneScalar>& local) const
{
    if (global.size() != permutation_.size() || local.size() != std::size_t(length_)) { return false; }
    for (int i = 0; i < length_; ++i)
    {
        if (global[permutation_[begin_ + i]] != local[i]) { return false; }
    }
    return true;
}

void ZoneMap::extract_real(const std::vector<ZoneScalar>& global, std::vector<double>& local) const
{
    if (global.size() != permutation_.size()) { throw std::invalid_argument("Endpoint length"); }
    local.resize(length_);
    for (int i = 0; i < length_; ++i)
    {
        const auto value = global[permutation_[begin_+i]];
        if (value.imag() != 0.0) { throw std::invalid_argument("Expected real scalar endpoint"); }
        local[i] = value.real();
    }
}

void ZoneMap::extract(const std::vector<double>& global, std::vector<double>& local) const
{
    if (global.size() != permutation_.size())
    {
        throw std::invalid_argument("Zone feedback length");
    }
    local.resize(length_);
    for (int i = 0; i < length_; ++i)
    {
        local[i] = global[permutation_[begin_ + i]];
    }
}

void ZoneMap::extract_complex(const std::vector<ZoneScalar>& global, std::vector<ZoneScalar>& local) const
{
    if (global.size() != permutation_.size())
    {
        throw std::invalid_argument("Zone complex feedback length");
    }
    local.resize(length_);
    for (int i = 0; i < length_; ++i)
    {
        local[i] = global[permutation_[begin_ + i]];
    }
}

#ifdef __MPI
namespace
{
bool real_banks()
{
    const char* mode = std::getenv("ABACUS_RT_BANK");
    return zone_policy::selected(mode, "real", zone_policy::automatic());
}

// A permutation depends only on the complete rank-ordered AO description.
// No pointers, communicator or operator values survive from an earlier call.
struct RecentGraphs
{
    struct Entry
    {
        int rank = -1;
        int basis = 0;
        std::vector<int> keys;
        std::shared_ptr<const ZoneMap> map;
    };
    // H and S can have different image sets. A rebuilt layout may evict
    // either entry without invalidating a live map on the previous endpoint.
    std::array<Entry, 2> entries;
    int recent = 0;

    std::shared_ptr<const ZoneMap> lookup(int n, int owner, std::vector<int> records, ZoneBasis kind)
    {
        for (int j = 0; j < 2; ++j)
        {
            const auto& entry = entries[j];
            if (entry.map && entry.rank == owner && entry.basis == n
                && entry.map->kind() == kind && entry.keys == records)
            {
                recent = j;
                return entry.map;
            }
        }
        auto next = std::make_shared<const ZoneMap>(n, records, owner, kind);
        recent = 1 - recent;
        auto& entry = entries[recent];
        entry.keys = std::move(records);
        entry.basis = n;
        entry.rank = owner;
        entry.map = next;
        return next;
    }
};

template<class T>
std::vector<int> describe(const hamilt::HContainer<T>& bank, const Parallel_Orbitals& pv)
{
    const int npair = bank.size_atom_pairs();
    std::vector<int> record{0, 0};
    long long length = 0;
    int invalid = bank.get_current_R() != -1 || bank.get_paraV() != &pv;
    for (int p = 0; p < npair && !invalid; ++p)
    {
        const auto& pair = bank.get_atom_pair(p);
        const int rows = pair.get_row_size();
        const int cols = pair.get_col_size();
        const int nr = static_cast<int>(pair.get_R_size());
        if (!rows || !cols || !nr)
        {
            continue;
        }
        if (pair.get_begin_row() < 0 || pair.get_begin_col() < 0
            || pair.get_begin_row() > pv.nrow - rows || pair.get_begin_col() > pv.ncol - cols)
        {
            invalid = 1;
            break;
        }
        ++record[1];
        record.insert(record.end(), {pair.get_atom_i(), pair.get_atom_j(), rows, cols, nr});
        for (int i = 0; i < rows; ++i)
        {
            record.push_back(pv.local2global_row(pair.get_begin_row() + i));
        }
        for (int j = 0; j < cols; ++j)
        {
            record.push_back(pv.local2global_col(pair.get_begin_col() + j));
        }
        for (int r = 0; r < nr; ++r)
        {
            const ZoneImage image = pair.get_R_index(r);
            record.insert(record.end(), {image.x, image.y, image.z});
            invalid |= pair.get_pointer(r) == nullptr;
        }
        length += static_cast<long long>(rows) * cols * nr;
    }
    invalid |= length > std::numeric_limits<int>::max() || std::size_t(length) != bank.get_nnr();
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, pv.comm());
    if (rejected)
    {
        throw std::invalid_argument("Zone projection requires full local R blocks");
    }
    record[0] = static_cast<int>(length);
    return record;
}
} // namespace

template<class T>
ZoneLayout<T>::ZoneLayout(const hamilt::HContainer<T>& local, const Parallel_Orbitals& layout)
    : ZoneLayout(local, layout, ZoneBasis::Spinor)
{
}

template<class T>
ZoneLayout<T>::ZoneLayout(const hamilt::HContainer<T>& local, const Parallel_Orbitals& layout, ZoneBasis kind)
    : layout_(layout)
{
    local_keys_ = describe(local, layout_);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout_.comm(), size, rank);
    auto records = Parallel_Reduce::allgather_comm(local_keys_, layout_.comm());
    const int n = layout_.get_global_row_size();
    if (real_banks())
    {
        static thread_local RecentGraphs previous;
        map_ = previous.lookup(n, rank, std::move(records), kind);
        return;
    }
    map_ = std::make_shared<const ZoneMap>(n, records, rank, kind);
}

template<class T>
void ZoneLayout<T>::validate(const hamilt::HContainer<T>& local) const
{
    const int changed = describe(local, layout_) != local_keys_;
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&changed, &rejected, 1, MPI_MAX, layout_.comm());
    if (rejected)
    {
        throw std::invalid_argument("R layout changed inside zone interval");
    }
}

template<class T>
void ZoneLayout<T>::validate_complex(const hamilt::HContainer<ZoneScalar>& local) const
{
    const int changed = describe(local, layout_) != local_keys_;
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&changed, &rejected, 1, MPI_MAX, layout_.comm());
    if (rejected)
    {
        throw std::invalid_argument("Complex spinor R layout differs from zone density graph");
    }
}

template<class T>
std::vector<T> ZoneLayout<T>::values(const hamilt::HContainer<T>& local) const
{
    validate(local);
    std::vector<T> packed;
    packed.reserve(local_keys_.front());
    for (int p = 0; p < local.size_atom_pairs(); ++p)
    {
        const auto& pair = local.get_atom_pair(p);
        const int n = pair.get_size();
        if (!n)
        {
            continue;
        }
        for (std::size_t j = 0; j < pair.get_R_size(); ++j)
        {
            const T* a = pair.get_pointer(j);
            packed.insert(packed.end(), a, a + n);
        }
    }
    return packed;
}

template<class T>
std::vector<ZoneScalar> ZoneLayout<T>::values_complex(const hamilt::HContainer<ZoneScalar>& local) const
{
    validate_complex(local);
    std::vector<ZoneScalar> packed;
    packed.reserve(local_keys_.front());
    for (int p = 0; p < local.size_atom_pairs(); ++p)
    {
        const auto& pair = local.get_atom_pair(p);
        const int n = pair.get_size();
        if (!n)
        {
            continue;
        }
        for (std::size_t j = 0; j < pair.get_R_size(); ++j)
        {
            const ZoneScalar* a = pair.get_pointer(j);
            packed.insert(packed.end(), a, a + n);
        }
    }
    return packed;
}

template<>
void ZoneLayout<ZoneScalar>::gather(const hamilt::HContainer<ZoneScalar>& local,
                                     std::vector<ZoneScalar>& out) const
{
    const auto packed = values(local);
    const auto gathered = Parallel_Reduce::allgather_comm(packed, layout_.comm());
    map_->unpack(gathered, out);
}

template<>
void ZoneLayout<double>::gather(const hamilt::HContainer<double>& local, std::vector<ZoneScalar>& out) const
{
    const auto real = values(local);
    int exchange_real = map_->kind() == ZoneBasis::Scalar && real_banks();
    if (map_->kind() == ZoneBasis::Scalar)
    {
        // MPI type signatures must agree even with dissimilar rank environments.
        Parallel_Reduce::reduce_comm_in_place(&exchange_real, 1, MPI_MIN, layout_.comm());
    }
    if (exchange_real)
    {
        map_->unpack_real(Parallel_Reduce::allgather_comm(real, layout_.comm()), out);
        return;
    }
    const std::vector<ZoneScalar> packed(real.begin(), real.end());
    const auto gathered = Parallel_Reduce::allgather_comm(packed, layout_.comm());
    map_->unpack(gathered, out);
}

template<class T>
void ZoneLayout<T>::distribute(std::vector<double>& contributions, std::vector<double>& local) const
{
    const int size = map_->size();
    Parallel_Reduce::reduce_comm_in_place(contributions.data(), size, MPI_SUM, layout_.comm());
    map_->extract(contributions, local);
}

template<class T>
void ZoneLayout<T>::distribute_complex(const std::vector<ZoneScalar>& contributions,
                                       std::vector<ZoneScalar>& local) const
{
    const int size = map_->size();
    if (contributions.size() != static_cast<std::size_t>(size))
    {
        throw std::invalid_argument("Zone complex contribution length");
    }
    std::vector<ZoneScalar> summed(size);
    if (size > 0)
    {
        Parallel_Reduce::reduce_comm(contributions.data(), summed.data(), size, MPI_SUM, layout_.comm());
    }
    map_->extract_complex(summed, local);
}

template class ZoneLayout<ZoneScalar>;
template class ZoneLayout<double>;
#endif

#ifdef __MPI
void EndpointBanks::save(Kind kind, const ZoneLayout<double>& mapping,
                         std::vector<ZoneScalar>& values, int step)
{
    auto& entry = get(kind);
    entry.keys = mapping.keys();
    entry.bank.pairs = mapping.graph().pairs();
    mapping.graph().extract_real(values, entry.local);
    entry.bank.values = std::move(values);
    entry.step = step;
}

template<class T>
bool EndpointBanks::take(Kind kind, Use use, const hamilt::HContainer<T>& local,
                         const Parallel_Orbitals& layout, CurrentBank& target)
{
    auto* owner = active();
    if (!owner) { return false; }
    auto& entry = owner->get(kind);
    // The driver has one pool and one band group for its whole lifetime.
    // Check all AO permutations and image translations, then all values.
    const auto keys = describe(local, layout);
    int hit = !entry.bank.values.empty() && entry.keys == keys && entry.local.size() == local.get_nnr();
    std::size_t offset = 0;
    for (int i = 0; hit && i < local.size_atom_pairs(); ++i)
    {
        const auto& pair = local.get_atom_pair(i);
        const int size = pair.get_size();
        if (!size) { continue; }
        for (int r = 0; hit && r < pair.get_R_size(); ++r)
        {
            const auto* p = pair.get_pointer(r);
            hit = std::equal(p, p+size, entry.local.begin()+offset);
            offset += size;
        }
    }
    Parallel_Reduce::reduce_comm_in_place(&hit, 1, MPI_MIN, layout.comm());
    if (layout.get_coord_row() == 0 && layout.get_coord_col() == 0)
    {
        const char* name = use == Use::Current ? "current" : use == Use::Force ? "force" : "history";
        std::ostringstream log;
        log << "RT_BANK_REUSE step=" << entry.step << " use=" << name
            << " kind=" << (kind == Kind::H ? "H" : "S") << " hit=" << hit
            << " elements=" << entry.bank.values.size() << '\n';
        std::cout << log.str();
    }
    if (hit) { target = std::move(entry.bank); }
    return hit != 0;
}

template bool EndpointBanks::take<double>(Kind, Use, const hamilt::HContainer<double>&,
                                           const Parallel_Orbitals&, CurrentBank&);
template bool EndpointBanks::take<ZoneScalar>(Kind, Use, const hamilt::HContainer<ZoneScalar>&,
                                               const Parallel_Orbitals&, CurrentBank&);
#endif

} // namespace module_rt
