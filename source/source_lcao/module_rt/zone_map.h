#ifndef MODULE_RT_ZONE_MAP_H
#define MODULE_RT_ZONE_MAP_H

#include "source_base/vector3.h"

#include <complex>
#include <memory>
#include <vector>

class Parallel_Orbitals;
namespace hamilt { template<class T> class HContainer; }

namespace module_rt
{
using ZoneScalar = std::complex<double>;
using ZoneImage = ModuleBase::Vector3<int>;
using ZoneVector = ModuleBase::Vector3<double>;

enum class ZoneBasis { Spinor, Scalar };

struct ZonePair
{
    int row;
    int col;
    int rows;
    int cols;
    int offset;
    std::vector<ZoneImage> images;
};

// Pairs of (offset in the original rank-ordered stream, length). Values
// are replacements, never floating point differences.
struct ZoneChanges
{
    std::vector<int> spans;
    std::vector<double> values;
};

// Global atom-pair blocks are row-major inside each R. The permutation
// maps a rank-ordered stream of local AO rectangles to this canonical order.
class ZoneMap
{
  public:
    ZoneMap() = default;
    ZoneMap(int basis, const std::vector<int>& records, int rank);
    ZoneMap(int basis, const std::vector<int>& records, int rank, ZoneBasis kind);
    ZoneBasis kind() const { return kind_; }
    int size() const;
    const std::vector<ZonePair>& pairs() const { return pairs_; }
    void unpack(const std::vector<ZoneScalar>& values, std::vector<ZoneScalar>& out) const;
    void unpack_real(const std::vector<double>& values, std::vector<ZoneScalar>& out) const;
    void extract(const std::vector<double>& global, std::vector<double>& local) const;
    void extract_complex(const std::vector<ZoneScalar>& global, std::vector<ZoneScalar>& local) const;
    bool collect_changes(const std::vector<double>& previous, const std::vector<double>& current,
                         ZoneChanges& changes) const;
    void apply_changes(ZoneChanges changes, std::vector<ZoneScalar>& out) const;
    bool matches_local(const std::vector<ZoneScalar>& global, const std::vector<ZoneScalar>& local) const;
    void extract_real(const std::vector<ZoneScalar>& global, std::vector<double>& local) const;

  private:
    ZoneBasis kind_ = ZoneBasis::Spinor;
    std::vector<ZonePair> pairs_;
    std::vector<int> permutation_;
    int begin_ = 0;
    int length_ = 0;
};

#ifdef __MPI
// H, S and the Pauli density have distinct graphs. Always build their
// mappings from the actual host objects, including after image transport.
template<class T> class ZoneLayout
{
  public:
    ZoneLayout(const hamilt::HContainer<T>& local, const Parallel_Orbitals& layout);
    ZoneLayout(const hamilt::HContainer<T>& local, const Parallel_Orbitals& layout, ZoneBasis kind);
    const ZoneMap& graph() const { return *map_; }
    const std::vector<int>& keys() const { return local_keys_; }
    void validate(const hamilt::HContainer<T>& local) const;
    void validate_complex(const hamilt::HContainer<ZoneScalar>& local) const;
    void gather(const hamilt::HContainer<T>& local, std::vector<ZoneScalar>& out) const;
    void distribute(std::vector<double>& contributions, std::vector<double>& local) const;
    void distribute_complex(const std::vector<ZoneScalar>& contributions, std::vector<ZoneScalar>& local) const;
    std::vector<T> values(const hamilt::HContainer<T>& local) const;
    std::vector<ZoneScalar> values_complex(const hamilt::HContainer<ZoneScalar>& local) const;

  private:
    const Parallel_Orbitals& layout_;
    std::vector<int> local_keys_;
    std::shared_ptr<const ZoneMap> map_;
};
#endif
} // namespace module_rt
#endif
