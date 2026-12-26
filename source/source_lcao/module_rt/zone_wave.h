#ifndef MODULE_RT_ZONE_WAVE_H
#define MODULE_RT_ZONE_WAVE_H

#ifdef __MPI
#include "zone_map.h"
#include "source_base/module_parallel/para_world.h"
#include "source_psi/psi.h"
#include <memory>
#include <vector>

namespace ModuleBase { class matrix; }
namespace module_rt
{
struct ZoneColumnMap;

// Redistribution between distributed AO rows / band columns and contiguous
// full-k owners. The exchange uses a common rectangular band extent.
class ZoneWave
{
  public:
    using Wave = psi::Psi<ZoneScalar>;
    static bool supports(const Parallel_Orbitals& layout, int nk, int bands, int occupied);
    ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied);
    // One spin channel within the host's combined k sequence.
    ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied, int offset, int storage_nk);
    using Map = std::shared_ptr<const ZoneColumnMap>;
    ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied, int offset, int storage_nk, Map* cache);
    bool reused_map() const { return reused_map_; }
    int first() const { return first_; }
    int count() const { return count_; }
    // Collective. Limit comparison and publication to each k's active prefix.
    // Gathering and all communication strides retain the constructor width.
    void limit_returns(const std::vector<int>& active_bands, const ModuleBase::matrix& weights);
    std::vector<ZoneScalar> gather(const Wave& wave) const;
    // Both exchanges fit in the idle column store on ordinary k owners.
    // The caller may supply less or no space. It is a destination only.
    std::vector<ZoneScalar> gather(const Wave& wave, std::vector<ZoneScalar>* staging) const;
    double return_columns(const std::vector<ZoneScalar>& input, Wave& wave, bool check) const;
    // The accepted density matrix already needed the occupied columns on every rank.
    void return_shared(const std::vector<ZoneScalar>& columns, Wave& wave) const;

  private:
    struct Segments
    {
        std::vector<int> counts;
        std::vector<int> offsets;
        int size = 0;
        void append(long long length);
    };
    ZoneScalar* base(const Wave& wave) const;
    void prepare(std::vector<ZoneScalar>& host, std::vector<ZoneScalar>& owner) const;
    int return_count(int k, const std::vector<int>& map) const;
    int nk_;
    int offset_;
    int storage_nk_;
    int bands_;
    int rows_;
    int cols_;
    int first_ = 0;
    int count_ = 0;
    int extent_ = 0;
    int active_ = 0;
    int basis_ = 0;
    std::vector<int> return_extents_;
    std::unique_ptr<Parallel::ParaWorld> world_;
    Map map_;
    bool reused_map_ = false;
    Segments distributed_;
    Segments owned_;
};
}
#endif
#endif
