#ifndef MODULE_RT_ZONE_WAVE_H
#define MODULE_RT_ZONE_WAVE_H

#ifdef __MPI
#include "zone_map.h"
#include "source_base/module_parallel/para_world.h"
#include "source_psi/psi.h"
#include <memory>

namespace module_rt
{
// Redistribution between distributed AO rows / band columns and contiguous
// full-k owners. The inactive columns never participate in either direction.
class ZoneWave
{
  public:
    using Wave = psi::Psi<ZoneScalar>;
    static bool supports(const Parallel_Orbitals& layout, int nk, int bands, int occupied);
    ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied);
    // One spin channel within the host's combined k sequence.
    ZoneWave(const Parallel_Orbitals& layout, int nk, int bands, int occupied, int offset, int storage_nk);
    int first() const { return first_; }
    int count() const { return count_; }
    std::vector<ZoneScalar> gather(const Wave& wave) const;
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
    std::unique_ptr<Parallel::ParaWorld> world_;
    std::vector<std::vector<int>> maps_;
    Segments distributed_;
    Segments owned_;
};
}
#endif
#endif
