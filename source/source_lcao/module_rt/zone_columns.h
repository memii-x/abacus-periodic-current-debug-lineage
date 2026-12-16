#ifndef MODULE_RT_ZONE_COLUMNS_H
#define MODULE_RT_ZONE_COLUMNS_H

#include "zone_current.h"

namespace module_rt
{
namespace zone_columns
{
// Current and overlap force run one after the other on the calling thread.
// Lend storage, never matrix contents, for one contraction at a time.
class ColumnStorage
{
  public:
    ColumnStorage(std::size_t elements, bool scalar);
    ~ColumnStorage();
    ColumnStorage(const ColumnStorage&) = delete;
    ColumnStorage& operator=(const ColumnStorage&) = delete;
    std::vector<ZoneScalar>& values() { return data_; }
    void clear(std::size_t length);

  private:
    bool reuse_;
    std::vector<ZoneScalar> data_;
};

int worker();
void product(char first, char second, int m, int n, int k,
             const ZoneScalar* a, const ZoneScalar* b, ZoneScalar* c);
std::vector<ZoneScalar> scalar_part(const CurrentBank& bank);
void split_columns(std::vector<ZoneScalar>& x, int dim, int bands, ZoneScalar* scratch);
} // namespace zone_columns
} // namespace module_rt
#endif
