#ifndef MODULE_RT_ZONE_COLUMNS_H
#define MODULE_RT_ZONE_COLUMNS_H

#include "zone_current.h"

namespace module_rt
{
namespace zone_columns
{
int worker();
void product(char first, char second, int m, int n, int k,
             const ZoneScalar* a, const ZoneScalar* b, ZoneScalar* c);
std::vector<ZoneScalar> scalar_part(const CurrentBank& bank);
void split_columns(std::vector<ZoneScalar>& x, int dim, int bands, ZoneScalar* scratch);
} // namespace zone_columns
} // namespace module_rt
#endif
