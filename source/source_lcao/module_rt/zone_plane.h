#ifndef MODULE_RT_ZONE_PLANE_H
#define MODULE_RT_ZONE_PLANE_H

#include "zone_map.h"
#include <memory>

namespace module_rt
{
// Optional transform for locally complete, x-fast rectangular k planes.
// Layout and FFT storage live for one geometry. H values never persist across trials.
class ZonePlane
{
  public:
    using Values = std::vector<ZoneScalar>;
    static std::unique_ptr<ZonePlane> create(int n, const ZoneMap& h,
                                             const std::vector<ZoneVector>& points, int threads,
                                             Values* workspace = nullptr);
    ~ZonePlane();
    int size() const;
    bool paired() const;
    void density(int start,Values&,const std::vector<Values>&,bool);
    void fold(int start, const Values& h, const std::vector<Values>& stage,
              const std::vector<Values>& arrival);
    ZoneScalar* stage(int local);
    const ZoneScalar* arrival(int local) const;

  private:
    friend class ZoneMath;
    void release_to(Values& workspace);
    struct Data;
    ZonePlane();
    std::unique_ptr<Data> data_;
};
} // namespace module_rt
#endif
