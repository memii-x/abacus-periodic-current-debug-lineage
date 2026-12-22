#ifndef MODULE_RT_TRAVELING_FRAMES_H
#define MODULE_RT_TRAVELING_FRAMES_H

#include "source_hamilt/module_gint/traveling_phase.h"
#include <map>
#include <string>
#include <vector>

class UnitCell;
namespace module_rt
{
struct TravelingFrame
{
    std::vector<ModuleGint::TravelingRate> endpoint;
    std::vector<ModuleGint::TravelingRate> midpoint;
};

class TravelingFrames
{
  public:
    explicit TravelingFrames(const std::string& path);
    TravelingFrame at(int electronic_step, const UnitCell& cell) const;
  private:
    struct Atom
    {
        ModuleBase::Vector3<double> position;
        ModuleBase::Vector3<double> velocity;
        ModuleBase::Vector3<double> acceleration;
        ModuleBase::Vector3<double> midpoint_position;
        ModuleBase::Vector3<double> midpoint_velocity;
        ModuleBase::Vector3<double> midpoint_acceleration;
    };
    int atoms_ = 0;
    std::map<int, std::vector<Atom>> frames_;
};
}
#endif
