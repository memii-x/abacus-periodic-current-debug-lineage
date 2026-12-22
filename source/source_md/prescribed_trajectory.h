#ifndef ABACUS_PRESCRIBED_TRAJECTORY_H
#define ABACUS_PRESCRIBED_TRAJECTORY_H

#include "source_base/vector3.h"
#include <map>
#include <string>
#include <vector>

class MDCell;

// Cartesian velocities are Hartree atomic units; positions are unwrapped fractions.
class PrescribedTrajectory
{
  public:
    explicit PrescribedTrajectory(const std::string& path);
    void check_start(const MDCell& cell, int step) const;
    void arrive(MDCell& cell, int step) const;
    void finish(MDCell& cell, int step) const;

  private:
    struct AtomFrame
    {
        int type;
        long long index;
        ModuleBase::Vector3<double> position;
        ModuleBase::Vector3<double> drift_velocity;
        ModuleBase::Vector3<double> endpoint_velocity;
    };
    const std::vector<AtomFrame>& frame(int step) const;
    const AtomFrame& atom(int step, int type, long long index) const;
    int count_ = 0;
    std::map<int, std::vector<AtomFrame>> frames_;
};

#endif
