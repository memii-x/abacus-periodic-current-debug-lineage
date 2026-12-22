#include "traveling_frames.h"
#include "source_cell/unitcell.h"
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace module_rt
{
TravelingFrames::TravelingFrames(const std::string& path)
{
    std::ifstream input(path);
    std::string magic;
    int count = 0;
    input >> magic >> atoms_ >> count;
    if (!input || magic != "RT_VELOCITY_FRAMES_V1" || atoms_ <= 0 || count < 2)
    {
        throw std::invalid_argument("Invalid traveling velocity frame header");
    }
    for (int frame = 0; frame < count; ++frame)
    {
        int step = 0;
        input >> step;
        if (!input || step < 0 || frames_.count(step))
        {
            throw std::invalid_argument("Invalid traveling velocity frame index");
        }
        auto& records = frames_[step];
        records.resize(atoms_);
        for (int atom = 0; atom < atoms_; ++atom)
        {
            int identity = -1;
            input >> identity;
            auto& record = records[atom];
            ModuleBase::Vector3<double>* fields[] = {&record.position, &record.velocity,
                &record.acceleration, &record.midpoint_position, &record.midpoint_velocity,
                &record.midpoint_acceleration};
            for (auto* field : fields)
            {
                for (int d = 0; d < 3; ++d)
                {
                    input >> (*field)[d];
                    if (!input || !std::isfinite((*field)[d]))
                    {
                        throw std::invalid_argument("Invalid traveling velocity frame value");
                    }
                }
            }
            if (identity != atom) { throw std::invalid_argument("Traveling atom ordering differs"); }
        }
    }
    std::string extra;
    if (input >> extra) { throw std::invalid_argument("Trailing traveling velocity frame data"); }
}

TravelingFrame TravelingFrames::at(int step, const UnitCell& cell) const
{
    if (cell.nat != atoms_) { throw std::invalid_argument("Traveling frame atom count differs"); }
    const auto found = frames_.find(step);
    if (found == frames_.end()) { throw std::out_of_range("Missing traveling electronic frame"); }
    TravelingFrame result;
    result.endpoint.resize(atoms_);
    result.midpoint.resize(atoms_);
    for (int i = 0; i < atoms_; ++i)
    {
        const auto& record = found->second[i];
        const auto position = cell.get_tau(i) * cell.lat0;
        if ((position - record.position).norm() > 1.0e-9)
        {
            throw std::invalid_argument("Traveling rates and accepted nuclear geometry differ");
        }
        auto& end = result.endpoint[i];
        end.velocity = record.velocity;
        end.acceleration = record.acceleration;
        end.center_velocity = record.velocity;
        auto& mid = result.midpoint[i];
        mid.velocity = record.midpoint_velocity;
        mid.acceleration = record.midpoint_acceleration;
        mid.offset = record.midpoint_position - position;
        mid.center_velocity = cell.atoms[cell.iat2it[i]].vel[cell.iat2ia[i]];
    }
    return result;
}
}
