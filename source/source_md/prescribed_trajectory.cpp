#include "prescribed_trajectory.h"
#include "source_cell/mdcell.h"
#include <cmath>
#include <fstream>
#include <stdexcept>

PrescribedTrajectory::PrescribedTrajectory(const std::string& path)
{
    std::ifstream input(path);
    std::string magic;
    int number = 0;
    input >> magic >> count_ >> number;
    if (!input || magic != "ABACUS_MD_TRAJECTORY_V1" || count_ <= 0 || number < 2)
    {
        throw std::runtime_error("Invalid prescribed trajectory header");
    }
    for (int f = 0; f < number; ++f)
    {
        int step = 0;
        input >> step;
        if (!input || step < 0 || frames_.count(step))
        {
            throw std::runtime_error("Invalid prescribed trajectory step");
        }
        auto& values = frames_[step];
        for (int i = 0; i < count_; ++i)
        {
            AtomFrame value;
            input >> value.type >> value.index;
            for (int d = 0; d < 3; ++d) { input >> value.position[d]; }
            for (int d = 0; d < 3; ++d) { input >> value.drift_velocity[d]; }
            for (int d = 0; d < 3; ++d) { input >> value.endpoint_velocity[d]; }
            if (!input || value.type < 0 || value.index < 0)
            {
                throw std::runtime_error("Invalid prescribed trajectory atom");
            }
            for (int d = 0; d < 3; ++d)
            {
                if (!std::isfinite(value.position[d]) || !std::isfinite(value.drift_velocity[d])
                    || !std::isfinite(value.endpoint_velocity[d]))
                {
                    throw std::runtime_error("Nonfinite prescribed trajectory");
                }
            }
            for (const auto& old : values)
            {
                if (old.type == value.type && old.index == value.index)
                {
                    throw std::runtime_error("Duplicate prescribed atom identity");
                }
            }
            values.push_back(value);
        }
    }
    std::string extra;
    if (input >> extra) { throw std::runtime_error("Trailing prescribed trajectory data"); }
}

const std::vector<PrescribedTrajectory::AtomFrame>& PrescribedTrajectory::frame(int step) const
{
    const auto found = frames_.find(step);
    if (found == frames_.end()) { throw std::runtime_error("Missing prescribed trajectory step"); }
    return found->second;
}

const PrescribedTrajectory::AtomFrame& PrescribedTrajectory::atom(int step, int type, long long index) const
{
    for (const auto& value : frame(step))
    {
        if (value.type == type && value.index == index) { return value; }
    }
    throw std::runtime_error("Missing prescribed trajectory atom");
}

void PrescribedTrajectory::check_start(const MDCell& cell, int step) const
{
    if (cell.nat() != count_) { throw std::runtime_error("Prescribed trajectory atom count mismatch"); }
    for (const auto& current : cell.owned_atoms())
    {
        const auto& expected = atom(step, current.type, current.type_index);
        for (int d = 0; d < 3; ++d)
        {
            const double difference = current.frac[d] - expected.position[d];
            if (std::abs(difference - std::round(difference)) > 1e-11
                || std::abs(current.vel[d] - expected.endpoint_velocity[d]) > 1e-11)
            {
                throw std::runtime_error("Prescribed trajectory does not match the initial ionic state");
            }
        }
    }
}

void PrescribedTrajectory::arrive(MDCell& cell, int step) const
{
    for (auto& current : cell.owned_atoms())
    {
        const auto& before = atom(step - 1, current.type, current.type_index);
        const auto& after = atom(step, current.type, current.type_index);
        current.displacement = after.position - before.position;
        current.frac += current.displacement;
        current.vel = after.drift_velocity;
    }
    cell.wrap_owned_positions();
}

void PrescribedTrajectory::finish(MDCell& cell, int step) const
{
    for (auto& current : cell.owned_atoms())
    {
        current.vel = atom(step, current.type, current.type_index).endpoint_velocity;
    }
}
