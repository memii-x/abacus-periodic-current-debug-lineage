#pragma once
#include "source_cell/unitcell.h"
#include <cmath>
#include <vector>

namespace module_rt
{
// MD has already performed one Verlet drift. Its wrap convention is
// end = start + drift + shift. Evaluate intermediate points from the end
// without accumulating roundoff or mistaking a cell crossing for velocity.
inline double substep_coordinate(double end, double drift, int shift, int j, int count, int& image)
{
    if (j == count)
    {
        image = shift;
        return end;
    }
    const double unwrapped = (end - shift) - drift * (double(count-j) / count);
    image = -static_cast<int>(std::floor(unwrapped));
    const double wrapped = unwrapped + image;
    if (wrapped == 1.0)
    {
        --image;
        return 0.0;
    }
    return wrapped;
}

// A repeated arrival must transport the same Bloch phase, even when the
// last visit was to a different image or the same substep.
inline double substep_arrival(double end, double drift, int shift, int j, int count, int& crossing)
{
    int image = 0;
    int previous = 0;
    const double coordinate = substep_coordinate(end, drift, shift, j, count, image);
    if (j > 1) { substep_coordinate(end, drift, shift, j - 1, count, previous); }
    crossing = image - previous;
    return coordinate;
}

class IonicSubsteps
{
    using Vec = ModuleBase::Vector3<double>;
    using Image = ModuleBase::Vector3<int>;
    struct Endpoint
    {
        Vec frac;
        Vec cart;
        Vec drift;
        Image shift;
    };
  public:
    IonicSubsteps(UnitCell& cell, int count) : cell_(cell), count_(count)
    {
        if (count <= 1) { return; }
        endpoints_.resize(cell.nat);
        for (int a = 0; a < cell.nat; ++a)
        {
            const auto& atom = cell.atoms[cell.iat2it[a]];
            const int ia = cell.iat2ia[a];
            endpoints_[a] = {atom.taud[ia], atom.tau[ia], atom.dis[ia], atom.boundary_shift[ia]};
        }
    }
    IonicSubsteps(const IonicSubsteps&) = delete;
    IonicSubsteps& operator=(const IonicSubsteps&) = delete;
    bool crosses(int j) const
    {
        for (const auto& saved : endpoints_)
        {
            for (int k = 0; k < 3; ++k)
            {
                int crossing = 0;
                substep_arrival(saved.frac[k], saved.drift[k], saved.shift[k], j, count_, crossing);
                if (crossing != 0) { return true; }
            }
        }
        return false;
    }
    void arrive(int j)
    {
        for (int a = 0; a < static_cast<int>(endpoints_.size()); ++a)
        {
            auto& atom = cell_.atoms[cell_.iat2it[a]];
            const int ia = cell_.iat2ia[a];
            const Endpoint& saved = endpoints_[a];
            for (int k = 0; k < 3; ++k)
            {
                atom.taud[ia][k] = substep_arrival(saved.frac[k], saved.drift[k], saved.shift[k],
                                                   j, count_, atom.boundary_shift[ia][k]);
            }
            atom.dis[ia] = saved.drift * (1.0/count_);
            atom.tau[ia] = j == count_ ? saved.cart : atom.taud[ia] * cell_.latvec;
        }
        cell_.ionic_position_updated = true;
    }
    ~IonicSubsteps()
    {
        for (int a = 0; a < static_cast<int>(endpoints_.size()); ++a)
        {
            auto& atom = cell_.atoms[cell_.iat2it[a]];
            const int ia = cell_.iat2ia[a];
            const Endpoint& saved = endpoints_[a];
            atom.taud[ia] = saved.frac;
            atom.tau[ia] = saved.cart;
            atom.dis[ia] = saved.drift;
            atom.boundary_shift[ia] = saved.shift;
        }
    }
  private:
    UnitCell& cell_;
    int count_;
    std::vector<Endpoint> endpoints_;
};
} // namespace module_rt
