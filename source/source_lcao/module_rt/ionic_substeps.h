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
        Image previous;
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
            endpoints_[a] = {atom.taud[ia], atom.tau[ia], atom.dis[ia], atom.boundary_shift[ia], Image(0,0,0)};
        }
    }
    IonicSubsteps(const IonicSubsteps&) = delete;
    IonicSubsteps& operator=(const IonicSubsteps&) = delete;
    void arrive(int j)
    {
        for (int a = 0; a < static_cast<int>(endpoints_.size()); ++a)
        {
            auto& atom = cell_.atoms[cell_.iat2it[a]];
            const int ia = cell_.iat2ia[a];
            Endpoint& saved = endpoints_[a];
            for (int k = 0; k < 3; ++k)
            {
                int image = 0;
                atom.taud[ia][k] = substep_coordinate(saved.frac[k], saved.drift[k], saved.shift[k], j, count_, image);
                atom.boundary_shift[ia][k] = image - saved.previous[k];
                saved.previous[k] = image;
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
