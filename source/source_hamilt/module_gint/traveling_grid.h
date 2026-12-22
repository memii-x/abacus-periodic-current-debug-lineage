#ifndef MODULE_GINT_TRAVELING_GRID_H
#define MODULE_GINT_TRAVELING_GRID_H

#include <complex>
#include <memory>
#include <vector>

namespace hamilt { template<class T> class HContainer; }
namespace ModuleGint
{
class GintInfo;
struct TravelingRate;

class TravelingGrid
{
  public:
    using Complex = std::complex<double>;
    using Bank = hamilt::HContainer<Complex>;
    enum Channel { Overlap, Kinetic, PositionX, PositionY, PositionZ,
                   MomentumX, MomentumY, MomentumZ, Connection, Channels };

    TravelingGrid(const GintInfo& grid, const std::vector<TravelingRate>& rates,
                  bool connection_only);
    ~TravelingGrid();
    void geometry(Channel channel, Bank& destination) const;
    void potential(const double* local_potential, Bank& destination) const;
    void density(const Bank& complex_density, double* local_density) const;

  private:
    struct Data;
    std::unique_ptr<Data> data_;
};
}
#endif
