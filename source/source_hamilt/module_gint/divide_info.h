#pragma once

#include "biggrid_info.h"
#include "unitcell_info.h"
#include "localcell_info.h"
#include <vector>

namespace Parallel { class ParaWorld; }

namespace ModuleGint
{

class DivideInfo
{
    public:
    // constructor
    DivideInfo(
        int startidx_bx_old, int startidx_by_old, int startidx_bz_old,
        int nbx_old, int nby_old, int nbz_old,
        std::shared_ptr<const UnitCellInfo> unitcell_info, bool is_redivided = false);
    
    // getter functions
    std::shared_ptr<const LocalCellInfo> get_localcell_info() const { return localcell_info_; }
    bool get_is_redivided() const { return is_redivided_; }
    
#ifdef __MPI
    bool pair_slabs(const Parallel::ParaWorld& pool, const std::vector<int>& widths, int step);
    bool balance_boxes(const Parallel::ParaWorld& pool, const std::vector<int>& widths, int step, bool estimate_gain);
    const double* import_field(const double* fft) const;
    void import_field(const double* fft, double* local) const;
    double* begin_density() const;
    void export_density(double* fft) const;
    void export_density(const double* local, double* fft) const;
    int local_points() const;
    int transfer_planes() const;
    int fft_planes() const { return nbz_old_ * unitcell_info_->get_bgrid_info()->get_nmz(); }
    // After balancing, the owner of a working box need not be its FFT owner.
    // Validate the source slab that import_field and export_density access.
    bool matches_fft(int nx, int ny, int nz, int first, int planes, int points) const
    {
        const auto& cell = *unitcell_info_;
        const int depth = cell.get_bgrid_info()->get_nmz();
        return nx == cell.get_nmx() && ny == cell.get_nmy() && nz == cell.get_nmz()
            && startidx_bx_old_ == 0 && startidx_by_old_ == 0
            && nbx_old_ == cell.get_nbx() && nby_old_ == cell.get_nby()
            && first == startidx_bz_old_ * depth && planes == fft_planes()
            && planes > 0 && 1LL * nx * ny * planes == points;
    }
#endif

    private:
    // if the grid is redivided, is_redeiided_ is true
    bool is_redivided_;
    
    // the old start index of the local cell
    int startidx_bx_old_;
    int startidx_by_old_;
    int startidx_bz_old_;

    // the old number of big grids in the local cell
    int nbx_old_;
    int nby_old_;
    int nbz_old_;

    // the new start index of the local cell
    int startidx_bx_new_;
    int startidx_by_new_;
    int startidx_bz_new_;

    // the new number of big grids in the local cell
    int nbx_new_;
    int nby_new_;
    int nbz_new_;

    // the unitcell info
    std::shared_ptr<const UnitCellInfo> unitcell_info_;

    // the localcell info
    std::shared_ptr<const LocalCellInfo> localcell_info_;
#ifdef __MPI
    struct Exchange;
    std::shared_ptr<Exchange> exchange_;
#endif
};

}
