#ifndef REAL_SPACE_HS_HISTORY_H
#define REAL_SPACE_HS_HISTORY_H

#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_lcao/module_rt/td_folding.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

namespace module_rt
{
// Own values, not wrappers over HamiltLCAO's mutable spin buffers. The saved
// electronic step describes chronology; folding phase is supplied separately.
template <typename TR>
class RealSpaceHSHistory
{
  public:
    void capture(const std::vector<hamilt::HContainer<TR>*>& hr,
                 const hamilt::HContainer<TR>& sr,
                 const int electronic_step)
    {
        if (hr.empty() || electronic_step < 0 || electronic_step < step_)
        {
            throw std::invalid_argument("Invalid chronological real-space H/S snapshot");
        }
        std::vector<std::unique_ptr<hamilt::HContainer<TR>>> copies;
        for (const auto* spin_hr : hr)
        {
            if (spin_hr == nullptr)
            {
                throw std::invalid_argument("Missing spin Hamiltonian in H/S snapshot");
            }
            copies.push_back(copy_values(*spin_hr));
        }
        auto overlap = copy_values(sr);
        hr_.swap(copies);
        sr_.swap(overlap);
        step_ = electronic_step;
    }

    bool ready() const { return sr_ != nullptr; }
    int electronic_step() const { return step_; }
    std::size_t spin_count() const { return hr_.size(); }

    // Build coverage from the owned chronological topology, not the current
    // Hamiltonian's neighbour list. lattice_phase[j] is A dot a_j * lat0.
    std::map<ModuleBase::Vector3<int>, std::complex<double>> phase_map(
        const ModuleBase::Vector3<double>& lattice_phase) const
    {
        if (!ready() || !std::isfinite(lattice_phase.x)
            || !std::isfinite(lattice_phase.y) || !std::isfinite(lattice_phase.z))
        {
            throw std::invalid_argument("Invalid real-space H/S history phase request");
        }
        std::map<ModuleBase::Vector3<int>, std::complex<double>> phase;
        const auto append = [&](const hamilt::HContainer<TR>& matrix)
        {
            for (int i = 0; i < matrix.size_atom_pairs(); ++i)
            {
                const auto& pair = matrix.get_atom_pair(i);
                for (int j = 0; j < pair.get_R_size(); ++j)
                {
                    const auto r = pair.get_R_index(j);
                    const double argument = lattice_phase.x * r.x
                        + lattice_phase.y * r.y + lattice_phase.z * r.z;
                    if (!std::isfinite(argument))
                    {
                        throw std::invalid_argument("Nonfinite real-space H/S history phase");
                    }
                    phase[r] = std::polar(1.0, argument);
                }
            }
        };
        for (const auto& matrix : hr_)
        {
            append(*matrix);
        }
        append(*sr_);
        return phase;
    }

    void fold(const std::size_t spin,
              const ModuleBase::Vector3<double>& kvec,
              const ModuleBase::Vector3<double>& phase_A,
              const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
              const int leading_dimension,
              const int layout,
              std::vector<std::complex<double>>& h,
              std::vector<std::complex<double>>& s) const
    {
        if (!ready() || spin >= hr_.size() || leading_dimension <= 0
            || (layout != 0 && layout != 1) || h.size() != s.size())
        {
            throw std::invalid_argument("Invalid real-space H/S folding request");
        }
        // Precheck outside folding_HR_td's OpenMP region: a missing key must
        // throw normally, not terminate from a worker after partial writes.
        validate_phase(*hr_[spin], phase);
        validate_phase(*sr_, phase);
        validate_buffer(*hr_[spin], leading_dimension, layout, h.size());
        validate_buffer(*sr_, leading_dimension, layout, s.size());
        std::fill(h.begin(), h.end(), std::complex<double>(0.0, 0.0));
        std::fill(s.begin(), s.end(), std::complex<double>(0.0, 0.0));
        folding_HR_td(*hr_[spin], h.data(), kvec, phase_A, phase, leading_dimension, layout);
        folding_HR_td(*sr_, s.data(), kvec, phase_A, phase, leading_dimension, layout);
    }

  private:
    static void validate_buffer(const hamilt::HContainer<TR>& matrix,
                                const int leading_dimension,
                                const int layout,
                                const std::size_t size)
    {
        for (int iap = 0; iap < matrix.size_atom_pairs(); ++iap)
        {
            const auto& pair = matrix.get_atom_pair(iap);
            if (pair.get_row_size() == 0 || pair.get_col_size() == 0)
            {
                continue;
            }
            const int row_end = pair.get_begin_row() + pair.get_row_size();
            const int col_end = pair.get_begin_col() + pair.get_col_size();
            const int minor_end = layout == 0 ? col_end : row_end;
            const int major_end = layout == 0 ? row_end : col_end;
            if (pair.get_begin_row() < 0 || pair.get_begin_col() < 0
                || minor_end > leading_dimension || major_end <= 0)
            {
                throw std::invalid_argument("Invalid H/S folding leading dimension");
            }
            const std::size_t extent = static_cast<std::size_t>(major_end - 1) * leading_dimension + minor_end;
            if (extent > size)
            {
                throw std::invalid_argument("H/S folding output buffer is too small");
            }
        }
    }

    static std::unique_ptr<hamilt::HContainer<TR>> copy_values(const hamilt::HContainer<TR>& source)
    {
        std::unique_ptr<hamilt::HContainer<TR>> copy(new hamilt::HContainer<TR>(source));
        // Upstream copy construction reproduces structure and allocates zeros.
        copy->add(source);
        return copy;
    }

    static void validate_phase(
        const hamilt::HContainer<TR>& matrix,
        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
    {
        for (int iap = 0; iap < matrix.size_atom_pairs(); ++iap)
        {
            const auto& pair = matrix.get_atom_pair(iap);
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                if (phase.count(pair.get_R_index(ir)) == 0)
                {
                    throw std::invalid_argument("Missing phase key for real-space H/S history");
                }
            }
        }
    }

    std::vector<std::unique_ptr<hamilt::HContainer<TR>>> hr_;
    std::unique_ptr<hamilt::HContainer<TR>> sr_;
    int step_ = -1;
};
} // namespace module_rt

#endif
