#ifndef REAL_SPACE_HS_HISTORY_H
#define REAL_SPACE_HS_HISTORY_H

#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_lcao/module_rt/td_folding.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <map>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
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
                 const int electronic_step,
                 const ModuleBase::Vector3<double>& lattice_field_ry)
    {
        const unsigned long long legacy_source = 0;
        capture(hr, sr, electronic_step, lattice_field_ry, legacy_source);
    }

    void capture(const std::vector<hamilt::HContainer<TR>*>& hr,
                 const hamilt::HContainer<TR>& sr,
                 const int electronic_step,
                 const ModuleBase::Vector3<double>& lattice_field_ry,
                 const unsigned long long source_version)
    {
        if (hr.empty() || electronic_step < 0 || electronic_step < step_)
        {
            throw std::invalid_argument("Invalid chronological real-space H/S snapshot");
        }
        for (int j = 0; j < 3; ++j)
        {
            if (!std::isfinite(lattice_field_ry[j]))
            {
                throw std::invalid_argument("Nonfinite chronological H/S field");
            }
        }
        std::vector<std::unique_ptr<hamilt::HContainer<TR>>> copies;
        for (const auto* spin_hr : hr)
        {
            if (spin_hr == nullptr)
            {
                throw std::invalid_argument("Missing spin Hamiltonian in H/S snapshot");
            }
            if (source_version != 0 && spin_hr->get_paraV() != sr.get_paraV())
            {
                throw std::invalid_argument("Tagged H/S snapshot has incompatible spin layout");
            }
            copies.push_back(copy_values(*spin_hr));
        }
        auto overlap = copy_values(sr);
        std::vector<int> layout_key;
        if (source_version != 0)
        {
            const auto* pv = sr.get_paraV();
            if (pv == nullptr) { throw std::invalid_argument("Tagged H/S history requires a distributed layout"); }
            layout_key = {pv->get_global_row_size(), pv->get_global_col_size(),
                pv->get_row_size(), pv->get_col_size(), pv->get_block_size(),
                pv->get_dim0(), pv->get_dim1(), pv->get_coord_row(), pv->get_coord_col()};
#ifdef __MPI
            layout_key.insert(layout_key.end(), pv->desc, pv->desc + 9);
#endif
        }
        hr_.swap(copies);
        sr_.swap(overlap);
        step_ = electronic_step;
        source_version_ = source_version;
        source_layout_key_.swap(layout_key);
        lattice_field_ry_ = lattice_field_ry;
    }

    bool ready() const { return sr_ != nullptr; }
    int electronic_step() const { return step_; }
    unsigned long long source_version() const { return source_version_; }
    const std::vector<int>& source_layout_key() const { return source_layout_key_; }
    const Parallel_Orbitals* layout_owner() const { return ready() ? sr_->get_paraV() : nullptr; }
    std::size_t spin_count() const { return hr_.size(); }
    const ModuleBase::Vector3<double>& lattice_field_ry() const
    {
        if (!ready() || source_version_ == 0)
        { throw std::logic_error("Fixed sewing frame requires tagged chronological field history"); }
        return lattice_field_ry_;
    }

    // Synchronous propagation reads the tagged snapshot in place. Views
    // expire on capture, image transport or reset. Mutable or asynchronous
    // observers must still use the owning copies below.
    const hamilt::HContainer<TR>& hamiltonian(
        const std::size_t spin, const int electronic_step,
        const unsigned long long source_version) const
    {
        require_source(electronic_step, source_version);
        if (spin >= hr_.size())
        {
            throw std::invalid_argument("Accepted H(R) spin is out of range");
        }
        return *hr_[spin];
    }

    const hamilt::HContainer<TR>& overlap(const int electronic_step, const unsigned long long source_version) const
    {
        require_source(electronic_step, source_version);
        return *sr_;
    }

    std::unique_ptr<hamilt::HContainer<TR>> copy_hamiltonian(
        const std::size_t spin, const int electronic_step,
        const unsigned long long source_version) const
    {
        const auto& bank = hamiltonian(spin, electronic_step, source_version);
        return copy_values(bank);
    }

    std::unique_ptr<hamilt::HContainer<TR>> copy_overlap(
        const int electronic_step, const unsigned long long source_version) const
    {
        const auto& bank = overlap(electronic_step, source_version);
        return copy_values(bank);
    }

    // b_i is the change of atom representative tau_new=tau_old+b_i.
    // Build every spin and overlap replacement before committing any change.
    void transport_images(const std::vector<ModuleBase::Vector3<int>>& shifts)
    {
        *this = transported_images(shifts);
    }

    RealSpaceHSHistory transported_images(const std::vector<ModuleBase::Vector3<int>>& shifts) const
    {
        if (!ready() || shifts.empty()
            || shifts.size() >= static_cast<std::size_t>(std::numeric_limits<int>::max()))
        {
            throw std::invalid_argument("Invalid H/S image transport request");
        }
        std::vector<std::unique_ptr<hamilt::HContainer<TR>>> copies;
        for (const auto& matrix : hr_)
        {
            auto copy = relabel_values(*matrix, shifts);
            // H_new(R_new)=H_old(R_old)+S_old(R_old)*2E_old.B_j.
            append_relabelled(*sr_, shifts, true, *copy);
            copies.push_back(std::move(copy));
        }
        auto overlap = relabel_values(*sr_, shifts);
        RealSpaceHSHistory result;
        result.hr_.swap(copies);
        result.sr_.swap(overlap);
        result.step_ = step_;
        result.source_version_ = source_version_;
        result.source_layout_key_ = source_layout_key_;
        result.lattice_field_ry_ = lattice_field_ry_;
        return result;
    }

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

    // Validate the same column-major image ranges used by fold(). For unit
    // phases the absolute value of any matrix element is bounded by the sum
    // of its image amplitudes. Extreme values retain the ordinary fold and
    // its finite-result check instead of introducing a new rejection rule.
    bool bounded_endpoint_fold(const ModuleBase::Vector3<double>& lattice_phase,
                               const int leading_dimension, const std::size_t size) const
    {
        const auto phase = phase_map(lattice_phase);
        const double bound = std::sqrt(std::numeric_limits<double>::max());
        const auto bounded = [&](const hamilt::HContainer<TR>& matrix) {
            validate_phase(matrix, phase);
            validate_buffer(matrix, leading_dimension, 1, size);
            for (int p = 0; p < matrix.size_atom_pairs(); ++p)
            {
                const auto& pair = matrix.get_atom_pair(p);
                for (int r = 0; r < pair.get_R_size(); ++r)
                {
                    const auto* data = pair.get_pointer(r);
                    for (int i = 0; i < pair.get_size(); ++i)
                    {
                        if (!(std::abs(data[i]) <= bound)) { return false; }
                    }
                }
            }
            return true;
        };
        return hr_.size() == 1 && bounded(*hr_.front()) && bounded(*sr_);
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
    static int shifted_component(const int r, const int bi, const int bj)
    {
        const long long result = static_cast<long long>(r) + bi - bj;
        if (result < std::numeric_limits<int>::min() || result > std::numeric_limits<int>::max())
        {
            throw std::invalid_argument("H/S image transport R index overflow");
        }
        return static_cast<int>(result);
    }

    void append_relabelled(const hamilt::HContainer<TR>& source,
                           const std::vector<ModuleBase::Vector3<int>>& shifts,
                           const bool connection,
                           hamilt::HContainer<TR>& target) const
    {
        if (source.get_paraV() != target.get_paraV())
        {
            throw std::invalid_argument("Mismatched H/S image transport basis descriptor");
        }
        for (int iap = 0; iap < source.size_atom_pairs(); ++iap)
        {
            const auto& pair = source.get_atom_pair(iap);
            const int i = pair.get_atom_i();
            const int j = pair.get_atom_j();
            if (i < 0 || j < 0 || static_cast<std::size_t>(i) >= shifts.size()
                || static_cast<std::size_t>(j) >= shifts.size())
            {
                throw std::invalid_argument("Missing atom image in H/S transport");
            }
            const auto* existing = target.find_pair(i, j);
            if (existing != nullptr && (existing->get_begin_row() != pair.get_begin_row()
                || existing->get_begin_col() != pair.get_begin_col()
                || existing->get_row_size() != pair.get_row_size()
                || existing->get_col_size() != pair.get_col_size()))
            {
                throw std::invalid_argument("Mismatched H/S image transport layout");
            }
            const double factor = connection ? lattice_field_ry_.x * shifts[j].x
                + lattice_field_ry_.y * shifts[j].y + lattice_field_ry_.z * shifts[j].z : 1.0;
            if (!std::isfinite(factor))
            {
                throw std::invalid_argument("Nonfinite H/S image connection");
            }
            std::vector<int> row_begin(shifts.size() + 1, 0);
            std::vector<int> col_begin(shifts.size() + 1, 0);
            row_begin[i] = pair.get_begin_row();
            row_begin[i + 1] = row_begin[i] + pair.get_row_size();
            col_begin[j] = pair.get_begin_col();
            col_begin[j + 1] = col_begin[j] + pair.get_col_size();
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                const auto r = pair.get_R_index(ir);
                const ModuleBase::Vector3<int> rn(
                    shifted_component(r.x, shifts[i].x, shifts[j].x),
                    shifted_component(r.y, shifts[i].y, shifts[j].y),
                    shifted_component(r.z, shifts[i].z, shifts[j].z));
                hamilt::AtomPair<TR> replacement(i, j, rn.x, rn.y, rn.z,
                    row_begin.data(), col_begin.data(), static_cast<int>(shifts.size()));
                replacement.set_paraV(source.get_paraV());
                replacement.allocate(nullptr, true);
                auto* output = replacement.get_HR_values(0).get_pointer();
                const auto* input = pair.get_HR_values(ir).get_pointer();
                for (int v = 0; v < pair.get_size(); ++v)
                {
                    output[v] = input[v] * factor;
                }
                target.insert_pair(replacement);
            }
        }
    }

    std::unique_ptr<hamilt::HContainer<TR>> relabel_values(
        const hamilt::HContainer<TR>& source,
        const std::vector<ModuleBase::Vector3<int>>& shifts) const
    {
        std::unique_ptr<hamilt::HContainer<TR>> copy(new hamilt::HContainer<TR>(static_cast<int>(shifts.size())));
        copy->set_paraV(source.get_paraV());
        append_relabelled(source, shifts, false, *copy);
        return copy;
    }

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

    void require_source(const int electronic_step, const unsigned long long source_version) const
    {
        if (!ready() || source_version == 0 || source_version != source_version_
            || electronic_step != step_)
        {
            throw std::invalid_argument("Observable real-space H/S source is not the accepted version");
        }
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
    unsigned long long source_version_ = 0;
    std::vector<int> source_layout_key_;
    ModuleBase::Vector3<double> lattice_field_ry_;
};
} // namespace module_rt

#endif
