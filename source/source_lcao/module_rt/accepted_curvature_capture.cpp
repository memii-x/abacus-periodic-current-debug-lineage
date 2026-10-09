#include "accepted_curvature_capture.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using ComplexContainer = hamilt::HContainer<Complex>;
}

std::unique_ptr<hamilt::HContainer<std::complex<double>>> promote_real_curvature_container(
    const hamilt::HContainer<double>& source)
{
    std::unique_ptr<ComplexContainer> result;
    if (source.get_paraV() != nullptr)
    {
        const auto ijr = source.get_ijr_info();
        result.reset(new ComplexContainer(source.get_paraV(),nullptr,&ijr));
        const double* input = source.get_wrapper();
        Complex* output = result->get_wrapper();
        if (input == nullptr || output == nullptr)
        {
            throw std::invalid_argument("Real accepted curvature source has no allocated wrapper");
        }
        for (std::size_t i = 0; i < source.get_nnr(); ++i)
        {
            if (!std::isfinite(input[i]))
            {
                throw std::invalid_argument("Nonfinite real accepted curvature source");
            }
            output[i] = Complex(input[i],0.0);
        }
        return result;
    }

    result.reset(new ComplexContainer(static_cast<int>(source.get_sparse_ap().size())));
    if (source.is_gamma_only()) { result->fix_gamma(); }
    int max_atom = -1;
    for (int iap = 0; iap < source.size_atom_pairs(); ++iap)
    {
        const auto& source_pair = source.get_atom_pair(iap);
        max_atom = std::max(max_atom, std::max(source_pair.get_atom_i(), source_pair.get_atom_j()));
    }
    std::vector<int> row_begin(static_cast<std::size_t>(max_atom + 2), 0);
    std::vector<int> col_begin(static_cast<std::size_t>(max_atom + 2), 0);
    std::vector<bool> row_seen(static_cast<std::size_t>(max_atom + 2), false);
    std::vector<bool> col_seen(static_cast<std::size_t>(max_atom + 2), false);
    for (int iap = 0; iap < source.size_atom_pairs(); ++iap)
    {
        const auto& source_pair = source.get_atom_pair(iap);
        const int atom_i = source_pair.get_atom_i();
        const int atom_j = source_pair.get_atom_j();
        if (!row_seen[atom_i])
        {
            row_begin[atom_i] = source_pair.get_begin_row();
            row_seen[atom_i] = true;
        }
        else if (row_begin[atom_i] != source_pair.get_begin_row())
        {
            throw std::invalid_argument("Inconsistent real accepted curvature row layout");
        }
        if (!col_seen[atom_j])
        {
            col_begin[atom_j] = source_pair.get_begin_col();
            col_seen[atom_j] = true;
        }
        else if (col_begin[atom_j] != source_pair.get_begin_col())
        {
            throw std::invalid_argument("Inconsistent real accepted curvature column layout");
        }
        row_begin[atom_i + 1] = source_pair.get_begin_row() + source_pair.get_row_size();
        col_begin[atom_j + 1] = source_pair.get_begin_col() + source_pair.get_col_size();
    }
    for (int iap = 0; iap < source.size_atom_pairs(); ++iap)
    {
        const auto& source_pair = source.get_atom_pair(iap);
        if (source_pair.get_R_size() == 0)
        {
            throw std::invalid_argument("Real accepted curvature atom pair has no translation");
        }
        const auto first_r = source_pair.get_R_index(0);
        hamilt::AtomPair<Complex> target_pair(
            source_pair.get_atom_i(), source_pair.get_atom_j(), first_r.x, first_r.y, first_r.z,
            row_begin.data(), col_begin.data(), max_atom + 1);
        for (int ir = 1; ir < source_pair.get_R_size(); ++ir)
        {
            const auto r = source_pair.get_R_index(ir);
            target_pair.get_HR_values(r.x,r.y,r.z);
        }
        result->insert_pair(target_pair);
    }
    result->allocate(nullptr,false);
    for (int iap = 0; iap < source.size_atom_pairs(); ++iap)
    {
        const auto& source_pair = source.get_atom_pair(iap);
        auto& target_pair = result->get_atom_pair(iap);
        for (int ir = 0; ir < source_pair.get_R_size(); ++ir)
        {
            const auto r = source_pair.get_R_index(ir);
            const auto* input = source_pair.get_HR_values(ir).get_pointer();
            auto* output = target_pair.get_HR_values(ir).get_pointer();
            const int count = source_pair.get_row_size()*source_pair.get_col_size();
            if (count > 0 && (input == nullptr || output == nullptr))
            {
                throw std::invalid_argument("Unallocated real accepted curvature block");
            }
            for (int j = 0; j < count; ++j)
            {
                if (!std::isfinite(input[j]))
                {
                    throw std::invalid_argument("Nonfinite real accepted curvature block");
                }
                output[j] = Complex(input[j],0.0);
            }
        }
    }
    return result;
}

void append_accepted_curvature_snapshot(
    AcceptedCurvatureHistory& history,
    const std::vector<const hamilt::HContainer<double>*>& hamiltonians,
    const hamilt::HContainer<double>& overlap,
    const CurvatureHistoryStamp& stamp,
    const CurvatureAcceptance& acceptance)
{
    std::vector<std::unique_ptr<ComplexContainer>> converted;
    std::vector<const ComplexContainer*> pointers;
    converted.reserve(hamiltonians.size());
    pointers.reserve(hamiltonians.size());
    for (const auto* hamiltonian : hamiltonians)
    {
        if (hamiltonian == nullptr) { throw std::invalid_argument("Missing real accepted curvature spin"); }
        converted.push_back(promote_real_curvature_container(*hamiltonian));
        pointers.push_back(converted.back().get());
    }
    auto converted_overlap = promote_real_curvature_container(overlap);
    history.append(pointers,*converted_overlap,stamp,acceptance);
}

void append_accepted_curvature_snapshot(
    AcceptedCurvatureHistory& history,
    const std::vector<const hamilt::HContainer<Complex>*>& hamiltonians,
    const hamilt::HContainer<Complex>& overlap,
    const CurvatureHistoryStamp& stamp,
    const CurvatureAcceptance& acceptance)
{
    history.append(hamiltonians,overlap,stamp,acceptance);
}
}
