#include "paired_sweep.h"
#include "paired_fold.h"
#include "source_base/parallel_reduce.h"
#include "source_hamilt/hamilt_base.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace module_rt
{
namespace
{
using Block = ModuleBase::MatrixBlock<std::complex<double>>;
double difference(const Block& a, const Block& b)
{
    if (!a.p || !b.p || a.row != b.row || a.col != b.col)
    {
        return std::numeric_limits<double>::infinity();
    }
    double error = 0.0;
    for (std::size_t i = 0; i < a.row * a.col; ++i)
    {
        const double v = std::abs(a.p[i] - b.p[i]);
        if (!std::isfinite(v))
        {
            return std::numeric_limits<double>::infinity();
        }
        error = std::max(error, v);
    }
    return error;
}
} // namespace

PairedSweep::PairedSweep(EndpointMatrixProvider* provider, bool dense, bool dense_check, const char* option)
{
    const std::string request = option ? option : "off";
    const bool off = request == "off" || request.empty();
    const bool keep = request == "resident" || request == "resident_check";
    const bool batch = request == "batch" || request == "resident";
    check_ = request == "check" || request == "resident_check";
    fold_ = off ? nullptr : dynamic_cast<PairedFold*>(provider);
    resident_ = fold_ && keep ? fold_->resident() : nullptr;
    valid_ = off || (fold_ && (!keep || resident_) && ((dense && batch) || (dense_check && check_)));
}

void PairedSweep::prepare(int k, int nk, hamilt::HamiltBase& hamiltonian)
{
    // In check mode the caller already updated and folded the reference k.
    const bool update = !check_ && (k == 0 || k == nk - 1);
    if (k % PairedFold::width() != 0 && !update)
    {
        fold_->matrices(k, stage_, arrival_);
        return;
    }
    int failure = 0;
    try
    {
        if (update)
        {
            hamiltonian.updateHk(k);
        }
        fold_->matrices(k, stage_, arrival_);
    }
    catch (...)
    {
        failure = 1;
    }
    Parallel_Reduce::reduce_all(failure);
    if (failure)
    {
        throw std::runtime_error("RT paired fold failed at k=" + std::to_string(k));
    }
}

void PairedSweep::select(EndpointMatrices& stage, EndpointMatrices& arrival)
{
    if (check_)
    {
        error_ = std::max(error_, difference(stage.h, stage_.h));
        error_ = std::max(error_, difference(stage.s, stage_.s));
        error_ = std::max(error_, difference(arrival.h, arrival_.h));
        error_ = std::max(error_, difference(arrival.s, arrival_.s));
    }
    stage = stage_;
    arrival = arrival_;
}

void PairedSweep::report(int step, int iteration, std::ostream& log)
{
    if (!fold_)
    {
        return;
    }
    log << "RT_PAIRED_FOLD step=" << step << " iter=" << iteration;
    if (check_)
    {
        Parallel_Reduce::reduce_max(error_);
        std::ostringstream number;
        number.precision(16);
        number << std::scientific << error_;
        log << " mode=check max_dHS=" << number.str() << std::endl;
        if (error_ > 1e-10)
        {
            throw std::runtime_error("RT paired fold disagrees with the per-k reference");
        }
    }
    else
    {
        log << " mode=batch" << std::endl;
    }
}
} // namespace module_rt
