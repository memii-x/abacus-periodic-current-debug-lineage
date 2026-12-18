#include "endpoint_banks.h"
#include "force_rt_overlap.h"
#include "endpoint_overlap.h"
#include "force_rt_overlap_kernel.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "td_info.h"

template <>
void cal_foverlap_rt(ModuleBase::matrix& foverlap,
                     const module_dm::Setup_DM<std::complex<double>>& dmat,
                     hamilt::Hamilt<std::complex<double>>* p_hamilt,
                     const K_Vectors& kv,
                     Parallel_Orbitals& pv,
                     UnitCell& ucell,
                     const module_rt::OverlapForceObserver& observer)
{
#ifdef __MPI
    TD_info* td_info = TD_info::td_vel_op;
    const auto derivatives = td_info->get_grad_overlap();
    const auto& phase = td_info->get_phase_hybrid();
    const auto& endpoint_a = TD_info::A_prop_ha;
    const ModuleBase::Vector3<double> electric_field_ry = elecstate::H_TDDFT_pw::efield_ha * 2.0;
    module_rt::OverlapForcePath operation;
    auto* view = dynamic_cast<module_rt::EndpointForceView*>(p_hamilt);
    if (view && !observer)
    {
        operation.occupied = [&]() {
            view->contract(foverlap, kv, pv, ucell, derivatives, electric_field_ry);
        };
    }
    module_rt::force_rt_overlap_kernel(foverlap,dmat,*p_hamilt,kv,pv,ucell,
        derivatives,phase,endpoint_a,electric_field_ry,observer,operation);
#endif
}
template <>
void cal_foverlap_rt(ModuleBase::matrix& foverlap,
                     const module_dm::Setup_DM<double>& dmat,
                     hamilt::Hamilt<double>* p_hamilt,
                     const K_Vectors& kv,
                     Parallel_Orbitals& pv,
                     UnitCell& ucell,
                     const module_rt::OverlapForceObserver& observer)
{
    return;
}

#ifdef __MPI
#include "zone_overlap.h"
#include "accepted.h"
#include "zone_policy.h"
#include "zone_readout.h"
#include "source_base/parallel_reduce.h"
#include "source_lcao/hamilt_lcao.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace
{
using namespace module_rt;
using Hamiltonian = hamilt::HamiltLCAO<ZoneScalar, ZoneScalar>;
using ScalarHamiltonian = hamilt::HamiltLCAO<ZoneScalar, double>;
using Clock = std::chrono::steady_clock;

// The layout's k order is [spin][k]. One collective per channel redistributes
// only the occupied prefix. Interior zero weights make no contribution.
void scalar_force(ScalarHamiltonian& host, const ZoneWave::Wave& psi,
                  const ModuleBase::matrix& weights, const K_Vectors& points,
                  const Parallel_Orbitals& layout, const UnitCell& cell,
                  const std::vector<hamilt::HContainer<double>*>& gradients,
                  const ZoneVector& field, const ZoneVector& electric,
                  std::vector<double>& terms, CurrentTimes& timing)
{
    const int total = weights.nr;
    host.updateHk(0);
    if (total > 1)
    {
        host.updateHk(total - 1);
    }
    // Changing spin can replace the underlying bank storage. Obtain the
    // wrappers only after both spins are current, and never retain them.
    const auto h = host.getHR_vector();
    const int spins = static_cast<int>(h.size());
    const int nk = spins > 0 ? total / spins : 0;
    int invalid = (spins != 1 && spins != 2) || total != spins * nk;
    int widths[2] = {};
    for (int k = 0; !invalid && k < total; ++k)
    {
        const int spin = k / nk;
        invalid |= points.isk[k] != spin;
        for (int j = 0; j < weights.nc; ++j)
        {
            const double weight = weights(k, j);
            invalid |= !std::isfinite(weight);
            if (weight != 0.0)
            {
                widths[spin] = std::max(widths[spin], j + 1);
            }
        }
    }
    int flags[] = {invalid, spins == 1, spins == 2, widths[0], widths[1]};
    Parallel_Reduce::reduce_comm_in_place(flags, 5, MPI_MAX, layout.comm());
    if (flags[0] || (flags[1] && flags[2]))
    {
        throw std::invalid_argument("Invalid collinear overlap layout or weights");
    }

    CurrentFrame frame;
    frame.n = layout.get_global_row_size();
    frame.lat0 = cell.lat0;
    frame.lattice = {{cell.a1, cell.a2, cell.a3}};
    frame.field = field;
    const int* starts = cell.get_iat2iwt();
    std::vector<int> boundaries(starts, starts + cell.nat);
    boundaries.push_back(frame.n);
    const bool reuse_s = EndpointBanks::take(EndpointBanks::Kind::S, EndpointBanks::Use::Force,
                                             *host.getSR(), layout, frame.banks[1]);
    if (!reuse_s) { gather_scalar_bank(*host.getSR(), layout, frame.banks[1]); }
    for (int d = 0; d < 3; ++d)
    {
        gather_scalar_bank(*gradients[d], layout, frame.banks[2 + d]);
    }
    for (int spin = 0; spin < spins; ++spin)
    {
        frame.bands = flags[3 + spin];
        if (!frame.bands)
        {
            continue;
        }
        const int offset = spin * nk;
        const ZoneWave wave(layout, nk, weights.nc, frame.bands, offset, total);
        frame.coefficients = wave.gather(psi);
        const bool reuse_h = spins == 1 && EndpointBanks::take(EndpointBanks::Kind::H,
            EndpointBanks::Use::Force, *h[spin], layout, frame.banks[0]);
        if (!reuse_h) { gather_scalar_bank(*h[spin], layout, frame.banks[0]); }
        const int first = offset + wave.first();
        int failed = 0;
        try
        {
            frame.points.assign(points.kvec_d.begin() + first, points.kvec_d.begin() + first + wave.count());
            frame.weights.resize(std::size_t(wave.count()) * frame.bands);
            for (int i = 0; i < wave.count(); ++i)
            {
                for (int j = 0; j < frame.bands; ++j)
                {
                    const std::size_t slot = std::size_t(i) * frame.bands + j;
                    const double weight = weights(first + i, j);
                    frame.weights[slot] = weight;
                    if (weight == 0.0)
                    {
                        auto* column = frame.coefficients.data() + slot * frame.n;
                        std::fill_n(column, frame.n, ZoneScalar{});
                    }
                }
            }
            const auto mine = scalar_overlap(frame, electric, boundaries, timing);
            std::copy(mine.begin(), mine.end(), terms.begin() + std::size_t(first) * 3 * cell.nat);
        }
        catch (...)
        {
            failed = 1;
        }
        Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, layout.comm());
        if (failed)
        {
            throw std::runtime_error("Scalar occupied overlap force failed");
        }
        if (reuse_h) { EndpointBanks::restore(EndpointBanks::Kind::H, frame.banks[0]); }
    }
    if (reuse_s) { EndpointBanks::restore(EndpointBanks::Kind::S, frame.banks[1]); }
}

void occupied_force(const ZoneReadout& input, const ZoneVector& electric,
                    std::vector<double>& terms, CurrentTimes& timing)
{
    const int nk = input.weights.nr;
    CurrentFrame frame;
    frame.bands = zone_occupied_count(input.weights, input.layout);
    const ZoneWave wave(input.layout, nk, input.weights.nc, frame.bands);
    gather_zone_frame(input, wave, frame);

    const int nat = input.cell.nat;
    const int* starts = input.cell.get_iat2iwt();
    std::vector<int> boundaries(starts, starts + nat);
    boundaries.push_back(frame.n);
    std::vector<double> mine;
    int failed = 0;
    try
    {
        mine = local_overlap(frame, electric, boundaries, timing);
    }
    catch (const std::exception& error)
    {
        failed = 1;
        std::cerr << "Overlap k group at " << wave.first() << ": " << error.what() << std::endl;
    }
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&failed, &rejected, 1, MPI_MAX, input.layout.comm());
    if (rejected)
    {
        throw std::runtime_error("Occupied overlap force failed");
    }
    std::copy(mine.begin(), mine.end(), terms.begin() + 3 * nat * wave.first());
}

void publish_overlap(ModuleBase::matrix& force, const Parallel_Orbitals& pv,
                     std::vector<double>& terms, bool zone, bool trace, int step, const char* name,
                     const CurrentTimes& timing, Clock::time_point start)
{
    const int nk = static_cast<int>(terms.size()) / (3 * force.nr);
    const int count = static_cast<int>(terms.size());
    Parallel_Reduce::reduce_comm_in_place(terms.data(), count, MPI_SUM, pv.comm());
    std::vector<double> totals(3 * force.nr, 0.0);
    for (int k = 0; k < nk; ++k)
    {
        for (int i = 0; i < 3 * force.nr; ++i)
        {
            totals[i] += terms[3 * force.nr * k + i];
        }
    }
    if (zone)
    {
        std::copy(totals.begin(), totals.end(), force.c);
    }

    const auto elapsed = std::chrono::duration<double>(Clock::now() - start).count();
    std::ostringstream line;
    line << std::scientific << std::setprecision(16)
         << "RT_OVERLAP step=" << step << " mode=" << name << " nk=" << nk << " atoms=" << force.nr
         << " spin=" << timing.spin << " fold=" << timing.fold << " contract=" << timing.trace
         << " elapsed=" << elapsed << '\n';
    if (trace)
    {
        line << "RT_OVERLAP_TRACE " << step;
        for (int i = 0; i < 3 * force.nr; ++i)
        {
            line << " " << force.c[i];
        }
        for (double v : terms)
        {
            line << " " << v;
        }
        line << '\n';
    }
    std::cout << line.str();
}
} // namespace

template <>
bool try_occupied_overlap(ModuleBase::matrix& force, const module_dm::Setup_DM<ZoneScalar>& dmat,
                          hamilt::Hamilt<ZoneScalar>* endpoint, const K_Vectors& points,
                          Parallel_Orbitals& layout, UnitCell& cell,
                          const psi::Psi<ZoneScalar>& psi, const ModuleBase::matrix& weights)
{
    const char* path = std::getenv("ABACUS_RT_FORCE");
    const char* diagnostic = std::getenv("ABACUS_RT_FORCE_TRACE");
    const bool trace = diagnostic && std::string(diagnostic) == "1";
    const char* solver = std::getenv("ABACUS_RT_ZONE");
    auto* td = TD_info::td_vel_op;
    const auto& accepted = ac::shared();
    const bool automatic = zone_policy::automatic() && td && accepted.accepted
        && accepted.consumed && accepted.q == td->get_istep();
    const bool zone = path ? std::string(path) == "zone" : automatic;
    auto* host = dynamic_cast<Hamiltonian*>(endpoint);
    const int nk = points.get_nks();
    const bool active = host && (automatic || (solver && std::string(solver) == "feedback"))
        && nk > 0 && nk == points.get_nkstot() && weights.nr == nk && cell.get_npol() == 2;
    auto* scalar_host = dynamic_cast<ScalarHamiltonian*>(endpoint);
    const bool scalar = scalar_host && cell.get_npol() == 1 && nk > 0 && nk == points.get_nkstot()
        && weights.nr == nk && weights.nc > 0 && weights.nc <= layout.get_global_row_size()
        && psi.get_nk() == nk && points.kvec_d.size() >= static_cast<std::size_t>(nk)
        && points.isk.size() >= static_cast<std::size_t>(nk);
    const bool columns = scalar && path && std::string(path) == "occupied";
    const bool diagnose = (scalar || active) && trace;
    int choices[] = {active && zone, diagnose, !active || !zone, !diagnose, columns, !columns};
    Parallel_Reduce::reduce_comm_in_place(choices, 6, MPI_MAX, layout.comm());
    if ((!choices[0] && !choices[1] && !choices[4]) || (choices[0] && choices[2])
        || (choices[1] && choices[3]) || (choices[4] && choices[5]))
    {
        return false;
    }
    const auto start = Clock::now();
    const auto gradients = td->get_grad_overlap();
    const auto& phase = td->get_phase_hybrid();
    const auto& a = TD_info::A_prop_ha;
    const ZoneVector electric = elecstate::H_TDDFT_pw::efield_ha * 2.0;
    std::vector<double> terms(std::size_t(nk) * cell.nat * 3, 0.0);
    CurrentTimes timing;
    OverlapForcePath operation;
    const bool spinor = active && zone;
    const char* name = "reference";
    if (columns)
    {
        name = "occupied";
        operation.occupied = [&]()
        {
            scalar_force(*scalar_host, psi, weights, points, layout, cell, gradients, a, electric, terms, timing);
        };
    }
    else if (spinor)
    {
        name = "zone";
        operation.occupied = [&]()
        {
            // Match the ordinary force cursor without rebuilding a previously accepted H(R).
            host->updateHk(0);
            if (nk > 1)
            {
                host->updateHk(nk - 1);
            }
            const ModuleBase::Vector3<hamilt::HContainer<double>*> axes(gradients[0], gradients[1], gradients[2]);
            const ZoneReadout input{layout, psi, points.kvec_d, weights, *host->getHR(), *host->getSR(),
                                    axes, cell, a};
            occupied_force(input, electric, terms, timing);
        };
    }
    else
    {
        if (path && std::string(path) == "diagonal")
        {
            name = "diagonal";
        }
        operation.increments = &terms;
    }
    const OverlapForceObserver observer;
    force_rt_overlap_kernel(force, dmat, *endpoint, points, layout, cell,
                            gradients, phase, a, electric, observer, operation);
    const int step = td->get_istep();
    const bool apply = spinor || columns;
    publish_overlap(force, layout, terms, apply, trace, step, name, timing, start);
    return true;
}
#endif
