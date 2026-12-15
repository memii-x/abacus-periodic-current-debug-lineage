#include "force_rt_overlap.h"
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
    module_rt::force_rt_overlap_kernel(foverlap,dmat,*p_hamilt,kv,pv,ucell,
        derivatives,phase,endpoint_a,electric_field_ry,observer);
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

#if defined(__MPI) && !defined(MKL_ILP64)
#include "zone_overlap.h"
#include "zone_readout.h"
#include "source_base/parallel_reduce.h"
#include "source_lcao/hamilt_lcao.h"
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace
{
using namespace module_rt;
using Hamiltonian = hamilt::HamiltLCAO<ZoneScalar, ZoneScalar>;
using Clock = std::chrono::steady_clock;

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
                     std::vector<double>& terms, bool zone, bool trace, int step,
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
    const char* name = zone ? "zone" : "reference";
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
    const bool zone = path && std::string(path) == "zone";
    const bool trace = diagnostic && std::string(diagnostic) == "1";
    const char* solver = std::getenv("ABACUS_RT_ZONE");
    auto* host = dynamic_cast<Hamiltonian*>(endpoint);
    const int nk = points.get_nks();
    const bool active = host && solver && std::string(solver) == "feedback"
        && nk > 0 && nk == points.get_nkstot() && weights.nr == nk && cell.get_npol() == 2;
    int choices[] = {active && zone, active && trace, !active || !zone, !active || !trace};
    Parallel_Reduce::reduce_comm_in_place(choices, 4, MPI_MAX, layout.comm());
    if ((!choices[0] && !choices[1]) || (choices[0] && choices[2]) || (choices[1] && choices[3]))
    {
        return false;
    }
    const auto start = Clock::now();
    auto* td = TD_info::td_vel_op;
    const auto gradients = td->get_grad_overlap();
    const auto& phase = td->get_phase_hybrid();
    const auto& a = TD_info::A_prop_ha;
    const ZoneVector electric = elecstate::H_TDDFT_pw::efield_ha * 2.0;
    std::vector<double> terms(std::size_t(nk) * cell.nat * 3, 0.0);
    CurrentTimes timing;
    OverlapForcePath operation;
    if (zone)
    {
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
        operation.increments = &terms;
    }
    const OverlapForceObserver observer;
    force_rt_overlap_kernel(force, dmat, *endpoint, points, layout, cell,
                            gradients, phase, a, electric, observer, operation);
    const int step = td->get_istep();
    publish_overlap(force, layout, terms, zone, trace, step, timing, start);
    return true;
}
#endif
