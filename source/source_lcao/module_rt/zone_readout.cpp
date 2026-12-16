#include "accepted.h"
#include "fstream"
#include "zone_readout.h"

#ifdef __MPI
#include "zone_current.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace module_rt
{
std::vector<ZoneVector> dual_current(const CurrentFrame&, CurrentTimes&);
int zone_occupied_count(const ModuleBase::matrix& weights, const Parallel_Orbitals& layout)
{
    int occupied = 0;
    for (int k = 0; k < weights.nr; ++k)
    {
        for (int j = 0; j < weights.nc; ++j)
        {
            if (weights(k, j) != 0)
            {
                occupied = std::max(occupied, j + 1);
            }
        }
    }
    Parallel_Reduce::reduce_comm_in_place(&occupied, 1, MPI_MAX, layout.comm());
    return occupied;
}

template<class T>
void import_bank(const hamilt::HContainer<T>& local, const Parallel_Orbitals& layout, CurrentBank& bank)
{
    ZoneLayout<T> mapping(local, layout);
    mapping.gather(local, bank.values);
    bank.pairs = mapping.graph().pairs();
}

void gather_zone_frame(const ZoneReadout& endpoint, const ZoneWave& wave, CurrentFrame& frame)
{
    const auto& cell = endpoint.cell;
    frame.field = endpoint.field;
    frame.lattice = {{cell.a1, cell.a2, cell.a3}};
    frame.lat0 = cell.lat0;
    frame.n = endpoint.layout.get_global_row_size();

    auto& a=ac::shared();
    const double start=ac::now();
    const auto comm=endpoint.layout.comm();
    const bool transfer=a.active && a.fast && a.accepted && !a.consumed;
    if(a.active){
        ac::check(a.accepted&&!a.consumed&&a.count==wave.count()&&a.first==wave.first()&&a.bands==frame.bands,
            comm,"unbound accepted columns");
    }
    if(transfer)frame.coefficients=std::move(a.c);
    else frame.coefficients = wave.gather(endpoint.wave);
    for (int i = 0; i < wave.count(); ++i)
    {
        const int k = wave.first() + i;
        frame.points.push_back(endpoint.points[k]);
        for (int b = 0; b < frame.bands; ++b)
        {
            frame.weights.push_back(endpoint.weights(k, b));
        }
    }
    if(transfer){
        frame.banks[0]=std::move(a.h);
        frame.banks[1]=std::move(a.s);
    }else{
        import_bank(endpoint.h, endpoint.layout, frame.banks[0]);
        import_bank(endpoint.s, endpoint.layout, frame.banks[1]);
    }
    for(int d=0;d<3;++d){
        if(transfer&&a.axes_set) frame.banks[2+d]=std::move(a.axes[d]);
        else import_bank(*endpoint.axes[d],endpoint.layout,frame.banks[2+d]);
    }
    a.obs=ac::now()-start;
    if(a.active&&!a.fast){
        const auto verify=ac::now();
        ac::check(frame.coefficients==a.c&&frame.banks[1].values==a.s.values&&ac::same(frame.banks[1].pairs,a.s.pairs),comm,"changed S or C");
        for(int d=0;d<3&&a.axes_set;d++) ac::check(a.axes[d].values==frame.banks[2+d].values&&ac::same(a.axes[d].pairs,frame.banks[2+d].pairs),comm,"changed X");
        a.new_energy=a.energy(frame.banks[0],comm);
        a.error=std::abs(a.new_energy-a.old_energy);
        a.check_time=ac::now()-verify;
    }
    if(a.active)a.consumed=true;
}

namespace
{
using Clock = std::chrono::steady_clock;

template<class T> void write(std::ostream& file, const T* data, std::size_t n)
{
    file.write(reinterpret_cast<const char*>(data), sizeof(T) * n);
}

void save_frame(const CurrentFrame& frame, int first, const std::vector<ZoneVector>& reference, double volume)
{
    if (frame.points.empty())
    {
        return;
    }
    // Native LP64 replay fixture. Only the first k group writes the shared
    // real-space operators. Each group stores its own occupied columns.
    const std::string path = "zone-current-" + std::to_string(first) + ".bin";
    if (std::ifstream(path))
    {
        throw std::runtime_error("Current replay sample already exists");
    }
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open(path, std::ios::binary);
    file.write("RTZONEJ1", 8);
    const int count = static_cast<int>(frame.points.size());
    const int header[] = {frame.n, frame.bands, first, count};
    write(file, header, 4);
    write(file, &volume, 1);
    write(file, &frame.lat0, 1);
    write(file, &frame.field, 1);
    write(file, frame.lattice.data(), 3);
    write(file, frame.points.data(), count);
    write(file, reference.data() + first, count);
    write(file, frame.weights.data(), frame.weights.size());
    write(file, frame.coefficients.data(), frame.coefficients.size());
    if (first == 0)
    {
        for (const auto& bank : frame.banks)
        {
            const int sizes[] = {static_cast<int>(bank.pairs.size()), static_cast<int>(bank.values.size())};
            write(file, sizes, 2);
            for (const auto& p : bank.pairs)
            {
                const int span[] = {p.row, p.col, p.rows, p.cols, p.offset, static_cast<int>(p.images.size())};
                write(file, span, 6);
                write(file, p.images.data(), p.images.size());
            }
            write(file, bank.values.data(), bank.values.size());
        }
    }
    file.close();
}

void publish(const ZoneReadout& endpoint, const ZoneWave& wave, const std::vector<ZoneVector>& mine,
             std::vector<ZoneVector>& output)
{
    std::vector<double> axes(3 * output.size(), 0.0);
    for (int i = 0; i < wave.count(); ++i)
    {
        for (int d = 0; d < 3; ++d)
        {
            axes[3 * (wave.first() + i) + d] = mine[i][d];
        }
    }
    Parallel_Reduce::reduce_comm_in_place(axes.data(), static_cast<int>(axes.size()), MPI_SUM, endpoint.layout.comm());
    for (std::size_t k = 0; k < output.size(); ++k)
    {
        output[k] = ZoneVector(axes[k * 3], axes[k * 3 + 1], axes[k * 3 + 2]);
    }
}
} // namespace

std::string zone_readout(const ZoneReadout& endpoint, std::vector<ZoneVector>& result,
                         const std::vector<ZoneVector>* snapshot_reference)
{
    const auto start = Clock::now();
    result.resize(endpoint.weights.nr);
    CurrentFrame frame;
    frame.bands = zone_occupied_count(endpoint.weights, endpoint.layout);
    const ZoneWave wave(endpoint.layout, endpoint.weights.nr, endpoint.weights.nc, frame.bands);
    gather_zone_frame(endpoint, wave, frame);
    const auto assembled = Clock::now();
    CurrentTimes timing;
    std::vector<ZoneVector> mine;
    int failed = 0;
    try
    {
        mine = dual_current(frame, timing);

        auto& a=ac::shared();
        if(a.active){
            if(a.fast||!a.axes_set)for(int d=0;d<3;++d)a.axes[d]=std::move(frame.banks[2+d]);
            a.axes_set=true;

            if(a.fast&&a.save_next){
                a.left_c=std::move(frame.coefficients);
                a.left_h=std::move(frame.banks[0].values);
                a.left_s=std::move(frame.banks[1].values);
                a.saved=true;
                a.prev_step=a.q;
                a.prev_source=a.source;
            }
        }
    }
    catch (const std::exception& e)
    {
        failed = 1;
        std::cerr << "Current k group at " << wave.first() << ": " << e.what() << std::endl;
    }
    Parallel_Reduce::reduce_all(failed);
    if (failed)
    {
        throw std::runtime_error("Zone current calculation failed");
    }
    const auto ready = Clock::now();
    publish(endpoint, wave, mine, result);
    const auto end = Clock::now();
    // Sampling cannot make an otherwise valid current fail. The ordinary
    // readout has finished before any optional snapshot I/O.
    int sample = snapshot_reference != nullptr;
    Parallel_Reduce::reduce_max(sample);
    int missing = 0;
    if (sample)
    {
        if (snapshot_reference && snapshot_reference->size() == result.size())
        {
            try
            {
                save_frame(frame, wave.first(), *snapshot_reference, endpoint.cell.omega);
            }
            catch (const std::exception& e)
            {
                std::cerr << "Current sample: " << e.what() << std::endl;
                missing = 1;
            }
        }
        else
        {
            missing = 1;
        }
        Parallel_Reduce::reduce_all(missing);
    }
    std::ostringstream log;
    log << std::scientific << std::setprecision(8) << " bands=" << frame.bands
        << " spin_group=" << timing.spin << " import_s=" << std::chrono::duration<double>(assembled - start).count()
        << " fold_s=" << timing.fold << " trace_s=" << timing.trace
        << " publish_s=" << std::chrono::duration<double>(end - ready).count()
        << " local_s=" << std::chrono::duration<double>(end - start).count();
    if (sample)
    {
        log << " sample=" << (missing ? "incomplete" : "saved");
    }
    return log.str();
}
} // namespace module_rt
#endif
