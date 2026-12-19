#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "source_base/module_out/binstream.h"
#include "source_base/vector3.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "chg_rhog_io.h"
#include "charge_write_scope.h"
#include <future>
#include <memory>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <numeric>
#include <unistd.h>
#include <vector>

namespace
{
inline void warn(std::ostream* os,
                 const Parallel::ParaWorld& pw_world,
                 const std::string& file,
                 const std::string& desc)
{
    if (pw_world.rank() == 0 && os != nullptr)
    {
        *os << " " << file << "  warning : " << desc << std::endl;
    }
}

template <typename T>
void write_record(std::ofstream& out, const std::vector<T>& values)
{
    // The native record markers count elements, including three ints per G.
    const int count = static_cast<int>(values.size());
    const char* marker = reinterpret_cast<const char*>(&count);
    out.write(marker, sizeof(count));
    if (count)
    {
        const char* bytes = reinterpret_cast<const char*>(values.data());
        const std::streamsize length = values.size() * sizeof(T);
        out.write(bytes, length);
    }
    out.write(marker, sizeof(count));
}

// Only skip a complete, equal record. The two integer markers count
// elements. A different ordering or a partial read rewrites the record.
bool same_miller_record(std::ifstream& in, std::streamoff offset, const std::vector<int>& values)
{
    if (!in.is_open()) { return false; }
    in.seekg(offset);
    int count = 0;
    if (!in.read(reinterpret_cast<char*>(&count), sizeof(count))
        || count != static_cast<int>(values.size())) { return false; }
    std::vector<int> chunk(16384);
    for (std::size_t i = 0; i < values.size(); i += chunk.size())
    {
        const auto n = std::min(chunk.size(), values.size() - i);
        if (!in.read(reinterpret_cast<char*>(chunk.data()), n*sizeof(int))
            || std::memcmp(chunk.data(), values.data()+i, n*sizeof(int))) { return false; }
    }
    int end = 0;
    return in.read(reinterpret_cast<char*>(&end), sizeof(end)) && end == count;
}

bool update_miller(std::ofstream& out, std::ifstream& previous, const std::vector<int>& gathered)
{
    const bool reused = same_miller_record(previous, out.tellp(), gathered);
    if (previous.is_open()) { previous.close(); }
    if (reused) { out.seekp((gathered.size()+2)*sizeof(int), std::ios::cur); }
    else { write_record(out, gathered); }
    return reused;
}

// Only the root touches streams. Moving both streams and the gathered
// arrays keeps the operation independent of the lifetime of Charge.
struct ScalarRecords
{
    std::ofstream out;
    std::ifstream previous;
    std::vector<int> miller;
    std::vector<std::complex<double>> rho;
    bool reused = false;
    double seconds = 0.0;

    bool write()
    {
        const auto begin = std::chrono::steady_clock::now();
        reused = update_miller(out, previous, miller);
        write_record(out, rho);
        out.close();
        seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        return !out.fail();
    }
};

void schedule_records(const Parallel::ParaWorld& world, const std::shared_ptr<ScalarRecords>& data,
                      module_charge::ChargeWriteScope& scope, int count, double open, double gather, bool trace)
{
    // The worker does no MPI. Its shared state is owned by the force
    // scope, and the last future also waits during stack unwinding.
    auto pending = std::make_shared<std::future<bool>>();
    if (world.rank() == 0)
    {
        try
        {
            *pending = std::async(std::launch::async, [data]() { return data->write(); });
        }
        catch (const std::system_error&)
        {
            *pending = std::async(std::launch::deferred, [data]() { return data->write(); });
        }
    }
    scope.accept([world, data, pending, count, open, gather, trace]()
    {
        const auto begin = std::chrono::steady_clock::now();
        bool success = true;
        if (world.rank() == 0)
        {
            try { success = pending->get(); }
            catch (const std::exception&) { success = false; }
        }
        Parallel::bcast_bool(success, world);
        if (trace)
        {
            const double wait = std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
            std::fprintf(stderr, "RT_RHOG rank=%d writer=4 count=%d open=%.9g records=%.9g reused=%d ok=%d io=%.9g wait=%.9g\n",
                         world.rank(), count, open, gather, int(data->reused), int(success), data->seconds, wait);
        }
        return success;
    });
}

bool write_gathered_records(std::ofstream& out, std::ifstream& previous, bool& reused,
                            const ModulePW::PW_Basis& basis,
                            int nspin,
                            std::complex<double>** rhog,
                            const Parallel::ParaWorld& world, ScalarRecords* pending)
{
    const bool root = world.rank() == 0;
    const int ranks = world.size();
    int local = basis.npw;
    std::vector<int> counts(ranks);
    std::vector<int> offsets(ranks);
    Parallel::allgather_int(local, counts.data(), world);
    const long long total = std::accumulate(counts.begin(), counts.end(), 0LL);
    if (total != basis.npwtot || total > std::numeric_limits<int>::max() / 3)
    {
        return false;
    }
    // Concatenate the original rank slices without sorting G vectors.
    const int received = root ? basis.npwtot : 0;
    {
        const int triples = 3 * local;
        const int length = 3 * received;
        std::vector<int> miller(triples);
        std::vector<int> gathered(length);
        for (int i = 0; i < local; ++i)
        {
            const ModuleBase::Vector3<double>& g = basis.gdirect[i];
            miller[3 * i] = static_cast<int>(g.x);
            miller[3 * i + 1] = static_cast<int>(g.y);
            miller[3 * i + 2] = static_cast<int>(g.z);
        }
        for (int& count : counts) { count *= 3; }
        for (int r = 1; r < ranks; ++r)
        {
            offsets[r] = offsets[r - 1] + counts[r - 1];
        }
        Parallel::gatherv_root(miller.data(), triples, gathered.data(), counts.data(), offsets.data(), world);
        if (root)
        {
            if (pending) { pending->miller.swap(gathered); }
            else { reused = update_miller(out, previous, gathered); }
        }
    }
    for (int r = 0; r < ranks; ++r)
    {
        counts[r] /= 3;
        offsets[r] /= 3;
    }
    std::vector<std::complex<double>> component(received);
    for (int spin = 0; spin < nspin; ++spin)
    {
        Parallel::gatherv_root(rhog[spin], local, component.data(), counts.data(), offsets.data(), world);
        if (root)
        {
            if (pending) { pending->rho.swap(component); }
            else { write_record(out, component); }
        }
    }
    if (pending)
    {
        if (root)
        {
            pending->out = std::move(out);
            pending->previous = std::move(previous);
        }
        return true;
    }
    // Even if a buffered write failed, all ranks must finish the same gathers.
    bool success = true;
    if (root)
    {
        out.close();
        success = !out.fail();
    }
    Parallel::bcast_bool(success, world);
    return success;
}

enum Writer { header_error, sequential, single, refresh, overlap };

int open_rhog(std::ofstream& ofs, std::ifstream& previous, const std::string& fchg, bool gamma_only, int count,
              int nspin, const ModuleBase::Matrix3& gt, const Parallel::ParaWorld& world)
{
    int writer = sequential;
    Parallel::barrier(world);
    if (world.rank() == 0)
    {
        const char* mode = std::getenv("ABACUS_RT_RHOG");
        if (!mode && nspin == 1 && module_charge::ChargeWriteScope::available()
            && module_charge::ChargeWriteScope::gather(nspin, world.size(), count))
        {
            mode = "overlap";
        }
        if (mode ? std::strcmp(mode, "single") == 0
                 : module_charge::ChargeWriteScope::gather(nspin, world.size(), count))
        {
            writer = single;
        }
        if (mode && (!std::strcmp(mode, "refresh") || !std::strcmp(mode, "overlap")))
        {
            writer = nspin == 1 && !std::strcmp(mode, "overlap") && module_charge::ChargeWriteScope::available()
                         ? overlap : refresh;
            previous.open(fchg, std::ios::binary | std::ios::ate);
            const std::streamoff size = (9LL + 3LL*count + 2LL*nspin)*sizeof(int)
                + 9*sizeof(double) + 1LL*nspin*count*sizeof(std::complex<double>);
            if (previous && previous.tellg() == size)
            {
                // Opening with in|out preserves the verified length.
                ofs.open(fchg, std::ios::binary | std::ios::in);
            }
            if (!ofs.is_open() && previous.is_open()) { previous.close(); }
        }
        if (!ofs.is_open()) { ofs.open(fchg, std::ios::binary); }
        write_record<int>(ofs, {int(gamma_only), count, nspin});
        write_record<double>(ofs, {gt.e11, gt.e12, gt.e13, gt.e21, gt.e22, gt.e23, gt.e31, gt.e32, gt.e33});
        if (writer == sequential)
        {
            ofs.close();
        }
        if (!ofs)
        {
            writer = header_error;
        }
    }
    Parallel::bcast_int(writer, world);
    return writer;
}

bool append_rank_records(const std::string& fchg, const ModulePW::PW_Basis* pw_rho,
                         int nspin, std::complex<double>** rhog, const Parallel::ParaWorld& pw_world)
{
    const int irank = pw_world.rank();
    const int nrank = pw_world.size();
    const int ngm_g = pw_rho->npwtot;
    std::ofstream ofs;
    // Keep failures across opens, but never leave the rank-ordered
    // sequence early. All peers must visit every barrier.
    int failed = 0;
    const auto finish_record = [&]()
    {
        ofs.close();
        if (!ofs) { failed = 1; }
    };
    Parallel::barrier(pw_world);

    // write the G-vectors in Miller indices
    int size = 3 * ngm_g;
    if (irank == 0)
    {
        ofs.open(fchg, std::ios::binary | std::ios::app);
        ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
        finish_record();
    }
    Parallel::barrier(pw_world);

    for (int i = 0; i < nrank; ++i)
    {
        if (i == irank)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            for (int ig = 0; ig < pw_rho->npw; ++ig)
            {
                const ModuleBase::Vector3<double> g = pw_rho->gdirect[ig];
                std::vector<int> miller = {int(g.x), int(g.y), int(g.z)};
                ofs.write(reinterpret_cast<char*>(&miller[0]), sizeof(miller[0]));
                ofs.write(reinterpret_cast<char*>(&miller[1]), sizeof(miller[1]));
                ofs.write(reinterpret_cast<char*>(&miller[2]), sizeof(miller[2]));
            }
            finish_record();
        }
        Parallel::barrier(pw_world);
    }

    if (irank == 0)
    {
        ofs.open(fchg, std::ios::binary | std::ios::app);
        ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
        finish_record();
    }
    Parallel::barrier(pw_world);

    // write the rho(G) values
    std::complex<double> sum_check;
    size = ngm_g;
    for (int ispin = 0; ispin < nspin; ++ispin)
    {
        if (irank == 0)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
            finish_record();
        }
        Parallel::barrier(pw_world);

        for (int i = 0; i < nrank; ++i)
        {
            if (i == irank)
            {
                ofs.open(fchg, std::ios::binary | std::ios::app);
                sum_check = 0.0;
                for (int ig = 0; ig < pw_rho->npw; ++ig)
                {
                    sum_check += rhog[ispin][ig];
                    ofs.write(reinterpret_cast<char*>(&rhog[ispin][ig]), sizeof(rhog[ispin][ig]));
                }
                finish_record();
            }
            Parallel::barrier(pw_world);
        }

        if (irank == 0)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            ofs.write(reinterpret_cast<char*>(&size), sizeof(size));
            finish_record();
        }
        Parallel::barrier(pw_world);
    }
    Parallel::reduce_all(failed, pw_world);
    return failed == 0;
}
} // namespace

bool module_charge::read_rhog(const std::string& filename,
                         const ModulePW::PW_Basis* pw_rhod,
                         const int nspin,
                         std::complex<double>** rhog,
                         const Parallel::ParaWorld& pw_world,
                         std::ostream* os_warning)
{
    if (pw_rhod == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "pw_rhod is null");
        return false;
    }
    if (rhog == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "rhog is null");
        return false;
    }
    if (nspin != 1 && nspin != 2 && nspin != 4)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "nspin must be 1, 2, or 4");
        return false;
    }
    if (pw_rhod->nx <= 0 || pw_rhod->ny <= 0 || pw_rhod->nz <= 0)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "PW_Basis grid dimensions must be positive");
        return false;
    }

    const int nx = pw_rhod->nx;
    const int ny = pw_rhod->ny;
    const int nz = pw_rhod->nz;

    Binstream ifs;
    bool error = false;
    int gamma_only_in = 0;
    int npwtot_in = 0;
    int nspin_in = 0;
    int size = 0;
    double b1[3], b2[3], b3[3];

    if (pw_world.rank() == 0)
    {
        ifs.open(filename, "r");
        if (!ifs)
        {
            error = true;
        }
    }

    Parallel::bcast_bool(error, pw_world);

    if (error)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "Can't open file " + filename);
        return false;
    }

    if (pw_world.rank() == 0)
    {
        ifs >> size >> gamma_only_in >> npwtot_in >> nspin_in >> size;
        ifs >> size >> b1[0] >> b1[1] >> b1[2] >> b2[0] >> b2[1] >> b2[2] >> b3[0] >> b3[1] >> b3[2] >> size;
        if (gamma_only_in != pw_rhod->gamma_only)
        {
            // there is a treatment that can transform between gamma_only and non-gamma_only
            // however, it is not implemented here
            error = true;
            ifs.close();
        }
        if (npwtot_in > pw_rhod->npwtot)
        {
            warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are not used");
        }
        else if (npwtot_in < pw_rhod->npwtot)
        {
            warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are missing");
        }
        if (nspin_in < nspin)
        {
            warn(os_warning, pw_world, "module_charge::read_rhog", "some spin channels in file are missing");
        }
    }

    Parallel::bcast_bool(error, pw_world);

    if (error)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "gamma_only read from file is inconsistent with INPUT");
        return false;
    }

    Parallel::bcast_int(gamma_only_in, pw_world);
    Parallel::bcast_int(npwtot_in, pw_world);
    Parallel::bcast_int(nspin_in, pw_world);
    Parallel::bcast_double(b1, 3, pw_world);
    Parallel::bcast_double(b2, 3, pw_world);
    Parallel::bcast_double(b3, 3, pw_world);

    std::vector<int> miller(npwtot_in * 3);
    // once use ModuleBase::Vector3, it is highly bug-prone to assume the memory layout of the class.
    // The x, y and z of Vector3 will not always to be contiguous.
    // Instead, a relatively safe choice is to use std::vector, the memory layout is assumed
    // to be npwtot_in rows and 3 columns.
    if (pw_world.rank() == 0)
    {
        ifs >> size;
        for (int i = 0; i < npwtot_in; ++i) // loop over rows...
        {
            ifs >> miller[i*3] >> miller[i*3+1] >> miller[i*3+2];
        }
        ifs >> size;
    }
    Parallel::bcast_int(miller.data(), miller.size(), pw_world);

    // set to zero
    for (int is = 0; is < nspin; ++is)
    {
        std::fill(rhog[is], rhog[is] + pw_rhod->npw, std::complex<double>(0.0, 0.0));
    }
    // maps ixyz tp ig
    std::vector<int> fftixyz2ig(pw_rhod->nxyz, -1); // map isz to ig.
    for (int ig = 0; ig < pw_rhod->npw; ++ig)
    {
        int isz = pw_rhod->ig2isz[ig];
        int iz = isz % nz;
        int is = isz / nz;
        int ixy = pw_rhod->is2fftixy[is];
        int ixyz = iz + nz * ixy;
        fftixyz2ig[ixyz] = ig;
    }
    std::vector<std::complex<double>> rhog_in(npwtot_in);
    for (int is = 0; is < nspin_in; ++is)
    {
        if (pw_world.rank() == 0)
        {
            ifs >> size;
            for (int i = 0; i < npwtot_in; ++i)
            {
                ifs >> rhog_in[i];
            }
            ifs >> size;
        }
        Parallel::bcast_complex(rhog_in.data(), rhog_in.size(), pw_world);

        for (int i = 0; i < npwtot_in; ++i)
        {
            int ix = miller[i * 3];
            int iy = miller[i * 3 + 1];
            int iz = miller[i * 3 + 2];

            if (ix <= -int((nx + 1) / 2) || ix >= int(nx / 2) + 1 || iy <= -int((ny + 1) / 2) || iy >= int(ny / 2) + 1
                || iz <= -int((nz + 1) / 2) || iz >= int(nz / 2) + 1)
            {
                // these planewaves are not used
                continue;
            }

            if (ix < 0)
                ix += nx;
            if (iy < 0)
                iy += ny;
            if (iz < 0)
                iz += nz;
            int fftixy = iy + pw_rhod->fftny * ix;
            if (pw_world.rank() == pw_rhod->fftixy2ip[fftixy])
            {
                int fftixyz = iz + nz * fftixy;
                int ig = fftixyz2ig[fftixyz];
                rhog[is][ig] = rhog_in[i];
            }
        }

        if (nspin_in == 2 && nspin == 4 && is == 1)
        {
            for (int ig = 0; ig < pw_rhod->npw; ++ig)
            {
                rhog[3][ig] = rhog[1][ig];
            }
            std::fill(rhog[1], rhog[1] + pw_rhod->npw, std::complex<double>(0.0, 0.0));
            std::fill(rhog[2], rhog[2] + pw_rhod->npw, std::complex<double>(0.0, 0.0));
        }
    }

    if (pw_world.rank() == 0)
    {
        ifs.close();
    }
    return true;
}

bool module_charge::write_rhog(const std::string& fchg,
                          const bool gamma_only,
                          const ModulePW::PW_Basis* pw_rho,
                          const int nspin,
                          const ModuleBase::Matrix3& GT,
                          std::complex<double>** rhog,
                          const Parallel::ParaWorld& pw_world,
                          std::ostream* os_warning)
{
    if (pw_rho == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "pw_rho is null");
        return false;
    }
    if (rhog == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "rhog is null");
        return false;
    }
    if (nspin != 1 && nspin != 2 && nspin != 4)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "nspin must be 1, 2, or 4");
        return false;
    }

    if (!module_charge::ChargeWriteScope::before_backup())
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "Previous density backup failed");
        return false;
    }
    std::ofstream ofs;
    const auto* option = std::getenv("ABACUS_RT_FINAL_TRACE");
    const bool detail = option && std::strcmp(option, "1") == 0;
    const auto begin = std::chrono::steady_clock::now();
    std::ifstream previous;
    const int writer = open_rhog(ofs, previous, fchg, gamma_only, pw_rho->npwtot, nspin, GT, pw_world);
    if (writer == header_error)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "File I/O failure: cannot open file " + fchg);
        return false;
    }
    if (writer == single || writer == refresh || writer == overlap)
    {
        const auto opened = std::chrono::steady_clock::now();
        bool reused = false;
        auto* scope = module_charge::ChargeWriteScope::available();
        std::shared_ptr<ScalarRecords> data;
        if (writer == overlap)
        {
            int missing = !scope;
            Parallel::reduce_all(missing, pw_world);
            if (!missing) { data = std::make_shared<ScalarRecords>(); }
        }
        const bool success = write_gathered_records(ofs, previous, reused, *pw_rho, nspin, rhog, pw_world, data.get());
        if (data && success)
        {
            schedule_records(pw_world, data, *scope, pw_rho->npwtot,
                             std::chrono::duration<double>(opened-begin).count(),
                             std::chrono::duration<double>(std::chrono::steady_clock::now()-opened).count(), detail);
            return true;
        }
        if (detail)
        {
            const auto done = std::chrono::steady_clock::now();
            std::fprintf(stderr, "RT_RHOG rank=%d writer=%d count=%d open=%.9g records=%.9g reused=%d ok=%d\n",
                pw_world.rank(), writer, pw_rho->npwtot, std::chrono::duration<double>(opened-begin).count(),
                std::chrono::duration<double>(done-opened).count(), int(reused), int(success));
        }
        if (!success)
        {
            warn(os_warning, pw_world, "module_charge::write_rhog", "Failed to write density records to " + fchg);
        }
        return success;
    }
    return append_rank_records(fchg, pw_rho, nspin, rhog, pw_world);
}

// self-consistency test with the following python code
// import numpy as np

// with open("rhog_read.txt") as f:
//     read = f.readlines()

// with open("rhog_write.txt") as f:
//     write = f.readlines()

// # convert c++ stype complex number (a,b) to python complex
// def to_complex(s):
//     a, b = s.replace("(", "").replace(")", "").split(",")
//     return complex(float(a), float(b))

// read = [[to_complex(rhog) for rhog in spin.strip().split()] for spin in read]
// write = [[to_complex(rhog) for rhog in spin.strip().split()] for spin in write]

// diff = np.array(read) - np.array(write)
// print(np.max(np.abs(diff)))
// test system: integrated test 118_PW_CHG_BINARY
// yielding error 5.290000000000175e-11
