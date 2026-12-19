#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <exception>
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
    std::string target;
    std::string temporary;

    ~ScalarRecords()
    {
        if (!temporary.empty()) { std::remove(temporary.c_str()); }
    }

    bool stage(const std::string& filename)
    {
        target = filename;
        std::string pattern = target + ".part.XXXXXX";
        const int fd = mkstemp(&pattern[0]);
        if (fd < 0) { return false; }
        temporary.swap(pattern);
        return ::close(fd) == 0;
    }

    bool publish()
    {
        if (temporary.empty()) { return true; }
        if (std::rename(temporary.c_str(), target.c_str()) != 0) { return false; }
        temporary.clear();
        return true;
    }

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
            try { success = pending->get() && data->publish(); }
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

// Native ABACUS markers count elements, not bytes. A short read must
// return to the collective error path instead of exiting on rank zero.
template <typename T>
bool read_record(std::ifstream& in, T* values, int count)
{
    int marker = 0;
    const std::streamsize bytes = sizeof(T) * static_cast<std::streamsize>(count);
    return in.read(reinterpret_cast<char*>(&marker), sizeof(marker)) && marker == count
        && in.read(reinterpret_cast<char*>(values), bytes)
        && in.read(reinterpret_cast<char*>(&marker), sizeof(marker)) && marker == count;
}

bool read_density_header(std::ifstream& in, int* header)
{
    double lattice[9];
    if (!read_record(in, header, 3) || !read_record(in, lattice, 9))
    {
        return false;
    }
    const int count = header[1];
    const int spins = header[2];
    if ((header[0] != 0 && header[0] != 1) || count <= 0 || count > std::numeric_limits<int>::max() / 3
        || (spins != 1 && spins != 2 && spins != 4))
    {
        return false;
    }
    for (double value : lattice)
    {
        if (!std::isfinite(value))
        {
            return false;
        }
    }
    // Bound allocations using the file, not the current plane-wave cutoff.
    const auto cursor = in.tellg();
    const std::streamoff remaining = (2LL + 3LL * count + 2LL * spins) * sizeof(int)
                                    + 1LL * count * spins * sizeof(std::complex<double>);
    in.seekg(0, std::ios::end);
    return in && in.tellg() - cursor == remaining && in.seekg(cursor);
}

int fft_coordinate(int g, int n)
{
    if (g < -((n - 1) / 2) || g > n / 2)
    {
        return -1;
    }
    return g < 0 ? g + n : g;
}

// Lookup from the actual local list. A stick can be owned here while
// a particular z on that stick lies outside the current cutoff.
bool map_miller(const ModulePW::PW_Basis& pw, const std::vector<int>& miller, std::vector<int>& source)
{
    if (pw.fftnx <= 0 || pw.fftny <= 0 || pw.fftnxy <= 0
        || 1LL * pw.fftnx * pw.fftny != pw.fftnxy || 1LL * pw.fftnxy * pw.nz != pw.fftnxyz
        || pw.npw < 0 || pw.npw > pw.fftnxyz || (pw.npw && (!pw.ig2isz || !pw.is2fftixy)))
    {
        return false;
    }
    std::vector<int> index(pw.fftnxyz, -1);
    for (std::size_t i = 0; i < miller.size(); i += 3)
    {
        const int x = fft_coordinate(miller[i], pw.nx);
        const int y = fft_coordinate(miller[i + 1], pw.ny);
        const int z = fft_coordinate(miller[i + 2], pw.nz);
        if (x < 0 || x >= pw.fftnx || y < 0 || y >= pw.fftny || z < 0)
        {
            continue;
        }
        int& slot = index[(x * pw.fftny + y) * pw.nz + z];
        if (slot >= 0)
        {
            return false;
        }
        slot = static_cast<int>(i / 3);
    }
    source.resize(pw.npw);
    for (int ig = 0; ig < pw.npw; ++ig)
    {
        const int isz = pw.ig2isz[ig];
        if (isz < 0 || isz / pw.nz >= pw.nst)
        {
            return false;
        }
        const int xy = pw.is2fftixy[isz / pw.nz];
        if (xy < 0 || xy >= pw.fftnxy)
        {
            return false;
        }
        int& slot = index[xy * pw.nz + isz % pw.nz];
        if (slot == -2)
        {
            return false;
        }
        source[ig] = slot;
        slot = -2;
    }
    return true;
}
} // namespace

bool module_charge::read_rhog(const std::string& filename,
                              const ModulePW::PW_Basis* pw_rhod,
                              const int nspin,
                              std::complex<double>** rhog,
                              const Parallel::ParaWorld& pw_world,
                              std::ostream* os_warning)
{
    const auto fail = [&](const std::string& reason)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", reason);
        return false;
    };
    const bool root = pw_world.rank() == 0;
    int channels = nspin;
    Parallel::bcast_int(channels, pw_world);
    int invalid = !pw_rhod || !rhog || channels != nspin || (nspin != 1 && nspin != 2 && nspin != 4)
                  || pw_rhod->nx <= 0 || pw_rhod->ny <= 0 || pw_rhod->nz <= 0;
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("invalid PW_Basis, rhog or nspin on one or more ranks");
    }

    std::ifstream in;
    int header[3] = {};
    int status = 0;
    if (root)
    {
        in.open(filename, std::ios::binary);
        if (!in)
        {
            status = 1;
        }
        else if (!read_density_header(in, header))
        {
            status = 2;
        }
    }
    Parallel::bcast_int(status, pw_world);
    if (status == 1)
    {
        return fail("Can't open file " + filename);
    }
    if (status == 2)
    {
        return fail("invalid density header or file length in " + filename);
    }
    Parallel::bcast_int(header, 3, pw_world);
    const int count = header[1];
    const int spins = header[2];
    if (count > pw_rhod->npwtot)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are not used");
    }
    else if (count < pw_rhod->npwtot)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are missing");
    }
    if (spins < nspin)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "some spin channels in file are missing");
    }
    invalid = header[0] != pw_rhod->gamma_only;
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("gamma_only read from file is inconsistent with INPUT");
    }
    if (spins > nspin)
    {
        return fail("more spin channels in file than in INPUT");
    }

    std::vector<int> miller;
    std::vector<int> source;
    std::vector<std::complex<double>> values;
    std::vector<std::complex<double>> staged;
    try
    {
        miller.resize(3 * count);
        for (int is = 0; is < nspin; ++is)
        {
            if (pw_rhod->npw && !rhog[is])
            {
                invalid = 1;
            }
        }
    }
    catch (const std::exception&)
    {
        invalid = 1;
    }
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("invalid density buffer or Miller allocation failure");
    }
    bool ok = !root || read_record(in, miller.data(), 3 * count);
    Parallel::bcast_bool(ok, pw_world);
    if (!ok)
    {
        return fail("invalid Miller record in " + filename);
    }
    Parallel::bcast_int(miller.data(), 3 * count, pw_world);
    try
    {
        invalid = !map_miller(*pw_rhod, miller, source);
        if (!invalid)
        {
            values.resize(count);
            staged.resize(source.size() * nspin);
        }
    }
    catch (const std::exception&)
    {
        invalid = 1;
    }
    Parallel::reduce_max(invalid, pw_world);
    if (invalid)
    {
        return fail("invalid Miller mapping or density allocation failure");
    }
    int matched = std::any_of(source.begin(), source.end(), [](int i) { return i >= 0; });
    Parallel::reduce_max(matched, pw_world);
    if (!matched)
    {
        return fail("no common plane waves in " + filename);
    }

    // Publish only after every component, including its trailing marker,
    // has been checked. Keep zero-filled channels for legacy spin upgrades.
    for (int is = 0; is < spins; ++is)
    {
        if (root)
        {
            ok = read_record(in, values.data(), count);
            for (const auto& value : values)
            {
                if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                {
                    ok = false;
                    break;
                }
            }
        }
        Parallel::bcast_bool(ok, pw_world);
        if (!ok)
        {
            return fail("invalid density record in " + filename);
        }
        Parallel::bcast_complex(values.data(), count, pw_world);
        const int target = (spins == 2 && nspin == 4 && is == 1) ? 3 : is;
        for (std::size_t ig = 0; ig < source.size(); ++ig)
        {
            if (source[ig] >= 0)
            {
                staged[target * source.size() + ig] = values[source[ig]];
            }
        }
    }
    if (!source.empty())
    {
        for (int is = 0; is < nspin; ++is)
        {
            std::copy_n(staged.data() + is * source.size(), source.size(), rhog[is]);
        }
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
    auto* scope = module_charge::ChargeWriteScope::available();
    // A final backup may overlap observation and force evaluation. Only
    // replace the public path after the private stream has closed cleanly.
    int paired = 0;
    std::shared_ptr<ScalarRecords> data;
    if (pw_world.rank() == 0 && scope && scope->checkpoint() && nspin == 1
        && !std::getenv("ABACUS_RT_RHOG")
        && module_charge::ChargeWriteScope::gather(nspin, pw_world.size(), pw_rho->npwtot))
    {
        paired = 1;
    }
    Parallel::bcast_int(paired, pw_world);
    if (paired)
    {
        int missing = !scope || !scope->checkpoint();
        Parallel::reduce_all(missing, pw_world);
        if (!missing)
        {
            data = std::make_shared<ScalarRecords>();
            bool ready = pw_world.rank() != 0 || data->stage(fchg);
            Parallel::bcast_bool(ready, pw_world);
            if (!ready) { return false; }
        }
    }
    const std::string& path = data && pw_world.rank() == 0 ? data->temporary : fchg;
    const int writer = open_rhog(ofs, previous, path, gamma_only, pw_rho->npwtot, nspin, GT, pw_world);
    if (writer == header_error)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "File I/O failure: cannot open file " + fchg);
        return false;
    }
    if (writer == single || writer == refresh || writer == overlap)
    {
        const auto opened = std::chrono::steady_clock::now();
        bool reused = false;
        if (!data && writer == overlap)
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
