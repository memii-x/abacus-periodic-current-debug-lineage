#include "scalar_restart.h"

#ifdef __MPI
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_grid.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/chg_extra.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace module_rt
{
namespace
{
using History = module_charge::Charge_Extra;
using Mesh = ModulePW::PW_Basis;
using Header = std::array<int, 11>;
using Grid = std::vector<double>;

std::string filename(const std::string& directory, int step)
{
    return directory + "Restart_density_" + std::to_string(step) + ".bin";
}

Header metadata(const Mesh& mesh, History& history, const ScalarEndpoint& endpoint)
{
    const int atoms = static_cast<int>(history.get_dis_now().size());
    return {{0x52544432, endpoint.step, mesh.nx, mesh.ny, mesh.nz, history.get_nspin(),
             history.get_pot_order(), atoms, history.get_istep(), endpoint.stride, endpoint.cell.nat}};
}

Grid identity(const ScalarEndpoint& endpoint)
{
    const auto& cell = endpoint.cell;
    Grid values = {endpoint.dt, cell.lat0, endpoint.field.x, endpoint.field.y, endpoint.field.z};
    for (int i = 0; i < 3; ++i)
    {
        values.push_back(cell.a1[i]);
        values.push_back(cell.a2[i]);
        values.push_back(cell.a3[i]);
    }
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atom = cell.atoms[type];
        for (int index = 0; index < atom.na; ++index)
        {
            values.push_back(type);
            values.push_back(atom.mass);
            for (int axis = 0; axis < 3; ++axis) { values.push_back(atom.taud[index][axis]); }
        }
    }
    return values;
}

bool compatible(const Grid& saved, const Grid& current)
{
    for (std::size_t i = 0; i < current.size(); ++i)
    {
        double difference = saved[i] - current[i];
        // STRU may wrap a direct coordinate at a periodic boundary.
        if (i >= 14 && (i - 14) % 5 >= 2) { difference -= std::round(difference); }
        const double tolerance = 1.e-11 * std::max(1.0, std::abs(current[i]));
        if (!std::isfinite(difference) || std::abs(difference) > tolerance) { return false; }
    }
    return true;
}

void distribute(const Mesh& mesh, Grid& global, double* local)
{
    Parallel_Common::bcast_data(global.data(), mesh.nxyz, mesh.pool_world, 0);
    if (mesh.nplane == 0) { return; }
    for (int xy = 0; xy < mesh.nx * mesh.ny; ++xy)
    {
        const int begin = xy * mesh.nz + mesh.startz_current;
        std::copy_n(global.data() + begin, mesh.nplane, local + xy * mesh.nplane);
    }
}

// after_scf shifts the three charge differences once before they are used.
// The oldest entry is discarded on that shift. A linear extrapolator
// consumes only the most recent old difference, a quadratic one needs two.
int ages(const History& history)
{
    return std::max(0, std::min(2, history.get_pot_order() - 1));
}

std::vector<ModuleBase::Vector3<double>>* displacements(History& h, int age)
{
    if (age == 0) { return &h.get_dis_now(); }
    if (age == 1) { return &h.get_dis_old1(); }
    return &h.get_dis_old2();
}

void transfer_vectors(History& h, Grid& values, bool restore)
{
    std::size_t at = 0;
    for (int age = 0; age < 3; ++age)
    {
        for (auto& atom : *displacements(h, age))
        {
            for (int d = 0; d < 3; ++d)
            {
                if (restore) { atom[d] = values[at]; }
                else { values[at] = atom[d]; }
                ++at;
            }
        }
    }
}

void check_io(int failed, const Mesh& mesh, const std::string& path)
{
    Parallel_Reduce::reduce_comm_in_place(&failed, 1, MPI_MAX, mesh.pool_world);
    if (failed) { throw std::runtime_error("Invalid or incomplete RT input density: " + path); }
}
} // namespace

void save_scalar_input(const std::string& directory, const ScalarEndpoint& endpoint,
                       const Mesh& mesh, const Parallel_Grid& grid,
                       const double* input_density, History& history)
{
    const auto path = filename(directory, endpoint.step);
    const std::string part = path + ".part";
    const Header header = metadata(mesh, history, endpoint);
    const bool root = mesh.poolrank == 0;
    Grid global(root ? mesh.nxyz : 0);
    std::ofstream out;
    if (root)
    {
        out.open(part, std::ios::binary | std::ios::trunc);
        out.write(reinterpret_cast<const char*>(header.data()), sizeof(header));
        const Grid state = identity(endpoint);
        out.write(reinterpret_cast<const char*>(state.data()), state.size() * sizeof(double));
        Grid vectors(9 * header[7]);
        transfer_vectors(history, vectors, false);
        if (!vectors.empty())
        {
            out.write(reinterpret_cast<const char*>(vectors.data()), vectors.size() * sizeof(double));
        }
    }
    const int count = ages(history);
    for (int i = 0; i <= count; ++i)
    {
        const double* field = input_density;
        if (i == 1) { field = history.get_delta_rho1()[0].data(); }
        if (i == 2) { field = history.get_delta_rho2()[0].data(); }
        grid.reduce(global.data(), field, false);
        if (root) { out.write(reinterpret_cast<const char*>(global.data()), global.size() * sizeof(double)); }
    }
    int failed = 0;
    if (root)
    {
        out.close();
        failed = !out || std::rename(part.c_str(), path.c_str()) != 0;
        if (failed) { std::remove(part.c_str()); }
    }
    check_io(failed, mesh, path);
}

bool load_scalar_input(const std::string& directory, const ScalarEndpoint& endpoint,
                       const Mesh& mesh,
                       double* input_density, History& history)
{
    const auto path = filename(directory, endpoint.step);
    const bool root = mesh.poolrank == 0;
    Header expected = metadata(mesh, history, endpoint);
    Grid vectors(9 * expected[7]);
    int info[3] = {};
    std::ifstream in;
    if (root)
    {
        in.open(path, std::ios::binary);
        if (!in) { info[0] = errno == ENOENT ? 1 : 2; }
        else
        {
            Header header = {};
            in.read(reinterpret_cast<char*>(header.data()), sizeof(header));
            const Grid state = identity(endpoint);
            Grid saved(state.size());
            in.read(reinterpret_cast<char*>(saved.data()), saved.size() * sizeof(double));
            expected[8] = header[8];
            info[1] = header[8];
            if (!vectors.empty())
            {
                in.read(reinterpret_cast<char*>(vectors.data()), vectors.size() * sizeof(double));
            }
            const bool finite = std::all_of(vectors.begin(), vectors.end(), [](double x) { return std::isfinite(x); });
            info[2] = !in || expected != header || header[8] < 0 || header[8] > endpoint.step
                || !finite || !compatible(saved, state);
        }
    }
    Parallel_Reduce::reduce_comm_in_place(info, 3, MPI_MAX, mesh.pool_world);
    if (info[0] == 1) { return false; }
    if (info[0] || info[2]) { throw std::runtime_error("Incompatible RT input density: " + path); }
    if (!vectors.empty())
    {
        const int n = static_cast<int>(vectors.size());
        Parallel_Common::bcast_data(vectors.data(), n, mesh.pool_world, 0);
        transfer_vectors(history, vectors, true);
    }
    history.set_istep(info[1]);
    Grid global(mesh.nxyz);
    const int count = ages(history);
    for (int i = 0; i <= count; ++i)
    {
        int failed = 0;
        if (root)
        {
            in.read(reinterpret_cast<char*>(global.data()), global.size() * sizeof(double));
            failed = !in || !std::all_of(global.begin(), global.end(), [](double x) { return std::isfinite(x); });
            if (i == count && (in.peek() != std::char_traits<char>::eof() || in.bad())) { failed = 1; }
        }
        check_io(failed, mesh, path);
        double* field = input_density;
        if (i == 1) { field = history.get_delta_rho1()[0].data(); }
        if (i == 2) { field = history.get_delta_rho2()[0].data(); }
        distribute(mesh, global, field);
    }
    return true;
}
} // namespace module_rt
#endif
