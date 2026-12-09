#include "imag_time_native_seed.h"

#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
const char* seed_version = "ABACUS_SHG_IMAG_SEED_V1";

std::string seed_path(const std::string& directory)
{
    if (directory.empty())
    {
        throw std::invalid_argument("sHG seed requires an explicit directory");
    }
    return directory + (directory.back() == '/' ? "SHG_IMAG_SEED" : "/SHG_IMAG_SEED");
}

std::vector<int> seed_layout(const UnitCell& cell, const K_Vectors& points, const Input_para& input, const int ao_count)
{
    std::vector<int> integers = {cell.ntype, cell.nat, points.get_nkstot(), points.nmp[0], points.nmp[1], points.nmp[2],
                                 ao_count, input.nbands, input.nspin, input.lspinorb, input.dft_plus_u, input.gga_grad};
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        integers.push_back(cell.iat2it[atom]);
    }
    integers.insert(integers.end(), input.l_channel.begin(), input.l_channel.end());
    return integers;
}

std::vector<double> seed_geometry(const UnitCell& cell, const K_Vectors& points, const Input_para& input)
{
    std::vector<double> values = {input.nelec, input.ecutwfc, input.onsite_radius};
    values.insert(values.end(), input.hubbard_u_eV.begin(), input.hubbard_u_eV.end());
    for (const auto& lattice : {cell.a1, cell.a2, cell.a3})
    {
        values.push_back(lattice.x * cell.lat0);
        values.push_back(lattice.y * cell.lat0);
        values.push_back(lattice.z * cell.lat0);
    }
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        const auto coordinate = cell.get_tau(atom) * cell.lat0;
        values.insert(values.end(), {coordinate.x, coordinate.y, coordinate.z});
    }
    for (int ik = 0; ik < points.get_nkstot(); ++ik)
    {
        const auto k = points.kvec_d[ik];
        values.insert(values.end(), {k.x, k.y, k.z, points.wk[ik]});
    }
    return values;
}

std::vector<std::string> seed_basis(const UnitCell& cell, const Input_para& input)
{
    std::vector<std::string> names = {input.dft_functional};
    names.insert(names.end(), cell.pseudo_fn.begin(), cell.pseudo_fn.end());
    names.insert(names.end(), cell.orbital_fn.begin(), cell.orbital_fn.end());
    return names;
}
} // namespace

void write_imag_time_seed(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                          const Input_para& input, const int ao_count)
{
    const std::string path = seed_path(directory);
    const std::string temporary = path + ".tmp";
    std::ofstream output(temporary);
    output << seed_version << '\n';
    output << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const double field : input.shg_imag_field)
    {
        output << field << '\n';
    }
    for (const int entry : seed_layout(cell, points, input, ao_count))
    {
        output << entry << '\n';
    }
    for (const double entry : seed_geometry(cell, points, input))
    {
        output << entry << '\n';
    }
    for (const std::string& text : seed_basis(cell, input))
    {
        output << text << '\n';
    }
    output.close();
    if (!output || std::rename(temporary.c_str(), path.c_str()) != 0)
    {
        throw std::runtime_error("Cannot publish the sHG imaginary-time seed representation");
    }
}

void validate_imag_time_seed(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                             const Input_para& input, const int ao_count, const ModuleBase::Vector3<double>& field_ha)
{
    const std::string path = seed_path(directory);
    std::ifstream saved(path);
    std::string version;
    if (!(saved >> version) || version != seed_version)
    {
        throw std::invalid_argument("Missing or invalid sHG imaginary-time seed representation: " + path);
    }
    for (int axis = 0; axis < 3; ++axis)
    {
        double recorded = 0.0;
        if (!(saved >> recorded) || !std::isfinite(recorded) || std::abs(recorded - field_ha[axis]) > 1e-11)
        {
            throw std::invalid_argument("Real-time q=0 field differs from the sHG seed field");
        }
    }
    for (const int expected : seed_layout(cell, points, input, ao_count))
    {
        int recorded = 0;
        if (!(saved >> recorded) || recorded != expected)
        {
            throw std::invalid_argument("Real-time AO, band or full-k layout differs from the sHG seed");
        }
    }
    for (const double expected : seed_geometry(cell, points, input))
    {
        double recorded = 0.0;
        if (!(saved >> recorded) || !std::isfinite(recorded) || std::abs(recorded - expected) > 1e-10)
        {
            throw std::invalid_argument("Real-time geometry, k ordering or material settings differ from the sHG seed");
        }
    }
    saved.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    for (const std::string& expected : seed_basis(cell, input))
    {
        std::string recorded;
        if (!std::getline(saved, recorded) || recorded != expected)
        {
            throw std::invalid_argument("Real-time pseudopotential or orbital names differ from the sHG seed");
        }
    }
}
} // namespace module_rt
