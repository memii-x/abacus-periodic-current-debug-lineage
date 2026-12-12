#include "imag_time_native_seed.h"
#include "source_base/constants.h"
#include "source_base/electric_field_units.h"

#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"

#include <algorithm>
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

std::string restart_path(const std::string& directory)
{
    if (directory.empty()) { throw std::invalid_argument("Missing sHG restart directory"); }
    return directory + (directory.back() == '/' ? "SHG_IMAG_RESTART" : "/SHG_IMAG_RESTART");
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

ModuleBase::Vector3<double> IonicFieldImages::position(const int atom) const
{
    const int first = 3 * atom;
    return {positions[first], positions[first + 1], positions[first + 2]};
}

std::vector<ModuleBase::Vector3<double>> IonicFieldImages::advance(const UnitCell& cell, const bool continuing)
{
    using Vector = ModuleBase::Vector3<double>;
    std::vector<Vector> changes;
    if (!continuing)
    {
        positions.resize(3 * cell.nat);
        offsets.assign(3 * cell.nat, 0);
    }
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        const auto& wrapped = cell.get_tau(atom);
        Vector image;
        if (continuing)
        {
            const auto displacement = (wrapped - position(atom)) * cell.GT;
            for (int axis = 0; axis < 3; ++axis)
            {
                int& previous = offsets[3 * atom + axis];
                const int next = std::lround(displacement[axis]);
                if (next != previous)
                {
                    if (changes.empty()) { changes.resize(cell.nat); }
                    changes[atom][axis] = next - previous;
                }
                previous = next;
                image[axis] = next;
            }
        }
        const auto unwrapped = wrapped - image * cell.latvec;
        for (int axis = 0; axis < 3; ++axis) { positions[3 * atom + axis] = unwrapped[axis]; }
    }
    return changes;
}

std::array<std::vector<int>, 3> IonicFieldImages::ao_images(const UnitCell& cell, const int orbitals) const
{
    std::array<std::vector<int>, 3> result;
    for (int axis = 0; axis < 3; ++axis)
    {
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            if (offsets[3 * atom + axis] == 0) { continue; }
            auto& images = result[axis];
            images.resize(orbitals);
            for (int row = 0; row < orbitals; ++row) { images[row] = offsets[3 * cell.iwt2iat[row] + axis]; }
            break;
        }
    }
    return result;
}

std::array<double, 3> imaginary_time_field_ha(const Input_para& input)
{
    std::array<double, 3> field;
    for (int cart = 0; cart < 3; ++cart)
    {
        field[cart] = input.shg_imag_field[cart];
        if (input.shg_imag_field_unit == "V/Angstrom")
        {
            field[cart] = ModuleBase::electric_field_vangstrom_to_ha(field[cart]);
        }
    }
    return field;
}

void write_imag_time_structure(const std::string& path, const UnitCell& cell)
{
    std::ofstream output(path);
    output << std::setprecision(std::numeric_limits<double>::max_digits10);
    output << "# Geometry of the accepted sHG electronic seed; check ionic convergence in the run log.\n";
    output << "ATOMIC_SPECIES\n";
    for (int type = 0; type < cell.ntype; ++type)
    {
        output << cell.atoms[type].label << ' ' << cell.atoms[type].mass << ' ' << cell.pseudo_fn[type] << '\n';
    }
    output << "\nNUMERICAL_ORBITAL\n";
    for (const auto& orbital : cell.orbital_fn) { output << orbital << '\n'; }
    output << "\nLATTICE_CONSTANT\n" << cell.lat0 << "\n\nLATTICE_VECTORS\n";
    for (const auto& vector : {cell.a1, cell.a2, cell.a3})
    {
        output << vector.x << ' ' << vector.y << ' ' << vector.z << '\n';
    }
    output << "\nATOMIC_POSITIONS\nDirect\n";
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atom = cell.atoms[type];
        output << '\n' << atom.label << "\n0\n" << atom.na << '\n';
        for (int i = 0; i < atom.na; ++i)
        {
            const auto& position = atom.taud[i];
            const auto& moment = atom.m_loc_[i];
            output << position.x << ' ' << position.y << ' ' << position.z
                   << " m " << atom.mbl[i].x << ' ' << atom.mbl[i].y << ' ' << atom.mbl[i].z
                   << " mag " << moment.x << ' ' << moment.y << ' ' << moment.z << '\n';
        }
    }
    output.close();
    if (!output) { throw std::runtime_error("Cannot write the accepted sHG seed geometry"); }
}

void write_imag_time_seed(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                          const Input_para& input, const int ao_count)
{
    const std::vector<double> legacy;
    write_imag_time_seed(directory, cell, points, input, ao_count, legacy);
}

void write_imag_time_seed(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                          const Input_para& input, const int ao_count, const std::vector<double>& phases)
{
    write_imag_time_restart(directory, cell, points, input, ao_count, phases, -1);
}

int imag_time_wfc_step(const std::string& directory)
{
    if (std::ifstream(seed_path(directory)).good()) { return 0; }
    std::ifstream saved(restart_path(directory));
    if (!saved) { return -1; }
    int step = -1;
    if (!(saved >> step) || step < 0)
    {
        throw std::invalid_argument("Invalid ionic step in sHG restart");
    }
    return step;
}

void write_imag_time_restart(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                             const Input_para& input, const int ao_count, const std::vector<double>& phases,
                             const int step)
{
    const IonicFieldImages images;
    write_imag_time_restart(directory, cell, points, input, ao_count, phases, step, images);
}

void write_imag_time_restart(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                             const Input_para& input, const int ao_count, const std::vector<double>& phases,
                             const int step, const IonicFieldImages& images)
{
    const std::string path = step < 0 ? seed_path(directory) : restart_path(directory);
    const std::string temporary = path + ".tmp";
    std::ofstream output(temporary);
    if (step >= 0) { output << step << '\n'; }
    output << seed_version << '\n';
    output << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const double field : imaginary_time_field_ha(input))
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
    if (!phases.empty())
    {
        output << "WILSON_PHASES_V1 " << phases.size() << '\n';
        for (const double phase : phases)
        {
            output << phase << '\n';
        }
    }
    if (!phases.empty() && std::any_of(images.offsets.begin(), images.offsets.end(), [](int n) { return n != 0; }))
    {
        output << "IONIC_IMAGES_V1 " << images.offsets.size() << '\n';
        for (const int offset : images.offsets) { output << offset << '\n'; }
    }
    output.close();
    if (!output || std::rename(temporary.c_str(), path.c_str()) != 0)
    {
        throw std::runtime_error("Cannot publish the sHG imaginary-time seed representation");
    }
}

namespace
{
std::vector<double> read_seed(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                              const Input_para& input, const int ao_count,
                              const ModuleBase::Vector3<double>& field_ha, IonicFieldImages* images)
{
    const bool static_restart = images != nullptr;
    const bool intermediate = static_restart && !std::ifstream(seed_path(directory)).good();
    const std::string path = intermediate ? restart_path(directory) : seed_path(directory);
    std::ifstream saved(path);
    if (intermediate)
    {
        int step = -1;
        if (!(saved >> step) || step < 0) { throw std::invalid_argument("Invalid sHG ionic restart index"); }
    }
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
            throw std::invalid_argument("Field differs from the sHG seed field");
        }
    }
    for (const int expected : seed_layout(cell, points, input, ao_count))
    {
        int recorded = 0;
        if (!(saved >> recorded) || recorded != expected)
        {
            throw std::invalid_argument("AO, band or full-k layout differs from the sHG seed");
        }
    }
    const auto geometry = seed_geometry(cell, points, input);
    const std::size_t positions_begin = 3 + input.hubbard_u_eV.size() + 9;
    const std::size_t positions_end = positions_begin + 3 * cell.nat;
    if (images)
    {
        images->positions.resize(3 * cell.nat);
        images->offsets.assign(3 * cell.nat, 0);
    }
    for (std::size_t i = 0; i < geometry.size(); ++i)
    {
        const bool moving_ion = static_restart && i >= positions_begin && i < positions_end;
        double recorded = 0.0;
        if (!(saved >> recorded) || !std::isfinite(recorded)
            || (!moving_ion && std::abs(recorded - geometry[i]) > 1e-10))
        {
            throw std::invalid_argument("Geometry, k ordering or material settings differ from the sHG seed");
        }
        if (moving_ion) { images->positions[i - positions_begin] = recorded / cell.lat0; }
    }
    saved.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    for (const std::string& expected : seed_basis(cell, input))
    {
        std::string recorded;
        if (!std::getline(saved, recorded) || recorded != expected)
        {
            throw std::invalid_argument("Pseudopotential or orbital names differ from the sHG seed");
        }
    }
    std::string tag;
    if (!(saved >> tag))
    {
        return {}; // V1 seed without a Wilson continuation record.
    }
    std::size_t count = 0;
    const std::size_t maximum = static_cast<std::size_t>(points.get_nkstot()) * input.nbands * 3;
    if (tag != "WILSON_PHASES_V1" || !(saved >> count) || count == 0 || count > maximum)
    {
        throw std::invalid_argument("Invalid sHG Wilson phase record");
    }
    std::vector<double> phases(count);
    for (double& value : phases)
    {
        if (!(saved >> value) || !std::isfinite(value))
        {
            throw std::invalid_argument("Incomplete sHG Wilson phase record");
        }
    }
    if (images && (saved >> tag))
    {
        if (tag != "IONIC_IMAGES_V1" || !(saved >> count) || count != images->offsets.size())
        {
            throw std::invalid_argument("Invalid sHG ionic image layout");
        }
        for (int atom = 0; atom < cell.nat; ++atom)
        {
            ModuleBase::Vector3<double> shift;
            for (int axis = 0; axis < 3; ++axis)
            {
                int& offset = images->offsets[3 * atom + axis];
                if (!(saved >> offset)) { throw std::invalid_argument("Incomplete sHG ionic image record"); }
                shift[axis] = offset;
            }
            const auto translation = shift * cell.latvec;
            for (int axis = 0; axis < 3; ++axis) { images->positions[3 * atom + axis] -= translation[axis]; }
        }
    }
    return phases;
}
} // namespace

std::vector<double> read_imag_time_phases(const std::string& directory, const UnitCell& cell,
                                          const K_Vectors& points, const Input_para& input, const int ao_count)
{
    IonicFieldImages images;
    return read_imag_time_phases(directory, cell, points, input, ao_count, images);
}

std::vector<double> read_imag_time_phases(const std::string& directory, const UnitCell& cell,
                                          const K_Vectors& points, const Input_para& input, const int ao_count,
                                          IonicFieldImages& images)
{
    const auto components = imaginary_time_field_ha(input);
    const ModuleBase::Vector3<double> field(components[0], components[1], components[2]);
    return read_seed(directory, cell, points, input, ao_count, field, &images);
}

void validate_imag_time_seed(const std::string& directory, const UnitCell& cell, const K_Vectors& points,
                             const Input_para& input, const int ao_count, const ModuleBase::Vector3<double>& field_ha)
{
    read_seed(directory, cell, points, input, ao_count, field_ha, nullptr);
}
} // namespace module_rt
