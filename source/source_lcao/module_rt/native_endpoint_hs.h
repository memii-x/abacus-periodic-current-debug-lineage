#ifndef NATIVE_ENDPOINT_HS_H
#define NATIVE_ENDPOINT_HS_H

#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_base/parallel_reduce.h"
#include "source_estate/module_charge/charge.h"
#include "source_basis/module_pw/pw_basis.h"
#include <algorithm>
#include <array>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace module_rt
{
struct NativeEndpointGrid
{
    std::array<int, 9> layout;
    std::vector<double> values;

    NativeEndpointGrid(const Charge& charge, const ModuleBase::matrix& potential,
                       const ModulePW::PW_Basis& basis)
    {
        layout = {{charge.nrxx, charge.nspin, potential.nr, potential.nc,
                   basis.nx, basis.ny, basis.nz, basis.startz_current, basis.nplane}};
        for (int spin = 0; spin < charge.nspin; ++spin)
        { values.insert(values.end(), charge.rho[spin], charge.rho[spin] + charge.nrxx); }
        values.insert(values.end(), potential.c, potential.c + potential.nr * potential.nc);
    }

    void write(std::ostream& stream) const
    {
        stream.write(reinterpret_cast<const char*>(layout.data()), sizeof(int) * layout.size());
        stream.write(reinterpret_cast<const char*>(values.data()), sizeof(double) * values.size());
    }

    void read(std::istream& stream)
    {
        std::array<int, 9> saved;
        stream.read(reinterpret_cast<char*>(saved.data()), sizeof(int) * saved.size());
        if (saved != layout) { throw std::runtime_error("Native endpoint FFT-grid ownership mismatch"); }
        stream.read(reinterpret_cast<char*>(values.data()), sizeof(double) * values.size());
    }

    void apply(Charge& charge, ModuleBase::matrix& potential) const
    {
        std::size_t offset = 0;
        for (int spin = 0; spin < charge.nspin; ++spin)
        {
            std::copy(values.begin() + offset, values.begin() + offset + charge.nrxx, charge.rho[spin]);
            offset += charge.nrxx;
        }
        std::copy(values.begin() + offset, values.end(), potential.c);
    }
};

// Native H/S companion to the labelled EXX checkpoint. The EXX reader validates
// geometry, field and actual BLACS distribution before this payload is consumed.
template <typename T>
struct NativeEndpointMatrix
{
    std::vector<int> topology;
    std::vector<T> values;

    explicit NativeEndpointMatrix(const hamilt::HContainer<T>& matrix)
    {
        for (int i = 0; i < matrix.size_atom_pairs(); ++i)
        {
            const auto& pair = matrix.get_atom_pair(i);
            topology.insert(topology.end(), {pair.get_atom_i(), pair.get_atom_j(),
                pair.get_row_size(), pair.get_col_size(), pair.get_R_size()});
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                const auto r = pair.get_R_index(ir);
                topology.insert(topology.end(), {r.x, r.y, r.z});
                const T* data = pair.get_pointer(ir);
                values.insert(values.end(), data, data + pair.get_size());
            }
        }
    }

    void write(std::ostream& stream) const
    {
        const std::size_t keys = topology.size();
        const std::size_t count = values.size();
        stream.write(reinterpret_cast<const char*>(&keys), sizeof(keys));
        stream.write(reinterpret_cast<const char*>(&count), sizeof(count));
        stream.write(reinterpret_cast<const char*>(topology.data()), keys * sizeof(int));
        stream.write(reinterpret_cast<const char*>(values.data()), count * sizeof(T));
    }

    void read(std::istream& stream)
    {
        std::size_t keys = 0;
        std::size_t count = 0;
        stream.read(reinterpret_cast<char*>(&keys), sizeof(keys));
        stream.read(reinterpret_cast<char*>(&count), sizeof(count));
        if (keys != topology.size() || count != values.size())
        { throw std::runtime_error("Native endpoint H/S topology size mismatch"); }
        std::vector<int> saved(keys);
        stream.read(reinterpret_cast<char*>(saved.data()), keys * sizeof(int));
        if (saved != topology) { throw std::runtime_error("Native endpoint H/S topology mismatch"); }
        stream.read(reinterpret_cast<char*>(values.data()), count * sizeof(T));
    }

    void apply(hamilt::HContainer<T>& matrix) const
    {
        std::size_t offset = 0;
        for (int i = 0; i < matrix.size_atom_pairs(); ++i)
        {
            auto& pair = matrix.get_atom_pair(i);
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                std::copy(values.begin() + offset, values.begin() + offset + pair.get_size(), pair.get_pointer(ir));
                offset += pair.get_size();
            }
        }
    }
};

template <typename T>
std::string native_endpoint_hs_path(const std::string& directory, const int step,
                                   const hamilt::HContainer<T>& matrix)
{
    const auto* layout = matrix.get_paraV();
    return directory + "/RT_HS_ENDPOINT_" + std::to_string(step) + "_"
        + std::to_string(layout->get_coord_row()) + "_" + std::to_string(layout->get_coord_col()) + ".bin";
}

template <typename T>
void write_native_endpoint_hs(const std::string& directory, const int step,
                              const hamilt::HContainer<T>& h, const hamilt::HContainer<T>& s,
                              const Charge& charge, const ModuleBase::matrix& potential,
                              const ModulePW::PW_Basis& basis)
{
    const std::string path = native_endpoint_hs_path(directory, step, h);
    const std::string temporary = path + ".tmp";
    int failed = 0;
    try
    {
        std::ofstream stream(temporary, std::ios::binary | std::ios::trunc);
        stream.exceptions(std::ios::badbit | std::ios::failbit);
        const int scalar_bytes = sizeof(T);
        stream.write("RTHSEND2", 8);
        stream.write(reinterpret_cast<const char*>(&step), sizeof(step));
        stream.write(reinterpret_cast<const char*>(&scalar_bytes), sizeof(scalar_bytes));
        const NativeEndpointMatrix<T> hs(h);
        const NativeEndpointMatrix<T> ss(s);
        hs.write(stream);
        ss.write(stream);
        const NativeEndpointGrid grid(charge, potential, basis);
        grid.write(stream);
        stream.close();
        if (std::rename(temporary.c_str(), path.c_str()) != 0) { failed = 1; }
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_all(failed);
    if (failed) { throw std::runtime_error("Cannot write native endpoint H/S"); }
}

template <typename T>
void restore_native_endpoint_hs(const std::string& directory, const int step,
                                hamilt::HContainer<T>& h, hamilt::HContainer<T>& s,
                                Charge& charge, ModuleBase::matrix& potential,
                                const ModulePW::PW_Basis& basis)
{
    NativeEndpointMatrix<T> hs(h);
    NativeEndpointMatrix<T> ss(s);
    NativeEndpointGrid grid(charge, potential, basis);
    int failed = 0;
    try
    {
        const std::string path = native_endpoint_hs_path(directory, step, h);
        std::ifstream stream(path, std::ios::binary);
        stream.exceptions(std::ios::badbit | std::ios::failbit);
        char magic[8];
        int saved_step = -1;
        int scalar_bytes = 0;
        stream.read(magic, 8);
        stream.read(reinterpret_cast<char*>(&saved_step), sizeof(saved_step));
        stream.read(reinterpret_cast<char*>(&scalar_bytes), sizeof(scalar_bytes));
        if (std::string(magic, 8) != "RTHSEND2" || step != saved_step || scalar_bytes != sizeof(T))
        { throw std::runtime_error("Native endpoint H/S identity mismatch"); }
        hs.read(stream);
        ss.read(stream);
        grid.read(stream);
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_all(failed);
    if (failed) { throw std::runtime_error("Missing, damaged or mismatched RT_HS_ENDPOINT checkpoint"); }
    hs.apply(h);
    ss.apply(s);
    grid.apply(charge, potential);
}
}
#endif
