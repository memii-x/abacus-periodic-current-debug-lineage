#ifndef NATIVE_ENDPOINT_HS_H
#define NATIVE_ENDPOINT_HS_H

#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_base/parallel_reduce.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_extra.h"
#include "source_basis/module_pw/pw_basis.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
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

// Preserve both actual SCC inputs when saving the force increment. The natural
// force audit can then compare against the original converged potential change.
struct NativeEndpointSccView
{
    ModuleBase::matrix& increment;
    ModuleBase::matrix& input_potential;
    ModuleBase::matrix& input_charge;
};

// The density history is sampled before after_scf(), which shifts delta_rho
// once at the saved endpoint. Replay restores this pre-shift state so that the
// normal shift runs exactly once, including at internal electronic steps.
struct NativeEndpointScfHistory
{
    std::array<int, 5> layout;
    int step = 0;
    std::array<std::vector<std::vector<double>>, 3> delta;
    std::array<std::vector<ModuleBase::Vector3<double>>, 3> displacement;
    std::array<std::vector<double>, 3> scc_fields;

    void capture(module_charge::Charge_Extra& ce, const int nrxx, const NativeEndpointSccView* scc)
    {
        step = ce.get_istep();
        layout = {{ce.get_nspin(), nrxx, ce.get_pot_order(),
                   static_cast<int>(ce.get_dis_now().size()), scc != nullptr}};
        delta = {{ce.get_delta_rho1(), ce.get_delta_rho2(), ce.get_delta_rho3()}};
        displacement = {{ce.get_dis_now(), ce.get_dis_old1(), ce.get_dis_old2()}};
        if (scc)
        {
            const ModuleBase::matrix* fields[] = {&scc->increment, &scc->input_potential, &scc->input_charge};
            for (std::size_t i = 0; i < scc_fields.size(); ++i)
            {
                const auto& field = *fields[i];
                if (field.nr != layout[0] || field.nc != nrxx)
                { throw std::runtime_error("Native SCC grid shape mismatch"); }
                if (nrxx != 0) { scc_fields[i].assign(field.c, field.c + field.nr * nrxx); }
            }
        }
    }

    void apply(module_charge::Charge_Extra& ce, NativeEndpointSccView* scc)
    {
        ce.set_istep(step);
        ce.get_delta_rho1().swap(delta[0]);
        ce.get_delta_rho2().swap(delta[1]);
        ce.get_delta_rho3().swap(delta[2]);
        ce.get_dis_now().swap(displacement[0]);
        ce.get_dis_old1().swap(displacement[1]);
        ce.get_dis_old2().swap(displacement[2]);
        if (scc)
        {
            ModuleBase::matrix* fields[] = {&scc->increment, &scc->input_potential, &scc->input_charge};
            for (std::size_t i = 0; i < scc_fields.size(); ++i)
            {
                std::copy(scc_fields[i].begin(), scc_fields[i].end(), fields[i]->c);
            }
        }
    }

    void write(std::ostream& stream) const
    {
        stream.write(reinterpret_cast<const char*>(layout.data()), sizeof(int) * layout.size());
        stream.write(reinterpret_cast<const char*>(&step), sizeof(step));
        for (const auto& age : delta)
        {
            for (const auto& spin : age) { write_values(stream, spin); }
        }
        for (const auto& age : displacement)
        {
            for (const auto& atom : age)
            {
                const double xyz[] = {atom.x, atom.y, atom.z};
                stream.write(reinterpret_cast<const char*>(xyz), sizeof(xyz));
            }
        }
        for (const auto& field : scc_fields) { write_values(stream, field); }
    }

    void read(std::istream& stream)
    {
        std::array<int, 5> saved;
        stream.read(reinterpret_cast<char*>(saved.data()), sizeof(int) * saved.size());
        stream.read(reinterpret_cast<char*>(&step), sizeof(step));
        if (saved != layout || step < 0)
        { throw std::runtime_error("Native charge predictor configuration mismatch"); }
        for (auto& age : delta)
        {
            for (auto& spin : age) { read_values(stream, spin); }
        }
        for (auto& age : displacement)
        {
            for (auto& atom : age)
            {
                double xyz[3];
                stream.read(reinterpret_cast<char*>(xyz), sizeof(xyz));
                atom = {xyz[0], xyz[1], xyz[2]};
            }
        }
        for (auto& field : scc_fields) { read_values(stream, field); }
    }

  private:
    static void write_values(std::ostream& stream, const std::vector<double>& values)
    {
        if (!values.empty())
        { stream.write(reinterpret_cast<const char*>(values.data()), sizeof(double) * values.size()); }
    }
    static void read_values(std::istream& stream, std::vector<double>& values)
    {
        if (!values.empty())
        { stream.read(reinterpret_cast<char*>(values.data()), sizeof(double) * values.size()); }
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
            if (pair.get_R_size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            {
                throw std::overflow_error("Native endpoint H/S lattice-image count exceeds checkpoint range");
            }
            const int image_count = static_cast<int>(pair.get_R_size());
            topology.insert(topology.end(), {pair.get_atom_i(), pair.get_atom_j(),
                pair.get_row_size(), pair.get_col_size(), image_count});
            for (int ir = 0; ir < image_count; ++ir)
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

// The spinor Hubbard payload uses the Pauli representation of the onsite
// occupation. V_U is obtained from these matrices and the recorded fixed U;
// the already assembled operator is part of the saved H(R).
struct NativeEndpointDftu
{
    std::vector<double> identity;
    std::vector<double> occupation;
    double hubbard_energy = 0.0;
    double total_energy = 0.0;

    void write(std::ostream& stream) const
    {
        write_values(stream, identity);
        write_values(stream, occupation);
        stream.write(reinterpret_cast<const char*>(&hubbard_energy), sizeof(hubbard_energy));
        stream.write(reinterpret_cast<const char*>(&total_energy), sizeof(total_energy));
    }

    void read(std::istream& stream)
    {
        const auto saved_identity = read_values(stream, identity.size());
        if (!matches(saved_identity, identity, 1e-12))
        {
            throw std::runtime_error("Native Hubbard endpoint field, geometry, k-map or projector mismatch");
        }
        auto saved_occupation = read_values(stream, occupation.size());
        double saved_hubbard = 0.0;
        double saved_total = 0.0;
        stream.read(reinterpret_cast<char*>(&saved_hubbard), sizeof(saved_hubbard));
        stream.read(reinterpret_cast<char*>(&saved_total), sizeof(saved_total));
        // The saved WFC is read independently. Its rebuilt, full-zone DMR
        // must give the same Hubbard occupation before we install exact values.
        if (!matches(saved_occupation, occupation, 1e-10)
            || !std::isfinite(saved_hubbard) || !std::isfinite(saved_total)
            || std::abs(saved_hubbard - hubbard_energy) > 1e-10)
        {
            throw std::runtime_error("Native Hubbard endpoint does not match the saved wavefunctions");
        }
        occupation.swap(saved_occupation);
        hubbard_energy = saved_hubbard;
        total_energy = saved_total;
    }

    static bool matches(const std::vector<double>& saved, const std::vector<double>& actual,
                        const double tolerance)
    {
        if (saved.size() != actual.size()) { return false; }
        for (std::size_t i = 0; i < saved.size(); ++i)
        {
            if (!std::isfinite(saved[i]) || !std::isfinite(actual[i])
                || std::abs(saved[i] - actual[i]) > tolerance)
            {
                return false;
            }
        }
        return true;
    }

  private:
    static void write_values(std::ostream& stream, const std::vector<double>& values)
    {
        const std::size_t size = values.size();
        stream.write(reinterpret_cast<const char*>(&size), sizeof(size));
        stream.write(reinterpret_cast<const char*>(values.data()), sizeof(double) * size);
    }

    static std::vector<double> read_values(std::istream& stream, const std::size_t expected)
    {
        std::size_t size = 0;
        stream.read(reinterpret_cast<char*>(&size), sizeof(size));
        if (size != expected) { throw std::runtime_error("Native Hubbard endpoint layout mismatch"); }
        std::vector<double> saved(size);
        stream.read(reinterpret_cast<char*>(saved.data()), sizeof(double) * size);
        return saved;
    }
};

struct NativeEndpointDftuView
{
    hamilt::HContainer<double>& dmr;
    NativeEndpointDftu state;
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
                              const ModulePW::PW_Basis& basis, module_charge::Charge_Extra& ce,
                              const NativeEndpointSccView* scc, const NativeEndpointDftuView* dftu)
{
    const std::string path = native_endpoint_hs_path(directory, step, h);
    const std::string temporary = path + ".tmp";
    int failed = 0;
    try
    {
        std::ofstream stream(temporary, std::ios::binary | std::ios::trunc);
        stream.exceptions(std::ios::badbit | std::ios::failbit);
        const int scalar_bytes = sizeof(T);
        const char* format = dftu ? "RTHSEND4" : "RTHSEND3";
        stream.write(format, 8);
        stream.write(reinterpret_cast<const char*>(&step), sizeof(step));
        stream.write(reinterpret_cast<const char*>(&scalar_bytes), sizeof(scalar_bytes));
        const NativeEndpointMatrix<T> hs(h);
        const NativeEndpointMatrix<T> ss(s);
        hs.write(stream);
        ss.write(stream);
        const NativeEndpointGrid grid(charge, potential, basis);
        grid.write(stream);
        NativeEndpointScfHistory history;
        history.capture(ce, charge.nrxx, scc);
        history.write(stream);
        if (dftu)
        {
            NativeEndpointMatrix<double>(dftu->dmr).write(stream);
            dftu->state.write(stream);
        }
        stream.close();
        if (std::rename(temporary.c_str(), path.c_str()) != 0) { failed = 1; }
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_all(failed);
    if (failed) { throw std::runtime_error("Cannot write native endpoint H/S"); }
}

// The first scalar HSE format predates predictor persistence. A V2 scalar
// restart keeps the predictor initialized by the new process; SOC requires V3.
inline bool native_endpoint_has_scf_history(const std::string& format, const int nspin)
{
    if (format == "RTHSEND3" || (format == "RTHSEND4" && nspin == 4)) { return true; }
    if (format == "RTHSEND2" && nspin == 1) { return false; }
    throw std::runtime_error("Unsupported native endpoint H/S format");
}

template <typename T>
void restore_native_endpoint_hs(const std::string& directory, const int step,
                                hamilt::HContainer<T>& h, hamilt::HContainer<T>& s,
                                Charge& charge, ModuleBase::matrix& potential,
                                const ModulePW::PW_Basis& basis, module_charge::Charge_Extra& ce,
                                NativeEndpointSccView* scc, NativeEndpointDftuView* dftu)
{
    std::unique_ptr<NativeEndpointScfHistory> history;
    std::unique_ptr<NativeEndpointMatrix<double>> dmr;
    NativeEndpointDftu hubbard;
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
        const std::string format(magic, 8);
        const bool has_history = native_endpoint_has_scf_history(format, charge.nspin);
        if ((format == "RTHSEND4") != (dftu != nullptr))
        {
            throw std::runtime_error("Native endpoint Hubbard payload and input must agree");
        }
        if (step != saved_step || scalar_bytes != sizeof(T))
        { throw std::runtime_error("Native endpoint H/S identity mismatch"); }
        hs.read(stream);
        ss.read(stream);
        grid.read(stream);
        if (has_history)
        {
            history.reset(new NativeEndpointScfHistory);
            history->capture(ce, charge.nrxx, scc);
            history->read(stream);
        }
        if (dftu)
        {
            const NativeEndpointMatrix<double> rebuilt(dftu->dmr);
            dmr.reset(new NativeEndpointMatrix<double>(rebuilt));
            dmr->read(stream);
            if (!NativeEndpointDftu::matches(dmr->values, rebuilt.values, 1e-10))
            {
                throw std::runtime_error("Native endpoint DMR does not match the saved wavefunctions");
            }
            hubbard = dftu->state;
            hubbard.read(stream);
            if (stream.rdbuf()->sgetc() != std::char_traits<char>::eof())
            {
                throw std::runtime_error("Unexpected data after native Hubbard endpoint");
            }
        }
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_all(failed);
    if (failed)
    {
        const char* reason = dftu ? "Missing, damaged or mismatched RTHSEND4 Hubbard endpoint"
                                  : "Missing, damaged or mismatched RT_HS_ENDPOINT checkpoint";
        throw std::runtime_error(reason);
    }
    hs.apply(h);
    ss.apply(s);
    grid.apply(charge, potential);
    if (history) { history->apply(ce, scc); }
    if (dftu)
    {
        dmr->apply(dftu->dmr);
        dftu->state = std::move(hubbard);
    }
}
}
#endif
