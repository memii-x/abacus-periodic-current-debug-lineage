#ifndef ABACUS_MATERIAL_FRAME_H
#define ABACUS_MATERIAL_FRAME_H
#include "source_base/parallel_common.h"
#include "source_base/module_out/filename.h"
#include "source_base/global_variable.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_base/tool_quit.h"
#include <cmath>
#include <complex>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace material_frame
{
inline void require(bool ok, const std::string &why)
{
    if (!ok)
    {
        ModuleBase::WARNING_QUIT("HG field readout", why);
    }
}

struct Frame
{
    std::string directory;
    int step = -1;
    ModuleBase::Vector3<double> mid;
    ModuleBase::Vector3<double> delta;
    ModuleBase::Vector3<double> et;
    Frame(const std::string &folder, int frame_step) : directory(folder), step(frame_step) {}
    Frame()
    {
        std::ifstream input("HG_FRAME");
        if (!input)
        {
            return;
        }
        require(bool(input >> directory >> step) && step >= 0, "invalid HG_FRAME");
        for (auto *v : {&mid, &delta, &et})
        {
            for (int a = 0; a < 3; ++a)
            {
                require(bool(input >> (*v)[a]) && std::isfinite((*v)[a]), "bad archived field");
            }
        }
        std::string extra;
        require(!(input >> extra), "trailing data in HG_FRAME");
    }
};

inline std::string wave_file(
    const std::string &directory,
    const K_Vectors &kv,
    int ik,
    int step,
    bool binary,
    int nspin)
{
    return ModuleIO::filename_output(
        directory, "wf", "nao", ik, kv.ik2iktot, nspin, kv.get_nkstot(), binary ? 2 : 1, false, false, step);
}

struct WaveFiles
{
    std::string directory;
    int step;
    bool binary;
};

inline WaveFiles initial_wave_files(std::string root, const K_Vectors &kv, int nspin)
{
    if (root.empty())
    {
        root = ".";
    }
    if (root.back() != '/')
    {
        root += "/";
    }
    std::vector<WaveFiles> layouts;
    for (int step : {0, -1})
    {
        for (const auto &dir : {root + "PSI/", root + "WFC/", root})
        {
            for (bool binary : {true, false})
            {
                layouts.push_back({dir, step, binary});
            }
        }
    }
    int selected = -1;
    if (GlobalV::MY_RANK == 0)
    {
        for (size_t i = 0; i < layouts.size(); ++i)
        {
            const auto &f = layouts[i];
            if (std::ifstream(wave_file(f.directory, kv, 0, f.step, f.binary, nspin)))
            {
                selected = static_cast<int>(i);
                break;
            }
        }
    }
    Parallel_Common::bcast_int(selected);
    require(selected >= 0, "No native NAO wavefunction set in " + root + " or its WFC directory");
    return layouts[selected];
}

template <class T>
inline void read_scalar(std::ifstream &in, T &x)
{
    require(bool(in.read(reinterpret_cast<char *>(&x), sizeof(T))), "truncated binary header");
}

// Written atomically by the producer workflow only after convergence and a
// successful native WFC export. The key covers the physical input and basis.
inline void check_zero_archive(
    const std::string &dir,
    const std::string &key,
    int nk,
    int n,
    int nb,
    int no)
{
    if (GlobalV::MY_RANK != 0)
    {
        return;
    }
    std::ifstream in(dir + "/HG_ZERO_READY");
    std::string magic;
    std::string source_key;
    std::string extra;
    int points = 0;
    int nao = 0;
    int bands = 0;
    int occupied = 0;
    double field = 1.;
    double residual = 0.;
    double drho = 0.;
    require(
        bool(in >> magic >> source_key >> points >> nao >> bands >> occupied >> field >> residual >> drho) &&
            !(in >> extra) && magic == "HG_ZERO_V1" && source_key == key && points == nk && nao == n && bands == nb &&
            occupied == no && field == 0. && std::isfinite(residual) && residual >= 0. && std::isfinite(drho) &&
            drho >= 0.,
        "incompatible or unpublished zero-field checkpoint");
}

// Binary format from this branch's wfc_nao_write2file_complex, with native
// int32 indices and complex<double> pairs in column-major AO x band order.
template <class Psi, class Estate>
void load(
    const Frame &frame,
    const K_Vectors &kv,
    const Parallel_Orbitals &pv,
    Psi &psi,
    Estate &state,
    int n,
    int nb,
    int nspin,
    bool allow_extra_bands)
{
    using Z = std::complex<double>;
    const int nk = kv.get_nks();
    require(kv.get_nkstot() == nk, "replay requires full mesh in one pool");
    std::vector<Z> block(static_cast<size_t>(n) * nb);
    std::vector<double> energies(nb);
    std::vector<double> weights(nb);
    for (int ik = 0; ik < nk; ++ik)
    {
        if (GlobalV::MY_RANK == 0)
        {
            const std::string name = wave_file(frame.directory + "/", kv, ik, frame.step, true, nspin);
            std::ifstream in(name, std::ios::binary);
            require(bool(in), "missing snapshot " + name);
            int index = 0;
            int bands = 0;
            int nao = 0;
            read_scalar(in, index);
            for (int a = 0; a < 3; ++a)
            {
                double q = 0.;
                read_scalar(in, q);
                require(std::abs(q - kv.kvec_c[ik][a]) < 1e-8, "snapshot k mismatch");
            }
            read_scalar(in, bands);
            read_scalar(in, nao);
            const bool compatible_bands = allow_extra_bands ? bands >= nb && bands <= n : bands == nb;
            require(index == ik + 1 && compatible_bands && nao == n, "snapshot layout mismatch");
            for (int b = 0; b < nb; ++b)
            {
                read_scalar(in, index);
                read_scalar(in, energies[b]);
                read_scalar(in, weights[b]);
                require(
                    index == b + 1 && std::isfinite(energies[b]) && std::isfinite(weights[b]), "invalid band record");
                in.read(reinterpret_cast<char *>(block.data() + static_cast<size_t>(n) * b),
                        static_cast<std::streamsize>(n) * sizeof(Z));
            }
            // The producer may have saved additional empty bands.
            const std::streamoff record = sizeof(int) + 2 * sizeof(double) + static_cast<std::streamoff>(n) * sizeof(Z);
            const auto required_end = in.tellg() + std::streamoff(bands - nb) * record;
            in.seekg(0, std::ios::end);
            require(bool(in) && required_end == in.tellg(), "truncated or appended snapshot");
            for (const auto &v : block)
            {
                require(std::isfinite(v.real()) && std::isfinite(v.imag()), "nonfinite snapshot");
            }
        }
        Parallel_Common::bcast_complex_double(block.data(), n * nb);
        Parallel_Common::bcast_double(energies.data(), nb);
        Parallel_Common::bcast_double(weights.data(), nb);
        psi.fix_k(ik);
        auto *local = psi.get_pointer();
        for (int b = 0; b < pv.ncol_bands; ++b)
        {
            const int gcol = pv.local2global_col(b);
            for (int i = 0; i < pv.nrow; ++i)
            {
                const int grow = pv.local2global_row(i);
                local[i + static_cast<size_t>(pv.nrow) * b] = block[grow + static_cast<size_t>(n) * gcol];
            }
        }
        for (int b = 0; b < nb; ++b)
        {
            state.ekb(ik, b) = energies[b];
            state.wg(ik, b) = weights[b];
        }
    }
}
} // namespace material_frame
#endif
