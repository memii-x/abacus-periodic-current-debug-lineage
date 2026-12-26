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

inline std::string normalized_directory(const std::string &directory)
{
    if (directory.empty())
    {
        return "./";
    }
    if (directory.back() == '/')
    {
        return directory;
    }
    return directory + "/";
}

inline void read_single_binary_wfc_root(
    const Frame &frame,
    const K_Vectors &file_grid,
    const int file_ik,
    const ModuleBase::Vector3<double> &expected_kvec_c,
    const int n,
    const int nb,
    const int nspin,
    const bool allow_extra_bands,
    std::vector<std::complex<double>> &block,
    std::vector<double> &energies,
    std::vector<double> &weights)
{
    using Z = std::complex<double>;
    const std::string dir = normalized_directory(frame.directory);
    const std::string name = wave_file(dir, file_grid, file_ik, frame.step, true, nspin);
    std::ifstream in(name, std::ios::binary);
    require(bool(in), "missing snapshot " + name);
    int index = 0;
    int bands = 0;
    int nao = 0;
    read_scalar(in, index);
    for (int a = 0; a < 3; ++a)
    {
        double q = 0.0;
        read_scalar(in, q);
        const double diff = std::abs(q - expected_kvec_c[a]);
        require(diff < 1e-8, "snapshot k mismatch");
    }
    read_scalar(in, bands);
    read_scalar(in, nao);
    const bool compatible_bands = allow_extra_bands ? (bands >= nb && bands <= n) : (bands == nb);
    const bool header_ok = (index == file_ik + 1) && compatible_bands && (nao == n);
    require(header_ok, "snapshot layout mismatch");
    for (int b = 0; b < nb; ++b)
    {
        read_scalar(in, index);
        read_scalar(in, energies[static_cast<std::size_t>(b)]);
        read_scalar(in, weights[static_cast<std::size_t>(b)]);
        const bool band_ok = (index == b + 1)
            && std::isfinite(energies[static_cast<std::size_t>(b)])
            && std::isfinite(weights[static_cast<std::size_t>(b)]);
        require(band_ok, "invalid band record");
        char *dst = reinterpret_cast<char *>(block.data() + static_cast<std::size_t>(n) * b);
        const std::streamsize bytes = static_cast<std::streamsize>(n) * static_cast<std::streamsize>(sizeof(Z));
        in.read(dst, bytes);
        require(bool(in), "truncated binary coefficients");
    }
    const std::streamoff record = static_cast<std::streamoff>(sizeof(int))
        + 2 * static_cast<std::streamoff>(sizeof(double))
        + static_cast<std::streamoff>(n) * static_cast<std::streamoff>(sizeof(Z));
    const std::streamoff required_end = in.tellg() + static_cast<std::streamoff>(bands - nb) * record;
    in.seekg(0, std::ios::end);
    const bool exact_size = bool(in) && (required_end == in.tellg());
    require(exact_size, "truncated or appended snapshot");
    for (const Z &v : block)
    {
        const bool finite_entry = std::isfinite(v.real()) && std::isfinite(v.imag());
        require(finite_entry, "nonfinite snapshot");
    }
}

inline std::vector<int> representative_full_indices(const K_Vectors::UnitaryStarMap &mapping)
{
    const std::size_t full_count = mapping.full_points.size();
    const std::size_t rep_count = mapping.representative_points.size();
    const bool valid_sizes = full_count > 0 && rep_count > 0
        && mapping.representative_indices.size() == full_count
        && mapping.member_operations.size() == full_count
        && mapping.star_sizes.size() == rep_count;
    require(valid_sizes, "invalid unitary star map shape for full-BZ endpoint load");
    std::vector<int> rep_to_full(rep_count, -1);
    for (std::size_t full_idx = 0; full_idx < full_count; ++full_idx)
    {
        const int rep = mapping.representative_indices[full_idx];
        const bool valid_rep = rep >= 0 && static_cast<std::size_t>(rep) < rep_count;
        require(valid_rep, "unitary star map representative index out of range");
        if (mapping.member_operations[full_idx] == 0)
        {
            const std::size_t rep_pos = static_cast<std::size_t>(rep);
            require(rep_to_full[rep_pos] < 0, "duplicate identity representative in unitary star map");
            rep_to_full[rep_pos] = static_cast<int>(full_idx);
        }
    }
    for (std::size_t r = 0; r < rep_count; ++r)
    {
        const bool complete = rep_to_full[r] >= 0 && mapping.star_sizes[r] > 0;
        require(complete, "unitary star map missing identity representative or star size");
    }
    return rep_to_full;
}

// Loads a reduced-k representative state from a full-BZ unindexed binary WFC
// directory, scaling loaded occupations by each representative's star size.
template <class Psi, class Estate>
void load_from_full_endpoint(
    const Frame &frame,
    const K_Vectors &kv,
    const K_Vectors &full_grid,
    const K_Vectors::UnitaryStarMap &mapping,
    const Parallel_Orbitals &pv,
    Psi &psi,
    Estate &state,
    const int n,
    const int nb,
    const int nspin,
    const bool allow_extra_bands,
    const int my_rank)
{
    using Z = std::complex<double>;
    const bool valid_dims = (nspin == 1 || nspin == 2 || nspin == 4) && n > 0 && nb > 0 && nb <= n;
    require(valid_dims, "invalid dimensions for full-BZ endpoint load");
    const int channels = nspin == 2 ? 2 : 1;
    const int nk_rep = kv.get_nks();
    const int nk_full = full_grid.get_nks();
    require(kv.get_nkstot() == nk_rep, "representative replay requires one pool");
    require(full_grid.get_nkstot() == nk_full, "full endpoint requires full mesh in one pool");
    const std::vector<int> rep_to_full = representative_full_indices(mapping);
    const int rep_spatial = static_cast<int>(rep_to_full.size());
    const int full_spatial = static_cast<int>(mapping.full_points.size());
    require(nk_rep == channels * rep_spatial, "representative k-grid size mismatch");
    require(nk_full == channels * full_spatial, "full k-grid size mismatch");
    const bool coords_ok = static_cast<int>(kv.kvec_c.size()) >= nk_rep
        && static_cast<int>(full_grid.kvec_c.size()) >= nk_full
        && static_cast<int>(kv.kvec_d.size()) >= nk_rep
        && static_cast<int>(full_grid.kvec_d.size()) >= nk_full;
    require(coords_ok, "incomplete k-vector coordinates for full-BZ endpoint load");
    if (my_rank == 0)
    {
        const std::string dir = normalized_directory(frame.directory);
        for (int spin = 0; spin < channels; ++spin)
        {
            for (int member = 0; member < full_spatial; ++member)
            {
                const int full_ik = spin * full_spatial + member;
                const std::string name = wave_file(dir, full_grid, full_ik, frame.step, true, nspin);
                std::ifstream probe(name, std::ios::binary);
                require(bool(probe), "missing full-BZ endpoint snapshot " + name);
            }
        }
    }
    const std::size_t block_size = static_cast<std::size_t>(n) * static_cast<std::size_t>(nb);
    const int block_count = n * nb;
    std::vector<Z> block(block_size);
    std::vector<double> energies(static_cast<std::size_t>(nb));
    std::vector<double> weights(static_cast<std::size_t>(nb));
    for (int spin = 0; spin < channels; ++spin)
    {
        for (int r = 0; r < rep_spatial; ++r)
        {
            const int rep_ik = spin * rep_spatial + r;
            const int full_member = rep_to_full[static_cast<std::size_t>(r)];
            const int full_ik = spin * full_spatial + full_member;
            // Representative points folded by reduce_ibz may differ from the full-BZ
            // grid by a reciprocal lattice vector G; in ABACUS's lattice-periodic NAO
            // Bloch gauge (e^{i k.R}), C(k + G) == C(k) identically.
            for (int a = 0; a < 3; ++a)
            {
                const double dk = kv.kvec_d[rep_ik][a] - full_grid.kvec_d[full_ik][a];
                const double g_err = std::abs(dk - std::round(dk));
                require(g_err < 1e-8, "representative kvec_d mismatch against full-BZ endpoint");
            }
            if (my_rank == 0)
            {
                read_single_binary_wfc_root(
                    frame, full_grid, full_ik, full_grid.kvec_c[full_ik], n, nb, nspin, allow_extra_bands,
                    block, energies, weights);
            }
            Parallel_Common::bcast_complex_double(block.data(), block_count);
            Parallel_Common::bcast_double(energies.data(), nb);
            Parallel_Common::bcast_double(weights.data(), nb);
            psi.fix_k(rep_ik);
            Z *local = psi.get_pointer();
            for (int b = 0; b < pv.ncol_bands; ++b)
            {
                const int gcol = pv.local2global_col(b);
                for (int i = 0; i < pv.nrow; ++i)
                {
                    const int grow = pv.local2global_row(i);
                    local[i + static_cast<std::size_t>(pv.nrow) * b]
                        = block[grow + static_cast<std::size_t>(n) * gcol];
                }
            }
            const double star_size = static_cast<double>(mapping.star_sizes[static_cast<std::size_t>(r)]);
            for (int b = 0; b < nb; ++b)
            {
                state.ekb(rep_ik, b) = energies[static_cast<std::size_t>(b)];
                state.wg(rep_ik, b) = weights[static_cast<std::size_t>(b)] * star_size;
            }
        }
    }
}

// Loads every full-BZ binary WFC into dense column-major buffers (n x nb per k)
// for seed-covariance validation across all full-BZ k-points.
inline void load_full_for_validation(
    const Frame &frame,
    const K_Vectors &full_grid,
    const int n,
    const int nb,
    const int nspin,
    const bool allow_extra_bands,
    const int my_rank,
    std::vector<std::vector<std::complex<double>>> &orbitals,
    std::vector<std::vector<double>> &energies,
    std::vector<std::vector<double>> &weights)
{
    using Z = std::complex<double>;
    const bool valid_dims = (nspin == 1 || nspin == 2 || nspin == 4) && n > 0 && nb > 0 && nb <= n;
    require(valid_dims, "invalid dimensions for full-BZ validation load");
    const int nk_full = full_grid.get_nks();
    require(nk_full > 0 && full_grid.get_nkstot() == nk_full, "full validation load requires full mesh in one pool");
    require(static_cast<int>(full_grid.kvec_c.size()) >= nk_full, "incomplete full-grid k coordinates");
    const std::size_t block_size = static_cast<std::size_t>(n) * static_cast<std::size_t>(nb);
    const int block_count = n * nb;
    orbitals.assign(static_cast<std::size_t>(nk_full), std::vector<Z>(block_size));
    energies.assign(static_cast<std::size_t>(nk_full), std::vector<double>(static_cast<std::size_t>(nb)));
    weights.assign(static_cast<std::size_t>(nk_full), std::vector<double>(static_cast<std::size_t>(nb)));
    for (int full_ik = 0; full_ik < nk_full; ++full_ik)
    {
        std::vector<Z> &block = orbitals[static_cast<std::size_t>(full_ik)];
        std::vector<double> &ek = energies[static_cast<std::size_t>(full_ik)];
        std::vector<double> &wk = weights[static_cast<std::size_t>(full_ik)];
        if (my_rank == 0)
        {
            read_single_binary_wfc_root(
                frame, full_grid, full_ik, full_grid.kvec_c[full_ik], n, nb, nspin, allow_extra_bands,
                block, ek, wk);
        }
        Parallel_Common::bcast_complex_double(block.data(), block_count);
        Parallel_Common::bcast_double(ek.data(), nb);
        Parallel_Common::bcast_double(wk.data(), nb);
    }
}
} // namespace material_frame
#endif
