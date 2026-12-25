#ifndef MODULE_IO_TD_GENERATION_H
#define MODULE_IO_TD_GENERATION_H

#include <cctype>
#include <cmath>
#include <istream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace ModuleIO
{
// WFC, native companions and the field clock follow absolute electronic
// steps. A periodic electronic output need not be a committed MD generation.
inline bool td_output_due(long long step, int period)
{
    return period > 0 && step % period == 0;
}

// Restart_md.txt keeps the legacy MD step and temperature first. A generation
// also names an immutable charge backup and carries its own TD field clock.
struct TDGeneration
{
    int step = 0;
    int q = 0;
    int stride = 0;
    int spins = 0;
    int connection = 0;
    int force = 0;
    long long charge_bytes = 0;

    template<class Input>
    static bool ordinary(const Input& in)
    {
        return in.mdp.md_restart && in.mdp.md_type == "nve" && in.esolver_type == "tddft"
            && in.td_stype == 2 && !in.td_fixed_sewing_frame && !in.td_kpoint_symmetry
            && (in.nspin == 1 || in.nspin == 2) && !in.shg_imag_time
            && in.scf_algorithm != "hg_it" && in.scf_algorithm != "hg_rt";
    }

    // Archival checkpoint and direct-coordinate replay contract for ordinary
    // full-BZ spinor TDDFT. Strictly a file/restart contract; computation,
    // grid, propagation, readout and predictor gates must never depend on it.
    template<class Input>
    static bool ordinary_spinor(const Input& in)
    {
        std::string functional = in.dft_functional;
        for (char& letter : functional)
        {
            letter = static_cast<char>(std::tolower(static_cast<unsigned char>(letter)));
        }
        const bool semilocal = functional == "pbe" || functional == "pbesol" || functional == "lda"
            || functional == "pz" || functional == "pwlda";
        return !in.shg_imag_time && in.scf_algorithm != "hg_it" && in.scf_algorithm != "hg_rt"
            && in.nspin == 4 && (in.lspinorb || in.noncolin) && !in.dft_plus_u
            && in.device == "cpu" && in.precision == "double" && in.gint_precision == "double"
            && in.basis_type == "lcao" && in.esolver_type == "tddft" && in.calculation == "md"
            && in.mdp.md_type == "nve" && semilocal && !in.mixing_tau && in.td_stype == 2
            && in.propagator == 3 && in.td_orthonormalize && in.td_orthonormalize_every == 1
            && !in.td_kpoint_symmetry && !in.td_fixed_sewing_frame && !in.gamma_only
            && in.symmetry == "-1" && in.kpar == 1 && in.bndpar == 1 && !in.ocp
            && in.smearing_method == "fixed" && !in.deepks_scf && !in.sc_mag_switch
            && !in.cal_stress && !in.imp_sol && !in.td_orthonormalize_diagnostics
            && !in.td_sewing_diagnostics;
    }

    std::string charge_prefix() const
    {
        return "Restart_g" + std::to_string(q);
    }

    bool read(std::istream& marker)
    {
        std::string first;
        std::getline(marker, first);
        std::istringstream header(first);
        if (!(header >> step) || step < 0)
        {
            throw std::invalid_argument("Invalid moving MD restart header");
        }
        // Old writers put temperature alone on the second line. New writers
        // keep the entire header on one line so truncation cannot look legacy.
        header >> std::ws;
        double temperature = 0.0;
        if (header.eof())
        {
            if (!(marker >> temperature) || !std::isfinite(temperature))
            {
                throw std::invalid_argument("Missing legacy moving MD temperature");
            }
            marker >> std::ws;
            if (!marker.eof()) { throw std::invalid_argument("Unexpected legacy MD data"); }
            return false;
        }
        std::string tag;
        if (!(header >> temperature >> tag >> q >> stride >> spins >> connection >> force >> charge_bytes)
            || !std::isfinite(temperature)
            || tag != "RT_PBE_1" || stride < 1 || q < 1 || q != 1LL * step * stride
            || (spins != 1 && spins != 2) || (connection != 0 && connection != 1)
            || force < 0 || force > 2 || charge_bytes < 0)
        {
            throw std::invalid_argument("Invalid moving PBE checkpoint generation");
        }
        header >> std::ws;
        if (!header.eof()) { throw std::invalid_argument("Unexpected PBE generation data"); }
        const auto offset = marker.tellg();
        int right = 0;
        int left = 0;
        int gauge = 0;
        if (!(marker >> right >> left >> gauge) || right != q || left != q - 1 || gauge != 2)
        {
            throw std::invalid_argument("PBE checkpoint clock disagrees with the committed step");
        }
        marker.seekg(offset);
        if (!marker) { throw std::runtime_error("Cannot read PBE checkpoint clock"); }
        return true;
    }
};
} // namespace ModuleIO

#endif
