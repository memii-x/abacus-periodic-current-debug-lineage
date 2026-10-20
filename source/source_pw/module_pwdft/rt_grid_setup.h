#ifndef PW_RT_GRID_SETUP_H
#define PW_RT_GRID_SETUP_H

#include <iosfwd>
#include <stdexcept>
#include <string>

class UnitCell;
struct Input_para;
namespace ModulePW { class PW_Basis_Big; }

namespace pw
{
class RtGridError : public std::runtime_error
{
public:
    explicit RtGridError(const std::string& message) : std::runtime_error(message) {}
};

// Call after base initgrids and symmetry analysis, before any FFT/charge setup.
// Same entry for runtime and --check-rt-grid; only root writes the supplied stream.
void apply_rt_grid_policy(ModulePW::PW_Basis_Big& grid, const UnitCell& cell,
                          const Input_para& input, bool report, std::ostream& output);
}
#endif
