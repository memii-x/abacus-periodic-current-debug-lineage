#include "hybrid_translation_phase_jet.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_reduce.h"
#include <cmath>
#include <stdexcept>

namespace module_rt
{
namespace
{
void require_world(const bool valid, const char* message)
{
    int failed = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(failed);
    if (failed) { throw std::invalid_argument(message); }
}
}
HybridTranslationPhaseJet make_hybrid_translation_phase_jet(
    const std::vector<ModuleBase::Vector3<int>>& translations,
    const ModuleBase::Matrix3& latvec, const double lat0, const HybridFieldJet& field)
{
    const double metadata[] = {lat0, latvec.e11, latvec.e12, latvec.e13,
        latvec.e21, latvec.e22, latvec.e23, latvec.e31, latvec.e32, latvec.e33,
        field.a_ha.x, field.a_ha.y, field.a_ha.z, field.e_ha.x, field.e_ha.y, field.e_ha.z,
        field.e_dot_ha_per_au_time.x, field.e_dot_ha_per_au_time.y, field.e_dot_ha_per_au_time.z};
    bool valid = lat0 > 0.0;
    for (const double value : metadata) { valid = valid && std::isfinite(value); }
    require_world(valid, "Invalid hybrid phase field/lattice metadata");
#ifdef __MPI
    double minimum[19];
    double maximum[19];
    const int count = 19;
    Parallel_Reduce::reduce_comm(metadata, minimum, count, MPI_MIN, MPI_COMM_WORLD);
    Parallel_Reduce::reduce_comm(metadata, maximum, count, MPI_MAX, MPI_COMM_WORLD);
    for (int i = 0; i < count; ++i) { valid = valid && minimum[i] == maximum[i]; }
    require_world(valid, "Hybrid phase field/lattice metadata differs across WORLD");
#endif
    HybridTranslationPhaseJet result;
    try
    {
        auto keys = translations;
        keys.push_back(ModuleBase::Vector3<int>(0, 0, 0));
        for (const auto& r : keys)
        {
            const double x = lat0 * (r.x*latvec.e11 + r.y*latvec.e21 + r.z*latvec.e31);
            const double y = lat0 * (r.x*latvec.e12 + r.y*latvec.e22 + r.z*latvec.e32);
            const double z = lat0 * (r.x*latvec.e13 + r.y*latvec.e23 + r.z*latvec.e33);
            const double angle = field.a_ha.x*x + field.a_ha.y*y + field.a_ha.z*z;
            const double e_r = field.e_ha.x*x + field.e_ha.y*y + field.e_ha.z*z;
            const double e_dot_r = field.e_dot_ha_per_au_time.x*x
                + field.e_dot_ha_per_au_time.y*y + field.e_dot_ha_per_au_time.z*z;
            const double e_r_squared = e_r * e_r;
            valid = valid && std::isfinite(angle) && std::isfinite(e_r_squared) && std::isfinite(e_dot_r);
            if (!valid) { break; }
            const double real = std::cos(angle);
            const double imaginary = std::sin(angle);
            const std::complex<double> p0(real, imaginary);
            const std::complex<double> rate(0.0, -e_r);
            const std::complex<double> acceleration(-e_r_squared, -e_dot_r);
            const auto p1 = rate * p0;
            const auto p2 = acceleration * p0;
            valid = std::isfinite(p1.real()) && std::isfinite(p1.imag())
                && std::isfinite(p2.real()) && std::isfinite(p2.imag());
            if (!valid) { break; }
            result.derivative[0][r] = p0;
            result.derivative[1][r] = p1;
            result.derivative[2][r] = p2;
        }
    }
    catch (...) { valid = false; }
    require_world(valid, "Cannot prepare complete finite hybrid translation phase maps");
    return result;
}
}
