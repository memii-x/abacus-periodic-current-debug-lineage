#ifndef MODULE_RT_HYBRID_TRANSLATION_PHASE_JET_H
#define MODULE_RT_HYBRID_TRANSLATION_PHASE_JET_H

#include "source_base/vector3.h"
#include <array>
#include <complex>
#include <map>
#include <vector>

namespace ModuleBase { class Matrix3; }
namespace module_rt
{
// One caller-specified PATH at a common point/frame, atomic units throughout:
// A has inverse-bohr units; e_ha encodes -A'(s), edot encodes -A''(s).
// For the clock path they are the physical E/Edot. At fixed physical time both
// encodings are zero, even when the Hamiltonian's actual electric field is not.
// This packet is not the Hamiltonian field-value packet. No A_prop sampling,
// clock selection, interpolation or dynamical/metric transport is inferred.
struct HybridFieldJet
{
    ModuleBase::Vector3<double> a_ha;
    ModuleBase::Vector3<double> e_ha;
    ModuleBase::Vector3<double> e_dot_ha_per_au_time;
};
struct HybridTranslationPhaseJet
{
    std::array<std::map<ModuleBase::Vector3<int>, std::complex<double>>, 3> derivative;
};

// WORLD-collective, stateless phase-weight preparation. Lattice vectors are
// rows of latvec; Rcart=lat0*sum_j R_j*a_j in bohr. Only A phase is supplied:
// cal_dmr_td independently adds exp(i*2pi*k.R). At is not a derivative input.
// Local translation lists may differ; field/lattice metadata must agree.
// All actual keys plus R=0 are present in every derivative map. Derivative
// maps remain nonempty when identically zero (empty has identity semantics).
HybridTranslationPhaseJet make_hybrid_translation_phase_jet(
    const std::vector<ModuleBase::Vector3<int>>& translations,
    const ModuleBase::Matrix3& latvec, double lat0, const HybridFieldJet& field);
}
#endif
