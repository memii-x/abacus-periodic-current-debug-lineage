#ifndef MODULE_RT_ALL_K_CANDIDATE_DMK_H
#define MODULE_RT_ALL_K_CANDIDATE_DMK_H

#include "all_k_candidate_density.h"

namespace module_rt
{
// Independent native-C preparation. No phase folding, Gint, Charge or density
// normalization is performed. DMK is production conj-first, column-major local
// AO storage at every supplied k; full wg is applied once by dm_from_psi.
// DMR owns validated reference topology but remains zero until explicitly folded.
// Established PW/grid/cell/layout are borrowed and must outlive the owner.
struct AllKCandidateDmk
{
    AllKCandidateDmk();
    ~AllKCandidateDmk();
    AllKCandidateDmk(AllKCandidateDmk&& other) noexcept;
    AllKCandidateDmk& operator=(AllKCandidateDmk&& other) noexcept;
    AllKCandidateDmk(const AllKCandidateDmk&) = delete;
    AllKCandidateDmk& operator=(const AllKCandidateDmk&) = delete;
    std::unique_ptr<psi::Psi<std::complex<double>, base_device::DEVICE_CPU>> orbitals;
    std::unique_ptr<module_dm::DensityMatrix<std::complex<double>, double>> density;
};

// Same collective fixed-ion/PBE/WORLD/slab/layout support as the density
// factory. This algebraic map consumes given native physical coefficients;
// it neither derives their metric transport nor chooses their A/time frame.
AllKCandidateDmk build_all_k_candidate_dmk(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const std::vector<std::vector<std::complex<double>>>& coefficient_blocks);
}
#endif
