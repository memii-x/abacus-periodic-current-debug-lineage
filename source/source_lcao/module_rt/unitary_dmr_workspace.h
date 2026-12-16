#ifndef MODULE_RT_UNITARY_DMR_WORKSPACE_H
#define MODULE_RT_UNITARY_DMR_WORKSPACE_H
#include "unitary_full_state.h"
#include <map>
#include <functional>
#include <memory>

class Parallel_Orbitals;
namespace module_dm { template <typename TK, typename TR> class DensityMatrix; }
namespace hamilt { template <typename T> class HContainer; }

namespace ModuleRT
{
// One owner per fixed layer/scalar type. Returned references are workspace
// views, valid only until the next refresh/invalidate of this owner.
template <typename TR>
class UnitaryDmrWorkspace
{
public:
    UnitaryDmrWorkspace(UnitaryStateLayer layer, int nspin);
    ~UnitaryDmrWorkspace();
    UnitaryDmrWorkspace(const UnitaryDmrWorkspace&) = delete;
    UnitaryDmrWorkspace& operator=(const UnitaryDmrWorkspace&) = delete;
    void invalidate();
    std::size_t allocation_generation() const { return allocation_generation_; }
    const UnitaryStateIdentity& identity() const;
    // The solver calls this only after accepting the same representative
    // coefficients and occupations that produced the last trial.
    bool try_accept_trial(UnitaryDmrWorkspace& trial, unsigned long long trial_version,
        const UnitaryFullState& accepted, const Parallel_Orbitals& layout,
        const hamilt::HContainer<TR>& shape,
        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase);
    const module_dm::DensityMatrix<std::complex<double>, TR>& accepted_values(
        const UnitaryStateIdentity& expected) const;
    const module_dm::DensityMatrix<std::complex<double>, TR>& refresh(
        const UnitaryFullState& state, const Parallel_Orbitals& layout,
        const hamilt::HContainer<TR>& shape,
        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase);
    using MemberConsumer = std::function<void(int, const std::vector<std::complex<double>>&)>;
    using MemberProducer = std::function<void(const MemberConsumer&)>;
    // The producer must be the endpoint visitor for this exact representative source.
    struct Source
    {
        const K_Vectors::UnitaryStarMap& map;
        const ModuleBase::matrix& weights;
        const std::vector<std::vector<std::complex<double>>>& dmk;
    };
    const module_dm::DensityMatrix<std::complex<double>, TR>& refresh_retained(
        const UnitaryStateIdentity& identity, unsigned long long previous_accepted_version,
        const Source& source, const Parallel_Orbitals& layout, const hamilt::HContainer<TR>& shape,
        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
        const MemberProducer& producer);
    std::unique_ptr<UnitaryFullState> try_accept_retained(UnitaryDmrWorkspace& trial,
        unsigned long long trial_version, const UnitaryStateIdentity& endpoint, const Source& source,
        const Parallel_Orbitals& layout, const Parallel_2D& coefficients,
        const hamilt::HContainer<TR>& shape,
        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase);
    const module_dm::DensityMatrix<std::complex<double>, TR>& refresh_stream(
        const UnitaryStateIdentity& identity, const std::vector<ModuleBase::Vector3<double>>& points,
        int channels, const Parallel_Orbitals& layout, const hamilt::HContainer<TR>& shape,
        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
        const MemberProducer& producer);
private:
    const module_dm::DensityMatrix<std::complex<double>, TR>& refresh_impl(
        const UnitaryFullState* state, const UnitaryStateIdentity& identity,
        const std::vector<ModuleBase::Vector3<double>>& points, int channels,
        const Parallel_Orbitals& layout, const hamilt::HContainer<TR>& shape,
        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
        const MemberProducer& producer);
    struct Retained;
    std::unique_ptr<Retained> retained_;
    const UnitaryStateLayer layer_;
    const int nspin_;
    std::unique_ptr<module_dm::DensityMatrix<std::complex<double>, TR>> density_;
    const Parallel_Orbitals* layout_owner_ = nullptr;
    std::vector<int> layout_key_;
    std::vector<double> points_key_;
    std::size_t nnr_ = 0;
    int channels_ = 0;
    std::size_t allocation_generation_ = 0;
    UnitaryStateIdentity identity_;
    std::map<ModuleBase::Vector3<int>, std::complex<double>> trial_phase_;
};
extern template class UnitaryDmrWorkspace<double>;
extern template class UnitaryDmrWorkspace<std::complex<double>>;
}
#endif
