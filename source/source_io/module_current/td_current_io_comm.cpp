#include "source_lcao/module_rt/accepted.h"
#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>
#endif
#include "fstream"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/libm/libm.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_threading.h"
#include "source_base/vector3.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_rt/td_folding.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_lcao/module_rt/position_scope.h"
#include "td_current_io.h"
#include "current_streams.h"
#ifdef __MPI
#include "source_lcao/module_rt/paired_fold.h"
#include "source_lcao/module_rt/zone_readout.h"
#endif
#include <cstdlib>
#include <cstring>
#include <exception>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <memory>
#include <stdexcept>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef __EXX
#include "source_lcao/module_operator_lcao/op_exx_lcao.h"
#include "source_lcao/module_ri/exx_lri.h"
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif
#ifdef __LCAO
namespace
{
#ifdef __MPI
using CurrentComplex = std::complex<double>;
using CurrentImage = ModuleBase::Vector3<int>;

struct CurrentFoldImage
{
    ModuleBase::Vector3<double> direct;
    ModuleBase::Vector3<double> cartesian;
    CurrentComplex endpoint_phase;
};

struct CurrentFoldBlock
{
    int row;
    int col;
    int rows;
    int cols;
};

template <typename Scalar>
struct CurrentFoldPair
{
    CurrentFoldBlock block;
    std::vector<std::pair<std::size_t, const Scalar*>> images;
};

// Each image coefficient is shared by H, S, their derivatives and r. The
// geometry and all pointers are captured from this call's endpoint only.
class CurrentFoldPhases
{
  public:
    CurrentFoldPhases(const UnitCell& cell,
                      const std::map<CurrentImage, CurrentComplex>& phase)
        : cell_(cell), phase_(phase)
    {
    }

    std::size_t add(const CurrentImage& image)
    {
        const auto found = index_.find(image);
        if (found != index_.end())
        {
            return found->second;
        }
        const std::size_t slot = images_.size();
        const ModuleBase::Vector3<double> direct(image.x, image.y, image.z);
        const auto cartesian = direct * cell_.latvec * cell_.lat0;
        images_.push_back({direct, cartesian, phase_.at(image)});
        index_.emplace(image, slot);
        return slot;
    }

    const std::vector<std::array<CurrentComplex, 4>>& at_k(const ModuleBase::Vector3<double>& k)
    {
        weights_.resize(images_.size());
        for (std::size_t i = 0; i < images_.size(); ++i)
        {
            const auto& image = images_[i];
            const double angle = (k * image.direct) * ModuleBase::TWO_PI;
            double sine = 0.0;
            double cosine = 0.0;
            ModuleBase::libm::sincos(angle, &sine, &cosine);
            auto& weight = weights_[i];
            weight[0] = CurrentComplex(cosine, sine);
            weight[0] *= image.endpoint_phase;
            for (int axis = 0; axis < 3; ++axis)
            {
                const CurrentComplex coordinate(image.cartesian[axis]);
                weight[axis + 1] = weight[0] * ModuleBase::IMAG_UNIT * coordinate;
            }
        }
        return weights_;
    }

  private:
    const UnitCell& cell_;
    const std::map<CurrentImage, CurrentComplex>& phase_;
    std::map<CurrentImage, std::size_t> index_;
    std::vector<CurrentFoldImage> images_;
    std::vector<std::array<CurrentComplex, 4>> weights_;
};

void add_current_fold_block(const int size, const CurrentComplex phase,
                            const CurrentComplex* source, CurrentComplex* destination)
{
    BlasConnector::axpy(size, phase, source, 1, destination, 1);
}

void add_current_fold_block(const int size, const CurrentComplex phase,
                            const double* source, CurrentComplex* destination)
{
    auto* real = reinterpret_cast<double*>(destination);
    const double re = phase.real();
    const double im = phase.imag();
    BlasConnector::axpy(size, re, source, 1, real, 2);
    BlasConnector::axpy(size, im, source, 1, real + 1, 2);
}

template <typename Scalar>
class CurrentFoldPlan
{
  public:
    void prepare(const hamilt::HContainer<Scalar>& matrix, CurrentFoldPhases& phases)
    {
        pairs_.reserve(matrix.size_atom_pairs());
        for (int i = 0; i < matrix.size_atom_pairs(); ++i)
        {
            const auto& pair = matrix.get_atom_pair(i);
            const CurrentFoldBlock block{pair.get_begin_row(), pair.get_begin_col(),
                                         pair.get_row_size(), pair.get_col_size()};
            const int size = block.rows * block.cols;
            if (size == 0)
            {
                continue;
            }
            max_block_ = std::max(max_block_, size);
            CurrentFoldPair<Scalar> entry{block, {}};
            entry.images.reserve(pair.get_R_size());
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                const auto image = pair.get_R_index(ir);
                entry.images.emplace_back(phases.add(image), pair.get_pointer(ir));
            }
            pairs_.push_back(std::move(entry));
        }
    }

    template <int channels>
    void fold(const std::vector<std::array<CurrentComplex, 4>>& weights,
              const int leading_dimension,
              const std::array<CurrentComplex*, channels>& output) const
    {
#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            std::vector<CurrentComplex> local(max_block_ * channels);
#ifdef _OPENMP
#pragma omp for
#endif
            for (std::size_t i = 0; i < pairs_.size(); ++i)
            {
                const auto& pair = pairs_[i];
                const auto& block = pair.block;
                const int size = block.rows * block.cols;
                std::fill_n(local.data(), size * channels, CurrentComplex{});
                // Keep translation accumulation order. Move each completed
                // atom-pair tile to column-major storage only once.
                for (const auto& image : pair.images)
                {
                    for (int channel = 0; channel < channels; ++channel)
                    {
                        const CurrentComplex weight = weights[image.first][channel];
                        add_current_fold_block(size, weight, image.second, local.data() + channel * size);
                    }
                }
                for (int channel = 0; channel < channels; ++channel)
                {
                    const auto* source = local.data() + channel * size;
                    auto* target = output[channel] + block.col * leading_dimension + block.row;
                    for (int col = 0; col < block.cols; ++col)
                    {
                        for (int row = 0; row < block.rows; ++row)
                        {
                            target[col * leading_dimension + row] = source[row * block.cols + col];
                        }
                    }
                }
            }
        }
    }

  private:
    std::vector<CurrentFoldPair<Scalar>> pairs_;
    int max_block_ = 0;
};
#endif

void require_current_overlap_inverse(const int info, const Parallel_Orbitals& layout)
{
    const int invalid = info != 0;
    int rejected = invalid;
#ifdef __MPI
    Parallel_Reduce::reduce_comm(&invalid,&rejected,1,MPI_MAX,layout.comm());
#endif
    if (rejected) { throw std::runtime_error("Current velocity requires an invertible endpoint overlap"); }
}
}

template <typename TR, typename TA>
void ModuleIO::init_from_hR(const hamilt::HContainer<TR>* hR, hamilt::HContainer<TA>* aimR)
{
    ModuleBase::TITLE("ModuleIO", "init_from_hR");
    ModuleBase::timer::start("ModuleIO", "init_from_hR");
    for (int i = 0; i < hR->size_atom_pairs(); i++)
    {
        hamilt::AtomPair<TR> atom_ij = hR->get_atom_pair(i);
        const int iat1 = atom_ij.get_atom_i();
        const int iat2 = atom_ij.get_atom_j();
        for (int iR = 0; iR < atom_ij.get_R_size(); iR++)
        {
            const ModuleBase::Vector3<int> r_index = atom_ij.get_R_index(iR);
            hamilt::AtomPair<TA> atom_ij_ta(iat1, iat2, r_index, hR->get_paraV());
            aimR->insert_pair(atom_ij_ta);
        }
    }
    aimR->allocate(nullptr, true);

    ModuleBase::timer::end("ModuleIO", "init_from_hR");
}
void ModuleIO::init_from_adj(const UnitCell& ucell,
                             const Grid_Driver& GridD,
                             const LCAO_Orbitals& orb,
                             const Parallel_Orbitals* pv,
                             std::vector<AdjacentAtomInfo>& adjs_all,
                             ModuleBase::Vector3<hamilt::HContainer<double>*>& rR)
{
    ModuleBase::TITLE("ModuleIOTD_mixing_pot", "init_from_adj");
    ModuleBase::timer::start("ModuleIO", "init_from_adj");

    auto orb_cutoff_ = orb.cutoffs();
    adjs_all.clear();
    adjs_all.reserve(ucell.nat);

    for (int iat1 = 0; iat1 < ucell.nat; iat1++)
    {
        auto tau1 = ucell.get_tau(iat1);
        int T1, I1;
        ucell.iat2iait(iat1, &I1, &T1);
        AdjacentAtomInfo adjs;
        GridD.Find_atom(ucell, tau1, T1, I1, &adjs);
        std::vector<bool> is_adj(adjs.adj_num + 1, false);
        for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
        {
            const int T2 = adjs.ntype[ad1];
            const int I2 = adjs.natom[ad1];
            const int iat2 = ucell.itia2iat(T2, I2);
            if (pv->is_invalid_atom_pair(iat1, iat2))
            {
                continue;
            }
            const ModuleBase::Vector3<int>& R_index2 = adjs.box[ad1];
            // choose the real adjacent atoms
            // Note: the distance of atoms should less than the cutoff radius,
            // When equal, the theoretical value of matrix element is zero,
            // but the calculated value is not zero due to the numerical error, which would lead to result changes.
            if (ucell.cal_dtau(iat1, iat2, R_index2).norm() * ucell.lat0 < orb_cutoff_[T1] + orb_cutoff_[T2])
            {
                is_adj[ad1] = true;
            }
        }
        filter_adjs(is_adj, adjs);
        adjs_all.push_back(adjs);
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            int iat2 = ucell.itia2iat(T2, I2);
            ModuleBase::Vector3<int>& R_index = adjs.box[ad];
            hamilt::AtomPair<double> tmp(iat1, iat2, R_index, pv);
            for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
            {
                rR[i_alpha]->insert_pair(tmp);
            }
        }
    }
    // allocate the memory of BaseMatrix in HR, and set the new values to zero
    for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
    {
        rR[i_alpha]->allocate(nullptr, true);
    }
    ModuleBase::timer::end("ModuleIO", "init_from_adj");
}

void ModuleIO::set_rR_from_hR(const UnitCell& ucell,
                              const Grid_Driver& GridD,
                              const LCAO_Orbitals& orb,
                              const Parallel_Orbitals* pv,
                              Position_op& r_calculator,
                              const hamilt::HContainer<std::complex<double>>* hR,
                              ModuleBase::Vector3<hamilt::HContainer<double>*>& rR)
{
    ModuleBase::TITLE("ModuleIO", "set_rR_from_hR");
    ModuleBase::timer::start("ModuleIO", "set_rR_from_hR");

    // init
    std::vector<AdjacentAtomInfo> adjs_all;
    init_from_adj(ucell, GridD, orb, pv, adjs_all, rR);

    const char* mode = std::getenv("ABACUS_RT_POSITION");
    const auto* scope = CurrentStreams::active();
    const bool threaded = mode ? (std::strcmp(mode, "threads") == 0 || std::strcmp(mode, "shared") == 0)
                               : scope && scope->automatic && ucell.get_npol() == 1;
    // Each bra atom owns disjoint matrix blocks. Keep every image of
    // a given pair on the same worker, in the original neighbour order.
    const auto fill_row = [&](int iat1)
    {
        int T1;
        int I1;
        ucell.iat2iait(iat1, &I1, &T1);
        const AdjacentAtomInfo& adjs = adjs_all[iat1];
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            const int iat2 = ucell.itia2iat(T2, I2);
            const ModuleBase::Vector3<int>& r_index = adjs.box[ad];
            ModuleBase::Vector3<double> dtau = ucell.cal_dtau(iat1, iat2, r_index);

            Atom& atom1 = ucell.atoms[T1];
            Atom& atom2 = ucell.atoms[T2];
            const int npol = ucell.get_npol();

            const int* iw2l1 = atom1.iw2l.data();
            const int* iw2n1 = atom1.iw2n.data();
            const int* iw2m1 = atom1.iw2m.data();
            const int* iw2l2 = atom2.iw2l.data();
            const int* iw2n2 = atom2.iw2n.data();
            const int* iw2m2 = atom2.iw2m.data();

            auto row_indexes = pv->get_indexes_row(iat1);
            auto col_indexes = pv->get_indexes_col(iat2);

            const ModuleBase::Vector3<double>& tau1 = ucell.get_tau(iat1);
            const ModuleBase::Vector3<double> tau2 = tau1 + dtau;
            std::array<hamilt::BaseMatrix<double>*, 3> blocks;
            if (threaded)
            {
                for (std::size_t axis = 0; axis < blocks.size(); ++axis)
                {
                    blocks[axis] = rR[axis]->find_matrix(iat1, iat2, r_index);
                }
            }
            for (int iw1l = 0; iw1l < row_indexes.size(); iw1l += npol)
            {
                const int iw1 = row_indexes[iw1l] / npol;
                const int L1 = iw2l1[iw1];
                const int N1 = iw2n1[iw1];
                const int m1 = iw2m1[iw1];

                for (int iw2l = 0; iw2l < col_indexes.size(); iw2l += npol)
                {
                    const int iw2 = col_indexes[iw2l] / npol;
                    const int L2 = iw2l2[iw2];
                    const int N2 = iw2n2[iw2];
                    const int m2 = iw2m2[iw2];

                    ModuleBase::Vector3<double> tmp_r
                        = r_calculator.get_psi_r_psi(tau1 * ucell.lat0, T1, L1, m1, N1, tau2 * ucell.lat0, T2, L2, m2, N2);
                    for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
                    {
                        auto* HlocR = threaded ? blocks[i_alpha] : rR[i_alpha]->find_matrix(iat1, iat2, r_index);
                        if (HlocR != nullptr)
                        {
                            // Taoni fix 2026-07-12: HlocR uses local block indices, while row_indexes and col_indexes identify orbitals.
                            for (int ipol = 0; ipol < npol; ++ipol)
                            {
                                HlocR->add_element(iw1l + ipol, iw2l + ipol, tmp_r[i_alpha]);
                            }
                        }
                    }
                }
            }
        }
    };
#ifdef _OPENMP
    if (threaded)
    {
        std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 1)
        for (int iat1 = 0; iat1 < ucell.nat; ++iat1)
        {
            try
            {
                fill_row(iat1);
            }
            catch (...)
            {
#pragma omp critical(rt_position_error)
                {
                    if (!error) { error = std::current_exception(); }
                }
            }
        }
        if (error) { std::rethrow_exception(error); }
    }
    else
#endif
    {
        for (int iat1 = 0; iat1 < ucell.nat; ++iat1)
        {
            fill_row(iat1);
        }
    }
    ModuleBase::timer::end("ModuleIO", "set_rR_from_hR");
    ModuleBase::TITLE("ModuleIO", "set_rR_from_sR");
}
template <typename TR>
void ModuleIO::sum_HR(const UnitCell& ucell,
                      const Parallel_Orbitals& pv,
                      const K_Vectors& kv,
                      const hamilt::HContainer<TR>* hR,
                      hamilt::HContainer<std::complex<double>>* full_hR,
                      const Exx_NAO<std::complex<double>>& exx_nao,
                      const Exx_Info& exx_info)
{
    ModuleBase::TITLE("ModuleIO", "sum_HR");
    ModuleBase::timer::start("ModuleIO", "sum_HR");

    // init complex full_hR
    init_from_hR(hR, full_hR);
    // The complete H(R) already contains exact exchange. Copy it once into
    // full_hR; rebuilding BvK cells and adding HexxR here would double count.
    add_HR(hR, full_hR);
    // add velocity complex hR
    if (PARAM.inp.td_stype == 1)
    {
        if (TD_info::td_vel_op == nullptr)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::write_current", "velocity gauge infos is null!");
        }
        const hamilt::HContainer<std::complex<double>>* velocity_hR = TD_info::td_vel_op->get_velocity_HR_pointer();
        add_HR(velocity_hR, full_hR);
    }
    ModuleBase::timer::end("ModuleIO", "sum_HR");
}

template <typename Tadd, typename Tfull>
void ModuleIO::add_HR(const hamilt::HContainer<Tadd>* hR, hamilt::HContainer<Tfull>* full_hR)
{
    ModuleBase::TITLE("ModuleIO", "add_HR");
    ModuleBase::timer::start("ModuleIO", "add_HR");

    for (int ipair = 0; ipair < hR->size_atom_pairs(); ++ipair)
    {
        hamilt::AtomPair<Tadd> atom_ij = hR->get_atom_pair(ipair);
        const int iat1 = atom_ij.get_atom_i();
        const int iat2 = atom_ij.get_atom_j();
        // loop R-index
        for (int iR = 0; iR < atom_ij.get_R_size(); iR++)
        {
            const ModuleBase::Vector3<int> r_index = atom_ij.get_R_index(iR);
            hamilt::BaseMatrix<Tfull>* full_HlocR = full_hR->find_matrix(iat1, iat2, r_index.x, r_index.y, r_index.z);
            const hamilt::BaseMatrix<Tadd>* HlocR = hR->find_matrix(iat1, iat2, r_index.x, r_index.y, r_index.z);

            if (full_HlocR == nullptr || HlocR == nullptr)
            {
                ModuleBase::WARNING_QUIT("ModuleIO::add_HR", "HR cannot be nullptr!");
            }

            for (int i = 0; i < atom_ij.get_row_size(); ++i)
            {
                for (int j = 0; j < atom_ij.get_col_size(); ++j)
                {
                    Tadd v = HlocR->get_value(i, j);
                    full_HlocR->add_element(i, j, Tfull(v));
                }
            }
        }
    }

    ModuleBase::timer::end("ModuleIO", "add_HR");
}

// for molecule, if vacuum size is small, the number of R of Hs is smaller than SR
// which may lead to some errors
template <typename TR>
void ModuleIO::cal_velocity_basis_k(const UnitCell& ucell,
                                    TD_info* td_p,
                                    const LCAO_Orbitals& orb,
                                    const Parallel_Orbitals* pv,
                                    const K_Vectors& kv,
                                    const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
                                    const hamilt::HContainer<TR>& sR,
                                    const hamilt::HContainer<std::complex<double>>& hR,
                                    std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k)
{
    const std::vector<const hamilt::HContainer<std::complex<double>>*> spin_hr = {&hR};
    cal_velocity_basis_k(ucell, td_p, orb, pv, kv, rR, sR, spin_hr, velocity_basis_k);
}

template <typename TR>
void ModuleIO::cal_velocity_basis_k(const UnitCell& ucell, TD_info* td_p,
    const LCAO_Orbitals& orb, const Parallel_Orbitals* pv, const K_Vectors& kv,
    const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
    const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k)
{
    const bool hybrid = elecstate::H_TDDFT_pw::stype == 2;
    const auto& a_ha = TD_info::A_prop_ha;
    const auto& phase = td_p->get_phase_hybrid();
    cal_velocity_basis_k_with_phase(ucell, pv, kv, rR, sR, spin_hr, hybrid, a_ha, phase, velocity_basis_k);
}

namespace
{
using Probe = ModuleIO::CurrentDmkProbe;

bool zone_mode(const Probe* probe)
{
    return probe && (probe->mode == Probe::Mode::Zone || probe->mode == Probe::Mode::ZoneCheck);
}

bool collinear_zone(const UnitCell& cell, const Probe* probe)
{
#ifdef __MPI
    return zone_mode(probe) && cell.get_npol() == 1;
#else
    return false;
#endif
}

const char* current_tag(Probe::Mode mode)
{
    switch (mode)
    {
        case Probe::Mode::Zone: return "zone";
        case Probe::Mode::ZoneCheck: return "zone_check";
        case Probe::Mode::Check: return "check";
        default: return "dmk";
    }
}

using AxisCurrents = std::vector<ModuleBase::Vector3<double>>;

// A matched A/B pair can compare the raw values without running both
// expensive current implementations in each timed process.
void trace_current(int step, double volume, const AxisCurrents& values)
{
    const char* flag = std::getenv("ABACUS_RT_CURRENT_TRACE");
    if (!flag || std::string(flag) != "1")
    {
        return;
    }
    std::ostringstream record;
    record << std::scientific << std::setprecision(17);
    record << "RT_CURRENT_TRACE " << step << ' ' << volume << ' ' << values.size();
    for (const auto& v : values)
    {
        record << ' ' << v.x << ' ' << v.y << ' ' << v.z;
    }
    std::cout << record.str() << '\n';
}

void update_probe_error(double& worst, const double delta)
{
    worst = std::isfinite(delta) ? std::max(worst, std::abs(delta)) : std::numeric_limits<double>::infinity();
}

void compare_currents(std::ostringstream& out, const char* label, const AxisCurrents& a,
                      const AxisCurrents& b, const double volume)
{
    double worst = 0.0;
    std::size_t worst_k = 0;
    int worst_axis = 0;
    double total_error = 0.0;
    for (int axis = 0; axis < 3; ++axis)
    {
        double left = 0.0;
        double right = 0.0;
        for (std::size_t k = 0; k < a.size(); ++k)
        {
            const double delta = a[k][axis] - b[k][axis];
            if (!std::isfinite(delta) || std::abs(delta) > worst)
            {
                worst_k = k;
                worst_axis = axis;
                update_probe_error(worst, delta);
            }
            left += a[k][axis];
            right += b[k][axis];
        }
        update_probe_error(total_error, left / volume - right / volume);
    }
    out << ' ' << label << "_raw=" << worst << ' ' << label << "_k1=" << worst_k + 1
        << ' ' << label << "_axis0=" << worst_axis << ' ' << label << "_total=" << total_error;
}
}

// In sHG (td_stype=2), p_hamilt->getHR() stores H_eff(R) = H_0(R) + H_hyb(R),
// where TD_pot_hybrid adds H_hyb(R) = E_Ry . (r(R) - R_bohr S(R)).
// Subtract H_hyb(R) so the periodic commutator acts solely on physical H_0(R).
template <typename TR>
void ModuleIO::strip_hybrid_potential_hr(const UnitCell& ucell,
                                         const hamilt::HContainer<TR>& sR,
                                         const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
                                         const ModuleBase::Vector3<double>& electric_field_ry,
                                         hamilt::HContainer<std::complex<double>>& hR)
{
    if (electric_field_ry.norm2() == 0.0)
    {
        return;
    }
    for (int axis = 0; axis < 3; ++axis)
    {
        const double field_component = electric_field_ry[axis];
        if (field_component == 0.0 || rR[axis] == nullptr)
        {
            continue;
        }
        const auto& pos = *rR[axis];
        for (int ipair = 0; ipair < pos.size_atom_pairs(); ++ipair)
        {
            const auto& pair = pos.get_atom_pair(ipair);
            const int iat1 = pair.get_atom_i();
            const int iat2 = pair.get_atom_j();
            const int rows = pair.get_row_size();
            const int cols = pair.get_col_size();
            for (std::size_t iR = 0; iR < static_cast<std::size_t>(pair.get_R_size()); ++iR)
            {
                const int r_idx = static_cast<int>(iR);
                const ModuleBase::Vector3<int> r_index = pair.get_R_index(r_idx);
                hamilt::BaseMatrix<std::complex<double>>* h_blk = hR.find_matrix(iat1, iat2, r_index);
                const double* r_ptr = pair.get_pointer(r_idx);
                if (h_blk == nullptr || r_ptr == nullptr)
                {
                    continue;
                }
                for (int r = 0; r < rows; ++r)
                {
                    for (int c = 0; c < cols; ++c)
                    {
                        const double value = r_ptr[r * cols + c];
                        if (value != 0.0)
                        {
                            h_blk->add_element(r, c, std::complex<double>(-field_component * value, 0.0));
                        }
                    }
                }
            }
        }
    }
    for (int ipair = 0; ipair < sR.size_atom_pairs(); ++ipair)
    {
        const auto& pair = sR.get_atom_pair(ipair);
        const int iat1 = pair.get_atom_i();
        const int iat2 = pair.get_atom_j();
        const int rows = pair.get_row_size();
        const int cols = pair.get_col_size();
        for (std::size_t iR = 0; iR < static_cast<std::size_t>(pair.get_R_size()); ++iR)
        {
            const int r_idx = static_cast<int>(iR);
            const ModuleBase::Vector3<int> r_index = pair.get_R_index(r_idx);
            const ModuleBase::Vector3<double> direct(r_index.x, r_index.y, r_index.z);
            const ModuleBase::Vector3<double> cart = direct * ucell.latvec;
            const double e_dot_r = (cart * electric_field_ry) * ucell.lat0;
            if (e_dot_r == 0.0)
            {
                continue;
            }
            hamilt::BaseMatrix<std::complex<double>>* h_blk = hR.find_matrix(iat1, iat2, r_index);
            const TR* s_ptr = pair.get_pointer(r_idx);
            if (h_blk == nullptr || s_ptr == nullptr)
            {
                continue;
            }
            for (int r = 0; r < rows; ++r)
            {
                for (int c = 0; c < cols; ++c)
                {
                    const std::complex<double> sval(s_ptr[r * cols + c]);
                    if (sval != std::complex<double>(0.0, 0.0))
                    {
                        h_blk->add_element(r, c, e_dot_r * sval);
                    }
                }
            }
        }
    }
}

template <typename TR>
static void evaluate_velocity(const UnitCell& ucell, const Parallel_Orbitals* pv,
    const K_Vectors& kv, const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
    const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    const bool hybrid, const ModuleBase::Vector3<double>& a_ha,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    std::vector<ModuleBase::Vector3<std::complex<double>*>>* velocity_basis_k,
    const std::vector<std::vector<std::complex<double>>>* density,
    std::vector<ModuleBase::Vector3<double>>* currents,
    ModuleIO::CurrentDmkProbe* audit)
{
    ModuleBase::TITLE("ModuleIO", "cal_velocity_basis_k_with_phase");
    ModuleBase::timer::start("ModuleIO", "cal_velocity_basis_k_with_phase");
    int invalid = spin_hr.empty() || spin_hr.size() > 2
        || (density ? density->size() : velocity_basis_k->size()) != static_cast<std::size_t>(kv.get_nks());
    for (const auto* matrix : spin_hr) { invalid |= matrix == nullptr; }
    if (spin_hr.size() == 2)
    {
        invalid |= kv.isk.size() != static_cast<std::size_t>(kv.get_nks());
        for (const int spin : kv.isk) { invalid |= spin < 0 || spin >= 2; }
    }
    Parallel_Reduce::reduce_all(invalid);
    if (invalid != 0)
    {
        ModuleBase::timer::end("ModuleIO", "cal_velocity_basis_k_with_phase");
        throw std::invalid_argument("Velocity basis requires matching spin Hamiltonians and grid");
    }
    try
    {
#ifdef __MPI
    static_cast<void>(a_ha);
    const int nlocal = pv->get_global_row_size();
    const char N_char = 'N';
    const std::complex<double> one_imag = ModuleBase::IMAG_UNIT;
    const std::complex<double> neg_one_imag = ModuleBase::NEG_IMAG_UNIT;
    const std::complex<double> one_real = ModuleBase::ONE;
    const std::complex<double> neg_one_real = ModuleBase::NEG_ONE;
    const std::complex<double> zero_complex = ModuleBase::ZERO;

    const std::size_t local_buffer_size = std::max<std::size_t>(1,pv->nloc);
    std::vector<std::complex<double>> hk_storage(local_buffer_size);
    auto* hk = hk_storage.data();
    std::vector<std::complex<double>> sk_storage(local_buffer_size);
    auto* sk = sk_storage.data();
    std::vector<std::complex<double>> h_is_storage(local_buffer_size);
    auto* h_is = h_is_storage.data();
    std::vector<std::complex<double>> h_is_r_storage(local_buffer_size);
    auto* h_is_r = h_is_r_storage.data();
    std::vector<std::complex<double>> r_is_storage(local_buffer_size);
    auto* r_is = r_is_storage.data();
    std::vector<std::complex<double>> r_is_h_storage(local_buffer_size);
    auto* r_is_h = r_is_h_storage.data();
    std::vector<std::complex<double>> h_is_ps_storage(local_buffer_size);
    auto* h_is_ps = h_is_ps_storage.data();

    const int nrow = std::max(1, pv->get_row_size());
    const std::size_t pivot_count = static_cast<std::size_t>(pv->get_row_size()) + pv->desc[4];
    std::vector<int> ipiv(pivot_count);
    int lwork = -1;
    int liwork = -1;
    std::vector<CurrentComplex> work(1);
    std::vector<int> iwork(1);

    CurrentFoldPhases phases(ucell, phase);
    std::vector<CurrentFoldPlan<CurrentComplex>> h_folds(spin_hr.size());
    CurrentFoldPlan<TR> s_fold;
    std::array<CurrentFoldPlan<double>, 3> r_folds;
    std::array<std::vector<CurrentComplex>, 3> h_derivatives;
    std::array<std::vector<CurrentComplex>, 3> s_derivatives;
    std::array<std::vector<CurrentComplex>, 3> positions;
    if (hybrid)
    {
        for (std::size_t spin = 0; spin < spin_hr.size(); ++spin)
        {
            h_folds[spin].prepare(*spin_hr[spin], phases);
        }
        s_fold.prepare(sR, phases);
        for (int axis = 0; axis < 3; ++axis)
        {
            r_folds[axis].prepare(*rR[axis], phases);
        }
    }

    for (int axis = 0; axis < (hybrid ? 3 : 1); ++axis)
    {
        h_derivatives[axis].resize(local_buffer_size);
        s_derivatives[axis].resize(local_buffer_size);
        positions[axis].resize(local_buffer_size);
    }

    for (size_t ik = 0; ik != kv.get_nks(); ++ik)
    {
        const std::size_t spin = spin_hr.size() == 1 ? 0 : kv.isk[ik];
        const auto& hR = *spin_hr.at(spin);
        ModuleBase::GlobalFunc::ZEROS(hk, pv->nloc);
        ModuleBase::GlobalFunc::ZEROS(sk, pv->nloc);
        if (hybrid)
        {
            const auto& weights = phases.at_k(kv.kvec_d[ik]);
            const std::array<CurrentComplex*, 4> h_outputs{
                hk, h_derivatives[0].data(), h_derivatives[1].data(), h_derivatives[2].data()};
            const std::array<CurrentComplex*, 4> s_outputs{
                sk, s_derivatives[0].data(), s_derivatives[1].data(), s_derivatives[2].data()};
            for (int axis = 0; axis < 3; ++axis)
            {
                ModuleBase::GlobalFunc::ZEROS(h_derivatives[axis].data(), pv->nloc);
                ModuleBase::GlobalFunc::ZEROS(s_derivatives[axis].data(), pv->nloc);
                ModuleBase::GlobalFunc::ZEROS(positions[axis].data(), pv->nloc);
                const std::array<CurrentComplex*, 1> output{positions[axis].data()};
                r_folds[axis].fold<1>(weights, nrow, output);
            }
            h_folds[spin].fold<4>(weights, nrow, h_outputs);
            s_fold.template fold<4>(weights, nrow, s_outputs);
        }
        else
        {
            hamilt::folding_HR(hR, hk, kv.kvec_d[ik], nrow, 1);
            hamilt::folding_HR(sR, sk, kv.kvec_d[ik], nrow, 1);
        }

        if (audit)
        {
            // getrf below overwrites S. Compare to the post-U arrival, not the CN history.
            const std::size_t offset = ik * pv->nloc;
            for (int i = 0; i < pv->nloc; ++i)
            {
                if (audit->h != nullptr)
                {
                    const double dh = std::abs(hk[i] - audit->h[offset + i]);
                    update_probe_error(audit->h_error, dh);
                }
                if (audit->s != nullptr)
                {
                    const double ds = std::abs(sk[i] - audit->s[offset + i]);
                    update_probe_error(audit->s_error, ds);
                }
            }
        }

        int info = 0;
        ScalapackConnector::getrf(nlocal, nlocal, sk, 1, 1, pv->desc, ipiv.data(), &info);
        require_current_overlap_inverse(info, *pv);
        // ScaLAPACK's workspace size depends on the descriptor and matrix
        // order. The matrices are still factored and inverted at every k.
        if (lwork == -1)
        {
            ScalapackConnector::getri(nlocal, sk, 1, 1, pv->desc, ipiv.data(),
                                      work.data(), &lwork, iwork.data(), &liwork, &info);
            require_current_overlap_inverse(info, *pv);
            lwork = static_cast<int>(work[0].real());
            liwork = iwork[0];
            work.resize(std::max(lwork, 1));
            iwork.resize(std::max(liwork, 1));
        }
        // 2.3 compute inverse matrix of Sk
        ScalapackConnector::getri(nlocal,
                                  sk, // return sk^-1
                                  1,
                                  1,
                                  pv->desc,
                                  ipiv.data(),
                                  work.data(),
                                  &lwork,
                                  iwork.data(),
                                  &liwork,
                                  &info);
        require_current_overlap_inverse(info,*pv);
        // H(k) S(k)^-1 is identical for x/y/z at this k and spin.
        // Compute once, preserving the original multiplication association.
        // It is refreshed at every call/k; no endpoint-value cache is introduced.
        ModuleBase::GlobalFunc::ZEROS(h_is, pv->nloc);
        ScalapackConnector::gemm(N_char, N_char, nlocal, nlocal, nlocal,
            one_real, hk, 1, 1, pv->desc, sk, 1, 1, pv->desc,
            zero_complex, h_is, 1, 1, pv->desc);
        if (density)
        {
            // The stored D already contains conjugated bra coefficients.
            // For elementwise D:V, left multiplication of V moves to D
            // with a plain transpose, as does right multiplication.
            const auto* d = (*density)[ik].data();
            ScalapackConnector::gemm('T', 'N', nlocal, nlocal, nlocal, one_real,
                h_is, 1, 1, pv->desc, d, 1, 1, pv->desc, zero_complex, h_is_r, 1, 1, pv->desc);
            ScalapackConnector::gemm('N', 'N', nlocal, nlocal, nlocal, one_real,
                sk, 1, 1, pv->desc, hk, 1, 1, pv->desc, zero_complex, r_is, 1, 1, pv->desc);
            ScalapackConnector::gemm('N', 'T', nlocal, nlocal, nlocal, one_real,
                d, 1, 1, pv->desc, r_is, 1, 1, pv->desc, zero_complex, r_is_h, 1, 1, pv->desc);
        }
        for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
        {
            const int fold_slot = hybrid ? i_alpha : 0;
            auto* partial_hk = h_derivatives[fold_slot].data();
            auto* partial_sk = s_derivatives[fold_slot].data();
            auto* rk = positions[fold_slot].data();
            if (!hybrid)
            {
                ModuleBase::GlobalFunc::ZEROS(partial_hk, pv->nloc);
                ModuleBase::GlobalFunc::ZEROS(partial_sk, pv->nloc);
                ModuleBase::GlobalFunc::ZEROS(rk, pv->nloc);
                module_rt::folding_partial_HR(ucell, hR, partial_hk, kv.kvec_d[ik], i_alpha, nrow, 1);
                module_rt::folding_partial_HR(ucell, sR, partial_sk, kv.kvec_d[ik], i_alpha, nrow, 1);
                hamilt::folding_HR(*rR[i_alpha], rk, kv.kvec_d[ik], nrow, 1);
            }
            if (density)
            {
                double local = 0.0;
                for (int j = 0; j < pv->nloc; ++j)
                {
                    local += ((*density)[ik][j] * partial_hk[j] - h_is_r[j] * partial_sk[j]
                              + one_imag * (h_is_r[j] - r_is_h[j]) * rk[j]).real();
                }
                auto& current = (*currents)[ik][i_alpha];
                current -= 0.5 * local;
                Parallel_Reduce::reduce_all(current);
                continue;
            }
            // 4. calculate <\vu,k|v_a|\mu,k> = partial_Hk + IMAG_UNIT * (Hk * Sk_inv * rk) - IMAG_UNIT * (rk * Sk_inv *
            // Hk) - Hk * Sk_inv * partial_Sk
            // 4.1.2 (Hk * Sk_inv) * rk
            ModuleBase::GlobalFunc::ZEROS(h_is_r, pv->nloc);
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     h_is,
                                     1,
                                     1,
                                     pv->desc,
                                     rk,
                                     1,
                                     1,
                                     pv->desc,
                                     zero_complex,
                                     h_is_r,
                                     1,
                                     1,
                                     pv->desc);
            // 4.2.1 rk * Sk_inv (note 2.)
            ModuleBase::GlobalFunc::ZEROS(r_is, pv->nloc);
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     rk,
                                     1,
                                     1,
                                     pv->desc,
                                     sk,
                                     1,
                                     1,
                                     pv->desc,
                                     zero_complex,
                                     r_is,
                                     1,
                                     1,
                                     pv->desc);
            // 4.2.2 (rk * Sk_inv) * Hk
            ModuleBase::GlobalFunc::ZEROS(r_is_h, pv->nloc);
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     r_is,
                                     1,
                                     1,
                                     pv->desc,
                                     hk,
                                     1,
                                     1,
                                     pv->desc,
                                     zero_complex,
                                     r_is_h,
                                     1,
                                     1,
                                     pv->desc);
            // 4.3.1 (Hk * Sk_inv) * partial_Sk
            ModuleBase::GlobalFunc::ZEROS(h_is_ps, pv->nloc);
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     h_is,
                                     1,
                                     1,
                                     pv->desc,
                                     partial_sk,
                                     1,
                                     1,
                                     pv->desc,
                                     zero_complex,
                                     h_is_ps,
                                     1,
                                     1,
                                     pv->desc);
            // 4.4 h_is_r will be changed to partial_Hk + IMAG_UNIT * (Hk * Sk_inv * rk)
            ScalapackConnector::geadd('N', nlocal, nlocal, one_real, partial_hk, 1, 1, pv->desc, one_imag, h_is_r, 1, 1, pv->desc);
            // 4.5 r_is_h will be changed to h_is_r - IMAG_UNIT * (rk * Sk_inv * Hk)
            ScalapackConnector::geadd('N', nlocal, nlocal, one_real, h_is_r, 1, 1, pv->desc, neg_one_imag, r_is_h, 1, 1, pv->desc);
            // 4.6 h_is_ps will be changed to r_is_h - Hk * Sk_inv * partial_Sk
            ScalapackConnector::geadd('N', nlocal, nlocal, one_real, r_is_h, 1, 1, pv->desc, neg_one_real, h_is_ps, 1, 1, pv->desc);
            // 5. copy h_is_ps to velocity_basis_k[ik][i_alpha]
            BlasConnector::copy(pv->nloc, h_is_ps, 1, (*velocity_basis_k)[ik][i_alpha], 1);
        }
    }

#endif //__MPI
    }
    catch (...)
    {
        ModuleBase::timer::end("ModuleIO", "cal_velocity_basis_k_with_phase");
        throw;
    }
    ModuleBase::timer::end("ModuleIO", "cal_velocity_basis_k_with_phase");
}

template <typename TR>
void ModuleIO::cal_velocity_basis_k_with_phase(const UnitCell& ucell, const Parallel_Orbitals* pv,
    const K_Vectors& kv, const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
    const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    const bool hybrid, const ModuleBase::Vector3<double>& a_ha,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k)
{
    evaluate_velocity(ucell, pv, kv, rR, sR, spin_hr, hybrid, a_ha, phase,
                      &velocity_basis_k, nullptr, nullptr, nullptr);
}

void ModuleIO::cal_velocity_matrix(const psi::Psi<std::complex<double>>* psi,
                                   const Parallel_Orbitals* pv,
                                   const K_Vectors& kv,
                                   const std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k,
                                   std::vector<std::array<ModuleBase::ComplexMatrix, 3>>& velocity_k)
{
    ModuleBase::TITLE("ModuleIO", "cal_velocity_matrix");
    ModuleBase::timer::start("ModuleIO", "cal_velocity_matrix");
#ifdef __MPI
    const char N_char = 'N';
    const char C_char = 'C';
    const std::complex<double> one_real = ModuleBase::ONE;
    const std::complex<double> zero_complex = ModuleBase::ZERO;
    const int nlocal = pv->get_wfc_global_nbasis();
    const int nbands = pv->get_wfc_global_nbands();
    std::complex<double>* vk_c = new std::complex<double>[std::max(1,pv->ncol_bands * pv->nrow_bands)]; // local one
    std::complex<double>* v_c = new std::complex<double>[std::max<long>(1,pv->nloc_wfc)];

    for (int ik = 0; ik < kv.get_nks(); ik++)
    {
        // 1. set C
        psi->fix_k(ik);
        // 2. set <\Psi_{n,\mu}|v_{\mu,\nu}|\Psi_{m,\nu}> = C^\dagger_{n,\mu} * v_{\mu,\nu} * C_{\nu,m}
        for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
        {
            ModuleBase::GlobalFunc::ZEROS(vk_c, pv->ncol_bands * pv->nrow_bands);
            ModuleBase::GlobalFunc::ZEROS(v_c, pv->nloc_wfc);
            // v_c_{\mu,m} = v_{\mu,\nu} * C_{\nu,m}
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nbands,
                                     nlocal,
                                     one_real,
                                     velocity_basis_k[ik][i_alpha],
                                     1,
                                     1,
                                     pv->desc,
                                     psi[0].get_pointer(),
                                     1,
                                     1,
                                     pv->desc_wfc,
                                     zero_complex,
                                     v_c,
                                     1,
                                     1,
                                     pv->desc_wfc);
            // velocity_k_{n,m} = C^\dagger_{n,\mu} * v_c_{\mu,m}
            ScalapackConnector::gemm(C_char,
                                     N_char,
                                     nbands,
                                     nbands,
                                     nlocal,
                                     one_real,
                                     psi[0].get_pointer(),
                                     1,
                                     1,
                                     pv->desc_wfc,
                                     v_c,
                                     1,
                                     1,
                                     pv->desc_wfc,
                                     zero_complex,
                                     vk_c,
                                     1,
                                     1,
                                     pv->desc_Eij);

            for (int ir = 0; ir < nbands; ++ir)
            {
                for (int ic = 0; ic < nbands; ++ic)
                {
                    if (pv->in_this_processor(ir, ic))
                    {
                        // Taoni fix 2026-07-12: vk_c follows the local block-cyclic layout described by desc_Eij.
                        const int local_row = pv->global2local_row(ir);
                        const int local_col = pv->global2local_col(ic);
                        const int irc = local_col * pv->nrow + local_row;
                        velocity_k[ik][i_alpha](ir, ic) = vk_c[irc];
                    }
                }
            }
        }
    }

    delete[] vk_c;
    delete[] v_c;
#endif //__MPI
    ModuleBase::timer::end("ModuleIO", "cal_velocity_matrix");
}
template <typename TR>
void ModuleIO::cal_current_comm_k(const UnitCell& ucell,
                                  const Grid_Driver& GridD,
                                  const LCAO_Orbitals& orb,
                                  const Parallel_Orbitals* pv,
                                  const K_Vectors& kv,
                                  TD_info* td_p,
                                  const hamilt::HContainer<TR>& sR,
                                  const hamilt::HContainer<std::complex<double>>& hR,
                                  const psi::Psi<std::complex<double>>* psi,
                                  const elecstate::ElecState* pelec,
                                  std::vector<ModuleBase::Vector3<double>>& current_k)
{
    cal_current_comm_k_with_weights(ucell, GridD, orb, pv, kv, td_p, sR, hR, psi, pelec->wg, current_k);
}

template <typename TR>
void ModuleIO::cal_current_comm_k_with_weights(const UnitCell& ucell,
                                  const Grid_Driver& GridD,
                                  const LCAO_Orbitals& orb,
                                  const Parallel_Orbitals* pv,
                                  const K_Vectors& kv,
                                  TD_info* td_p,
                                  const hamilt::HContainer<TR>& sR,
                                  const hamilt::HContainer<std::complex<double>>& hR,
                                  const psi::Psi<std::complex<double>>* psi,
                                  const ModuleBase::matrix& weights,
                                  std::vector<ModuleBase::Vector3<double>>& current_k)
{
    const std::vector<const hamilt::HContainer<std::complex<double>>*> spin_hr = {&hR};
    cal_current_comm_k_with_weights(ucell, GridD, orb, pv, kv, td_p, sR, spin_hr, psi, weights, current_k, nullptr, nullptr);
}

template <typename TR>
void ModuleIO::cal_current_comm_k_with_weights(const UnitCell& ucell,
    const Grid_Driver& GridD, const LCAO_Orbitals& orb,
    const Parallel_Orbitals* pv, const K_Vectors& kv, TD_info* td_p,
    const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    const psi::Psi<std::complex<double>>* psi, const ModuleBase::matrix& weights,
    std::vector<ModuleBase::Vector3<double>>& current_k,
    const std::vector<std::vector<std::complex<double>>>* accepted_dmk,
    ModuleIO::CurrentDmkProbe* probe)
{
    ModuleBase::TITLE("ModuleIO", "cal_current_comm_k_with_weights");
    ModuleBase::timer::start("ModuleIO", "cal_current_comm_k_with_weights");

    const int nlocal = PARAM.globalv.nlocal;
    const int nbands = PARAM.inp.nbands;
    int invalid = weights.nr != kv.get_nks() || weights.nc != nbands
        || current_k.size() != static_cast<std::size_t>(kv.get_nks())
        || (spin_hr.size() != 1 && spin_hr.size() != 2);
    if (accepted_dmk)
    {
        invalid |= accepted_dmk->size() != current_k.size();
        for (const auto& block : *accepted_dmk)
        {
            invalid |= block.size() != static_cast<std::size_t>(pv->get_local_size());
        }
    }
    for (const auto* matrix : spin_hr)
    {
        invalid |= matrix == nullptr;
    }
    if (spin_hr.size() == 2)
    {
        invalid |= kv.isk.size() != static_cast<std::size_t>(kv.get_nks());
        for (const int spin : kv.isk) { invalid |= spin < 0 || spin >= 2; }
    }
    Parallel_Reduce::reduce_all(invalid);
    if (invalid != 0)
    {
        ModuleBase::timer::end("ModuleIO", "cal_current_comm_k_with_weights");
        throw std::invalid_argument("Commutator current requires matching grid/weight/output shapes");
    }
    // init
    ModuleBase::Vector3<hamilt::HContainer<double>*> rR(nullptr, nullptr, nullptr);
    std::vector<ModuleBase::Vector3<std::complex<double>*>> velocity_basis_k;
    std::vector<std::array<ModuleBase::ComplexMatrix, 3>> velocity_k;
    std::array<std::unique_ptr<hamilt::HContainer<double>>, 3> position_owner;
    const auto* hand = probe ? probe->handoff : nullptr;
    const bool bound = probe && probe->mode == Probe::Mode::Zone && td_p
        && hand && hand->current_ready(probe->source, td_p->get_istep(), kv.get_nks(), pv->get_global_row_size());
    const bool by_columns = bound && hand->deferred;
    const bool collinear = collinear_zone(ucell, probe);
    const bool direct = collinear && probe->mode == Probe::Mode::Zone;
    if (!accepted_dmk && !by_columns && !direct)
    {
        velocity_basis_k.resize(kv.get_nks());
        velocity_k.resize(kv.get_nks());
    }
    auto* share = module_rt::PositionScope::current(td_p);
    const bool reused = share && !(bound && hand->axes_set) && share->take(sR, pv, position_owner);
    if (share && pv->get_coord_row() == 0 && pv->get_coord_col() == 0)
    {
        std::cout << "RT_POSITION q=" << td_p->get_istep() << " shared=" << reused << '\n';
    }
    for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
    {
        if (!reused) { position_owner[i_alpha].reset(new hamilt::HContainer<double>(pv)); }
        rR[i_alpha] = position_owner[i_alpha].get();
        for (std::size_t ik = 0; ik < velocity_basis_k.size(); ++ik)
        {
            velocity_basis_k[ik][i_alpha] = new std::complex<double>[pv->nloc];
            ModuleBase::GlobalFunc::ZEROS(velocity_basis_k[ik][i_alpha], pv->nloc);
            velocity_k[ik][i_alpha].create(nbands, nbands);
        }
    }
    // set rR
    if (!reused && !(bound && hand->axes_set))
    {
        set_rR_from_hR(ucell, GridD, orb, pv, td_p->r_calculator, spin_hr.front(), rR);
    }
    const bool hybrid_gauge = elecstate::H_TDDFT_pw::stype == 2;
    const ModuleBase::Vector3<double> electric_field_ry = hybrid_gauge
        ? elecstate::H_TDDFT_pw::efield_ha * 2.0
        : ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    const bool strip_hybrid = hybrid_gauge && electric_field_ry.norm2() > 0.0;
    const bool use_dmk_or_columns = !collinear && (accepted_dmk || by_columns);
    const bool need_host_velocity = (use_dmk_or_columns && (!probe || probe->mode != Probe::Mode::Zone))
        || (!use_dmk_or_columns && !direct);
    std::vector<std::unique_ptr<hamilt::HContainer<std::complex<double>>>> physical_owners;
    std::vector<const hamilt::HContainer<std::complex<double>>*> physical_spin_hr;
    if (strip_hybrid && need_host_velocity)
    {
        physical_owners.reserve(spin_hr.size());
        physical_spin_hr.reserve(spin_hr.size());
        for (const auto* matrix : spin_hr)
        {
            std::unique_ptr<hamilt::HContainer<std::complex<double>>> stripped(
                new hamilt::HContainer<std::complex<double>>(pv));
            init_from_hR(matrix, stripped.get());
            add_HR(matrix, stripped.get());
            strip_hybrid_potential_hr(ucell, sR, rR, electric_field_ry, *stripped);
            physical_spin_hr.push_back(stripped.get());
            physical_owners.push_back(std::move(stripped));
        }
    }
    const auto& host_spin_hr = (strip_hybrid && need_host_velocity) ? physical_spin_hr : spin_hr;
    // set velocity_basis_k
    if (use_dmk_or_columns)
    {
#ifdef __MPI
        if (!probe || probe->mode != Probe::Mode::Zone)
#endif
        {
            evaluate_velocity(ucell, pv, kv, rR, sR, host_spin_hr, hybrid_gauge,
                              TD_info::A_prop_ha, td_p->get_phase_hybrid(), nullptr, accepted_dmk, &current_k, nullptr);
        }
#ifdef __MPI
        if (zone_mode(probe))
        {
            const auto* overlap = module_rt::complex_bank(&sR);
            if (!overlap || !psi || spin_hr.size() != 1)
            {
                throw std::invalid_argument("Zone current requires one complex accepted spinor endpoint");
            }
            const module_rt::ZoneReadout endpoint{*pv, *psi, kv.kvec_d, weights, *spin_hr.front(),
                                                  *overlap, rR, ucell, TD_info::A_prop_ha, probe->handoff,
                                                  electric_field_ry};
            const bool check = probe->mode == Probe::Mode::ZoneCheck;
            const char* flag = std::getenv("ABACUS_RT_CURRENT_SAMPLE");
            const bool sample = check && probe->source == 1 && flag && std::string(flag) == "1";
            AxisCurrents candidate(current_k.size());
            probe->comparison = module_rt::zone_readout(endpoint, candidate, sample ? &current_k : nullptr);
            if (check)
            {
                std::ostringstream diff;
                diff << std::scientific << std::setprecision(16);
                compare_currents(diff, "zone", current_k, candidate, ucell.omega);
                probe->comparison += diff.str();
            }
            else
            {
                current_k.swap(candidate);
            }
        }
#endif
    }
    else if (!direct)
    {
        cal_velocity_basis_k(ucell, td_p, orb, pv, kv, rR, sR, host_spin_hr, velocity_basis_k);
        cal_velocity_matrix(psi, pv, kv, velocity_basis_k, velocity_k);
        contract_current_comm_weights(weights, velocity_k, current_k);
        if (probe && probe->mode == Probe::Mode::Check)
        {
            // A is the original output. B uses the same velocity, C contracts without building it.
            const auto& dmk = *probe->density;
            const int saved_k = psi->get_current_k();
            const int saved_band = psi->get_current_b();
            std::vector<std::complex<double>> rebuilt(pv->get_local_size());
            for (int k = 0; k < kv.get_nks(); ++k)
            {
                module_dm::dmk_from_psi(pv, weights, k, *psi, rebuilt.data());
                for (std::size_t i = 0; i < rebuilt.size(); ++i)
                {
                    const double delta = std::abs(rebuilt[i] - dmk[k][i]);
                    update_probe_error(probe->dmk_error, delta);
                }
            }
            psi->fix_kb(saved_k, saved_band);
            const auto& map = td_p->get_phase_hybrid();
            const auto& a = TD_info::A_prop_ha;
            for (const auto& item : map)
            {
                const ModuleBase::Vector3<double> image(item.first.x, item.first.y, item.first.z);
                const auto translation = image * ucell.latvec * ucell.lat0;
                const double angle = a * translation;
                const double delta = std::abs(item.second - std::polar(1.0, angle));
                update_probe_error(probe->phase_error, delta);
            }
            AxisCurrents b(current_k.size());
            AxisCurrents c(current_k.size());
            contract_current_comm_density(dmk, velocity_basis_k, b);
            ModuleIO::CurrentDmkProbe velocity_audit = *probe;
            if (strip_hybrid) { velocity_audit.h = nullptr; }
            evaluate_velocity(ucell, pv, kv, rR, sR, host_spin_hr, true, a, map, nullptr, &dmk, &c, &velocity_audit);
            probe->h_error = velocity_audit.h_error;
            probe->s_error = velocity_audit.s_error;
            Parallel_Reduce::reduce_max(probe->dmk_error);
            Parallel_Reduce::reduce_max(probe->phase_error);
            Parallel_Reduce::reduce_max(probe->h_error);
            Parallel_Reduce::reduce_max(probe->s_error);
            std::ostringstream diff;
            diff << std::scientific << std::setprecision(16)
                 << " dmk=" << probe->dmk_error << " phase=" << probe->phase_error
                 << " h=" << probe->h_error << " s=" << probe->s_error;
            compare_currents(diff, "ab", current_k, b, ucell.omega);
            compare_currents(diff, "ac", current_k, c, ucell.omega);
            compare_currents(diff, "bc", b, c, ucell.omega);
            probe->comparison = diff.str();
        }
    }
    for (size_t i_alpha = 0; i_alpha < 3; ++i_alpha)
    {
        for (std::size_t ik = 0; ik < velocity_basis_k.size(); ++ik)
        {
            delete[] velocity_basis_k[ik][i_alpha];
        }
    }
#ifdef __MPI
    if (collinear)
    {
        // Use the same H, S, r and weights as the native band contraction.
        // In check mode only the original result reaches the output writer.
        const bool same_endpoint = hand && td_p && hand->source == probe->source
            && hand->columns[0].source == probe->source
            && hand->columns[0].step == td_p->get_istep() && hand->q == hand->columns[0].step;
        const auto* accepted = same_endpoint ? &hand->columns[0] : nullptr;
        const module_rt::CollinearReadout<TR> endpoint{*pv, *psi, kv.kvec_d, weights, kv.isk,
                                                       spin_hr, sR, rR, ucell, TD_info::A_prop_ha, accepted,
                                                       electric_field_ry};
        AxisCurrents candidate;
        probe->comparison = module_rt::collinear_readout(endpoint, candidate);
        if (direct)
        {
            current_k.swap(candidate);
        }
        else
        {
            std::ostringstream diff;
            diff << std::scientific << std::setprecision(16);
            compare_currents(diff, "zone", current_k, candidate, ucell.omega);
            probe->comparison += diff.str();
        }
    }
#endif

    ModuleBase::timer::end("ModuleIO", "cal_current_comm_k_with_weights");
}

void ModuleIO::contract_current_comm_density(
    const std::vector<std::vector<std::complex<double>>>& dmk,
    const std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k,
    std::vector<ModuleBase::Vector3<double>>& current_k)
{
    for (std::size_t ik = 0; ik < dmk.size(); ++ik)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            double local = 0.0;
            // DMK stores sum_b w_b conj(C_mu,b) C_nu,b in the same
            // AO layout as v_mu,nu. Occupations and k weights are included.
            for (std::size_t entry = 0; entry < dmk[ik].size(); ++entry)
            {
                local += (dmk[ik][entry] * velocity_basis_k[ik][axis][entry]).real();
            }
            current_k[ik][axis] -= 0.5 * local; // Same units and charge sign as the band contraction.
            Parallel_Reduce::reduce_all(current_k[ik][axis]);
        }
    }
}

void ModuleIO::contract_current_comm_weights(const ModuleBase::matrix& weights,
    const std::vector<std::array<ModuleBase::ComplexMatrix, 3>>& velocity_k,
    std::vector<ModuleBase::Vector3<double>>& current_k)
{
    int invalid = weights.nr != static_cast<int>(velocity_k.size())
        || current_k.size() != velocity_k.size();
    for (const auto& velocity : velocity_k)
    {
        for (const auto& matrix : velocity)
        {
            invalid |= matrix.nr != weights.nc || matrix.nc != weights.nc;
        }
    }
    Parallel_Reduce::reduce_all(invalid);
    if (invalid != 0) { throw std::invalid_argument("Commutator contraction shapes do not match weights"); }
    for (size_t ik = 0; ik != velocity_k.size(); ++ik)
    {
        for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
        {
            for (int ib = 0; ib != weights.nc; ++ib)
            {
                current_k[ik][i_alpha] -= weights(ik, ib) * velocity_k[ik][i_alpha](ib, ib).real() / 2.0; // for unit
            }
        }
    }
    // Taoni fix 2026-07-12: Reduce the current_k values across all MPI processes to get the total current for each k-point.
    for (size_t ik = 0; ik != velocity_k.size(); ++ik)
    {
        Parallel_Reduce::reduce_all(current_k[ik].x);
        Parallel_Reduce::reduce_all(current_k[ik].y);
        Parallel_Reduce::reduce_all(current_k[ik].z);
    }
}

template void ModuleIO::cal_current_comm_k_with_weights<double>(const UnitCell&, const Grid_Driver&,
    const LCAO_Orbitals&, const Parallel_Orbitals*, const K_Vectors&, TD_info*,
    const hamilt::HContainer<double>&, const hamilt::HContainer<std::complex<double>>&,
    const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&,
    std::vector<ModuleBase::Vector3<double>>&);
template void ModuleIO::cal_current_comm_k_with_weights<std::complex<double>>(const UnitCell&, const Grid_Driver&,
    const LCAO_Orbitals&, const Parallel_Orbitals*, const K_Vectors&, TD_info*,
    const hamilt::HContainer<std::complex<double>>&, const hamilt::HContainer<std::complex<double>>&,
    const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&,
    std::vector<ModuleBase::Vector3<double>>&);
template void ModuleIO::cal_velocity_basis_k_with_phase<double>(const UnitCell&, const Parallel_Orbitals*,
    const K_Vectors&, const ModuleBase::Vector3<hamilt::HContainer<double>*>&,
    const hamilt::HContainer<double>&, const std::vector<const hamilt::HContainer<std::complex<double>>*>&,
    bool, const ModuleBase::Vector3<double>&, const std::map<ModuleBase::Vector3<int>, std::complex<double>>&,
    std::vector<ModuleBase::Vector3<std::complex<double>*>>&);
template void ModuleIO::cal_velocity_basis_k_with_phase<std::complex<double>>(const UnitCell&, const Parallel_Orbitals*,
    const K_Vectors&, const ModuleBase::Vector3<hamilt::HContainer<double>*>&,
    const hamilt::HContainer<std::complex<double>>&, const std::vector<const hamilt::HContainer<std::complex<double>>*>&,
    bool, const ModuleBase::Vector3<double>&, const std::map<ModuleBase::Vector3<int>, std::complex<double>>&,
    std::vector<ModuleBase::Vector3<std::complex<double>*>>&);
template <typename TR>
void ModuleIO::write_current(const UnitCell& ucell,
                             const Grid_Driver& GridD,
                             const int istep,
                             const psi::Psi<std::complex<double>>* psi,
                             const elecstate::ElecState* pelec,
                             const K_Vectors& kv,
                             const Parallel_Orbitals* pv,
                             const LCAO_Orbitals& orb,
                             TD_info* td_p,
                             const hamilt::HContainer<TR>* sR,
                             const std::vector<hamilt::HContainer<TR>*>& spin_hR,
                             const Exx_NAO<std::complex<double>>& exx_nao,
                             const Exx_Info& exx_info,
                             ModuleIO::CurrentDmkProbe* probe)
{
    ModuleBase::TITLE("ModuleIO", "write_current");
    ModuleBase::timer::start("ModuleIO", "write_current");
    try
    {
        int invalid = spin_hR.size() != 1 && spin_hR.size() != 2;
        for (const auto* matrix : spin_hR) { invalid |= matrix == nullptr; }
        for (const int spin : kv.isk)
        {
            invalid |= spin < 0 || spin >= static_cast<int>(spin_hR.size());
        }
        const auto* hand = probe ? probe->handoff : nullptr;
        const bool bound = probe && probe->mode == Probe::Mode::Zone && td_p && td_p->get_istep() == istep
            && hand && hand->current_ready(probe->source, istep, kv.get_nks(), pv->get_global_row_size());
        const bool columns = bound && hand->deferred;
        const bool collinear = collinear_zone(ucell, probe);
        bool usable = probe && psi && probe->source != 0 && pv->get_local_size() > 0
            && psi->get_nk() == kv.get_nks() && pelec->wg.nr == kv.get_nks()
            && pelec->wg.nc == pv->get_wfc_global_nbands();
        if (collinear)
        {
            usable = usable && kv.isk.size() == static_cast<std::size_t>(kv.get_nks());
        }
        else
        {
            usable = usable && spin_hR.size() == 1 && (bound || (probe->h && probe->s))
                && (columns || (probe->density && probe->density->size() == static_cast<std::size_t>(kv.get_nks())));
        }
        if (usable)
        {
            for (int k = 0; k < kv.get_nks(); ++k)
            {
                if (!columns && !collinear)
                {
                    usable = usable && (*probe->density)[k].size() == static_cast<std::size_t>(pv->get_local_size());
                }
                for (int band = 0; band < pelec->wg.nc; ++band)
                {
                    const double weight = pelec->wg(k, band);
                    usable = usable && std::isfinite(weight) && weight >= 0.0;
                }
            }
        }
        const bool requested = probe && probe->mode != Probe::Mode::Off;
        enum Vote { Invalid, Ranks, Requested, Check, Dmk, Zone, ZoneCheck, Active, Fast, Bound, Columns, Axes, Count };
        int votes[Count] = {invalid, 1, requested, usable && probe->mode == Probe::Mode::Check,
                            usable && probe->mode == Probe::Mode::Dmk, usable && probe->mode == Probe::Mode::Zone,
                            usable && probe->mode == Probe::Mode::ZoneCheck, hand && hand->active(), hand && hand->fast(), bound,
                            columns, hand && hand->active() && hand->axes_set};
        Parallel_Reduce::reduce_all(votes, Count);
        invalid = votes[Invalid];
        // A committed handoff can already own the only H/S or deferred DMK.
        // Reject an inconsistent readout before the first current record.
        if (votes[Active])
        {
            const auto mixed = [&](Vote v) { return votes[v] != 0 && votes[v] != votes[Ranks]; };
            if (mixed(Active) || mixed(Fast) || mixed(Columns) || mixed(Axes)
                || votes[Zone] != votes[Ranks] || votes[Bound] != votes[Fast])
            {
                throw std::runtime_error("Inconsistent accepted spinor current handoff");
            }
        }
        if (std::find(votes + Check, votes + Active, votes[Ranks]) == votes + Active)
        {
            if (votes[Requested] && pv->get_coord_row() == 0 && pv->get_coord_col() == 0)
            {
                std::cout << "RT_CURRENT q=" << istep << " mode=fallback requested=" << votes[Requested]
                          << " check=" << votes[Check] << " dmk=" << votes[Dmk] << " ranks=" << votes[Ranks] << '\n';
            }
            probe = nullptr;
        }
        if (invalid != 0) { throw std::invalid_argument("Current requires a Hamiltonian for each k-point spin"); }
        std::vector<std::unique_ptr<hamilt::HContainer<std::complex<double>>>> owners;
        std::vector<const hamilt::HContainer<std::complex<double>>*> spin_hr;
        for (const auto* matrix : spin_hR)
        {
            std::unique_ptr<hamilt::HContainer<std::complex<double>>> full_hR(
                new hamilt::HContainer<std::complex<double>>(pv));
            sum_HR(ucell, *pv, kv, matrix, full_hR.get(), exx_nao, exx_info);
            spin_hr.push_back(full_hR.get());
            owners.push_back(std::move(full_hR));
        }
        const bool with_density = !collinear && probe && (probe->mode == Probe::Mode::Dmk || zone_mode(probe));
        const auto* trace = with_density ? probe->density : nullptr;
        write_current_comm_with_weights(ucell, GridD, istep, psi, pelec->wg, kv, pv, orb, td_p, *sR,
                                        spin_hr, trace, probe);
    }
    catch (...)
    {
        ModuleBase::timer::end("ModuleIO", "write_current");
        throw;
    }
    ModuleBase::timer::end("ModuleIO", "write_current");
}

template <typename TR>
void ModuleIO::write_current_comm_with_weights(const UnitCell& ucell, const Grid_Driver& GridD,
    const int istep, const psi::Psi<std::complex<double>>* psi,
    const ModuleBase::matrix& weights, const K_Vectors& kv, const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb, TD_info* td_p, const hamilt::HContainer<TR>& sR,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hr,
    const std::vector<std::vector<std::complex<double>>>* accepted_dmk,
    ModuleIO::CurrentDmkProbe* probe)
{
    ModuleBase::timer::start("ModuleIO", "write_current_comm_with_weights");
    try
    {
        const double omega = ucell.omega;
        std::vector<ModuleBase::Vector3<double>> current_k(kv.get_nks());
        cal_current_comm_k_with_weights(ucell, GridD, orb, pv, kv, td_p, sR, spin_hr, psi, weights, current_k, accepted_dmk, probe);

        int nspin0 = 1;
        if (PARAM.inp.nspin == 2)
        {
            nspin0 = 2;
        }
        const auto& output_dir = PARAM.globalv.global_out_dir;
        const int writer_rank = GlobalV::MY_RANK;
        const bool output_each_k = TD_info::out_current_k;
        write_current_comm_values(output_dir, writer_rank, istep, omega, kv, current_k, nspin0, output_each_k);
        if (probe && writer_rank == 0)
        {
            trace_current(istep, omega, current_k);
            const char* tag = current_tag(probe->mode);
            std::cout << "RT_CURRENT q=" << istep << " source=" << probe->source
                      << " mode=" << tag << " nk=" << current_k.size() << probe->comparison << '\n';
        }
    }
    catch (...)
    {
        ModuleBase::timer::end("ModuleIO", "write_current_comm_with_weights");
        throw;
    }
    ModuleBase::timer::end("ModuleIO", "write_current_comm_with_weights");
}

void ModuleIO::write_current_comm_values(const std::string& output_dir, const int writer_rank,
    const int electronic_step, const double volume, const K_Vectors& kv,
    const std::vector<ModuleBase::Vector3<double>>& current_k,
    const int spin_channels, const bool output_each_k)
{
    int invalid = writer_rank < 0 || electronic_step < 0 || !std::isfinite(volume) || volume <= 0
        || (spin_channels != 1 && spin_channels != 2)
        || current_k.size() != static_cast<std::size_t>(kv.get_nks())
        || kv.isk.size() != current_k.size();
    for (const int spin : kv.isk) { invalid |= spin < 0 || spin >= spin_channels; }
    for (const auto& current : current_k)
    {
        invalid |= !std::isfinite(current.x) || !std::isfinite(current.y) || !std::isfinite(current.z);
    }
    const char* io = std::getenv("ABACUS_RT_IO");
    int ranks = 1, rank = 0;
#ifdef __MPI
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, ranks, rank);
#endif
    const int nk = kv.get_nks();
    // Limit the number of persistent descriptors per rank. Larger meshes
    // still distribute the same per-k records, closing each file on write.
    const auto* scope = CurrentStreams::active();
    const bool retain = scope && (io ? std::strcmp(io, "streams") == 0 : scope->automatic);
    if (retain && ranks > 0)
    {
        long limit = -1;
#if defined(_SC_OPEN_MAX)
        limit = sysconf(_SC_OPEN_MAX);
#endif
        io = CurrentStreams::persistent(nk, ranks, limit) ? "streams" : "team";
    }
    auto* streams = io && std::strcmp(io, "streams") == 0 ? CurrentStreams::active() : nullptr;
    const bool team = streams || (io && std::strcmp(io, "team") == 0);
    // In a single k pool, every rank already has the final reduced current.
    // For a shared output directory partition the files, never the sum.
    int flags[] = {invalid, !(team && writer_rank == rank && output_each_k && nk > 1
                              && kv.get_nkstot() == nk), !streams};
    Parallel_Reduce::reduce_all(flags, 3);
    if (flags[2]) { streams = nullptr; }
    if (flags[0] != 0) { throw std::invalid_argument("Invalid commutator current output metadata/values"); }
    const bool shared = flags[1] == 0;
    const auto line = [&](std::ofstream& file, const ModuleBase::Vector3<double>& value)
    {
        file << std::setprecision(16) << std::scientific << electronic_step + 1
             << " " << value.x / volume << " " << value.y / volume << " " << value.z / volume << std::endl;
    };
    const auto emit = [&](const std::string& filename, const ModuleBase::Vector3<double>& value)
    {
        std::ofstream fout;
        fout.exceptions(std::ios::badbit | std::ios::failbit);
        fout.open(filename, std::ios::app);
        line(fout, value);
        fout.close();
    };
    int failed = 0;
    if (output_each_k && (shared || writer_rank == 0))
    {
        try
        {
            int workers = 1;
#ifdef _OPENMP
            if (nk > 1 && io && (shared || std::strcmp(io, "threads") == 0) && !omp_in_parallel())
            {
                workers = std::min(nk, std::min(8, omp_get_max_threads()));
#if _OPENMP >= 200805
                workers = std::min(workers, omp_get_thread_limit());
#endif
            }
#endif
            // The thread team only touches disjoint slots assigned by the rank stride.
            if (shared && streams) { streams->prepare((nk + ranks - 1) / ranks); }
            const auto emit_k = [&](int ik, int index)
            {
                const std::string filename = output_dir + "current_s" + std::to_string(kv.isk[ik] + 1)
                    + "k" + std::to_string(index) + "_comm.txt";
                if (shared && streams)
                {
                    line(streams->stream(ik / ranks, filename), current_k[ik]);
                }
                else
                {
                    emit(filename, current_k[ik]);
                }
            };
            if (workers > 1 || shared)
            {
                int count[2] = {};
                std::vector<int> index(nk);
                for (int k = 0; k < nk; ++k) { index[k] = ++count[kv.isk[k]]; }
                const int first = shared ? rank : 0;
                const int stride = shared ? ranks : 1;
#ifdef _OPENMP
#pragma omp parallel for num_threads(workers) schedule(dynamic, 1) reduction(|:failed)
#endif
                for (int k = first; k < nk; k += stride)
                {
                    try { emit_k(k, index[k]); }
                    catch (...) { failed = 1; }
                }
            }
            else
            {
                for (int is = 0; is < spin_channels; ++is)
                {
                    int index = 0;
                    for (int k = 0; k < nk; ++k)
                    {
                        if (is == kv.isk[k]) { emit_k(k, ++index); }
                    }
                }
            }
        }
        catch (const std::exception&) { failed = 1; }
    }
    if (shared) { Parallel_Reduce::reduce_all(failed); }
    if (!failed && writer_rank == 0)
    {
        try
        {
            ModuleBase::Vector3<double> current_total;
            for (const auto& value : current_k) { current_total += value; }
            emit(output_dir + "current_tot_comm.txt", current_total);
        }
        catch (const std::exception&) { failed = 1; }
    }
    Parallel_Reduce::reduce_all(failed);
    if (failed != 0) { throw std::runtime_error("Cannot write commutator current output files"); }
}
template void ModuleIO::init_from_hR<double, std::complex<double>>(
    const hamilt::HContainer<double>*, hamilt::HContainer<std::complex<double>>*);
template void ModuleIO::init_from_hR<std::complex<double>, std::complex<double>>(
    const hamilt::HContainer<std::complex<double>>*, hamilt::HContainer<std::complex<double>>*);
template void ModuleIO::add_HR<double, std::complex<double>>(
    const hamilt::HContainer<double>*, hamilt::HContainer<std::complex<double>>*);
template void ModuleIO::strip_hybrid_potential_hr<double>(
    const UnitCell&, const hamilt::HContainer<double>&,
    const ModuleBase::Vector3<hamilt::HContainer<double>*>&,
    const ModuleBase::Vector3<double>&, hamilt::HContainer<std::complex<double>>&);
template void ModuleIO::strip_hybrid_potential_hr<std::complex<double>>(
    const UnitCell&, const hamilt::HContainer<std::complex<double>>&,
    const ModuleBase::Vector3<hamilt::HContainer<double>*>&,
    const ModuleBase::Vector3<double>&, hamilt::HContainer<std::complex<double>>&);

template void ModuleIO::write_current_comm_with_weights<double>(const UnitCell&, const Grid_Driver&,
    const int, const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&, const K_Vectors&,
    const Parallel_Orbitals*, const LCAO_Orbitals&, TD_info*, const hamilt::HContainer<double>&,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>&,
    const std::vector<std::vector<std::complex<double>>>*, ModuleIO::CurrentDmkProbe*);
template void ModuleIO::write_current_comm_with_weights<std::complex<double>>(const UnitCell&, const Grid_Driver&,
    const int, const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&, const K_Vectors&,
    const Parallel_Orbitals*, const LCAO_Orbitals&, TD_info*, const hamilt::HContainer<std::complex<double>>&,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>&,
    const std::vector<std::vector<std::complex<double>>>*, ModuleIO::CurrentDmkProbe*);
template void ModuleIO::write_current<double>(const UnitCell& ucell,
                                              const Grid_Driver& GridD,
                                              const int istep,
                                              const psi::Psi<std::complex<double>>* psi,
                                              const elecstate::ElecState* pelec,
                                              const K_Vectors& kv,
                                              const Parallel_Orbitals* pv,
                                              const LCAO_Orbitals& orb,
                                              TD_info* td_p,
                                              const hamilt::HContainer<double>* sR,
                                              const std::vector<hamilt::HContainer<double>*>& spin_hR,
                                              const Exx_NAO<std::complex<double>>& exx_nao,
                                              const Exx_Info& exx_info, ModuleIO::CurrentDmkProbe*);

template void ModuleIO::write_current<std::complex<double>>(const UnitCell& ucell,
                                                            const Grid_Driver& GridD,
                                                            const int istep,
                                                            const psi::Psi<std::complex<double>>* psi,
                                                            const elecstate::ElecState* pelec,
                                                            const K_Vectors& kv,
                                                            const Parallel_Orbitals* pv,
                                                            const LCAO_Orbitals& orb,
                                                            TD_info* td_p,
                                                            const hamilt::HContainer<std::complex<double>>* sR,
                                                            const std::vector<hamilt::HContainer<std::complex<double>>*>& spin_hR,
                                                            const Exx_NAO<std::complex<double>>& exx_nao,
                                                            const Exx_Info& exx_info, ModuleIO::CurrentDmkProbe*);
#endif //__LCAO
