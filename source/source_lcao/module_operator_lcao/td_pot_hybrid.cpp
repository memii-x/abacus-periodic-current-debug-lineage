#include "td_pot_hybrid.h"

#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_lcao/module_operator_lcao/operator_lcao.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"

#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace
{
bool finite_connection_vector(const ModuleBase::Vector3<double>& value)
{
    return std::isfinite(value.x) && std::isfinite(value.y) && std::isfinite(value.z);
}

template <typename T>
void validate_connection_topology(const hamilt::HContainer<T>& container,
                                  const Parallel_Orbitals& layout,
                                  const UnitCell& cell,
                                  const bool check_values)
{
    if (container.get_paraV() != &layout || container.is_gamma_only() || container.get_current_R() != -1
        || container.size_atom_pairs() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    {
        throw std::invalid_argument("Field connection requires an unfixed real-space container with one layout owner");
    }
    const std::size_t max_elements = std::numeric_limits<std::size_t>::max() / sizeof(T);
    std::size_t elements = 0;
    for (std::size_t i = 0; i < container.size_atom_pairs(); ++i)
    {
        const auto& pair = container.get_atom_pair(i);
        const int atom_i = pair.get_atom_i();
        const int atom_j = pair.get_atom_j();
        if (atom_i < 0 || atom_i >= cell.nat || atom_j < 0 || atom_j >= cell.nat
            || pair.get_paraV() != &layout)
        {
            throw std::invalid_argument("Invalid field-connection atom pair or layout owner");
        }
        const int rows = layout.get_nrow_atom(atom_i);
        const int columns = layout.get_ncol_atom(atom_j);
        if (rows < 0 || columns < 0 || pair.get_row_size() != rows || pair.get_col_size() != columns
            || (rows > 0 && columns > std::numeric_limits<int>::max() / rows)
            || pair.get_R_size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        {
            throw std::invalid_argument("Invalid field-connection local block extent");
        }
        const std::size_t block_size = static_cast<std::size_t>(rows) * columns;
        for (std::size_t ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto& matrix = pair.get_HR_values(static_cast<int>(ir));
            if (matrix.get_row_size() != rows || matrix.get_col_size() != columns
                || (block_size != 0 && matrix.get_pointer() == nullptr)
                || block_size > max_elements - elements)
            {
                throw std::invalid_argument("Invalid field-connection matrix storage");
            }
            elements += block_size;
            if (check_values)
            {
                const T* values = matrix.get_pointer();
                for (std::size_t index = 0; index < block_size; ++index)
                {
                    if (!std::isfinite(std::real(values[index])) || !std::isfinite(std::imag(values[index])))
                    {
                        throw std::invalid_argument("Nonfinite field-connection overlap");
                    }
                }
            }
        }
    }
}
} // namespace

template <typename TK, typename TR>
hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::TD_pot_hybrid(
    HS_Matrix_K<TK>* hsk_in,
    const K_Vectors* kv_in,
    hamilt::HContainer<TR>* hR_in,
    hamilt::HContainer<TR>* SR_in,
    const LCAO_Orbitals& orb,
    const UnitCell* ucell_in,
    const std::vector<double>& orb_cutoff,
    const Grid_Driver* GridD_in,
    const TwoCenterIntegrator* intor)
    : hamilt::OperatorLCAO<TK, TR>(hsk_in, kv_in->kvec_d, hR_in), SR(SR_in), orb_(orb), orb_cutoff_(orb_cutoff), intor_(intor)
{
    this->cal_type = calculation_type::lcao_tddft_periodic;
    this->ucell = ucell_in;
    this->gridD = GridD_in;
#ifdef __DEBUG
    assert(this->ucell != nullptr);
    assert(this->hsk != nullptr);
#endif
    this->init_td();
    // initialize HR to allocate sparse Ekinetic matrix memory
    if(hR_in != nullptr)
    {
        this->initialize_HR(GridD_in);
    }
}

// destructor
template <typename TK, typename TR>
hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::~TD_pot_hybrid()
{
    if (this->allocated)
    {
        delete this->HR_fixed;
    }
    /*if(TD_info::td_vel_op!=nullptr)
    {
        TD_info::td_vel_op->hk_hybrid = nullptr;
    }*/
}

template <typename TK, typename TR>
hamilt::ShgFieldCacheSnapshot
hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::field_cache_snapshot() const
{
    ShgFieldCacheSnapshot result;
    if (!this->field_cache_valid_ || !this->HR_fixed_done || this->HR_fixed == nullptr
        || this->hR == nullptr || this->next_sub_op != nullptr)
    {
        return result;
    }
    result.available = true;
    result.generation = this->field_cache_generation_;
    result.electric_field_ha = this->cached_field_ha_;
    result.cache_owner = this->HR_fixed;
    result.assembled_hr_owner = this->hR;
    return result;
}

template <typename TK, typename TR>
std::array<std::unique_ptr<hamilt::HContainer<TR>>, 3>
hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::copy_field_connection() const
{
    if (this->ucell == nullptr || this->hR == nullptr || this->SR == nullptr
        || this->r_calculator == nullptr || !this->r_calculator->is_initialized()
        || this->ucell->get_npol() != 1 || this->ucell->nat <= 0 || this->ucell->ntype <= 0
        || this->ucell->atoms == nullptr || this->ucell->iat2it == nullptr || this->ucell->iat2ia == nullptr
        || !std::isfinite(this->ucell->lat0) || this->ucell->lat0 <= 0.0
        || !finite_connection_vector(this->ucell->a1) || !finite_connection_vector(this->ucell->a2)
        || !finite_connection_vector(this->ucell->a3)
        || this->adjs_all.size() != static_cast<std::size_t>(this->ucell->nat))
    {
        throw std::invalid_argument("Field connection requires initialized fixed-geometry scalar sHG data");
    }
    const Parallel_Orbitals* layout = this->hR->get_paraV();
    const std::size_t trace_size = static_cast<std::size_t>(this->ucell->nat) + 1;
    if (layout == nullptr || layout->nrow < 0 || layout->ncol < 0 || layout->iat2iwt_ == nullptr
        || layout->nloc != static_cast<long long>(layout->nrow) * layout->ncol
        || layout->atom_begin_row.size() < trace_size || layout->atom_begin_col.size() < trace_size
        || layout->atom_begin_row[this->ucell->nat] != layout->nrow
        || layout->atom_begin_col[this->ucell->nat] != layout->ncol)
    {
        throw std::invalid_argument("Invalid field-connection atomic layout trace");
    }
    int previous_row = -1;
    int previous_column = -1;
    for (int atom = 0; atom < this->ucell->nat; ++atom)
    {
        const int type = this->ucell->iat2it[atom];
        const int instance = this->ucell->iat2ia[atom];
        if (type < 0 || type >= this->ucell->ntype || instance < 0
            || instance >= this->ucell->atoms[type].na)
        {
            throw std::invalid_argument("Invalid field-connection cell indexing");
        }
        const Atom& atom_type = this->ucell->atoms[type];
        if (atom_type.nw < 0 || atom_type.iw2l.size() < static_cast<std::size_t>(atom_type.nw)
            || atom_type.iw2n.size() < static_cast<std::size_t>(atom_type.nw)
            || atom_type.iw2m.size() < static_cast<std::size_t>(atom_type.nw)
            || atom_type.tau.size() <= static_cast<std::size_t>(instance)
            || !finite_connection_vector(atom_type.tau[instance]) || layout->iat2iwt_[atom] < 0)
        {
            throw std::invalid_argument("Invalid field-connection orbital indexing or position");
        }
        const int row = layout->atom_begin_row[atom];
        const int column = layout->atom_begin_col[atom];
        if (row < -1 || row > layout->nrow || column < -1 || column > layout->ncol
            || (row >= 0 && row < previous_row) || (column >= 0 && column < previous_column))
        {
            throw std::invalid_argument("Invalid field-connection local atomic trace");
        }
        if (row >= 0) { previous_row = row; }
        if (column >= 0) { previous_column = column; }
        const auto rows = layout->get_indexes_row(atom);
        const auto columns = layout->get_indexes_col(atom);
        for (const auto& indexes : {rows, columns})
        {
            for (const int orbital : indexes)
            {
                if (orbital < 0 || orbital >= atom_type.nw || atom_type.iw2l[orbital] < 0
                    || atom_type.iw2n[orbital] < 0 || atom_type.iw2m[orbital] < 0
                    || atom_type.iw2m[orbital] / 2 + atom_type.iw2m[orbital] % 2 > atom_type.iw2l[orbital])
                {
                    throw std::invalid_argument("Invalid field-connection local orbital index");
                }
            }
        }
    }
    validate_connection_topology(*this->hR, *layout, *this->ucell, false);
    validate_connection_topology(*this->SR, *layout, *this->ucell, true);
    std::array<std::unique_ptr<hamilt::HContainer<TR>>, 3> result;
    for (auto& direction : result)
    {
        direction.reset(new hamilt::HContainer<TR>(*this->hR));
    }
    const Position_op& position = *this->r_calculator;
    for (int atom_i = 0; atom_i < this->ucell->nat; ++atom_i)
    {
        const auto rows = layout->get_indexes_row(atom_i);
        const Atom& first = this->ucell->atoms[this->ucell->iat2it[atom_i]];
        const int type_i = this->ucell->iat2it[atom_i];
        const auto& neighbors = this->adjs_all[atom_i];
        if (neighbors.adj_num < -1 || neighbors.adj_num == std::numeric_limits<int>::max())
        {
            throw std::invalid_argument("Invalid field-connection neighbor count");
        }
        const std::size_t neighbor_count = static_cast<std::size_t>(neighbors.adj_num + 1);
        if (neighbors.ntype.size() < neighbor_count || neighbors.natom.size() < neighbor_count
            || neighbors.box.size() < neighbor_count)
        {
            throw std::invalid_argument("Invalid field-connection neighbor storage");
        }
        for (int adjacent = 0; adjacent < neighbors.adj_num + 1; ++adjacent)
        {
            const int type_j = neighbors.ntype[adjacent];
            const int instance_j = neighbors.natom[adjacent];
            if (type_j < 0 || type_j >= this->ucell->ntype || instance_j < 0
                || instance_j >= this->ucell->atoms[type_j].na)
            {
                throw std::invalid_argument("Invalid field-connection neighbor index");
            }
            const int atom_j = this->ucell->itia2iat(type_j, instance_j);
            if (atom_j < 0 || atom_j >= this->ucell->nat)
            {
                throw std::invalid_argument("Invalid field-connection neighbor-to-atom map");
            }
            const auto columns = layout->get_indexes_col(atom_j);
            if (rows.empty() || columns.empty()) { continue; }
            const Atom& second = this->ucell->atoms[type_j];
            const auto& translation = neighbors.box[adjacent];
            const auto* overlap = this->SR->find_matrix(atom_i, atom_j, translation);
            std::array<hamilt::BaseMatrix<TR>*, 3> destinations{};
            for (int direction = 0; direction < 3; ++direction)
            {
                destinations[direction] = result[direction]->find_matrix(atom_i, atom_j, translation);
                if (destinations[direction] == nullptr)
                {
                    throw std::invalid_argument("Field-connection neighbor missing from HR topology");
                }
            }
            if (overlap == nullptr || overlap->get_row_size() != static_cast<int>(rows.size())
                || overlap->get_col_size() != static_cast<int>(columns.size()) || overlap->get_pointer() == nullptr)
            {
                throw std::invalid_argument("Field-connection neighbor missing from overlap topology");
            }
            const auto first_position = this->ucell->get_tau(atom_i) * this->ucell->lat0;
            const auto dtau = this->ucell->cal_dtau(atom_i, atom_j, translation);
            const auto second_position = (this->ucell->get_tau(atom_i) + dtau) * this->ucell->lat0;
            const auto displacement = this->ucell->cal_dtau(0, 0, translation) * this->ucell->lat0;
            if (!finite_connection_vector(first_position) || !finite_connection_vector(second_position)
                || !finite_connection_vector(displacement))
            {
                throw std::invalid_argument("Nonfinite field-connection Cartesian geometry");
            }
            for (std::size_t row = 0; row < rows.size(); ++row)
            {
                const int iw_i = rows[row];
                for (std::size_t column = 0; column < columns.size(); ++column)
                {
                    const int iw_j = columns[column];
                    const auto integral = position.get_psi_r_psi(first_position, type_i, first.iw2l[iw_i],
                        first.iw2m[iw_i], first.iw2n[iw_i], second_position, type_j,
                        second.iw2l[iw_j], second.iw2m[iw_j], second.iw2n[iw_j]);
                    if (!finite_connection_vector(integral))
                    {
                        throw std::runtime_error("Nonfinite field-connection position integral");
                    }
                    const std::size_t index = row * columns.size() + column;
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        const TR value = integral[direction] - displacement[direction] * overlap->get_pointer()[index];
                        if (!std::isfinite(std::real(value)) || !std::isfinite(std::imag(value)))
                        {
                            throw std::runtime_error("Nonfinite field-connection matrix element");
                        }
                        destinations[direction]->get_pointer()[index] = value;
                    }
                }
            }
        }
    }
    return result;
}

// initialize_HR()
template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::initialize_HR(const Grid_Driver* GridD)
{
    ModuleBase::TITLE("TD_pot_hybrid", "initialize_HR");
    ModuleBase::timer::start("TD_pot_hybrid", "initialize_HR");

    auto* paraV = this->hR->get_paraV();// get parallel orbitals from HR
    // TODO: if paraV is nullptr, AtomPair can not use paraV for constructor, I will repair it in the future.

    for (int iat1 = 0; iat1 < ucell->nat; iat1++)
    {
        auto tau1 = ucell->get_tau(iat1);
        int T1, I1;
        ucell->iat2iait(iat1, &I1, &T1);
        AdjacentAtomInfo adjs;
        GridD->Find_atom(*ucell, tau1, T1, I1, &adjs);
        std::vector<bool> is_adj(adjs.adj_num + 1, false);
        for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
        {
            const int T2 = adjs.ntype[ad1];
            const int I2 = adjs.natom[ad1];
            const int iat2 = ucell->itia2iat(T2, I2);
            if (paraV->is_invalid_atom_pair(iat1, iat2))
            {
                continue;
            }
            const ModuleBase::Vector3<int>& R_index2 = adjs.box[ad1];
            // choose the real adjacent atoms
            // Note: the distance of atoms should less than the cutoff radius,
            // When equal, the theoretical value of matrix element is zero,
            // but the calculated value is not zero due to the numerical error, which would lead to result changes.
            if (this->ucell->cal_dtau(iat1, iat2, R_index2).norm() * this->ucell->lat0
                < orb_cutoff_[T1] + orb_cutoff_[T2])
            {
                is_adj[ad1] = true;
            }
        }
        filter_adjs(is_adj, adjs);
        this->adjs_all.push_back(adjs);
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            int iat2 = ucell->itia2iat(T2, I2);
            ModuleBase::Vector3<int>& R_index = adjs.box[ad];
            hamilt::AtomPair<TR> tmp(iat1, iat2, R_index, paraV);
            this->hR->insert_pair(tmp);
        }
    }
    // allocate the memory of BaseMatrix in HR, and set the new values to zero
    this->hR->allocate(nullptr, true);

    ModuleBase::timer::end("TD_pot_hybrid", "initialize_HR");
}

template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::calculate_HR()
{
    ModuleBase::TITLE("TD_pot_hybrid", "calculate_HR");
    if (this->HR_fixed == nullptr || this->HR_fixed->size_atom_pairs() <= 0)
    {
        ModuleBase::WARNING_QUIT("hamilt::TD_pot_hybrid::calculate_HR", "HR_fixed is nullptr or empty");
    }
    ModuleBase::timer::start("TD_pot_hybrid", "calculate_HR");

    const Parallel_Orbitals* paraV = this->HR_fixed->get_atom_pair(0).get_paraV();
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iat1 = 0; iat1 < this->ucell->nat; iat1++)
    {
        auto tau1 = ucell->get_tau(iat1);
        int T1, I1;
        ucell->iat2iait(iat1, &I1, &T1);
        AdjacentAtomInfo& adjs = this->adjs_all[iat1];
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            const int iat2 = ucell->itia2iat(T2, I2);
            const ModuleBase::Vector3<int>& R_index2 = adjs.box[ad];
            ModuleBase::Vector3<double> dtau = this->ucell->cal_dtau(iat1, iat2, R_index2);
            ModuleBase::Vector3<double> dR = this->ucell->cal_dtau(0, 0, R_index2);

            hamilt::BaseMatrix<TR>* tmp = this->HR_fixed->find_matrix(iat1, iat2, R_index2);
            hamilt::BaseMatrix<TR>* tmp_overlap = this->SR->find_matrix(iat1, iat2, R_index2);
            if (tmp != nullptr)
            {
                this->cal_HR_IJR(iat1, iat2, paraV, dtau, dR, tmp->get_pointer(), tmp_overlap->get_pointer());
            }
            else
            {
                ModuleBase::WARNING_QUIT("hamilt::TD_pot_hybrid::calculate_HR", "R_index not found in HR");
            }
        }
    }

    ModuleBase::timer::end("TD_pot_hybrid", "calculate_HR");
}

// cal_HR_IJR()
template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::cal_HR_IJR(const int& iat1,
                                                                   const int& iat2,
                                                                   const Parallel_Orbitals* paraV,
                                                                   const ModuleBase::Vector3<double>& dtau,
                                                                   const ModuleBase::Vector3<double>& dR,
                                                                   TR* hr_mat_p,
                                                                   TR* sr_p)
{
    // ---------------------------------------------
    // get info of orbitals of atom1 and atom2 from ucell
    // ---------------------------------------------
    int T1, I1;
    this->ucell->iat2iait(iat1, &I1, &T1);
    int T2, I2;
    this->ucell->iat2iait(iat2, &I2, &T2);
    Atom& atom1 = this->ucell->atoms[T1];
    Atom& atom2 = this->ucell->atoms[T2];

    // npol is the number of polarizations,
    // 1 for non-magnetic (one Hamiltonian matrix only has spin-up or spin-down),
    // 2 for magnetic (one Hamiltonian matrix has both spin-up and spin-down)
    const int npol = this->ucell->get_npol();

    const int* iw2l1 = atom1.iw2l.data();
    const int* iw2n1 = atom1.iw2n.data();
    const int* iw2m1 = atom1.iw2m.data();
    const int* iw2l2 = atom2.iw2l.data();
    const int* iw2n2 = atom2.iw2n.data();
    const int* iw2m2 = atom2.iw2m.data();

    // ---------------------------------------------
    // calculate the Ekinetic matrix for each pair of orbitals
    // ---------------------------------------------
    double olm[3] = {0, 0, 0};
    auto row_indexes = paraV->get_indexes_row(iat1);
    auto col_indexes = paraV->get_indexes_col(iat2);
    const int step_trace = col_indexes.size() + 1;

    const ModuleBase::Vector3<double>& tau1 = this->ucell->get_tau(iat1);
    const ModuleBase::Vector3<double> tau2 = tau1 + dtau;
    for (int iw1l = 0; iw1l < row_indexes.size(); iw1l += npol)
    {
        const int iw1 = row_indexes[iw1l] / npol;
        const int L1 = iw2l1[iw1];
        const int N1 = iw2n1[iw1];
        const int m1 = iw2m1[iw1];

        // convert m (0,1,...2l) to M (-l, -l+1, ..., l-1, l)
        int M1 = (m1 % 2 == 0) ? -m1 / 2 : (m1 + 1) / 2;

        for (int iw2l = 0; iw2l < col_indexes.size(); iw2l += npol)
        {
            const int iw2 = col_indexes[iw2l] / npol;
            const int L2 = iw2l2[iw2];
            const int N2 = iw2n2[iw2];
            const int m2 = iw2m2[iw2];

            ModuleBase::Vector3<double> tmp_r = r_calculator->get_psi_r_psi(tau1 * this->ucell->lat0, T1, L1, m1, N1, tau2 * this->ucell->lat0, T2, L2, m2, N2);
            // convert m (0,1,...2l) to M (-l, -l+1, ..., l-1, l)
            int M2 = (m2 % 2 == 0) ? -m2 / 2 : (m2 + 1) / 2;

            for (int ipol = 0; ipol < npol; ipol++)
            {
                hr_mat_p[ipol * step_trace] += tmp_r * Et;
                hr_mat_p[ipol * step_trace] -= (dR * Et) * sr_p[ipol * step_trace] * this->ucell->lat0;
            }
            hr_mat_p += npol;
            sr_p += npol;
        }
        hr_mat_p += (npol - 1) * col_indexes.size();
        sr_p += (npol - 1) * col_indexes.size();
    }
}
// init two center integrals and vector potential for td_ekintic term
template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::init_td()
{
    // initialize the r_calculator
    this->r_calculator = &TD_info::td_vel_op->r_calculator;
}
template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::update_td()
{
    //std::cout<<"hybrid gauge" <<std::endl;
    this->cart_At = TD_info::A_prop_ha;
    //std::cout<<"At: "<< TD_info::td_vel_op->cart_At[0] <<" "<<TD_info::td_vel_op->cart_At[1]<<" "<<TD_info::td_vel_op->cart_At[2]<<" "<<std::endl;
    Et = elecstate::H_TDDFT_pw::efield_ha * 2.0; // Hamiltonian and forces use Rydberg units.
}
// set_HR_fixed()
template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::set_HR_fixed(void* HR_fixed_in)
{
    this->field_cache_valid_ = false;
    this->HR_fixed = static_cast<hamilt::HContainer<TR>*>(HR_fixed_in);
    this->allocated = false;
}

// contributeHR()
template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::contributeHR()
{
    ModuleBase::TITLE("TD_pot_hybrid", "contributeHR");
    ModuleBase::timer::start("TD_pot_hybrid", "contributeHR");

    if (!this->HR_fixed_done || TD_info::evolve_once)
    {
        this->field_cache_valid_ = false;
        // if this Operator is the first node of the sub_chain, then HR_fixed is nullptr
        if (this->HR_fixed == nullptr)
        {
            this->HR_fixed = new hamilt::HContainer<TR>(*this->hR);
            this->HR_fixed->set_zero();
            this->allocated = true;
        }
        if (this->next_sub_op != nullptr)
        {
            // pass pointer of HR_fixed to the next node
            static_cast<OperatorLCAO<TK, TR>*>(this->next_sub_op)->set_HR_fixed(this->HR_fixed);
        }
        // calculate the values in HR_fixed
        this->update_td();
        this->HR_fixed->set_zero();
        this->calculate_HR();
        // Metadata alone must never interrupt the established production path.
        // On overflow/nonfinite field the new observer stays unavailable.
        if (this->field_cache_generation_ < std::numeric_limits<std::size_t>::max()
            && finite_connection_vector(this->Et) && this->next_sub_op == nullptr)
        {
            this->cached_field_ha_ = this->Et * 0.5;
            ++this->field_cache_generation_;
            this->field_cache_valid_ = true;
        }
        this->HR_fixed_done = true;
        TD_info::evolve_once = false;
    }
    // last node of sub-chain, add HR_fixed into HR
    if (this->next_sub_op == nullptr)
    {
        const bool stamp_ready = this->field_cache_valid_;
        this->field_cache_valid_ = false;
        this->hR->add(*(this->HR_fixed));
        this->field_cache_valid_ = stamp_ready;
    }

    ModuleBase::timer::end("TD_pot_hybrid", "contributeHR");
    return;
}

//ETD
// contributeHk()
template <typename TK, typename TR>
void hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<TK, TR>>::contributeHk(int ik) {
    return;
}
template class hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<double, double>>;
template class hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<std::complex<double>, double>>;
template class hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>>;
