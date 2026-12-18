#include "source_lcao/module_rt/unitary_dmr_workspace.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/constants.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_estate/module_dm/edm_tddft.h"
#include "source_lcao/module_rt/unitary_endpoint_hamilt.h"
#include "source_lcao/module_rt/real_space_hs_history.h"
#include "source_lcao/module_rt/middle_hamilt.h"
#include "source_lcao/module_rt/solve_propagation.h"
#include "source_lcao/module_rt/occupied_lowdin_parallel.h"
#include "source_lcao/module_rt/fixed_sewing_frame.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_base/parallel_reduce.h"
#include "source_io/module_current/td_current_io.h"
#include <gtest/gtest.h>
#include <cmath>
#include <stdexcept>

namespace ModuleSymmetry
{
// Reuse the already-declared narrow geometry seam from the rotation-k fixture.
// This calls the production atom-map builder, not a synthetic sewing injection.
class SymmetrySewingGeometryTestAccess
{
public:
    static void prepare_atom_map(Symmetry& symmetry, const Atom* atoms)
    {
        symmetry.set_atom_map(atoms);
    }
};
}

namespace
{
using Complex = std::complex<double>;
using Density = module_dm::DensityMatrix<Complex, Complex>;

TEST(UnitaryFullStateBerry, ClassifiesExactAndSmearedOccupations)
{
    ModuleBase::matrix weights;
    weights.create(2, 3);
    for (int point = 0; point < 2; ++point)
    {
        weights(point, 0) = 0.5;
        weights(point, 1) = 0.5;
        weights(point, 2) = 0.0;
    }
    const std::vector<double> k_weights = {0.5, 0.5};
    const auto exact = ModuleRT::classify_berry_occupations(weights, k_weights, 4.0, 1, 1e-12);
    EXPECT_TRUE(exact.supported());
    EXPECT_EQ(exact.occupied_bands, 2);
    EXPECT_STREQ(exact.reason, "exact insulating occupation");

    weights(1, 2) = 1e-8;
    const auto smeared = ModuleRT::classify_berry_occupations(weights, k_weights, 4.0, 1, 1e-12);
    EXPECT_TRUE(smeared.supported());
    EXPECT_EQ(smeared.occupied_bands, 2);
    EXPECT_EQ(smeared.kind, ModuleRT::BerryOccupationKind::LeadingBandManifold);
    EXPECT_DOUBLE_EQ(weights(1, 2), 1e-8);
    weights(0, 1) -= 1e-7;
    const auto deficit = ModuleRT::classify_berry_occupations(weights, k_weights, 4.0, 1, 1e-12);
    EXPECT_TRUE(deficit.supported());
    EXPECT_EQ(deficit.occupied_bands, 2);
    EXPECT_DOUBLE_EQ(weights(0, 1), 0.5 - 1e-7);
    weights(0, 1) = -1e-8;
    const auto invalid = ModuleRT::classify_berry_occupations(weights, k_weights, 4.0, 1, 1e-12);
    EXPECT_FALSE(invalid.supported());
}

std::vector<Complex> local_matrix(const std::vector<Complex>& dense, const Parallel_Orbitals& layout)
{
    std::vector<Complex> result(layout.get_local_size());
    for (int column = 0; column < layout.get_col_size(); ++column)
    {
        for (int row = 0; row < layout.get_row_size(); ++row)
        {
            const int global_row = layout.local2global_row(row);
            const int global_column = layout.local2global_col(column);
            result[row + column * layout.get_row_size()] = dense[global_row + 2 * global_column];
        }
    }
    return result;
}

std::unique_ptr<hamilt::HContainer<Complex>> make_shape(const Parallel_Orbitals& layout,
    const ModuleBase::Vector3<int>& second_r)
{
    std::unique_ptr<hamilt::HContainer<Complex>> shape(new hamilt::HContainer<Complex>(&layout));
    const ModuleBase::Vector3<int> zero(0, 0, 0);
    hamilt::AtomPair<Complex> first(0, 0, zero, &layout);
    hamilt::AtomPair<Complex> second(0, 0, second_r, &layout);
    shape->insert_pair(first);
    shape->insert_pair(second);
    shape->allocate(nullptr, true);
    return shape;
}

std::vector<Complex> copy_dmr(const Density& density)
{
    std::vector<Complex> result;
    for (int spin = 1; spin <= 2; ++spin)
    {
        const auto* container = density.get_dmr_ptr(spin);
        const int count = container->get_nnr();
        if (count > 0)
        {
            const auto* begin = container->get_wrapper();
            result.insert(result.end(), begin, begin + count);
        }
    }
    return result;
}

void verify_restored_members(const ModuleRT::UnitaryFullState& state,
    const std::vector<std::vector<Complex>>& representative_dmk)
{
    // Independent stored-Q oracle for this iI geometry: each of the two
    // full-star members is exactly the weighted representative Q divided by 2.
    const std::size_t expected_blocks = 2 * representative_dmk.size();
    ASSERT_EQ(state.dmk().size(), expected_blocks);
    for (std::size_t spin = 0; spin < representative_dmk.size(); ++spin)
    {
        for (std::size_t member = 0; member < 2; ++member)
        {
            const auto& restored = state.dmk()[2 * spin + member];
            const auto& source = representative_dmk[spin];
            ASSERT_EQ(restored.size(), source.size());
            for (std::size_t element = 0; element < source.size(); ++element)
            {
                const Complex expected = 0.5 * source[element];
                EXPECT_NEAR(std::abs(restored[element] - expected), 0.0, 1e-12);
            }
        }
    }
}

void verify_dmr(const Density& density, const Parallel_Orbitals& layout,
    const std::vector<Complex>& dense, const double factor,
    const ModuleBase::Vector3<int>& second_r, const double a_y)
{
    const ModuleBase::Vector3<int> zero(0, 0, 0);
    const ModuleBase::Vector3<int> translations[] = {zero, second_r};
    for (int spin = 1; spin <= 2; ++spin)
    {
        for (const auto& r : translations)
        {
            const auto* block = density.get_dmr_ptr(spin)->find_matrix(0, 0, r.x, r.y, r.z);
            ASSERT_NE(block, nullptr);
            // Independent native Fourier sum of the two Q/2 members at
            // k_x=+/-1/4. M=iI cancels in stored Q; A phase is applied once.
            const double native_sum = std::cos(2.0 * ModuleBase::PI * 0.25 * r.x);
            const Complex phase = native_sum * std::polar(1.0, a_y * r.y);
            for (int row = 0; row < layout.get_row_size(); ++row)
            {
                for (int column = 0; column < layout.get_col_size(); ++column)
                {
                    const int global_row = layout.local2global_row(row);
                    const int global_column = layout.local2global_col(column);
                    const Complex expected = factor * 0.25 * spin * phase * dense[global_row + 2 * global_column];
                    EXPECT_NEAR(std::abs(block->get_value(row, column) - expected), 0.0, 1e-12);
                }
            }
        }
    }
}

template <typename TR> TR finite_a_dmr_value(const Complex value);
template <> double finite_a_dmr_value<double>(const Complex value) { return value.real(); }
template <> Complex finite_a_dmr_value<Complex>(const Complex value) { return value; }

void verify_native_common_phase_step(Parallel_Orbitals& layout,
    const module_rt::RealSpaceHSHistory<Complex>& old_history,
    const hamilt::HContainer<Complex>& old_hr, const hamilt::HContainer<Complex>& sr,
    const ModuleRT::UnitaryFullState& state)
{
    auto new_hr = old_hr;
    new_hr.add(old_hr);
    // A new, symmetry-compatible potential. Old/new real-space values differ,
    // so folding history at the common propagation phase cannot be bypassed.
    for (int pair = 0; pair < new_hr.size_atom_pairs(); ++pair)
    {
        auto& block = new_hr.get_atom_pair(pair);
        const auto* sblock = sr.find_pair(block.get_atom_i(),block.get_atom_j());
        for (int ir = 0; ir < block.get_R_size(); ++ir)
        {
            const int r_index = ir;
            const auto r = block.get_R_index(r_index);
            const auto* overlap = sblock->find_matrix(r);
            auto* values = block.get_HR_values(ir).get_pointer();
            for (int entry = 0; entry < block.get_size(); ++entry)
            { values[entry] += 0.06*overlap->get_pointer()[entry]; }
        }
    }
    module_rt::RealSpaceHSHistory<Complex> next_history;
    const std::vector<hamilt::HContainer<Complex>*> spin_h = {&new_hr};
    const ModuleBase::Vector3<double> lattice_e_ry(0,0.08*2.1,0);
    next_history.capture(spin_h,sr,state.identity().electronic_step+1,lattice_e_ry,30);
    const std::size_t matrix_size = std::max<std::size_t>(1,layout.get_local_size());
    const std::size_t coefficient_size = std::max<std::size_t>(1,layout.nloc_wfc);
    const int leading = std::max(1,layout.get_row_size());
    const int column_major = 1;
    const std::vector<int> occupied = {0};
    const auto gather = [&layout](const std::vector<Complex>& local) {
        std::vector<Complex> send(2,0.0);
        std::vector<Complex> result(2);
        if (layout.get_coord_col() == layout.desc_wfc[7])
        {
            for (int row = 0; row < layout.nrow; ++row)
            { send[layout.local2global_row(row)] = local[row]; }
        }
        Parallel_Reduce::reduce_comm(send.data(),result.data(),2,MPI_SUM,layout.comm());
        return result;
    };
    const double steps[] = {0.2,0.1,0.05,0.025};
    double previous_error = 0.0;
    double previous_frame_difference = 0.0;
    for (const double dt_au : steps)
    {
      std::vector<Complex> physical_cn;
      for (int symmetry_frame = 0; symmetry_frame < 2; ++symmetry_frame)
      {
        const double endpoint_a = state.identity().a_ha.y;
        const double initial_a = endpoint_a+0.04*dt_au;
        const double propagation_a = 0.5*(endpoint_a+initial_a);
        const ModuleBase::Vector3<double> initial_vector(0,initial_a,0);
        const ModuleBase::Vector3<double> propagation_vector(0,propagation_a,0);
        const ModuleBase::Vector3<double> endpoint_vector(0,endpoint_a,0);
        const ModuleBase::Vector3<double> initial_phase(0,2.1*initial_a,0);
        const ModuleBase::Vector3<double> propagation_phase(0,2.1*propagation_a,0);
        const ModuleBase::Vector3<double> endpoint_phase(0,2.1*endpoint_a,0);
        const auto begin_map = old_history.phase_map(initial_phase);
        const auto common_map = old_history.phase_map(propagation_phase);
        const auto end_map = next_history.phase_map(endpoint_phase);
        const Complex c[2] = {Complex(0.7,0.1),Complex(0.2,-0.3)};
        const Complex initial_full[2] = {std::polar(1.0,-1.05*initial_a)*c[1],
            std::polar(1.0,2.0*ModuleBase::PI*0.34+1.05*initial_a)*c[0]};
        std::vector<std::vector<Complex>> accepted(2);
        for (int point = 0; point < 2; ++point)
        {
            const auto& k = state.full_points()[point];
            std::vector<Complex> begin_h(matrix_size);
            std::vector<Complex> begin_s(matrix_size);
            std::vector<Complex> old_h(matrix_size);
            std::vector<Complex> old_s(matrix_size);
            std::vector<Complex> h(matrix_size);
            std::vector<Complex> s(matrix_size);
            std::vector<Complex> end_h(matrix_size);
            std::vector<Complex> end_s(matrix_size);
            old_history.fold(0,k,initial_vector,begin_map,leading,column_major,begin_h,begin_s);
            old_history.fold(0,k,propagation_vector,common_map,leading,column_major,old_h,old_s);
            next_history.fold(0,k,propagation_vector,common_map,leading,column_major,h,s);
            next_history.fold(0,k,endpoint_vector,end_map,leading,column_major,end_h,end_s);
            if (symmetry_frame != 0)
            {
                // Y=D_A^dagger C. Its sewing is the time-independent M0;
                // H_Y=D_A^dagger H D_A-S_Y E_Ry tau, with dot A=-E_Ha.
                const auto dress = [&layout](std::vector<Complex>& h, std::vector<Complex>& s,
                                              const double a_y) {
                    std::vector<Complex> row_phases(layout.nrow);
                    std::vector<Complex> column_phases(layout.ncol);
                    std::vector<double> connections(layout.ncol);
                    for (int row = 0; row < layout.nrow; ++row)
                    { row_phases[row] = std::polar(1.0,1.05*a_y*layout.local2global_row(row)); }
                    for (int col = 0; col < layout.ncol; ++col)
                    {
                        const int global = layout.local2global_col(col);
                        column_phases[col] = std::polar(1.0,1.05*a_y*global);
                        connections[col] = 0.08*1.05*global;
                    }
                    module_rt::fixed_sewing_frame_operators(row_phases,column_phases,connections,h,s);
                };
                dress(begin_h,begin_s,initial_a);
                dress(old_h,old_s,propagation_a);
                dress(h,s,propagation_a);
                dress(end_h,end_s,endpoint_a);
            }
            std::vector<Complex> input(coefficient_size,0.0);
            if (layout.get_coord_col() == layout.desc_wfc[7])
            {
                for (int row = 0; row < layout.nrow; ++row)
                {
                    const int global = layout.local2global_row(row);
                    input[row] = point == 0 ? initial_full[global] : c[global];
                }
            }
            if (symmetry_frame != 0)
            {
                std::vector<Complex> phases(layout.nrow);
                for (int row = 0; row < layout.nrow; ++row)
                { phases[row] = std::polar(1.0,1.05*initial_a*layout.local2global_row(row)); }
                module_rt::fixed_sewing_frame_coefficients(phases,layout.ncol_bands,
                    module_rt::SewingFrameDirection::ToFixed,input);
            }
            module_rt::occupied_lowdin_parallel(layout,2,1,begin_s.data(),occupied,1e-12,input.data());
            std::ofstream silent;
            const int print = 0;
            module_rt::half_Hmatrix(&layout,1,2,h.data(),s.data(),old_h.data(),old_s.data(),silent,print);
            std::vector<Complex> output(coefficient_size,0.0);
            const double dt_fs = dt_au*ModuleBase::AU_to_FS;
            module_rt::solve_propagation(&layout,1,2,dt_fs,s.data(),h.data(),input.data(),output.data());
            module_rt::occupied_lowdin_parallel(layout,2,1,end_s.data(),occupied,1e-12,output.data());
            const auto gram_coefficients = gather(output);
            accepted[point] = gram_coefficients;
            if (symmetry_frame != 0)
            {
                std::vector<Complex> phases(layout.nrow);
                for (int row = 0; row < layout.nrow; ++row)
                { phases[row] = std::polar(1.0,1.05*endpoint_a*layout.local2global_row(row)); }
                module_rt::fixed_sewing_frame_coefficients(phases,layout.ncol_bands,
                    module_rt::SewingFrameDirection::ToPhysical,output);
                accepted[point] = gather(output);
            }
            // Verify the actual distributed repair using an independent Gram.
            std::vector<Complex> send_s(4,0.0);
            std::vector<Complex> full_s(4);
            for (int col = 0; col < layout.ncol; ++col)
            { for (int row = 0; row < layout.nrow; ++row)
            { send_s[layout.local2global_row(row)+2*layout.local2global_col(col)] = end_s[row+col*layout.nrow]; } }
            Parallel_Reduce::reduce_comm(send_s.data(),full_s.data(),4,MPI_SUM,layout.comm());
            Complex gram = 0;
            for (int col = 0; col < 2; ++col)
            { for (int row = 0; row < 2; ++row)
            { gram += std::conj(gram_coefficients[row])*full_s[row+2*col]*gram_coefficients[col]; } }
            EXPECT_NEAR(std::abs(gram-Complex(1)),0.0,2e-14);
        }
        const Complex restored[2] = {std::polar(1.0,-1.05*endpoint_a)*accepted[1][1],
            std::polar(1.0,2.0*ModuleBase::PI*0.34+1.05*endpoint_a)*accepted[1][0]};
        const double error = std::max(std::abs(accepted[0][0]-restored[0]),std::abs(accepted[0][1]-restored[1]));
        double ratio = 0.0;
        if (symmetry_frame == 0)
        {
            physical_cn = accepted[1];
            if (previous_error > 0) { ratio = previous_error/error; }
            EXPECT_GT(error,1e-12);
            if (previous_error > 0) { EXPECT_GT(ratio,7.4); EXPECT_LT(ratio,8.6); }
            previous_error = error;
        }
        else
        {
            EXPECT_LT(error,2e-14);
            const double frame_difference = std::max(std::abs(accepted[1][0]-physical_cn[0]),
                std::abs(accepted[1][1]-physical_cn[1]));
            EXPECT_GT(frame_difference,1e-12);
            if (previous_frame_difference > 0)
            {
                const double frame_ratio = previous_frame_difference/frame_difference;
                EXPECT_GT(frame_ratio,7.4);
                EXPECT_LT(frame_ratio,8.6);
            }
            previous_frame_difference = frame_difference;
            std::cout << "NativeSymmetryFrame versus_physical_cn=" << frame_difference << std::endl;
        }
        std::cout << "NativeCommonPhase dt_au=" << dt_au << " repaired_sewing_error=" << error
                  << " symmetry_frame=" << symmetry_frame << " halving_ratio=" << ratio << std::endl;
      }
    }
}

void verify_finite_a_native_hs(const UnitCell& cell, Parallel_Orbitals& layout,
    const ModuleRT::UnitaryFullState& state, const ModuleSymmetry::ShgSewingSnapshot& snapshot,
    const int channels)
{
    // Independent s-AO geometric shell. The hybrid generator's electric term
    // follows TD_pot_hybrid: E_Ry dot (<r> - R S), not a Hermitian static H.
    hamilt::HContainer<Complex> hr(&layout);
    hamilt::HContainer<Complex> sr(&layout);
    const double e_ry = 0.08;
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            if (layout.is_invalid_atom_pair(i,j)) { continue; }
            for (int x = -3; x <= 3; ++x)
            {
                for (int y = -3; y <= 3; ++y)
                {
                    for (int z = -3; z <= 3; ++z)
                    {
                        const ModuleBase::Vector3<double> r(x,y,z);
                        const auto left = cell.atoms[0].taud[i];
                        const auto right = cell.atoms[0].taud[j];
                        const auto d = (r+right-left)*cell.latvec;
                        if (d.norm2() > 9.0+1e-12) { continue; }
                        const bool onsite = i == j && x == 0 && y == 0 && z == 0;
                        const double s = onsite ? 1.0 : 0.04*std::exp(-d.norm2());
                        const double h0 = onsite ? 0.7 : -0.12*std::exp(-d.norm2());
                        const auto position = (left+right-r)*cell.latvec*0.5;
                        const ModuleBase::Vector3<int> translation(x,y,z);
                        hamilt::AtomPair<Complex> hpair(i,j,translation,&layout);
                        hamilt::AtomPair<Complex> spair(i,j,translation,&layout);
                        hpair.allocate(nullptr,true);
                        spair.allocate(nullptr,true);
                        hpair.get_pointer(0)[0] = h0+e_ry*position.y*s;
                        spair.get_pointer(0)[0] = s;
                        hr.insert_pair(hpair);
                        sr.insert_pair(spair);
                    }
                }
            }
        }
    }
    std::vector<hamilt::HContainer<Complex>*> spin_h(channels,&hr);
    module_rt::RealSpaceHSHistory<Complex> history;
    const auto& identity = state.identity();
    const ModuleBase::Vector3<double> field_ry(0,e_ry*2.1,0);
    history.capture(spin_h,sr,identity.electronic_step,field_ry,identity.source_version);
    K_Vectors full_grid;
    full_grid.set_nks(2*channels);
    full_grid.set_nkstot(2*channels);
    full_grid.nkstot_nospin = 2;
    full_grid.para_k.kpar = 1;
    int audit_rank = 0;
    int audit_size = 0;
    Parallel_Reduce::communicator_info(layout.comm(),audit_size,audit_rank);
    int audit_count = 2;
    const int one_pool = 1;
    const int first_pool = 0;
    const int audit_spin = channels == 2 ? 2 : 1;
    full_grid.para_k.kinfo(audit_count,one_pool,first_pool,audit_rank,audit_size,audit_spin);
    for (int spin = 0; spin < channels; ++spin)
    {
        for (const auto& point : state.full_points())
        {
            full_grid.kvec_d.push_back(point);
            full_grid.isk.push_back(spin);
        }
    }
    const auto endpoint = ModuleRT::fold_unitary_endpoint(state,full_grid,layout,cell,history);
    std::vector<std::vector<Complex>> h(2,std::vector<Complex>(4));
    std::vector<std::vector<Complex>> s(2,std::vector<Complex>(4));
    for (int point = 0; point < 2; ++point)
    {
        endpoint->updateHk(point);
        hamilt::MatrixBlock<Complex> hb;
        hamilt::MatrixBlock<Complex> sb;
        endpoint->matrix(hb,sb);
        std::vector<Complex> send_h(4,0.0);
        std::vector<Complex> send_s(4,0.0);
        for (int col = 0; col < layout.get_col_size(); ++col)
        {
            for (int row = 0; row < layout.get_row_size(); ++row)
            {
                const int global = layout.local2global_row(row)+2*layout.local2global_col(col);
                const int local = row+col*layout.get_row_size();
                send_h[global] = hb.p[local];
                send_s[global] = sb.p[local];
            }
        }
        Parallel_Reduce::reduce_comm(send_h.data(),h[point].data(),4,MPI_SUM,layout.comm());
        Parallel_Reduce::reduce_comm(send_s.data(),s[point].data(),4,MPI_SUM,layout.comm());
    }
    const double a_y = identity.a_ha.y;
    const double angle = 1.05*a_y;
    const std::vector<Complex> m = {0,std::polar(1.0,angle),
        std::polar(1.0,-2.0*ModuleBase::PI*0.34-angle),0};
    double overlap_error = 0.0;
    double generator_error = 0.0;
    double missing_connection = 0.0;
    double static_overlap_error = 0.0;
    for (int col = 0; col < 2; ++col)
    {
        // K_Ry=2i dot(M^dagger) M; dot A_Ha=-E_Ha, E_Ry=2E_Ha.
        const double k_connection = col == 0 ? -1.05*e_ry : 1.05*e_ry;
        for (int row = 0; row < 2; ++row)
        {
            Complex transformed_h = 0;
            Complex transformed_s = 0;
            Complex static_s = 0;
            for (int i = 0; i < 2; ++i)
            {
                for (int j = 0; j < 2; ++j)
                {
                    transformed_h += std::conj(m[i+2*row])*h[1][i+2*j]*m[j+2*col];
                    transformed_s += std::conj(m[i+2*row])*s[1][i+2*j]*m[j+2*col];
                    const auto ml = m[i+2*row]*std::polar(1.0,-1.05*a_y*(i-row));
                    const auto mr = m[j+2*col]*std::polar(1.0,-1.05*a_y*(j-col));
                    static_s += std::conj(ml)*s[1][i+2*j]*mr;
                }
            }
            const int index = row+2*col;
            overlap_error = std::max(overlap_error,std::abs(s[0][index]-transformed_s));
            missing_connection = std::max(missing_connection,std::abs(h[0][index]-transformed_h));
            static_overlap_error = std::max(static_overlap_error,std::abs(s[0][index]-static_s));
            const Complex expected_h = transformed_h+s[0][index]*k_connection;
            generator_error = std::max(generator_error,std::abs(h[0][index]-expected_h));
            if (layout.in_this_processor(row,col))
            {
                const int local = layout.global2local_row(row)+layout.global2local_col(col)*layout.get_row_size();
                EXPECT_NEAR(std::abs(snapshot.matrices[0].at(1)[local]-m[index]),0.0,1e-12);
            }
        }
    }
    EXPECT_LT(overlap_error,1e-12);
    EXPECT_LT(generator_error,1e-12);
    EXPECT_GT(missing_connection,0.05);
    EXPECT_GT(static_overlap_error,1e-3);
    // Read-only collective diagnostic consumes H/S independently folded from
    // the same frozen real-space source, not operators reconstructed by M.
    const std::vector<Complex> connection = {-1.05*e_ry,0,0,1.05*e_ry};
    const auto representative_h = local_matrix(h[0],layout);
    const auto representative_s = local_matrix(s[0],layout);
    const auto member_h = local_matrix(h[1],layout);
    const auto member_s = local_matrix(s[1],layout);
    const auto local_m = local_matrix(m,layout);
    const auto local_k = local_matrix(connection,layout);
    const auto measured = module_rt::measure_sewing_operator_covariance(
        representative_h,representative_s,member_h,member_s,local_m,local_k,layout);
    EXPECT_LT(measured.overlap_max,1e-12);
    EXPECT_LT(measured.generator_max,1e-12);
    EXPECT_LT(measured.unitary_max,1e-12);
    EXPECT_NEAR(measured.overlap_max,overlap_error,1e-12);
    EXPECT_NEAR(measured.generator_max,generator_error,1e-12);
    const std::vector<int> audit_operations = {0,1};
    const auto audit = ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
        full_grid,cell,layout,audit_spin,audit_operations,identity.a_ha,
        identity.electronic_step,ModuleSymmetry::SewingTimeLayer::Endpoint);
    ASSERT_EQ(audit.pairs.size(),4u);
    const std::vector<Complex> no_connection(4,Complex(0));
    const auto local_zero = local_matrix(no_connection,layout);
    double full_audit_error = 0.0;
    for (const auto& pair : audit.pairs)
    {
        const auto source_h = local_matrix(h[pair.source],layout);
        const auto source_s = local_matrix(s[pair.source],layout);
        const auto target_h = local_matrix(h[pair.target],layout);
        const auto target_s = local_matrix(s[pair.target],layout);
        const auto& pair_m = audit.snapshot.matrices[pair.source].at(pair.operation);
        const auto& expected_k = pair.operation == 0 ? local_zero : local_k;
        const auto e_cartesian = (cell.latvec.Inverse()*field_ry)/(2.0*cell.lat0);
        const auto pair_k = module_rt::make_center_sewing_connection(cell,layout,audit_spin,pair.operation,e_cartesian);
        ASSERT_EQ(pair_k.size(),expected_k.size());
        for (std::size_t i=0; i<pair_k.size(); ++i)
        { EXPECT_NEAR(std::abs(pair_k[i]-expected_k[i]),0.0,1e-14); }
        const auto residual = module_rt::measure_sewing_operator_covariance(
            source_h,source_s,target_h,target_s,pair_m,pair_k,layout);
        EXPECT_LT(residual.overlap_max,1e-12);
        EXPECT_LT(residual.generator_max,1e-12);
        EXPECT_LT(residual.unitary_max,1e-12);
        full_audit_error = std::max(full_audit_error,residual.generator_max);
    }
    const auto e_cartesian = (cell.latvec.Inverse()*field_ry)/(2.0*cell.lat0);
    int connection_rank = 0;
    int connection_size = 0;
    Parallel_Reduce::communicator_info(layout.comm(),connection_size,connection_rank);
    const int bad_operation = connection_rank == 0 ? -1 : 1;
    EXPECT_THROW(module_rt::make_center_sewing_connection(cell,layout,audit_spin,bad_operation,e_cartesian),
        std::invalid_argument);
    if (connection_size>1)
    {
        const auto inconsistent_field = connection_rank == 0 ? e_cartesian*1.1 : e_cartesian;
        EXPECT_THROW(module_rt::make_center_sewing_connection(cell,layout,audit_spin,1,inconsistent_field),
            std::invalid_argument);
    }
    const auto product = [](const std::vector<Complex>& left, const std::vector<Complex>& right) {
        std::vector<Complex> result(4,0.0);
        for (int col = 0; col < 2; ++col)
        { for (int row = 0; row < 2; ++row)
        { for (int mid = 0; mid < 2; ++mid) { result[row+2*col] += left[row+2*mid]*right[mid+2*col]; } } }
        return result;
    };
    // Native phase-dependent velocity builder and restored WFC in one chain.
    // Zero position probes isolate dH-H S^-1 dS; the independent oracle
    // explicitly sums geometric H(R)/S(R) and signed Cartesian R derivatives.
    hamilt::HContainer<double> rx(&layout);
    hamilt::HContainer<double> ry(&layout);
    hamilt::HContainer<double> rz(&layout);
    const ModuleBase::Vector3<hamilt::HContainer<double>*> position_probes(&rx,&ry,&rz);
    std::vector<const hamilt::HContainer<Complex>*> current_hr(channels,&hr);
    const auto current_phase = history.phase_map({0,2.1*a_y,0});
    const int current_count = 2*channels;
    std::vector<std::array<std::vector<Complex>,3>> velocity_storage(current_count);
    std::vector<ModuleBase::Vector3<Complex*>> velocity_pointers(current_count);
    std::vector<std::array<ModuleBase::ComplexMatrix,3>> band_velocity(current_count);
    for (int point = 0; point < current_count; ++point)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            velocity_storage[point][direction].resize(std::max<std::size_t>(1,layout.get_local_size()),0.0);
            velocity_pointers[point][direction] = velocity_storage[point][direction].data();
            band_velocity[point][direction].create(1,1);
        }
    }
    const bool hybrid_current = true;
    ModuleIO::cal_velocity_basis_k_with_phase(cell,&layout,full_grid,position_probes,sr,
        current_hr,hybrid_current,identity.a_ha,current_phase,velocity_pointers);
    Parallel_2D coefficient_layout;
    coefficient_layout.set(2,1,1,layout.blacs_ctxt);
    const auto physical_states = ModuleRT::make_unitary_psi(state,layout,coefficient_layout);
    ModuleIO::cal_velocity_matrix(physical_states.get(),&layout,full_grid,velocity_pointers,band_velocity);
    std::vector<ModuleBase::Vector3<double>> current(current_count);
    ModuleIO::contract_current_comm_weights(state.weights(),band_velocity,current);
    double current_error = 0.0;
    double basis_error = 0.0;
    double current_signal = 0.0;
    for (int point = 0; point < current_count; ++point)
    {
        const int member = point%2;
        const int spin = point/2;
        const auto& k = state.full_points()[member];
        const auto& metric = s[member];
        const Complex determinant = metric[0]*metric[3]-metric[1]*metric[2];
        const std::vector<Complex> inverse = {metric[3]/determinant,-metric[1]/determinant,
            -metric[2]/determinant,metric[0]/determinant};
        const auto h_inverse = product(h[member],inverse);
        const Complex rep_c[2] = {Complex(0.7,0.1),Complex(0.2,-0.3)};
        const Complex full_c[2] = {std::polar(1.0,-1.05*a_y)*rep_c[1],
            std::polar(1.0,2.0*ModuleBase::PI*0.34+1.05*a_y)*rep_c[0]};
        const Complex* c = member == 0 ? full_c : rep_c;
        for (int direction = 0; direction < 3; ++direction)
        {
            std::vector<Complex> dh(4,0.0);
            std::vector<Complex> ds(4,0.0);
            for (int row = 0; row < 2; ++row)
            { for (int col = 0; col < 2; ++col)
            { for (int x = -3; x <= 3; ++x)
            { for (int y = -3; y <= 3; ++y)
            { for (int z = -3; z <= 3; ++z)
            {
                const ModuleBase::Vector3<double> r(x,y,z);
                const auto left = cell.atoms[0].taud[row];
                const auto right = cell.atoms[0].taud[col]+r;
                const auto displacement = (right-left)*cell.latvec;
                if (displacement.norm2() > 9.0+1e-12) { continue; }
                const bool onsite = row == col && x == 0 && y == 0 && z == 0;
                const double sv = onsite ? 1.0 : 0.04*std::exp(-displacement.norm2());
                const double hv = onsite ? 0.7 : -0.12*std::exp(-displacement.norm2());
                const auto center = (left+cell.atoms[0].taud[col]-r)*cell.latvec*0.5;
                const auto cart_r = r*cell.latvec;
                const double phase_angle = ModuleBase::TWO_PI*(k*r)+2.1*a_y*y;
                const Complex derivative = std::polar(1.0,phase_angle)*Complex(0,cart_r[direction]);
                ds[row+2*col] += derivative*sv;
                dh[row+2*col] += derivative*(hv+e_ry*center.y*sv);
            } } } } }
            const auto correction = product(h_inverse,ds);
            Complex expected = 0.0;
            for (int col = 0; col < 2; ++col)
            { for (int row = 0; row < 2; ++row)
            {
                const Complex velocity = dh[row+2*col]-correction[row+2*col];
                expected += std::conj(c[row])*velocity*c[col];
                if (layout.in_this_processor(row,col))
                {
                    const int local = layout.global2local_row(row)+layout.global2local_col(col)*layout.get_row_size();
                    basis_error = std::max(basis_error,std::abs(velocity_storage[point][direction][local]-velocity));
                }
            } }
            const double occupation = 0.8*(spin+1);
            current_error = std::max(current_error,std::abs(current[point][direction]+occupation*expected.real()/2.0));
            current_signal = std::max(current_signal,std::abs(occupation*expected.real()/2.0));
        }
    }
    Parallel_Reduce::reduce_max(basis_error);
    EXPECT_LT(basis_error,2e-13);
    EXPECT_LT(current_error,2e-13);
    EXPECT_GT(current_signal,1e-6);
    std::cout << "FiniteANativeVelocity basis=" << basis_error << " current=" << current_error
              << " signal=" << current_signal << std::endl;
    const auto energy = [&product](const std::vector<Complex>& h, const std::vector<Complex>& s,
                                  const std::vector<Complex>& q) {
        const Complex determinant = s[0]*s[3]-s[1]*s[2];
        const std::vector<Complex> inverse = {s[3]/determinant,-s[1]/determinant,
            -s[2]/determinant,s[0]/determinant};
        const auto hs = product(h,inverse);
        const auto sh = product(inverse,h);
        const std::vector<Complex> ht = {hs[0],hs[2],hs[1],hs[3]};
        const std::vector<Complex> st = {sh[0],sh[2],sh[1],sh[3]};
        const auto left = product(ht,q);
        const auto right = product(q,st);
        std::vector<Complex> result(4);
        for (int i = 0; i < 4; ++i) { result[i] = 0.5*(left[i]+right[i]); }
        return result;
    };
    module_dm::Setup_DM<Complex> full_density;
    full_density.dm = new module_dm::DensityMatrix<Complex,double>(
        &layout,channels,state.full_points(),2,channels);
    full_density.dm->get_dmk_vec() = state.dmk();
    module_dm::edm_tddft(layout,full_density,full_grid,endpoint.get());
    double native_edm_error = 0.0;
    double edm_covariance_error = 0.0;
    double missing_edm_connection = 0.0;
    for (int spin = 0; spin < channels; ++spin)
    {
        for (int point = 0; point < 2; ++point)
        {
            const int index = 2*spin+point;
            std::vector<Complex> send_q(4,0.0);
            std::vector<Complex> q(4);
            for (int col = 0; col < layout.get_col_size(); ++col)
            {
                for (int row = 0; row < layout.get_row_size(); ++row)
                {
                    const int global = layout.local2global_row(row)+2*layout.local2global_col(col);
                    send_q[global] = state.dmk()[index][row+col*layout.get_row_size()];
                }
            }
            Parallel_Reduce::reduce_comm(send_q.data(),q.data(),4,MPI_SUM,layout.comm());
            const auto expected = energy(h[point],s[point],q);
            if (point == 0)
            {
                std::vector<Complex> rep_send(4,0.0);
                std::vector<Complex> rep_q(4);
                for (int col = 0; col < layout.get_col_size(); ++col)
                {
                    for (int row = 0; row < layout.get_row_size(); ++row)
                    {
                        const int global = layout.local2global_row(row)+2*layout.local2global_col(col);
                        rep_send[global] = state.dmk()[2*spin+1][row+col*layout.get_row_size()];
                    }
                }
                Parallel_Reduce::reduce_comm(rep_send.data(),rep_q.data(),4,MPI_SUM,layout.comm());
                const auto rep_energy = energy(h[1],s[1],rep_q);
                const std::vector<Complex> mt = {m[0],m[2],m[1],m[3]};
                std::vector<Complex> mc(m);
                for (auto& value : mc) { value = std::conj(value); }
                const auto intermediate = product(mt,rep_energy);
                const auto naive = product(intermediate,mc);
                std::vector<Complex> delta_h(4);
                for (int col = 0; col < 2; ++col)
                {
                    const double connection = col == 0 ? -1.05*e_ry : 1.05*e_ry;
                    for (int row = 0; row < 2; ++row) { delta_h[row+2*col] = s[0][row+2*col]*connection; }
                }
                const auto correction = energy(delta_h,s[0],q);
                for (int entry = 0; entry < 4; ++entry)
                {
                    edm_covariance_error = std::max(edm_covariance_error,
                        std::abs(expected[entry]-naive[entry]-correction[entry]));
                    missing_edm_connection = std::max(missing_edm_connection,std::abs(expected[entry]-naive[entry]));
                }
            }
            for (int col = 0; col < layout.get_col_size(); ++col)
            {
                for (int row = 0; row < layout.get_row_size(); ++row)
                {
                    const int global = layout.local2global_row(row)+2*layout.local2global_col(col);
                    const int local = row+col*layout.get_row_size();
                    native_edm_error = std::max(native_edm_error,
                        std::abs(full_density.dm->edmk[index].c[local]-expected[global]));
                }
            }
        }
    }
    Parallel_Reduce::reduce_max(native_edm_error);
    EXPECT_LT(native_edm_error,1e-12);
    EXPECT_LT(edm_covariance_error,1e-12);
    EXPECT_GT(missing_edm_connection,0.01);
    verify_native_common_phase_step(layout,history,hr,sr,state);
    std::cout << "FiniteANativeHS overlap=" << overlap_error << " generator=" << generator_error
              << " measured_overlap=" << measured.overlap_max
              << " measured_generator=" << measured.generator_max
              << " measured_unitary=" << measured.unitary_max
              << " full_audit=" << full_audit_error
              << " missing_connection=" << missing_connection
              << " static_overlap=" << static_overlap_error << " native_edm=" << native_edm_error
              << " edm_covariance=" << edm_covariance_error
              << " missing_edm_connection=" << missing_edm_connection << std::endl;
}

template <typename TR>
void check_finite_a_glide_dmr(const int channels)
{
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3(2.7,0,0.4,0,2.1,0,0,0,1);
    cell.a1 = {2.7,0,0.4};
    cell.a2 = {0,2.1,0};
    cell.a3 = {0,0,1};
    cell.nat = 2;
    cell.ntype = 1;
    cell.lmax = 0;
    cell.st.iat2it = new int[2]{0,0};
    cell.st.iat2ia = new int[2]{0,1};
    atom.na = 2;
    atom.nw = 1;
    atom.stapos_wf = 0;
    atom.iw2l = {0};
    atom.iw2n = {0};
    atom.iw2m = {0};
    atom.l_nchi = {1};
    atom.taud = {{0,0,0},{0,0.5,0}};
    EXPECT_FALSE(module_rt::fixed_sewing_atoms_are_frozen(cell));
    atom.mbl = {{0,0,0},{0,0,0}};
    EXPECT_TRUE(module_rt::fixed_sewing_atoms_are_frozen(cell));
    atom.mbl[1].z = 1;
    EXPECT_FALSE(module_rt::fixed_sewing_atoms_are_frozen(cell));
    atom.mbl[1].z = 0;
    const ModuleBase::Vector3<double> initial_a(0.17,0.23,-0.11);
    const ModuleBase::Vector3<double> midpoint_a(-0.12,0.34,0.09);
    const ModuleBase::Vector3<double> endpoint_a(0.03,0.51,0.08);
    const ModuleBase::Vector3<double> midpoint_e(0.02,-0.04,0.07);
    const auto field_frame = module_rt::make_fixed_sewing_step(cell,2,channels,
        initial_a,midpoint_a,endpoint_a,midpoint_e,midpoint_e);
    ASSERT_EQ(field_frame.initial_phases.size(),2u);
    ASSERT_EQ(field_frame.propagation_phases.size(),2u);
    ASSERT_EQ(field_frame.endpoint_phases.size(),2u);
    ASSERT_EQ(field_frame.connection_ry.size(),2u);
    EXPECT_EQ(field_frame.initial_phases[0],Complex(1));
    EXPECT_LT(std::abs(field_frame.initial_phases[1]-std::polar(1.0,1.05*0.23)),1e-15);
    EXPECT_LT(std::abs(field_frame.propagation_phases[1]-std::polar(1.0,1.05*0.34)),1e-15);
    EXPECT_LT(std::abs(field_frame.endpoint_phases[1]-std::polar(1.0,1.05*0.51)),1e-15);
    EXPECT_NEAR(field_frame.connection_ry[1],2.0*1.05*(-0.04),1e-15);
    const int original_start = atom.stapos_wf;
    atom.stapos_wf = 1;
    EXPECT_THROW(module_rt::make_fixed_sewing_step(cell,2,channels,
        initial_a,midpoint_a,endpoint_a,midpoint_e,midpoint_e),std::invalid_argument);
    atom.stapos_wf = original_start;
    EXPECT_THROW(module_rt::make_fixed_sewing_step(cell,2,4,
        initial_a,midpoint_a,endpoint_a,midpoint_e,midpoint_e),std::invalid_argument);
    const auto spinor_frame = module_rt::make_fixed_sewing_step(cell,4,4,
        initial_a,midpoint_a,endpoint_a,midpoint_e,midpoint_e);
    for (int row = 0; row < 4; ++row)
    {
        const int scalar_row = row / 2;
        EXPECT_EQ(spinor_frame.initial_phases[row], field_frame.initial_phases[scalar_row]);
        EXPECT_EQ(spinor_frame.propagation_phases[row], field_frame.propagation_phases[scalar_row]);
        EXPECT_EQ(spinor_frame.endpoint_phases[row], field_frame.endpoint_phases[scalar_row]);
        EXPECT_EQ(spinor_frame.connection_ry[row], field_frame.connection_ry[scalar_row]);
    }
    const auto original_position = atom.taud[1];
    atom.taud[1] = {0.2,0.5,0.3};
    cell.lat0 = 2.0;
    atom.nw = 2;
    const auto skew_frame = module_rt::make_fixed_sewing_step(cell,4,channels,
        initial_a,midpoint_a,endpoint_a,midpoint_e,initial_a);
    // Independent Cartesian center: (.2,.5,.3)*skew lattice*2.
    const double skew_initial = 0.17*1.08+0.23*2.1-0.11*0.76;
    const double skew_midpoint = -0.12*1.08+0.34*2.1+0.09*0.76;
    const double skew_endpoint = 0.03*1.08+0.51*2.1+0.08*0.76;
    const double skew_connection = 2.0*(0.02*1.08-0.04*2.1+0.07*0.76);
    const double skew_history_connection = 2.0*(0.17*1.08+0.23*2.1-0.11*0.76);
    ASSERT_EQ(skew_frame.initial_phases.size(),4u);
    for (int orbital = 2; orbital < 4; ++orbital)
    {
        EXPECT_LT(std::abs(skew_frame.initial_phases[orbital]-std::polar(1.0,skew_initial)),1e-15);
        EXPECT_LT(std::abs(skew_frame.propagation_phases[orbital]-std::polar(1.0,skew_midpoint)),1e-15);
        EXPECT_LT(std::abs(skew_frame.endpoint_phases[orbital]-std::polar(1.0,skew_endpoint)),1e-15);
        EXPECT_NEAR(skew_frame.connection_ry[orbital],skew_connection,1e-15);
        EXPECT_NEAR(skew_frame.history_connection_ry[orbital],skew_history_connection,1e-15);
    }
    atom.nw = 1;
    cell.lat0 = 1.0;
    atom.taud[1] = original_position;
    int counts[1] = {2};
    int starts[1] = {0};
    double positions[6] = {};
    double rotated[6] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = 2;
    symmetry.ntype = 1;
    symmetry.na = counts;
    symmetry.istart = starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated;
    symmetry.nrotk = 2;
    symmetry.nrotk_anti = 0;
    symmetry.gmatrix[0] = ModuleBase::Matrix3();
    symmetry.gmatrix[1] = ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,-1);
    symmetry.kgmatrix[0] = symmetry.gmatrix[0];
    symmetry.kgmatrix[1] = symmetry.gmatrix[1];
    symmetry.gtrans[0] = {0,0,0};
    symmetry.gtrans[1] = {0,0.5,0};
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry,&atom);
    Parallel_Orbitals layout;
    layout.init(2,2,1,MPI_COMM_WORLD);
    const int trace[2] = {0,1};
    layout.set_atomic_trace(trace,2,2);
    const int rows = layout.get_row_size();
    layout.set_desc_wfc_Eij(2,1,rows);
    Parallel_2D coefficients;
    coefficients.set(2,1,1,layout.blacs_ctxt);
    layout.nbands = 1;
    layout.ncol_bands = coefficients.get_col_size();
    layout.nrow_bands = rows;
    layout.nloc_wfc = coefficients.get_local_size();
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(),size,rank);
    K_Vectors kv;
    const ModuleBase::Vector3<double> k(0.21,0.34,0);
    const ModuleBase::Vector3<double> target(-0.21,0.34,0);
    kv.set_nks(channels);
    kv.set_nkstot(channels);
    kv.kvec_d.assign(channels,k);
    kv.kstars = {{{0,k},{1,target}}};
    for (int spin = 0; spin < channels; ++spin) { kv.ik2iktot.push_back(spin); }
    int spatial_count = 1;
    kv.para_k.kinfo(spatial_count,1,0,rank,size,channels);
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {target,k};
    mapping.full_weights = {0.5,0.5};
    mapping.representative_points = {k};
    mapping.representative_indices = {0,0};
    mapping.member_operations = {1,0};
    mapping.restoration_indices = {1,0};
    mapping.star_sizes = {2};
    mapping.permitted_operations = {0,1};
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.cal_Ms_for_operations(kv,cell,layout,channels,mapping.permitted_operations);
    const auto static_matrices = sewing.get_Ms();
    const auto geometry_generation = sewing.get_sewing_generation();
    const Complex c[2] = {Complex(0.7,0.1),Complex(0.2,-0.3)};
    std::vector<Complex> local_c(coefficients.get_local_size());
    for (int row = 0; row < rows; ++row)
    {
        if (coefficients.get_col_size() > 0) { local_c[row] = c[layout.local2global_row(row)]; }
    }
    ModuleBase::matrix weights(channels,1);
    const std::vector<std::vector<Complex>> input_c(channels,local_c);
    std::vector<std::vector<Complex>> input_q(channels);
    for (int spin = 0; spin < channels; ++spin)
    {
        weights(spin,0) = 1.6*(spin+1);
        std::vector<Complex> dense(4);
        for (int col = 0; col < 2; ++col)
        { for (int row = 0; row < 2; ++row) { dense[row+2*col] = weights(spin,0)*std::conj(c[row])*c[col]; } }
        input_q[spin] = local_matrix(dense,layout);
    }
    const ModuleBase::Vector3<int> translations[] = {{0,0,0},{1,1,0},{-1,-1,0}};
    hamilt::HContainer<TR> shape(&layout);
    for (int row = 0; row < 2; ++row)
    {
        for (int col = 0; col < 2; ++col)
        {
            if (layout.is_invalid_atom_pair(row,col)) { continue; }
            for (const auto& r : translations)
            {
                hamilt::AtomPair<TR> pair(row,col,r,&layout);
                shape.insert_pair(pair);
            }
        }
    }
    shape.allocate(nullptr,true);
    ModuleRT::UnitaryDmrWorkspace<TR> workspace(ModuleRT::UnitaryStateLayer::Accepted, channels);
    ModuleRT::UnitaryDmrWorkspace<TR> streamed_workspace(ModuleRT::UnitaryStateLayer::Accepted, channels);
    module_dm::DensityMatrix<Complex,TR> imported(&layout,channels,mapping.representative_points,1,channels);
    imported.init_dmr(shape);
    imported.get_dmk_vec() = input_q;
    const auto representative_before = imported.get_dmk_vec();
    std::size_t allocation = 0;
    for (int frame = 0; frame < 3; ++frame)
    {
        const double a_y = 0.32*(frame+1);
        const double center_phase = 1.05*a_y;
        const Complex full_c[2][2] = {
            {std::polar(1.0,-center_phase)*c[1],std::polar(1.0,2.0*ModuleBase::PI*0.34+center_phase)*c[0]},
            {c[0],c[1]}};
        const ModuleBase::Vector3<double> a(0,a_y,0);
        const auto snapshot = sewing.make_shg_sewing_snapshot(kv,cell,layout,channels,
            mapping.permitted_operations,a,frame,ModuleSymmetry::SewingTimeLayer::Endpoint);
        ModuleRT::UnitaryStateIdentity identity;
        identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
        identity.electronic_step = frame;
        identity.source_version = 10+frame;
        identity.sewing_generation = geometry_generation;
        identity.a_ha = a;
        const auto state = ModuleRT::restore_shg_unitary_state(sewing,kv,mapping,weights,
            input_c,input_q,identity,layout,coefficients,snapshot);
        verify_finite_a_native_hs(cell,layout,state,snapshot,channels);
        const auto full_psi = ModuleRT::make_unitary_psi(state,layout,coefficients);
        const std::vector<std::vector<Complex>> no_coefficients;
        const auto density_only = ModuleRT::restore_shg_unitary_state(sewing, kv, mapping, weights,
            no_coefficients, input_q, identity, layout, coefficients, snapshot, false);
        EXPECT_TRUE(density_only.coefficients().empty());
        EXPECT_EQ(density_only.restored_wfc_gemm_calls(), 0U);
        EXPECT_EQ(density_only.dmk(), state.dmk());
        const int nks = kv.get_nks();
        const int local_rows = coefficients.get_row_size();
        const int local_bands = coefficients.get_col_size();
        psi::Psi<Complex> accepted_representatives(nks, local_bands, local_rows, local_rows, true);
        for (int k = 0; k < nks; ++k)
        {
            accepted_representatives.fix_k(k);
            if (!input_c[k].empty())
            {
                std::copy(input_c[k].begin(), input_c[k].end(), accepted_representatives.get_pointer());
            }
        }
        auto restored_psi = ModuleRT::restore_shg_accepted_psi(density_only, sewing, kv, mapping,
            accepted_representatives, layout, coefficients, snapshot);
        const int full_k = restored_psi->get_nk();
        const auto restored_c = ModuleRT::pack_unitary_psi(*restored_psi, full_k, layout, coefficients);
        EXPECT_EQ(restored_c, state.coefficients());
        // Actual distributed WFC -> band velocity -> weighted current with
        // independent finite-A full coefficients (no sewing in the oracle).
        K_Vectors current_points;
        const int current_count = 2*channels;
        current_points.set_nks(current_count);
        std::vector<std::array<std::vector<Complex>,3>> velocity_storage(current_count);
        std::vector<ModuleBase::Vector3<Complex*>> velocity_pointers(current_count);
        std::vector<std::array<ModuleBase::ComplexMatrix,3>> band_velocity(current_count);
        std::vector<ModuleBase::Vector3<double>> current(current_count);
        for (int point = 0; point < current_count; ++point)
        {
            for (int direction = 0; direction < 3; ++direction)
            {
                // Noncommuting complex velocity probe, including A dependence.
                const double scale = (direction+1)*(1.0+0.2*point);
                const std::vector<Complex> velocity = {0.4*scale,
                    Complex(0.13,0.27+0.1*a_y)*scale,
                    Complex(0.13,-0.27-0.1*a_y)*scale,-0.2*scale};
                auto local_velocity = local_matrix(velocity,layout);
                local_velocity.resize(std::max<std::size_t>(1,local_velocity.size()),0.0);
                velocity_storage[point][direction] = local_velocity;
                velocity_pointers[point][direction] = velocity_storage[point][direction].data();
                band_velocity[point][direction].create(1,1);
            }
        }
        ModuleIO::cal_velocity_matrix(full_psi.get(),&layout,current_points,velocity_pointers,band_velocity);
        ModuleIO::contract_current_comm_weights(state.weights(),band_velocity,current);
        double current_error = 0.0;
        double missing_current_dressing = 0.0;
        for (int point = 0; point < current_count; ++point)
        {
            const int spin = point/2;
            const int member = point%2;
            const double occupation = 0.8*(spin+1); // original weight/star_size
            for (int direction = 0; direction < 3; ++direction)
            {
                const double scale = (direction+1)*(1.0+0.2*point);
                const Complex probe[4] = {0.4*scale,Complex(0.13,0.27+0.1*a_y)*scale,
                    Complex(0.13,-0.27-0.1*a_y)*scale,-0.2*scale};
                Complex expected = 0;
                for (int col = 0; col < 2; ++col)
                { for (int row = 0; row < 2; ++row)
                { expected += std::conj(full_c[member][row])*probe[row+2*col]*full_c[member][col]; } }
                EXPECT_NEAR(current[point][direction],-occupation*expected.real()/2.0,2e-13);
                current_error = std::max(current_error,
                    std::abs(current[point][direction]+occupation*expected.real()/2.0));
                if (member == 0)
                {
                    const Complex static_c[2] = {c[1],std::polar(1.0,2.0*ModuleBase::PI*0.34)*c[0]};
                    Complex wrong = 0;
                    for (int col = 0; col < 2; ++col)
                    { for (int row = 0; row < 2; ++row)
                    { wrong += std::conj(static_c[row])*probe[row+2*col]*static_c[col]; } }
                    missing_current_dressing = std::max(missing_current_dressing,
                        std::abs(occupation*(wrong-expected).real()/2.0));
                }
            }
        }
        EXPECT_GT(missing_current_dressing,1e-3);
        std::cout << "FiniteARestoredCurrent error=" << current_error
                  << " missing_center_dressing=" << missing_current_dressing << std::endl;
        module_dm::DensityMatrix<Complex,TR> from_psi(&layout,channels,mapping.full_points,2,channels);
        module_dm::dm_from_psi(&layout,state.weights(),*full_psi,from_psi);
        for (std::size_t point = 0; point < state.dmk().size(); ++point)
        {
            for (std::size_t entry = 0; entry < state.dmk()[point].size(); ++entry)
            { EXPECT_NEAR(std::abs(from_psi.get_dmk_vec()[point][entry]-state.dmk()[point][entry]),0.0,1e-12); }
        }
        std::map<ModuleBase::Vector3<int>,Complex> phase;
        for (const auto& r : translations) { phase[r] = std::polar(1.0,2.1*a_y*r.y); }
        const auto& view = workspace.refresh(state,layout,shape,phase);
        ModuleSymmetry::RestorationWorkCounts block_work;
        const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberProducer producer =
            [&](const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberConsumer& consume) {
                sewing.visit_shg_dm_blocks(kv, mapping, input_q, layout, snapshot, a, frame,
                    ModuleSymmetry::SewingTimeLayer::Endpoint, consume, block_work, false);
            };
        const auto& streamed_view = streamed_workspace.refresh_stream(identity, mapping.full_points,
            channels, layout, shape, phase, producer);
        EXPECT_TRUE(streamed_view.is_dmr_ready());
        EXPECT_TRUE(streamed_view.get_dmk_vec().empty());
        EXPECT_EQ(block_work.block_members, static_cast<std::size_t>(channels));
        EXPECT_EQ(block_work.identity_copy_members, static_cast<std::size_t>(channels));
        if (frame > 0) { EXPECT_EQ(streamed_workspace.allocation_generation(), 1U); }
        for (int spin = 1; spin <= channels; ++spin)
        {
            const auto* dense_container = view.get_dmr_ptr(spin);
            const auto* stream_container = streamed_view.get_dmr_ptr(spin);
            ASSERT_EQ(stream_container->get_nnr(), dense_container->get_nnr());
            for (int i = 0; i < dense_container->get_nnr(); ++i)
            {
                EXPECT_NEAR(std::abs(stream_container->get_wrapper()[i] - dense_container->get_wrapper()[i]), 0.0, 1e-12);
            }
        }

        if (frame == 0) { allocation = workspace.allocation_generation(); }
        EXPECT_EQ(workspace.allocation_generation(),allocation);
        EXPECT_EQ(workspace.identity().source_version,identity.source_version);
        from_psi.init_dmr(shape);
        from_psi.cal_dmr_td(phase,a,-1);
        imported.import_dmr_values(view,layout);
        EXPECT_EQ(imported.get_dmk_vec(),representative_before);
        for (int spin = 0; spin < channels; ++spin)
        {
            for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
            {
                const auto& block = shape.get_atom_pair(pair);
                const int row = block.get_atom_i();
                const int col = block.get_atom_j();
                for (const auto& r : translations)
                {
                    Complex expected = 0.0;
                    for (int point = 0; point < 2; ++point)
                    {
                        const auto& p = mapping.full_points[point];
                        const double angle = 2.0*ModuleBase::PI*(p.x*r.x+p.y*r.y)+2.1*a_y*r.y;
                        const double occupation = 0.8*(spin+1);
                        expected += std::polar(1.0,angle)*occupation*std::conj(full_c[point][row])*full_c[point][col];
                    }
                    const TR native = finite_a_dmr_value<TR>(expected);
                    const auto* restored = view.get_dmr_ptr(spin+1)->find_matrix(row,col,r.x,r.y,r.z);
                    const auto* direct = from_psi.get_dmr_ptr(spin+1)->find_matrix(row,col,r.x,r.y,r.z);
                    const auto* copied = imported.get_dmr_ptr(spin+1)->find_matrix(row,col,r.x,r.y,r.z);
                    ASSERT_NE(restored,nullptr);
                    ASSERT_NE(direct,nullptr);
                    ASSERT_NE(copied,nullptr);
                    EXPECT_NEAR(std::abs(restored->get_value(0,0)-native),0.0,1e-12);
                    EXPECT_NEAR(std::abs(direct->get_value(0,0)-native),0.0,1e-12);
                    EXPECT_NEAR(std::abs(copied->get_value(0,0)-native),0.0,1e-12);
                }
            }
        }
        EXPECT_EQ(sewing.get_Ms(),static_matrices);
        EXPECT_EQ(sewing.get_sewing_generation(),geometry_generation);
    }
}
}

TEST(UnitaryCacheChain, FiniteAThirdTranslationAuditsCoefficientAnchoredOperatorDirection)
{
    UnitCell cell;
    Atom atom;
    cell.atoms=&atom;
    cell.ntype=1;
    cell.nat=3;
    cell.lmax=0;
    cell.lat0=1.0;
    cell.latvec=ModuleBase::Matrix3(1,0,0,0,2.1,0,0,0,1);
    cell.st.iat2it=new int[3]{0,0,0};
    cell.st.iat2ia=new int[3]{0,1,2};
    atom.na=3;
    atom.nw=1;
    atom.stapos_wf=0;
    atom.iw2l={0};
    atom.taud={{0,0,0},{0,1.0/3.0,0},{0,2.0/3.0,0}};
    int counts[1]={3};
    int starts[1]={0};
    double positions[9]={};
    double rotated[9]={};
    auto& symmetry=cell.symm;
    symmetry.nat=3;
    symmetry.ntype=1;
    symmetry.na=counts;
    symmetry.istart=starts;
    symmetry.newpos=positions;
    symmetry.rotpos=rotated;
    symmetry.nrotk=3;
    symmetry.nrotk_anti=0;
    for (int op=0; op<3; ++op)
    {
        symmetry.gmatrix[op]=ModuleBase::Matrix3();
        symmetry.kgmatrix[op]=ModuleBase::Matrix3();
        symmetry.gtrans[op]={0,op/3.0,0};
    }
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry,&atom);
    ASSERT_EQ(symmetry.get_rotated_atom(1,0),1);
    ASSERT_EQ(symmetry.get_rotated_atom(1,2),0);
    Parallel_Orbitals layout;
    layout.init(3,3,1,MPI_COMM_WORLD);
    const int trace[4]={0,1,2,3};
    layout.set_atomic_trace(trace,3,3);
    int ranks=0;
    int rank=0;
    Parallel_Reduce::communicator_info(layout.comm(),ranks,rank);
    K_Vectors full;
    int spatial=1;
    const int pools=1;
    const int pool=0;
    const int spin=1;
    full.para_k.kinfo(spatial,pools,pool,rank,ranks,spin);
    full.set_nks(1);
    full.set_nkstot(1);
    full.nkstot_nospin=1;
    full.kvec_d={{0,0.34,0}};
    full.isk={0};
    full.ik2iktot={0};
    const std::vector<int> operations={0,1,2};
    const ModuleBase::Vector3<double> a(0,0.32,0);
    const ModuleBase::Vector3<double> e(0,0.04,0);
    const auto layer=ModuleSymmetry::SewingTimeLayer::Endpoint;
    const auto audit=ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
        full,cell,layout,spin,operations,a,0,layer);
    const auto connection=module_rt::make_center_sewing_connection(cell,layout,spin,1,e);
    const double expected_k[3]={-0.112,0.056,0.056};
    const auto tile=[&layout](const std::vector<Complex>& dense) {
        std::vector<Complex> result(layout.get_local_size());
        for (int col=0; col<layout.get_col_size(); ++col)
        { for (int row=0; row<layout.get_row_size(); ++row)
        { result[row+col*layout.get_row_size()]=dense[layout.local2global_row(row)+3*layout.local2global_col(col)]; } }
        return result;
    };
    for (int col=0; col<layout.get_col_size(); ++col)
    { for (int row=0; row<layout.get_row_size(); ++row)
    {
        const int gr=layout.local2global_row(row);
        const int gc=layout.local2global_col(col);
        const double expected=gr==gc ? expected_k[gr] : 0.0;
        EXPECT_NEAR(std::abs(connection[row+col*layout.get_row_size()]-expected),0.0,1e-14);
    } }
    // Independent physical geometric Fourier sums, not operators generated by M.
    const auto fold=[&e](const double field_a,const double potential_scale) {
        std::vector<std::vector<Complex>> result(2,std::vector<Complex>(9,0.0));
        for (int col=0; col<3; ++col)
        { for (int row=0; row<3; ++row)
        { for (int r=-5; r<=5; ++r)
        {
            const double left=row/3.0;
            const double right=col/3.0;
            const double distance=2.1*(r+right-left);
            const bool onsite=row==col && r==0;
            const double overlap=onsite ? 1.0 : 0.04*std::exp(-distance*distance);
            const double h0=onsite ? 0.7 : -0.12*std::exp(-distance*distance);
            const double position=2.1*(left+right-r)*0.5;
            const auto phase=std::polar(1.0,2.0*ModuleBase::PI*0.34*r+field_a*2.1*r);
            result[1][row+3*col]+=overlap*phase;
            result[0][row+3*col]+=(potential_scale*h0+2.0*e.y*position*overlap)*phase;
        } } }
        return result;
    };
    const auto physical=fold(a.y,1.0);
    const auto& h=physical[0];
    const auto& s=physical[1];
    const auto lh=tile(h);
    const auto ls=tile(s);
    const auto& m=audit.snapshot.matrices[0].at(1);
    const auto residual=module_rt::measure_sewing_operator_covariance(lh,ls,lh,ls,m,connection,layout);
    EXPECT_LT(residual.overlap_max,1e-12);
    EXPECT_LT(residual.generator_max,1e-12);
    auto wrong_k=connection;
    const double forward_k[3]={-0.056,-0.056,0.112};
    for (int ao=0; ao<3; ++ao)
    {
        if (layout.in_this_processor(ao,ao))
        { wrong_k[layout.global2local_row(ao)+layout.global2local_col(ao)*layout.get_row_size()]=forward_k[ao]; }
    }
    const auto wrong=module_rt::measure_sewing_operator_covariance(lh,ls,lh,ls,m,wrong_k,layout);
    EXPECT_GT(wrong.generator_max,0.1);
    std::cout << "ThirdTranslation covariance=" << residual.generator_max
              << " wrong_connection=" << wrong.generator_max << std::endl;

    // Compare actual distributed CN/endpoint-Lowdin evolution of an arbitrary
    // two-band state with its order-three symmetry image at this little-group k.
    // No little-group projection is assumed. The analytic image below is built
    // from atom return cells and phases, not from the stored sewing matrix.
    Parallel_2D coefficient_layout;
    coefficient_layout.set(3,2,1,layout.blacs_ctxt);
    layout.set_desc_wfc_Eij(3,2,layout.get_row_size());
    layout.nbands=2;
    layout.ncol_bands=coefficient_layout.get_col_size();
    layout.nrow_bands=layout.get_row_size();
    layout.nloc_wfc=coefficient_layout.get_local_size();
    const std::vector<int> occupied={0,1};
    const std::vector<Complex> initial={Complex(0.7,0.1),Complex(0.2,-0.3),Complex(0.1,0.2),
        Complex(-0.1,0.3),Complex(0.6,0.2),Complex(0.4,-0.1)};
    const auto image=[](const std::vector<Complex>& c,const double field_a) {
        std::vector<Complex> result(6);
        for (int band=0; band<2; ++band)
        {
            result[3*band]=std::polar(1.0,-0.7*field_a)*c[1+3*band];
            result[1+3*band]=std::polar(1.0,-0.7*field_a)*c[2+3*band];
            result[2+3*band]=std::polar(1.0,2.0*ModuleBase::PI*0.34+1.4*field_a)*c[3*band];
        }
        return result;
    };
    const auto coefficient_tile=[&coefficient_layout](const std::vector<Complex>& dense) {
        const std::size_t storage=std::max<std::size_t>(1,coefficient_layout.get_local_size());
        std::vector<Complex> result(storage,0.0);
        for (int col=0; col<coefficient_layout.get_col_size(); ++col)
        { for (int row=0; row<coefficient_layout.get_row_size(); ++row)
        {
            const int global=coefficient_layout.local2global_row(row)+3*coefficient_layout.local2global_col(col);
            result[row+col*coefficient_layout.get_row_size()]=dense[global];
        } }
        return result;
    };
    const auto gather_coefficients=[&coefficient_layout,&layout](const std::vector<Complex>& local) {
        std::vector<Complex> send(6,0.0);
        std::vector<Complex> result(6);
        for (int col=0; col<coefficient_layout.get_col_size(); ++col)
        { for (int row=0; row<coefficient_layout.get_row_size(); ++row)
        {
            const int global=coefficient_layout.local2global_row(row)+3*coefficient_layout.local2global_col(col);
            send[global]=local[row+col*coefficient_layout.get_row_size()];
        } }
        Parallel_Reduce::reduce_comm(send.data(),result.data(),6,MPI_SUM,layout.comm());
        return result;
    };
    const auto dress=[&layout](std::vector<Complex>& h,std::vector<Complex>& s,const double field_a) {
        std::vector<Complex> rows(layout.get_row_size());
        std::vector<Complex> cols(layout.get_col_size());
        std::vector<double> connection(layout.get_col_size());
        for (int row=0; row<layout.get_row_size(); ++row)
        { rows[row]=std::polar(1.0,0.7*field_a*layout.local2global_row(row)); }
        for (int col=0; col<layout.get_col_size(); ++col)
        {
            const int ao=layout.local2global_col(col);
            cols[col]=std::polar(1.0,0.7*field_a*ao);
            connection[col]=0.056*ao;
        }
        module_rt::fixed_sewing_frame_operators(rows,cols,connection,h,s);
    };
    K_Vectors representatives;
    representatives=full;
    // Select a single nontrivial image at the same little-group k, rather than
    // duplicating physical k points or interpreting the three operations as a star.
    representatives.kstars={{{1,full.kvec_d[0]}}};
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points=full.kvec_d;
    mapping.full_weights={1.0};
    mapping.representative_points=full.kvec_d;
    mapping.representative_indices={0};
    mapping.member_operations={1};
    mapping.restoration_indices={0};
    mapping.star_sizes={1};
    mapping.permitted_operations=operations;
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.cal_Ms_for_operations(representatives,cell,layout,spin,operations);
    const auto static_before=sewing.get_Ms();
    const auto generation=sewing.get_sewing_generation();
    ModuleBase::matrix weights(1,2);
    weights(0,0)=0.8;
    weights(0,1)=0.3;
    const auto density=[&weights](const std::vector<Complex>& c) {
        std::vector<Complex> result(9,0.0);
        for (int col=0; col<3; ++col)
        { for (int row=0; row<3; ++row)
        { for (int band=0; band<2; ++band)
        { result[row+3*col]+=weights(0,band)*std::conj(c[row+3*band])*c[col+3*band]; } } }
        return result;
    };
    hamilt::HContainer<Complex> shape(&layout);
    const ModuleBase::Vector3<int> translations[]={{0,-1,0},{0,0,0},{0,1,0}};
    for (int row=0; row<3; ++row)
    { for (int col=0; col<3; ++col)
    {
        if (layout.is_invalid_atom_pair(row,col)) { continue; }
        for (const auto& r : translations)
        {
            hamilt::AtomPair<Complex> pair(row,col,r,&layout);
            shape.insert_pair(pair);
        }
    } }
    shape.allocate(nullptr,true);
    ModuleRT::UnitaryDmrWorkspace<Complex> workspace(ModuleRT::UnitaryStateLayer::Accepted, spin);
    std::size_t allocation=0;
    int trial=0;
    const double steps[]={0.2,0.1,0.05};
    for (const double dt_au : steps)
    {
        const double endpoint_a=a.y+0.07*trial;
        const ModuleBase::Vector3<double> endpoint_vector(0,endpoint_a,0);
        const double initial_a=endpoint_a+e.y*dt_au;
        const double common_a=0.5*(initial_a+endpoint_a);
        const auto begin=fold(initial_a,1.0);
        const auto common_old=fold(common_a,1.0);
        const auto common_new=fold(common_a,1.2);
        const auto end=fold(endpoint_a,1.2);
        std::vector<std::vector<Complex>> output(2);
        for (int member=0; member<2; ++member)
        {
            auto start_h=tile(begin[0]);
            auto start_s=tile(begin[1]);
            auto old_h=tile(common_old[0]);
            auto old_s=tile(common_old[1]);
            auto new_h=tile(common_new[0]);
            auto new_s=tile(common_new[1]);
            auto end_h=tile(end[0]);
            auto end_s=tile(end[1]);
            dress(start_h,start_s,initial_a);
            dress(old_h,old_s,common_a);
            dress(new_h,new_s,common_a);
            dress(end_h,end_s,endpoint_a);
            const auto initial_image=image(initial,initial_a);
            const auto& dense=member==0 ? initial : initial_image;
            auto input=coefficient_tile(dense);
            std::vector<Complex> phases(layout.get_row_size());
            for (int row=0; row<layout.get_row_size(); ++row)
            { phases[row]=std::polar(1.0,0.7*initial_a*layout.local2global_row(row)); }
            module_rt::fixed_sewing_frame_coefficients(phases,layout.ncol_bands,
                module_rt::SewingFrameDirection::ToFixed,input);
            module_rt::occupied_lowdin_parallel(layout,3,2,start_s.data(),occupied,1e-12,input.data());
            std::ofstream silent;
            const int print=0;
            module_rt::half_Hmatrix(&layout,2,3,new_h.data(),new_s.data(),old_h.data(),old_s.data(),silent,print);
            const std::size_t storage=std::max<std::size_t>(1,layout.nloc_wfc);
            std::vector<Complex> evolved(storage,0.0);
            const double dt_fs=dt_au*ModuleBase::AU_to_FS;
            module_rt::solve_propagation(&layout,2,3,dt_fs,new_s.data(),new_h.data(),input.data(),evolved.data());
            module_rt::occupied_lowdin_parallel(layout,3,2,end_s.data(),occupied,1e-12,evolved.data());
            for (int row=0; row<layout.get_row_size(); ++row)
            { phases[row]=std::polar(1.0,0.7*endpoint_a*layout.local2global_row(row)); }
            module_rt::fixed_sewing_frame_coefficients(phases,layout.ncol_bands,
                module_rt::SewingFrameDirection::ToPhysical,evolved);
            output[member]=gather_coefficients(evolved);
        }
        const auto expected=image(output[0],endpoint_a);
        double evolution_error=0.0;
        for (int entry=0; entry<6; ++entry)
        { evolution_error=std::max(evolution_error,std::abs(output[1][entry]-expected[entry])); }
        EXPECT_LT(evolution_error,3e-14);
        for (int left=0; left<2; ++left)
        { for (int right=0; right<2; ++right)
        {
            Complex gram=0.0;
            for (int row=0; row<3; ++row)
            { for (int col=0; col<3; ++col)
            { gram+=std::conj(output[1][row+3*left])*end[1][row+3*col]*output[1][col+3*right]; } }
            const double diagonal=left==right ? 1.0 : 0.0;
            EXPECT_LT(std::abs(gram-diagonal),3e-14);
        } }
        auto rep_c=coefficient_tile(output[0]);
        rep_c.resize(coefficient_layout.get_local_size());
        const auto rep_q=tile(density(output[0]));
        const auto snapshot=sewing.make_shg_sewing_snapshot(representatives,cell,layout,spin,operations,endpoint_vector,1,layer);
        ModuleRT::UnitaryStateIdentity identity;
        identity.layer=ModuleRT::UnitaryStateLayer::Accepted;
        identity.electronic_step=1;
        identity.source_version=7+trial;
        identity.sewing_generation=generation;
        identity.a_ha=endpoint_vector;
        const std::vector<std::vector<Complex>> representative_c={rep_c};
        const std::vector<std::vector<Complex>> representative_q={rep_q};
        const auto state=ModuleRT::restore_shg_unitary_state(sewing,representatives,mapping,weights,
            representative_c,representative_q,identity,layout,coefficient_layout,snapshot);
        const auto restored=gather_coefficients(state.coefficients()[0]);
        const auto direct_q=tile(density(output[1]));
        double wfc_error=0.0;
        double dmk_error=0.0;
        for (int entry=0; entry<6; ++entry)
        { wfc_error=std::max(wfc_error,std::abs(restored[entry]-output[1][entry])); }
        for (std::size_t entry=0; entry<direct_q.size(); ++entry)
        { dmk_error=std::max(dmk_error,std::abs(state.dmk()[0][entry]-direct_q[entry])); }
        const auto restored_psi=ModuleRT::make_unitary_psi(state,layout,coefficient_layout);
        Density from_psi(&layout,spin,mapping.full_points,1,spin);
        module_dm::dm_from_psi(&layout,state.weights(),*restored_psi,from_psi);
        for (std::size_t entry=0; entry<direct_q.size(); ++entry)
        { dmk_error=std::max(dmk_error,std::abs(from_psi.get_dmk_vec()[0][entry]-direct_q[entry])); }
        const std::vector<std::vector<Complex>> end_h={tile(end[0])};
        const std::vector<std::vector<Complex>> end_s={tile(end[1])};
        ModuleRT::UnitaryEndpointHamilt endpoint(state,identity,full,layout,end_h,end_s);
        module_dm::Setup_DM<Complex> restored_dm;
        module_dm::Setup_DM<Complex> direct_dm;
        restored_dm.dm=new module_dm::DensityMatrix<Complex,double>(&layout,spin,mapping.full_points,1,spin);
        direct_dm.dm=new module_dm::DensityMatrix<Complex,double>(&layout,spin,mapping.full_points,1,spin);
        restored_dm.dm->get_dmk_vec()=state.dmk();
        direct_dm.dm->get_dmk_vec()={direct_q};
        module_dm::edm_tddft(layout,restored_dm,full,&endpoint);
        module_dm::edm_tddft(layout,direct_dm,full,&endpoint);
        double edm_error=0.0;
        for (std::size_t entry=0; entry<direct_q.size(); ++entry)
        { edm_error=std::max(edm_error,std::abs(restored_dm.dm->edmk[0].c[entry]-direct_dm.dm->edmk[0].c[entry])); }
        std::map<ModuleBase::Vector3<int>,Complex> phase;
        for (const auto& r : translations) { phase[r]=std::polar(1.0,2.1*endpoint_a*r.y); }
        const auto& dmr=workspace.refresh(state,layout,shape,phase);
        if (trial==0) { allocation=workspace.allocation_generation(); }
        EXPECT_EQ(workspace.allocation_generation(),allocation);
        EXPECT_EQ(workspace.identity().source_version,identity.source_version);
        Density direct_density(&layout,spin,mapping.full_points,1,spin);
        direct_density.get_dmk_vec()={direct_q};
        direct_density.init_dmr(shape);
        direct_density.cal_dmr_td(phase,endpoint_vector,-1);
        double dmr_error=0.0;
        const auto* restored_r=dmr.get_dmr_ptr(1);
        const auto* direct_r=direct_density.get_dmr_ptr(1);
        ASSERT_EQ(restored_r->get_nnr(),direct_r->get_nnr());
        for (int entry=0; entry<restored_r->get_nnr(); ++entry)
        { dmr_error=std::max(dmr_error,std::abs(restored_r->get_wrapper()[entry]-direct_r->get_wrapper()[entry])); }
        // Native weighted-current contraction with independent complex probes.
        // This verifies the consumer chain, not the physical velocity operator.
        std::vector<std::array<std::vector<Complex>,3>> velocity_storage(1);
        std::vector<ModuleBase::Vector3<Complex*>> velocity_pointers(1);
        std::vector<std::array<ModuleBase::ComplexMatrix,3>> band_velocity(1);
        std::vector<ModuleBase::Vector3<double>> current(1);
        std::vector<std::vector<Complex>> probes(3,std::vector<Complex>(9));
        for (int direction=0; direction<3; ++direction)
        {
            for (int col=0; col<3; ++col)
            { for (int row=0; row<3; ++row)
            {
                const double real=(direction+1)*(0.1+0.03*(row+col));
                const double imag=(row-col)*(0.07+0.02*endpoint_a);
                probes[direction][row+3*col]=Complex(real,imag);
            } }
            velocity_storage[0][direction]=tile(probes[direction]);
            velocity_storage[0][direction].resize(std::max<std::size_t>(1,layout.get_local_size()),0.0);
            velocity_pointers[0][direction]=velocity_storage[0][direction].data();
            band_velocity[0][direction].create(2,2);
        }
        ModuleIO::cal_velocity_matrix(restored_psi.get(),&layout,full,velocity_pointers,band_velocity);
        ModuleIO::contract_current_comm_weights(state.weights(),band_velocity,current);
        std::vector<ModuleBase::Vector3<double>> density_current(1);
        ModuleIO::contract_current_comm_density(state.dmk(), velocity_pointers, density_current);
        for (int direction = 0; direction < 3; ++direction)
        {
            EXPECT_NEAR(density_current[0][direction], current[0][direction], 3e-14);
        }
        double current_error=0.0;
        for (int direction=0; direction<3; ++direction)
        {
            Complex expected_current=0.0;
            for (int band=0; band<2; ++band)
            { for (int row=0; row<3; ++row)
            { for (int col=0; col<3; ++col)
            { expected_current+=weights(0,band)*std::conj(output[1][row+3*band])
                *probes[direction][row+3*col]*output[1][col+3*band]; } } }
            current_error=std::max(current_error,std::abs(current[0][direction]+expected_current.real()/2.0));
        }
        Parallel_Reduce::reduce_max(dmk_error);
        Parallel_Reduce::reduce_max(edm_error);
        Parallel_Reduce::reduce_max(dmr_error);
        EXPECT_LT(wfc_error,3e-14);
        EXPECT_LT(dmk_error,3e-14);
        EXPECT_LT(edm_error,3e-14);
        EXPECT_LT(dmr_error,3e-14);
        EXPECT_LT(current_error,3e-14);
        EXPECT_EQ(sewing.get_Ms(),static_before);
        EXPECT_EQ(sewing.get_sewing_generation(),generation);
        std::cout << "ThirdTranslation dt_au=" << dt_au << " evolution=" << evolution_error
                  << " wfc=" << wfc_error << " dmk=" << dmk_error << " edm=" << edm_error
                  << " dmr=" << dmr_error << " current_probe=" << current_error << std::endl;
        ++trial;
    }
}

TEST(UnitaryCacheChain, FiniteAGlideComplexDmrMatchesWavefunctionsAndIndependentFourier)
{ check_finite_a_glide_dmr<Complex>(1); }

TEST(UnitaryCacheChain, FiniteAGlideRealDmrMatchesWavefunctionsAndIndependentFourier)
{ check_finite_a_glide_dmr<double>(1); }

TEST(UnitaryCacheChain, FiniteAGlideBothSpinChannelsRefreshWithoutHistory)
{ check_finite_a_glide_dmr<Complex>(2); }

TEST(UnitaryCacheChain, StaticGeometrySurvivesFieldAndBlockChangesWhileDensityRefreshes)
{
    // Production geometry fixture: reflection returns the atom by lattice -1,
    // giving the nonidentity complex sewing M=iI at representative k_x=1/4.
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3();
    cell.nat = 1;
    cell.ntype = 1;
    cell.lmax = 0;
    cell.st.iat2it = new int[1]{0};
    cell.st.iat2ia = new int[1]{0}; // Statistics owns these buffers.
    atom.na = 1;
    atom.nw = 2;
    atom.stapos_wf = 0;
    atom.iw2l = {0, 0};
    atom.iw2n = {0, 1};
    atom.iw2m = {0, 0};
    atom.l_nchi = {2};
    atom.Rcut = 6.0;
    atom.taud = {{0.5, 0.0, 0.0}};
    int atom_counts[1] = {1};
    int atom_starts[1] = {0};
    double positions[3] = {};
    double rotated_positions[3] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = 1;
    symmetry.ntype = 1;
    symmetry.na = atom_counts;
    symmetry.istart = atom_starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated_positions;
    symmetry.nrotk = 2;
    symmetry.nrotk_anti = 0;
    symmetry.magnetic_nspin4 = false;
    symmetry.epsilon = 1e-8;
    symmetry.gmatrix[0] = ModuleBase::Matrix3();
    symmetry.gmatrix[1] = ModuleBase::Matrix3(-1, 0, 0, 0, 1, 0, 0, 0, 1);
    symmetry.kgmatrix[0] = symmetry.gmatrix[0];
    symmetry.kgmatrix[1] = symmetry.gmatrix[1];
    symmetry.gtrans[0] = {0, 0, 0};
    symmetry.gtrans[1] = {0, 0, 0};
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, &atom);
    ASSERT_EQ(symmetry.get_rotated_atom(1, 0), 0);

    Parallel_Orbitals layout;
    layout.init(2, 2, 1, MPI_COMM_WORLD);
    const int trace[1] = {0};
    layout.set_atomic_trace(trace, 1, 2);
    Parallel_2D coefficient_layout;
    coefficient_layout.set(2, 2, 1, layout.blacs_ctxt);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    K_Vectors representatives;
    representatives.set_nkstot(2);
    representatives.set_nks(2);
    representatives.kvec_d = {{0.25, 0, 0}, {0.25, 0, 0}};
    representatives.ik2iktot = {0, 1};
    representatives.kstars = {{{0, {0.25, 0, 0}}, {1, {-0.25, 0, 0}}}};
    const int pools = 1;
    const int pool = 0;
    const int channels = 2;
    // Match K_Vectors::set: pool routing is initialized before spin doubling.
    // The representative DMK still has two spin channels and ik2iktot={0,1}.
    int spin_free_count = 1;
    representatives.para_k.kinfo(spin_free_count, pools, pool, rank, size, channels);
    ASSERT_EQ(representatives.para_k.nks_np, static_cast<int>(representatives.kstars.size()));
    ASSERT_EQ(representatives.para_k.nkstot_np, spin_free_count);
    ASSERT_EQ(representatives.get_nks(), channels);
    ASSERT_EQ(representatives.get_nkstot(), channels);
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {{0.25, 0, 0}, {-0.25, 0, 0}};
    mapping.full_weights = {0.5, 0.5};
    mapping.representative_points = {{0.25, 0, 0}};
    mapping.representative_indices = {0, 0};
    mapping.member_operations = {0, 1};
    mapping.restoration_indices = {0, 1};
    mapping.star_sizes = {2};
    mapping.permitted_operations = {0, 1};
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.cal_Ms_for_operations(representatives, cell, layout, 2, mapping.permitted_operations);
    const auto initial_matrices = sewing.get_Ms();
    const auto initial_generation = sewing.get_sewing_generation();
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(0, 1).x, -1.0);
    for (int row = 0; row < layout.get_row_size(); ++row)
    {
        for (int column = 0; column < layout.get_col_size(); ++column)
        {
            const int global_row = layout.local2global_row(row);
            const int global_column = layout.local2global_col(column);
            const int index = row + column * layout.get_row_size();
            const Complex expected = global_row == global_column ? Complex(0, 1) : Complex(0);
            const Complex expected_identity = global_row == global_column ? Complex(1, 0) : Complex(0);
            EXPECT_NEAR(std::abs(initial_matrices[0].at(0)[index] - expected_identity), 0.0, 1e-12);
            EXPECT_NEAR(std::abs(initial_matrices[0].at(1)[index] - expected), 0.0, 1e-12);
        }
    }

    const std::vector<Complex> dense = {2, Complex(0.3, 0.2), Complex(0.3, -0.2), 1};
    const double root2 = std::sqrt(2.0);
    const Complex lower = Complex(0.3, -0.2) / root2;
    const std::vector<Complex> coefficients = {root2, lower, 0, std::sqrt(1.0 - std::norm(lower))};
    ModuleBase::matrix weights(2, 2);
    for (int spin = 0; spin < 2; ++spin)
    { for (int band = 0; band < 2; ++band) { weights(spin, band) = 0.25 * (spin + 1); } }
    ModuleRT::UnitaryDmrWorkspace<Complex> trial(ModuleRT::UnitaryStateLayer::Trial, channels);
    ModuleRT::UnitaryDmrWorkspace<Complex> accepted(ModuleRT::UnitaryStateLayer::Accepted, channels);
    const ModuleBase::Vector3<int> r1(2, 1, 0);
    auto shape = make_shape(layout, r1);
    const auto initial_ijr = shape->get_ijr_info();
    Density imported(&layout, 2, mapping.representative_points, 1, 2);
    imported.init_dmr(*shape);
    const Density* accepted_view = nullptr;
    std::size_t trial_allocation = 0;
    std::size_t accepted_allocation = 0;
    const int steps[] = {0, 1, 16, 17};
    for (int frame = 0; frame < 4; ++frame)
    {
        const int step = steps[frame];
        const double factor = frame + 1.0;
        const double a_y = 0.1 * (frame + 1);
        if (step == 16)
        {
            auto replacement = make_shape(layout, r1);
            EXPECT_NE(replacement.get(), shape.get());
            EXPECT_EQ(replacement->get_ijr_info(), initial_ijr);
            shape = std::move(replacement); // New block container, unchanged IJR/layout.
        }
        std::vector<std::vector<Complex>> dmk;
        std::vector<std::vector<Complex>> representative_coefficients;
        for (int spin = 0; spin < 2; ++spin)
        {
            auto q = local_matrix(dense, layout);
            for (auto& value : q) { value *= factor * 0.25 * (spin + 1); }
            dmk.push_back(q);
            auto c = local_matrix(coefficients, layout);
            for (auto& value : c) { value *= std::sqrt(factor); }
            representative_coefficients.push_back(c);
        }
        imported.get_dmk_vec() = dmk;
        const auto representative_snapshot = imported.get_dmk_vec();
        std::vector<Complex> old_accepted;
        unsigned long long old_accepted_version = 0;
        if (accepted_view)
        {
            old_accepted = copy_dmr(*accepted_view);
            old_accepted_version = accepted.identity().source_version;
        }
        sewing.cal_Ms_for_operations(representatives, cell, layout, 2, mapping.permitted_operations);
        EXPECT_EQ(sewing.get_sewing_generation(), initial_generation);
        EXPECT_EQ(sewing.get_Ms(), initial_matrices);
        ModuleRT::UnitaryStateIdentity identity;
        identity.layer = ModuleRT::UnitaryStateLayer::Trial;
        identity.electronic_step = step;
        identity.scf_iteration = 1;
        identity.source_version = 100 + frame;
        identity.sewing_generation = initial_generation;
        identity.time = 0.02 * step;
        identity.a_ha = {0, a_y, 0};
        const ModuleBase::Vector3<int> zero(0, 0, 0);
        const Complex current_phase = std::polar(1.0, a_y);
        const std::map<ModuleBase::Vector3<int>, Complex> phase = {{zero, 1}, {r1, current_phase}};
        const std::vector<std::vector<Complex>> no_coefficients;
        const auto trial_state = ModuleRT::restore_static_unitary_state(sewing, representatives,
            mapping, weights, no_coefficients, imported.get_dmk_vec(), identity, layout, coefficient_layout);
        verify_restored_members(trial_state, representative_snapshot);
        const auto& trial_view = trial.refresh(trial_state, layout, *shape, phase);
        if (frame == 0) { trial_allocation = trial.allocation_generation(); }
        EXPECT_EQ(trial.allocation_generation(), trial_allocation);
        EXPECT_EQ(trial.identity().source_version, identity.source_version);
        EXPECT_EQ(trial.identity().electronic_step, step);
        EXPECT_EQ(trial.identity().layer, identity.layer);
        EXPECT_EQ(trial.identity().sewing_generation, identity.sewing_generation);
        EXPECT_EQ(trial.identity().scf_iteration, identity.scf_iteration);
        EXPECT_DOUBLE_EQ(trial.identity().time, identity.time);
        EXPECT_DOUBLE_EQ(trial.identity().a_ha.y, a_y);
        verify_dmr(trial_view, layout, dense, factor, r1, a_y);
        if (accepted_view)
        {
            EXPECT_EQ(copy_dmr(*accepted_view), old_accepted);
            EXPECT_EQ(accepted.identity().source_version, old_accepted_version);
            EXPECT_EQ(accepted.allocation_generation(), accepted_allocation);
        }
        imported.import_dmr_values(trial_view, layout);
        EXPECT_EQ(imported.get_dmk_vec(), representative_snapshot);
        verify_dmr(imported, layout, dense, factor, r1, a_y);
        const auto trial_values = copy_dmr(trial_view);
        identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
        identity.source_version = 200 + frame;
        const auto accepted_state = ModuleRT::restore_static_unitary_state(sewing, representatives,
            mapping, weights, representative_coefficients, imported.get_dmk_vec(), identity, layout, coefficient_layout);
        verify_restored_members(accepted_state, representative_snapshot);
        accepted_view = &accepted.refresh(accepted_state, layout, *shape, phase);
        if (frame == 0) { accepted_allocation = accepted.allocation_generation(); }
        EXPECT_EQ(accepted.allocation_generation(), accepted_allocation);
        EXPECT_EQ(accepted.identity().source_version, identity.source_version);
        EXPECT_EQ(accepted.identity().electronic_step, step);
        EXPECT_EQ(accepted.identity().layer, identity.layer);
        EXPECT_EQ(accepted.identity().sewing_generation, identity.sewing_generation);
        EXPECT_EQ(accepted.identity().scf_iteration, identity.scf_iteration);
        EXPECT_DOUBLE_EQ(accepted.identity().time, identity.time);
        EXPECT_DOUBLE_EQ(accepted.identity().a_ha.y, a_y);
        EXPECT_EQ(copy_dmr(trial_view), trial_values);
        EXPECT_EQ(trial.identity().source_version, static_cast<unsigned long long>(100 + frame));
        imported.import_dmr_values(*accepted_view, layout);
        EXPECT_EQ(imported.get_dmk_vec(), representative_snapshot);
        verify_dmr(*accepted_view, layout, dense, factor, r1, a_y);
        verify_dmr(imported, layout, dense, factor, r1, a_y);

        if (step == 17)
        {
            const auto accepted_before_shape_change = copy_dmr(*accepted_view);
            const ModuleBase::Vector3<int> r2(4, 2, 0);
            auto different_ijr = make_shape(layout, r2);
            EXPECT_EQ(different_ijr->get_nnr(), shape->get_nnr());
            EXPECT_NE(different_ijr->get_ijr_info(), shape->get_ijr_info());
            const Complex changed_phase = std::polar(1.0, 2.0 * a_y);
            const std::map<ModuleBase::Vector3<int>, Complex> other_phase = {{zero, 1}, {r2, changed_phase}};
            const auto& changed_trial = trial.refresh(trial_state, layout, *different_ijr, other_phase);
            EXPECT_EQ(trial.allocation_generation(), trial_allocation + 1);
            verify_dmr(changed_trial, layout, dense, factor, r2, a_y);
            EXPECT_EQ(copy_dmr(*accepted_view), accepted_before_shape_change);
            EXPECT_EQ(accepted.allocation_generation(), accepted_allocation);
            const auto& changed_accepted = accepted.refresh(accepted_state, layout, *different_ijr, other_phase);
            EXPECT_EQ(accepted.allocation_generation(), accepted_allocation + 1);
            verify_dmr(changed_accepted, layout, dense, factor, r2, a_y);
            imported.init_dmr(*different_ijr);
            imported.import_dmr_values(changed_accepted, layout);
            EXPECT_EQ(imported.get_dmk_vec(), representative_snapshot);
            verify_dmr(imported, layout, dense, factor, r2, a_y);
            sewing.cal_Ms_for_operations(representatives, cell, layout, 2, mapping.permitted_operations);
            EXPECT_EQ(sewing.get_sewing_generation(), initial_generation);
            EXPECT_EQ(sewing.get_Ms(), initial_matrices);

            // Component-level reset/recovery after the cross-block assertions.
            // No solver initialization or MD runner is simulated here.
            const auto trial_before_reset = trial.allocation_generation();
            const auto accepted_before_reset = accepted.allocation_generation();
            trial.invalidate();
            accepted.invalidate();
            accepted_view = nullptr; // Old workspace views are now invalid.
            EXPECT_THROW(trial.identity(), std::logic_error);
            EXPECT_THROW(accepted.identity(), std::logic_error);
            sewing.invalidate_unitary_sewing_cache();
            EXPECT_TRUE(sewing.get_Ms().empty());
            sewing.cal_Ms_for_operations(representatives, cell, layout, 2, mapping.permitted_operations);
            EXPECT_EQ(sewing.get_sewing_generation(), initial_generation + 2);
            EXPECT_EQ(sewing.get_Ms(), initial_matrices);
            EXPECT_THROW(ModuleRT::restore_static_unitary_state(sewing, representatives,
                mapping, weights, representative_coefficients, imported.get_dmk_vec(),
                identity, layout, coefficient_layout), std::invalid_argument);
            identity.sewing_generation = sewing.get_sewing_generation();
            identity.source_version = 300;
            identity.layer = ModuleRT::UnitaryStateLayer::Trial;
            const auto recovered_trial_state = ModuleRT::restore_static_unitary_state(sewing,
                representatives, mapping, weights, no_coefficients, imported.get_dmk_vec(),
                identity, layout, coefficient_layout);
            verify_restored_members(recovered_trial_state, representative_snapshot);
            const auto& recovered_trial = trial.refresh(recovered_trial_state, layout, *different_ijr, other_phase);
            EXPECT_EQ(trial.allocation_generation(), trial_before_reset + 1);
            EXPECT_EQ(trial.identity().source_version, 300U);
            EXPECT_EQ(trial.identity().sewing_generation, sewing.get_sewing_generation());
            verify_dmr(recovered_trial, layout, dense, factor, r2, a_y);
            identity.source_version = 400;
            identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
            const auto recovered_accepted_state = ModuleRT::restore_static_unitary_state(sewing,
                representatives, mapping, weights, representative_coefficients, imported.get_dmk_vec(),
                identity, layout, coefficient_layout);
            verify_restored_members(recovered_accepted_state, representative_snapshot);
            const auto& recovered_accepted = accepted.refresh(recovered_accepted_state, layout, *different_ijr, other_phase);
            EXPECT_EQ(accepted.allocation_generation(), accepted_before_reset + 1);
            EXPECT_EQ(accepted.identity().source_version, 400U);
            EXPECT_EQ(accepted.identity().sewing_generation, sewing.get_sewing_generation());
            verify_dmr(recovered_accepted, layout, dense, factor, r2, a_y);
            imported.import_dmr_values(recovered_accepted, layout);
            EXPECT_EQ(imported.get_dmk_vec(), representative_snapshot);
            verify_dmr(imported, layout, dense, factor, r2, a_y);
        }
    }
}
