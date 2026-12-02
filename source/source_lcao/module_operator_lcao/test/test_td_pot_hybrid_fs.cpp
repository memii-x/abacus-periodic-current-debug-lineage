#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_cell/module_neighbor/sltk_atom_arrange.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_base/parallel_global.h"
#include <gtest/gtest.h>
#include <complex>
#include <fstream>

namespace
{
using Complex = std::complex<double>;

TEST(TdPotHybridForce, SpinorFixedCoefficientsCentralDifference)
{
    UnitCell cell;
    cell.ntype = 1;
    cell.nat = 2;
    cell.lat0 = 40.0;
    cell.omega = 64000.0;
    cell.latvec = ModuleBase::Matrix3(1,0,0,0,1,0,0,0,1);
    cell.a1 = {1,0,0};
    cell.a2 = {0,1,0};
    cell.a3 = {0,0,1};
    cell.atoms = new Atom[1];
    cell.set_atom_flag = true;
    Atom& atom = cell.atoms[0];
    atom.label = "Si";
    atom.type = 0;
    atom.na = 2;
    atom.nwl = 0;
    atom.l_nchi = {2};
    atom.nw = 2;
    atom.tau = {{0.1,0.12,0.13}, {0.18,0.16,0.19}};
    atom.taud = atom.tau;
    atom.set_index();
    cell.st.iat2it = new int[2]{0,0};
    cell.st.iat2ia = new int[2]{0,1};
    cell.itia2iat.create(1,2);
    cell.itia2iat(0,0) = 0;
    cell.itia2iat(0,1) = 1;
    cell.set_iat2iwt(2);
    Parallel_Orbitals layout;
    layout.set_serial(8,8);
    layout.set_atomic_trace(cell.get_iat2iwt(),2,8);
    LCAO_Orbitals orbitals;
    std::ofstream log("test_td_pot_hybrid_fs.log");
    const std::string orbital_files[1] = {"Si_gga_8au_100Ry_2s2p1d.orb"};
    orbitals.init(log,1,HYBRID_TEST_ORBITAL_DIR,orbital_files,"",2,100.0,0.013,0.01,30.0,false,0,false,false,0);
    const int old_style = elecstate::H_TDDFT_pw::stype;
    elecstate::H_TDDFT_pw::stype = 0;
    TD_info info(&cell,layout,orbitals,0);
    TD_info* old_info = TD_info::td_vel_op;
    TD_info::td_vel_op = &info;
    info.r_calculator.init(cell,layout,orbitals,true,8);
    Grid_Driver grid(0,0);
    atom_arrange::search(true,log,grid,cell,16.01,0);
    AdjacentAtomInfo neighbors;
    grid.Find_atom(cell,0,0,&neighbors);
    ASSERT_EQ(neighbors.adj_num,1);
    K_Vectors points;
    points.kvec_d = {{0,0,0}};
    hamilt::HContainer<Complex> density(&layout);
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            hamilt::AtomPair<Complex> pair(i,j,0,0,0,&layout);
            density.insert_pair(pair);
        }
    }
    density.allocate(nullptr,true);
    const Complex c[8] = {0.31,Complex(0.2,0.11),-0.17,Complex(0.13,-0.09),
                          0.23,Complex(-0.12,0.16),0.19,Complex(0.07,0.14)};
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            Complex* block = density.find_matrix(i,j,0,0,0)->get_pointer();
            for (int row = 0; row < 4; ++row)
            {
                for (int col = 0; col < 4; ++col)
                {
                    block[row*4+col] = std::conj(c[i*4+row])*c[j*4+col];
                }
            }
        }
    }
    const auto old_field = elecstate::H_TDDFT_pw::efield_ha;
    const ModuleBase::Vector3<double> field(0.08,-0.05,0.03);
    elecstate::H_TDDFT_pw::efield_ha = field * 0.5;
    hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<Complex,Complex>> op(
        nullptr,&points,nullptr,nullptr,orbitals,&cell,orbitals.cutoffs(),&grid,nullptr);
    ModuleBase::matrix force(2,3);
    op.cal_force_stress(true,&density,force);
    // Differentiate the actual position integrals at fixed AO coefficients.
    // This is the dipole contribution, not the total normalized-state force.
    const auto energy = [&]() {
        double value = 0.0;
        for (int i = 0; i < 2; ++i)
        {
            for (int j = 0; j < 2; ++j)
            {
                const Complex* block = density.find_matrix(i,j,0,0,0)->get_pointer();
                for (int mu = 0; mu < 2; ++mu)
                {
                    for (int nu = 0; nu < 2; ++nu)
                    {
                        const auto r1 = atom.tau[i] * cell.lat0;
                        const auto r2 = atom.tau[j] * cell.lat0;
                        const auto integral = info.r_calculator.get_psi_r_psi(r1,0,0,0,mu,r2,0,0,0,nu);
                        const double trace = (block[2*mu*4+2*nu]+block[(2*mu+1)*4+2*nu+1]).real();
                        value += trace * (field * integral);
                    }
                }
            }
        }
        return value;
    };
    for (const double step : {0.002,0.001})
    {
        for (int i = 0; i < 2; ++i)
        {
            for (int dir = 0; dir < 3; ++dir)
            {
                const double center = atom.tau[i][dir];
                atom.tau[i][dir] = center + step/cell.lat0;
                const double plus = energy();
                atom.tau[i][dir] = center - step/cell.lat0;
                const double minus = energy();
                atom.tau[i][dir] = center;
                const double difference = -(plus-minus)/(2.0*step);
                EXPECT_NEAR(force(i,dir),difference,2e-6) << "atom=" << i << " dir=" << dir << " h=" << step;
            }
        }
    }
    // The scalar operator must give the same force for the spin charge trace.
    cell.set_iat2iwt(1);
    Parallel_Orbitals scalar_layout;
    scalar_layout.set_serial(4,4);
    scalar_layout.set_atomic_trace(cell.get_iat2iwt(),2,4);
    hamilt::HContainer<double> scalar_density(&scalar_layout);
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            hamilt::AtomPair<double> pair(i,j,0,0,0,&scalar_layout);
            scalar_density.insert_pair(pair);
        }
    }
    scalar_density.allocate(nullptr,true);
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            const Complex* full = density.find_matrix(i,j,0,0,0)->get_pointer();
            double* scalar = scalar_density.find_matrix(i,j,0,0,0)->get_pointer();
            for (int mu = 0; mu < 2; ++mu)
            {
                for (int nu = 0; nu < 2; ++nu)
                {
                    scalar[mu*2+nu] = (full[2*mu*4+2*nu]+full[(2*mu+1)*4+2*nu+1]).real();
                }
            }
        }
    }
    hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<Complex,double>> scalar_op(
        nullptr,&points,nullptr,nullptr,orbitals,&cell,orbitals.cutoffs(),&grid,nullptr);
    ModuleBase::matrix scalar_force(2,3);
    scalar_op.cal_force_stress(true,&scalar_density,scalar_force);
    for (int i = 0; i < 2; ++i)
    {
        for (int dir = 0; dir < 3; ++dir)
        {
            EXPECT_NEAR(scalar_force(i,dir),force(i,dir),1e-14);
        }
    }
    cell.set_iat2iwt(2);
    // Spin coherences cannot enter a spin-independent dipole force.
    for (int p = 0; p < density.size_atom_pairs(); ++p)
    {
        Complex* block = density.get_atom_pair(p).get_pointer(0);
        for (int row = 0; row < 4; ++row)
        {
            for (int col = 0; col < 4; ++col)
            {
                if (row%2 != col%2) { block[row*4+col] *= Complex(7.0,3.0); }
            }
        }
    }
    ModuleBase::matrix coherent(2,3);
    op.cal_force_stress(true,&density,coherent);
    elecstate::H_TDDFT_pw::efield_ha = {0,0,0};
    ModuleBase::matrix zero(2,3);
    op.cal_force_stress(true,&density,zero);
    for (int i = 0; i < 2; ++i)
    {
        for (int dir = 0; dir < 3; ++dir)
        {
            EXPECT_DOUBLE_EQ(coherent(i,dir),force(i,dir));
            EXPECT_DOUBLE_EQ(zero(i,dir),0.0);
        }
    }
    TD_info::td_vel_op = old_info;
    elecstate::H_TDDFT_pw::efield_ha = old_field;
    elecstate::H_TDDFT_pw::stype = old_style;
}
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int processes = 1;
    int threads = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc,argv,processes,threads,rank);
    POOL_WORLD = MPI_COMM_WORLD;
    KP_WORLD = MPI_COMM_WORLD;
    INT_BGROUP = MPI_COMM_WORLD;
    BP_WORLD = MPI_COMM_WORLD;
    GRID_WORLD = MPI_COMM_WORLD;
    DIAG_WORLD = MPI_COMM_WORLD;
#endif
    testing::InitGoogleTest(&argc,argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
