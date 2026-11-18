#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/matrix3.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_common.h"
#include "source_basis/module_ao/orb_atomic.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_gint/gint.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_lcao/module_rt/output_density_h_probe.h"
#include "source_lcao/module_rt/shg_compensation_runtime.h"
#include "source_lcao/module_rt/evolve_psi.h"
#include "source_lcao/module_rt/candidate_density_hr_snapshot.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_lcao/module_rt/all_k_candidate_density.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_psi/psi.h"
#include "source_lcao/module_rt/all_k_candidate_density_jet.h"
#include "source_estate/module_pot/density_potential_response.h"
#include "source_lcao/module_rt/all_k_candidate_phase_density_jet.h"
#include "source_lcao/module_rt/all_k_candidate_dmk.h"
#include "source_lcao/module_rt/all_k_candidate_stage.h"
#include "source_lcao/module_rt/interaction_picture_step.h"
#include "source_lcao/module_rt/frozen_pt_model.h"
#include "source_lcao/module_rt/candidate_bs_generator.h"
#include "source_lcao/module_rt/all_k_pt_midpoint.h"
#include "source_lcao/module_rt/pt_compensation_runtime.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/setup_deepks.h"
#include "source_lcao/setup_exx.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_basis/module_nao/two_center_bundle.h"
#include "source_basis/module_nao/radial_collection.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_base/ylm.h"
#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_estate/module_charge/chg_tools.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unistd.h>
#include <utility>
#include <vector>

namespace
{
using Translation = ModuleBase::Vector3<int>;
constexpr int mesh = 8;
constexpr int big_mesh = 2;
constexpr int orbitals = 2;
constexpr double length = 4.0;
constexpr double cutoff = 3.0;

int translation_slot(const Translation& r)
{
    return (r.x + 1) * 9 + (r.y + 1) * 3 + r.z + 1;
}

std::vector<Translation> translations()
{
    std::vector<Translation> result;
    for (int x = -1; x <= 1; ++x)
    {
        for (int y = -1; y <= 1; ++y)
        {
            for (int z = -1; z <= 1; ++z)
            {
                // 4*sqrt(2) < 2*rcut < 4*sqrt(3): 19 nonempty R blocks.
                if (x * x + y * y + z * z <= 2)
                {
                    result.emplace_back(x, y, z);
                }
            }
        }
    }
    return result;
}

double potential(const int x, const int y, const int z, const bool output)
{
    const double angle = ModuleBase::TWO_PI / mesh;
    double value = 0.4 + 0.1 * std::sin(angle * x) + 0.2 * std::cos(angle * z);
    if (output)
    {
        value += 0.07 + 0.03 * std::cos(angle * (y + z));
    }
    return value;
}

double norm(const std::vector<double>& values)
{
    double squared = 0.0;
    for (const double value : values) { squared += value * value; }
    return std::sqrt(squared);
}

// This fixture's usual MPI main deliberately leaves POOL_WORLD null. The new
// real density backend needs an explicit complete pool, scoped to these tests.
struct BridgePoolScope
{
    MPI_Comm saved = POOL_WORLD;
    BridgePoolScope() { POOL_WORLD = MPI_COMM_WORLD; }
    ~BridgePoolScope() { POOL_WORLD = saved; }
};

struct BridgeCharges
{
    BridgePoolScope pool;
    ModulePW::PW_Basis pw;
    Charge reference;
    Charge candidate;

    BridgeCharges(UnitCell& cell, const int size, const int rank) : pw("cpu", "double")
    {
        pw.initmpi(size, rank, POOL_WORLD);
        pw.initgrids(cell.lat0, cell.latvec, mesh, mesh, mesh);
        pw.initparameters(false, 20.0, 1, false);
        pw.setuptransform();
        pw.collect_local_pw();
        pw.collect_uniqgg();
        cell.tpiba = pw.tpiba;
        cell.tpiba2 = pw.tpiba2;
        reference.set_rhopw(&pw);
        candidate.set_rhopw(&pw);
        reference.allocate(1, true, false, 0);
        candidate.allocate(1, true, false, 0);
        for (int ir = 0; ir < pw.nrxx; ++ir)
        {
            const double x = ModuleBase::TWO_PI * (ir / (pw.ny * pw.nplane)) / pw.nx;
            const double y = ModuleBase::TWO_PI * ((ir / pw.nplane) % pw.ny) / pw.ny;
            const double z = ModuleBase::TWO_PI * (ir % pw.nplane + pw.startz_current) / pw.nz;
            reference.rho[0][ir] = 0.0008 + 0.00017 * std::cos(x) + 0.00011 * std::sin(y);
            candidate.rho[0][ir] = 0.83 * reference.rho[0][ir] + 0.00003 * std::cos(z);
            reference.rho_core[ir] = candidate.rho_core[ir] = 0.0019 + 0.00013 * std::cos(z);
            reference.rho_save[0][ir] = 7.0 + ir;
            candidate.rho_save[0][ir] = 9.0 + ir;
            reference.kin_r[0][ir] = candidate.kin_r[0][ir] = 11.0 + ir;
            reference.kin_r_save[0][ir] = candidate.kin_r_save[0][ir] = 13.0 + ir;
        }
        for (int ig = 0; ig < pw.npw; ++ig)
        {
            reference.rhog[0][ig] = candidate.rhog[0][ig] = std::complex<double>(17.0 + ig, -19.0);
            reference.rhog_save[0][ig] = candidate.rhog_save[0][ig] = std::complex<double>(23.0 + ig, -29.0);
            reference.rhog_core[ig] = candidate.rhog_core[ig] = std::complex<double>(31.0 + ig, -37.0);
        }
    }
};

// Include the pointer-bearing reciprocal caches that builtin PBE gradcorr
// modifies if a caller incorrectly passes active Charge directly to v_xc.
struct BridgeChargeCopy
{
    std::vector<double> real;
    std::vector<std::complex<double>> reciprocal;
    double* rho_pointer;
    double* core_pointer;

    explicit BridgeChargeCopy(const Charge& charge)
    {
        rho_pointer = charge.rho[0];
        core_pointer = charge.rho_core;
        for (int ir = 0; ir < charge.nrxx; ++ir)
        {
            real.insert(real.end(), {charge.rho[0][ir], charge.rho_save[0][ir], charge.rho_core[ir],
                                    charge.kin_r[0][ir], charge.kin_r_save[0][ir]});
        }
        for (int ig = 0; ig < charge.ngmc; ++ig)
        {
            reciprocal.insert(reciprocal.end(), {charge.rhog[0][ig], charge.rhog_save[0][ig], charge.rhog_core[ig]});
        }
    }

    void expect_unchanged(const Charge& charge) const
    {
        const BridgeChargeCopy after(charge);
        EXPECT_EQ(rho_pointer, after.rho_pointer);
        EXPECT_EQ(core_pointer, after.core_pointer);
        EXPECT_EQ(real, after.real);
        EXPECT_EQ(reciprocal, after.reciprocal);
    }
};

std::complex<double> candidate_coefficient(const int k, const int band, const int orbital)
{
    return std::complex<double>(0.7 + 0.17 * k + 0.11 * band + 0.09 * orbital,
                                0.2 * orbital - 0.13 * band + 0.07 * k);
}

std::vector<ModuleBase::Vector3<double>> candidate_kpoints()
{
    return {ModuleBase::Vector3<double>(0.13, 0.07, 0.0), ModuleBase::Vector3<double>(-0.21, 0.11, 0.0)};
}

ModuleBase::matrix candidate_weights()
{
    ModuleBase::matrix weights(2, orbitals);
    weights(0, 0) = 0.23 * 1.3;
    weights(0, 1) = 0.23 * 0.4;
    weights(1, 0) = 0.77 * 0.8;
    weights(1, 1) = 0.77 * 0.2;
    return weights; // Complete wg, not separate wk to be multiplied later.
}

std::vector<std::vector<std::complex<double>>> candidate_blocks(const Parallel_Orbitals& layout)
{
    std::vector<std::vector<std::complex<double>>> blocks(2,
        std::vector<std::complex<double>>(layout.nrow * layout.ncol_bands));
    for (int k = 0; k < 2; ++k)
    {
        for (int band = 0; band < orbitals; ++band)
        {
            const int local_band = layout.global2local_col(band);
            if (local_band < 0) { continue; }
            for (int row = 0; row < layout.nrow; ++row)
            {
                blocks[k][local_band * layout.nrow + row] = candidate_coefficient(k, band, layout.local2global_row(row));
            }
        }
    }
    return blocks;
}

using DenseCandidateBlocks = std::vector<std::vector<std::complex<double>>>;
using DenseCandidateJet = std::array<DenseCandidateBlocks, 3>;

DenseCandidateJet dense_candidate_jet()
{
    DenseCandidateJet result;
    for (auto& order : result) { order.assign(2, std::vector<std::complex<double>>(orbitals * orbitals)); }
    for (int k = 0; k < 2; ++k)
    {
        for (int band = 0; band < orbitals; ++band)
        {
            for (int orbital = 0; orbital < orbitals; ++orbital)
            {
                const int i = band * orbitals + orbital;
                result[0][k][i] = candidate_coefficient(k, band, orbital);
                result[1][k][i] = std::complex<double>(-0.13 + 0.07*k + 0.05*band - 0.03*orbital,
                                                       0.09 + 0.02*k - 0.06*band + 0.04*orbital);
                result[2][k][i] = std::complex<double>(0.08 - 0.06*k + 0.03*band + 0.02*orbital,
                                                      -0.12 + 0.04*k + 0.07*band - 0.05*orbital);
            }
        }
    }
    return result;
}

DenseCandidateBlocks distribute_candidate(const DenseCandidateBlocks& dense, const Parallel_Orbitals& layout)
{
    DenseCandidateBlocks result(dense.size(), std::vector<std::complex<double>>(layout.nrow * layout.ncol_bands));
    for (std::size_t k = 0; k < dense.size(); ++k)
    {
        for (int band = 0; band < orbitals; ++band)
        {
            const int local_band = layout.global2local_col(band);
            if (local_band < 0) { continue; }
            for (int row = 0; row < layout.nrow; ++row)
            {
                const int global_row = layout.local2global_row(row);
                result[k][local_band * layout.nrow + row] = dense[k][band * orbitals + global_row];
            }
        }
    }
    return result;
}

class ProbeDirectory
{
  public:
    explicit ProbeDirectory(const bool writer) : writer_(writer)
    {
        char pattern[] = "/tmp/abacus-output-h-probe-XXXXXX";
        const char* created = mkdtemp(pattern);
        if (created != nullptr) { directory_ = created; }
        int failed = created == nullptr;
        Parallel_Reduce::reduce_all(failed);
        if (failed)
        {
            if (!directory_.empty()) { rmdir(directory_.c_str()); }
            throw std::runtime_error("Cannot create output-H probe test directory");
        }
    }

    ~ProbeDirectory()
    {
        // Each rank owns a fresh directory. Only the writer creates this one
        // named file; no recursive cleanup or shared working-directory files.
        if (writer_)
        {
            const std::string file = directory_ + "/td_output_h_closure.tsv";
            EXPECT_EQ(std::remove(file.c_str()), 0);
        }
        EXPECT_EQ(rmdir(directory_.c_str()), 0);
    }

    std::string output_path() const { return directory_ + "/"; }

  private:
    std::string directory_;
    bool writer_;
};

struct ProbeRow
{
    int step = -1;
    int iteration = -1;
    double difference = -1.0;
    double reference = -1.0;
    double residual = -1.0;
};

struct ProbeFile
{
    int headers = 0;
    std::vector<ProbeRow> rows;
};

ProbeFile read_probe_file(const std::string& directory)
{
    const std::string filename = directory + "td_output_h_closure.tsv";
    std::ifstream input(filename);
    EXPECT_TRUE(input.good());
    ProbeFile result;
    std::string line;
    while (std::getline(input, line))
    {
        EXPECT_EQ(line.find("# unsupported:"), std::string::npos);
        if (line.empty() || line[0] == '#') { continue; }
        if (line.compare(0, 5, "step\t") == 0)
        {
            EXPECT_EQ(line, "step\titer\tdelta_hr_fro_ry\ttrial_hr_fro_ry\tnormalized_residual");
            ++result.headers;
            continue;
        }
        std::istringstream fields(line);
        ProbeRow row;
        const bool parsed = static_cast<bool>(fields >> row.step >> row.iteration >> row.difference
            >> row.reference >> row.residual);
        EXPECT_TRUE(parsed);
        std::string extra;
        EXPECT_FALSE(static_cast<bool>(fields >> extra));
        if (parsed) { result.rows.push_back(row); }
    }
    return result;
}

ModuleBase::matrix potential_matrix(const std::vector<double>& values)
{
    const int points = static_cast<int>(values.size());
    ModuleBase::matrix result(1, points, false);
    for (int i = 0; i < points; ++i) { result.c[i] = values[i]; }
    return result;
}

void expect_probe_rows(const std::string& directory, const std::vector<int>& steps,
                       const std::vector<int>& iterations, const double difference, const double reference)
{
    const auto file = read_probe_file(directory);
    EXPECT_EQ(file.headers, 1);
    ASSERT_EQ(file.rows.size(), steps.size());
    ASSERT_EQ(file.rows.size(), iterations.size());
    const double denominator = std::max(1.0, reference);
    const double residual = difference / denominator;
    const double tolerance = 5e-11 * denominator;
    for (std::size_t i = 0; i < file.rows.size(); ++i)
    {
        EXPECT_EQ(file.rows[i].step, steps[i]);
        EXPECT_EQ(file.rows[i].iteration, iterations[i]);
        EXPECT_NEAR(file.rows[i].difference, difference, tolerance);
        EXPECT_NEAR(file.rows[i].reference, reference, tolerance);
        EXPECT_NEAR(file.rows[i].residual, residual, tolerance);
    }
}

struct SyntheticStageData
{
    explicit SyntheticStageData(const module_rt::CandidateDensityPolicy policy) : reference(policy) {}
    std::unique_ptr<BridgeCharges> charges;
    elecstate::InputDensityPotentialSnapshot source;
    std::unique_ptr<hamilt::HContainer<double>> overlap;
    std::unique_ptr<hamilt::HContainer<double>> hamiltonian;
    std::array<std::unique_ptr<hamilt::HContainer<double>>,3> connection;
    hamilt::ShgFieldCacheSnapshot cache;
    module_rt::FrozenAllKCandidateReference reference;
    std::vector<std::vector<std::complex<double>>> q;
};

// The provider reads this OWNED snapshot, not the original capture argument.
// Public Charge/matrix observers are shallow const, so check their values too.
struct StageSourceCopy
{
    std::vector<double> real;
    std::vector<std::complex<double>> reciprocal;
    std::vector<const void*> pointers;
    std::vector<int> dimensions;
    hamilt::ShgFieldCacheSnapshot cache;

    explicit StageSourceCopy(const SyntheticStageData& data) : cache(data.cache)
    {
        const auto& c=data.source.reference_charge();
        dimensions={c.nrxx,c.ngmc};
        pointers={c.rho,c.rho[0],c.rho_save,c.rhog,c.rhog_save,c.rho_core,c.rhog_core,
                  c.kin_r,c.kin_r_save,c.rhopw,c.pgrid};
        for(int ir=0;ir<c.nrxx;++ir)
        {
            real.push_back(c.rho[0][ir]); real.push_back(c.rho_core[ir]);
            if(c.rho_save) { real.push_back(c.rho_save[0][ir]); }
            if(c.kin_r) { real.push_back(c.kin_r[0][ir]); }
            if(c.kin_r_save) { real.push_back(c.kin_r_save[0][ir]); }
        }
        for(int ig=0;ig<c.ngmc;++ig)
        {
            reciprocal.push_back(c.rhog[0][ig]); reciprocal.push_back(c.rhog_core[ig]);
            if(c.rhog_save) { reciprocal.push_back(c.rhog_save[0][ig]); }
        }
        const auto& h=data.source.rebuilt_hxc();
        const ModuleBase::matrix* matrices[]={&data.source.effective_potential_ry(),
            &data.source.fixed_potential_ry(),&h.hartree_ry,&h.xc_ry,&h.hxc_ry};
        for(const auto* matrix:matrices)
        {
            dimensions.push_back(matrix->nr); dimensions.push_back(matrix->nc);
            pointers.push_back(matrix->c);
            real.insert(real.end(),matrix->c,matrix->c+matrix->nr*matrix->nc);
        }
        real.insert(real.end(),{h.hartree_energy_ry,h.xc_energy_ry,h.xc_potential_integral_ry,
                               h.valence_electron_count,data.source.normalized_hxc_residual()});
    }

    void expect_unchanged(const SyntheticStageData& data) const
    {
        const StageSourceCopy after(data);
        EXPECT_EQ(real,after.real); EXPECT_EQ(reciprocal,after.reciprocal);
        EXPECT_EQ(pointers,after.pointers); EXPECT_EQ(dimensions,after.dimensions);
        EXPECT_EQ(cache.available,data.cache.available); EXPECT_EQ(cache.generation,data.cache.generation);
        EXPECT_EQ(cache.cache_owner,data.cache.cache_owner);
        EXPECT_EQ(cache.assembled_hr_owner,data.cache.assembled_hr_owner);
        for(int j=0;j<3;++j) { EXPECT_EQ(cache.electric_field_ha[j],data.cache.electric_field_ha[j]); }
    }
};

// Restore publication only; all numerical tables and operators below are real.
struct RuntimeFieldPublication
{
    TD_info* info=TD_info::td_vel_op;
    ModuleBase::Vector3<double> field=elecstate::H_TDDFT_pw::efield_ha;
    ModuleBase::Vector3<double> a=TD_info::A_prop_ha;
    int gauge=elecstate::H_TDDFT_pw::stype;
    int current=TD_info::out_current;
    int shift=TD_info::estep_shift;
    bool evolve=TD_info::evolve_once;
    RuntimeFieldPublication() { elecstate::H_TDDFT_pw::stype=0; TD_info::out_current=0; }
    ~RuntimeFieldPublication()
    {
        TD_info::td_vel_op=info; elecstate::H_TDDFT_pw::efield_ha=field; TD_info::A_prop_ha=a;
        elecstate::H_TDDFT_pw::stype=gauge; TD_info::out_current=current;
        TD_info::estep_shift=shift; TD_info::evolve_once=evolve;
    }
};
struct RealPtProducer
{
    RuntimeFieldPublication publication;
    std::unique_ptr<BridgeCharges> charges;
    Input_para input;
    TwoCenterBundle bundle;
    LCAO_Orbitals orbitals;
    K_Vectors points;
    std::shared_ptr<elecstate::TDFieldManager> fields;
    Structure_Factor structure;
    ModuleBase::matrix vloc;
    double etxc=0;
    double vtxc=0;
    std::unique_ptr<elecstate::Potential> potential;
    std::unique_ptr<TD_info> info;
    Setup_DeePKS<std::complex<double>> deepks;
    Exx_NAO<std::complex<double>> exx;
    Exx_Info exx_info;
    std::unique_ptr<ModuleGint::GintInfo> grid;
    std::unique_ptr<hamilt::HamiltLCAO<std::complex<double>,double>> hamiltonian;
    std::unique_ptr<module_rt::PtCompensationRuntime> runtime;
    std::unique_ptr<psi::Psi<std::complex<double>>> psi;
    ModuleBase::matrix weights;
    ModuleBase::matrix energies;
    Charge* input_charge=nullptr;
    Charge* output_charge=nullptr;
    ~RealPtProducer()
    {
        runtime.reset(); hamiltonian.reset(); info.reset(); potential.reset();
        ModuleGint::Gint::set_gint_info(nullptr); grid.reset();
    }
};

std::vector<std::complex<double>> stage_test_product(
    const int rows,const int inner,const int columns,
    const std::vector<std::complex<double>>& left,const std::vector<std::complex<double>>& right)
{
    std::vector<std::complex<double>> result(static_cast<std::size_t>(rows)*columns,0.0);
    for (int col=0;col<columns;++col) for (int row=0;row<rows;++row) for (int i=0;i<inner;++i)
        { result[row+rows*col]+=left[row+rows*i]*right[i+inner*col]; }
    return result;
}

template<int BasisSize>
class GintVlFixture : public ::testing::Test
{
  protected:
    void check_interaction_orbital_interval(bool coupled);
    static constexpr int orbitals = BasisSize;
    void SetUp() override
    {
        Cblacs_pinfo(&rank_, &size_);
        ASSERT_GE(size_, 1);
        ASSERT_LE(size_, 2);
        Cblacs_get(-1, 0, &context_);
        char order[] = "R";
        Cblacs_gridinit(&context_, order, 1, size_);
        layout_.set(orbitals, orbitals, 1, context_);

        cell_.ntype = 1;
        cell_.nat = 1;
        cell_.lat0 = length;
        cell_.latvec.Identity();
        cell_.a1.set(1.0, 0.0, 0.0);
        cell_.a2.set(0.0, 1.0, 0.0);
        cell_.a3.set(0.0, 0.0, 1.0);
        cell_.omega = length * length * length;
        cell_.GT = cell_.latvec.Inverse();
        cell_.G = cell_.GT.Transpose();
        cell_.GGT = cell_.G * cell_.GT;
        cell_.invGGT = cell_.GGT.Inverse();
        cell_.atoms = new Atom[1];
        cell_.set_atom_flag = true;
        auto& atom = cell_.atoms[0];
        atom.label = "test";
        atom.na = 1;
        atom.nw = orbitals;
        atom.nwl = 0;
        atom.l_nchi = {orbitals};
        atom.Rcut = cutoff;
        atom.taud.emplace_back(0.31, 0.43, 0.57);
        atom.tau = atom.taud;
        atom.set_index();
        cell_.itia2iat.create(1, 1);
        cell_.itia2iat(0, 0) = 0;
        cell_.set_iat2itia();
        cell_.set_iat2iwt(1);
        const int* atom_begin = cell_.get_iat2iwt();
        layout_.set_atomic_trace(atom_begin, cell_.nat, orbitals);

        initialize_orbitals();
        std::ofstream unused_log;
        const double search_radius = (2.0 * cutoff + 0.01) / length;
        neighbors_.init(unused_log, cell_, search_radius, true);
        translations_ = translations();
    }

    void TearDown() override
    {
        ModuleGint::Gint::set_gint_info(nullptr);
        grid_.reset();
        if (context_ >= 0) { Cblacs_gridexit(context_); }
    }

    void initialize_orbitals()
    {
        const int radial_points = 301;
        const double radial_step = cutoff / (radial_points - 1);
        const double uniform_step = 0.01;
        const int reciprocal_points = 101;
        const double reciprocal_step = 0.1;
        std::vector<double> radial(radial_points);
        std::vector<double> spacing(radial_points, radial_step);
        std::vector<double> values(radial_points);
        basis_.chi().resize(orbitals);
        for (int orbital = 0; orbital < orbitals; ++orbital)
        {
            for (int i = 0; i < radial_points; ++i)
            {
                radial[i] = i * radial_step;
                const double u = radial[i] / cutoff;
                const double envelope = 1.0 - u * u;
                values[i] = envelope * envelope * envelope * (1.0 + orbital * 0.3 * u * u);
                if (BasisSize>2) { values[i] += envelope*envelope*envelope*orbital*orbital*.03*u*u*u*u; }
            }
            const Numerical_Orbital_Lm::Psi_Type type = Numerical_Orbital_Lm::Psi_Type::Psi;
            basis_.chi()[orbital].set_orbital_info("test", 0, 0, orbital, radial_points,
                spacing.data(), radial.data(), type, values.data(), reciprocal_points,
                reciprocal_step, uniform_step, false, true, false);
        }
        const int nchi[] = {orbitals};
        basis_.set_orbital_info(0, "test", 0, nchi, orbitals);
    }

    void initialize_grid(const bool empty_rank)
    {
        // Only one complete GintInfo is alive: its constructor also installs
        // BigGrid's geometry context, not only Gint's pointer.
        ModuleGint::Gint::set_gint_info(nullptr);
        grid_.reset();
        local_big_z_ = big_mesh / size_;
        start_big_z_ = rank_ * local_big_z_;
        if (empty_rank)
        {
            local_big_z_ = rank_ == 0 ? big_mesh : 0;
            start_big_z_ = rank_ == 0 ? 0 : big_mesh;
        }
        grid_.reset(new ModuleGint::GintInfo(big_mesh, big_mesh, big_mesh, mesh, mesh, mesh,
            0, 0, start_big_z_, big_mesh, big_mesh, local_big_z_, &basis_, cell_, neighbors_,
            1, false, false, false, 1));
        ModuleGint::Gint::set_gint_info(grid_.get());
        EXPECT_EQ(grid_->get_exec_precision(), ModuleGint::GintPrecision::fp64);
        const int expected_points = mesh * mesh * local_big_z_ * (mesh / big_mesh);
        EXPECT_EQ(grid_->get_local_mgrid_num(), expected_points);
        if (empty_rank && rank_ != 0)
        {
            EXPECT_EQ(grid_->get_bgrids_num(), 0);
            EXPECT_EQ(grid_->get_lgd(), 0);
        }
    }

    Input_para probe_input()
    {
        // Resolve the production functional IDs rather than forging the
        // functional class. These tests integrate prescribed potentials, not
        // a density-to-PBE map or a material time trajectory.
        XC_Functional::set_xc_type("PBE");
        cell_.cell_parameter_updated = false;
        cell_.atoms[0].ncpp.tvanp = false;
        cell_.atoms[0].mbl = {ModuleBase::Vector3<int>(0, 0, 0)};
        Input_para input;
        input.device = "cpu";
        input.precision = "double";
        input.gint_precision = "double";
        input.dft_functional = "PBE";
        input.nspin = 1;
        input.td_stype = 2;
        input.kpar = 1;
        input.bndpar = 1;
        input.mdp.md_type = "nve";
        input.mdp.md_restart = false;
        input.td_h_closure_diagnostics = true;
        return input;
    }

    std::vector<double> local_potential(const bool output) const
    {
        const int local_z = local_big_z_ * (mesh / big_mesh);
        const int start_z = start_big_z_ * (mesh / big_mesh);
        std::vector<double> result;
        for (int x = 0; x < mesh; ++x)
        {
            for (int y = 0; y < mesh; ++y)
            {
                for (int z = 0; z < local_z; ++z)
                {
                    const int global_z = start_z + z;
                    result.push_back(potential(x, y, global_z, output));
                }
            }
        }
        return result;
    }

    std::unique_ptr<hamilt::HContainer<double>> integrate(const std::vector<double>& values)
    {
        std::unique_ptr<hamilt::HContainer<double>> result(new hamilt::HContainer<double>(&layout_));
        for (const auto& r : translations_)
        {
            const hamilt::AtomPair<double> pair(0, 0, r, &layout_);
            result->insert_pair(pair);
        }
        result->allocate(nullptr, true);
        // Zero local grid points do not exempt a rank from matrix transfer.
        const double empty_value = 0.0;
        const double* data = values.empty() ? &empty_value : values.data();
        ModuleGint::cal_gint_vl(data, result.get());
        return result;
    }

    std::vector<double> global_values(const hamilt::HContainer<double>& h) const
    {
        std::vector<double> result(27 * orbitals * orbitals, 0.0);
        for (int p = 0; p < h.size_atom_pairs(); ++p)
        {
            const auto& pair = h.get_atom_pair(p);
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                const auto r = pair.get_R_index(ir);
                const int offset = translation_slot(r) * orbitals * orbitals;
                const auto& matrix = pair.get_HR_values(ir);
                for (int row = 0; row < layout_.nrow; ++row)
                {
                    const int global_row = layout_.local2global_row(row);
                    for (int col = 0; col < layout_.ncol; ++col)
                    {
                        const int global_col = layout_.local2global_col(col);
                        result[offset + global_row * orbitals + global_col] = matrix.get_value(row, col);
                    }
                }
            }
        }
        const int count = static_cast<int>(result.size());
        Parallel_Reduce::reduce_all(result.data(), count);
        return result;
    }

    double radial_value(const int orbital, const double radius) const
    {
        if (radius > cutoff) { return 0.0; }
        const auto& radial = basis_.PhiLN(0, orbital);
        const double position = radius / radial.dr_uniform;
        const int lower = static_cast<int>(position);
        const double x = position - lower;
        const double x2 = x * x;
        const double x3 = x2 * x;
        // Use the public radial tables and their prescribed Hermite
        // interpolant. The reference below does not use GintAtom, BigGrid,
        // PhiOperator, GEMM, HContainer assembly or matrix transfer.
        const double value = (1.0 - 3.0 * x2 + 2.0 * x3) * radial.psi_uniform[lower]
            + (x - 2.0 * x2 + x3) * radial.dr_uniform * radial.dpsi_uniform[lower]
            + (3.0 * x2 - 2.0 * x3) * radial.psi_uniform[lower + 1]
            + (x3 - x2) * radial.dr_uniform * radial.dpsi_uniform[lower + 1];
        return value * ModuleBase::SQRT_INVERSE_FOUR_PI;
    }

    std::vector<double> direct_periodic_sum(const bool output) const
    {
        std::vector<double> values(mesh * mesh * mesh);
        for (int x = 0; x < mesh; ++x)
        {
            for (int y = 0; y < mesh; ++y)
            {
                for (int z = 0; z < mesh; ++z)
                {
                    values[(x * mesh + y) * mesh + z] = potential(x, y, z, output);
                }
            }
        }
        return direct_periodic_sum(values);
    }

    std::vector<double> global_grid(const ModuleBase::matrix& values, const ModulePW::PW_Basis& pw) const
    {
        std::vector<double> result(mesh * mesh * mesh, 0.0);
        for (int ir = 0; ir < pw.nrxx; ++ir)
        {
            const int x = ir / (pw.ny * pw.nplane);
            const int y = (ir / pw.nplane) % pw.ny;
            const int z = ir % pw.nplane + pw.startz_current;
            result[(x * mesh + y) * mesh + z] = values(0, ir);
        }
        Parallel_Reduce::reduce_all(result.data(), static_cast<int>(result.size()));
        return result;
    }

    std::vector<double> direct_periodic_sum(const std::vector<double>& values) const
    {
        std::vector<double> result(27 * orbitals * orbitals, 0.0);
        const double spacing = length / mesh;
        const double volume = spacing * spacing * spacing;
        const auto center = cell_.atoms[0].taud[0] * length;
        for (int x = 0; x < mesh; ++x)
        {
            for (int y = 0; y < mesh; ++y)
            {
                for (int z = 0; z < mesh; ++z)
                {
                    std::vector<Translation> images;
                    std::vector<std::array<double, orbitals>> phi;
                    for (int tx = -1; tx <= 1; ++tx)
                    {
                        for (int ty = -1; ty <= 1; ++ty)
                        {
                            for (int tz = -1; tz <= 1; ++tz)
                            {
                                const double dx = x * spacing - center.x - tx * length;
                                const double dy = y * spacing - center.y - ty * length;
                                const double dz = z * spacing - center.z - tz * length;
                                const double radius = std::sqrt(dx * dx + dy * dy + dz * dz);
                                if (radius > cutoff) { continue; }
                                images.emplace_back(tx, ty, tz);
                                std::array<double, orbitals> radial;
                                for (int orbital = 0; orbital < orbitals; ++orbital)
                                {
                                    radial[orbital] = radial_value(orbital, radius);
                                }
                                phi.push_back(radial);
                            }
                        }
                    }
                    const double weight = volume * values[(x * mesh + y) * mesh + z];
                    for (std::size_t i = 0; i < images.size(); ++i)
                    {
                        for (std::size_t j = 0; j < images.size(); ++j)
                        {
                            const auto r = images[j] - images[i];
                            const int offset = translation_slot(r) * orbitals * orbitals;
                            for (int row = 0; row < orbitals; ++row)
                            {
                                for (int col = 0; col < orbitals; ++col)
                                {
                                    result[offset + row * orbitals + col] += weight * phi[i][row] * phi[j][col];
                                }
                            }
                        }
                    }
                }
            }
        }
        return result;
    }

    std::vector<double> direct_candidate_density(const std::vector<ModuleBase::Vector3<double>>& points,
                                                const ModuleBase::matrix& weights) const
    {
        // Independent Bloch sum of the public radial orbitals. This oracle
        // does not use DMK/DMR, conjugation helpers, Gint or matrix transfer.
        std::vector<double> result(mesh * mesh * mesh, 0.0);
        const double spacing = length / mesh;
        const auto center = cell_.atoms[0].taud[0] * length;
        for (int x = 0; x < mesh; ++x)
        {
            for (int y = 0; y < mesh; ++y)
            {
                for (int z = 0; z < mesh; ++z)
                {
                    double value = 0.0;
                    for (int k = 0; k < 2; ++k)
                    {
                        for (int band = 0; band < orbitals; ++band)
                        {
                            std::complex<double> amplitude = 0.0;
                            for (int tx = -1; tx <= 1; ++tx)
                            {
                                for (int ty = -1; ty <= 1; ++ty)
                                {
                                    for (int tz = -1; tz <= 1; ++tz)
                                    {
                                        const double dx = x * spacing - center.x - tx * length;
                                        const double dy = y * spacing - center.y - ty * length;
                                        const double dz = z * spacing - center.z - tz * length;
                                        const double radius = std::sqrt(dx * dx + dy * dy + dz * dz);
                                        if (radius > cutoff) { continue; }
                                        const double angle = ModuleBase::TWO_PI
                                            * (points[k].x * tx + points[k].y * ty + points[k].z * tz);
                                        const std::complex<double> phase(std::cos(angle), std::sin(angle));
                                        for (int orbital = 0; orbital < orbitals; ++orbital)
                                        {
                                            amplitude += phase * radial_value(orbital, radius)
                                                * candidate_coefficient(k, band, orbital);
                                        }
                                    }
                                }
                            }
                            value += weights(k, band) * std::norm(amplitude);
                        }
                    }
                    result[(x * mesh + y) * mesh + z] = value;
                }
            }
        }
        return result;
    }

    std::array<std::vector<double>, 3> direct_candidate_jet(
        const std::vector<ModuleBase::Vector3<double>>& points, const ModuleBase::matrix& weights,
        const DenseCandidateJet& coefficients) const
    {
        const module_rt::HybridFieldJet fixed_time_zero_a;
        return direct_phase_candidate_jet(points, weights, coefficients, fixed_time_zero_a);
    }

    std::array<std::vector<double>, 3> direct_phase_candidate_jet(
        const std::vector<ModuleBase::Vector3<double>>& points, const ModuleBase::matrix& weights,
        const DenseCandidateJet& coefficients, const module_rt::HybridFieldJet& field) const
    {
        std::array<std::vector<double>, 3> result;
        for (auto& order : result) { order.assign(mesh * mesh * mesh, 0.0); }
        const double spacing = length / mesh;
        const auto center = cell_.atoms[0].taud[0] * length;
        for (int x = 0; x < mesh; ++x)
        {
            for (int y = 0; y < mesh; ++y)
            {
                for (int z = 0; z < mesh; ++z)
                {
                    const int index = (x * mesh + y) * mesh + z;
                    for (std::size_t k = 0; k < points.size(); ++k)
                    {
                        for (int band = 0; band < weights.nc; ++band)
                        {
                            const double weight = weights(k, band);
                            if (weight == 0.0) { continue; } // Avoid 0*overflow in inactive huge-column oracle.
                            std::array<std::complex<double>, 3> amplitude{{0.0, 0.0, 0.0}};
                            for (int tx = -1; tx <= 1; ++tx)
                            {
                                for (int ty = -1; ty <= 1; ++ty)
                                {
                                    for (int tz = -1; tz <= 1; ++tz)
                                    {
                                        const double dx = x*spacing-center.x-tx*length;
                                        const double dy = y*spacing-center.y-ty*length;
                                        const double dz = z*spacing-center.z-tz*length;
                                        const double radius = std::sqrt(dx*dx+dy*dy+dz*dz);
                                        if (radius > cutoff) { continue; }
                                        // Independent cube Bloch amplitudes: physical image
                                        // coordinates are length*(tx,ty,tz), not production phase maps.
                                        const double rx = length * tx;
                                        const double ry = length * ty;
                                        const double rz = length * tz;
                                        const double a_r = field.a_ha.x*rx + field.a_ha.y*ry + field.a_ha.z*rz;
                                        const double e_r = field.e_ha.x*rx + field.e_ha.y*ry + field.e_ha.z*rz;
                                        const double edot_r = field.e_dot_ha_per_au_time.x*rx
                                            +field.e_dot_ha_per_au_time.y*ry+field.e_dot_ha_per_au_time.z*rz;
                                        const double angle = ModuleBase::TWO_PI
                                            * (points[k].x*tx+points[k].y*ty+points[k].z*tz) + a_r;
                                        const std::complex<double> phase(std::cos(angle), std::sin(angle));
                                        for (int orbital = 0; orbital < orbitals; ++orbital)
                                        {
                                            const double phi = radial_value(orbital, radius);
                                            const int index_c = band*orbitals+orbital;
                                            const auto c0 = coefficients[0][k][index_c];
                                            const auto c1 = coefficients[1][k][index_c];
                                            const auto c2 = coefficients[2][k][index_c];
                                            const std::complex<double> velocity(0.0, -e_r);
                                            const std::complex<double> acceleration(-e_r*e_r, -edot_r);
                                            amplitude[0] += phase * phi * c0;
                                            amplitude[1] += phase * phi * (c1 + velocity*c0);
                                            amplitude[2] += phase * phi * (c2 + 2.0*velocity*c1 + acceleration*c0);
                                        }
                                    }
                                }
                            }
                            result[0][index] += weight * std::norm(amplitude[0]);
                            result[1][index] += 2.0 * weight * (std::conj(amplitude[0])*amplitude[1]).real();
                            result[2][index] += 2.0 * weight * (std::norm(amplitude[1])
                                +(std::conj(amplitude[0])*amplitude[2]).real());
                        }
                    }
                }
            }
        }
        return result;
    }

    module_rt::AllKCandidateDensity independent_phase_primal(
        const Input_para& input, const Charge& reference, const hamilt::HContainer<double>& anchor,
        const std::vector<ModuleBase::Vector3<double>>& points, const ModuleBase::matrix& weights,
        const DenseCandidateBlocks& coefficients, const ModuleBase::Vector3<double>& a,
        const module_rt::CandidateDensityPolicy policy)
    {
        // Primal only: no phase-jet helper, no phase1/phase2, no derivative formula.
        auto prepared = module_rt::build_all_k_candidate_dmk(input, cell_, reference, anchor,
            grid_.get(), layout_, points, weights, coefficients);
        std::map<Translation, std::complex<double>> phase;
        for (const auto& r : translations_)
        {
            const double angle = length*(a.x*r.x+a.y*r.y+a.z*r.z);
            const double cosine = std::cos(angle);
            const double sine = std::sin(angle);
            phase[r] = std::complex<double>(cosine, sine);
        }
        const int all_k = -1;
        prepared.density->cal_dmr_td(phase, a, all_k);
        module_rt::AllKCandidateDensity result;
        result.orbitals = std::move(prepared.orbitals);
        result.density = std::move(prepared.density);
        result.charge.reset(new Charge());
        result.charge->set_rhopw(reference.rhopw);
        result.charge->allocate(1, false, false, 0);
        std::copy(reference.rho_core, reference.rho_core+reference.nrxx, result.charge->rho_core);
        const double target = 2.0;
        LCAO_domain::dm2rho(result.density->get_dmr_vec(), 1, result.charge.get(), target, cell_.omega, true);
        result.raw_electron_count = module_charge::cal_rho2ne(result.charge->rho[0], result.charge->nrxx,
            cell_.omega, result.charge->rhopw->nxyz);
        if (policy == module_rt::CandidateDensityPolicy::LegacyNormalized)
        {
            if (!(result.raw_electron_count > 0.1)) { throw std::invalid_argument("Invalid oracle normalization"); }
            result.normalization_factor = target/result.raw_electron_count;
            for (int ir=0;ir<result.charge->nrxx;++ir) { result.charge->rho[0][ir] *= result.normalization_factor; }
        }
        return result;
    }

    int pw_global_index(const ModulePW::PW_Basis& pw, const int ir) const
    {
        const int x = ir / (pw.ny * pw.nplane);
        const int y = (ir / pw.nplane) % pw.ny;
        const int z = ir % pw.nplane + pw.startz_current;
        return (x * mesh + y) * mesh + z;
    }

    void expect_close(const std::vector<double>& actual, const std::vector<double>& expected) const
    {
        ASSERT_EQ(actual.size(), expected.size());
        const double tolerance = 5e-11 * std::max(1.0, norm(expected));
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_NEAR(actual[i], expected[i], tolerance) << "global R/matrix index " << i;
        }
        EXPECT_NEAR(norm(actual), norm(expected), tolerance);
    }

    void initialize_stage_layout()
    {
        layout_.nrow_bands=layout_.nrow;
        layout_.ncol_bands=layout_.ncol;
        layout_.nbands=orbitals;
        layout_.nloc_wfc=static_cast<long>(layout_.nrow)*layout_.ncol_bands;
        layout_.nloc_Eij=layout_.nloc;
        const int leading=std::max(1,layout_.nrow);
        layout_.set_desc_wfc_Eij(orbitals,orbitals,leading);
    }

    void initialize_real_runtime_grid(RealPtProducer& data,void* reserved=nullptr)
    {
        const int local_z=big_mesh/size_;
        ModuleGint::GintInfo* grid=nullptr;
        if(reserved)
        {
            grid=new(reserved) ModuleGint::GintInfo(big_mesh,big_mesh,big_mesh,mesh,mesh,mesh,
                0,0,rank_*local_z,big_mesh,big_mesh,local_z,data.orbitals.Phi,cell_,neighbors_,1,false,false,false,1);
        }
        else
        {
            grid=new ModuleGint::GintInfo(big_mesh,big_mesh,big_mesh,mesh,mesh,mesh,
                0,0,rank_*local_z,big_mesh,big_mesh,local_z,data.orbitals.Phi,cell_,neighbors_,1,false,false,false,1);
        }
        data.grid.reset(grid);
        ModuleGint::Gint::set_gint_info(grid);
    }

    void initialize_real_runtime_hamiltonian(RealPtProducer& data)
    {
        data.hamiltonian.reset(new hamilt::HamiltLCAO<std::complex<double>,double>(cell_,neighbors_,&layout_,
            data.potential.get(),data.points,data.bundle,data.orbitals,nullptr,nullptr,data.deepks,0,
            data.exx,data.exx_info,data.input,false));
        data.potential->update_from_charge(data.input_charge,&cell_);
    }

    std::unique_ptr<RealPtProducer> real_runtime_producer()
    {
        static_assert(BasisSize==2,"First real producer uses two spherical-Bessel s orbitals");
        std::unique_ptr<RealPtProducer> data(new RealPtProducer());
        data->input=probe_input();
        auto& input=data->input;
        input.basis_type="lcao"; input.esolver_type="tddft"; input.ks_solver="genelpa";
        input.symmetry="-1"; input.nbands=orbitals; input.nelec=2;
        input.t_in_h=true; input.vnl_in_h=false; input.td_h_closure_diagnostics=false;
        input.td_vext=true; input.td_tstart=1; input.td_tend=50;
        input.td_dt=.04*ModuleBase::AU_to_FS;
        input.td_ttype={5}; input.td_vext_dire={2};
        input.td_erf_rate={30}; input.td_erf_t0={.002}; input.td_erf_amp={.8};
        input.restart_save=false;
        data->charges.reset(new BridgeCharges(cell_,size_,rank_));
        data->input_charge=&data->charges->reference;
        data->output_charge=&data->charges->candidate;
        ModuleBase::Ylm::set_coefficients();
        data->bundle.orb_.reset(new RadialCollection());
        data->bundle.orb_->build(0,orbitals,cutoff,.2,.01);
        data->bundle.tabulate();
        data->bundle.to_LCAO_Orbitals(data->orbitals,60,.04,.01,20,false,false);
        EXPECT_EQ(data->orbitals.Phi[0].getNchi(0),orbitals);
        initialize_real_runtime_grid(*data);

        // Real parser provenance on world0 plus actual production MP generation
        // on every rank. Ordinary mpi_k leaves nonroot parser flags unset.
        std::string filename;
        int file_failed=0;
        if(rank_==0)
        {
            char pattern[]="/tmp/abacus-pt-runtime-kpt-XXXXXX";
            const int descriptor=mkstemp(pattern);
            if(descriptor<0) { file_failed=1; }
            else
            {
                close(descriptor); filename=pattern;
                std::ofstream file(filename);
                file<<"K_POINTS\n0\nGamma\n2 1 1 0 0 0\n";
                file_failed=!file;
            }
        }
        Parallel_Reduce::reduce_max(file_failed);
        if(file_failed) { throw std::runtime_error("Cannot prepare real MP fixture input"); }
        Parallel_Common::bcast_string(filename);
        std::ofstream unused;
        const double zero[]={0,0,0};
        const bool parsed=data->points.read_kpoints_for_testing(cell_,filename,false,zero,"gamma",zero,unused,unused,rank_);
        EXPECT_TRUE(parsed);
        if(rank_==0) { EXPECT_EQ(std::remove(filename.c_str()),0); }
        data->points.nmp[0]=2; data->points.nmp[1]=1; data->points.nmp[2]=1;
        data->points.Monkhorst_Pack(data->points.nmp,zero,0);
        data->points.set_nks(2); data->points.set_nkstot_nospin(2); data->points.set_spin_mult(1);
        data->points.ik2iktot={0,1}; data->points.isk={0,0}; data->points.ngk={layout_.nrow,layout_.nrow};
        data->fields=elecstate::create_td_field_manager(input);
        data->fields->prepare_sample(0);
        // Same explicit Position_op initialization used by the existing real
        // field-connection fixture; no mocked integral or hidden nlocal setup.
        data->info.reset(new TD_info(&cell_,layout_,data->orbitals,0));
        data->info->r_calculator.init(cell_,layout_,data->orbitals,false,orbitals);
        TD_info::td_vel_op=data->info.get();
        elecstate::H_TDDFT_pw::set_field_state(*data->fields);
        data->structure.strucFac.create(1,data->charges->pw.npw);
        for(int ig=0;ig<data->charges->pw.npw;++ig) { data->structure.strucFac(0,ig)=1.0; }
        data->vloc.create(1,data->charges->pw.npw); // A real zero ionic local potential.
        data->potential.reset(new elecstate::Potential(&data->charges->pw,&data->charges->pw,&cell_,
            &data->vloc,&data->structure,nullptr,&data->etxc,&data->vtxc));
        data->potential->set_td_field_manager(data->fields);
        initialize_real_runtime_hamiltonian(*data);
        TD_info::evolve_once=true;
        data->hamiltonian->refresh(true); data->hamiltonian->updateHk(0);
        data->weights.create(2,orbitals); data->energies.create(2,orbitals);
        DenseCandidateBlocks full(2,std::vector<std::complex<double>>(orbitals*orbitals,0.0));
        module_rt::AllKCandidateStagePoint initial;
        for(int k=0;k<2;++k)
        {
            const int selected=k==0?1:0; data->weights(k,selected)=1.0;
            const auto s=independent_stage_fold(*data->hamiltonian->getSR(),data->points.kvec_d[k],initial);
            const auto root=module_rt::metric_root_jet(orbitals,s,module_rt::MetricRootJetSettings());
            const std::vector<std::complex<double>> q=k==0
                ?std::vector<std::complex<double>>{1.03,std::complex<double>(0,.08)}
                :std::vector<std::complex<double>>{std::complex<double>(.11,.03),1.06};
            const auto c=stage_test_product(orbitals,orbitals,1,root.inverse_root,q);
            for(int row=0;row<orbitals;++row) { full[k][row+orbitals*selected]=c[row]; }
        }
        const auto local=distribute_candidate(full,layout_);
        data->psi.reset(new psi::Psi<std::complex<double>>(2,layout_.ncol_bands,layout_.nrow,data->points.ngk,true));
        for(int k=0;k<2;++k) for(int col=0;col<layout_.ncol_bands;++col) for(int row=0;row<layout_.nrow;++row)
        {
            data->psi->operator()(k,col,row)=local[k][row+layout_.nrow*col];
        }
        const auto density=module_rt::build_all_k_candidate_phase_density(input,cell_,*data->input_charge,
            *data->hamiltonian->getHR(),data->grid.get(),layout_,data->points.kvec_d,data->weights,local,
            data->fields->A_state_ha(),module_rt::CandidateDensityPolicy::LegacyNormalized,2.0);
        std::copy(density.charge->rho[0],density.charge->rho[0]+density.charge->nrxx,data->input_charge->rho[0]);
        for(int k=0;k<2;++k) for(int col=0;col<layout_.ncol_bands;++col)
        {
            if(data->weights(k,layout_.local2global_col(col))!=0) { continue; }
            for(int row=0;row<layout_.nrow;++row) { data->psi->operator()(k,col,row)=std::complex<double>(4.2,-.3); }
        }
        data->potential->update_from_charge(data->input_charge,&cell_);
        return data;
    }

    void run_real_clock_fjet_diagnostic()
    {
        using Complex=std::complex<double>;
        using Block=std::vector<Complex>;
        initialize_stage_layout();
        auto data=real_runtime_producer();
        data->fields->prepare_arrival(1);
        elecstate::H_TDDFT_pw::set_field_state(*data->fields);
        data->info->set_A_prop(1,data->fields->A_prop_ha());
        TD_info::evolve_once=true;
        data->hamiltonian->refresh(true);
        data->hamiltonian->updateHk(0);
        const BridgeChargeCopy input_before(*data->input_charge);
        const auto h_before=global_values(*data->hamiltonian->getHR());
        const auto s_before=global_values(*data->hamiltonian->getSR());
        const auto ids=XC_Functional::get_func_id();
        const double hartree_before=elecstate::H_Hartree_pw::hartree_energy;
        std::vector<double> fixed(data->potential->get_fixed_v(),
            data->potential->get_fixed_v()+data->input_charge->nrxx);
        elecstate::InputPotentialStamp stamp;
        stamp.electronic_step=1; stamp.scf_iteration=1; stamp.time_au=data->fields->dt_ha();
        stamp.frame="actual-producer-clock-diagnostic"; stamp.source_version="same-runtime-first-provider";
        const auto pp=elecstate::DensitySnapshotPseudopotential::NormConserving;
        auto source=elecstate::capture_pbe_input_potential_snapshot(*data->input_charge,
            data->potential->get_eff_v(),fixed,cell_,pp,0,stamp,1e-10);
        auto connection=data->hamiltonian->copy_shg_field_connection();
        const auto cache=data->hamiltonian->shg_field_cache_snapshot();
        const auto sr_native=global_values(*data->hamiltonian->getSR());
        double s_native_defect=0;
        std::array<double,3> d_native_defect{{0,0,0}};
        for(int j=0;j<3;++j)
        {
            const auto d_native=global_values(*connection[j]);
            for(const auto r:translations_) for(int row=0;row<orbitals;++row) for(int col=0;col<orbitals;++col)
            {
                const int offset=translation_slot(r)*orbitals*orbitals+row*orbitals+col;
                const Translation negative(-r.x,-r.y,-r.z);
                const int transpose=translation_slot(negative)*orbitals*orbitals+col*orbitals+row;
                s_native_defect=std::max(s_native_defect,std::abs(sr_native[offset]-sr_native[transpose]));
                const double cart[]={length*r.x,length*r.y,length*r.z};
                d_native_defect[j]=std::max(d_native_defect[j],
                    std::abs(d_native[offset]-d_native[transpose]+cart[j]*sr_native[offset]));
            }
        }
        if(rank_==0) { std::cout<<std::setprecision(17)<<"PT_REAL_NATIVE_COMPAT S_Hermitian="<<s_native_defect
            <<" D_R_minus_DminusR_transpose_plus_RS="<<d_native_defect[0]<<","<<d_native_defect[1]<<","<<d_native_defect[2]
            <<" diagnostic_only=1"<<std::endl; }
        module_rt::FrozenAllKCandidateReference ref(module_rt::CandidateDensityPolicy::LegacyNormalized);
        ref.input=&data->input; ref.cell=&cell_; ref.grid=data->grid.get(); ref.layout=&layout_; ref.source=&source;
        ref.h_reference_ry=data->hamiltonian->getHR(); ref.overlap_r=data->hamiltonian->getSR();
        ref.field_cache=&cache; ref.captured_hr_source=data->hamiltonian->getHR();
        ref.k_direct=data->points.kvec_d; ref.full_weights=data->weights; ref.selected={{1},{0}}; ref.target_nelec=2.0;
        for(int j=0;j<3;++j) { ref.field_connection[j]=connection[j].get(); }
        const auto at=[&](const double time) {
            module_rt::AllKCandidateStagePoint point;
            elecstate::TDElectricFieldVectorJet field;
            if(!data->fields->arrival_field_jet_at_time(time,field)
                || !data->fields->arrival_vector_potential_at_time(time,point.vector_potential_ha))
                { throw std::runtime_error("Actual producer diagnostic point is outside prepared arrival"); }
            point.time_ha=time; point.electric_field_ha=field.value_ha;
            point.field_first_ha=field.first_derivative_ha_per_au_time;
            point.field_second_ha=field.second_derivative_ha_per_au_time2;
            return point;
        };
        const double middle=.5*data->fields->dt_ha();
        const auto point=at(middle);
        auto left=at(0.0); left.vector_potential_ha=data->fields->A_left_ha();
        module_rt::AllKPtBlocks q(2);
        int tag=400000;
        std::array<int,9> descriptor;
        std::copy(layout_.desc_wfc,layout_.desc_wfc+9,descriptor.begin());
        for(int k=0;k<2;++k)
        {
            Block local(layout_.nrow*layout_.ncol_bands);
            for(int col=0;col<layout_.ncol_bands;++col) for(int row=0;row<layout_.nrow;++row)
                { local[row+layout_.nrow*col]=data->psi->operator()(k,col,row); }
            const auto full=module_rt::replicate_rt_matrix(layout_,orbitals,orbitals,local,descriptor,tag++);
            Block selected(orbitals);
            for(int row=0;row<orbitals;++row) { selected[row]=full[row+orbitals*ref.selected[k][0]]; }
            const auto metric=module_rt::metric_root_jet(orbitals,
                independent_stage_fold(*ref.overlap_r,ref.k_direct[k],left),module_rt::MetricRootJetSettings());
            q[k]=stage_test_product(orbitals,orbitals,1,metric.derivatives[0],selected);
        }
        // First actual midpoint provider evaluates Qmid=Qleft. This uses no
        // oracle/normalization and preserves the original h, seed and field.
        const auto f0=independent_stage_primal(ref,point,q,false);
        const auto primal_f=independent_stage_primal(ref,point,q,true);
        std::vector<module_rt::MetricRootJet> metric(2);
        DenseCandidateBlocks c0(2,Block(orbitals*orbitals,0.0));
        DenseCandidateBlocks c1=c0;
        DenseCandidateBlocks c2=c0;
        for(int k=0;k<2;++k)
        {
            metric[k]=module_rt::metric_root_jet(orbitals,
                independent_stage_fold(*ref.overlap_r,ref.k_direct[k],point),module_rt::MetricRootJetSettings());
            const auto u=module_rt::inverse_metric_root_jet(orbitals,metric[k].derivatives[0],
                metric[k].derivatives[1],metric[k].derivatives[2],metric[k].inverse_root,1e-10);
            const auto a=stage_test_product(orbitals,orbitals,1,u.derivatives[0],q[k]);
            auto b=stage_test_product(orbitals,orbitals,1,u.derivatives[1],q[k]);
            const auto uf=stage_test_product(orbitals,orbitals,1,u.derivatives[0],f0[k]);
            auto c=stage_test_product(orbitals,orbitals,1,u.derivatives[2],q[k]);
            const auto u1f=stage_test_product(orbitals,orbitals,1,u.derivatives[1],f0[k]);
            for(int row=0;row<orbitals;++row)
            {
                const int index=row+orbitals*ref.selected[k][0];
                c0[k][index]=a[row]; c1[k][index]=b[row]+uf[row]; c2[k][index]=c[row]+2.0*u1f[row];
            }
        }
        module_rt::HybridFieldJet field;
        field.a_ha=point.vector_potential_ha; field.e_ha=point.electric_field_ha;
        field.e_dot_ha_per_au_time=point.field_first_ha;
        const auto local0=distribute_candidate(c0,layout_);
        auto density=module_rt::build_all_k_candidate_phase_density_jet(data->input,cell_,source.reference_charge(),
            *ref.h_reference_ry,ref.grid,layout_,ref.k_direct,ref.full_weights,local0,
            distribute_candidate(c1,layout_),distribute_candidate(c2,layout_),field,ref.density_policy,2.0);
        const auto value=elecstate::evaluate_pbe_hxc_snapshot(*density.base.charge,cell_,pp,0);
        const auto response=elecstate::evaluate_pbe_hxc_second_response(*density.base.charge,density.rho1,density.rho2,cell_,pp,0);
        std::vector<double> delta(value.hxc_ry.nc);
        for(int ir=0;ir<value.hxc_ry.nc;++ir)
            { delta[ir]=value.hxc_ry(0,ir)-source.effective_potential_ry()(0,ir)+source.fixed_potential_ry()(0,ir); }
        auto h0=integrate(delta);
        auto h1=integrate(std::vector<double>(response.first.hxc_ry.c,response.first.hxc_ry.c+response.first.hxc_ry.nc));
        auto h2=integrate(std::vector<double>(response.second.hxc_ry.c,response.second.hxc_ry.c+response.second.hxc_ry.nc));
        const std::array<const hamilt::HContainer<double>*,3> hxc{{h0.get(),h1.get(),h2.get()}};
        std::copy(layout_.desc,layout_.desc+9,descriptor.begin()); descriptor[8]=std::max(1,layout_.nrow);
        std::vector<module_rt::PhysicalGeneratorJet> analytic(2);
        const auto norm=[](const Block& values) { double out=0; for(const auto v:values) { out=std::hypot(out,std::abs(v)); } return out; };
        for(int k=0;k<2;++k)
        {
            module_rt::CandidateBsFrame frame;
            frame.k_direct=ref.k_direct[k]; frame.lattice=cell_.latvec; frame.lattice_scale=cell_.lat0;
            frame.evaluation_time_ha=point.time_ha; frame.vector_potential=point.vector_potential_ha;
            frame.electric_field=point.electric_field_ha; frame.field_first=point.field_first_ha;
            frame.field_second=point.field_second_ha; frame.local_rows=layout_.nrow; frame.local_columns=layout_.ncol; frame.hk_type=1;
            const auto native=module_rt::candidate_bs_native_jet(*ref.h_reference_ry,*ref.overlap_r,
                ref.field_connection,hxc,ref.captured_hr_source,cache,frame);
            std::array<Block,3> b;
            for(int j=0;j<3;++j) { b[j]=module_rt::replicate_rt_matrix(layout_,orbitals,orbitals,native.hamiltonian_ha[j],descriptor,tag++); }
            analytic[k]=module_rt::physical_generator_jet(orbitals,metric[k].derivatives,metric[k].inverse_root,b,1e-10);
            const auto adjoint=[&](const Block& matrix) {
                Block result(matrix.size());
                for(int col=0;col<orbitals;++col) for(int row=0;row<orbitals;++row)
                    { result[row+orbitals*col]=std::conj(matrix[col+orbitals*row]); }
                return result;
            };
            const auto add=[&](Block& target,const Block& value,const Complex factor) {
                for(std::size_t i=0;i<target.size();++i) { target[i]+=factor*value[i]; }
            };
            const auto product=[&](const Block& a,const Block& c) { return stage_test_product(orbitals,orbitals,orbitals,a,c); };
            const auto s_fold=independent_stage_fold(*ref.overlap_r,ref.k_direct[k],point);
            std::array<Block,3> compatibility;
            std::array<Block,3> f_symmetry;
            const int binomial[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
            for(int order=0;order<3;++order)
            {
                Block root_s(orbitals*orbitals,0.0);
                for(int j=0;j<=order+1;++j)
                    { add(root_s,product(metric[k].derivatives[j],metric[k].derivatives[order+1-j]),double(binomial[order+1][j])); }
                compatibility[order]=root_s;
                auto b_anti=adjoint(b[order]); add(b_anti,b[order],-1.0);
                add(compatibility[order],b_anti,Complex(0,1));
                auto root_error=root_s; add(root_error,s_fold[order+1],-1.0);
                f_symmetry[order]=analytic[k].physical_derivatives[order];
                add(f_symmetry[order],adjoint(analytic[k].physical_derivatives[order]),1.0);
                if(rank_==0) { std::cout<<std::setprecision(17)<<"PT_REAL_COMPAT_SPLIT k="<<k<<" order="<<order
                    <<" K_norm="<<norm(compatibility[order])<<" root_S_derivative_error="<<norm(root_error)
                    <<" S_derivative_norm="<<norm(root_s)<<" Banti_norm="<<norm(b_anti)<<std::endl; }
            }
            for(int order=0;order<3;++order)
            {
                Block expected(orbitals*orbitals,0.0);
                const int factorial[]={1,1,2};
                for(int first=0;first<=order;++first) for(int second=0;second<=order-first;++second)
                {
                    const int third=order-first-second;
                    const double weight=double(factorial[order])/(factorial[first]*factorial[second]*factorial[third]);
                    add(expected,product(product(analytic[k].inverse_root_derivatives[first],compatibility[second]),
                        analytic[k].inverse_root_derivatives[third]),weight);
                }
                auto difference=f_symmetry[order]; add(difference,expected,-1.0);
                if(rank_==0) { std::cout<<std::setprecision(17)<<"PT_REAL_FSYM_IDENTITY k="<<k<<" order="<<order
                    <<" residual="<<norm(difference)<<" direct="<<norm(f_symmetry[order])
                    <<" expected_from_K="<<norm(expected)<<std::endl; }
            }
            const auto contraction=[&](const Block& left_vector,const Block& matrix,const Block& right_vector) {
                Complex value=0;
                for(int row=0;row<orbitals;++row) for(int col=0;col<orbitals;++col)
                    { value+=std::conj(left_vector[row])*matrix[row+orbitals*col]*right_vector[col]; }
                return value;
            };
            const Complex direct_m2=contraction(q[k],analytic[k].physical_derivatives[2],q[k])
                +2.0*contraction(q[k],analytic[k].physical_derivatives[1],f0[k])
                +2.0*contraction(f0[k],analytic[k].physical_derivatives[1],q[k])
                +2.0*contraction(f0[k],analytic[k].physical_derivatives[0],f0[k]);
            const Complex expected_m2=contraction(q[k],f_symmetry[2],q[k])
                +2.0*contraction(q[k],f_symmetry[1],f0[k])
                +2.0*contraction(f0[k],f_symmetry[1],q[k])
                +2.0*contraction(f0[k],f_symmetry[0],f0[k]);
            if(rank_==0) { std::cout<<std::setprecision(17)<<"PT_REAL_ACTION_SPLIT k="<<k<<" order=2 direct_Hermitian="
                <<std::abs(direct_m2+std::conj(direct_m2))<<" expected_from_Fsym="<<std::abs(expected_m2)
                <<" residual="<<std::abs(direct_m2+std::conj(direct_m2)-expected_m2)<<std::endl; }
            if(rank_==0) for(int j=0;j<3;++j)
            {
                std::cout<<std::setprecision(17)<<"PT_REAL_FJET k="<<k<<" order="<<j
                    <<" norm="<<norm(analytic[k].physical_derivatives[j])
                    <<" antiH="<<analytic[k].antihermitian_residuals[j]
                    <<" compatibility="<<analytic[k].compatibility_residuals[j]<<std::endl;
            }
        }
        for(const double epsilon:{.008,.004,.002,.001})
        {
            auto plus_q=q; auto minus_q=q;
            for(int k=0;k<2;++k) for(int row=0;row<orbitals;++row)
                { plus_q[k][row]+=epsilon*f0[k][row]; minus_q[k][row]-=epsilon*f0[k][row]; }
            // Fresh REAL erf queries and fresh primal S/root/UQ/PBE at each
            // point; no supplied C1/C2 or response jets enter this oracle.
            const auto plus=independent_stage_primal(ref,at(middle+epsilon),plus_q,true);
            const auto minus=independent_stage_primal(ref,at(middle-epsilon),minus_q,true);
            for(int k=0;k<2;++k)
            {
                Block error0=primal_f[k]; Block error1(error0.size()); Block error2(error0.size());
                for(std::size_t i=0;i<error0.size();++i)
                {
                    error0[i]-=analytic[k].physical_derivatives[0][i];
                    error1[i]=(plus[k][i]-minus[k][i])/(2*epsilon)-analytic[k].physical_derivatives[1][i];
                    error2[i]=(plus[k][i]-2.0*primal_f[k][i]+minus[k][i])/(epsilon*epsilon)-analytic[k].physical_derivatives[2][i];
                }
                ASSERT_TRUE(std::isfinite(norm(error2)));
                if(rank_==0) { std::cout<<std::setprecision(17)<<"PT_REAL_FJET_FD k="<<k<<" epsilon="<<epsilon
                    <<" F0_error="<<norm(error0)<<" F1_error="<<norm(error1)<<" F2_error="<<norm(error2)
                    <<" diagnostic_only=1 original_gates_unchanged=1"<<std::endl; }
            }
        }
        input_before.expect_unchanged(*data->input_charge);
        EXPECT_EQ(global_values(*data->hamiltonian->getHR()),h_before);
        EXPECT_EQ(global_values(*data->hamiltonian->getSR()),s_before);
        EXPECT_EQ(XC_Functional::get_func_id(),ids);
        EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy,hartree_before);
    }

    std::unique_ptr<SyntheticStageData> synthetic_stage(const module_rt::CandidateDensityPolicy policy)
    {
        std::unique_ptr<SyntheticStageData> data(new SyntheticStageData(policy));
        auto& reference=data->reference;
        static_assert(BasisSize==2 || BasisSize==3,"Bounded synthetic stage fixtures");
        data->charges.reset(new BridgeCharges(cell_,size_,rank_));
        const auto input=probe_input();
        const auto pp=elecstate::DensitySnapshotPseudopotential::NormConserving;
        const auto hxc=elecstate::evaluate_pbe_hxc_snapshot(data->charges->reference,cell_,pp,0);
        const auto fixed=local_potential(false);
        auto effective=hxc.hxc_ry;
        for (int ir=0;ir<effective.nc;++ir) { effective(0,ir)+=fixed[ir]; }
        elecstate::InputPotentialStamp stamp;
        stamp.electronic_step=3; stamp.scf_iteration=2; stamp.time_au=-.1;
        stamp.frame="synthetic-unfolded-R"; stamp.source_version="synthetic-stage-fixture";
        data->source=elecstate::capture_pbe_input_potential_snapshot(data->charges->reference,effective,fixed,
            cell_,pp,0,stamp,1e-12);
        // Real Gint overlap plus a DECLARED synthetic SPD regularizer. This is
        // an engineering model, not a material overlap/operator validation.
        data->overlap=integrate(std::vector<double>(fixed.size(),1.0));
        data->hamiltonian=integrate(std::vector<double>(effective.c,effective.c+effective.nc));
        for (int ip=0;ip<data->overlap->size_atom_pairs();++ip)
        {
            auto& pair=data->overlap->get_atom_pair(ip);
            for (int ir=0;ir<pair.get_R_size();++ir)
            {
                if (pair.get_R_index(ir)!=Translation(0,0,0)) { continue; }
                auto* values=pair.get_pointer(ir);
                auto* h=data->hamiltonian->find_pair(pair.get_atom_i(),pair.get_atom_j())->get_pointer(ir);
                for (int row=0;row<layout_.nrow;++row) for (int col=0;col<layout_.ncol;++col)
                {
                    const int gr=layout_.local2global_row(row);
                    const int gc=layout_.local2global_col(col);
                    const int local=row*layout_.ncol+col; // native HR row-major atom block.
                    if (gr==gc) { values[local]+=.35; h[local]+=-.5+.65*gr; }
                    else { h[local]+=.02*(gr+gc+1); }
                }
            }
        }
        for (int j=0;j<3;++j)
        {
            data->connection[j].reset(new hamilt::HContainer<double>(*data->overlap));
            for (int ip=0;ip<data->overlap->size_atom_pairs();++ip)
            {
                const auto& pair=data->overlap->get_atom_pair(ip);
                auto* target=data->connection[j]->find_pair(pair.get_atom_i(),pair.get_atom_j());
                for (int ir=0;ir<pair.get_R_size();++ir)
                {
                    const auto r=pair.get_R_index(ir);
                    const double cart[]={length*r.x,length*r.y,length*r.z};
                    const auto* overlap=pair.get_pointer(ir);
                    auto* destination=target->get_pointer(ir);
                    for (int row=0;row<layout_.nrow;++row) for (int col=0;col<layout_.ncol;++col)
                    {
                        const int gr=layout_.local2global_row(row);
                        const int gc=layout_.local2global_col(col);
                        const int local=row*layout_.ncol+col;
                        destination[local]=-.5*cart[j]*overlap[local];
                        if (r==Translation(0,0,0))
                            { destination[local]+=(j+1)*(gr==gc?.05*(gr+1):.01); }
                    }
                }
            }
        }
        data->cache.available=true; data->cache.generation=1;
        data->cache.electric_field_ha=ModuleBase::Vector3<double>(.004,-.003,.002);
        data->cache.cache_owner=data->connection[0].get();
        data->cache.assembled_hr_owner=data->hamiltonian.get();
        for (int j=0;j<3;++j)
            { data->hamiltonian->add_value_intersection(*data->connection[j],2*data->cache.electric_field_ha[j]); }
        reference.input=&stage_input_; reference.cell=&cell_; reference.grid=grid_.get(); reference.layout=&layout_;
        stage_input_=input;
        reference.source=&data->source; reference.h_reference_ry=data->hamiltonian.get();
        reference.overlap_r=data->overlap.get(); reference.field_cache=&data->cache;
        reference.captured_hr_source=data->hamiltonian.get();
        for (int j=0;j<3;++j) { reference.field_connection[j]=data->connection[j].get(); }
        reference.k_direct=candidate_kpoints();
        reference.full_weights.create(2,orbitals,true);
        reference.selected.resize(2);
        for (int band=0;band<orbitals;++band)
        {
            if (band!=1) { reference.selected[0].push_back(band); reference.full_weights(0,band)=.46; }
            if (band!=0) { reference.selected[1].push_back(band); reference.full_weights(1,band)=1.54; }
        }
        reference.target_nelec=2.0*(orbitals-1);
        data->q.resize(2);
        for (int k=0;k<2;++k)
        {
            const int m=reference.selected[k].size();
            data->q[k].resize(orbitals*m);
            for (int col=0;col<m;++col) for (int row=0;row<orbitals;++row)
            {
                const double real=row==col?1.02+.06*k+.03*col:.08*(row+1)/(col+1);
                const double imaginary=.035*(row-col)+.03*k;
                data->q[k][row+orbitals*col]=std::complex<double>(real,imaginary);
            }
        }
        return data;
    }

    std::array<std::vector<std::complex<double>>,4> independent_stage_fold(
        const hamilt::HContainer<double>& hr,const ModuleBase::Vector3<double>& k,
        const module_rt::AllKCandidateStagePoint& point) const
    {
        const auto real=global_values(hr);
        std::array<std::vector<std::complex<double>>,4> out;
        for (auto& order:out) { order.assign(orbitals*orbitals,0.0); }
        for (const auto& r:translations_)
        {
            const double rx=length*r.x;
            const double ry=length*r.y;
            const double rz=length*r.z;
            const double ar=point.vector_potential_ha.x*rx+point.vector_potential_ha.y*ry+point.vector_potential_ha.z*rz;
            const double er=point.electric_field_ha.x*rx+point.electric_field_ha.y*ry+point.electric_field_ha.z*rz;
            const double e1r=point.field_first_ha.x*rx+point.field_first_ha.y*ry+point.field_first_ha.z*rz;
            const double e2r=point.field_second_ha.x*rx+point.field_second_ha.y*ry+point.field_second_ha.z*rz;
            const double angle=ModuleBase::TWO_PI*(k.x*r.x+k.y*r.y+k.z*r.z)+ar;
            const std::complex<double> p0(std::cos(angle),std::sin(angle));
            const std::complex<double> phase[]={p0,std::complex<double>(0,-er)*p0,
                std::complex<double>(-er*er,-e1r)*p0,
                std::complex<double>(-3*er*e1r,er*er*er-e2r)*p0};
            for (int order=0;order<4;++order) for (int row=0;row<orbitals;++row) for (int col=0;col<orbitals;++col)
            {
                out[order][row+orbitals*col]+=phase[order]
                    *real[translation_slot(r)*orbitals*orbitals+row*orbitals+col];
            }
        }
        return out;
    }

    std::vector<std::vector<std::complex<double>>> independent_stage_primal(
        const module_rt::FrozenAllKCandidateReference& reference,const module_rt::AllKCandidateStagePoint& point,
        const std::vector<std::vector<std::complex<double>>>& q, const bool generators)
    {
        std::vector<module_rt::MetricRootJet> roots(2);
        std::vector<std::vector<std::complex<double>>> global_c(2,std::vector<std::complex<double>>(orbitals*orbitals,0.0));
        for (int k=0;k<2;++k)
        {
            const auto overlap=independent_stage_fold(*reference.overlap_r,reference.k_direct[k],point);
            roots[k]=module_rt::metric_root_jet(orbitals,overlap,module_rt::MetricRootJetSettings());
            const int m=reference.selected[k].size();
            const auto packed=stage_test_product(orbitals,orbitals,m,roots[k].inverse_root,q[k]);
            for (int col=0;col<m;++col) for (int row=0;row<orbitals;++row)
                { global_c[k][row+orbitals*reference.selected[k][col]]=packed[row+orbitals*col]; }
        }
        std::vector<std::vector<std::complex<double>>> local(2,std::vector<std::complex<double>>(layout_.nrow*layout_.ncol_bands,0.0));
        for (int k=0;k<2;++k) for (int band=0;band<orbitals;++band)
        {
            const int lb=layout_.global2local_col(band); if(lb<0) { continue; }
            for (int row=0;row<layout_.nrow;++row)
                { local[k][lb*layout_.nrow+row]=global_c[k][band*orbitals+layout_.local2global_row(row)]; }
        }
        // Fresh primal graph at EACH sample, never a polynomial assembled from
        // stage-returned C1/C2 or a phase-density derivative oracle.
        auto density=module_rt::build_all_k_candidate_phase_density(*reference.input,cell_,reference.source->reference_charge(),
            *reference.h_reference_ry,reference.grid,layout_,reference.k_direct,reference.full_weights,local,point.vector_potential_ha,
            reference.density_policy,reference.target_nelec);
        const auto pp=elecstate::DensitySnapshotPseudopotential::NormConserving;
        const auto potential=elecstate::evaluate_pbe_hxc_snapshot(*density.charge,cell_,pp,0);
        std::vector<double> delta(potential.hxc_ry.nc);
        for (int ir=0;ir<potential.hxc_ry.nc;++ir)
            { delta[ir]=potential.hxc_ry(0,ir)-reference.source->effective_potential_ry()(0,ir)+reference.source->fixed_potential_ry()(0,ir); }
        auto h=integrate(delta);
        h->add(*reference.h_reference_ry);
        for (int j=0;j<3;++j)
            { h->add_value_intersection(*reference.field_connection[j],2*(point.electric_field_ha[j]-reference.field_cache->electric_field_ha[j])); }
        std::vector<std::vector<std::complex<double>>> out(2);
        for (int k=0;k<2;++k)
        {
            auto b=independent_stage_fold(*h,reference.k_direct[k],point)[0];
            for(auto& value:b) { value*=.5; }
            auto ub=stage_test_product(orbitals,orbitals,orbitals,roots[k].inverse_root,b);
            const auto ubu=stage_test_product(orbitals,orbitals,orbitals,ub,roots[k].inverse_root);
            const auto ru=stage_test_product(orbitals,orbitals,orbitals,roots[k].derivatives[1],roots[k].inverse_root);
            std::vector<std::complex<double>> f(orbitals*orbitals);
            for(std::size_t i=0;i<f.size();++i) { f[i]=std::complex<double>(0,-1)*ubu[i]+ru[i]; }
            if(generators) { out[k]=std::move(f); continue; }
            const int m=reference.selected[k].size();
            auto action=stage_test_product(orbitals,orbitals,m,f,q[k]);
            std::vector<std::complex<double>> gram(m*m,0.0);
            std::vector<std::complex<double>> projected(m*m,0.0);
            for(int col=0;col<m;++col) for(int row=0;row<m;++row) for(int i=0;i<orbitals;++i)
            {
                gram[row+m*col]+=std::conj(q[k][i+orbitals*row])*q[k][i+orbitals*col];
                projected[row+m*col]+=std::conj(q[k][i+orbitals*row])*action[i+orbitals*col];
            }
            std::vector<std::complex<double>> inverse(m*m,0.0);
            if(m==1) { inverse[0]=1.0/gram[0]; }
            else
            {
                const auto determinant=gram[0]*gram[3]-gram[1]*gram[2];
                inverse[0]=gram[3]/determinant; inverse[3]=gram[0]/determinant;
                inverse[1]=-gram[1]/determinant; inverse[2]=-gram[2]/determinant;
            }
            const auto small=stage_test_product(m,m,m,inverse,projected);
            const auto vertical=stage_test_product(orbitals,m,m,q[k],small);
            for(std::size_t i=0;i<action.size();++i) { action[i]-=vertical[i]; }
            out[k]=std::move(action);
        }
        return out;
    }

    std::vector<std::vector<std::complex<double>>> independent_stage_rhs(
        const SyntheticStageData& data,const module_rt::AllKCandidateStagePoint& point,
        const std::vector<std::vector<std::complex<double>>>& q)
    {
        return independent_stage_primal(data.reference,point,q,false);
    }

    void run_whole_stage_fd(const module_rt::CandidateDensityPolicy policy,const bool driven)
    {
        auto data=synthetic_stage(policy);
        auto& reference=data->reference;
        module_rt::AllKCandidateStagePoint point;
        point.time_ha=.37;
        if(driven)
        {
            point.vector_potential_ha=ModuleBase::Vector3<double>(.13,-.07,.09);
            point.electric_field_ha=ModuleBase::Vector3<double>(.017,.023,-.011);
            point.field_first_ha=ModuleBase::Vector3<double>(.009,-.007,.005);
            point.field_second_ha=ModuleBase::Vector3<double>(-.004,.003,.006);
        }
        const BridgeChargeCopy before(data->charges->reference);
        const auto href_before=global_values(*data->hamiltonian);
        const auto overlap_before=global_values(*data->overlap);
        const auto q_before=data->q;
        const auto ids=XC_Functional::get_func_id();
        const double energy=elecstate::H_Hartree_pw::hartree_energy;
        module_rt::AllKCandidateStageSettings settings;
        const auto stage=module_rt::evaluate_all_k_candidate_stage(reference,point,data->q,.04,20,settings);
        const auto f0=independent_stage_rhs(*data,point,data->q);
        const auto norm_list=[](const std::vector<std::vector<std::complex<double>>>& values) {
            double total=0;
            for(const auto& k:values) for(const auto value:k) { total=std::hypot(total,std::abs(value)); }
            return total;
        };
        const auto error_list=[&](const std::vector<std::vector<std::complex<double>>>& first,
                                  const std::vector<std::vector<std::complex<double>>>& second) {
            auto delta=first;
            for(std::size_t k=0;k<delta.size();++k) for(std::size_t i=0;i<delta[k].size();++i) { delta[k][i]-=second[k][i]; }
            return norm_list(delta);
        };
        EXPECT_LT(error_list(stage.f,f0),2e-10);
        EXPECT_EQ(stage.report.matrix_replications,20); // 10 per k.
        EXPECT_EQ(stage.report.density_integrations,4);
        EXPECT_EQ(stage.report.potential_integrations,4);
        EXPECT_LE(stage.report.primal_clock_density_residual,settings.consistency_tolerance);
        EXPECT_LE(stage.report.primal_fixed_density_residual,settings.consistency_tolerance);
        EXPECT_LE(stage.report.primal_clock_generator_residual,settings.consistency_tolerance);
        for(const double residual:stage.report.defect_tangent_residual) { EXPECT_LE(residual,settings.tangent_tolerance); }
        const std::vector<const module_rt::CandidateCoefficientBlocks*> exports{
            &stage.full_c0,&stage.full_clock_c1,&stage.full_clock_c2,&stage.full_fixed_time_c1,&stage.full_corrected_c1};
        for(int k=0;k<2;++k) for(int band=0;band<orbitals;++band)
        {
            if(reference.full_weights(k,band)>0) { continue; }
            const int lb=layout_.global2local_col(band);
            if(lb<0) { continue; }
            for(const auto* packet:exports) for(int row=0;row<layout_.nrow;++row)
                { EXPECT_EQ((*packet)[k][lb*layout_.nrow+row],std::complex<double>(0,0)); }
        }
        for(int k=0;k<2;++k)
        {
            const int m=reference.selected[k].size();
            const auto correction=stage_test_product(orbitals,orbitals,m,stage.metric[k].inverse_root,stage.defect[k]);
            for(int col=0;col<m;++col)
            {
                const int lb=layout_.global2local_col(reference.selected[k][col]);
                if(lb<0) { continue; }
                for(int row=0;row<layout_.nrow;++row)
                {
                    const int global_row=layout_.local2global_row(row);
                    const auto expected=stage.full_clock_c1[k][lb*layout_.nrow+row]-.04*.04*correction[global_row+orbitals*col];
                    EXPECT_NEAR(std::abs(stage.full_corrected_c1[k][lb*layout_.nrow+row]-expected),0.0,2e-12);
                }
            }
        }
        double gram_deviation=0;
        for(int k=0;k<2;++k)
        {
            const int m=reference.selected[k].size();
            for(int col=0;col<m;++col) for(int row=0;row<m;++row)
            {
                std::complex<double> g=0;
                for(int i=0;i<orbitals;++i) { g+=std::conj(data->q[k][i+orbitals*row])*data->q[k][i+orbitals*col]; }
                if(row==col) { g-=1.0; }
                gram_deviation=std::max(gram_deviation,std::abs(g));
            }
        }
        EXPECT_GT(gram_deviation,.02);
        const auto shifted=[&](const double step,const bool clock,const std::vector<std::vector<std::complex<double>>>& direction) {
            auto next=point;
            if(clock)
            {
                next.time_ha+=step;
                next.vector_potential_ha=point.vector_potential_ha-point.electric_field_ha*step
                    -point.field_first_ha*(.5*step*step)-point.field_second_ha*(step*step*step/6);
                next.electric_field_ha=point.electric_field_ha+point.field_first_ha*step+point.field_second_ha*(.5*step*step);
                next.field_first_ha=point.field_first_ha+point.field_second_ha*step;
            }
            auto q=data->q;
            for(std::size_t k=0;k<q.size();++k) for(std::size_t i=0;i<q[k].size();++i) { q[k][i]+=step*direction[k][i]; }
            return independent_stage_rhs(*data,next,q);
        };
        auto no_direction=data->q;
        for(auto& k:no_direction) { std::fill(k.begin(),k.end(),std::complex<double>(0,0)); }
        const double signal[]={norm_list(stage.a),norm_list(stage.b),norm_list(stage.ja),norm_list(stage.defect)};
        EXPECT_GT(signal[3],1e-6);
        const double epsilons[]={.008,.004,.002};
        double last[5]={0,0,0,0,0};
        for(const double epsilon:epsilons)
        {
            const auto plus=shifted(epsilon,true,f0);
            const auto minus=shifted(-epsilon,true,f0);
            const auto ja_plus=shifted(epsilon,false,stage.a);
            const auto ja_minus=shifted(-epsilon,false,stage.a);
            const auto time_plus=shifted(epsilon,true,no_direction);
            const auto time_minus=shifted(-epsilon,true,no_direction);
            const auto space_plus=shifted(epsilon,false,f0);
            const auto space_minus=shifted(-epsilon,false,f0);
            auto a_fd=f0;
            auto b_fd=f0;
            auto ja_fd=f0;
            auto d_fd=f0;
            auto split_a=f0;
            for(std::size_t k=0;k<f0.size();++k) for(std::size_t i=0;i<f0[k].size();++i)
            {
                a_fd[k][i]=(plus[k][i]-minus[k][i])/(2*epsilon);
                b_fd[k][i]=(plus[k][i]-2.0*f0[k][i]+minus[k][i])/(epsilon*epsilon);
                ja_fd[k][i]=(ja_plus[k][i]-ja_minus[k][i])/(2*epsilon);
                d_fd[k][i]=ja_fd[k][i]/12.0-b_fd[k][i]/24.0;
                split_a[k][i]=(time_plus[k][i]-time_minus[k][i]+space_plus[k][i]-space_minus[k][i])/(2*epsilon);
            }
            last[0]=error_list(a_fd,stage.a); last[1]=error_list(b_fd,stage.b);
            last[2]=error_list(ja_fd,stage.ja); last[3]=error_list(d_fd,stage.defect);
            last[4]=error_list(split_a,stage.a);
            std::cout<<std::setprecision(17)<<"WHOLE_STAGE basis="<<orbitals<<" occupied="<<orbitals-1
                <<" policy="<<static_cast<int>(policy)<<" driven="<<driven<<" epsilon="<<epsilon
                <<" a="<<last[0]<<" b="<<last[1]<<" ja="<<last[2]<<" D="<<last[3]<<" split="<<last[4]
                <<" signals="<<signal[0]<<","<<signal[1]<<","<<signal[2]<<","<<signal[3]<<std::endl;
        }
        for(int j=0;j<4;++j) { EXPECT_LT(last[j],2e-4*signal[j]+1e-8); }
        EXPECT_LT(last[4],2e-4*signal[0]+1e-8);
        if(driven)
        {
            auto only_first=stage.a;
            std::fill(only_first[1].begin(),only_first[1].end(),std::complex<double>(0,0));
            const double epsilon=.002;
            const auto plus=shifted(epsilon,false,only_first);
            const auto minus=shifted(-epsilon,false,only_first);
            double cross=0;
            for(std::size_t i=0;i<plus[1].size();++i) { cross=std::hypot(cross,std::abs((plus[1][i]-minus[1][i])/(2*epsilon))); }
            std::cout<<"WHOLE_STAGE cross_k_feedback basis="<<orbitals<<" policy="<<static_cast<int>(policy)<<" norm="<<cross<<std::endl;
            EXPECT_GT(cross,1e-8);
        }
        EXPECT_EQ(data->q,q_before);
        before.expect_unchanged(data->charges->reference);
        EXPECT_EQ(global_values(*data->hamiltonian),href_before);
        EXPECT_EQ(global_values(*data->overlap),overlap_before);
        EXPECT_EQ(XC_Functional::get_func_id(),ids);
        EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy,energy);
        if(policy==module_rt::CandidateDensityPolicy::LegacyNormalized)
            { EXPECT_NEAR(stage.density.final_electron_count,reference.target_nelec,2e-12); }
    }

    module_rt::AllKCandidateStagePoint joint_clock_point(const double time) const
    {
        const double s=time-.37;
        module_rt::AllKCandidateStagePoint point;
        point.time_ha=time;
        const ModuleBase::Vector3<double> a0(.13,-.07,.09);
        const ModuleBase::Vector3<double> e0(.017,.023,-.011);
        const ModuleBase::Vector3<double> e1(.009,-.007,.005);
        const ModuleBase::Vector3<double> e2(-.004,.003,.006);
        point.vector_potential_ha=a0-e0*s-e1*(.5*s*s)-e2*(s*s*s/6);
        point.electric_field_ha=e0+e1*s+e2*(.5*s*s);
        point.field_first_ha=e1+e2*s;
        point.field_second_ha=e2;
        return point;
    }

    double joint_norm(const module_rt::AllKPtBlocks& values) const
    {
        double result=0;
        for(const auto& block:values) for(const auto value:block) { result=std::hypot(result,std::abs(value)); }
        return result;
    }

    std::vector<std::complex<double>> joint_gram(const std::vector<std::complex<double>>& q,const int m) const
    {
        std::vector<std::complex<double>> result(m*m,0.0);
        for(int col=0;col<m;++col) for(int row=0;row<m;++row) for(int i=0;i<orbitals;++i)
            { result[row+m*col]+=std::conj(q[i+orbitals*row])*q[i+orbitals*col]; }
        return result;
    }

    module_rt::AllKPtBlocks joint_projector(const module_rt::AllKPtBlocks& q) const
    {
        module_rt::AllKPtBlocks result(q.size());
        for(std::size_t k=0;k<q.size();++k)
        {
            const int m=q[k].size()/orbitals;
            const auto g=joint_gram(q[k],m);
            std::vector<std::complex<double>> inverse(m*m,0.0);
            if(m==1) { inverse[0]=1.0/g[0]; }
            else
            {
                const auto determinant=g[0]*g[3]-g[1]*g[2];
                inverse[0]=g[3]/determinant; inverse[1]=-g[1]/determinant;
                inverse[2]=-g[2]/determinant; inverse[3]=g[0]/determinant;
            }
            const auto qg=stage_test_product(orbitals,m,m,q[k],inverse);
            result[k].assign(orbitals*orbitals,0.0);
            for(int col=0;col<orbitals;++col) for(int row=0;row<orbitals;++row)
                for(int band=0;band<m;++band)
                    { result[k][row+orbitals*col]+=qg[row+orbitals*band]*std::conj(q[k][col+orbitals*band]); }
        }
        return result;
    }

    // A fresh primal observation, independent of stage-returned C/time jets.
    // It has the physical Raw/Legacy density, not only a subspace projector.
    std::vector<double> joint_density(const SyntheticStageData& data,const double time,
                                     const module_rt::AllKPtBlocks& q)
    {
        const auto point=joint_clock_point(time);
        const auto& ref=data.reference;
        std::vector<std::vector<std::complex<double>>> local(2,
            std::vector<std::complex<double>>(layout_.nrow*layout_.ncol_bands,0.0));
        for(int k=0;k<2;++k)
        {
            const auto s=independent_stage_fold(*data.overlap,ref.k_direct[k],point);
            const auto root=module_rt::metric_root_jet(orbitals,s,module_rt::MetricRootJetSettings());
            const int m=ref.selected[k].size();
            const auto c=stage_test_product(orbitals,orbitals,m,root.inverse_root,q[k]);
            for(int band=0;band<m;++band)
            {
                const int lb=layout_.global2local_col(ref.selected[k][band]);
                if(lb<0) { continue; }
                for(int row=0;row<layout_.nrow;++row)
                    { local[k][lb*layout_.nrow+row]=c[layout_.local2global_row(row)+orbitals*band]; }
            }
        }
        auto density=module_rt::build_all_k_candidate_phase_density(*ref.input,cell_,data.source.reference_charge(),
            *data.hamiltonian,grid_.get(),layout_,ref.k_direct,ref.full_weights,local,point.vector_potential_ha,
            ref.density_policy,ref.target_nelec);
        return std::vector<double>(density.charge->rho[0],density.charge->rho[0]+density.charge->nrxx);
    }

    double joint_rho_norm(const std::vector<double>& rho) const
    {
        double squared=0;
        for(const double value:rho) { squared+=value*value; }
        Parallel_Reduce::reduce_all(squared);
        return std::sqrt(cell_.omega/(mesh*mesh*mesh)*squared);
    }

    double joint_error(module_rt::AllKPtBlocks left,const module_rt::AllKPtBlocks& right) const
    {
        for(std::size_t k=0;k<left.size();++k) for(std::size_t i=0;i<left[k].size();++i) { left[k][i]-=right[k][i]; }
        return joint_norm(left);
    }

    struct JointObservation
    {
        module_rt::AllKPtBlocks q;
        module_rt::AllKPtBlocks projector;
        std::vector<double> rho;
        std::array<double,3> scale;
    };

    JointObservation joint_observe(const SyntheticStageData& data,const double time,const module_rt::AllKPtBlocks& q)
    {
        JointObservation out;
        out.q=q; out.projector=joint_projector(q); out.rho=joint_density(data,time,q);
        out.scale={{std::max(1.0,joint_norm(q)),std::max(1.0,joint_norm(out.projector)),
                    std::max(1.0,joint_rho_norm(out.rho))}};
        return out;
    }

    std::array<double,3> joint_observation_error(const JointObservation& a,const JointObservation& b) const
    {
        auto delta=a.rho;
        for(std::size_t i=0;i<delta.size();++i) { delta[i]-=b.rho[i]; }
        return {{joint_error(a.q,b.q),joint_error(a.projector,b.projector),joint_rho_norm(delta)}};
    }

    void joint_print_q(const char* name,const int policy,const int intervals,const int node,const double time,
                       const module_rt::AllKPtBlocks& q) const
    {
        if(rank_!=0) { return; }
        std::cout<<std::setprecision(17)<<name<<" policy="<<policy<<" N="<<intervals<<" node="<<node<<" time_au="<<time<<" q=";
        for(std::size_t k=0;k<q.size();++k) for(const auto value:q[k])
            { std::cout<<k<<":"<<value.real()<<","<<value.imag()<<";"; }
        std::cout<<std::endl;
    }

    std::vector<module_rt::AllKPtBlocks> joint_rk4_reference(const SyntheticStageData& data,const int intervals)
    {
        const double t0=.37;
        const double total=1.28;
        const double h=total/intervals;
        std::vector<module_rt::AllKPtBlocks> nodes;
        auto q=data.q; nodes.push_back(q);
        joint_print_q("JOINT_REFERENCE_NODE",static_cast<int>(data.reference.density_policy),intervals,0,t0,q);
        const auto affine=[](module_rt::AllKPtBlocks state,const module_rt::AllKPtBlocks& direction,const double weight) {
            for(std::size_t k=0;k<state.size();++k) for(std::size_t i=0;i<state[k].size();++i) { state[k][i]+=weight*direction[k][i]; }
            return state;
        };
        for(int j=0;j<intervals;++j)
        {
            // Independent manual primal RHS; no response jets, stage solver,
            // Gram projection/repair of the state, or oracle-seeded trajectory.
            const double time=t0+total*j/intervals;
            const double half=t0+total*(j+.5)/intervals;
            const double right=t0+total*(j+1)/intervals;
            const auto a=independent_stage_rhs(data,joint_clock_point(time),q);
            const auto b=independent_stage_rhs(data,joint_clock_point(half),affine(q,a,.5*h));
            const auto c=independent_stage_rhs(data,joint_clock_point(half),affine(q,b,.5*h));
            const auto d=independent_stage_rhs(data,joint_clock_point(right),affine(q,c,h));
            for(std::size_t k=0;k<q.size();++k) for(std::size_t i=0;i<q[k].size();++i)
                { q[k][i]+=h*(a[k][i]+2.0*b[k][i]+2.0*c[k][i]+d[k][i])/6.0; }
            if(!std::isfinite(joint_norm(q))) { throw std::runtime_error("Independent RK4 nonfinite state"); }
            nodes.push_back(q);
            joint_print_q("JOINT_REFERENCE_NODE",static_cast<int>(data.reference.density_policy),intervals,j+1,right,q);
        }
        return nodes;
    }

    void run_joint_global_order(const module_rt::CandidateDensityPolicy policy)
    {
        // Predeclared engineering gate: fixed model/T/h, sampled-node maxima.
        // The floor is a resolution diagnostic, not a rigorous error bound.
        const double t0=.37;
        const double total=1.28;
        const int counts[]={8,16,32};
        const int ref_coarse=1024;
        const int ref_fine=2048;
        const double reference_quality=1e-10;
        const double resolution_multiplier=20.0;
        const double roundoff_factor=64.0*std::numeric_limits<double>::epsilon()*(ref_coarse+ref_fine);
        const double lower_order[]={1.7,3.5};
        const double upper_order[]={2.3,4.5};
        auto data=synthetic_stage(policy);
        const int p=static_cast<int>(policy);
        const StageSourceCopy source_before(*data);
        const BridgeChargeCopy charge_before(data->charges->reference);
        const auto href_before=global_values(*data->hamiltonian);
        const auto s_before=global_values(*data->overlap);
        std::array<std::vector<double>,3> d_before;
        for(int j=0;j<3;++j) { d_before[j]=global_values(*data->connection[j]); }
        const auto ids=XC_Functional::get_func_id();
        const double energy=elecstate::H_Hartree_pw::hartree_energy;
        const auto coarse=joint_rk4_reference(*data,ref_coarse);
        const auto fine=joint_rk4_reference(*data,ref_fine);
        std::array<double,3> refinement{{0,0,0}};
        std::array<double,3> ref_scale{{1,1,1}};
        std::array<double,3> normalized_refinement{{0,0,0}};
        double reference_gram_drift=0;
        std::vector<JointObservation> matched;
        // Check ALL matching 1025 reference nodes, not just the endpoint or
        // the 33 nodes later used by the integration-method comparison.
        for(int node=0;node<=ref_coarse;++node)
        {
            const double time=t0+total*node/ref_coarse;
            const auto low=joint_observe(*data,time,coarse[node]);
            auto high=joint_observe(*data,time,fine[2*node]);
            const auto delta=joint_observation_error(low,high);
            for(std::size_t k=0;k<high.q.size();++k)
            {
                const int m=data->reference.selected[k].size();
                const auto initial=joint_gram(data->q[k],m);
                const auto actual=joint_gram(high.q[k],m);
                double difference=0;
                double scale=0;
                for(std::size_t i=0;i<initial.size();++i)
                    { difference=std::hypot(difference,std::abs(actual[i]-initial[i])); scale=std::hypot(scale,std::abs(initial[i])); }
                reference_gram_drift=std::max(reference_gram_drift,difference/std::max(1.0,scale));
            }
            for(int o=0;o<3;++o)
            {
                refinement[o]=std::max(refinement[o],delta[o]);
                ref_scale[o]=std::max(ref_scale[o],high.scale[o]);
                normalized_refinement[o]=std::max(normalized_refinement[o],delta[o]/high.scale[o]);
            }
            if(node%(ref_coarse/counts[2])==0) { matched.push_back(std::move(high)); }
            if(rank_==0) { std::cout<<std::setprecision(17)<<"JOINT_REFERENCE_GAP policy="<<p<<" node="<<node
                <<" q="<<delta[0]<<" projector="<<delta[1]<<" rho="<<delta[2]<<std::endl; }
        }
        std::array<double,3> floor;
        bool reference_passed=true;
        for(int o=0;o<3;++o)
        {
            floor[o]=std::max(refinement[o],roundoff_factor*ref_scale[o]);
            reference_passed=reference_passed && std::isfinite(normalized_refinement[o])
                && normalized_refinement[o]<=reference_quality;
            if(rank_==0) { std::cout<<std::setprecision(17)<<"JOINT_REFERENCE_QUALITY policy="<<p<<" observable="<<o
                <<" max_gap="<<refinement[o]<<" normalized_gap="<<normalized_refinement[o]<<" scale="<<ref_scale[o]
                <<" floor="<<floor[o]<<" quality_tolerance="<<reference_quality<<std::endl; }
        }
        ASSERT_TRUE(reference_passed)<<"Reference gate failed; do not run/accept method orders";
        if(rank_==0) { std::cout<<std::setprecision(17)<<"JOINT_REFERENCE_GRAM policy="<<p
            <<" max_initial_gram_drift="<<reference_gram_drift<<" repair=0"<<std::endl; }
        ASSERT_EQ(matched.size(),33u);
        std::vector<int> occupied;
        for(const auto& selected:data->reference.selected) { occupied.push_back(selected.size()); }
        module_rt::AllKCandidateStageSettings stage_settings;
        module_rt::AllKPtMidpointSettings solver_settings;
        std::array<std::array<std::array<double,3>,3>,2> errors{};
        std::array<std::array<bool,3>,2> complete{};
        for(int method=0;method<2;++method) for(int level=0;level<3;++level)
        {
            const int intervals=counts[level]; const double h=total/intervals;
            auto left=data->q;
            int calls=0;
            int failed_step=0;
            int accepted=0;
            std::array<double,3> maximum{{0,0,0}};
            std::array<double,3> last{{0,0,0}};
            double max_equation=0;
            double max_gram=0;
            const char* label=method==0?"raw_pt":"full_d";
            const char* node_label=method==0?"JOINT_RAW_NODE":"JOINT_FULL_D_NODE";
            joint_print_q(node_label,p,intervals,0,t0,left);
            for(int step=1;step<=intervals;++step)
            {
                const auto point=joint_clock_point(t0+total*(step-.5)/intervals);
                const module_rt::AllKPtStageCallback provider=[&](const module_rt::AllKPtBlocks& midpoint) {
                    ++calls;
                    auto stage=module_rt::evaluate_all_k_candidate_stage(data->reference,point,midpoint,h,
                        1000+32*calls,stage_settings);
                    module_rt::AllKPtStageResult result; result.success=true;
                    // Both methods use the SAME positive h stage; raw selects f.
                    result.modified_velocity=method==0?std::move(stage.f):std::move(stage.modified);
                    return result;
                };
                try
                {
                    const auto solved=module_rt::solve_all_k_pt_midpoint(layout_,orbitals,occupied,left,h,provider,solver_settings);
                    auto midpoint=left;
                    for(std::size_t k=0;k<left.size();++k) for(std::size_t i=0;i<left[k].size();++i)
                        { midpoint[k][i]=.5*left[k][i]+.5*solved.endpoint[k][i]; }
                    const auto fresh=module_rt::evaluate_all_k_candidate_stage(data->reference,point,midpoint,h,2000000,stage_settings);
                    const auto& velocity=method==0?fresh.f:fresh.modified;
                    auto residual=left;
                    for(std::size_t k=0;k<left.size();++k) for(std::size_t i=0;i<left[k].size();++i)
                        { residual[k][i]=solved.endpoint[k][i]-left[k][i]-h*velocity[k][i]; }
                    const double equation=joint_norm(residual)/std::max(1.0,joint_norm(left)+joint_norm(solved.endpoint)+h*joint_norm(velocity));
                    double gram_error=0;
                    for(std::size_t k=0;k<left.size();++k)
                    {
                        auto g=joint_gram(solved.endpoint[k],occupied[k]);
                        const auto initial=joint_gram(data->q[k],occupied[k]);
                        double delta=0;
                        double scale=0;
                        for(std::size_t i=0;i<g.size();++i)
                            { delta=std::hypot(delta,std::abs(g[i]-initial[i])); scale=std::hypot(scale,std::abs(initial[i])); }
                        gram_error=std::max(gram_error,delta/std::max(1.0,scale));
                    }
                    if(!solved.report.fresh_verified || !std::isfinite(equation) || equation>solver_settings.equation_tolerance
                        || !std::isfinite(gram_error) || gram_error>solver_settings.gram_tolerance)
                        { throw std::runtime_error("Independent fresh original-equation/Gram gate failed"); }
                    left=solved.endpoint; ++accepted;
                    const double time=t0+total*step/intervals;
                    // Preserve the accepted state even if a later observation
                    // fails; observation failure must not erase its prefix.
                    joint_print_q(node_label,p,intervals,step,time,left);
                    const auto observation=joint_observe(*data,time,left);
                    last=joint_observation_error(observation,matched[step*(counts[2]/intervals)]);
                    for(int o=0;o<3;++o) { maximum[o]=std::max(maximum[o],last[o]); }
                    max_equation=std::max(max_equation,equation); max_gram=std::max(max_gram,gram_error);
                    if(rank_==0) { std::cout<<std::setprecision(17)<<"JOINT_NODE_METRICS policy="<<p<<" method="<<label
                        <<" N="<<intervals<<" node="<<step<<" q="<<last[0]<<" projector="<<last[1]<<" rho="<<last[2]
                        <<" q_norm="<<joint_norm(left)<<" equation="<<equation<<" gram="<<gram_error
                        <<" calls="<<calls<<std::endl; }
                    const auto& reference_node=matched[step*(counts[2]/intervals)];
                    if(rank_==0) for(std::size_t k=0;k<left.size();++k)
                    {
                        std::cout<<std::setprecision(17)<<"JOINT_K_NODE_METRICS policy="<<p<<" method="<<label
                            <<" N="<<intervals<<" node="<<step<<" k="<<k
                            <<" projector="<<joint_error({observation.projector[k]},{reference_node.projector[k]})
                            <<" q_norm="<<joint_norm({left[k]})<<" reference_q_norm="<<joint_norm({reference_node.q[k]})<<std::endl;
                    }
                }
                catch(const std::exception& error)
                {
                    failed_step=step;
                    if(rank_==0) { std::cout<<"JOINT_TRACE_FAILURE policy="<<p<<" method="<<label<<" N="<<intervals
                        <<" failed_step="<<step<<" accepted_prefix="<<accepted<<" calls="<<calls<<" error="<<error.what()<<std::endl; }
                    ADD_FAILURE()<<"Joint trace failed; accepted prefix retained: "<<label<<" policy="<<p<<" N="<<intervals<<" step="<<step;
                    break;
                }
            }
            complete[method][level]=failed_step==0;
            errors[method][level]=maximum;
            if(rank_==0) { std::cout<<std::setprecision(17)<<"JOINT_TRACE_SUMMARY policy="<<p<<" method="<<label
                <<" N="<<intervals<<" h_au="<<h<<" T_au="<<total<<" complete="<<(failed_step==0)
                <<" accepted_nodes="<<accepted+1<<" failed_step="<<failed_step<<" scope="<<(failed_step==0?"full_sampled_grid":"accepted_prefix")
                <<" max_q="<<maximum[0]<<" max_projector="<<maximum[1]<<" max_rho="<<maximum[2]
                <<" final_q="<<last[0]<<" final_projector="<<last[1]<<" final_rho="<<last[2]
                <<" max_equation="<<max_equation<<" max_gram="<<max_gram<<" calls="<<calls<<std::endl; }
        }
        int resolved_count=0;
        int unresolved_count=0;
        for(int method=0;method<2;++method) for(int level=1;level<3;++level) for(int o=0;o<3;++o)
        {
            const double old=errors[method][level-1][o];
            const double fine_error=errors[method][level][o];
            const bool resolved=complete[method][level-1] && complete[method][level]
                && std::isfinite(old) && std::isfinite(fine_error) && old>resolution_multiplier*floor[o]
                && fine_error>resolution_multiplier*floor[o];
            const double order=resolved?std::log(old/fine_error)/std::log(2.0):std::numeric_limits<double>::quiet_NaN();
            if(resolved) { ++resolved_count; } else { ++unresolved_count; }
            if(rank_==0) { std::cout<<std::setprecision(17)<<"JOINT_ORDER policy="<<p<<" method="<<(method==0?"raw_pt":"full_d")
                <<" observable="<<o<<" N_coarse="<<counts[level-1]<<" N_fine="<<counts[level]
                <<" old_error="<<old<<" fine_error="<<fine_error<<" floor="<<floor[o]
                <<" resolved="<<resolved<<" order="<<order<<" lower="<<lower_order[method]<<" upper="<<upper_order[method]<<std::endl; }
            if(resolved) { EXPECT_GE(order,lower_order[method]); EXPECT_LE(order,upper_order[method]); }
            // Unresolved rows stay explicit and do NOT constitute an order pass.
        }
        if(rank_==0) { std::cout<<"JOINT_ORDER_COVERAGE policy="<<p<<" resolved="<<resolved_count
            <<" unresolved="<<unresolved_count<<" all_observable_pairs_accepted="<<(unresolved_count==0)<<std::endl; }
        EXPECT_EQ(data->q,fine.front()); source_before.expect_unchanged(*data);
        charge_before.expect_unchanged(data->charges->reference);
        EXPECT_EQ(global_values(*data->hamiltonian),href_before); EXPECT_EQ(global_values(*data->overlap),s_before);
        for(int j=0;j<3;++j) { EXPECT_EQ(global_values(*data->connection[j]),d_before[j]); }
        EXPECT_EQ(XC_Functional::get_func_id(),ids); EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy,energy);
    }

    void run_joint_single_step(const module_rt::CandidateDensityPolicy policy)
    {
        auto data=synthetic_stage(policy);
        const auto left=data->q;
        const auto href_before=global_values(*data->hamiltonian);
        const auto overlap_before=global_values(*data->overlap);
        const BridgeChargeCopy charge_before(data->charges->reference);
        const StageSourceCopy source_before(*data);
        std::array<std::vector<double>,3> d_before;
        for(int j=0;j<3;++j) { d_before[j]=global_values(*data->connection[j]); }
        const auto ids=XC_Functional::get_func_id();
        const double energy=elecstate::H_Hartree_pw::hartree_energy;
        const auto point=joint_clock_point(.37); // Left .35, midpoint .37, right .39.
        const double h=.04;
        module_rt::AllKCandidateStageSettings stage_settings;
        module_rt::AllKPtMidpointSettings solver_settings;
        std::vector<int> occupied;
        for(const auto& bands:data->reference.selected) { occupied.push_back(bands.size()); }
        int calls=0;
        std::string provider_error;
        const module_rt::AllKPtStageCallback provider=[&](const module_rt::AllKPtBlocks& midpoint) {
            ++calls;
            module_rt::AllKPtStageResult result;
            try
            {
                const int tag=1000+32*calls;
                auto stage=module_rt::evaluate_all_k_candidate_stage(data->reference,point,midpoint,h,tag,stage_settings);
                result.modified_velocity=std::move(stage.modified);
                result.success=true;
            }
            catch(const std::exception& error) { provider_error=error.what(); throw; }
            return result;
        };
        module_rt::AllKPtMidpointResult solved;
        try { solved=module_rt::solve_all_k_pt_midpoint(layout_,orbitals,occupied,left,h,provider,solver_settings); }
        catch(const std::exception& error)
        {
            ADD_FAILURE()<<"JOINT_SINGLE failed basis="<<orbitals<<" policy="<<static_cast<int>(policy)
                <<" calls="<<calls<<" solver="<<error.what()<<" provider="<<provider_error;
            return;
        }
        int least=calls;
        int most=calls;
        Parallel_Reduce::reduce_min(least);
        Parallel_Reduce::reduce_max(most);
        EXPECT_EQ(least,most);
        EXPECT_EQ(calls,solved.report.stage_evaluations);
        EXPECT_TRUE(solved.report.fresh_verified);
        EXPECT_GE(solved.report.fresh_evaluations,1);
        auto midpoint=left;
        for(std::size_t k=0;k<left.size();++k) for(std::size_t i=0;i<left[k].size();++i)
            { midpoint[k][i]=.5*left[k][i]+.5*solved.endpoint[k][i]; }
        const auto fresh=module_rt::evaluate_all_k_candidate_stage(data->reference,point,midpoint,h,2000000,stage_settings);
        auto equation=left;
        double largest_equation=0;
        double largest_gram=0;
        for(std::size_t k=0;k<left.size();++k)
        {
            for(std::size_t i=0;i<left[k].size();++i)
                { equation[k][i]=solved.endpoint[k][i]-left[k][i]-h*fresh.modified[k][i]; }
            const module_rt::AllKPtBlocks l{left[k]};
            const module_rt::AllKPtBlocks e{solved.endpoint[k]};
            const module_rt::AllKPtBlocks v{fresh.modified[k]};
            const module_rt::AllKPtBlocks residual{equation[k]};
            const double scale=std::max(1.0,joint_norm(l)+joint_norm(e)+h*joint_norm(v));
            largest_equation=std::max(largest_equation,joint_norm(residual)/scale);
            auto g=joint_gram(solved.endpoint[k],occupied[k]);
            const auto initial=joint_gram(left[k],occupied[k]);
            double norm=0;
            double reference=0;
            for(std::size_t i=0;i<g.size();++i)
            {
                norm=std::hypot(norm,std::abs(g[i]-initial[i]));
                reference=std::hypot(reference,std::abs(initial[i]));
            }
            largest_gram=std::max(largest_gram,norm/std::max(1.0,reference));
        }
        const double joint_scale=std::max(1.0,joint_norm(left)+joint_norm(solved.endpoint)+h*joint_norm(fresh.modified));
        const double joint_equation=joint_norm(equation)/joint_scale;
        EXPECT_LE(largest_equation,solver_settings.equation_tolerance);
        EXPECT_LE(joint_equation,solver_settings.equation_tolerance);
        EXPECT_LE(largest_gram,solver_settings.gram_tolerance);
        EXPECT_LE(solved.report.map.max_scaled,solver_settings.map_tolerance);
        EXPECT_LE(solved.report.map.joint_scaled,solver_settings.map_tolerance);
        EXPECT_EQ(data->q,left);
        EXPECT_EQ(global_values(*data->hamiltonian),href_before);
        EXPECT_EQ(global_values(*data->overlap),overlap_before);
        charge_before.expect_unchanged(data->charges->reference);
        source_before.expect_unchanged(*data);
        for(int j=0;j<3;++j) { EXPECT_EQ(global_values(*data->connection[j]),d_before[j]); }
        EXPECT_EQ(XC_Functional::get_func_id(),ids);
        EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy,energy);
        std::cout<<std::setprecision(17)<<"JOINT_SINGLE basis="<<orbitals<<" occupied="<<orbitals-1
            <<" policy="<<static_cast<int>(policy)<<" h="<<h<<" complete=1 calls="<<calls
            <<" iterations="<<solved.report.iterations<<" fresh="<<solved.report.fresh_evaluations
            <<" equation_max="<<largest_equation<<" equation_joint="<<joint_equation
            <<" gram="<<largest_gram<<" map="<<solved.report.map.max_scaled<<std::endl;
    }

    Input_para stage_input_;
    UnitCell cell_;
    Numerical_Orbital basis_;
    Grid_Driver neighbors_;
    Parallel_Orbitals layout_;
    std::unique_ptr<ModuleGint::GintInfo> grid_;
    std::vector<Translation> translations_;
    int rank_ = 0;
    int size_ = 1;
    int context_ = -1;
    int start_big_z_ = 0;
    int local_big_z_ = 0;
};

template<int BasisSize>
constexpr int GintVlFixture<BasisSize>::orbitals;

using GintVlTest = GintVlFixture<2>;
using GintVlMultiOccupiedTest = GintVlFixture<3>;

using RuntimeComplex = std::complex<double>;
using RuntimeMatrix = std::vector<RuntimeComplex>;

template <typename T>
struct RuntimeNativeValue
{
    static T make(const double value, const int, const int, const Translation&)
    {
        return T(value);
    }
};

template <>
struct RuntimeNativeValue<RuntimeComplex>
{
    static RuntimeComplex make(const double value, const int row, const int column, const Translation& r)
    {
        const double imaginary = r == Translation(0, 0, 0) ? 0.03 * (row - column) : 0.0;
        return RuntimeComplex(value, imaginary);
    }
};

void initialize_runtime_layout(Parallel_Orbitals& layout)
{
    // The runtime fingerprints the actual basis and wavefunction descriptors.
    // Gint alone does not initialize the latter, so initialize them explicitly.
    layout.nbands = orbitals;
    layout.nrow_bands = layout.nrow;
    layout.ncol_bands = layout.ncol;
    layout.nloc_wfc = layout.nloc;
    layout.nloc_Eij = layout.nloc;
    layout.set_desc_wfc_Eij(orbitals, orbitals, std::max(1, layout.nrow));
}

module_rt::ShgCompensationRuntimeIteration runtime_iteration(const int step, const int iteration = 1)
{
    module_rt::ShgCompensationRuntimeIteration result;
    result.stamp.electronic_step = step;
    result.stamp.source_version = static_cast<unsigned long long>(step) + 1;
    result.stamp.frame_epoch = 9;
    result.stamp.time = step;
    result.stamp.timestep = 1.0;
    result.stamp.identity = {81, orbitals, 19};
    result.scf_iteration = iteration;
    result.timestep_fs = ModuleBase::AU_to_FS;
    result.midpoint.time_ha = step - 0.5;
    return result;
}

module_rt::OutputDensityHProbeOptions runtime_probe_options()
{
    module_rt::OutputDensityHProbeOptions result;
    result.measurement_enabled = true;
    result.require_supported = true;
    return result;
}

RuntimeMatrix runtime_product(const RuntimeMatrix& a, const RuntimeMatrix& b)
{
    RuntimeMatrix result(orbitals * orbitals);
    for (int column = 0; column < orbitals; ++column)
    {
        for (int row = 0; row < orbitals; ++row)
        {
            for (int inner = 0; inner < orbitals; ++inner)
            {
                result[row + orbitals * column] += a[row + orbitals * inner] * b[inner + orbitals * column];
            }
        }
    }
    return result;
}

RuntimeMatrix runtime_pack(const RuntimeMatrix& global, const Parallel_Orbitals& layout)
{
    RuntimeMatrix result(layout.nloc);
    for (int column = 0; column < layout.ncol; ++column)
    {
        for (int row = 0; row < layout.nrow; ++row)
        {
            result[row + layout.nrow * column]
                = global[layout.local2global_row(row) + orbitals * layout.local2global_col(column)];
        }
    }
    return result;
}

hamilt::MatrixBlock<RuntimeComplex> runtime_block(RuntimeMatrix& values, const Parallel_Orbitals& layout)
{
    return {values.data(), static_cast<std::size_t>(layout.nrow),
            static_cast<std::size_t>(layout.ncol), layout.desc};
}

void expect_runtime_matrix(const RuntimeComplex* actual, const RuntimeMatrix& expected)
{
    double error = 0.0;
    double scale = 0.0;
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        error = std::hypot(error, std::abs(actual[i] - expected[i]));
        scale = std::hypot(scale, std::abs(expected[i]));
    }
    EXPECT_LT(error, 2e-9 * std::max(1.0, scale));
}

template <typename T>
struct RuntimeFrame
{
    using Native = hamilt::HContainer<T>;
    RuntimeFrame(const hamilt::HContainer<double>& source, const Parallel_Orbitals& layout)
    {
        trial.reset(new Native(&layout));
        for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
        {
            const auto& old = source.get_atom_pair(ip);
            for (int ir = 0; ir < old.get_R_size(); ++ir)
            {
                const hamilt::AtomPair<T> pair(old.get_atom_i(), old.get_atom_j(), old.get_R_index(ir), &layout);
                trial->insert_pair(pair);
            }
        }
        trial->allocate(nullptr, true);
        for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
        {
            const auto& old = source.get_atom_pair(ip);
            auto& fresh = trial->get_atom_pair(ip);
            for (int ir = 0; ir < old.get_R_size(); ++ir)
            {
                const auto r = old.get_R_index(ir);
                const auto* input = old.get_HR_values(ir).get_pointer();
                auto* output = fresh.get_HR_values(ir).get_pointer();
                for (int row = 0; row < layout.nrow; ++row)
                {
                    for (int column = 0; column < layout.ncol; ++column)
                    {
                        const int index = row * layout.ncol + column;
                        output[index] = RuntimeNativeValue<T>::make(input[index],
                            layout.local2global_row(row), layout.local2global_col(column), r);
                    }
                }
            }
        }
        original.assign(trial->get_wrapper(), trial->get_wrapper() + trial->get_nnr());
        overlap.reset(new Native(*trial));
        overlap->set_zero();
        auto* s0 = overlap->find_matrix(0, 0, Translation(0, 0, 0))->get_pointer();
        for (int row = 0; row < layout.nrow; ++row)
        {
            for (int column = 0; column < layout.ncol; ++column)
            {
                if (layout.local2global_row(row) == layout.local2global_col(column))
                {
                    s0[row * layout.ncol + column] = T(1.0);
                }
            }
        }
        for (auto& direction : connection)
        {
            direction.reset(new Native(*trial));
            direction->set_zero();
        }
        k_direct = {ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
                    ModuleBase::Vector3<double>(0.1, 0.05, 0.0)};
        lattice.Identity();
    }

    std::unique_ptr<module_rt::ShgCompensationRuntime<T>> make_owner(
        const Parallel_Orbitals& layout, const module_rt::ShgCompensationRuntimeSettings& settings)
    {
        const std::array<const Native*, 3> view{{connection[0].get(), connection[1].get(), connection[2].get()}};
        std::unique_ptr<module_rt::ShgCompensationRuntime<T>> owner;
        bool constructed = true;
        try
        {
            owner.reset(new module_rt::ShgCompensationRuntime<T>(view, *overlap, layout,
                orbitals, orbitals, k_direct, lattice, length, settings));
        }
        catch (...) { constructed = false; }
        // Construction is deliberately local; the caller publishes the owner
        // only after every rank agrees that its own allocation succeeded.
        module_rt::actual_map_defect_require_all(layout, constructed, "Runtime fixture construction failed");
        return owner;
    }

    void restore() { std::copy(original.begin(), original.end(), trial->get_wrapper()); }

    RuntimeMatrix folded_h(const std::vector<double>& real_values, const int k_index,
                           const double extra_phase_x = 0.0) const
    {
        RuntimeMatrix result(orbitals * orbitals);
        for (const auto& r : translations())
        {
            const double angle = ModuleBase::TWO_PI * (k_direct[k_index].x * r.x
                + k_direct[k_index].y * r.y + k_direct[k_index].z * r.z) + extra_phase_x * length * r.x;
            const RuntimeComplex phase = std::polar(1.0, angle);
            const int offset = translation_slot(r) * orbitals * orbitals;
            for (int row = 0; row < orbitals; ++row)
            {
                for (int column = 0; column < orbitals; ++column)
                {
                    const auto value = RuntimeNativeValue<T>::make(
                        real_values[offset + row * orbitals + column], row, column, r);
                    result[row + orbitals * column] += phase * value;
                }
            }
        }
        return result;
    }

    std::unique_ptr<Native> trial;
    std::unique_ptr<Native> overlap;
    std::array<std::unique_ptr<Native>, 3> connection;
    std::vector<T> original;
    std::vector<ModuleBase::Vector3<double>> k_direct;
    ModuleBase::Matrix3 lattice;
};

template <typename T>
void prepare_runtime_k(module_rt::ShgCompensationRuntime<T>& owner, const RuntimeFrame<T>& frame,
                       const std::vector<double>& values, const Parallel_Orbitals& layout, const int k_index,
                       const int corrupt_current = 0)
{
    auto h = runtime_pack(frame.folded_h(values, k_index, corrupt_current == 3 ? 0.09 : 0.0), layout);
    RuntimeMatrix identity(orbitals * orbitals);
    for (int i = 0; i < orbitals; ++i) { identity[i + orbitals * i] = 1.0; }
    auto s = runtime_pack(identity, layout);
    if (corrupt_current == 1) { h[0] += 0.01; }
    if (corrupt_current == 2) { s[0] += 0.01; }
    const module_rt::EndpointMatrices matrices{runtime_block(h, layout), runtime_block(s, layout)};
    std::ofstream unused_log;
    owner.prepare_k(k_index, matrices, h.data(), s.data(), matrices, unused_log);
    // h/s storage disappears here; the runtime must retain independent buffers.
}

template <typename T>
void check_runtime_views(module_rt::ShgCompensationRuntime<T>& owner, const RuntimeFrame<T>& frame,
                         const std::vector<double>& values, const Parallel_Orbitals& layout)
{
    for (int k = 0; k < static_cast<int>(frame.k_direct.size()); ++k)
    {
        prepare_runtime_k(owner, frame, values, layout, k);
    }
    const auto& midpoints = owner.midpoints();
    const auto& contexts = owner.contexts();
    ASSERT_EQ(midpoints.size(), frame.k_direct.size());
    ASSERT_EQ(contexts.size(), frame.k_direct.size());
    EXPECT_EQ(owner.midpoints().data(), midpoints.data());
    EXPECT_EQ(owner.contexts().data(), contexts.data());
    const bool root = layout.get_coord_row() == 0 && layout.get_coord_col() == 0;
    for (std::size_t k = 0; k < contexts.size(); ++k)
    {
        const auto h = frame.folded_h(values, k);
        const auto local_h = runtime_pack(h, layout);
        EXPECT_EQ(midpoints[k].h.desc, layout.desc);
        EXPECT_EQ(contexts[k].left_overlap.desc, layout.desc);
        ASSERT_NE(midpoints[k].h.p, nullptr);
        ASSERT_NE(midpoints[k].s.p, nullptr);
        ASSERT_NE(contexts[k].left_overlap.p, nullptr);
        expect_runtime_matrix(midpoints[k].h.p, local_h);
        RuntimeMatrix identity(orbitals * orbitals);
        for (int i = 0; i < orbitals; ++i) { identity[i + orbitals * i] = 1.0; }
        const auto local_s = runtime_pack(identity, layout);
        expect_runtime_matrix(midpoints[k].s.p, local_s);
        expect_runtime_matrix(contexts[k].left_overlap.p, local_s);
        ASSERT_NE(contexts[k].report, nullptr);
        EXPECT_EQ(contexts[k].root_input != nullptr, root);
        if (root)
        {
            ASSERT_NE(contexts[k].root_input, nullptr);
            ASSERT_EQ(contexts[k].root_input->coefficient_generator.size(), orbitals * orbitals);
            ASSERT_EQ(contexts[k].root_input->physical_defect.size(), orbitals * orbitals);
            RuntimeMatrix generator = h;
            for (auto& value : generator) { value *= RuntimeComplex(0.0, -0.5); }
            expect_runtime_matrix(contexts[k].root_input->coefficient_generator.data(), generator);
            auto defect = runtime_product(runtime_product(generator, generator), generator);
            for (auto& value : defect) { value /= 12.0; }
            // Constant compatible H/S: physical F is constant, L2=0, so the
            // raw CN cubic defect is exactly F^3/12. No producer oracle used.
            expect_runtime_matrix(contexts[k].root_input->physical_defect.data(), defect);
        }
    }
    if (root && contexts.size() == 2) { EXPECT_NE(contexts[0].root_input, contexts[1].root_input); }
}

template <typename T>
void seed_runtime(module_rt::ShgCompensationRuntime<T>& owner, RuntimeFrame<T>& frame,
                  module_rt::OutputDensityHProbe& probe, const ModuleBase::matrix& potential,
                  const ModuleGint::GintInfo* grid, const int count)
{
    for (int step = 0; step < count; ++step)
    {
        frame.restore();
        probe.capture(potential, grid, step, 1);
        owner.capture_trial(*frame.trial, *frame.overlap, runtime_iteration(step));
        ASSERT_FALSE(owner.active());
        ASSERT_TRUE(owner.finish_iteration(probe, potential, grid, step, 1, true));
    }
}

template <typename T>
void check_runtime_lifecycle(const hamilt::HContainer<double>& source, const std::vector<double>& source_values,
                             const Parallel_Orbitals& layout, module_rt::OutputDensityHProbe& probe,
                             const ModuleBase::matrix& potential, const ModuleGint::GintInfo* grid)
{
    static_assert(!std::is_move_constructible<module_rt::ShgCompensationRuntime<T>>::value,
                  "Runtime owners stay fixed while propagation borrows their views");
    RuntimeFrame<T> frame(source, layout);
    module_rt::ShgCompensationRuntimeSettings settings;
    settings.output_h_closure_limit = 1e-11;
    auto owner = frame.make_owner(layout, settings);
    EXPECT_EQ(owner->history_size(), 0u);
    for (int step = 0; step < 5; ++step)
    {
        // Keep the same owner when a caller would enter its next MD block.
        // This checks owner lifetime, not solver-level MD ownership wiring.
        const bool reject_first_iteration = step == 0 || step == 3;
        if (reject_first_iteration)
        {
            frame.restore();
            owner->capture_trial(*frame.trial, *frame.overlap, runtime_iteration(step, 1));
            frame.trial->set_zero();
            EXPECT_EQ(owner->active(), step >= 3);
            if (step >= 3) { check_runtime_views(*owner, frame, source_values, layout); }
            ModuleBase::matrix absent_output;
            // No probe capture, no valid output/grid: an unconverged trial
            // must return without trying to integrate or publish anything.
            EXPECT_FALSE(owner->finish_iteration(probe, absent_output, nullptr, step, 1, false));
            EXPECT_EQ(owner->history_size(), static_cast<std::size_t>(std::min(step, 3)));
            EXPECT_FALSE(owner->failed());
        }
        const int iteration = reject_first_iteration ? 2 : 1;
        frame.restore();
        probe.capture(potential, grid, step, iteration);
        owner->capture_trial(*frame.trial, *frame.overlap, runtime_iteration(step, iteration));
        // The private trial must be used by BOTH the probe norm and accepted
        // history. Later K=F^3/12 checks expose a borrowed/zeroed history too.
        frame.trial->set_zero();
        EXPECT_EQ(owner->active(), step >= 3);
        if (step >= 3) { check_runtime_views(*owner, frame, source_values, layout); }
        EXPECT_TRUE(owner->finish_iteration(probe, potential, grid, step, iteration, true));
        EXPECT_EQ(owner->history_size(), static_cast<std::size_t>(std::min(step + 1, 3)));
        const auto stamp = owner->accepted_stamp();
        EXPECT_EQ(stamp.electronic_step, step);
        EXPECT_EQ(stamp.source_version, static_cast<unsigned long long>(step) + 1);
        const auto evidence = owner->accepted_evidence();
        EXPECT_TRUE(evidence.physical_scf_converged);
        EXPECT_TRUE(evidence.independent_output_h_measured);
        EXPECT_EQ(evidence.electronic_step, step);
        EXPECT_EQ(evidence.scf_iteration, iteration);
        EXPECT_EQ(evidence.source_version, stamp.source_version);
        EXPECT_DOUBLE_EQ(evidence.h_closure_residual, 0.0);
        EXPECT_DOUBLE_EQ(evidence.h_closure_limit, settings.output_h_closure_limit);
        EXPECT_FALSE(owner->failed());
    }
}

TEST_F(GintVlTest, RuntimeDoubleKeepsAcceptedHistoryAndOwnedTrialAcrossElectronicBlocks)
{
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const auto values = local_potential(false);
    const auto trial = potential_matrix(values);
    auto h = integrate(values);
    const auto source_values = global_values(*h);
    const auto options = runtime_probe_options();
    module_rt::OutputDensityHProbe probe(input, cell_, false, rank_ == 0,
        "/absent-runtime-diagnostics/", options);
    check_runtime_lifecycle<double>(*h, source_values, layout_, probe, trial, grid_.get());
    EXPECT_EQ(global_values(*h), source_values);
    EXPECT_FALSE(input.td_h_closure_diagnostics);
}

TEST_F(GintVlTest, RuntimeComplexKeepsAcceptedHistoryAndOwnedTrialAcrossElectronicBlocks)
{
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const auto values = local_potential(false);
    const auto trial = potential_matrix(values);
    auto h = integrate(values);
    const auto source_values = global_values(*h);
    const auto options = runtime_probe_options();
    module_rt::OutputDensityHProbe probe(input, cell_, false, rank_ == 0,
        "/absent-runtime-diagnostics/", options);
    check_runtime_lifecycle<RuntimeComplex>(*h, source_values, layout_, probe, trial, grid_.get());
    EXPECT_EQ(global_values(*h), source_values);
}

TEST_F(GintVlTest, RuntimeFactorySynchronizesLocalConstructorFailureBeforeCapture)
{
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    const auto values = local_potential(false);
    auto h = integrate(values);
    RuntimeFrame<double> frame(*h, layout_);
    module_rt::ShgCompensationRuntimeSettings settings;
    settings.output_h_closure_limit = rank_ == 0 ? 0.0 : 1e-11;
    // One constructor rejects locally. The caller-level gate is the first
    // collective and prevents other ranks from publishing their valid owner.
    EXPECT_THROW(frame.make_owner(layout_, settings), std::exception);
}

TEST_F(GintVlTest, RuntimeAcceptedNonzeroClosureUsesCapturedPrivateTrialNorm)
{
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const auto values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(values);
    const double epsilon = 1e-4;
    auto perturbed_values = values;
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        perturbed_values[i] += epsilon * (output_values[i] - values[i]);
    }
    const auto output = potential_matrix(perturbed_values);
    auto h = integrate(values);
    const auto source_values = global_values(*h);
    RuntimeFrame<double> frame(*h, layout_);
    const double source_norm = norm(source_values);
    ASSERT_GT(source_norm, 0.0);
    const double private_scale = 4.0 / source_norm;
    for (int i = 0; i < frame.trial->get_nnr(); ++i) { frame.trial->get_wrapper()[i] *= private_scale; }
    auto reference_delta = direct_periodic_sum(true);
    const auto reference_trial = direct_periodic_sum(false);
    for (std::size_t i = 0; i < reference_delta.size(); ++i)
    {
        reference_delta[i] = epsilon * (reference_delta[i] - reference_trial[i]);
    }
    const double expected_ratio = norm(reference_delta) / 4.0;
    ASSERT_GT(expected_ratio, 0.0);
    module_rt::ShgCompensationRuntimeSettings settings;
    settings.output_h_closure_limit = 2.0 * expected_ratio;
    auto owner = frame.make_owner(layout_, settings);
    const auto options = runtime_probe_options();
    module_rt::OutputDensityHProbe probe(input, cell_, false, rank_ == 0,
        "/absent-runtime-diagnostics/", options);
    probe.capture(trial, grid_.get(), 0, 1);
    owner->capture_trial(*frame.trial, *frame.overlap, runtime_iteration(0));
    frame.trial->set_zero();
    EXPECT_TRUE(owner->finish_iteration(probe, output, grid_.get(), 0, 1, true));
    const auto evidence = owner->accepted_evidence();
    // The captured total H has native Frobenius norm four; the caller's
    // matrix is now zero. A borrowed reference would report four times this
    // ratio, so use a relative assertion rather than a max(1, ratio) bound.
    EXPECT_NEAR(evidence.h_closure_residual / expected_ratio, 1.0, 2e-8);
    EXPECT_DOUBLE_EQ(evidence.h_closure_limit, settings.output_h_closure_limit);
    EXPECT_EQ(evidence.electronic_step, 0);
    EXPECT_EQ(evidence.scf_iteration, 1);
    EXPECT_EQ(evidence.source_version, 1u);
    EXPECT_EQ(owner->history_size(), 1u);
    EXPECT_FALSE(owner->failed());
}

bool runtime_append_diagnostic_scalar(const std::string& diagnostic, const std::string& field,
                                      double& value)
{
    const std::string key = field + "=";
    const std::size_t position = diagnostic.find(key);
    if (position == std::string::npos) { return false; }
    const std::size_t value_position = position + key.size();
    const std::string suffix = diagnostic.substr(value_position);
    std::istringstream input(suffix);
    return static_cast<bool>(input >> value) && std::isfinite(value);
}

TEST_F(GintVlTest, RuntimeGroundStateClosureDefersThenAcceptsNextScfIteration)
{
#if GTEST_HAS_STREAM_REDIRECTION
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const auto values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(values);
    const double epsilon = 1e-4;
    auto perturbed_values = values;
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        perturbed_values[i] += epsilon * (output_values[i] - values[i]);
    }
    const auto output = potential_matrix(perturbed_values);
    auto h = integrate(values);
    const auto source_values = global_values(*h);
    RuntimeFrame<double> frame(*h, layout_);
    const double source_norm = norm(source_values);
    ASSERT_GT(source_norm, 0.0);
    const double private_scale = 4.0 / source_norm;
    for (int i = 0; i < frame.trial->get_nnr(); ++i) { frame.trial->get_wrapper()[i] *= private_scale; }
    auto reference_delta = direct_periodic_sum(true);
    const auto reference_trial = direct_periodic_sum(false);
    for (std::size_t i = 0; i < reference_delta.size(); ++i)
    {
        reference_delta[i] = epsilon * (reference_delta[i] - reference_trial[i]);
    }
    const double expected_delta = norm(reference_delta);
    const double expected_ratio = expected_delta / 4.0;
    ASSERT_GT(expected_ratio, 0.0);
    module_rt::ShgCompensationRuntimeSettings settings;
    settings.output_h_closure_limit = 0.5 * expected_ratio;
    auto owner = frame.make_owner(layout_, settings);
    const auto options = runtime_probe_options();
    const bool world_root = rank_ == 0;
    auto probe = module_rt::OutputDensityHProbe::create_collective(input, cell_, false, world_root,
        "/absent-runtime-diagnostics/", options);
    const int step = 0;
    const int iteration = 32;
    const auto current_iteration = runtime_iteration(step, iteration);
    probe->capture(trial, grid_.get(), step, iteration);
    owner->capture_trial(*frame.trial, *frame.overlap, current_iteration);
    frame.trial->set_zero();
    int caught = 0;
    bool accepted = true;
    // This is a prescribed-potential Gint witness with physical_converged=true,
    // not a material SCF reproduction. Each rank captures its own descriptor;
    // release it before assertions or any further collective operation.
    ::testing::internal::CaptureStderr();
    try { accepted = owner->finish_iteration(*probe, output, grid_.get(), step, iteration, true); }
    catch (...) { caught = 1; }
    const std::string diagnostic = ::testing::internal::GetCapturedStderr();
    int exception_count = caught;
    Parallel_Reduce::reduce_all(exception_count);
    EXPECT_EQ(exception_count, 0);
    EXPECT_FALSE(accepted);
    EXPECT_FALSE(owner->failed());
    EXPECT_EQ(owner->history_size(), 0u);
    const std::string marker = "RT_COMPENSATION_APPEND_REJECTED";
    EXPECT_EQ(diagnostic.find(marker), std::string::npos);
    // The same physical step must remain usable. Neither the measured closure
    // limit nor any physical-time/stamp field is relaxed for this next trial.
    frame.restore();
    for (int i = 0; i < frame.trial->get_nnr(); ++i) { frame.trial->get_wrapper()[i] *= private_scale; }
    const int next_iteration = iteration + 1;
    const auto next_trial = runtime_iteration(step, next_iteration);
    probe->capture(trial, grid_.get(), step, next_iteration);
    owner->capture_trial(*frame.trial, *frame.overlap, next_trial);
    frame.trial->set_zero();
    EXPECT_TRUE(owner->finish_iteration(*probe, trial, grid_.get(), step, next_iteration, true));
    EXPECT_FALSE(owner->failed());
    EXPECT_EQ(owner->history_size(), 1u);
    const auto evidence = owner->accepted_evidence();
    EXPECT_EQ(evidence.electronic_step, step);
    EXPECT_EQ(evidence.scf_iteration, next_iteration);
    EXPECT_EQ(evidence.source_version, current_iteration.stamp.source_version);
    EXPECT_DOUBLE_EQ(evidence.h_closure_residual, 0.0);
    EXPECT_DOUBLE_EQ(evidence.h_closure_limit, settings.output_h_closure_limit);
    const auto final_source = global_values(*h);
    EXPECT_EQ(final_source, source_values);
    EXPECT_FALSE(input.td_h_closure_diagnostics);
#else
    GTEST_SKIP() << "The runtime deferral witness requires process-local stderr redirection";
#endif
}

TEST_F(GintVlTest, RuntimeInvalidGroundStateTopologyReportsOriginalFailureAndRemainsTerminal)
{
#if GTEST_HAS_STREAM_REDIRECTION
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const auto values = local_potential(false);
    const auto potential = potential_matrix(values);
    const auto changed_values = local_potential(true);
    const auto changed_potential = potential_matrix(changed_values);
    auto h = integrate(values);
    const auto source_values = global_values(*h);
    const auto reference_trial = direct_periodic_sum(false);
    auto reference_delta = direct_periodic_sum(true);
    for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
    const double nonzero_delta = norm(reference_delta);
    const double expected_trial = norm(source_values);
    const double denominator = std::max(1.0, expected_trial);
    const double nonzero_ratio = nonzero_delta / denominator;
    ASSERT_GT(nonzero_ratio, 1e-11);
    for (int defect_case = 0; defect_case < 2; ++defect_case)
    {
        SCOPED_TRACE(defect_case);
        RuntimeFrame<double> frame(*h, layout_);
        module_rt::ShgCompensationRuntimeSettings settings;
        settings.output_h_closure_limit = 1e-11;
        auto owner = frame.make_owner(layout_, settings);
        // Keep the owner's immutable D/S inventory unchanged, while this arriving
        // trial has one additional finite zero R block. Capture and the independent
        // Gint measurement accept its native layout; the provider must still reject
        // its mismatch against the fixed connection inventory before any append.
        hamilt::HContainer<double> mismatched(&layout_);
        for (const auto& r : translations_)
        {
            const hamilt::AtomPair<double> pair(0, 0, r, &layout_);
            mismatched.insert_pair(pair);
        }
        const Translation extra_r(1, 1, 1);
        ASSERT_EQ(frame.trial->find_matrix(0, 0, extra_r), nullptr);
        const hamilt::AtomPair<double> extra_pair(0, 0, extra_r, &layout_);
        mismatched.insert_pair(extra_pair);
        mismatched.allocate(nullptr, true);
        for (const auto& r : translations_)
        {
            const auto* source = frame.trial->find_matrix(0, 0, r)->get_pointer();
            auto* target = mismatched.find_matrix(0, 0, r)->get_pointer();
            const int count = layout_.nrow * layout_.ncol;
            std::copy(source, source + count, target);
        }
        const auto options = runtime_probe_options();
        const bool world_root = rank_ == 0;
        auto probe = module_rt::OutputDensityHProbe::create_collective(input, cell_, false, world_root,
            "/absent-runtime-diagnostics/", options);
        const int step = 0;
        const int iteration = 32;
        const auto current_iteration = runtime_iteration(step, iteration);
        probe->capture(potential, grid_.get(), step, iteration);
        owner->capture_trial(mismatched, *frame.overlap, current_iteration);
        mismatched.set_zero();
        int caught = 0;
        std::string terminal_reason;
        const bool closure_exceeds_limit = defect_case == 1;
        const auto& output_potential = closure_exceeds_limit ? changed_potential : potential;
        ::testing::internal::CaptureStderr();
        try { owner->finish_iteration(*probe, output_potential, grid_.get(), step, iteration, true); }
        catch (const std::exception& error)
        {
            caught = 1;
            terminal_reason = error.what();
        }
        catch (...) { caught = 2; }
        const std::string diagnostic = ::testing::internal::GetCapturedStderr();
        int exception_count = caught == 1 ? 1 : 0;
        Parallel_Reduce::reduce_all(exception_count);
        EXPECT_EQ(exception_count, size_);
        EXPECT_EQ(caught, 1);
        const std::string terminal_message = "sHG runtime accepted append failed; every owner is terminal";
        EXPECT_NE(terminal_reason.find(terminal_message), std::string::npos);
        EXPECT_TRUE(owner->failed());
        EXPECT_EQ(owner->history_size(), 0u);
        const std::string marker = "RT_COMPENSATION_APPEND_REJECTED";
        const std::string original_reason = "sHG curvature atom-pair shape changed";
        const std::size_t marker_position = diagnostic.find(marker);
        EXPECT_NE(marker_position, std::string::npos);
        if (marker_position != std::string::npos)
        {
            const std::size_t next_position = marker_position + marker.size();
            const std::size_t repeated_marker = diagnostic.find(marker, next_position);
            const std::size_t line_end = diagnostic.find('\n', marker_position);
            EXPECT_EQ(repeated_marker, std::string::npos);
            EXPECT_NE(line_end, std::string::npos);
        }
        EXPECT_NE(diagnostic.find(original_reason), std::string::npos);
        EXPECT_NE(diagnostic.find("reason=std_exception"), std::string::npos);
        double printed_delta = -1.0;
        double printed_trial = -1.0;
        double printed_ratio = -1.0;
        double printed_limit = -1.0;
        const bool parsed_delta = runtime_append_diagnostic_scalar(diagnostic, "delta_hr_fro_ry", printed_delta);
        const bool parsed_trial = runtime_append_diagnostic_scalar(diagnostic, "trial_hr_fro_ry", printed_trial);
        const bool parsed_ratio = runtime_append_diagnostic_scalar(diagnostic, "normalized_residual", printed_ratio);
        const bool parsed_limit = runtime_append_diagnostic_scalar(diagnostic, "h_closure_limit", printed_limit);
        EXPECT_TRUE(parsed_delta);
        EXPECT_TRUE(parsed_trial);
        EXPECT_TRUE(parsed_ratio);
        EXPECT_TRUE(parsed_limit);
        const double expected_delta = closure_exceeds_limit ? nonzero_delta : 0.0;
        const double expected_ratio = closure_exceeds_limit ? nonzero_ratio : 0.0;
        const double delta_tolerance = 5e-11 * denominator;
        const double ratio_tolerance = 5e-11;
        if (parsed_delta) { EXPECT_NEAR(printed_delta, expected_delta, delta_tolerance); }
        if (parsed_trial) { EXPECT_NEAR(printed_trial, expected_trial, 2e-13); }
        if (parsed_ratio) { EXPECT_NEAR(printed_ratio, expected_ratio, ratio_tolerance); }
        if (parsed_limit) { EXPECT_DOUBLE_EQ(printed_limit, settings.output_h_closure_limit); }
        if (parsed_ratio && parsed_limit)
        {
            if (closure_exceeds_limit) { EXPECT_GT(printed_ratio, printed_limit); }
            else { EXPECT_DOUBLE_EQ(printed_ratio, 0.0); }
        }
        const std::array<std::string, 9> metadata_fields{{"blacs_row", "blacs_col", "step", "iter",
            "source_version", "frame_epoch", "history", "available", "delta_ptr"}};
        const std::array<double, 9> expected_metadata{{static_cast<double>(layout_.get_coord_row()),
            static_cast<double>(layout_.get_coord_col()), static_cast<double>(step), static_cast<double>(iteration),
            1.0, 9.0, 0.0, 1.0, 1.0}};
        for (std::size_t i = 0; i < metadata_fields.size(); ++i)
        {
            double printed = -1.0;
            const bool parsed = runtime_append_diagnostic_scalar(diagnostic, metadata_fields[i], printed);
            EXPECT_TRUE(parsed) << metadata_fields[i];
            if (parsed) { EXPECT_DOUBLE_EQ(printed, expected_metadata[i]) << metadata_fields[i]; }
        }
        EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, current_iteration), std::exception);
        const auto final_source = global_values(*h);
        EXPECT_EQ(final_source, source_values);
        EXPECT_FALSE(input.td_h_closure_diagnostics);
    }
#else
    GTEST_SKIP() << "The runtime structural rejection witness requires process-local stderr redirection";
#endif
}

TEST_F(GintVlTest, RuntimeRejectsInvalidLifecycleAndMeasurementWithoutPublishingOrReuse)
{
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const auto values = local_potential(false);
    const auto trial = potential_matrix(values);
    const auto output = potential_matrix(local_potential(true));
    auto h = integrate(values);
    const auto source_values = global_values(*h);
    for (int fault = 0; fault < 20; ++fault)
    {
        SCOPED_TRACE(fault);
        RuntimeFrame<double> frame(*h, layout_);
        module_rt::ShgCompensationRuntimeSettings settings;
        settings.output_h_closure_limit = 1e-11;
        auto owner = frame.make_owner(layout_, settings);
        auto options = runtime_probe_options();
        if (fault == 16)
        {
            options.measurement_enabled = false;
            options.require_supported = false;
        }
        module_rt::OutputDensityHProbe probe(input, cell_, false, rank_ == 0,
            "/absent-runtime-diagnostics/", options);
        const int seeds = (fault >= 10 && fault <= 13) || fault >= 17 ? 3 : (fault == 9 || fault == 14 ? 1 : 0);
        seed_runtime(*owner, frame, probe, trial, grid_.get(), seeds);
        auto iteration = runtime_iteration(seeds);
        const auto history_before = owner->history_size();
        if (fault == 0) { iteration = runtime_iteration(3); }
        if (fault == 1) { iteration.timestep_fs *= 2.0; }
        if (fault == 2) { iteration.stamp.source_version = 0; }
        if (fault == 3) { iteration.stamp.time += 0.5; }
        if (fault == 4 && rank_ == 0)
        {
            frame.overlap->find_matrix(0, 0, Translation(0, 0, 0))->get_pointer()[0] += 0.01;
        }
        if (fault == 9) { ++iteration.stamp.source_version; }
        if (fault == 10) { iteration.midpoint.time_ha += 0.2; }
        if (fault <= 4 || fault == 9 || fault == 10)
        {
            EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, iteration), std::exception);
        }
        else
        {
            frame.restore();
            const int probe_iteration = fault == 8 ? 2 : iteration.scf_iteration;
            if (fault == 6 || fault == 7 || fault == 8 || fault == 13 || fault == 16)
            {
                probe.capture(trial, grid_.get(), iteration.stamp.electronic_step, probe_iteration);
            }
            owner->capture_trial(*frame.trial, *frame.overlap, iteration);
            if (fault == 5)
            {
                EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, iteration), std::exception);
            }
            if (fault == 6)
            {
                EXPECT_THROW(owner->finish_iteration(probe, trial, grid_.get(),
                    iteration.stamp.electronic_step + 1, iteration.scf_iteration, true), std::exception);
            }
            if (fault == 7)
            {
                // A valid measured closure above the limit is an unfinished
                // SCF solve, rather than a corrupt history snapshot.
                EXPECT_FALSE(owner->finish_iteration(probe, output, grid_.get(), 0, 1, true));
            }
            if (fault == 8 || fault == 13 || fault == 16)
            {
                EXPECT_THROW(owner->finish_iteration(probe, trial, grid_.get(),
                    iteration.stamp.electronic_step, iteration.scf_iteration, true), std::exception);
            }
            if (fault == 11)
            {
                EXPECT_THROW(prepare_runtime_k(*owner, frame, source_values, layout_, 1), std::exception);
            }
            if (fault == 12)
            {
                prepare_runtime_k(*owner, frame, source_values, layout_, 0);
                EXPECT_THROW(owner->contexts(), std::exception);
            }
            if (fault >= 17)
            {
                EXPECT_THROW(prepare_runtime_k(*owner, frame, source_values, layout_, 0, fault - 16), std::exception);
            }
            if (fault == 14 || fault == 15)
            {
                ModuleBase::matrix absent_output;
                EXPECT_FALSE(owner->finish_iteration(probe, absent_output, nullptr,
                    iteration.stamp.electronic_step, iteration.scf_iteration, false));
                if (fault == 14) { EXPECT_THROW(owner->accepted_evidence(), std::exception); }
                else
                {
                    ++iteration.scf_iteration;
                    iteration.endpoint_field_ha.x = 0.03;
                    EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, iteration), std::exception);
                }
            }
        }
        if (fault == 7)
        {
            EXPECT_FALSE(owner->failed());
            EXPECT_EQ(owner->history_size(), history_before);
            continue;
        }
        EXPECT_TRUE(owner->failed());
        // These faults reject before a successful append. Distributed partial
        // append/allocation failure is not injected and no rollback is claimed.
        EXPECT_EQ(owner->history_size(), history_before);
        EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, runtime_iteration(0, 99)), std::exception);
    }
    EXPECT_EQ(global_values(*h), source_values);
}

TEST_F(GintVlTest, RuntimeAcceptsTwoAtomUnownedColumnTraceAtFirstCapture)
{
    if (size_ != 2) { GTEST_SKIP() << "Unowned atomic column traces require MPI2"; }
    initialize_grid(true);
    const auto input = probe_input();
    const auto values = local_potential(false);
    auto source = integrate(values);
    const auto source_values = global_values(*source);
    Parallel_Orbitals split_layout;
    split_layout.set(orbitals, orbitals, 1, context_);
    const int atom_begin[] = {0, 1};
    split_layout.set_atomic_trace(atom_begin, 2, orbitals);
    initialize_runtime_layout(split_layout);
    const std::vector<int> expected_columns = split_layout.get_coord_col() == 0
        ? std::vector<int>{0, -1, 1} : std::vector<int>{-1, 0, 1};
    EXPECT_EQ(split_layout.atom_begin_col, expected_columns);
    hamilt::HContainer<double> trial_h(&split_layout);
    for (const auto& r : translations_)
    {
        for (int atom_i = 0; atom_i < 2; ++atom_i)
        {
            for (int atom_j = 0; atom_j < 2; ++atom_j)
            {
                if (split_layout.is_invalid_atom_pair(atom_i, atom_j)) { continue; }
                const hamilt::AtomPair<double> pair(atom_i, atom_j, r, &split_layout);
                trial_h.insert_pair(pair);
            }
        }
    }
    trial_h.allocate(nullptr, true);
    for (int ip = 0; ip < trial_h.size_atom_pairs(); ++ip)
    {
        auto& pair = trial_h.get_atom_pair(ip);
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const int offset = translation_slot(pair.get_R_index(ir)) * orbitals * orbitals;
            pair.get_HR_values(ir).get_pointer()[0]
                = source_values[offset + orbitals * pair.get_atom_i() + pair.get_atom_j()];
        }
    }
    hamilt::HContainer<double> overlap(trial_h);
    overlap.set_zero();
    for (int ip = 0; ip < overlap.size_atom_pairs(); ++ip)
    {
        auto& pair = overlap.get_atom_pair(ip);
        if (pair.get_atom_i() == pair.get_atom_j())
        {
            pair.get_HR_values(0, 0, 0).get_pointer()[0] = 1.0;
        }
    }
    std::array<std::unique_ptr<hamilt::HContainer<double>>, 3> connection;
    for (auto& direction : connection)
    {
        direction.reset(new hamilt::HContainer<double>(trial_h));
        direction->set_zero();
    }
    const std::array<const hamilt::HContainer<double>*, 3> view{{connection[0].get(), connection[1].get(), connection[2].get()}};
    ModuleBase::Matrix3 lattice;
    lattice.Identity();
    const std::vector<ModuleBase::Vector3<double>> k_direct{ModuleBase::Vector3<double>(0.0, 0.0, 0.0)};
    module_rt::ShgCompensationRuntimeSettings settings;
    settings.output_h_closure_limit = 1e-11;
    std::unique_ptr<module_rt::ShgCompensationRuntime<double>> owner;
    bool constructed = true;
    try
    {
        owner.reset(new module_rt::ShgCompensationRuntime<double>(view, overlap, split_layout,
            orbitals, orbitals, k_direct, lattice, length, settings));
    }
    catch (...) { constructed = false; }
    module_rt::actual_map_defect_require_all(split_layout, constructed, "Two-atom runtime construction failed");
    owner->capture_trial(trial_h, overlap, runtime_iteration(0));
    EXPECT_FALSE(owner->active());
    const auto options = runtime_probe_options();
    module_rt::OutputDensityHProbe probe(input, cell_, false, rank_ == 0,
        "/absent-runtime-diagnostics/", options);
    ModuleBase::matrix absent_output;
    // This is a layout/capture test. Do not integrate the one-atom Gint grid
    // into the deliberately repartitioned two-atom test inventory.
    EXPECT_FALSE(owner->finish_iteration(probe, absent_output, nullptr, 0, 1, false));
    EXPECT_EQ(owner->history_size(), 0u);
    EXPECT_FALSE(owner->failed());
}

TEST_F(GintVlTest, RuntimeFirstCaptureCollectivelyRejectsDifferentLocalConstructionSettings)
{
    if (size_ != 2) { GTEST_SKIP() << "Cross-rank configuration fixture requires MPI2"; }
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    const auto values = local_potential(false);
    auto h = integrate(values);
    RuntimeFrame<double> frame(*h, layout_);
    module_rt::ShgCompensationRuntimeSettings settings;
    settings.output_h_closure_limit = rank_ == 0 ? 1e-11 : 2e-11;
    // Both local constructors are valid. Agreement belongs to first capture,
    // after the outer allocation-success gate, not to construction itself.
    auto owner = frame.make_owner(layout_, settings);
    EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, runtime_iteration(0)), std::exception);
    EXPECT_TRUE(owner->failed());
    EXPECT_EQ(owner->history_size(), 0u);
}

void change_runtime_aa_control(module_rt::ActualMapDefectSettings& settings, const int field, const bool invalid)
{
    if (field == 0)
    {
        settings.inner_solver = invalid ? static_cast<module_rt::ActualMapDefectInnerSolver>(99)
                                        : module_rt::ActualMapDefectInnerSolver::RelaxedPicard;
    }
    if (field == 1) { settings.anderson.history_depth = invalid ? 0 : 3; }
    if (field == 2)
    {
        settings.anderson.svd_relative_cutoff = invalid ? std::numeric_limits<double>::quiet_NaN() : 2e-12;
    }
    if (field == 3) { settings.anderson.coefficient_l1_limit = invalid ? 0.0 : 11.0; }
    if (field == 4) { settings.anderson.step_limit = invalid ? 0.5 : 5.0; }
    if (field == 5) { settings.anderson.sufficient_decrease = invalid ? 1.0 : 2e-4; }
    if (field == 6) { settings.anderson.max_backtracks = invalid ? -1 : 13; }
}

TEST_F(GintVlTest, RuntimeFirstCaptureRejectsEnabledAndersonInvalidControlsWithoutHistory)
{
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    const auto values = local_potential(false);
    auto h = integrate(values);
    const auto iteration = runtime_iteration(0);
    for (int field = 0; field < 7; ++field)
    {
        SCOPED_TRACE(field);
        RuntimeFrame<double> frame(*h, layout_);
        module_rt::ShgCompensationRuntimeSettings settings;
        settings.output_h_closure_limit = 1e-11;
        settings.preparation.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        change_runtime_aa_control(settings.preparation.solve, field, true);
        auto owner = frame.make_owner(layout_, settings);
        EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, iteration), std::exception);
        EXPECT_TRUE(owner->failed());
        EXPECT_EQ(owner->history_size(), 0u);
        EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, iteration), std::exception);
    }
}

TEST_F(GintVlTest, RuntimeFirstCaptureRejectsEveryAndersonRankMismatch)
{
    if (size_ != 2) { GTEST_SKIP() << "Cross-rank controls require MPI2"; }
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    const auto values = local_potential(false);
    auto h = integrate(values);
    const auto iteration = runtime_iteration(0);
    for (int field = 0; field < 7; ++field)
    {
        SCOPED_TRACE(field);
        RuntimeFrame<double> frame(*h, layout_);
        module_rt::ShgCompensationRuntimeSettings settings;
        settings.output_h_closure_limit = 1e-11;
        settings.preparation.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        if (rank_ == 0) { change_runtime_aa_control(settings.preparation.solve, field, false); }
        auto owner = frame.make_owner(layout_, settings);
        EXPECT_THROW(owner->capture_trial(*frame.trial, *frame.overlap, iteration), std::exception);
        EXPECT_TRUE(owner->failed());
        EXPECT_EQ(owner->history_size(), 0u);
    }
}

TEST_F(GintVlTest, RuntimeLegacyFirstCaptureIgnoresUnusedInvalidAndersonControls)
{
    initialize_grid(true);
    initialize_runtime_layout(layout_);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const auto values = local_potential(false);
    auto h = integrate(values);
    RuntimeFrame<double> frame(*h, layout_);
    module_rt::ShgCompensationRuntimeSettings settings;
    settings.output_h_closure_limit = 1e-11;
    settings.preparation.solve.anderson.history_depth = rank_ == 0 ? 0 : 9;
    settings.preparation.solve.anderson.svd_relative_cutoff = std::numeric_limits<double>::quiet_NaN();
    settings.preparation.solve.anderson.coefficient_l1_limit = 0.0;
    settings.preparation.solve.anderson.step_limit = 0.0;
    settings.preparation.solve.anderson.sufficient_decrease = 1.0;
    settings.preparation.solve.anderson.max_backtracks = -1;
    auto owner = frame.make_owner(layout_, settings);
    const auto iteration = runtime_iteration(0);
    owner->capture_trial(*frame.trial, *frame.overlap, iteration);
    EXPECT_FALSE(owner->active());
    EXPECT_EQ(owner->history_size(), 0u);
    EXPECT_FALSE(owner->failed());
    const auto options = runtime_probe_options();
    const bool writer = rank_ == 0;
    auto probe = module_rt::OutputDensityHProbe::create_collective(
        input, cell_, false, writer, "/absent-runtime-diagnostics/", options);
    ModuleBase::matrix absent_output;
    EXPECT_FALSE(owner->finish_iteration(*probe, absent_output, nullptr, 0, 1, false));
    EXPECT_EQ(owner->history_size(), 0u);
    EXPECT_FALSE(owner->failed());
}

TEST_F(GintVlTest, CollectiveProbeFactoryMeasuresThroughRealGintSilently)
{
    initialize_grid(true);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    const auto values = local_potential(false);
    const auto trial = potential_matrix(values);
    const auto output = potential_matrix(local_potential(true));
    auto h = integrate(values);
    const auto preserved = global_values(*h);
    auto options = runtime_probe_options();
    auto probe = module_rt::OutputDensityHProbe::create_collective(
        input, cell_, false, rank_ == 0, path, options);
    ASSERT_TRUE(probe);
    options.measurement_enabled = false;
    options.write_diagnostics = true;
    probe->capture(trial, grid_.get(), 60, 2);
    const auto result = probe->record_with_result(output, *h, grid_.get(), 60, 2, true);
    ASSERT_TRUE(result.available);
    ASSERT_TRUE(result.delta_hr_ry);
    EXPECT_EQ(result.step, 60);
    EXPECT_EQ(result.iteration, 2);
    EXPECT_GT(result.delta_hr_fro_ry, 0.0);
    EXPECT_GT(result.normalized_residual, 0.0);
    EXPECT_EQ(global_values(*h), preserved);
    EXPECT_FALSE(input.td_h_closure_diagnostics);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
    std::ifstream file(path + "td_output_h_closure.tsv");
    EXPECT_FALSE(file.good());
}

TEST_F(GintVlTest, CollectiveProbeFactoryRejectsUnavailableRequirementsBeforeIo)
{
    initialize_grid(false);
    const auto input = probe_input();
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    for (int disabled = 0; disabled < 2; ++disabled)
    {
        SCOPED_TRACE(disabled);
        auto options = runtime_probe_options();
        options.write_diagnostics = true;
        options.measurement_enabled = disabled == 0;
        std::string error;
        try
        {
            auto probe = module_rt::OutputDensityHProbe::create_collective(
                input, cell_, disabled == 0, rank_ == 0, path, options);
        }
        catch (const std::runtime_error& failure) { error = failure.what(); }
        EXPECT_NE(error.find("Required output-density H measurement is unavailable"), std::string::npos);
    }
    auto options = runtime_probe_options();
    options.write_diagnostics = true;
    // Support is now valid, but only the writer attempts the absent path.
    // Every rank must leave the collective factory with the I/O failure.
    std::string io_error;
    try
    {
        auto probe = module_rt::OutputDensityHProbe::create_collective(
            input, cell_, false, rank_ == 0, path, options);
    }
    catch (const std::runtime_error& failure) { io_error = failure.what(); }
    EXPECT_NE(io_error.find("Cannot open td_output_h_closure.tsv"), std::string::npos);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
    std::ifstream file(path + "td_output_h_closure.tsv");
    EXPECT_FALSE(file.good());
}

TEST_F(GintVlTest, CollectiveProbeFactoryRejectsRankLocalOptionsAndSupport)
{
    if (size_ != 2) { GTEST_SKIP() << "Factory configuration agreement requires MPI2"; }
    initialize_grid(false);
    const auto input = probe_input();
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    for (int setting = 0; setting < 4; ++setting)
    {
        SCOPED_TRACE(setting);
        auto options = runtime_probe_options();
        if (setting == 0) { options.measurement_enabled = rank_ == 0; }
        if (setting == 1) { options.write_diagnostics = rank_ == 0; }
        if (setting == 2) { options.require_supported = rank_ == 0; }
        const bool local_exx = setting == 3 && rank_ == 0;
        std::string error;
        try
        {
            auto probe = module_rt::OutputDensityHProbe::create_collective(
                input, cell_, local_exx, rank_ == 0, path, options);
        }
        catch (const std::runtime_error& failure) { error = failure.what(); }
        const char* expected = setting == 3 ? "support differs across ranks" : "construction settings differ across ranks";
        EXPECT_NE(error.find(expected), std::string::npos);
    }
    EXPECT_NE(access(path.c_str(), F_OK), 0);
}

TEST_F(GintVlTest, PotentialDifferenceIsLinearAndDoesNotMutateSources)
{
    initialize_grid(false);
    const auto trial = local_potential(false);
    const auto output = local_potential(true);
    const auto trial_before = trial;
    const auto output_before = output;
    const auto grid_layout = grid_->get_ijr_info();
    const auto grid_trace = grid_->get_trace_lo();
    const auto* context = &ModuleGint::Gint::get_gint_info();
    auto trial_h = integrate(trial);
    const auto trial_values = global_values(*trial_h);
    const auto trial_layout = trial_h->get_ijr_info();
    auto output_h = integrate(output);
    std::vector<double> delta(output.size());
    for (std::size_t i = 0; i < delta.size(); ++i) { delta[i] = output[i] - trial[i]; }
    const auto delta_before = delta;
    auto delta_h = integrate(delta);
    const auto output_values = global_values(*output_h);
    const auto delta_values = global_values(*delta_h);
    auto expected_delta = output_values;
    for (std::size_t i = 0; i < expected_delta.size(); ++i) { expected_delta[i] -= trial_values[i]; }
    expect_close(delta_values, expected_delta);
    const auto direct_trial = direct_periodic_sum(false);
    const auto direct_output = direct_periodic_sum(true);
    expect_close(trial_values, direct_trial);
    expect_close(output_values, direct_output);
    EXPECT_GT(norm(delta_values), 1e-5);
    const Translation nonzero_r(1, 0, 0);
    const int nonzero_offset = translation_slot(nonzero_r) * orbitals * orbitals;
    EXPECT_GT(std::abs(trial_values[nonzero_offset]), 1e-7);

    const std::vector<double> zero(delta.size(), 0.0);
    auto zero_h = integrate(zero);
    const auto zero_values = global_values(*zero_h);
    for (const double value : zero_values) { EXPECT_DOUBLE_EQ(value, 0.0); }
    auto repeat_h = integrate(trial);
    const auto repeat_values = global_values(*repeat_h);
    expect_close(repeat_values, trial_values);
    const auto preserved_trial = global_values(*trial_h);
    EXPECT_EQ(preserved_trial, trial_values);
    EXPECT_EQ(trial_h->get_ijr_info(), trial_layout);
    EXPECT_NE(trial_h->get_wrapper(), delta_h->get_wrapper());
    EXPECT_EQ(trial, trial_before);
    EXPECT_EQ(output, output_before);
    EXPECT_EQ(delta, delta_before);
    EXPECT_EQ(grid_->get_ijr_info(), grid_layout);
    EXPECT_EQ(grid_->get_trace_lo(), grid_trace);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), context);
    EXPECT_EQ(grid_->get_exec_precision(), ModuleGint::GintPrecision::fp64);
}

TEST_F(GintVlTest, EmptyGridRankPreservesGlobalPeriodicMatrixAndNorm)
{
    initialize_grid(false);
    const auto distributed_potential = local_potential(true);
    auto distributed_h = integrate(distributed_potential);
    const auto distributed_values = global_values(*distributed_h);
    const auto reference = direct_periodic_sum(true);
    expect_close(distributed_values, reference);

    initialize_grid(true);
    const auto concentrated_potential = local_potential(true);
    auto concentrated_h = integrate(concentrated_potential);
    const auto concentrated_values = global_values(*concentrated_h);
    expect_close(concentrated_values, reference);
    expect_close(concentrated_values, distributed_values);
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_TRUE(concentrated_potential.empty());
        EXPECT_EQ(grid_->get_local_mgrid_num(), 0);
        EXPECT_GT(concentrated_h->get_nnr(), 0);
    }
    std::ostringstream measured_norm;
    measured_norm << std::setprecision(17) << norm(concentrated_values);
    std::ostringstream reference_norm;
    reference_norm << std::setprecision(17) << norm(reference);
    RecordProperty("global_hr_frobenius", measured_norm.str());
    RecordProperty("direct_sum_frobenius", reference_norm.str());
    RecordProperty("mpi_ranks", size_);
}

TEST_F(GintVlTest, ProbeAcceptedOnlyRestartAndEmptyGridMatchIndependentIntegral)
{
    initialize_grid(true);
    auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    const auto preserved_h = global_values(*trial_h);
    const auto reference_trial = direct_periodic_sum(false);
    auto reference_delta = direct_periodic_sum(true);
    for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
    const double expected_difference = norm(reference_delta);
    const double expected_reference = norm(reference_trial);
    const auto functional_ids = XC_Functional::get_func_id();
    const auto* grid_context = &ModuleGint::Gint::get_gint_info();
    {
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
        if (size_ == 2)
        {
            auto invalid_empty_grid = potential_matrix(trial_values);
            if (rank_ == 1) { invalid_empty_grid.create(1, 1, true); }
            EXPECT_THROW(probe.capture(invalid_empty_grid, grid_.get(), 4, 1), std::runtime_error);
        }
        auto alternative_values = trial_values;
        for (double& value : alternative_values) { value += 0.11; }
        const auto alternative_trial = potential_matrix(alternative_values);
        probe.capture(alternative_trial, grid_.get(), 4, 2);
        // Replacing the same chronological key is legal: only this last
        // capture must enter the later Vout-Vtrial integral.
        probe.capture(trial, grid_.get(), 4, 2);
        probe.record(output, *trial_h, grid_.get(), 4, 2, false);
        if (writer)
        {
            const std::vector<int> none;
            expect_probe_rows(output_path, none, none, expected_difference, expected_reference);
        }
        probe.record(output, *trial_h, grid_.get(), 4, 2, true);
        EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 4, 2, true), std::runtime_error);
        if (writer)
        {
            const std::vector<int> steps = {4};
            const std::vector<int> iterations = {2};
            expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
        }
    }
    input.mdp.md_restart = true;
    {
        module_rt::OutputDensityHProbe restarted(input, cell_, false, writer, output_path);
        restarted.capture(trial, grid_.get(), 5, 1);
        restarted.record(output, *trial_h, grid_.get(), 5, 1, true);
    }
    if (writer)
    {
        const std::vector<int> steps = {4, 5};
        const std::vector<int> iterations = {2, 1};
        expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
    }
    const auto after_h = global_values(*trial_h);
    EXPECT_EQ(after_h, preserved_h);
    for (int i = 0; i < trial.nc; ++i)
    {
        EXPECT_DOUBLE_EQ(trial.c[i], trial_values[i]);
        EXPECT_DOUBLE_EQ(output.c[i], output_values[i]);
    }
    EXPECT_EQ(XC_Functional::get_func_id(), functional_ids);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), grid_context);
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_EQ(trial.nc, 0);
        EXPECT_EQ(output.nc, 0);
        EXPECT_EQ(grid_->get_local_mgrid_num(), 0);
    }
}

TEST_F(GintVlTest, ProbeReturnsOwnedResidualMatchingIndependentIntegral)
{
    static_assert(!std::is_copy_constructible<module_rt::OutputDensityHResidual>::value,
                  "Residual matrices have one independent owner");
    initialize_grid(true);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    const auto preserved_h = global_values(*trial_h);
    const auto reference_trial = direct_periodic_sum(false);
    auto reference_delta = direct_periodic_sum(true);
    for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
    const double expected_difference = norm(reference_delta);
    const double expected_reference = norm(reference_trial);
    const double expected_residual = expected_difference / std::max(1.0, expected_reference);
    const double tolerance = 5e-11 * std::max(1.0, expected_reference);
    const auto grid_trace = grid_->get_trace_lo();
    const auto* grid_context = &ModuleGint::Gint::get_gint_info();
    module_rt::OutputDensityHResidual result;
    {
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
        probe.capture(trial, grid_.get(), 30, 1);
        const auto pending = probe.record_with_result(output, *trial_h, grid_.get(), 30, 1, false);
        EXPECT_FALSE(pending.available);
        EXPECT_FALSE(pending.delta_hr_ry);
        EXPECT_EQ(pending.step, -1);
        result = probe.record_with_result(output, *trial_h, grid_.get(), 30, 1, true);
        ASSERT_TRUE(result.available);
        ASSERT_TRUE(result.delta_hr_ry);
        EXPECT_EQ(result.step, 30);
        EXPECT_EQ(result.iteration, 1);
        EXPECT_EQ(result.delta_hr_ry->get_paraV(), &layout_);
        EXPECT_NE(result.delta_hr_ry->get_wrapper(), trial_h->get_wrapper());
        EXPECT_EQ(result.delta_hr_ry->get_ijr_info(), trial_h->get_ijr_info());
        const auto measured_delta = global_values(*result.delta_hr_ry);
        expect_close(measured_delta, reference_delta);
        EXPECT_NEAR(result.delta_hr_fro_ry, expected_difference, tolerance);
        EXPECT_NEAR(result.trial_hr_fro_ry, expected_reference, tolerance);
        EXPECT_NEAR(result.normalized_residual, expected_residual, tolerance);
        EXPECT_THROW(probe.record_with_result(output, *trial_h, grid_.get(), 30, 1, true), std::runtime_error);

        // New captures/integrals cannot mutate the already returned matrix.
        probe.capture(trial, grid_.get(), 31, 1);
        const auto zero = probe.record_with_result(trial, *trial_h, grid_.get(), 31, 1, true);
        ASSERT_TRUE(zero.available);
        ASSERT_TRUE(zero.delta_hr_ry);
        EXPECT_NE(zero.delta_hr_ry->get_wrapper(), result.delta_hr_ry->get_wrapper());
        const auto zero_values = global_values(*zero.delta_hr_ry);
        for (const double value : zero_values) { EXPECT_DOUBLE_EQ(value, 0.0); }
        EXPECT_DOUBLE_EQ(zero.delta_hr_fro_ry, 0.0);
        EXPECT_DOUBLE_EQ(zero.normalized_residual, 0.0);
        const auto preserved_delta = global_values(*result.delta_hr_ry);
        EXPECT_EQ(preserved_delta, measured_delta);

        // A complex trial must retain its imaginary contribution to the
        // reference norm; the local scalar potential difference is still real.
        hamilt::HContainer<std::complex<double>> complex_trial(&layout_);
        for (const auto& r : translations_)
        {
            const hamilt::AtomPair<std::complex<double>> pair(0, 0, r, &layout_);
            complex_trial.insert_pair(pair);
        }
        complex_trial.allocate(nullptr, true);
        ASSERT_EQ(complex_trial.get_nnr(), trial_h->get_nnr());
        const double imaginary = 0.04;
        for (int i = 0; i < complex_trial.get_nnr(); ++i)
        {
            complex_trial.get_wrapper()[i] = std::complex<double>(trial_h->get_wrapper()[i], imaginary);
        }
        const auto* complex_data = complex_trial.get_wrapper();
        const std::vector<std::complex<double>> complex_before(complex_data, complex_data + complex_trial.get_nnr());
        probe.capture(trial, grid_.get(), 32, 2);
        const auto complex_result = probe.record_with_result(output, complex_trial, grid_.get(), 32, 2, true);
        ASSERT_TRUE(complex_result.available);
        ASSERT_TRUE(complex_result.delta_hr_ry);
        const auto complex_delta = global_values(*complex_result.delta_hr_ry);
        expect_close(complex_delta, reference_delta);
        const double global_elements = translations_.size() * orbitals * orbitals;
        const double expected_complex_reference = std::sqrt(expected_reference * expected_reference
            + global_elements * imaginary * imaginary);
        EXPECT_NEAR(complex_result.trial_hr_fro_ry, expected_complex_reference, tolerance);
        EXPECT_NEAR(complex_result.delta_hr_fro_ry, expected_difference, tolerance);
        for (int i = 0; i < complex_trial.get_nnr(); ++i)
        {
            EXPECT_EQ(complex_trial.get_wrapper()[i], complex_before[i]);
        }
        if (writer)
        {
            const auto rows = read_probe_file(output_path);
            ASSERT_EQ(rows.rows.size(), 3u);
            EXPECT_EQ(rows.headers, 1);
            EXPECT_EQ(rows.rows[0].step, 30);
            EXPECT_NEAR(rows.rows[0].difference, result.delta_hr_fro_ry, tolerance);
            EXPECT_DOUBLE_EQ(rows.rows[1].difference, 0.0);
        }
    }
    // Ownership also survives destruction of the probe and explicit moves.
    const auto* owner = result.delta_hr_ry.get();
    module_rt::OutputDensityHResidual moved(std::move(result));
    EXPECT_TRUE(moved.available);
    EXPECT_EQ(moved.delta_hr_ry.get(), owner);
    EXPECT_FALSE(result.available);
    EXPECT_FALSE(result.delta_hr_ry);
    EXPECT_EQ(result.step, -1);
    result = std::move(moved);
    EXPECT_TRUE(result.available);
    EXPECT_EQ(result.delta_hr_ry.get(), owner);
    EXPECT_FALSE(moved.available);
    EXPECT_FALSE(moved.delta_hr_ry);
    const auto after_move = global_values(*result.delta_hr_ry);
    expect_close(after_move, reference_delta);
    const auto after_h = global_values(*trial_h);
    EXPECT_EQ(after_h, preserved_h);
    for (int i = 0; i < trial.nc; ++i)
    {
        EXPECT_DOUBLE_EQ(trial.c[i], trial_values[i]);
        EXPECT_DOUBLE_EQ(output.c[i], output_values[i]);
    }
    EXPECT_EQ(grid_->get_trace_lo(), grid_trace);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), grid_context);
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_EQ(trial.nc, 0);
        EXPECT_GT(result.delta_hr_ry->get_nnr(), 0);
    }
}

TEST_F(GintVlTest, ExplicitProbeMeasuresWithoutDiagnosticInputOrWritableDirectory)
{
    initialize_grid(true);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const bool writer = rank_ == 0;
    // No rank creates a file. The absent child also proves construction and
    // measurement have no dependency on a writable diagnostics destination.
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    const std::string output_file = path + "td_output_h_closure.tsv";
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    const auto preserved_h = global_values(*trial_h);
    const auto grid_layout = grid_->get_ijr_info();
    const auto grid_trace = grid_->get_trace_lo();
    const auto* grid_context = &ModuleGint::Gint::get_gint_info();
    const auto reference_trial = direct_periodic_sum(false);
    auto reference_delta = direct_periodic_sum(true);
    for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
    const double expected_difference = norm(reference_delta);
    const double expected_reference = norm(reference_trial);
    const double expected_residual = expected_difference / std::max(1.0, expected_reference);
    const double tolerance = 5e-11 * std::max(1.0, expected_reference);
    module_rt::OutputDensityHProbeOptions options;
    options.measurement_enabled = true;
    options.require_supported = true;
    module_rt::OutputDensityHResidual result;
    {
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, path, options);
        // The constructor keeps immutable copies rather than borrowing mutable
        // caller options. This must neither disable measurement nor enable I/O.
        options.measurement_enabled = false;
        options.write_diagnostics = true;
        options.require_supported = false;
        probe.capture(trial, grid_.get(), 50, 1);
        const auto pending = probe.record_with_result(output, *trial_h, grid_.get(), 50, 1, false);
        EXPECT_FALSE(pending.available);
        result = probe.record_with_result(output, *trial_h, grid_.get(), 50, 1, true);
        EXPECT_THROW(probe.record_with_result(output, *trial_h, grid_.get(), 50, 1, true), std::runtime_error);
    }
    ASSERT_TRUE(result.available);
    ASSERT_TRUE(result.delta_hr_ry);
    EXPECT_EQ(result.step, 50);
    EXPECT_EQ(result.iteration, 1);
    const auto measured_delta = global_values(*result.delta_hr_ry);
    expect_close(measured_delta, reference_delta);
    EXPECT_NEAR(result.delta_hr_fro_ry, expected_difference, tolerance);
    EXPECT_NEAR(result.trial_hr_fro_ry, expected_reference, tolerance);
    EXPECT_NEAR(result.normalized_residual, expected_residual, tolerance);
    const auto after_h = global_values(*trial_h);
    EXPECT_EQ(after_h, preserved_h);
    EXPECT_EQ(grid_->get_ijr_info(), grid_layout);
    EXPECT_EQ(grid_->get_trace_lo(), grid_trace);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), grid_context);
    EXPECT_EQ(grid_->get_exec_precision(), ModuleGint::GintPrecision::fp64);
    EXPECT_FALSE(input.td_h_closure_diagnostics);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
    std::ifstream file(output_file);
    EXPECT_FALSE(file.good());
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_EQ(grid_->get_local_mgrid_num(), 0);
        EXPECT_GT(result.delta_hr_ry->get_nnr(), 0);
    }
}

TEST_F(GintVlTest, ExplicitProbeCanWriteWithDiagnosticInputDisabled)
{
    initialize_grid(false);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbeOptions options;
    options.measurement_enabled = true;
    options.write_diagnostics = true;
    options.require_supported = true;
    module_rt::OutputDensityHProbe probe(input, cell_, false, writer, path, options);
    probe.capture(trial, grid_.get(), 51, 1);
    const auto result = probe.record_with_result(output, *trial_h, grid_.get(), 51, 1, true);
    ASSERT_TRUE(result.available);
    EXPECT_FALSE(input.td_h_closure_diagnostics);
    if (writer)
    {
        const std::vector<int> steps = {51};
        const std::vector<int> iterations = {1};
        expect_probe_rows(path, steps, iterations, result.delta_hr_fro_ry, result.trial_hr_fro_ry);
    }
}

TEST_F(GintVlTest, ExplicitProbeCanStaySilentOrRequireAvailableMeasurement)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    const std::string output_file = path + "td_output_h_closure.tsv";
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbeOptions options;
    {
        module_rt::OutputDensityHProbe disabled(input, cell_, false, writer, path, options);
        disabled.capture(trial, nullptr, 0, 0);
        const auto unavailable = disabled.record_with_result(output, *trial_h, nullptr, 0, 0, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
    }
    options.measurement_enabled = true;
    {
        module_rt::OutputDensityHProbe unsupported(input, cell_, true, writer, path, options);
        unsupported.capture(trial, nullptr, 1, 1);
        const auto unavailable = unsupported.record_with_result(output, *trial_h, nullptr, 1, 1, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
    }
    options.require_supported = true;
    options.write_diagnostics = true;
    // Rejection precedes diagnostics I/O, including when a caller requested it.
    EXPECT_THROW({
        module_rt::OutputDensityHProbe required(input, cell_, true, writer, path, options);
    }, std::runtime_error);
    options.measurement_enabled = false;
    EXPECT_THROW({
        module_rt::OutputDensityHProbe required(input, cell_, false, writer, path, options);
    }, std::runtime_error);
    EXPECT_TRUE(input.td_h_closure_diagnostics);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
    std::ifstream file(output_file);
    EXPECT_FALSE(file.good());
}

TEST_F(GintVlTest, ExplicitProbeRejectsRankLocalOptionsAndSupportCollectively)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    if (size_ == 2)
    {
        for (int setting = 0; setting < 3; ++setting)
        {
            SCOPED_TRACE(setting);
            module_rt::OutputDensityHProbeOptions options;
            options.measurement_enabled = true;
            if (setting == 0) { options.measurement_enabled = rank_ == 0; }
            if (setting == 1) { options.write_diagnostics = rank_ == 0; }
            if (setting == 2) { options.require_supported = rank_ == 0; }
            EXPECT_THROW({
                module_rt::OutputDensityHProbe divergent(input, cell_, false, writer, path, options);
            }, std::runtime_error);
        }
    }
    module_rt::OutputDensityHProbeOptions options;
    options.measurement_enabled = true;
    options.require_supported = true;
    const bool local_exx = rank_ == size_ - 1;
    EXPECT_THROW({
        module_rt::OutputDensityHProbe unsupported(input, cell_, local_exx, writer, path, options);
    }, std::runtime_error);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
}

TEST_F(GintVlTest, ProbeResidualDisabledUnsupportedAndFailedCallsDoNotPublish)
{
    initialize_grid(false);
    auto input = probe_input();
    const bool writer = rank_ == 0;
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    {
        ProbeDirectory disabled_directory(writer);
        const std::string path = disabled_directory.output_path();
        input.td_h_closure_diagnostics = false;
        module_rt::OutputDensityHProbe disabled(input, cell_, false, writer, path);
        // A disabled API must return before even consulting an invalid grid.
        disabled.capture(trial, nullptr, 0, 0);
        const auto unavailable = disabled.record_with_result(output, *trial_h, nullptr, 0, 0, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
        EXPECT_EQ(unavailable.step, -1);
        if (writer)
        {
            std::ifstream file(path + "td_output_h_closure.tsv");
            std::string line;
            ASSERT_TRUE(static_cast<bool>(std::getline(file, line)));
            EXPECT_EQ(line, "# unsupported: diagnostic disabled");
        }
    }
    input.td_h_closure_diagnostics = true;
    {
        ProbeDirectory unsupported_directory(writer);
        const std::string path = unsupported_directory.output_path();
        module_rt::OutputDensityHProbe unsupported(input, cell_, true, writer, path);
        unsupported.capture(trial, nullptr, 1, 1);
        const auto unavailable = unsupported.record_with_result(output, *trial_h, nullptr, 1, 1, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
    }
    {
        ProbeDirectory directory(writer);
        const std::string path = directory.output_path();
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, path);
        probe.capture(trial, grid_.get(), 40, 1);
        auto invalid_output = potential_matrix(output_values);
        if (rank_ == size_ - 1) { invalid_output.c[0] = std::numeric_limits<double>::quiet_NaN(); }
        module_rt::OutputDensityHResidual unpublished;
        EXPECT_THROW(unpublished = probe.record_with_result(invalid_output, *trial_h, grid_.get(), 40, 1, true),
                     std::runtime_error);
        EXPECT_FALSE(unpublished.available);
        EXPECT_FALSE(unpublished.delta_hr_ry);
        if (writer)
        {
            const std::vector<int> none;
            expect_probe_rows(path, none, none, 0.0, 0.0);
        }
        const auto recovered = probe.record_with_result(output, *trial_h, grid_.get(), 40, 1, true);
        EXPECT_TRUE(recovered.available);
        EXPECT_TRUE(recovered.delta_hr_ry);
    }
}

TEST_F(GintVlTest, ProbeRejectsRankLocalChronologyAcceptanceAndPotentialErrorsCollectively)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
    if (size_ == 2)
    {
        const int divergent_step = 10 + rank_;
        EXPECT_THROW(probe.capture(trial, grid_.get(), divergent_step, 1), std::runtime_error);
    }
    probe.capture(trial, grid_.get(), 10, 1);
    if (size_ == 2)
    {
        const bool divergent_acceptance = rank_ == 0;
        EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 10, 1, divergent_acceptance), std::runtime_error);
        const int divergent_iteration = 1 + rank_;
        EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 10, divergent_iteration, true), std::runtime_error);
    }
    auto invalid_output = potential_matrix(output_values);
    auto invalid_trial = potential_matrix(trial_values);
    const int invalid_rank = size_ - 1;
    if (rank_ == invalid_rank)
    {
        invalid_output.c[0] = std::numeric_limits<double>::quiet_NaN();
        invalid_trial.c[0] = std::numeric_limits<double>::infinity();
    }
    EXPECT_THROW(probe.record(invalid_output, *trial_h, grid_.get(), 10, 1, true), std::runtime_error);
    EXPECT_THROW(probe.capture(invalid_trial, grid_.get(), 10, 2), std::runtime_error);
    if (writer)
    {
        const std::vector<int> none;
        expect_probe_rows(output_path, none, none, 0.0, 0.0);
    }
    // A fresh common capture recovers after a collectively failed capture.
    probe.capture(trial, grid_.get(), 10, 3);
    probe.record(output, *trial_h, grid_.get(), 10, 3, true);
    if (writer)
    {
        const auto reference_trial = direct_periodic_sum(false);
        auto reference_delta = direct_periodic_sum(true);
        for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
        const double expected_difference = norm(reference_delta);
        const double expected_reference = norm(reference_trial);
        const std::vector<int> steps = {10};
        const std::vector<int> iterations = {3};
        expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
    }
}

TEST_F(GintVlTest, ProbeFailedSameKeyReplacementInvalidatesEveryRankSnapshot)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
    probe.capture(trial, grid_.get(), 20, 1);

    auto replacement_values = trial_values;
    for (double& value : replacement_values) { value += 0.13; }
    auto replacement = potential_matrix(replacement_values);
    const int invalid_rank = size_ - 1;
    if (rank_ == invalid_rank)
    {
        replacement.c[0] = std::numeric_limits<double>::quiet_NaN();
    }
    // The valid rank sees a genuinely different replacement, while the bad
    // rank still had a valid old snapshot. A failed collective capture must
    // invalidate both, not permit a mixed old/new or stale accepted integral.
    EXPECT_THROW(probe.capture(replacement, grid_.get(), 20, 1), std::runtime_error);
    EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 20, 1, true), std::runtime_error);
    if (writer)
    {
        const std::vector<int> none;
        expect_probe_rows(output_path, none, none, 0.0, 0.0);
    }

    probe.capture(trial, grid_.get(), 20, 1);
    probe.record(output, *trial_h, grid_.get(), 20, 1, true);
    if (writer)
    {
        const auto reference_trial = direct_periodic_sum(false);
        auto reference_delta = direct_periodic_sum(true);
        for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
        const double expected_difference = norm(reference_delta);
        const double expected_reference = norm(reference_trial);
        const std::vector<int> steps = {20};
        const std::vector<int> iterations = {1};
        expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
    }
}
TEST_F(GintVlTest, CandidatePbeDeltaHrUsesRealHxcAndPreservesReferenceAndChargeCaches)
{
    initialize_grid(false);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    const BridgeChargeCopy before_reference(charges.reference);
    const BridgeChargeCopy before_candidate(charges.candidate);
    const auto xc_ids = XC_Functional::get_func_id();
    const int xc_type = XC_Functional::get_func_type();
    const bool xc_ked = XC_Functional::get_ked_flag();
    const double energy_before = elecstate::H_Hartree_pw::hartree_energy;
    elecstate::H_Hartree_pw::hartree_energy = 92.125;
    const auto* active_grid = &ModuleGint::Gint::get_gint_info();
    const auto local_geometry = ModuleGint::BigGrid::get_localcell_info();
    const auto unit_geometry = ModuleGint::BigGrid::get_unitcell_info();
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    const auto reference_hxc = elecstate::evaluate_pbe_hxc_snapshot(charges.reference, cell_, pp, 0);
    std::vector<double> reference_v(reference_hxc.hxc_ry.c, reference_hxc.hxc_ry.c + charges.pw.nrxx);
    auto full_reference = integrate(reference_v);
    // An arbitrary common fixed Hamiltonian contribution, not generated by
    // Hxc, makes accidental full-H/Hxc replacement observable.
    for (int i = 0; i < full_reference->get_nnr(); ++i)
    {
        full_reference->get_wrapper()[i] += 0.31 + 0.007 * i + 0.013 * rank_;
    }
    const auto href_before = global_values(*full_reference);
    const auto result = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false,
        charges.reference, charges.candidate, *full_reference, grid_.get(), pp, 0, 7, 2);
    ASSERT_TRUE(result.delta_hxc_hr.available);
    ASSERT_NE(result.delta_hxc_hr.delta_hr_ry, nullptr);
    EXPECT_EQ(result.delta_hxc_hr.delta_hr_ry->get_paraV(), &layout_);
    EXPECT_EQ(result.delta_hxc_hr.step, 7);
    EXPECT_EQ(result.delta_hxc_hr.iteration, 2);
    EXPECT_NEAR(result.reference_hxc.valence_electron_count, 0.0008 * cell_.omega, 1e-15);
    EXPECT_NEAR(result.candidate_hxc.valence_electron_count, 0.83 * 0.0008 * cell_.omega, 1e-15);
    EXPECT_LT(result.candidate_hxc.valence_electron_count, 0.1);
    const auto trial_grid = global_grid(result.reference_hxc.hxc_ry, charges.pw);
    const auto candidate_grid = global_grid(result.candidate_hxc.hxc_ry, charges.pw);
    auto delta_grid = candidate_grid;
    for (std::size_t i = 0; i < delta_grid.size(); ++i) { delta_grid[i] -= trial_grid[i]; }
    const auto expected_delta = direct_periodic_sum(delta_grid);
    const auto actual_delta = global_values(*result.delta_hxc_hr.delta_hr_ry);
    EXPECT_GT(norm(expected_delta), 1e-7);
    expect_close(actual_delta, expected_delta);
    EXPECT_NEAR(result.delta_hxc_hr.delta_hr_fro_ry, norm(expected_delta), 5e-11);
    EXPECT_NEAR(result.delta_hxc_hr.trial_hr_fro_ry, norm(href_before), 5e-11);
    // HContainer's copy ctor copies topology, not values: explicitly restore
    // Href values before adding the difference. All common fixed terms remain.
    hamilt::HContainer<double> full_candidate(*full_reference);
    full_candidate.add_value_intersection(*full_reference, 1.0);
    full_candidate.add_value_intersection(*result.delta_hxc_hr.delta_hr_ry, 1.0);
    auto expected_full = href_before;
    for (std::size_t i = 0; i < expected_full.size(); ++i) { expected_full[i] += expected_delta[i]; }
    expect_close(global_values(full_candidate), expected_full);
    EXPECT_EQ(global_values(*full_reference), href_before);
    before_reference.expect_unchanged(charges.reference);
    before_candidate.expect_unchanged(charges.candidate);
    EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy, 92.125);
    EXPECT_EQ(XC_Functional::get_func_id(), xc_ids);
    EXPECT_EQ(XC_Functional::get_func_type(), xc_type);
    EXPECT_EQ(XC_Functional::get_ked_flag(), xc_ked);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), active_grid);
    EXPECT_EQ(ModuleGint::BigGrid::get_localcell_info(), local_geometry);
    EXPECT_EQ(ModuleGint::BigGrid::get_unitcell_info(), unit_geometry);
    elecstate::H_Hartree_pw::hartree_energy = energy_before;
}

TEST_F(GintVlTest, CandidatePbeDeltaHrEqualDensityReverseRepeatedOwnersAndComplexAnchor)
{
    initialize_grid(false);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto full_reference = integrate(local_potential(false));
    const auto href_before = global_values(*full_reference);
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    auto first = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false,
        charges.reference, charges.candidate, *full_reference, grid_.get(), pp, 0, 1, 1);
    const auto first_values = global_values(*first.delta_hxc_hr.delta_hr_ry);
    auto repeat = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false,
        charges.reference, charges.candidate, *full_reference, grid_.get(), pp, 0, 1, 2);
    EXPECT_NE(first.delta_hxc_hr.delta_hr_ry.get(), repeat.delta_hxc_hr.delta_hr_ry.get());
    EXPECT_NE(first.reference_hxc.hxc_ry.c, repeat.reference_hxc.hxc_ry.c);
    EXPECT_EQ(first_values, global_values(*repeat.delta_hxc_hr.delta_hr_ry));
    auto reverse = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false,
        charges.candidate, charges.reference, *full_reference, grid_.get(), pp, 0, 1, 3);
    auto negative_first = first_values;
    for (auto& value : negative_first) { value = -value; }
    expect_close(global_values(*reverse.delta_hxc_hr.delta_hr_ry), negative_first);
    auto equal = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false,
        charges.reference, charges.reference, *full_reference, grid_.get(), pp, 0, 1, 4);
    EXPECT_DOUBLE_EQ(equal.delta_hxc_hr.delta_hr_fro_ry, 0.0);
    for (const auto value : global_values(*equal.delta_hxc_hr.delta_hr_ry)) { EXPECT_DOUBLE_EQ(value, 0.0); }
    hamilt::HContainer<double> unchanged_candidate(*full_reference);
    unchanged_candidate.add_value_intersection(*full_reference, 1.0);
    unchanged_candidate.add_value_intersection(*equal.delta_hxc_hr.delta_hr_ry, 1.0);
    EXPECT_EQ(global_values(unchanged_candidate), href_before);
    hamilt::HContainer<std::complex<double>> complex_anchor(&layout_);
    for (const auto& r : translations_)
    {
        complex_anchor.insert_pair(hamilt::AtomPair<std::complex<double>>(0, 0, r, &layout_));
    }
    complex_anchor.allocate(nullptr, true);
    for (int i = 0; i < complex_anchor.get_nnr(); ++i)
    {
        complex_anchor.get_wrapper()[i] = std::complex<double>(0.1 + i, -0.2 - i);
    }
    const std::vector<std::complex<double>> complex_before(complex_anchor.get_wrapper(),
        complex_anchor.get_wrapper() + complex_anchor.get_nnr());
    const auto complex_result = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false,
        charges.reference, charges.candidate, complex_anchor, grid_.get(), pp, 0, 1, 5);
    EXPECT_EQ(first_values, global_values(*complex_result.delta_hxc_hr.delta_hr_ry));
    for (int i = 0; i < complex_anchor.get_nnr(); ++i)
    {
        EXPECT_EQ(complex_anchor.get_wrapper()[i], complex_before[i]);
    }
    // Owned first result remains valid across later evaluations and mutations.
    repeat.delta_hxc_hr.delta_hr_ry->set_zero();
    repeat.reference_hxc.hxc_ry(0, 0) = 1234.0;
    EXPECT_EQ(first_values, global_values(*first.delta_hxc_hr.delta_hr_ry));
    EXPECT_NE(first.reference_hxc.hxc_ry(0, 0), 1234.0);
    EXPECT_EQ(global_values(*full_reference), href_before);
}

TEST_F(GintVlTest, CandidatePbeDeltaHrCollectivelyRejectsBadChargesGridAndScopeBeforeBackends)
{
    initialize_grid(false);
    auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto full_reference = integrate(local_potential(false));
    const auto href_before = global_values(*full_reference);
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    const auto evaluate = [&]() {
        return module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
            charges.candidate, *full_reference, grid_.get(), pp, 0, 2, 1);
    };
    const double rho = charges.candidate.rho[0][0];
    if (rank_ == 0) { charges.candidate.rho[0][0] = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(evaluate(), std::exception);
    charges.candidate.rho[0][0] = rho;
    const double core = charges.candidate.rho_core[0];
    if (rank_ == 0) { charges.candidate.rho_core[0] += 0.00001; }
    EXPECT_THROW(evaluate(), std::exception);
    charges.candidate.rho_core[0] = core;
    const int nrxx = charges.candidate.nrxx;
    if (rank_ == 0) { --charges.candidate.nrxx; }
    EXPECT_THROW(evaluate(), std::exception);
    charges.candidate.nrxx = nrxx;
    // Same nrxx/global dimensions; on MPI2 rank0 still has a valid slab range,
    // but its offset differs from Gint and must fail the pointwise index gate.
    const int start_z = charges.pw.startz_current;
    if (rank_ == 0) { ++charges.pw.startz_current; }
    EXPECT_THROW(evaluate(), std::exception);
    charges.pw.startz_current = start_z;
    const int poolrank = charges.pw.poolrank;
    if (rank_ == 0) { charges.pw.poolrank = -1; }
    EXPECT_THROW(evaluate(), std::exception);
    charges.pw.poolrank = poolrank;
    if (rank_ == 0) { input.kpar = 2; }
    EXPECT_THROW(evaluate(), std::exception);
    input.kpar = 1;
    EXPECT_THROW(module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
        charges.candidate, *full_reference, grid_.get(), pp, 1, 2, 1), std::exception);
    EXPECT_THROW(module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, true, charges.reference,
        charges.candidate, *full_reference, grid_.get(), pp, 0, 2, 1), std::exception);
    EXPECT_THROW(module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
        charges.candidate, *full_reference, nullptr, pp, 0, 2, 1), std::exception);
    EXPECT_EQ(global_values(*full_reference), href_before);
    // A rejected rank-local preflight must leave no private capture behind.
    const auto recovered = evaluate();
    EXPECT_TRUE(recovered.delta_hxc_hr.available);
}

TEST_F(GintVlTest, CandidatePbeDeltaHrRejectsEmptySlabsEvenThoughProbeSupportsThem)
{
    if (size_ != 2) { GTEST_SKIP() << "An empty Gint slab requires MPI2"; }
    initialize_grid(true);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto full_reference = integrate(local_potential(false));
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    EXPECT_THROW(module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
        charges.candidate, *full_reference, grid_.get(), pp, 0, 3, 1), std::exception);
}

TEST_F(GintVlTest, CandidatePbeDeltaHrRejectsMissingPairTranslationAndUnallocatedWorldAnchor)
{
    initialize_grid(false);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto valid_reference = integrate(local_potential(false));
    const auto href_before = global_values(*valid_reference);
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    for (int failure = 0; failure < 4; ++failure)
    {
        SCOPED_TRACE(failure);
        hamilt::HContainer<double> bad_reference(&layout_);
        for (std::size_t ir = 0; ir < translations_.size(); ++ir)
        {
            if (rank_ == 0 && (failure == 0 || (failure == 1 && ir == 0))) { continue; }
            bad_reference.insert_pair(hamilt::AtomPair<double>(0, 0, translations_[ir], &layout_));
        }
        if (rank_ != 0 || failure != 2) { bad_reference.allocate(nullptr, true); }
        if (rank_ == 0 && failure == 3)
        {
            ASSERT_GT(bad_reference.get_nnr(), 0);
            bad_reference.get_wrapper()[0] = std::numeric_limits<double>::infinity();
        }
        EXPECT_THROW(module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
            charges.candidate, bad_reference, grid_.get(), pp, 0, 4, failure + 1), std::exception);
    }
    EXPECT_EQ(global_values(*valid_reference), href_before);
    const auto recovered = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
        charges.candidate, *valid_reference, grid_.get(), pp, 0, 4, 5);
    EXPECT_TRUE(recovered.delta_hxc_hr.available);
}

TEST_F(GintVlTest, CandidatePbeDeltaHrCollectivelyRejectsGammaMergedReferenceAndGint)
{
    initialize_grid(false);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto full_reference = integrate(local_potential(false));
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    hamilt::HContainer<double> gamma_reference(*full_reference);
    if (rank_ == 0) { gamma_reference.fix_gamma(); }
    EXPECT_THROW(module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
        charges.candidate, gamma_reference, grid_.get(), pp, 0, 5, 1), std::exception);
    // The fixture, rather than the bridge, owns this deliberate context switch.
    ModuleGint::Gint::set_gint_info(nullptr);
    grid_.reset();
    grid_.reset(new ModuleGint::GintInfo(big_mesh, big_mesh, big_mesh, mesh, mesh, mesh,
        0, 0, start_big_z_, big_mesh, big_mesh, local_big_z_, &basis_, cell_, neighbors_,
        1, true, false, false, 1));
    ModuleGint::Gint::set_gint_info(grid_.get());
    EXPECT_THROW(module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
        charges.candidate, *full_reference, grid_.get(), pp, 0, 5, 2), std::exception);
}

TEST_F(GintVlTest, AllKCandidateDensityMatchesIndependentBlochRhoAndFeedsRealPbeGintBridge)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    const BridgeChargeCopy reference_before(charges.reference);
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    const auto blocks = candidate_blocks(layout_);
    const auto blocks_before = blocks;
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    const auto hxc = elecstate::evaluate_pbe_hxc_snapshot(charges.reference, cell_, pp, 0);
    auto reference_hr = integrate(std::vector<double>(hxc.hxc_ry.c, hxc.hxc_ry.c + charges.pw.nrxx));
    for (int i = 0; i < reference_hr->get_nnr(); ++i) { reference_hr->get_wrapper()[i] += 0.21 + 0.001 * i; }
    const auto hr_before = global_values(*reference_hr);
    psi::Psi<std::complex<double>> active_psi(2, layout_.ncol_bands, layout_.nrow, layout_.nrow, true);
    for (int k = 0; k < 2; ++k)
    {
        active_psi.fix_k(k);
        std::copy(blocks[k].begin(), blocks[k].end(), active_psi.get_pointer());
    }
    active_psi.fix_k(1);
    const auto* active_pointer = active_psi.get_pointer();
    const auto candidate = module_rt::build_all_k_candidate_density(input, cell_, charges.reference,
        *reference_hr, grid_.get(), layout_, points, weights, blocks, true,
        ModuleBase::Vector3<double>(0, 0, 0), module_rt::CandidateDensityPolicy::UnnormalizedCandidate, 2.0);
    EXPECT_NE(candidate.orbitals->get_pointer(), active_pointer);
    EXPECT_EQ(active_psi.get_current_k(), 1);
    EXPECT_EQ(active_psi.get_pointer(), active_pointer);
    EXPECT_EQ(blocks, blocks_before);
    for (std::size_t i = 0; i < blocks[1].size(); ++i) { EXPECT_EQ(active_pointer[i], blocks[1][i]); }
    for (int k = 0; k < 2; ++k)
    {
        for (int col = 0; col < layout_.ncol; ++col)
        {
            for (int row = 0; row < layout_.nrow; ++row)
            {
                const int a = layout_.local2global_row(row);
                const int b = layout_.local2global_col(col);
                std::complex<double> expected = 0.0;
                for (int band = 0; band < orbitals; ++band)
                {
                    expected += weights(k, band) * std::conj(candidate_coefficient(k, band, a))
                        * candidate_coefficient(k, band, b);
                }
                const auto actual = candidate.density->get_dmk_vec()[k][col * layout_.nrow + row];
                EXPECT_NEAR(std::abs(actual - expected), 0.0, 2e-13);
            }
        }
    }
    std::vector<double> expected_dmr(27 * orbitals * orbitals, 0.0);
    for (const auto& r : translations_)
    {
        for (int a = 0; a < orbitals; ++a)
        {
            for (int b = 0; b < orbitals; ++b)
            {
                double expected = 0.0;
                for (int k = 0; k < 2; ++k)
                {
                    const double angle = ModuleBase::TWO_PI * (points[k].x * r.x + points[k].y * r.y + points[k].z * r.z);
                    const std::complex<double> phase(std::cos(angle), std::sin(angle));
                    for (int band = 0; band < orbitals; ++band)
                    {
                        expected += (phase * weights(k, band) * std::conj(candidate_coefficient(k, band, a))
                                     * candidate_coefficient(k, band, b)).real();
                    }
                }
                expected_dmr[translation_slot(r) * orbitals * orbitals + a * orbitals + b] = expected;
            }
        }
    }
    expect_close(global_values(*candidate.density->get_dmr_vec()[0]), expected_dmr);
    const auto expected_rho = direct_candidate_density(points, weights);
    double expected_integral = 0.0;
    for (const double value : expected_rho) { expected_integral += value * cell_.omega / charges.pw.nxyz; }
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        const int x = ir / (charges.pw.ny * charges.pw.nplane);
        const int y = (ir / charges.pw.nplane) % charges.pw.ny;
        const int z = ir % charges.pw.nplane + charges.pw.startz_current;
        EXPECT_NEAR(candidate.charge->rho[0][ir], expected_rho[(x * mesh + y) * mesh + z], 2e-12);
        EXPECT_DOUBLE_EQ(candidate.charge->rho_core[ir], charges.reference.rho_core[ir]);
    }
    EXPECT_NEAR(candidate.raw_electron_count, expected_integral, 2e-12);
    EXPECT_DOUBLE_EQ(candidate.raw_electron_count, candidate.final_electron_count);
    EXPECT_DOUBLE_EQ(candidate.normalization_factor, 1.0);
    EXPECT_GT(std::abs(candidate.final_electron_count - 2.0), 1e-3);
    const auto result = module_rt::evaluate_candidate_pbe_delta_hr(input, cell_, false, charges.reference,
        *candidate.charge, *reference_hr, grid_.get(), pp, 0, 8, 1);
    auto delta_v = global_grid(result.candidate_hxc.hxc_ry, charges.pw);
    const auto reference_v = global_grid(result.reference_hxc.hxc_ry, charges.pw);
    for (std::size_t i = 0; i < delta_v.size(); ++i) { delta_v[i] -= reference_v[i]; }
    expect_close(global_values(*result.delta_hxc_hr.delta_hr_ry), direct_periodic_sum(delta_v));
    EXPECT_GT(result.delta_hxc_hr.delta_hr_fro_ry, 1e-5);
    EXPECT_NEAR(result.candidate_hxc.valence_electron_count, candidate.final_electron_count, 1e-14);
    reference_before.expect_unchanged(charges.reference);
    EXPECT_EQ(global_values(*reference_hr), hr_before);
}

TEST_F(GintVlTest, AllKCandidateRawDensityAddsReordersAndScalesWithoutRepeatedKWeights)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto reference_hr = integrate(local_potential(false));
    auto points = candidate_kpoints();
    auto weights = candidate_weights();
    auto blocks = candidate_blocks(layout_);
    const auto build = [&](const std::vector<ModuleBase::Vector3<double>>& k,
                           const ModuleBase::matrix& w,
                           const std::vector<std::vector<std::complex<double>>>& c) {
        return module_rt::build_all_k_candidate_density(input, cell_, charges.reference, *reference_hr,
            grid_.get(), layout_, k, w, c, true, ModuleBase::Vector3<double>(0, 0, 0),
            module_rt::CandidateDensityPolicy::UnnormalizedCandidate, 2.0);
    };
    const auto full = build(points, weights, blocks);
    std::vector<double> single_sum(charges.pw.nrxx, 0.0);
    for (int k = 0; k < 2; ++k)
    {
        ModuleBase::matrix one_weight(1, orbitals);
        for (int band = 0; band < orbitals; ++band) { one_weight(0, band) = weights(k, band); }
        const auto one = build({points[k]}, one_weight, {blocks[k]});
        for (int ir = 0; ir < charges.pw.nrxx; ++ir) { single_sum[ir] += one.charge->rho[0][ir]; }
    }
    for (int ir = 0; ir < charges.pw.nrxx; ++ir) { EXPECT_NEAR(single_sum[ir], full.charge->rho[0][ir], 1e-13); }
    std::swap(points[0], points[1]);
    std::swap(blocks[0], blocks[1]);
    for (int band = 0; band < orbitals; ++band) { std::swap(weights(0, band), weights(1, band)); }
    const auto reordered = build(points, weights, blocks);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir) { EXPECT_NEAR(reordered.charge->rho[0][ir], full.charge->rho[0][ir], 1e-13); }
    for (auto& block : blocks) { for (auto& value : block) { value *= 1.7; } }
    const auto scaled_c = build(points, weights, blocks);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir) { EXPECT_NEAR(scaled_c.charge->rho[0][ir], 2.89 * full.charge->rho[0][ir], 3e-13); }
    for (int k = 0; k < 2; ++k)
    {
        for (int band = 0; band < orbitals; ++band) { weights(k, band) *= 0.4; }
    }
    const auto scaled_w = build(points, weights, blocks);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir) { EXPECT_NEAR(scaled_w.charge->rho[0][ir], 0.4 * scaled_c.charge->rho[0][ir], 3e-13); }
}

TEST_F(GintVlTest, AllKCandidateLegacyPolicyMatchesProductionScaleButNotRawIntegral)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto reference_hr = integrate(local_potential(false));
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    auto blocks = candidate_blocks(layout_);
    const auto build = [&](const module_rt::CandidateDensityPolicy policy) {
        return module_rt::build_all_k_candidate_density(input, cell_, charges.reference, *reference_hr,
            grid_.get(), layout_, points, weights, blocks, true, ModuleBase::Vector3<double>(0, 0, 0), policy, 2.0);
    };
    const auto raw = build(module_rt::CandidateDensityPolicy::UnnormalizedCandidate);
    ASSERT_GT(raw.raw_electron_count, 0.1);
    const auto legacy = build(module_rt::CandidateDensityPolicy::LegacyNormalized);
    EXPECT_NEAR(legacy.final_electron_count, 2.0, 2e-13);
    EXPECT_DOUBLE_EQ(legacy.raw_electron_count, raw.raw_electron_count);
    EXPECT_DOUBLE_EQ(legacy.normalization_factor, 2.0 / raw.raw_electron_count);
    Charge production_oracle;
    production_oracle.set_rhopw(&charges.pw);
    production_oracle.allocate(1, false, false, 0);
    std::copy(raw.charge->rho[0], raw.charge->rho[0] + raw.charge->nrxx, production_oracle.rho[0]);
    // Only this independent test oracle invokes the legacy member, including
    // its standard warning-stream side effects. The factory has no such call.
    production_oracle.renormalize_rho(2.0, cell_.omega);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir) { EXPECT_NEAR(legacy.charge->rho[0][ir], production_oracle.rho[0][ir], 2e-14); }
    for (auto& block : blocks) { for (auto& value : block) { value *= 1.7; } }
    const auto scaled = build(module_rt::CandidateDensityPolicy::LegacyNormalized);
    EXPECT_NEAR(scaled.final_electron_count, 2.0, 2e-13);
    EXPECT_NEAR(scaled.raw_electron_count, 2.89 * legacy.raw_electron_count, 2e-12);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir) { EXPECT_NEAR(scaled.charge->rho[0][ir], legacy.charge->rho[0][ir], 3e-13); }
    // Legacy's global normalization is nonlinear; do not sum separately
    // normalized single-k results or assert Raw's additivity for this policy.
}

TEST_F(GintVlTest, AllKCandidateCollectivePreflightRejectsFramesShapesAndMetadataWithoutLiveWrites)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    const BridgeChargeCopy before(charges.reference);
    auto reference_hr = integrate(local_potential(false));
    const auto href_before = global_values(*reference_hr);
    auto points = candidate_kpoints();
    auto weights = candidate_weights();
    auto blocks = candidate_blocks(layout_);
    auto policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    double target = 2.0;
    bool fixed = true;
    ModuleBase::Vector3<double> a(0, 0, 0);
    const auto build = [&]() {
        return module_rt::build_all_k_candidate_density(input, cell_, charges.reference, *reference_hr,
            grid_.get(), layout_, points, weights, blocks, fixed, a, policy, target);
    };
    const auto saved = blocks;
    if (rank_ == 0) { blocks[0].pop_back(); }
    EXPECT_THROW(build(), std::exception);
    blocks = saved;
    if (rank_ == 0) { blocks[0][0] = std::complex<double>(std::numeric_limits<double>::quiet_NaN(), 0); }
    EXPECT_THROW(build(), std::exception);
    blocks = saved;
    if (rank_ == 0) { a.y = 0.01; }
    EXPECT_THROW(build(), std::exception);
    a.y = 0;
    if (rank_ == 0) { fixed = false; }
    EXPECT_THROW(build(), std::exception);
    fixed = true;
    if (rank_ == 0) { weights(0, 0) = -0.1; }
    EXPECT_THROW(build(), std::exception);
    weights = candidate_weights();
    const int descriptor_block = layout_.desc_wfc[5];
    if (rank_ == 0) { ++layout_.desc_wfc[5]; }
    EXPECT_THROW(build(), std::exception);
    layout_.desc_wfc[5] = descriptor_block;
    const int descriptor_lld = layout_.desc_wfc[8];
    if (rank_ == 0) { ++layout_.desc_wfc[8]; }
    EXPECT_THROW(build(), std::exception);
    layout_.desc_wfc[8] = descriptor_lld;
    const int local_bands = layout_.ncol_bands;
    if (rank_ == 0) { layout_.ncol_bands = 0; }
    EXPECT_THROW(build(), std::exception);
    layout_.ncol_bands = local_bands;
    const std::string pseudopotential_type = cell_.atoms[0].ncpp.pp_type;
    if (rank_ == 0) { cell_.atoms[0].ncpp.pp_type = "PAW"; }
    EXPECT_THROW(build(), std::exception);
    cell_.atoms[0].ncpp.pp_type = pseudopotential_type;
    if (size_ == 2)
    {
        // Each rank's local input shape is valid, but their metadata lengths
        // differ. Reject before any variable-length collective/PBLAS call.
        if (rank_ == 0)
        {
            points.resize(1);
            blocks.resize(1);
            ModuleBase::matrix one_k(1, orbitals);
            for (int band = 0; band < orbitals; ++band) { one_k(0, band) = weights(0, band); }
            weights = one_k;
        }
        EXPECT_THROW(build(), std::exception);
        points = candidate_kpoints();
        blocks = saved;
        weights = candidate_weights();
        const int global_bands = layout_.nbands;
        const int descriptor_bands = layout_.desc_wfc[3];
        if (rank_ == 0)
        {
            layout_.nbands = 1;
            layout_.desc_wfc[3] = 1;
            ModuleBase::matrix one_band(2, 1);
            for (int k = 0; k < 2; ++k) { one_band(k, 0) = weights(k, 0); }
            weights = one_band;
        }
        EXPECT_THROW(build(), std::exception);
        layout_.nbands = global_bands;
        layout_.desc_wfc[3] = descriptor_bands;
        weights = candidate_weights();
        if (rank_ == 0) { weights(0, 0) *= 1.1; }
        EXPECT_THROW(build(), std::exception);
        weights = candidate_weights();
        if (rank_ == 0) { points[0].x += 0.01; }
        EXPECT_THROW(build(), std::exception);
        points = candidate_kpoints();
        if (rank_ == 0) { target = 2.1; }
        EXPECT_THROW(build(), std::exception);
        target = 2.0;
        if (rank_ == 0) { policy = module_rt::CandidateDensityPolicy::LegacyNormalized; }
        EXPECT_THROW(build(), std::exception);
        policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    }
    for (auto& block : blocks) { std::fill(block.begin(), block.end(), std::complex<double>(0)); }
    const auto raw_zero = build();
    EXPECT_DOUBLE_EQ(raw_zero.raw_electron_count, 0.0);
    EXPECT_DOUBLE_EQ(raw_zero.final_electron_count, 0.0);
    policy = module_rt::CandidateDensityPolicy::LegacyNormalized;
    EXPECT_THROW(build(), std::exception);
    blocks = saved;
    target = 0.05;
    EXPECT_THROW(build(), std::exception); // Production final sum_rho domain.
    target = 2.0;
    const auto recovered = build();
    EXPECT_NEAR(recovered.final_electron_count, 2.0, 2e-13);
    before.expect_unchanged(charges.reference);
    EXPECT_EQ(global_values(*reference_hr), href_before);
}
TEST_F(GintVlTest, AllKDensityJetMatchesBlochDerivativesAndFullLegacyChain)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    const BridgeChargeCopy reference_before(charges.reference);
    auto anchor = integrate(local_potential(false));
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    const auto dense = dense_candidate_jet();
    const auto c0 = distribute_candidate(dense[0], layout_);
    const auto c1 = distribute_candidate(dense[1], layout_);
    const auto c2 = distribute_candidate(dense[2], layout_);
    const ModuleBase::Vector3<double> a0(0, 0, 0);
    const auto raw_policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    const auto normalized_policy = module_rt::CandidateDensityPolicy::LegacyNormalized;
    const auto raw = module_rt::build_all_k_candidate_density_jet(input, cell_, charges.reference,
        *anchor, grid_.get(), layout_, points, weights, c0, c1, c2, true, a0, raw_policy, 2.0);
    const auto legacy = module_rt::build_all_k_candidate_density_jet(input, cell_, charges.reference,
        *anchor, grid_.get(), layout_, points, weights, c0, c1, c2, true, a0, normalized_policy, 2.0);
    EXPECT_EQ(raw.raw_evaluations, 6);
    EXPECT_EQ(legacy.raw_evaluations, 6);
    const auto oracle = direct_candidate_jet(points, weights, dense);
    std::array<double, 3> integrals{{0, 0, 0}};
    for (int order = 0; order < 3; ++order)
    {
        for (const double value : oracle[order]) { integrals[order] += value * cell_.omega / charges.pw.nxyz; }
        EXPECT_NEAR(raw.raw_integrals[order], integrals[order], 3e-12);
    }
    ASSERT_GT(std::abs(integrals[1]), 1e-4);
    ASSERT_GT(std::abs(integrals[2]), 1e-4);
    const double factor = 2.0 / integrals[0];
    const double first_ratio = integrals[1] / integrals[0];
    const double second_ratio = integrals[2] / integrals[0];
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        const int i = pw_global_index(charges.pw, ir);
        EXPECT_NEAR(raw.base.charge->rho[0][ir], oracle[0][i], 2e-12);
        EXPECT_NEAR(raw.rho1[ir], oracle[1][i], 2e-12);
        EXPECT_NEAR(raw.rho2[ir], oracle[2][i], 2e-12);
        const double normalized_first = factor * (oracle[1][i] - first_ratio * oracle[0][i]);
        const double normalized_second = factor * (oracle[2][i] - 2*first_ratio*oracle[1][i]
            +(2*first_ratio*first_ratio-second_ratio)*oracle[0][i]);
        EXPECT_NEAR(legacy.base.charge->rho[0][ir], factor*oracle[0][i], 2e-12);
        EXPECT_NEAR(legacy.rho1[ir], normalized_first, 2e-12);
        EXPECT_NEAR(legacy.rho2[ir], normalized_second, 2e-12);
        EXPECT_DOUBLE_EQ(legacy.base.charge->rho_core[ir], charges.reference.rho_core[ir]);
    }
    EXPECT_NEAR(legacy.final_integrals[0], 2.0, 2e-12);
    EXPECT_NEAR(legacy.final_integrals[1], 0.0, 2e-12);
    EXPECT_NEAR(legacy.final_integrals[2], 0.0, 2e-12);
    EXPECT_EQ(raw.base.density->get_dmk_vec(), legacy.base.density->get_dmk_vec());
    EXPECT_EQ(global_values(*raw.base.density->get_dmr_vec()[0]), global_values(*legacy.base.density->get_dmr_vec()[0]));
    reference_before.expect_unchanged(charges.reference);
}

TEST_F(GintVlTest, AllKDensityJetPhaseAmplitudeAndDegenerateDirectionsUseCorrectSecondDerivative)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto anchor = integrate(local_potential(false));
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    const ModuleBase::Vector3<double> a0(0, 0, 0);
    auto dense = dense_candidate_jet();
    const auto evaluate = [&](const DenseCandidateJet& coefficients, const module_rt::CandidateDensityPolicy policy) {
        const auto c0 = distribute_candidate(coefficients[0], layout_);
        const auto c1 = distribute_candidate(coefficients[1], layout_);
        const auto c2 = distribute_candidate(coefficients[2], layout_);
        return module_rt::build_all_k_candidate_density_jet(input, cell_, charges.reference, *anchor,
            grid_.get(), layout_, points, weights, c0, c1, c2, true, a0, policy, 2.0);
    };
    const auto raw_policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    const auto legacy_policy = module_rt::CandidateDensityPolicy::LegacyNormalized;
    for (int k = 0; k < 2; ++k)
    {
        for (int band = 0; band < orbitals; ++band)
        {
            const double theta = 0.3 + 0.1*k + 0.17*band;
            for (int orbital = 0; orbital < orbitals; ++orbital)
            {
                const int i = band*orbitals+orbital;
                dense[1][k][i] = std::complex<double>(0, theta) * dense[0][k][i];
                dense[2][k][i] = -theta*theta*dense[0][k][i];
            }
        }
    }
    const auto phase = evaluate(dense, raw_policy);
    const double roundoff = 1024.0 * std::numeric_limits<double>::epsilon();
    for (int direction = 0; direction < 2; ++direction)
    {
        ASSERT_GT(phase.reconstruction_linf[direction], 0.0);
        const double budget = roundoff * phase.reconstruction_linf[direction];
        EXPECT_LE(phase.raw_linf[direction], budget);
        std::cout << "ALL_K_DENSITY_JET phase order=" << direction+1
                  << " error=" << std::setprecision(17) << phase.raw_linf[direction]
                  << " reconstruction=" << phase.reconstruction_linf[direction]
                  << " fraction=" << phase.signal_fraction[direction] << " budget=" << budget << std::endl;
    }
    for (int k = 0; k < 2; ++k)
    {
        for (std::size_t i = 0; i < dense[0][k].size(); ++i)
        {
            dense[1][k][i] = 0.2 * dense[0][k][i];
            dense[2][k][i] = -0.13 * dense[0][k][i];
        }
    }
    const auto amplitude = evaluate(dense, raw_policy);
    const auto legacy_amplitude = evaluate(dense, legacy_policy);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        EXPECT_NEAR(amplitude.rho1[ir], 0.4*amplitude.base.charge->rho[0][ir], 2e-13);
        EXPECT_NEAR(amplitude.rho2[ir], -0.18*amplitude.base.charge->rho[0][ir], 2e-13);
        EXPECT_NEAR(legacy_amplitude.rho1[ir], 0.0, 2e-13);
        EXPECT_NEAR(legacy_amplitude.rho2[ir], 0.0, 2e-13);
    }
    dense = dense_candidate_jet();
    for (auto& block : dense[1]) { std::fill(block.begin(), block.end(), std::complex<double>(0)); }
    const auto no_first = evaluate(dense, raw_policy);
    const auto no_first_oracle = direct_candidate_jet(points, weights, dense);
    EXPECT_EQ(no_first.raw_evaluations, 3);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        const int i = pw_global_index(charges.pw, ir);
        EXPECT_DOUBLE_EQ(no_first.rho1[ir], 0.0);
        EXPECT_NEAR(no_first.rho2[ir], no_first_oracle[2][i], 2e-13);
    }
    dense = dense_candidate_jet();
    for (auto& block : dense[0]) { std::fill(block.begin(), block.end(), std::complex<double>(0)); }
    const auto no_base = evaluate(dense, raw_policy);
    const auto no_base_oracle = direct_candidate_jet(points, weights, dense);
    EXPECT_EQ(no_base.raw_evaluations, 2);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        const int i = pw_global_index(charges.pw, ir);
        EXPECT_DOUBLE_EQ(no_base.base.charge->rho[0][ir], 0.0);
        EXPECT_DOUBLE_EQ(no_base.rho1[ir], 0.0);
        EXPECT_NEAR(no_base.rho2[ir], no_base_oracle[2][i], 2e-13);
    }
    EXPECT_THROW(evaluate(dense, legacy_policy), std::exception);
}

TEST_F(GintVlTest, AllKDensityJetRawReorderingSeparateKAndLocallyZeroDirections)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto anchor = integrate(local_potential(false));
    auto points = candidate_kpoints();
    auto weights = candidate_weights();
    auto dense = dense_candidate_jet();
    const ModuleBase::Vector3<double> a0(0, 0, 0);
    const auto raw_policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    const auto evaluate = [&](const DenseCandidateJet& coefficients,
                              const std::vector<ModuleBase::Vector3<double>>& k, const ModuleBase::matrix& w) {
        const auto c0 = distribute_candidate(coefficients[0], layout_);
        const auto c1 = distribute_candidate(coefficients[1], layout_);
        const auto c2 = distribute_candidate(coefficients[2], layout_);
        return module_rt::build_all_k_candidate_density_jet(input, cell_, charges.reference, *anchor,
            grid_.get(), layout_, k, w, c0, c1, c2, true, a0, raw_policy, 2.0);
    };
    const auto complete = evaluate(dense, points, weights);
    std::array<std::vector<double>, 2> sum;
    for (auto& order : sum) { order.assign(charges.pw.nrxx, 0.0); }
    for (int k = 0; k < 2; ++k)
    {
        DenseCandidateJet one;
        for (int order = 0; order < 3; ++order) { one[order] = {dense[order][k]}; }
        ModuleBase::matrix one_w(1, orbitals);
        for (int band = 0; band < orbitals; ++band) { one_w(0, band) = weights(k, band); }
        const std::vector<ModuleBase::Vector3<double>> one_k{points[k]};
        const auto contribution = evaluate(one, one_k, one_w);
        for (int ir = 0; ir < charges.pw.nrxx; ++ir)
        {
            sum[0][ir] += contribution.rho1[ir];
            sum[1][ir] += contribution.rho2[ir];
        }
    }
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        EXPECT_NEAR(sum[0][ir], complete.rho1[ir], 2e-13);
        EXPECT_NEAR(sum[1][ir], complete.rho2[ir], 2e-13);
    }
    std::swap(points[0], points[1]);
    for (auto& order : dense) { std::swap(order[0], order[1]); }
    for (int band = 0; band < orbitals; ++band) { std::swap(weights(0, band), weights(1, band)); }
    const auto reordered = evaluate(dense, points, weights);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        EXPECT_NEAR(reordered.rho1[ir], complete.rho1[ir], 2e-13);
        EXPECT_NEAR(reordered.rho2[ir], complete.rho2[ir], 2e-13);
    }
    dense = dense_candidate_jet();
    points = candidate_kpoints();
    weights = candidate_weights();
    for (int k = 0; k < 2; ++k)
    {
        for (int orbital = 0; orbital < orbitals; ++orbital) { dense[1][k][orbital] = 0.0; }
    }
    const auto local_zero = evaluate(dense, points, weights);
    const auto oracle = direct_candidate_jet(points, weights, dense);
    EXPECT_GT(local_zero.coefficient_max[1], 0.0);
    EXPECT_EQ(local_zero.raw_evaluations, 6);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        const int i = pw_global_index(charges.pw, ir);
        EXPECT_NEAR(local_zero.rho1[ir], oracle[1][i], 2e-13);
        EXPECT_NEAR(local_zero.rho2[ir], oracle[2][i], 2e-13);
    }
    // Different k points never interfere coherently in the density.
    dense = dense_candidate_jet();
    std::fill(dense[0][1].begin(), dense[0][1].end(), std::complex<double>(0));
    std::fill(dense[1][0].begin(), dense[1][0].end(), std::complex<double>(0));
    for (auto& block : dense[2]) { std::fill(block.begin(), block.end(), std::complex<double>(0)); }
    const auto disjoint = evaluate(dense, points, weights);
    for (const double value : disjoint.rho1) { EXPECT_NEAR(value, 0.0, 2e-13); }
}

TEST_F(GintVlTest, AllKDensityJetConditioningIgnoresOnlyExactZeroWeightsAndRestoresExponentRange)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto anchor = integrate(local_potential(false));
    const auto points = candidate_kpoints();
    auto weights = candidate_weights();
    auto dense = dense_candidate_jet();
    const ModuleBase::Vector3<double> a0(0, 0, 0);
    const auto raw_policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    const auto evaluate = [&]() {
        const auto c0 = distribute_candidate(dense[0], layout_);
        const auto c1 = distribute_candidate(dense[1], layout_);
        const auto c2 = distribute_candidate(dense[2], layout_);
        return module_rt::build_all_k_candidate_density_jet(input, cell_, charges.reference, *anchor,
            grid_.get(), layout_, points, weights, c0, c1, c2, true, a0, raw_policy, 2.0);
    };
    const auto ordinary = evaluate();
    for (int k = 0; k < 2; ++k)
    {
        weights(k, 1) = 0.0;
        for (auto& order : dense)
        {
            for (int orbital = 0; orbital < orbitals; ++orbital)
            {
                order[k][orbitals+orbital] = std::complex<double>(1e300, -1e300);
            }
        }
    }
    const auto inactive_huge = evaluate();
    const auto oracle = direct_candidate_jet(points, weights, dense);
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        const int i = pw_global_index(charges.pw, ir);
        EXPECT_NEAR(inactive_huge.rho1[ir], oracle[1][i], 2e-13);
        EXPECT_NEAR(inactive_huge.rho2[ir], oracle[2][i], 2e-13);
    }
    for (const double maximum : inactive_huge.coefficient_max) { EXPECT_LT(maximum, 2.0); }
    for (int k = 0; k < 2; ++k) { weights(k, 1) = std::numeric_limits<double>::denorm_min(); }
    EXPECT_THROW(evaluate(), std::exception); // Positive weights are NOT dropped.
    dense = dense_candidate_jet();
    weights = candidate_weights();
    for (auto& order : dense) { for (auto& block : order) { for (auto& value : block) { value *= 1e160; } } }
    for (int i = 0; i < weights.nr*weights.nc; ++i) { weights.c[i] *= 1e-20; }
    const auto large = evaluate(); // a*b alone overflows, restored rho stays finite.
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        EXPECT_NEAR(large.rho1[ir]/1e300, ordinary.rho1[ir], 2e-12);
        EXPECT_NEAR(large.rho2[ir]/1e300, ordinary.rho2[ir], 2e-12);
    }
    dense = dense_candidate_jet();
    weights = candidate_weights();
    for (auto& order : dense) { for (auto& block : order) { for (auto& value : block) { value *= 1e-200; } } }
    for (int i = 0; i < weights.nr*weights.nc; ++i) { weights.c[i] *= 1e200; }
    const auto small = evaluate(); // a*b alone underflows, restored rho stays finite.
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        EXPECT_NEAR(small.rho1[ir]/1e-200, ordinary.rho1[ir], 2e-12);
        EXPECT_NEAR(small.rho2[ir]/1e-200, ordinary.rho2[ir], 2e-12);
    }
}

TEST_F(GintVlTest, AllKDensityJetRejectsEveryDirectionShapeAndRankMetadataThenRecovers)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    const BridgeChargeCopy before(charges.reference);
    auto anchor = integrate(local_potential(false));
    auto points = candidate_kpoints();
    auto weights = candidate_weights();
    const auto dense = dense_candidate_jet();
    std::array<DenseCandidateBlocks, 3> local;
    for (int order = 0; order < 3; ++order) { local[order] = distribute_candidate(dense[order], layout_); }
    const auto saved = local;
    const ModuleBase::Vector3<double> a0(0, 0, 0);
    auto policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    double target = 2.0;
    const auto evaluate = [&]() {
        return module_rt::build_all_k_candidate_density_jet(input, cell_, charges.reference, *anchor,
            grid_.get(), layout_, points, weights, local[0], local[1], local[2], true, a0, policy, target);
    };
    for (int order = 0; order < 3; ++order)
    {
        if (rank_ == 0) { local[order][0].pop_back(); }
        EXPECT_THROW(evaluate(), std::exception);
        local = saved;
        if (rank_ == 0) { local[order][0][0] = std::numeric_limits<double>::quiet_NaN(); }
        EXPECT_THROW(evaluate(), std::exception);
        local = saved;
    }
    if (size_ == 2)
    {
        if (rank_ == 0) { policy = module_rt::CandidateDensityPolicy::LegacyNormalized; }
        EXPECT_THROW(evaluate(), std::exception);
        policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
        if (rank_ == 0) { target = 2.1; }
        EXPECT_THROW(evaluate(), std::exception);
        target = 2.0;
        if (rank_ == 0)
        {
            points.resize(1);
            for (auto& order : local) { order.resize(1); }
            ModuleBase::matrix one(1, orbitals);
            for (int band = 0; band < orbitals; ++band) { one(0, band) = weights(0, band); }
            weights = one;
        }
        EXPECT_THROW(evaluate(), std::exception);
        points = candidate_kpoints();
        weights = candidate_weights();
        local = saved;
    }
    const auto recovered = evaluate();
    EXPECT_EQ(recovered.raw_evaluations, 6);
    before.expect_unchanged(charges.reference);
    EXPECT_EQ(local, saved);
}
TEST_F(GintVlTest, AllKDensityJetFeedsRealPbeSecondResponseAndIndependentCoefficientPathOracle)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_, size_, rank_);
    auto anchor = integrate(local_potential(false));
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    const auto dense = dense_candidate_jet();
    const auto c0 = distribute_candidate(dense[0], layout_);
    const auto c1 = distribute_candidate(dense[1], layout_);
    const auto c2 = distribute_candidate(dense[2], layout_);
    const ModuleBase::Vector3<double> a0(0, 0, 0);
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    const module_rt::CandidateDensityPolicy policies[] = {
        module_rt::CandidateDensityPolicy::UnnormalizedCandidate,
        module_rt::CandidateDensityPolicy::LegacyNormalized};
    const double epsilons[] = {0.01, 0.005, 0.0025};
    for (const auto policy : policies)
    {
        const auto jet = module_rt::build_all_k_candidate_density_jet(input, cell_, charges.reference,
            *anchor, grid_.get(), layout_, points, weights, c0, c1, c2, true, a0, policy, 2.0);
        const auto response = elecstate::evaluate_pbe_hxc_second_response(
            *jet.base.charge, jet.rho1, jet.rho2, cell_, pp, 0);
        const auto first = elecstate::evaluate_pbe_hxc_response(*jet.base.charge, jet.rho1, cell_, pp, 0);
        const auto primal = elecstate::evaluate_pbe_hxc_snapshot(*jet.base.charge, cell_, pp, 0);
        for (int ir = 0; ir < charges.pw.nrxx; ++ir)
        {
            EXPECT_NEAR(response.first.hxc_ry(0, ir), first.hxc_ry(0, ir), 2e-12);
        }
        std::vector<double> first_grid(response.first.hxc_ry.c, response.first.hxc_ry.c + charges.pw.nrxx);
        std::vector<double> second_grid(response.second.hxc_ry.c, response.second.hxc_ry.c + charges.pw.nrxx);
        const auto hr1 = integrate(first_grid);
        const auto hr2 = integrate(second_grid);
        const auto global_first = global_grid(response.first.hxc_ry, charges.pw);
        const auto global_second = global_grid(response.second.hxc_ry, charges.pw);
        const auto expected_first = direct_periodic_sum(global_first);
        const auto expected_second = direct_periodic_sum(global_second);
        expect_close(global_values(*hr1), expected_first);
        expect_close(global_values(*hr2), expected_second);
        double last_first_error = 0.0;
        double last_second_error = 0.0;
        double first_scale = 0.0;
        double second_scale = 0.0;
        for (const double epsilon : epsilons)
        {
            std::array<elecstate::DensityPotentialSnapshot, 2> perturbed;
            for (int sign_index = 0; sign_index < 2; ++sign_index)
            {
                const double s = sign_index == 0 ? epsilon : -epsilon;
                DenseCandidateBlocks path = c0;
                for (std::size_t k = 0; k < path.size(); ++k)
                {
                    for (std::size_t i = 0; i < path[k].size(); ++i)
                    {
                        path[k][i] += s*c1[k][i] + 0.5*s*s*c2[k][i];
                    }
                }
                const auto state = module_rt::build_all_k_candidate_density(input, cell_, charges.reference,
                    *anchor, grid_.get(), layout_, points, weights, path, true, a0, policy, 2.0);
                perturbed[sign_index] = elecstate::evaluate_pbe_hxc_snapshot(*state.charge, cell_, pp, 0);
            }
            double first_error = 0.0;
            double second_error = 0.0;
            first_scale = 0.0;
            second_scale = 0.0;
            for (int ir = 0; ir < charges.pw.nrxx; ++ir)
            {
                const double first_fd = (perturbed[0].hxc_ry(0, ir)-perturbed[1].hxc_ry(0, ir))/(2*epsilon);
                const double second_fd = (perturbed[0].hxc_ry(0, ir)-2*primal.hxc_ry(0, ir)
                    +perturbed[1].hxc_ry(0, ir))/(epsilon*epsilon);
                const double error1 = first_fd-response.first.hxc_ry(0, ir);
                const double error2 = second_fd-response.second.hxc_ry(0, ir);
                first_error += error1*error1;
                second_error += error2*error2;
                first_scale += response.first.hxc_ry(0, ir)*response.first.hxc_ry(0, ir);
                second_scale += response.second.hxc_ry(0, ir)*response.second.hxc_ry(0, ir);
            }
            Parallel_Reduce::reduce_all(first_error);
            Parallel_Reduce::reduce_all(second_error);
            Parallel_Reduce::reduce_all(first_scale);
            Parallel_Reduce::reduce_all(second_scale);
            last_first_error = std::sqrt(first_error);
            last_second_error = std::sqrt(second_error);
            std::cout << "ALL_K_DENSITY_JET PBE policy=" << static_cast<int>(policy)
                      << " epsilon=" << epsilon << " first_error=" << last_first_error
                      << " second_error=" << last_second_error << std::endl;
        }
        const double first_budget = 2e-6 * std::max(1.0, std::sqrt(first_scale));
        const double second_budget = 2e-6 * std::max(1.0, std::sqrt(second_scale));
        EXPECT_LT(last_first_error, first_budget);
        EXPECT_LT(last_second_error, second_budget);
    }
}

module_rt::HybridFieldJet finite_phase_field()
{
    module_rt::HybridFieldJet field;
    field.a_ha = ModuleBase::Vector3<double>(0.13, -0.07, 0.09);
    field.e_ha = ModuleBase::Vector3<double>(0.017, 0.023, -0.011);
    field.e_dot_ha_per_au_time = ModuleBase::Vector3<double>(0.009, -0.007, 0.005);
    return field;
}

TEST_F(GintVlTest, FiniteAPhaseWeightsUseRowLatticeAndNonunitLat0)
{
    ModuleBase::Matrix3 lattice(1, .2, -.1, .05, 1.1, .3, .12, -.08, .9);
    const std::vector<Translation> keys{Translation(1,-2,1), Translation(-2,1,0)};
    const auto field = finite_phase_field();
    const auto phase = module_rt::make_hybrid_translation_phase_jet(keys, lattice, 3.4, field);
    // Hand Cartesian values independent of the implementation's matrix contraction.
    const double cartesian[2][3] = {{3.468, -7.072, .68}, {-6.63, 2.38, 1.7}};
    for (int r=0;r<2;++r)
    {
        const double a = .13*cartesian[r][0]-.07*cartesian[r][1]+.09*cartesian[r][2];
        const double e = .017*cartesian[r][0]+.023*cartesian[r][1]-.011*cartesian[r][2];
        const double d = .009*cartesian[r][0]-.007*cartesian[r][1]+.005*cartesian[r][2];
        const std::complex<double> p0(std::cos(a),std::sin(a));
        const std::complex<double> expected[3] = {p0, std::complex<double>(0,-e)*p0,
            std::complex<double>(-e*e,-d)*p0};
        for (int order=0;order<3;++order)
        {
            EXPECT_NEAR(std::abs(phase.derivative[order].at(keys[r])-expected[order]),0.0,3e-15);
            EXPECT_EQ(phase.derivative[order].size(),3u);
        }
    }
    auto fixed = field;
    fixed.e_ha = ModuleBase::Vector3<double>(0,0,0);
    fixed.e_dot_ha_per_au_time = ModuleBase::Vector3<double>(0,0,0);
    const auto zero = module_rt::make_hybrid_translation_phase_jet(keys,lattice,3.4,fixed);
    for (int order=1;order<3;++order)
    {
        ASSERT_FALSE(zero.derivative[order].empty());
        for (const auto& entry : zero.derivative[order]) { EXPECT_EQ(entry.second,std::complex<double>(0,0)); }
    }
}

TEST_F(GintVlTest, FiniteADensityJetMatchesIndependentBlochAndPrimalPbePath)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input=probe_input();
    BridgeCharges charges(cell_,size_,rank_);
    const BridgeChargeCopy preserved(charges.reference);
    auto anchor=integrate(local_potential(false));
    const auto anchor_before=global_values(*anchor);
    const auto points=candidate_kpoints();
    const auto weights=candidate_weights();
    const auto dense=dense_candidate_jet();
    const auto c0=distribute_candidate(dense[0],layout_);
    const auto c1=distribute_candidate(dense[1],layout_);
    const auto c2=distribute_candidate(dense[2],layout_);
    const auto saved=c0;
    const auto field=finite_phase_field();
    const auto pp=elecstate::DensitySnapshotPseudopotential::NormConserving;
    const module_rt::CandidateDensityPolicy policies[]={module_rt::CandidateDensityPolicy::UnnormalizedCandidate,
        module_rt::CandidateDensityPolicy::LegacyNormalized};
    for(const auto policy:policies)
    {
        auto expected=direct_phase_candidate_jet(points,weights,dense,field);
        if(policy==module_rt::CandidateDensityPolicy::LegacyNormalized)
        {
            double integrals[3]={0,0,0};
            for(int j=0;j<3;++j) for(double value:expected[j]) { integrals[j]+=value*cell_.omega/(mesh*mesh*mesh); }
            const double scale=2.0/integrals[0];
            const double ratio1=integrals[1]/integrals[0];
            const double ratio2=integrals[2]/integrals[0];
            for(std::size_t ir=0;ir<expected[0].size();++ir)
            {
                expected[2][ir]=scale*(expected[2][ir]-2*ratio1*expected[1][ir]
                    +(2*ratio1*ratio1-ratio2)*expected[0][ir]);
                expected[1][ir]=scale*(expected[1][ir]-ratio1*expected[0][ir]);
                expected[0][ir]*=scale;
            }
        }
        const auto jet=module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
            *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,policy,2.0);
        EXPECT_EQ(jet.phase_folds,6);
        EXPECT_EQ(jet.gint_evaluations,3);
        EXPECT_EQ(jet.dmk_diagnostics.evaluations,6);
        for(int ir=0;ir<charges.pw.nrxx;++ir)
        {
            const int full=pw_global_index(charges.pw,ir);
            EXPECT_NEAR(jet.base.charge->rho[0][ir],expected[0][full],2e-11);
            EXPECT_NEAR(jet.rho1[ir],expected[1][full],2e-11);
            EXPECT_NEAR(jet.rho2[ir],expected[2][full],2e-11);
        }
        if(policy==module_rt::CandidateDensityPolicy::LegacyNormalized)
        {
            EXPECT_NEAR(jet.final_integrals[0],2.0,2e-12);
            EXPECT_NEAR(jet.final_integrals[1],0.0,2e-12);
            EXPECT_NEAR(jet.final_integrals[2],0.0,2e-12);
        }
        const auto response=elecstate::evaluate_pbe_hxc_second_response(*jet.base.charge,jet.rho1,jet.rho2,cell_,pp,0);
        const auto primal=elecstate::evaluate_pbe_hxc_snapshot(*jet.base.charge,cell_,pp,0);
        for(const auto* matrix:{&response.first.hxc_ry,&response.second.hxc_ry})
        {
            std::vector<double> local(matrix->c,matrix->c+charges.pw.nrxx);
            const auto h=integrate(local);
            expect_close(global_values(*h),direct_periodic_sum(global_grid(*matrix,charges.pw)));
        }
        double last[4]={0,0,0,0};
        const double epsilons[]={.01,.005,.0025};
        for(double epsilon:epsilons)
        {
            std::array<module_rt::AllKCandidateDensity,2> states;
            std::array<elecstate::DensityPotentialSnapshot,2> potentials;
            for(int side=0;side<2;++side)
            {
                const double s=side==0?epsilon:-epsilon;
                auto path=c0;
                for(std::size_t k=0;k<path.size();++k) for(std::size_t i=0;i<path[k].size();++i)
                    { path[k][i]+=s*c1[k][i]+.5*s*s*c2[k][i]; }
                const auto a=field.a_ha-field.e_ha*s-field.e_dot_ha_per_au_time*(.5*s*s);
                states[side]=independent_phase_primal(input,charges.reference,*anchor,points,weights,path,a,policy);
                potentials[side]=elecstate::evaluate_pbe_hxc_snapshot(*states[side].charge,cell_,pp,0);
            }
            for(double& value:last) { value=0; }
            for(int ir=0;ir<charges.pw.nrxx;++ir)
            {
                const double rho1=(states[0].charge->rho[0][ir]-states[1].charge->rho[0][ir])/(2*epsilon);
                const double rho2=(states[0].charge->rho[0][ir]-2*jet.base.charge->rho[0][ir]
                    +states[1].charge->rho[0][ir])/(epsilon*epsilon);
                const double v1=(potentials[0].hxc_ry(0,ir)-potentials[1].hxc_ry(0,ir))/(2*epsilon);
                const double v2=(potentials[0].hxc_ry(0,ir)-2*primal.hxc_ry(0,ir)
                    +potentials[1].hxc_ry(0,ir))/(epsilon*epsilon);
                last[0]=std::max(last[0],std::abs(rho1-jet.rho1[ir]));
                last[1]=std::max(last[1],std::abs(rho2-jet.rho2[ir]));
                last[2]=std::max(last[2],std::abs(v1-response.first.hxc_ry(0,ir)));
                last[3]=std::max(last[3],std::abs(v2-response.second.hxc_ry(0,ir)));
            }
            for(double& value:last) { Parallel_Reduce::reduce_max(value); }
            std::cout<<"FINITE_A_JET FD policy="<<static_cast<int>(policy)<<" epsilon="<<epsilon
                <<" rho1="<<last[0]<<" rho2="<<last[1]<<" v1="<<last[2]<<" v2="<<last[3]<<std::endl;
        }
        for(double value:last) { EXPECT_LT(value,2e-6); }
    }
    preserved.expect_unchanged(charges.reference);
    EXPECT_EQ(c0,saved);
    EXPECT_EQ(global_values(*anchor),anchor_before);
}

TEST_F(GintVlTest, FiniteAPrimalReuseAndFirstOrderMatchFreshIndependentOwners)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_,size_,rank_);
    const BridgeChargeCopy preserved(charges.reference);
    auto anchor = integrate(local_potential(false));
    const auto anchor_before = global_values(*anchor);
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    const auto dense = dense_candidate_jet();
    const auto c0 = distribute_candidate(dense[0],layout_);
    const auto c1 = distribute_candidate(dense[1],layout_);
    const auto c2 = distribute_candidate(dense[2],layout_);
    const auto field = finite_phase_field();
    for (const auto policy : {module_rt::CandidateDensityPolicy::UnnormalizedCandidate,
                             module_rt::CandidateDensityPolicy::LegacyNormalized})
    {
        std::vector<double> raw;
        const auto primal = module_rt::build_all_k_candidate_phase_density(input,cell_,charges.reference,
            *anchor,grid_.get(),layout_,points,weights,c0,field.a_ha,policy,2.0,&raw);
        const auto raw_before = raw;
        const auto fresh = module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
            *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,policy,2.0);
        module_rt::CandidatePrimalDensityView hint;
        hint.base = &primal;
        hint.raw_rho = &raw;
        hint.grid = grid_.get();
        const auto shared = module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
            *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,policy,2.0,
            module_rt::CandidatePhaseDensityOrder::Second,&hint);
        const auto first = module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
            *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,policy,2.0,
            module_rt::CandidatePhaseDensityOrder::First,&hint);
        EXPECT_TRUE(shared.reused_primal_density);
        EXPECT_TRUE(first.reused_primal_density);
        EXPECT_EQ(shared.gint_evaluations,2);
        EXPECT_EQ(first.gint_evaluations,1);
        EXPECT_EQ(shared.phase_folds,6);
        EXPECT_EQ(first.phase_folds,3);
        EXPECT_EQ(shared.rho1,fresh.rho1);
        EXPECT_EQ(shared.rho2,fresh.rho2);
        EXPECT_EQ(first.rho1,fresh.rho1);
        EXPECT_TRUE(first.rho2.empty());
        EXPECT_TRUE(first.dmk_derivatives[1].empty());
        EXPECT_EQ(first.dmr_derivatives[1],nullptr);
        EXPECT_EQ(first.raw_integrals[2],0.0);
        EXPECT_EQ(first.final_integrals[2],0.0);
        EXPECT_NE(shared.base.charge.get(),primal.charge.get());
        EXPECT_NE(shared.base.charge->rho[0],primal.charge->rho[0]);
        for (int ir = 0; ir < charges.pw.nrxx; ++ir)
        {
            EXPECT_EQ(shared.base.charge->rho[0][ir],fresh.base.charge->rho[0][ir]);
            EXPECT_EQ(first.base.charge->rho[0][ir],fresh.base.charge->rho[0][ir]);
        }
        EXPECT_EQ(raw,raw_before);
    }
    preserved.expect_unchanged(charges.reference);
    EXPECT_EQ(global_values(*anchor),anchor_before);
}

TEST_F(GintVlTest, FiniteAPrimalReuseFallbackAndDerivativeOrderAreCollective)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_,size_,rank_);
    auto anchor = integrate(local_potential(false));
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    const auto dense = dense_candidate_jet();
    const auto c0 = distribute_candidate(dense[0],layout_);
    const auto c1 = distribute_candidate(dense[1],layout_);
    const auto c2 = distribute_candidate(dense[2],layout_);
    const auto field = finite_phase_field();
    const auto policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    std::vector<double> raw;
    const auto primal = module_rt::build_all_k_candidate_phase_density(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,field.a_ha,policy,2.0,&raw);
    const auto original_raw = raw;
    const auto fresh = module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,policy,2.0);
    module_rt::CandidatePrimalDensityView hint;
    hint.base = &primal;
    hint.raw_rho = &raw;
    hint.grid = grid_.get();
    auto order = module_rt::CandidatePhaseDensityOrder::Second;
    const auto evaluate = [&]() {
        return module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
            *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,policy,2.0,order,&hint);
    };
    for (int invalid = 0; invalid < 4; ++invalid)
    {
        if (rank_ == 0)
        {
            if (invalid == 0) { raw[0] += 1e-5; }
            if (invalid == 1) { raw.pop_back(); }
            if (invalid == 2) { hint.grid = nullptr; }
            if (invalid == 3) { hint.base = nullptr; }
        }
        const auto fallback = evaluate();
        EXPECT_FALSE(fallback.reused_primal_density);
        EXPECT_EQ(fallback.gint_evaluations,3);
        EXPECT_EQ(fallback.rho1,fresh.rho1);
        EXPECT_EQ(fallback.rho2,fresh.rho2);
        for (int ir = 0; ir < charges.pw.nrxx; ++ir)
        {
            EXPECT_EQ(fallback.base.charge->rho[0][ir],fresh.base.charge->rho[0][ir]);
        }
        raw = original_raw;
        hint.base = &primal;
        hint.grid = grid_.get();
    }
    auto other_c0 = c0;
    for (auto& block : other_c0)
    {
        for (auto& value : block) { value *= 1.01; }
    }
    std::vector<double> other_raw;
    const auto other = module_rt::build_all_k_candidate_phase_density(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,other_c0,field.a_ha,policy,2.0,&other_raw);
    hint.base = &other;
    hint.raw_rho = &other_raw;
    const auto changed_dmr = evaluate();
    EXPECT_FALSE(changed_dmr.reused_primal_density);
    EXPECT_EQ(changed_dmr.rho1,fresh.rho1);
    hint.base = &primal;
    hint.raw_rho = &raw;
    order = static_cast<module_rt::CandidatePhaseDensityOrder>(0);
    EXPECT_THROW(evaluate(),std::exception);
    order = module_rt::CandidatePhaseDensityOrder::Second;
    if (size_ == 2)
    {
        if (rank_ == 0) { order = module_rt::CandidatePhaseDensityOrder::First; }
        EXPECT_THROW(evaluate(),std::exception);
        order = module_rt::CandidatePhaseDensityOrder::Second;
    }
    const auto recovered = evaluate();
    EXPECT_TRUE(recovered.reused_primal_density);
    EXPECT_EQ(recovered.rho1,fresh.rho1);
}

TEST_F(GintVlTest, FiniteAPrimalReuseRejectsNonzeroDmrWhoseSquaredNormUnderflows)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input = probe_input();
    BridgeCharges charges(cell_,size_,rank_);
    auto anchor = integrate(local_potential(false));
    const auto points = candidate_kpoints();
    const auto weights = candidate_weights();
    const auto dense = dense_candidate_jet();
    auto tiny = distribute_candidate(dense[0],layout_);
    auto zero = tiny;
    for (std::size_t k = 0; k < tiny.size(); ++k)
    {
        for (std::size_t i = 0; i < tiny[k].size(); ++i)
        {
            tiny[k][i] *= 1e-100;
            zero[k][i] = std::complex<double>(0.0,0.0);
        }
    }
    const auto field = finite_phase_field();
    const auto policy = module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    std::vector<double> raw;
    const auto primal = module_rt::build_all_k_candidate_phase_density(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,zero,field.a_ha,policy,2.0,&raw);
    module_rt::CandidatePrimalDensityView hint;
    hint.base = &primal;
    hint.raw_rho = &raw;
    hint.grid = grid_.get();
    const auto actual = module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,tiny,zero,zero,field,policy,2.0,
        module_rt::CandidatePhaseDensityOrder::First,&hint);
    EXPECT_FALSE(actual.reused_primal_density);
    EXPECT_EQ(actual.gint_evaluations,2);
    double maximum = 0.0;
    for (int ir = 0; ir < charges.pw.nrxx; ++ir)
    {
        maximum = std::max(maximum,std::abs(actual.base.charge->rho[0][ir]));
    }
    Parallel_Reduce::reduce_max(maximum);
    EXPECT_GT(maximum,0.0);
}

TEST_F(GintVlTest, FiniteAZeroDerivativeMapsAndMissingCrossTermsAreDetectable)
{
    initialize_grid(false);
    initialize_runtime_layout(layout_);
    const auto input=probe_input();
    BridgeCharges charges(cell_,size_,rank_);
    auto anchor=integrate(local_potential(false));
    const auto points=candidate_kpoints(); const auto weights=candidate_weights();
    const auto dense=dense_candidate_jet();
    const auto c0=distribute_candidate(dense[0],layout_);
    const auto c1=distribute_candidate(dense[1],layout_);
    const auto c2=distribute_candidate(dense[2],layout_);
    auto field=finite_phase_field();
    const auto raw=module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    const auto correct=module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,raw,2.0);
    // Deliberate negative controls: remove exactly 2*D1*p1 or D0*p2 from rho2.
    module_dm::DensityMatrix<std::complex<double>,double> scratch(&layout_,1,points,static_cast<int>(points.size()),1);
    scratch.init_dmr(*anchor);
    for(int omitted=0;omitted<2;++omitted)
    {
        scratch.get_dmk_vec()=omitted==0?correct.dmk_derivatives[0]:correct.base.density->get_dmk_vec();
        scratch.cal_dmr_td(correct.phases.derivative[omitted==0?1:2],field.a_ha,-1);
        Charge term; term.set_rhopw(&charges.pw); term.allocate(1,false,false,0);
        LCAO_domain::dm2rho(scratch.get_dmr_vec(),1,&term,2.0,cell_.omega,true);
        double omitted_norm=0;
        for(int ir=0;ir<term.nrxx;++ir)
            { omitted_norm=std::max(omitted_norm,std::abs(term.rho[0][ir]*(omitted==0?2:1))); }
        Parallel_Reduce::reduce_max(omitted_norm);
        EXPECT_GT(omitted_norm,1e-6);
        std::cout<<"FINITE_A_JET omitted_term="<<omitted<<" rho2_error="<<omitted_norm<<std::endl;
    }
    field.e_ha=ModuleBase::Vector3<double>(0,0,0);
    field.e_dot_ha_per_au_time=ModuleBase::Vector3<double>(0,0,0);
    const auto fixed=module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,raw,2.0);
    const auto expected=direct_phase_candidate_jet(points,weights,dense,field);
    for(int order=1;order<3;++order)
    {
        EXPECT_EQ(fixed.phases.derivative[order].size(),fixed.phases.derivative[0].size());
        for(const auto& entry:fixed.phases.derivative[order]) { EXPECT_EQ(entry.second,std::complex<double>(0,0)); }
        const auto& actual=order==1?fixed.rho1:fixed.rho2;
        for(int ir=0;ir<charges.pw.nrxx;++ir) { EXPECT_NEAR(actual[ir],expected[order][pw_global_index(charges.pw,ir)],2e-11); }
    }
    auto phase_only=dense;
    for(int order=1;order<3;++order) for(auto& k:phase_only[order]) std::fill(k.begin(),k.end(),std::complex<double>(0,0));
    const auto zero=distribute_candidate(phase_only[1],layout_);
    field=finite_phase_field();
    const auto pure=module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,zero,zero,field,raw,2.0);
    const auto pure_expected=direct_phase_candidate_jet(points,weights,phase_only,field);
    for(int order=1;order<3;++order)
    {
        double signal=0;
        const auto& actual=order==1?pure.rho1:pure.rho2;
        for(int ir=0;ir<charges.pw.nrxx;++ir)
        {
            signal=std::max(signal,std::abs(actual[ir]));
            EXPECT_NEAR(actual[ir],pure_expected[order][pw_global_index(charges.pw,ir)],2e-11);
        }
        Parallel_Reduce::reduce_max(signal); EXPECT_GT(signal,1e-6);
    }
}

TEST_F(GintVlTest, FiniteAKPlusARepresentationCovarianceReachesPbeAndGint)
{
    initialize_grid(false); initialize_runtime_layout(layout_);
    const auto input=probe_input(); BridgeCharges charges(cell_,size_,rank_);
    auto anchor=integrate(local_potential(false));
    auto points=candidate_kpoints(); const auto weights=candidate_weights();
    const auto dense=dense_candidate_jet();
    const auto c0=distribute_candidate(dense[0],layout_);
    const auto c1=distribute_candidate(dense[1],layout_);
    const auto c2=distribute_candidate(dense[2],layout_);
    auto field=finite_phase_field();
    const auto raw=module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    const auto left=module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,raw,2.0);
    const ModuleBase::Vector3<double> kappa(.07,-.03,.02);
    for(auto& point:points) { point=point+kappa; }
    field.a_ha=field.a_ha-kappa*(ModuleBase::TWO_PI/length);
    const auto right=module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,raw,2.0);
    const auto pp=elecstate::DensitySnapshotPseudopotential::NormConserving;
    const auto vl=elecstate::evaluate_pbe_hxc_second_response(*left.base.charge,left.rho1,left.rho2,cell_,pp,0);
    const auto vr=elecstate::evaluate_pbe_hxc_second_response(*right.base.charge,right.rho1,right.rho2,cell_,pp,0);
    for(int ir=0;ir<charges.pw.nrxx;++ir)
    {
        EXPECT_NEAR(left.base.charge->rho[0][ir],right.base.charge->rho[0][ir],2e-12);
        EXPECT_NEAR(left.rho1[ir],right.rho1[ir],2e-12);
        EXPECT_NEAR(left.rho2[ir],right.rho2[ir],2e-12);
        EXPECT_NEAR(vl.first.hxc_ry(0,ir),vr.first.hxc_ry(0,ir),2e-11);
        EXPECT_NEAR(vl.second.hxc_ry(0,ir),vr.second.hxc_ry(0,ir),2e-11);
    }
    for(int order=0;order<2;++order)
    {
        const auto& a=order==0?vl.first.hxc_ry:vl.second.hxc_ry;
        const auto& b=order==0?vr.first.hxc_ry:vr.second.hxc_ry;
        const auto ah=integrate(std::vector<double>(a.c,a.c+a.nc));
        const auto bh=integrate(std::vector<double>(b.c,b.c+b.nc));
        expect_close(global_values(*ah),global_values(*bh));
    }
}

TEST_F(GintVlTest, FiniteAInvalidLocalInputAndMetadataRejectCollectivelyThenRecover)
{
    initialize_grid(false); initialize_runtime_layout(layout_);
    const auto input=probe_input(); BridgeCharges charges(cell_,size_,rank_);
    const BridgeChargeCopy saved(charges.reference);
    auto anchor=integrate(local_potential(false));
    const auto points=candidate_kpoints(); const auto weights=candidate_weights();
    const auto dense=dense_candidate_jet();
    const auto c0=distribute_candidate(dense[0],layout_);
    auto c1=distribute_candidate(dense[1],layout_);
    auto c2=distribute_candidate(dense[2],layout_);
    auto field=finite_phase_field();
    auto policy=module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    const auto evaluate=[&]() { return module_rt::build_all_k_candidate_phase_density_jet(input,cell_,charges.reference,
        *anchor,grid_.get(),layout_,points,weights,c0,c1,c2,field,policy,2.0); };
    for(int part=0;part<3;++part)
    {
        if(rank_==0)
        {
            if(part==0) field.a_ha.x=std::numeric_limits<double>::quiet_NaN();
            if(part==1) field.e_ha.y=std::numeric_limits<double>::infinity();
            if(part==2) field.e_dot_ha_per_au_time.z=std::numeric_limits<double>::quiet_NaN();
        }
        EXPECT_THROW(evaluate(),std::exception); field=finite_phase_field();
    }
    if(rank_==0) { c2[0].pop_back(); }
    EXPECT_THROW(evaluate(),std::exception); c2=distribute_candidate(dense[2],layout_);
    if(rank_==0) { c1[0][0]=std::complex<double>(std::numeric_limits<double>::quiet_NaN(),0); }
    EXPECT_THROW(evaluate(),std::exception); c1=distribute_candidate(dense[1],layout_);
    if(size_==2)
    {
        for(int part=0;part<3;++part)
        {
            if(rank_==0)
            {
                if(part==0) field.a_ha.x+=.001;
                if(part==1) field.e_ha.y+=.001;
                if(part==2) field.e_dot_ha_per_au_time.z+=.001;
            }
            EXPECT_THROW(evaluate(),std::exception); field=finite_phase_field();
        }
        if(rank_==0) policy=module_rt::CandidateDensityPolicy::LegacyNormalized;
        EXPECT_THROW(evaluate(),std::exception); policy=module_rt::CandidateDensityPolicy::UnnormalizedCandidate;
    }
    const auto recovered=evaluate(); EXPECT_EQ(recovered.phase_folds,6);
    saved.expect_unchanged(charges.reference);
}

TEST_F(GintVlTest, WholeStagePrimalDensityEntryMatchesIndependentPhaseFold)
{
    initialize_grid(false); initialize_stage_layout(); const auto input=probe_input();
    BridgeCharges charges(cell_,size_,rank_);
    Parallel_Grid pgrid(mesh,mesh,mesh,charges.pw.nplane,charges.pw.nrxx,1,charges.pw.nplane);
    charges.reference.pgrid=&pgrid;
    auto anchor=integrate(local_potential(false));
    const auto points=candidate_kpoints(); const auto weights=candidate_weights();
    const auto dense=dense_candidate_jet(); const auto c0=distribute_candidate(dense[0],layout_);
    for(const auto policy:{module_rt::CandidateDensityPolicy::UnnormalizedCandidate,module_rt::CandidateDensityPolicy::LegacyNormalized})
    {
        const ModuleBase::Vector3<double> a(.13,-.07,.09);
        const auto actual=module_rt::build_all_k_candidate_phase_density(input,cell_,charges.reference,*anchor,grid_.get(),
            layout_,points,weights,c0,a,policy,2.0);
        const auto expected=independent_phase_primal(input,charges.reference,*anchor,points,weights,c0,a,policy);
        EXPECT_EQ(actual.charge->pgrid,&pgrid);
        for(int ir=0;ir<charges.pw.nrxx;++ir) { EXPECT_NEAR(actual.charge->rho[0][ir],expected.charge->rho[0][ir],2e-12); }
    }
}

TEST_F(GintVlTest, WholeStageJointTwoKMatchesIndependentPrimalFrechetDifferences)
{
    initialize_grid(false); initialize_stage_layout();
    for(const auto policy:{module_rt::CandidateDensityPolicy::UnnormalizedCandidate,module_rt::CandidateDensityPolicy::LegacyNormalized})
        for(const bool driven:{false,true}) { run_whole_stage_fd(policy,driven); }
}

TEST_F(GintVlMultiOccupiedTest, WholeStageMultiOccupiedNonidentityGramMatchesIndependentPrimalDifferences)
{
    initialize_grid(false); initialize_stage_layout();
    for(const auto policy:{module_rt::CandidateDensityPolicy::UnnormalizedCandidate,module_rt::CandidateDensityPolicy::LegacyNormalized})
        for(const bool driven:{false,true}) { run_whole_stage_fd(policy,driven); }
}

TEST_F(GintVlMultiOccupiedTest, WholeStageRejectsBadMetadataQAndTagsThenRecoversWithoutPublication)
{
    initialize_grid(false); initialize_stage_layout();
    auto data=synthetic_stage(module_rt::CandidateDensityPolicy::LegacyNormalized);
    auto reference=data->reference;
    module_rt::AllKCandidateStagePoint point; point.time_ha=.37;
    point.vector_potential_ha=ModuleBase::Vector3<double>(.13,-.07,.09);
    point.electric_field_ha=ModuleBase::Vector3<double>(.017,.023,-.011);
    auto q=data->q; module_rt::AllKCandidateStageSettings settings;
    int tag=100; const auto original=reference;
    const auto attempt=[&]() { return module_rt::evaluate_all_k_candidate_stage(reference,point,q,.04,tag,settings); };
    if(rank_==0) { reference.selected[0].pop_back(); }
    EXPECT_THROW(attempt(),std::exception); reference=original;
    if(rank_==0) { reference.full_weights(0,reference.selected[0][0])*=.8; }
    EXPECT_THROW(attempt(),std::exception); reference=original;
    if(rank_==0) { reference.full_weights(0,1)=.1; }
    EXPECT_THROW(attempt(),std::exception); reference=original;
    if(rank_==0) { reference.captured_hr_source=&tag; }
    EXPECT_THROW(attempt(),std::exception); reference=original;
    if(rank_==0) { settings.affine.minimum_rcond=-1; }
    EXPECT_THROW(attempt(),std::exception); settings=module_rt::AllKCandidateStageSettings();
    if(rank_==0) { point.field_first_ha.x=std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(attempt(),std::exception); point.field_first_ha.x=0;
    if(rank_==0) { q[0].pop_back(); }
    EXPECT_THROW(attempt(),std::exception); q=data->q;
    if(size_==2)
    {
        if(rank_==1) { q[0][0]+=.001; }
        EXPECT_THROW(attempt(),std::exception); q=data->q;
        if(rank_==1) { ++tag; }
        EXPECT_THROW(attempt(),std::exception); tag=100;
        if(rank_==1) { point.time_ha+=.001; }
        EXPECT_THROW(attempt(),std::exception); point.time_ha=.37;
        if(rank_==1) { reference.density_policy=module_rt::CandidateDensityPolicy::UnnormalizedCandidate; }
        EXPECT_THROW(attempt(),std::exception); reference=original;
        if(rank_==1) { reference.k_direct[0].x+=.001; }
        EXPECT_THROW(attempt(),std::exception); reference=original;
    }
    const auto recovered=attempt();
    EXPECT_EQ(recovered.report.matrix_replications,20);
    EXPECT_EQ(data->q,q);
}

TEST_F(GintVlTest, JointPbeSingleStepUsesActualStageAndFreshOriginalEquation)
{
    initialize_grid(false); initialize_stage_layout();
    for(const auto policy:{module_rt::CandidateDensityPolicy::UnnormalizedCandidate,module_rt::CandidateDensityPolicy::LegacyNormalized})
        { run_joint_single_step(policy); }
}
TEST_F(GintVlMultiOccupiedTest, JointPbeMultiOccupiedSingleStepRetainsNonidentityGram)
{
    initialize_grid(false); initialize_stage_layout();
    for(const auto policy:{module_rt::CandidateDensityPolicy::UnnormalizedCandidate,module_rt::CandidateDensityPolicy::LegacyNormalized})
        { run_joint_single_step(policy); }
}
TEST_F(GintVlMultiOccupiedTest, JointPbeGlobalSampledNodeOrderAgainstIndependentPrimalRk4)
{
    initialize_grid(false); initialize_stage_layout();
    for(const auto policy:{module_rt::CandidateDensityPolicy::UnnormalizedCandidate,module_rt::CandidateDensityPolicy::LegacyNormalized})
        { run_joint_global_order(policy); }
}
TEST_F(GintVlMultiOccupiedTest, SingleStageAnchorMatchesFullDefectAtNonorthogonalPredictor)
{
    initialize_grid(false);
    initialize_stage_layout();
    auto data = synthetic_stage(module_rt::CandidateDensityPolicy::LegacyNormalized);
    const auto point = joint_clock_point(.37);
    const double h = .04;
    module_rt::AllKCandidateStageSettings settings;
    settings.affine.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
    module_rt::AllKPtBlocks generators;
    const auto anchor = module_rt::evaluate_all_k_candidate_anchor(data->reference, point, data->q, h, 20,
                                                                  settings, generators);
    const auto evaluate_primal = module_rt::prepare_all_k_candidate_primal(data->reference,point,h,20,settings);
    const auto primal = evaluate_primal(data->q);
    const auto independent = independent_stage_rhs(*data,point,data->q);
    EXPECT_EQ(primal,anchor.f);
    EXPECT_LT(joint_error(primal,independent),1e-10);
    auto perturbed = data->q;
    perturbed.front().front() += std::complex<double>(.021,-.013);
    const auto full = module_rt::evaluate_all_k_candidate_stage(data->reference,point,perturbed,h,20,settings);
    EXPECT_EQ(evaluate_primal(perturbed),full.f);
    EXPECT_EQ(evaluate_primal(data->q),primal);
    for (std::size_t k = 0; k < primal.size(); ++k)
    {
        const int m = data->reference.selected[k].size();
        const auto correction = module_rt::prepare_pt_single_stage_correction(orbitals,m,data->q[k],generators[k],
            anchor.defect[k],h,settings.affine,settings.generator_tolerance,1e-12,settings.tangent_tolerance);
        const auto actual = module_rt::pt_single_stage_velocity(orbitals,m,data->q[k],primal[k],correction,
            h,settings.affine,settings.generator_tolerance);
        EXPECT_LT(joint_error({actual},{anchor.modified[k]}),1e-12);
    }
}
template<int BasisSize>
void GintVlFixture<BasisSize>::check_interaction_orbital_interval(bool coupled)
{
    using module_rt::InteractionPictureBasis;
    using module_rt::InteractionPictureStep;
    using module_rt::InteractionSourceRule;
    using Matrix = std::vector<std::complex<double>>;

    initialize_grid(false);
    initialize_stage_layout();
    auto data = synthetic_stage(module_rt::CandidateDensityPolicy::LegacyNormalized);
    const auto& q0 = data->q;
    const double t0 = .37;
    const double h = .04; // Atomic units in this numerical fixture.
    const module_rt::AllKCandidateStageSettings settings;
    const auto h_at = [&](double t) {
        return module_rt::prepare_all_k_orbital_hamiltonian(data->reference, joint_clock_point(t), h, 20, settings);
    };
    const BridgeChargeCopy before(data->charges->reference);
    const auto initial = h_at(t0);
    const auto left = initial(q0);
    ASSERT_EQ(left.size(), 2u);
    auto independent_h = independent_stage_primal(data->reference, joint_clock_point(t0), q0, true);
    for (auto& hk : independent_h)
    {
        for (auto& v : hk) v *= std::complex<double>(0, 1);
    }
    EXPECT_LT(joint_error(left, independent_h), 1e-10);
    auto perturbed = q0;
    perturbed[0][0] += std::complex<double>(.021, -.013);
    const auto changed = initial(perturbed);
    EXPECT_GT(joint_error({left[1]}, {changed[1]}), 1e-10);
    EXPECT_EQ(initial(q0), left);

    // Each pass updates the joint density of both k points. The half-step
    // midpoint is private and the full interval starts from q0 again.
    const auto advance = [&](double dt, const DenseCandidateBlocks* middle,
                             DenseCandidateBlocks& endpoint_h) {
        const auto rule = middle ? InteractionSourceRule::QuadraticWithMidpoint : InteractionSourceRule::LinearEndpoints;
        const auto evaluate = h_at(t0 + dt);
        std::vector<InteractionPictureStep> steps;
        for (std::size_t k = 0; k < q0.size(); ++k)
        {
            auto basis = std::make_shared<InteractionPictureBasis>(orbitals, dt, left[k], rule);
            std::vector<Matrix> known{left[k]};
            if (middle) known.push_back((*middle)[k]);
            steps.emplace_back(basis, data->reference.selected[k].size(), q0[k], known);
        }
        auto trial = q0;
        for (int iter = 0; iter < 30; ++iter)
        {
            endpoint_h = evaluate(trial);
            DenseCandidateBlocks next;
            for (std::size_t k = 0; k < steps.size(); ++k) next.push_back(steps[k].apply(endpoint_h[k]));
            if (joint_error(next, trial) <= 2e-13) return trial;
            trial.swap(next);
        }
        throw std::runtime_error("Interaction picture PBE endpoint failed to converge");
    };
    DenseCandidateBlocks numerical;
    if (coupled)
    {
        const auto half_h = h_at(t0 + h/2);
        const auto right_h = h_at(t0 + h);
        std::vector<module_rt::InteractionPictureCoupledStep> steps;
        for (std::size_t k = 0; k < q0.size(); ++k)
        {
            auto basis = std::make_shared<InteractionPictureBasis>(orbitals, h, left[k],
                                                                   InteractionSourceRule::CoupledMidpointEndpoints);
            steps.emplace_back(basis, data->reference.selected[k].size(), q0[k], left[k]);
        }
        auto middle = q0;
        auto right = q0;
        for (int iteration = 0; iteration < 30; ++iteration)
        {
            const auto hm = half_h(middle);
            const auto hr = right_h(right);
            DenseCandidateBlocks next_mid;
            DenseCandidateBlocks next_end;
            for (std::size_t k = 0; k < q0.size(); ++k)
            {
                auto next = steps[k].apply(hm[k], hr[k]);
                next_mid.push_back(std::move(next.midpoint));
                next_end.push_back(std::move(next.endpoint));
            }
            if (std::max(joint_error(next_mid,middle),joint_error(next_end,right)) <= 2e-13)
            {
                numerical = right;
                break;
            }
            middle.swap(next_mid);
            right.swap(next_end);
        }
        ASSERT_EQ(numerical.size(), q0.size());
    }
    else
    {
        DenseCandidateBlocks middle;
        advance(h / 2, nullptr, middle);
        DenseCandidateBlocks right;
        numerical = advance(h, &middle, right);
    }
    before.expect_unchanged(data->charges->reference);

    // Independently folded orbital RHS in the same scalar-phase convention.
    const auto rhs = [&](double t, const DenseCandidateBlocks& q) {
        auto generators = independent_stage_primal(data->reference, joint_clock_point(t), q, true);
        DenseCandidateBlocks actions;
        for (std::size_t k = 0; k < q.size(); ++k)
        {
            auto& l = generators[k];
            std::complex<double> mean(0);
            for (int i = 0; i < orbitals; ++i) mean += l[i + orbitals*i] / double(orbitals);
            for (int i = 0; i < orbitals; ++i) l[i + orbitals*i] -= mean;
            actions.push_back(stage_test_product(orbitals, orbitals, data->reference.selected[k].size(), l, q[k]));
        }
        return actions;
    };
    const auto add = [](DenseCandidateBlocks q, const DenseCandidateBlocks& v, double weight) {
        for (std::size_t k = 0; k < q.size(); ++k)
            for (std::size_t i = 0; i < q[k].size(); ++i) q[k][i] += weight * v[k][i];
        return q;
    };
    const auto reference = [&](int intervals) {
        auto q = q0;
        const double dt = h / intervals;
        for (int j = 0; j < intervals; ++j)
        {
            const double t = t0 + j*dt;
            const auto a = rhs(t, q);
            const auto b = rhs(t + dt/2, add(q, a, dt/2));
            const auto c = rhs(t + dt/2, add(q, b, dt/2));
            const auto d = rhs(t + dt, add(q, c, dt));
            for (std::size_t k = 0; k < q.size(); ++k)
            {
                for (std::size_t i = 0; i < q[k].size(); ++i)
                {
                    q[k][i] += (dt/6) * (a[k][i] + 2.*b[k][i] + 2.*c[k][i] + d[k][i]);
                }
            }
        }
        return q;
    };
    const auto coarse = reference(4);
    const auto fine = reference(8);
    const double refinement = joint_error(fine, coarse);
    const double error = joint_error(numerical, fine);
    const double signal = joint_error(q0, fine);
    EXPECT_GT(signal, 1e-6);
    EXPECT_LT(refinement, 1e-8 * signal);
    EXPECT_LT(error, 1e-5 * signal);
    if (rank_ == 0)
    {
        std::cout << std::setprecision(17) << (coupled ? "PBE_INTERACTION_COUPLED" : "PBE_INTERACTION_STARTUP")
                  << " signal=" << signal
                  << " orbital_error=" << error << " rk4_refinement=" << refinement << std::endl;
    }
}
TEST_F(GintVlMultiOccupiedTest, InteractionPictureStartupUsesJointPbeAtActualHalfAndRightTimes)
{
    check_interaction_orbital_interval(false);
}
TEST_F(GintVlMultiOccupiedTest, CoupledInteractionPictureRebuildsBothPbeStages)
{
    check_interaction_orbital_interval(true);
}
TEST_F(GintVlTest, PtRuntimeActualClockGeneratorFreshPrimalDiagnostic)
{
    run_real_clock_fjet_diagnostic();
}
TEST_F(GintVlTest, PtRuntimeStrictRejectsActualFiniteFieldWithoutAdvance)
{
    initialize_stage_layout();
    auto data=real_runtime_producer();
    module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
    settings.output_h_closure_limit=1e-10;
    settings.stage.affine.action_policy=module_rt::PtAffineActionPolicy::StrictRawCompatible;
    data->runtime=module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
        data->grid.get(),false,17,29,settings);
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),0,1);
    ASSERT_TRUE(data->runtime->finish_output(*data->input_charge,*data->potential,*data->psi,data->weights,true,false,20));
    ASSERT_EQ(data->runtime->commit_accepted(0,1),18u);
    data->fields->prepare_arrival(1);
    elecstate::H_TDDFT_pw::set_field_state(*data->fields);
    data->info->set_A_prop(1,data->fields->A_prop_ha()); TD_info::evolve_once=true;
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),1,1);
    const BridgeChargeCopy input_before(*data->input_charge);
    DenseCandidateBlocks before(2,std::vector<std::complex<double>>(layout_.nrow*layout_.ncol_bands));
    for(int k=0;k<2;++k) for(int col=0;col<layout_.ncol_bands;++col) for(int row=0;row<layout_.nrow;++row)
        { before[k][row+layout_.nrow*col]=data->psi->operator()(k,col,row); }
    EXPECT_THROW(data->runtime->solve_arrival(data->weights),std::exception);
    EXPECT_TRUE(data->runtime->failed()); EXPECT_EQ(data->runtime->accepted_source_version(),18u);
    EXPECT_EQ(data->runtime->accepted_step(),0);
    EXPECT_EQ(data->runtime->report().provider_calls,1u);
    EXPECT_EQ(data->runtime->report().provider_clock_report_calls,0u);
    EXPECT_THROW(data->runtime->publish_trial(*data->psi,data->energies),std::exception);
    for(int k=0;k<2;++k) for(int col=0;col<layout_.ncol_bands;++col) for(int row=0;row<layout_.nrow;++row)
        { EXPECT_EQ(data->psi->operator()(k,col,row),before[k][row+layout_.nrow*col]); }
    input_before.expect_unchanged(*data->input_charge);
}
TEST_F(GintVlTest, PtRuntimeGeneralAmbientPropagatesActualProducerAndRebindsDistinctGrid)
{
    initialize_stage_layout();
    auto data=real_runtime_producer();
    module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
    settings.output_h_closure_limit=1e-10;
    settings.stage.affine.action_policy=module_rt::PtAffineActionPolicy::GeneralAmbient;
    data->runtime=module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
        data->grid.get(),false,17,29,settings);
    const auto snapshot_psi=[&]() {
        DenseCandidateBlocks values(2,std::vector<std::complex<double>>(layout_.nrow*layout_.ncol_bands));
        for(int k=0;k<2;++k) for(int col=0;col<layout_.ncol_bands;++col) for(int row=0;row<layout_.nrow;++row)
            { values[k][row+layout_.nrow*col]=data->psi->operator()(k,col,row); }
        return values;
    };
    data->psi->fix_k(1);
    const auto gs_psi=snapshot_psi();
    const BridgeChargeCopy gs_density(*data->input_charge);
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,
        data->grid.get(),0,1);
    ASSERT_TRUE(data->runtime->finish_output(*data->input_charge,*data->potential,*data->psi,data->weights,true,false,20));
    ASSERT_TRUE(data->runtime->report().occupied_gram_measured);
    EXPECT_NEAR(data->runtime->report().occupied_gram_diagonal_max,0.1366,2e-12);
    EXPECT_EQ(data->runtime->report().occupied_gram_offdiagonal_max,0.0);
    EXPECT_EQ(data->runtime->accepted_source_version(),17u);
    EXPECT_EQ(snapshot_psi(),gs_psi); EXPECT_EQ(data->psi->get_current_k(),1);
    gs_density.expect_unchanged(*data->input_charge);
    EXPECT_EQ(data->runtime->commit_accepted(0,1),18u);
    data->runtime->require_accepted_step(0);
    if(rank_==0) { std::cout<<"PT_REAL_PRODUCER_SEED accepted=1 version=18 source=actual_hamilt_potential nonlocal=0 engineering_seed=1"<<std::endl; }
    for(int step=1;step<=2;++step)
    {
        if(step==2)
        {
            // Reserve distinct storage BEFORE deleting the old complete grid.
            // Never have two complete GintInfo/BigGrid contexts alive at once.
            void* distinct=::operator new(sizeof(ModuleGint::GintInfo));
            const auto* previous=data->grid.get();
            ASSERT_NE(distinct,previous);
            data->hamiltonian.reset();
            ModuleGint::Gint::set_gint_info(nullptr); data->grid.reset();
            initialize_real_runtime_grid(*data,distinct);
            EXPECT_NE(data->grid.get(),previous);
            initialize_real_runtime_hamiltonian(*data);
        }
        data->fields->prepare_arrival(step);
        elecstate::H_TDDFT_pw::set_field_state(*data->fields);
        data->info->set_A_prop(step,data->fields->A_prop_ha());
        TD_info::evolve_once=true;
        bool accepted=false;
        unsigned long long first_iteration_calls=0;
        for(int iteration=1;iteration<=20;++iteration)
        {
            const auto version=data->runtime->accepted_source_version();
            data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,
                data->grid.get(),step,iteration);
            const auto& report=data->runtime->solve_arrival(data->weights);
            ASSERT_TRUE(report.inner.fresh_verified);
            EXPECT_TRUE(report.inner.preconditioner_enabled);
            if(iteration==1)
            {
                EXPECT_GT(report.inner.preconditioner_evaluations,0);
                first_iteration_calls=report.provider_calls;
            }
            else
            {
                EXPECT_LT(report.provider_calls,first_iteration_calls);
            }
            EXPECT_EQ(report.initial_guess_used,iteration>1);
            EXPECT_EQ(report.initial_guess_iteration,iteration-1);
            EXPECT_GT(report.frozen_gap_maximum_phase,0.0);
            if(rank_==0)
            {
                std::cout<<"PT_REAL_PRODUCER_PRECONDITION step="<<step
                    <<" enabled="<<report.inner.preconditioner_enabled
                    <<" evaluations="<<report.inner.preconditioner_evaluations
                    <<" initial_guess_used="<<report.initial_guess_used
                    <<" initial_guess_iteration="<<report.initial_guess_iteration
                    <<" maximum_phase="<<std::setprecision(17)<<report.frozen_gap_maximum_phase<<std::endl;
            }
            EXPECT_EQ(report.action_policy,module_rt::PtAffineActionPolicy::GeneralAmbient);
            EXPECT_EQ(report.provider_calls,report.provider_clock_report_calls);
            EXPECT_EQ(report.provider_calls,static_cast<unsigned long long>(report.inner.stage_evaluations));
            EXPECT_GT(report.clock_strict_exceeded_calls[2],0u);
            EXPECT_GT(report.clock_action_scaled_max[2],settings.stage.affine.action_tolerance);
            data->runtime->publish_trial(*data->psi,data->energies);
            EXPECT_EQ(data->psi->get_current_k(),1);
            const auto c=snapshot_psi();
            // Independent native-H fold at actual Aright, never Aprop or f.
            int tag=300000;
            double measured_diagonal = 0.0;
            for(int k=0;k<2;++k)
            {
                std::array<int,9> descriptor;
                std::copy(layout_.desc_wfc,layout_.desc_wfc+9,descriptor.begin());
                const auto global=module_rt::replicate_rt_matrix(layout_,orbitals,orbitals,c[k],descriptor,tag++);
                const auto h=independent_stage_fold(*data->hamiltonian->getHR(),data->points.kvec_d[k],report.physical_right)[0];
                const auto s=independent_stage_fold(*data->hamiltonian->getSR(),data->points.kvec_d[k],report.physical_right)[0];
                const int band=k==0?1:0;
                std::complex<double> expectation=0;
                std::complex<double> gram = 0.0;
                for(int row=0;row<orbitals;++row) for(int col=0;col<orbitals;++col)
                {
                    expectation+=std::conj(global[row+orbitals*band])*h[row+orbitals*col]*global[col+orbitals*band];
                    gram+=std::conj(global[row+orbitals*band])*s[row+orbitals*col]*global[col+orbitals*band];
                }
                measured_diagonal = std::max(measured_diagonal,std::abs(gram-1.0));
                EXPECT_NEAR(data->energies(k,band),expectation.real(),2e-11);
            }
            EXPECT_TRUE(report.occupied_gram_measured);
            EXPECT_NEAR(report.occupied_gram_diagonal_max,measured_diagonal,2e-12);
            EXPECT_EQ(report.occupied_gram_offdiagonal_max,0.0);
            EXPECT_NEAR(report.occupied_gram_frobenius_max,measured_diagonal,2e-12);
            const auto density=module_rt::build_all_k_candidate_phase_density(data->input,cell_,*data->input_charge,
                *data->hamiltonian->getHR(),data->grid.get(),layout_,data->points.kvec_d,data->weights,c,
                data->fields->A_state_ha(),module_rt::CandidateDensityPolicy::LegacyNormalized,2.0);
            double difference=0;
            for(int ir=0;ir<data->input_charge->nrxx;++ir)
            {
                const double delta=density.charge->rho[0][ir]-data->input_charge->rho[0][ir];
                difference+=delta*delta;
                data->output_charge->rho[0][ir]=density.charge->rho[0][ir];
            }
            Parallel_Reduce::reduce_all(difference);
            difference=std::sqrt(difference*cell_.omega/(mesh*mesh*mesh));
            data->potential->update_from_charge(data->output_charge,&cell_);
            const bool outer_converged=difference<=1e-10;
            accepted=data->runtime->finish_output(*data->output_charge,*data->potential,*data->psi,
                data->weights,outer_converged,false,20);
            EXPECT_EQ(data->runtime->accepted_source_version(),version);
            if(rank_==0) { std::cout<<std::setprecision(17)<<"PT_REAL_PRODUCER step="<<step<<" iter="<<iteration
                <<" density="<<difference<<" outer="<<outer_converged<<" ready="<<accepted
                <<" h_residual="<<data->runtime->report().output_h_residual
                <<" inner_equation="<<report.inner.equation.max_scaled<<" inner_gram="<<report.inner.gram.max_scaled
                <<" raw_clock_abs="<<report.clock_action_absolute_max[0]<<","<<report.clock_action_absolute_max[1]<<","<<report.clock_action_absolute_max[2]
                <<" raw_clock_scaled="<<report.clock_action_scaled_max[0]<<","<<report.clock_action_scaled_max[1]<<","<<report.clock_action_scaled_max[2]
                <<" raw_clock_exceeded_calls="<<report.clock_strict_exceeded_calls[0]<<","<<report.clock_strict_exceeded_calls[1]<<","<<report.clock_strict_exceeded_calls[2]
                <<" provider_calls="<<report.provider_calls<<" action_policy=general_ambient"
                <<" source=actual_hamilt_potential nonlocal=0 engineering_seed=1"<<std::endl; }
            std::swap(data->input_charge,data->output_charge);
            if(accepted)
            {
                EXPECT_EQ(data->runtime->commit_accepted(step,iteration),version+1);
                data->runtime->require_accepted_step(step);
                break;
            }
        }
        ASSERT_TRUE(accepted);
    }
    EXPECT_EQ(data->runtime->accepted_step(),2);
    EXPECT_EQ(data->runtime->accepted_source_version(),20u);
}
TEST_F(GintVlTest, PtRuntimeAuditedModelMatchesFullAndRebindsWithoutAdvancingTrialHistory)
{
    initialize_stage_layout();
    DenseCandidateBlocks full_endpoint;
    DenseCandidateBlocks coupled_endpoint;
    for(int mode=0;mode<6;++mode)
    {
        auto data=real_runtime_producer();
        module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
        settings.output_h_closure_limit=1e-10;
        settings.stage.affine.action_policy=module_rt::PtAffineActionPolicy::GeneralAmbient;
        settings.model_stage_tolerance=1e-12;
        if(mode==1)
        {
            settings.evaluation=module_rt::PtCompensationEvaluation::AuditedModel;
        }
        if(mode==2)
        {
            settings.evaluation=module_rt::PtCompensationEvaluation::SingleStage;
        }
        const bool predicted = mode == 5;
        const bool coupled = mode == 4 || predicted;
        const bool orbital = mode == 3 || coupled;
        int midpoint_only_rejections = 0;
        const int intervals = orbital ? 7 : 2;
        if (orbital)
        {
            settings.evaluation = coupled ? module_rt::PtCompensationEvaluation::InteractionLobatto
                                          : module_rt::PtCompensationEvaluation::InteractionPicture;
            if (predicted)
            {
                data->input.td_endpoint_predictor = true;
                settings.evaluation = module_rt::PtCompensationEvaluation::InteractionLobattoPredict;
            }
        }
        data->runtime=module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
            data->grid.get(),false,17,29,settings);
        data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,
            data->grid.get(),0,1);
        ASSERT_TRUE(data->runtime->finish_output(*data->input_charge,*data->potential,*data->psi,data->weights,true,false,20));
        ASSERT_EQ(data->runtime->commit_accepted(0,1),18u);
        for(int step=1;step<=intervals;++step)
        {
            if(step==2)
            {
                void* distinct=::operator new(sizeof(ModuleGint::GintInfo));
                const ModuleGint::GintInfo* previous=data->grid.get();
                ASSERT_NE(distinct,previous);
                data->hamiltonian.reset();
                ModuleGint::Gint::set_gint_info(nullptr);
                data->grid.reset();
                initialize_real_runtime_grid(*data,distinct);
                initialize_real_runtime_hamiltonian(*data);
            }
            data->fields->prepare_arrival(step);
            elecstate::H_TDDFT_pw::set_field_state(*data->fields);
            data->info->set_A_prop(step,data->fields->A_prop_ha());
            TD_info::evolve_once=true;
            bool accepted=false;
            DenseCandidateBlocks first_trial;
            for(int iteration=1;iteration<=20;++iteration)
            {
                const unsigned long long version=data->runtime->accepted_source_version();
                data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,
                    data->grid.get(),step,iteration);
                const module_rt::PtCompensationIterationReport& report=data->runtime->solve_arrival(data->weights);
                if (orbital)
                {
                    EXPECT_FALSE(report.inner.fresh_verified);
                    EXPECT_FALSE(report.interaction_output_checked);
                    EXPECT_EQ(report.interaction_left_sources, coupled ? 1 : std::min(step, 3));
                    const bool first_guess = predicted && step > 1 && iteration == 1;
                    EXPECT_EQ(report.midpoint_pbe_evaluations, coupled && !first_guess ? 1 : 0);
                    EXPECT_EQ(report.orbital_predictor_nodes, first_guess ? std::min(step,4) : 0);
                    const int anchor = coupled || step < 3 ? step-1 : 2 + 4*((step-3)/4);
                    EXPECT_EQ(report.interaction_reference_step, anchor);
                    EXPECT_EQ(report.interaction_startup_evaluations > 0, step == 1 && iteration == 1);
                    EXPECT_EQ(report.full_stage_evaluations, 0u);
                }
                else
                {
                    ASSERT_TRUE(report.inner.fresh_verified);
                }
                EXPECT_TRUE(report.occupied_gram_measured);
                EXPECT_NEAR(report.occupied_gram_diagonal_max,0.1366,2e-10);
                EXPECT_EQ(report.occupied_gram_offdiagonal_max,0.0);
                EXPECT_EQ(report.evaluation,settings.evaluation);
                if(mode==2)
                {
                    EXPECT_EQ(report.full_stage_evaluations,iteration == 1 ? 1u : 0u);
                    EXPECT_EQ(report.predictor_stage_evaluations > 0,iteration == 1);
                    EXPECT_FALSE(report.model_full_checked);
                }
                if(mode==1)
                {
                    if(iteration>1)
                    {
                        EXPECT_EQ(report.model_seed_step,step);
                        EXPECT_EQ(report.model_seed_iteration,iteration-1);
                    }
                    else if(step==2)
                    {
                        EXPECT_EQ(report.model_seed_step,1);
                    }
                    else
                    {
                        EXPECT_EQ(report.model_seed_step,-1);
                    }
                }
                data->runtime->publish_trial(*data->psi,data->energies);
                DenseCandidateBlocks c(2,std::vector<std::complex<double>>(layout_.nrow*layout_.ncol_bands));
                for(int k=0;k<2;++k) for(int col=0;col<layout_.ncol_bands;++col) for(int row=0;row<layout_.nrow;++row)
                {
                    c[k][row+layout_.nrow*col]=data->psi->operator()(k,col,row);
                }
                if (orbital && iteration == 1 && report.orbital_predictor_nodes == 0)
                {
                    first_trial = c;
                    const bool check_interior = coupled && report.midpoint_input_residual > settings.midpoint.equation_tolerance;
                    EXPECT_FALSE(data->runtime->finish_output(*data->input_charge, *data->potential,
                                 *data->psi, data->weights, check_interior, false, 20));
                    if (check_interior)
                    {
                        EXPECT_TRUE(report.interaction_output_checked);
                        EXPECT_LE(report.inner.equation.max_scaled, settings.midpoint.equation_tolerance);
                        EXPECT_GT(report.midpoint_output_residual.max_scaled, settings.midpoint.equation_tolerance);
                        ++midpoint_only_rejections;
                    }
                    EXPECT_EQ(data->runtime->accepted_step(), step-1);
                    EXPECT_EQ(data->runtime->accepted_source_version(), version);
                    continue;
                }
                if (orbital && !coupled && iteration == 2)
                {
                    EXPECT_EQ(first_trial, c);
                }
                const module_rt::AllKCandidateDensity density=module_rt::build_all_k_candidate_phase_density(
                    data->input,cell_,*data->input_charge,*data->hamiltonian->getHR(),data->grid.get(),layout_,
                    data->points.kvec_d,data->weights,c,data->fields->A_state_ha(),
                    module_rt::CandidateDensityPolicy::LegacyNormalized,2.0);
                double difference=0.0;
                for(int ir=0;ir<data->input_charge->nrxx;++ir)
                {
                    const double delta=density.charge->rho[0][ir]-data->input_charge->rho[0][ir];
                    difference+=delta*delta;
                    data->output_charge->rho[0][ir]=density.charge->rho[0][ir];
                }
                Parallel_Reduce::reduce_all(difference);
                difference=std::sqrt(difference*cell_.omega/(mesh*mesh*mesh));
                data->potential->update_from_charge(data->output_charge,&cell_);
                const bool converged=difference<=1e-10;
                accepted=data->runtime->finish_output(*data->output_charge,*data->potential,*data->psi,
                    data->weights,converged || report.orbital_predictor_nodes>0,false,20);
                if (report.orbital_predictor_nodes > 0)
                {
                    EXPECT_FALSE(accepted);
                    EXPECT_FALSE(report.interaction_output_checked);
                }
                EXPECT_EQ(data->runtime->accepted_source_version(),version);
                EXPECT_EQ(data->runtime->accepted_step(),step-1);
                if (orbital && accepted)
                {
                    EXPECT_TRUE(report.interaction_output_checked);
                    EXPECT_TRUE(report.inner.fresh_verified);
                    EXPECT_LE(report.inner.equation.max_scaled, settings.midpoint.equation_tolerance);
                    EXPECT_LE(report.inner.equation.joint_scaled, settings.midpoint.equation_tolerance);
                    if (coupled)
                    {
                        EXPECT_LE(report.midpoint_output_residual.max_scaled, settings.midpoint.equation_tolerance);
                        EXPECT_LE(report.midpoint_output_residual.joint_scaled, settings.midpoint.equation_tolerance);
                    }
                    if (rank_ == 0)
                    {
                        std::cout << std::setprecision(17) << (predicted ? "PREDICT_ACCEPT" : coupled ? "LOBATTO_ACCEPT" : "ORBITAL_ACCEPT")
                                  << " step=" << step << " iter=" << iteration
                                  << " reference=" << report.interaction_reference_step
                                  << " left_sources=" << report.interaction_left_sources
                                  << " output_equation=" << report.inner.equation.max_scaled
                                  << " mid_equation=" << report.midpoint_output_residual.max_scaled << std::endl;
                    }
                }
                if(accepted && mode==1)
                {
                    EXPECT_TRUE(report.model_full_checked);
                    EXPECT_LE(report.model_stage_max_scaled,settings.model_stage_tolerance);
                    EXPECT_LE(report.model_stage_joint_scaled,settings.model_stage_tolerance);
                    EXPECT_GT(report.full_stage_evaluations,0u);
                    EXPECT_LE(report.model_updates,settings.model_max_updates);
                    if(rank_==0)
                    {
                        std::cout<<std::setprecision(17)<<"PT_AUDITED_MODEL step="<<step
                            <<" iter="<<iteration<<" full="<<report.full_stage_evaluations
                            <<" model="<<report.provider_calls<<" updates="<<report.model_updates
                            <<" stage="<<report.model_stage_max_scaled
                            <<" equation="<<report.inner.equation.max_scaled<<std::endl;
                    }
                }
                std::swap(data->input_charge,data->output_charge);
                if(accepted)
                {
                    EXPECT_EQ(data->runtime->commit_accepted(step,iteration),version+1);
                    if (step == intervals && mode == 4) coupled_endpoint = c;
                    if (step == intervals && predicted)
                    {
                        ASSERT_EQ(c.size(),coupled_endpoint.size());
                        for (std::size_t k=0; k<c.size(); ++k)
                        {
                            ASSERT_EQ(c[k].size(),coupled_endpoint[k].size());
                            for (std::size_t i=0; i<c[k].size(); ++i)
                                EXPECT_LT(std::abs(c[k][i]-coupled_endpoint[k][i]),1e-9);
                        }
                    }
                    if(step==2 && !orbital)
                    {
                        if(mode==0)
                        {
                            full_endpoint=c;
                        }
                        else
                        {
                            ASSERT_EQ(c.size(),full_endpoint.size());
                            for(std::size_t k=0;k<c.size();++k) for(std::size_t i=0;i<c[k].size();++i)
                            {
                                EXPECT_LT(std::abs(c[k][i]-full_endpoint[k][i]),5e-11);
                            }
                        }
                    }
                    break;
                }
            }
            ASSERT_TRUE(accepted);
        }
        EXPECT_EQ(data->runtime->accepted_source_version(),18u + intervals);
        if (coupled) EXPECT_GT(midpoint_only_rejections, 0);
    }
}

TEST_F(GintVlTest, PtRuntimeModelExhaustionNeverPublishesOrAdvancesAcceptedSeed)
{
    initialize_stage_layout();
    auto data=real_runtime_producer();
    module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
    settings.output_h_closure_limit=1e-10;
    settings.stage.affine.action_policy=module_rt::PtAffineActionPolicy::GeneralAmbient;
    settings.evaluation=module_rt::PtCompensationEvaluation::AuditedModel;
    settings.model_stage_tolerance=1e-30;
    settings.model_max_updates=1;
    data->runtime=module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
        data->grid.get(),false,17,29,settings);
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),0,1);
    ASSERT_TRUE(data->runtime->finish_output(*data->input_charge,*data->potential,*data->psi,data->weights,true,false,20));
    ASSERT_EQ(data->runtime->commit_accepted(0,1),18u);
    data->fields->prepare_arrival(1);
    elecstate::H_TDDFT_pw::set_field_state(*data->fields);
    data->info->set_A_prop(1,data->fields->A_prop_ha());
    TD_info::evolve_once=true;
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),1,1);
    const BridgeChargeCopy input_before(*data->input_charge);
    bool failed=false;
    try
    {
        data->runtime->solve_arrival(data->weights);
    }
    catch(const std::exception& error)
    {
        failed=true;
        const std::string detail(error.what());
        EXPECT_NE(detail.find("full-stage calibration exhausted"),std::string::npos)<<detail;
    }
    EXPECT_TRUE(failed);
    EXPECT_TRUE(data->runtime->failed());
    EXPECT_EQ(data->runtime->report().model_updates,1);
    EXPECT_EQ(data->runtime->report().full_stage_evaluations,2u);
    EXPECT_EQ(data->runtime->accepted_step(),0);
    EXPECT_EQ(data->runtime->accepted_source_version(),18u);
    EXPECT_THROW(data->runtime->publish_trial(*data->psi,data->energies),std::exception);
    input_before.expect_unchanged(*data->input_charge);
}

TEST_F(GintVlTest, PtRuntimeModelControlsRejectInvalidOrRankLocalDifferences)
{
    initialize_stage_layout();
    auto data=real_runtime_producer();
    for(int fault=0;fault<6;++fault)
    {
        if(fault>=4 && size_==1)
        {
            continue;
        }
        module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
        settings.output_h_closure_limit=1e-10;
        if(fault==0)
        {
            settings.evaluation=static_cast<module_rt::PtCompensationEvaluation>(999);
        }
        if(fault==1)
        {
            settings.model_stage_tolerance=0.0;
        }
        if(fault==2)
        {
            settings.model_stage_tolerance=std::numeric_limits<double>::quiet_NaN();
        }
        if(fault==3)
        {
            settings.model_max_updates=0;
        }
        if(fault==4 && rank_==1)
        {
            settings.evaluation=module_rt::PtCompensationEvaluation::AuditedModel;
        }
        if(fault==5 && rank_==1)
        {
            settings.model_stage_tolerance=1e-10;
        }
        EXPECT_THROW(module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
            data->grid.get(),false,17,29,settings),std::exception);
    }
}

TEST_F(GintVlTest, PtRuntimeActualGsAndRebuiltProducerHaveAcceptedOnlyVersions)
{
    initialize_stage_layout();
    auto data=real_runtime_producer();
    module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
    settings.output_h_closure_limit=1e-10;
    settings.midpoint.map_tolerance = 1.0e-12;
    settings.midpoint.equation_tolerance = 1.0e-13;
    settings.midpoint.gram_tolerance = 4.0e-11;
    const auto create=[&]() { return module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,
        layout_,data->grid.get(),false,17,29,settings); };
    if(rank_==0) { data->input.restart_save=true; }
    EXPECT_THROW(create(),std::exception); data->input.restart_save=false;
    if(size_==2)
    {
        if(rank_==0) { settings.output_h_closure_limit=2e-10; }
        EXPECT_THROW(create(),std::exception); settings.output_h_closure_limit=1e-10;
    }
    if(size_==2)
    {
        if(rank_==0) { settings.stage.affine.action_policy=module_rt::PtAffineActionPolicy::GeneralAmbient; }
        EXPECT_THROW(create(),std::exception);
        settings.stage.affine.action_policy=module_rt::PtAffineActionPolicy::StrictRawCompatible;
    }
    if(rank_==0) { settings.stage.affine.action_policy=static_cast<module_rt::PtAffineActionPolicy>(91); }
    EXPECT_THROW(create(),std::exception);
    settings.stage.affine.action_policy=module_rt::PtAffineActionPolicy::StrictRawCompatible;
    auto ticket=create();
    ticket->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),0,1);
    EXPECT_DOUBLE_EQ(ticket->report().inner_map_tolerance, 1.0e-12);
    EXPECT_DOUBLE_EQ(ticket->report().inner_equation_tolerance, 1.0e-13);
    EXPECT_DOUBLE_EQ(ticket->report().inner_gram_tolerance, 4.0e-11);
    ASSERT_TRUE(ticket->finish_output(*data->input_charge,*data->potential,*data->psi,data->weights,true,false,20));
    EXPECT_THROW(ticket->commit_accepted(1,1),std::exception);
    EXPECT_TRUE(ticket->failed()); EXPECT_EQ(ticket->accepted_source_version(),17u);
    EXPECT_THROW(ticket->commit_accepted(0,1),std::exception);
    EXPECT_EQ(ticket->accepted_step(),-1);

    data->runtime=create();
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),0,1);
    ASSERT_TRUE(data->runtime->finish_output(*data->input_charge,*data->potential,*data->psi,data->weights,true,false,20));
    EXPECT_EQ(data->runtime->commit_accepted(0,1),18u);
    const auto* previous=data->grid.get();
    void* reserved=::operator new(sizeof(ModuleGint::GintInfo));
    ASSERT_NE(reserved,previous);
    data->hamiltonian.reset(); ModuleGint::Gint::set_gint_info(nullptr); data->grid.reset();
    initialize_real_runtime_grid(*data,reserved);
    initialize_real_runtime_hamiltonian(*data);
    data->fields->prepare_arrival(1);
    elecstate::H_TDDFT_pw::set_field_state(*data->fields);
    data->info->set_A_prop(1,data->fields->A_prop_ha()); TD_info::evolve_once=true;
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),1,1);
    EXPECT_TRUE(data->runtime->report().source_captured);
    EXPECT_FALSE(data->runtime->report().inner_solved);
    EXPECT_EQ(data->runtime->accepted_source_version(),18u); EXPECT_EQ(data->runtime->accepted_step(),0);
    auto bad_grid=create();
    EXPECT_THROW(bad_grid->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,previous,0,1),std::exception);
    EXPECT_TRUE(bad_grid->failed()); EXPECT_EQ(bad_grid->accepted_source_version(),17u);
    if(rank_==0) { std::cout<<"PT_REAL_REBIND source_captured=1 propagated=0 accepted_step=0 version=18 distinct_grid=1"<<std::endl; }
}

TEST_F(GintVlTest, PtRuntimeAbsoluteGramMeasuresNonorthogonalMultiOccupiedSeedWithoutRepair)
{
    initialize_stage_layout();
    auto data = real_runtime_producer();
    DenseCandidateBlocks full(2,std::vector<std::complex<double>>(orbitals*orbitals));
    module_rt::AllKCandidateStagePoint initial;
    double expected_diagonal = 0.0;
    double expected_offdiagonal = 0.0;
    double expected_frobenius = 0.0;
    for (int k = 0; k < 2; ++k)
    {
        data->weights(k,0) = 0.5;
        data->weights(k,1) = 0.5;
        const auto overlap = independent_stage_fold(*data->hamiltonian->getSR(),data->points.kvec_d[k],initial);
        const auto root = module_rt::metric_root_jet(orbitals,overlap,module_rt::MetricRootJetSettings());
        const std::vector<std::complex<double>> q{1.1,std::complex<double>(0.1,-0.05),
            std::complex<double>(0.2,0.1),0.9};
        full[k] = stage_test_product(orbitals,orbitals,orbitals,root.inverse_root,q);
        double frobenius = 0.0;
        for (int col = 0; col < orbitals; ++col)
        {
            for (int row = 0; row < orbitals; ++row)
            {
                std::complex<double> gram = 0.0;
                for (int i = 0; i < orbitals; ++i)
                {
                    for (int j = 0; j < orbitals; ++j)
                    {
                        gram += std::conj(full[k][i+orbitals*row])*overlap[0][i+orbitals*j]*full[k][j+orbitals*col];
                    }
                }
                if (row == col)
                {
                    gram -= 1.0;
                    expected_diagonal = std::max(expected_diagonal,std::abs(gram));
                }
                else
                {
                    expected_offdiagonal = std::max(expected_offdiagonal,std::abs(gram));
                }
                frobenius = std::hypot(frobenius,std::abs(gram));
            }
        }
        expected_frobenius = std::max(expected_frobenius,frobenius);
    }
    const auto local = distribute_candidate(full,layout_);
    for (int k = 0; k < 2; ++k)
    {
        for (int col = 0; col < layout_.ncol_bands; ++col)
        {
            for (int row = 0; row < layout_.nrow; ++row)
            {
                data->psi->operator()(k,col,row) = local[k][row+layout_.nrow*col];
            }
        }
    }
    const auto density = module_rt::build_all_k_candidate_phase_density(data->input,cell_,*data->input_charge,
        *data->hamiltonian->getHR(),data->grid.get(),layout_,data->points.kvec_d,data->weights,local,
        data->fields->A_state_ha(),module_rt::CandidateDensityPolicy::LegacyNormalized,2.0);
    std::copy(density.charge->rho[0],density.charge->rho[0]+density.charge->nrxx,data->input_charge->rho[0]);
    data->potential->update_from_charge(data->input_charge,&cell_);
    module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
    settings.output_h_closure_limit = 1e-10;
    settings.stage.affine.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
    data->runtime = module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
        data->grid.get(),false,17,29,settings);
    data->runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,
        data->grid.get(),0,1);
    ASSERT_TRUE(data->runtime->finish_output(*data->input_charge,*data->potential,*data->psi,data->weights,true,false,20));
    const auto& report = data->runtime->report();
    EXPECT_TRUE(report.occupied_gram_measured);
    EXPECT_GT(expected_diagonal,0.1);
    EXPECT_GT(expected_offdiagonal,0.1);
    EXPECT_NEAR(report.occupied_gram_diagonal_max,expected_diagonal,2e-12);
    EXPECT_NEAR(report.occupied_gram_offdiagonal_max,expected_offdiagonal,2e-12);
    EXPECT_NEAR(report.occupied_gram_frobenius_max,expected_frobenius,2e-12);
    for (int k = 0; k < 2; ++k)
    {
        for (int col = 0; col < layout_.ncol_bands; ++col)
        {
            for (int row = 0; row < layout_.nrow; ++row)
            {
                EXPECT_EQ(data->psi->operator()(k,col,row),local[k][row+layout_.nrow*col]);
            }
        }
    }
}

TEST_F(GintVlTest, PtRuntimeInvalidClockAndDependentGsSeedsNeverAdvance)
{
    initialize_stage_layout();
    module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
    settings.output_h_closure_limit=1e-10;
    {
        auto data=real_runtime_producer();
        auto runtime=module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
            data->grid.get(),false,17,29,settings);
        if(rank_==0) { data->fields->prepare_arrival(1); }
        EXPECT_THROW(runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,
            *data->fields,data->grid.get(),0,1),std::exception);
        EXPECT_TRUE(runtime->failed()); EXPECT_EQ(runtime->accepted_source_version(),17u);
        EXPECT_EQ(runtime->accepted_step(),-1);
    }
    for(const bool dependent_columns:{false,true})
    {
        auto data=real_runtime_producer();
        auto runtime=module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,layout_,
            data->grid.get(),false,17,29,settings);
        runtime->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),0,1);
        auto future=data->weights;
        if(dependent_columns)
        {
            for(int k=0;k<2;++k) for(int band=0;band<orbitals;++band) { future(k,band)=.5; }
        }
        for(int k=0;k<2;++k) for(int col=0;col<layout_.ncol_bands;++col) for(int row=0;row<layout_.nrow;++row)
        {
            const int global_row=layout_.local2global_row(row);
            data->psi->operator()(k,col,row)=dependent_columns
                ?(global_row==0?std::complex<double>(1,0):std::complex<double>(0,.2)):std::complex<double>(0,0);
        }
        EXPECT_THROW(runtime->finish_output(*data->input_charge,*data->potential,*data->psi,future,true,false,20),std::exception);
        EXPECT_TRUE(runtime->failed()); EXPECT_EQ(runtime->accepted_source_version(),17u);
        EXPECT_EQ(runtime->accepted_step(),-1);
        EXPECT_THROW(runtime->commit_accepted(0,1),std::exception);
    }
}

TEST_F(GintVlTest, PtRuntimeActualProducerRejectsWrongOwnerAndHiddenAllowedEnum)
{
    initialize_stage_layout();
    auto data=real_runtime_producer();
    module_rt::PtCompensationRuntimeSettings settings(module_rt::CandidateDensityPolicy::LegacyNormalized);
    settings.output_h_closure_limit=1e-10;
    const auto create=[&]() { return module_rt::PtCompensationRuntime::create_collective(data->input,cell_,data->points,
        layout_,data->grid.get(),false,17,29,settings); };
    elecstate::Potential other(&data->charges->pw,&data->charges->pw,&cell_,&data->vloc,&data->structure,
        nullptr,&data->etxc,&data->vtxc);
    other.set_td_field_manager(data->fields);
    other.pot_register({"local","hartree","xc","tddft"}); other.update_from_charge(data->input_charge,&cell_);
    for(int ir=0;ir<data->input_charge->nrxx;++ir)
        { EXPECT_NEAR(other.get_eff_v()(0,ir),data->potential->get_eff_v()(0,ir),1e-13); }
    auto wrong_owner=create();
    EXPECT_THROW(wrong_owner->capture_iteration(*data->input_charge,other,*data->hamiltonian,*data->fields,data->grid.get(),0,1),std::exception);
    EXPECT_TRUE(wrong_owner->failed()); EXPECT_EQ(wrong_owner->accepted_step(),-1);

    class HiddenZeroFixed final : public hamilt::OperatorLCAO<std::complex<double>,double>
    {
      public:
        HiddenZeroFixed(const std::vector<ModuleBase::Vector3<double>>& k,hamilt::HContainer<double>* h)
            : hamilt::OperatorLCAO<std::complex<double>,double>(nullptr,k,h)
            { this->cal_type=hamilt::calculation_type::lcao_fixed; }
        void contributeHR() override {} // Adversarial zero node, never accepted/evaluated.
    };
    data->hamiltonian->getOperator()->add(new HiddenZeroFixed(data->points.kvec_d,data->hamiltonian->getHR()));
    auto hidden=create();
    EXPECT_THROW(hidden->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),0,1),std::exception);
    EXPECT_TRUE(hidden->failed()); EXPECT_EQ(hidden->accepted_source_version(),17u);

    data->hamiltonian.reset(); initialize_real_runtime_hamiltonian(*data);
    const auto baseline=std::vector<double>(data->potential->get_eff_v().c,
        data->potential->get_eff_v().c+data->potential->get_eff_v().nc);
    data->potential->pot_register({"local","hartree","xc","tddft","gatefield"});
    data->potential->update_from_charge(data->input_charge,&cell_);
    for(int ir=0;ir<data->input_charge->nrxx;++ir) { EXPECT_NEAR(baseline[ir],data->potential->get_eff_v()(0,ir),1e-13); }
    auto unknown_zero=create();
    EXPECT_THROW(unknown_zero->capture_iteration(*data->input_charge,*data->potential,*data->hamiltonian,*data->fields,data->grid.get(),0,1),std::exception);
    EXPECT_TRUE(unknown_zero->failed()); EXPECT_EQ(unknown_zero->accepted_step(),-1);
}
} // namespace
