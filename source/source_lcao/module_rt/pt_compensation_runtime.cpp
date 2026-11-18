#include "pt_compensation_runtime.h"

#ifdef __MPI
#include "accepted_curvature_error.h"
#include "actual_map_defect_parallel.h"
#include "candidate_bs_generator.h"
#include "candidate_density_hr_snapshot.h"
#include "fixed_ion_folding_jet.h"
#include "frozen_gap_preconditioner.h"
#include "frozen_pt_model.h"
#include "interaction_picture_step.h"
#include "output_density_h_probe.h"
#include "physical_generator_jet.h"
#include "selected_band_layout.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_common.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_estate/module_pot/pot_local.h"
#include "source_estate/module_pot/pot_xc.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_hamilt/module_gint/gint.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_lcao/module_operator_lcao/veff_lcao.h"
#include "source_lcao/module_operator_lcao/overlap.h"
#include "source_lcao/module_operator_lcao/ekinetic.h"
#include "source_lcao/module_operator_lcao/nonlocal.h"
#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <utility>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using Hr = hamilt::HContainer<double>;
using Vector = ModuleBase::Vector3<double>;
using Operator = hamilt::Operator<Complex>;
using Veff = hamilt::Veff<hamilt::OperatorLCAO<Complex,double>>;
using Op = hamilt::OperatorLCAO<Complex,double>;
struct TerminalOnException
{
    explicit TerminalOnException(bool& target) : failed(target) {}
    ~TerminalOnException() { if(std::uncaught_exception()) { failed=true; } }
    bool& failed;
};

void require_all(const bool valid,const char* message)
{
    int bad=valid?0:1;
    Parallel_Reduce::reduce_max(bad);
    if(bad) { throw std::invalid_argument(message); }
}
template<typename Function> void local_work(const Function& work,const char* message)
{
    int bad=0;
    std::string detail;
    try { work(); }
    catch(const std::exception& error) { bad=1; detail=error.what(); }
    catch(...) { bad=1; detail="nonstandard local exception"; }
    Parallel_Reduce::reduce_max(bad);
    if(bad) { throw std::runtime_error(std::string(message)+": "+detail); }
}
template<typename T> void uniform(const std::vector<T>& value)
{
    require_all(value.size()<=static_cast<std::size_t>(std::numeric_limits<int>::max()),"PT runtime metadata overflow");
    const int count=static_cast<int>(value.size());
    int least=count;
    int most=count;
    Parallel_Reduce::reduce_min(least);
    Parallel_Reduce::reduce_max(most);
    require_all(least==most,"PT runtime metadata shape differs across ranks");
    std::vector<T> minimum(value.size());
    std::vector<T> maximum(value.size());
    Parallel_Reduce::reduce_comm(value.data(),minimum.data(),count,MPI_MIN,MPI_COMM_WORLD);
    Parallel_Reduce::reduce_comm(value.data(),maximum.data(),count,MPI_MAX,MPI_COMM_WORLD);
    require_all(minimum==maximum,"PT runtime metadata differs across ranks");
}
bool same(const Vector& a,const Vector& b) { return a.x==b.x && a.y==b.y && a.z==b.z; }
void append(std::vector<double>& out,const Vector& v) { out.insert(out.end(),{v.x,v.y,v.z}); }
bool finite(const Matrix& values)
{
    for(const auto z:values) if(!std::isfinite(z.real()) || !std::isfinite(z.imag())) { return false; }
    return true;
}
Matrix product(const int n,const int m,const Matrix& a,const Matrix& b)
{
    if(a.size()!=static_cast<std::size_t>(n)*n || b.size()!=static_cast<std::size_t>(n)*m)
        { throw std::invalid_argument("PT runtime product shape"); }
    Matrix result(static_cast<std::size_t>(n)*m);
    const Complex one(1,0);
    const Complex zero(0,0);
    BlasConnector::gemm_cm('N','N',n,m,n,one,a.data(),n,b.data(),n,zero,result.data(),n);
    if(!finite(result)) { throw std::invalid_argument("PT runtime nonfinite product"); }
    return result;
}
void measure_occupied_gram(const int n, const int m, const Matrix& coefficients,
    const Matrix& overlap, PtCompensationIterationReport& report)
{
    const Matrix sc = product(n,m,overlap,coefficients);
    Matrix gram(static_cast<std::size_t>(m)*m);
    const Complex one(1,0);
    const Complex zero(0,0);
    BlasConnector::gemm_cm('C','N',m,m,n,one,coefficients.data(),n,sc.data(),n,zero,gram.data(),m);
    if (!finite(gram))
    {
        throw std::invalid_argument("Nonfinite PT occupied Gram diagnostic");
    }
    double frobenius = 0.0;
    for (int col = 0; col < m; ++col)
    {
        for (int row = 0; row < m; ++row)
        {
            Complex difference = gram[row+m*col];
            if (row == col)
            {
                difference -= one;
                report.occupied_gram_diagonal_max = std::max(report.occupied_gram_diagonal_max,std::abs(difference));
            }
            else
            {
                report.occupied_gram_offdiagonal_max = std::max(report.occupied_gram_offdiagonal_max,std::abs(difference));
            }
            frobenius = std::hypot(frobenius,std::abs(difference));
        }
    }
    report.occupied_gram_frobenius_max = std::max(report.occupied_gram_frobenius_max,frobenius);
    report.occupied_gram_measured = true;
}
std::vector<double> geometry(const UnitCell& cell)
{
    if(cell.nat<=0 || cell.ntype<=0 || !cell.atoms) { throw std::invalid_argument("PT runtime uninitialized geometry"); }
    const auto& a=cell.latvec;
    std::vector<double> result{cell.lat0,cell.omega,a.e11,a.e12,a.e13,a.e21,a.e22,a.e23,a.e31,a.e32,a.e33};
    append(result,cell.a1); append(result,cell.a2); append(result,cell.a3);
    for(int it=0;it<cell.ntype;++it)
    {
        result.push_back(cell.atoms[it].na);
        for(int ia=0;ia<cell.atoms[it].na;++ia)
        {
            append(result,cell.atoms[it].tau[ia]);
            append(result,cell.atoms[it].taud[ia]);
        }
    }
    for(const double x:result) if(!std::isfinite(x)) { throw std::invalid_argument("PT runtime nonfinite geometry"); }
    return result;
}
std::vector<int> layout_key(const Parallel_Orbitals& layout)
{
    std::vector<int> result{layout.nrow,layout.ncol,layout.ncol_bands,layout.dim0,layout.dim1,
        layout.get_coord_row(),layout.get_coord_col(),layout.get_global_row_size(),layout.get_wfc_global_nbands()};
    result.insert(result.end(),layout.desc,layout.desc+9);
    result.insert(result.end(),layout.desc_wfc,layout.desc_wfc+9);
    return result;
}
std::vector<double> charge_values(const Charge& c)
{
    std::vector<double> result;
    for(int ir=0;ir<c.nrxx;++ir)
    {
        result.push_back(c.rho[0][ir]); result.push_back(c.rho_core[ir]);
        if(c.rho_save) { result.push_back(c.rho_save[0][ir]); }
        if(c.kin_r) { result.push_back(c.kin_r[0][ir]); }
        if(c.kin_r_save) { result.push_back(c.kin_r_save[0][ir]); }
    }
    for(int ig=0;ig<c.ngmc;++ig)
    {
        const Complex values[]={c.rhog[0][ig],c.rhog_core[ig],c.rhog_save?c.rhog_save[0][ig]:Complex(0,0)};
        for(const auto z:values) { result.push_back(z.real()); result.push_back(z.imag()); }
    }
    return result;
}
std::unique_ptr<Hr> copy_hr(const Hr& source)
{
    std::unique_ptr<Hr> result(new Hr(source)); // Topology copy starts zero.
    result->add(source); // Explicitly freeze the matrix VALUES.
    return result;
}
void unchanged_hr(const Hr& a,const Hr& b)
{
    const auto terms=local_hcontainer_l2_terms(a,b);
    if(terms.squared_difference!=0) { throw std::invalid_argument("PT fixed SR/D changed"); }
}

struct Context
{
    explicit Context(const CandidateDensityPolicy policy) : settings(policy) {}
    const Input_para* input=nullptr;
    const UnitCell* cell=nullptr;
    const K_Vectors* points=nullptr;
    const Parallel_Orbitals* layout=nullptr;
    const ModuleGint::GintInfo* grid=nullptr;
    PtCompensationRuntimeSettings settings;
    std::vector<double> geometry_key;
    std::vector<int> descriptor_key;
    std::vector<Vector> k;
    unsigned long long frame_epoch=0;
    int n=0;
    int nb=0;
};
// Owned Euclidean matrices survive a Gint rebind. Each accepted bundle holds
// at most four closed endpoints and one group of spectral bases.
struct InteractionHistory
{
    std::vector<std::shared_ptr<const AllKPtBlocks>> sources;
    int last_step = -1;
    int reference_step = -1;
    std::vector<std::shared_ptr<const InteractionPictureBasis>> bases;
};
struct InteractionTrial
{
    InteractionHistory history;
    std::vector<InteractionPictureStep> steps;
    std::vector<MetricRootJet> right_metrics;
    struct Coupled
    {
        std::vector<InteractionPictureCoupledStep> steps;
        AllKPtBlocks midpoint_trial;
        AllKPtBlocks midpoint_source;
        AllKPtBlocks next_midpoint;
        AllKPtBlocks predicted_endpoint;
    };
    std::unique_ptr<Coupled> coupled;
};

bool uses_orbital_source(PtCompensationEvaluation mode)
{
    return mode == PtCompensationEvaluation::InteractionPicture || mode == PtCompensationEvaluation::InteractionLobatto
           || mode == PtCompensationEvaluation::InteractionLobattoPredict;
}
struct Bundle
{
    explicit Bundle(const CandidateDensityPolicy policy) : reference(policy) {}
    elecstate::InputDensityPotentialSnapshot source;
    std::unique_ptr<Hr> h;
    std::unique_ptr<Hr> s;
    std::array<std::unique_ptr<Hr>,3> d;
    hamilt::ShgFieldCacheSnapshot cache;
    FrozenAllKCandidateReference reference;
    const elecstate::Potential* potential_owner=nullptr;
    const elecstate::TDFieldManager* fields=nullptr;
    Vector a_left;
    Vector a_right;
    double time_left=0;
    double time_right=0;
    double h_au=0;
    AllKPtBlocks full_c;
    AllKPtBlocks initial_guess;
    AllKPtBlocks right_q;
    std::vector<PtSingleStageCorrection> single_stage;
    std::unique_ptr<InteractionTrial> interaction;
    struct Model
    {
        std::vector<std::array<Matrix,3>> source;
        AllKPtBlocks generator;
        AllKPtBlocks measured_generator;
        AllKPtBlocks midpoint;
        AllKPtBlocks f;
        AllKPtBlocks frozen_defect;
        bool calibrated = false;
    } model;
    ModuleBase::matrix ekb;
    PtCompensationIterationReport report;
    bool finished=false;
};

void count_full_stage(Bundle& b)
{
    const unsigned long long maximum = std::numeric_limits<unsigned long long>::max();
    require_all(b.report.full_stage_evaluations < maximum,"PT full-stage counter overflow");
    ++b.report.full_stage_evaluations;
}

AllKPtMidpointResult solve_single_stage(const Context& s, Bundle& b, const AllKPtBlocks& left,
    const std::vector<int>& occupied, const std::vector<FrozenGapPreconditioner>& gaps,
    const AllKPtResidualPreconditioner& corrector_inverse)
{
    const auto& point = b.report.physical_midpoint;
    const auto& settings = s.settings.stage;
    const bool first_trial = b.report.scf_iteration == 1;
    require_all(first_trial == b.single_stage.empty(), "PT correction must belong to the current electronic interval");
    const auto evaluate_primal = prepare_all_k_candidate_primal(b.reference,point,b.h_au,10000,settings);
    const auto primal = [&](const AllKPtBlocks& mid) {
        ++b.report.provider_calls;
        AllKPtStageResult stage;
        stage.modified_velocity = evaluate_primal(mid);
        stage.success = true;
        return stage;
    };
    AllKPtBlocks guess;
    if (first_trial)
    {
        const auto predictor_inverse = [&](const AllKPtBlocks& residual) {
            AllKPtBlocks result(residual.size());
            for (std::size_t k = 0; k < result.size(); ++k)
            {
                result[k] = gaps.at(k).apply_primal_geometry_split(residual[k]);
            }
            return result;
        };
        auto predictor = solve_all_k_pt_midpoint(*s.layout, s.n, occupied, left, b.h_au, primal,
                                                predictor_inverse, s.settings.midpoint);
        require_all(predictor.report.fresh_verified, "PT predictor lacks a fresh endpoint equation");
        b.report.predictor_stage_evaluations = predictor.report.stage_evaluations;
        guess = std::move(predictor.endpoint);
        AllKPtBlocks mid;
        local_work([&]() {
            mid = left;
            for (std::size_t k = 0; k < mid.size(); ++k)
            {
                for (std::size_t i = 0; i < mid[k].size(); ++i)
                {
                    mid[k][i] = 0.5*left[k][i] + 0.5*guess[k][i];
                }
            }
        }, "Cannot form the predicted PT midpoint");
        AllKPtBlocks generators;
        const auto anchor = evaluate_all_k_candidate_anchor(b.reference, point, mid, b.h_au, 10000, settings, generators);
        ++b.report.provider_calls;
        count_full_stage(b);
        local_work([&]() {
            for (std::size_t k = 0; k < mid.size(); ++k)
            {
                auto correction = prepare_pt_single_stage_correction(s.n, occupied[k], mid[k], generators[k],
                    anchor.defect[k], b.h_au, settings.affine, settings.generator_tolerance,
                    s.settings.midpoint.cayley.gram_floor, settings.tangent_tolerance);
                b.single_stage.push_back(std::move(correction));
            }
        }, "Cannot prepare the single-stage PT correction");
    }
    else
    {
        require_all(b.single_stage.size() == left.size() && b.initial_guess.size() == left.size(),
                    "Missing same-interval PT correction or endpoint guess");
        guess = std::move(b.initial_guess);
    }
    const auto corrected = [&](const AllKPtBlocks& mid) {
        auto stage = primal(mid);
        local_work([&]() {
            for (std::size_t k = 0; k < mid.size(); ++k)
            {
                stage.modified_velocity[k] = pt_single_stage_velocity(s.n, occupied[k], mid[k],
                    stage.modified_velocity[k], b.single_stage[k], b.h_au, settings.affine, settings.generator_tolerance);
            }
        }, "Cannot apply the single-stage PT correction");
        return stage;
    };
    return solve_all_k_pt_midpoint(*s.layout, s.n, occupied, left, b.h_au, guess, corrected,
                                   corrector_inverse, s.settings.midpoint);
}

bool audit_model(const Context& c, Bundle& b)
{
    require_all(b.model.midpoint.size() == c.k.size() && b.model.f.size() == c.k.size()
        && b.model.frozen_defect.size() == c.k.size(),"Missing actual model midpoint for full audit");
    const AllKCandidateStageResult full = evaluate_all_k_candidate_stage(
        b.reference,b.report.physical_midpoint,b.model.midpoint,b.h_au,10000,c.settings.stage);
    count_full_stage(b);
    double maximum = 0.0;
    double joint_difference = 0.0;
    double joint_scale = 0.0;
    local_work([&]() {
        const double h2 = b.h_au*b.h_au;
        const double h3 = h2*b.h_au;
        if (!std::isfinite(h3) || h2 <= 0.0 || h3 <= 0.0)
        {
            throw std::invalid_argument("Invalid model audit timestep powers");
        }
        b.model.measured_generator.resize(c.k.size());
        for (std::size_t k = 0; k < c.k.size(); ++k)
        {
            const int m = b.reference.selected[k].size();
            const Matrix predicted = product(c.n,m,b.model.generator[k],b.model.midpoint[k]);
            Matrix remainder(full.defect[k]);
            double difference = 0.0;
            double scale = 0.0;
            for (std::size_t i = 0; i < remainder.size(); ++i)
            {
                // Compare complete modified fields, including their primal
                // difference when the model source predates this SCF source.
                remainder[i] += (b.model.f[k][i]-full.f[k][i])/h2-b.model.frozen_defect[k][i];
                difference = std::hypot(difference,std::abs(remainder[i]-predicted[i]));
                scale = std::hypot(scale,std::abs(b.model.midpoint[k][i]));
            }
            b.model.measured_generator[k] = frozen_pt_remainder_generator(
                c.n,m,b.model.midpoint[k],remainder,c.settings.stage.metric.eigenvalue_floor,
                c.settings.stage.tangent_tolerance);
            const double increment_difference = h3*difference;
            const double scaled_difference = increment_difference/std::max(1.0,scale);
            if (!std::isfinite(scaled_difference))
            {
                throw std::runtime_error("Nonfinite PT model full-stage difference");
            }
            maximum = std::max(maximum,scaled_difference);
            joint_difference = std::hypot(joint_difference,increment_difference);
            joint_scale = std::hypot(joint_scale,scale);
        }
    },"Cannot audit current PT model against its complete stage");
    double joint = joint_difference/std::max(1.0,joint_scale);
    require_all(std::isfinite(joint),"Nonfinite joint PT model stage difference");
    Parallel_Reduce::reduce_max(maximum);
    Parallel_Reduce::reduce_max(joint);
    b.report.model_full_checked = true;
    b.report.model_stage_max_scaled = maximum;
    b.report.model_stage_joint_scaled = joint;
    return maximum <= c.settings.model_stage_tolerance && joint <= c.settings.model_stage_tolerance;
}

void update_model(Bundle& b, std::vector<Matrix>& images,
    std::vector<Matrix>& residuals, AllKPtMidpointReport& report)
{
    local_work([&]() {
        Matrix image;
        Matrix residual;
        for (std::size_t k = 0; k < b.model.generator.size(); ++k)
        {
            for (std::size_t i = 0; i < b.model.generator[k].size(); ++i)
            {
                image.push_back(b.model.measured_generator[k][i]);
                residual.push_back(b.model.measured_generator[k][i]-b.model.generator[k][i]);
            }
        }
        images.push_back(image);
        residuals.push_back(residual);
        if (images.size() > 4)
        {
            images.erase(images.begin());
            residuals.erase(residuals.begin());
        }
        Matrix proposal(image);
        if (images.size() > 1)
        {
            AllKPtBlocks delta_r;
            AllKPtBlocks delta_f;
            for (std::size_t j = 1; j < images.size(); ++j)
            {
                Matrix dr(residual.size());
                Matrix df(image.size());
                for (std::size_t i = 0; i < image.size(); ++i)
                {
                    dr[i] = residuals[j][i]-residuals[j-1][i];
                    df[i] = images[j][i]-images[j-1][i];
                }
                delta_r.push_back(std::move(dr));
                delta_f.push_back(std::move(df));
            }
            const ActualMapDefectAndersonSettings controls;
            const std::vector<double> coefficients = all_k_pt_real_least_squares(delta_r,residual,controls,report);
            double l1 = 0.0;
            for (const double value : coefficients)
            {
                l1 += std::abs(value);
            }
            if (std::isfinite(l1) && l1 <= controls.coefficient_l1_limit)
            {
                for (std::size_t j = 0; j < coefficients.size(); ++j)
                {
                    for (std::size_t i = 0; i < image.size(); ++i)
                    {
                        proposal[i] -= coefficients[j]*delta_f[j][i];
                    }
                }
                double step = 0.0;
                double plain = 0.0;
                for (std::size_t i = 0; i < image.size(); ++i)
                {
                    step = std::hypot(step,std::abs(proposal[i]-image[i]+residual[i]));
                    plain = std::hypot(plain,std::abs(residual[i]));
                }
                if (!std::isfinite(step) || step > controls.step_limit*plain)
                {
                    proposal = image;
                }
            }
        }
        std::size_t offset = 0;
        for (Matrix& block : b.model.generator)
        {
            for (Complex& value : block)
            {
                value = proposal[offset++];
            }
        }
    },"Cannot update the current PT model calibration");
    b.report.model_svd_factorizations = report.svd_factorizations;
    ++b.report.model_updates;
}
void validate_context(const Context& c)
{
    bool valid=false;
    local_work([&]() {
        valid=geometry(*c.cell)==c.geometry_key && layout_key(*c.layout)==c.descriptor_key
            && c.points->kvec_d.size()==c.k.size() && c.points->get_nks()==static_cast<int>(c.k.size());
        for(std::size_t k=0;k<c.k.size() && valid;++k) { valid=same(c.points->kvec_d[k],c.k[k]); }
        valid=valid && !c.cell->cell_parameter_updated && XC_Functional::is_builtin_pbe();
    },"Cannot inspect PT runtime fixed context");
    require_all(valid,"PT runtime geometry/basis/k/layout/XC changed");
}
hamilt::ShgFieldCacheSnapshot inspect_producer(const elecstate::Potential& potential,
    hamilt::HamiltLCAO<Complex,double>& hamiltonian,const elecstate::TDFieldManager& fields,const Input_para& input)
{
    int local=0;
    int hartree=0;
    int xc=0;
    int td=0;
    for(const auto* component:potential.component_views())
    {
        if(!component) { throw std::invalid_argument("Null PT potential component"); }
        if(typeid(*component)==typeid(elecstate::PotLocal))
        {
            ++local;
            if(!component->fixed_mode || component->dynamic_mode) { throw std::invalid_argument("PT local potential mode"); }
        }
        else if(typeid(*component)==typeid(elecstate::PotHartree))
        {
            ++hartree;
            if(component->fixed_mode || !component->dynamic_mode) { throw std::invalid_argument("PT Hartree mode"); }
        }
        else if(typeid(*component)==typeid(elecstate::PotXC))
        {
            ++xc;
            if(component->fixed_mode || !component->dynamic_mode) { throw std::invalid_argument("PT XC mode"); }
        }
        else if(typeid(*component)==typeid(elecstate::H_TDDFT_pw))
        {
            ++td;
            const auto* field=static_cast<const elecstate::H_TDDFT_pw*>(component);
            if(field->field_manager()!=&fields || fields.gauge()!=2 || !component->fixed_mode || component->dynamic_mode)
                { throw std::invalid_argument("PT scalar TD potential manager/mode mismatch"); }
        }
        else { throw std::invalid_argument("Unsupported actual PT potential component"); }
    }
    if(local!=1 || hartree!=1 || xc!=1 || td>1) { throw std::invalid_argument("Missing/duplicate PT potential component"); }
    const auto* chain=hamiltonian.getOperator();
    if(!chain) { throw std::invalid_argument("Missing PT operator chain"); }
    int bound=0;
    int overlap=0;
    int field=0;
    int kinetic=0;
    int nonlocal=0;
    hamilt::ShgFieldCacheSnapshot visited_cache;
    chain->for_each_node([&](const Operator& node) {
        if(typeid(node)==typeid(hamilt::Overlap<Op>)) { ++overlap; }
        else if(typeid(node)==typeid(hamilt::TD_pot_hybrid<Op>))
        {
            ++field;
            visited_cache=static_cast<const hamilt::TD_pot_hybrid<Op>&>(node).field_cache_snapshot();
        }
        else if(typeid(node)==typeid(hamilt::EKinetic<Op>)) { ++kinetic; }
        else if(typeid(node)==typeid(hamilt::Nonlocal<Op>)) { ++nonlocal; }
        else if(typeid(node)==typeid(Veff))
        {
            const auto& veff=static_cast<const Veff&>(node);
            if(veff.potential()!=&potential) { throw std::invalid_argument("PT Veff binds another Potential"); }
            ++bound;
        }
        else { throw std::invalid_argument("Unsupported concrete PT operator/subchain"); }
    });
    if(bound!=1 || overlap!=1 || field!=1) { throw std::invalid_argument("Incomplete/duplicate PT operator chain"); }
    if(kinetic!=static_cast<int>(input.t_in_h) || nonlocal!=static_cast<int>(input.vnl_in_h))
        { throw std::invalid_argument("Missing/duplicate PT fixed operator"); }
    return visited_cache;
}
void settings_metadata(const PtCompensationRuntimeSettings& settings)
{
    const auto& a=settings.stage.affine;
    const auto& m=settings.stage.metric;
    const auto& p=settings.midpoint;
    const auto& c=p.cayley;
    const auto& aa=p.anderson;
    const std::vector<double> values{settings.source_hxc_tolerance,settings.output_h_closure_limit,
        settings.model_stage_tolerance,
        m.eigenvalue_floor,m.hermitian_tolerance,m.residual_tolerance,a.minimum_rcond,a.action_tolerance,
        a.solve_tolerance,a.horizontal_tolerance,settings.stage.generator_tolerance,
        settings.stage.consistency_tolerance,settings.stage.tangent_tolerance,
        p.relaxation,p.map_tolerance,p.equation_tolerance,p.gram_tolerance,c.gram_floor,
        c.tangent_tolerance,c.factor_tolerance,c.linear_tolerance,c.gram_tolerance,
        aa.svd_relative_cutoff,aa.coefficient_l1_limit,aa.step_limit,aa.sufficient_decrease};
    bool valid=true;
    for(const double x:values) { valid=valid && std::isfinite(x) && x>0; }
    valid=valid && (a.action_policy==PtAffineActionPolicy::StrictRawCompatible
        || a.action_policy==PtAffineActionPolicy::GeneralAmbient);
    valid=valid && (settings.evaluation==PtCompensationEvaluation::Full
        || settings.evaluation==PtCompensationEvaluation::AuditedModel
        || settings.evaluation==PtCompensationEvaluation::SingleStage
        || uses_orbital_source(settings.evaluation))
        && settings.model_stage_tolerance<1.0 && settings.model_max_updates>0
        && settings.model_max_updates<=100000;
    valid=valid && p.relaxation<=1 && p.max_iterations>0 && p.max_iterations<=100000
        && aa.history_depth>0 && aa.max_backtracks>=0
        && aa.sufficient_decrease<1 && aa.svd_relative_cutoff<1
        && (settings.density_policy==CandidateDensityPolicy::UnnormalizedCandidate || settings.density_policy==CandidateDensityPolicy::LegacyNormalized);
    require_all(valid,"PT runtime invalid numerical controls");
    uniform(values);
    const int verify_repeat = p.verify_provider_repeat ? 1 : 0;
    const std::vector<int> options{p.max_iterations,static_cast<int>(p.inner_solver),static_cast<int>(c.solver),
        aa.history_depth,aa.max_backtracks,static_cast<int>(a.action_policy),verify_repeat,
        static_cast<int>(settings.evaluation),settings.model_max_updates};
    uniform(options);
}
void validate_full_mp(const K_Vectors& points,const double tolerance)
{
    // Ordinary mpi_k broadcasts the mesh/offsets but NOT this root-origin
    // parser provenance. Broadcast into private values, never modify K_Vectors.
    bool mp=points.get_is_mp();
    std::string kind=points.get_k_kword();
    Parallel_Common::bcast_bool(mp);
    Parallel_Common::bcast_string(kind);
    require_all(mp && (kind=="Gamma" || kind=="Monkhorst-Pack" || kind=="MP" || kind=="mp"),
        "PT runtime requires the unreduced MP parser route");
    uniform(std::vector<int>{points.nmp[0],points.nmp[1],points.nmp[2]});
    const int nk=points.get_nks();
    int count=1;
    bool valid=std::isfinite(tolerance) && tolerance>0 && tolerance<.1;
    for(int j=0;j<3;++j)
    {
        const int n=points.nmp[j];
        if(n<=0 || count>nk/n) { valid=false; break; }
        count*=n;
    }
    valid=valid && count==nk && points.ik2iktot.size()==static_cast<std::size_t>(nk);
    require_all(valid,"PT MP dimensions/global ordering are incomplete");
    for(int k=0;k<nk;++k)
    {
        const int position[]={k%points.nmp[0]+1,(k/points.nmp[0])%points.nmp[1]+1,
            k/(points.nmp[0]*points.nmp[1])+1};
        valid=valid && points.ik2iktot[k]==k;
        for(int j=0;j<3;++j)
        {
            const double offset=points.get_koffset(j);
            const double expected=kind=="Gamma"?(offset+position[j]-1)/points.nmp[j]
                :(offset+2.0*position[j]-points.nmp[j]-1)/(2.0*points.nmp[j]);
            const double difference=points.kvec_d[k][j]-expected;
            valid=valid && std::isfinite(difference) && std::abs(difference-std::round(difference))<=tolerance;
        }
    }
    require_all(valid,"PT k points are not the full ordered MP mesh");
}
void append_point(std::vector<double>& values,const AllKCandidateStagePoint& point)
{
    values.push_back(point.time_ha); append(values,point.vector_potential_ha);
    append(values,point.electric_field_ha); append(values,point.field_first_ha); append(values,point.field_second_ha);
}
AllKCandidateStagePoint arrival_point(const elecstate::TDFieldManager& fields,const double time)
{
    AllKCandidateStagePoint out;
    elecstate::TDElectricFieldVectorJet jet;
    const bool e=fields.arrival_field_jet_at_time(time,jet);
    const bool a=fields.arrival_vector_potential_at_time(time,out.vector_potential_ha);
    if(!e || !a) { throw std::invalid_argument("PT requires an analytic prepared-arrival interval"); }
    out.time_ha=time;
    out.electric_field_ha=jet.value_ha;
    out.field_first_ha=jet.first_derivative_ha_per_au_time;
    out.field_second_ha=jet.second_derivative_ha_per_au_time2;
    return out;
}
CandidateBsFrame frame_for(const Context& c,const AllKCandidateStagePoint& point,const int k)
{
    CandidateBsFrame out;
    out.k_direct=c.k[k]; out.lattice=c.cell->latvec; out.lattice_scale=c.cell->lat0;
    out.evaluation_time_ha=point.time_ha; out.vector_potential=point.vector_potential_ha;
    out.electric_field=point.electric_field_ha; out.field_first=point.field_first_ha; out.field_second=point.field_second_ha;
    out.local_rows=c.layout->nrow; out.local_columns=c.layout->ncol; out.hk_type=1;
    return out;
}
Matrix replicate(const Context& c,const int columns,const Matrix& native,const bool coefficients,int& tag)
{
    std::array<int,9> descriptor;
    const int* source=coefficients?c.layout->desc_wfc:c.layout->desc;
    std::copy(source,source+9,descriptor.begin());
    return replicate_rt_matrix(*c.layout,c.n,columns,native,descriptor,tag++);
}
MetricRootJet metric_at(const Context& c,const Bundle& b,const AllKCandidateStagePoint& point,
    const int k,int& tag,Matrix* physical_overlap = nullptr)
{
    std::array<Matrix,4> native;
    local_work([&]() {
        const auto f=frame_for(c,point,k);
        native=fixed_ion_folding_jet(*b.s,f.k_direct,f.lattice,f.lattice_scale,f.vector_potential,
            f.electric_field,f.field_first,f.field_second,f.local_rows,f.local_columns,f.hk_type);
    },"Cannot fold PT endpoint metric");
    std::array<Matrix,4> global;
    for(int order=0;order<4;++order) { global[order]=replicate(c,c.n,native[order],false,tag); }
    MetricRootJet result;
    local_work([&]() {
        result=metric_root_jet(c.n,global,c.settings.stage.metric);
        if (physical_overlap != nullptr)
        {
            *physical_overlap = std::move(global[0]);
        }
    },"Invalid PT endpoint metric");
    return result;
}
void select_weights(Bundle& b,const Context& c,const ModuleBase::matrix& weights)
{
    require_all(weights.nr==static_cast<int>(c.k.size()) && weights.nc==c.nb,"PT weights shape");
    std::vector<double> metadata(weights.c,weights.c+weights.nr*weights.nc);
    bool valid=true;
    for(const double x:metadata) { valid=valid && std::isfinite(x) && x>=0; }
    require_all(valid,"PT nonfinite/negative weights"); uniform(metadata);
    local_work([&]() {
        b.reference.full_weights=weights;
        b.reference.selected.assign(c.k.size(),{});
        for(std::size_t k=0;k<c.k.size();++k)
        {
            double common=0;
            for(int band=0;band<c.nb;++band) if(weights(k,band)>0)
            {
                const double value=weights(k,band);
                if(common==0) { common=value; }
                if(value!=common) { throw std::invalid_argument("PT requires equal positive occupations within each k"); }
                b.reference.selected[k].push_back(band);
            }
            if(b.reference.selected[k].empty() || b.reference.selected[k].size()>static_cast<std::size_t>(c.n))
                { throw std::invalid_argument("PT empty or excessive selected band count"); }
        }
    },"Cannot freeze PT positive occupations");
}
void validate_psi(const Context& c,const psi::Psi<Complex>& psi)
{
    require_all(psi.get_k_first() && psi.get_nk()==static_cast<int>(c.k.size())
        && psi.get_nbands()==c.layout->ncol_bands && psi.get_nbasis()==c.layout->nrow,
        "PT Psi has wrong native WFC storage");
}
AllKPtBlocks read_selected(const Context& c,const Bundle& b,const psi::Psi<Complex>& psi)
{
    validate_psi(c,psi);
    AllKPtBlocks out;
    local_work([&]() {
        out.assign(c.k.size(),Matrix(static_cast<std::size_t>(c.layout->nrow)*c.layout->ncol_bands,Complex(0,0)));
        const int block=c.layout->desc_wfc[5];
        const int source=c.layout->desc_wfc[7];
        for(std::size_t k=0;k<c.k.size();++k) for(const int band:b.reference.selected[k])
        {
            const int group=band/block;
            if((group+source)%c.layout->dim1!=c.layout->get_coord_col()) { continue; }
            const int col=(group/c.layout->dim1)*block+band%block;
            for(int row=0;row<c.layout->nrow;++row) { out[k][row+c.layout->nrow*col]=psi(k,col,row); }
        }
        for(const auto& block_values:out) if(!finite(block_values)) { throw std::invalid_argument("PT nonfinite selected Psi"); }
    },"Cannot copy selected PT Psi without changing cursor");
    return out;
}
AllKPtBlocks expand(const Context& c,const Bundle& b,const AllKPtBlocks& selected)
{
    AllKPtBlocks local;
    local_work([&]() {
        local.assign(c.k.size(),Matrix(static_cast<std::size_t>(c.layout->nrow)*c.layout->ncol_bands,Complex(0,0)));
        const int block=c.layout->desc_wfc[5];
        const int source=c.layout->desc_wfc[7];
        for(std::size_t k=0;k<c.k.size();++k) for(std::size_t i=0;i<b.reference.selected[k].size();++i)
        {
            const int band=b.reference.selected[k][i];
            const int group=band/block;
            if((group+source)%c.layout->dim1!=c.layout->get_coord_col()) { continue; }
            const int col=(group/c.layout->dim1)*block+band%block;
            for(int row=0;row<c.layout->nrow;++row)
                { local[k][row+c.layout->nrow*col]=selected[k][c.layout->local2global_row(row)+c.n*i]; }
        }
    },"Cannot expand PT endpoint coefficients");
    return local;
}
Matrix orbital_hamiltonian(int n, const Matrix& native, const MetricRootJet& metric, double tolerance)
{
    auto h = candidate_physical_value(n, native, metric, tolerance).physical_value;
    for (auto& value : h)
    {
        value *= Complex(0, 1);
    }
    return h;
}

void project_stage_source(const Context& s, Bundle& b, Matrix& h)
{
    const double removed = project_orbital_hamiltonian(s.n, h, s.settings.stage.generator_tolerance);
    b.report.orbital_projection_step_bound = std::max(b.report.orbital_projection_step_bound, b.h_au * removed);
}

AllKPtResidual orbital_residual(const AllKPtBlocks& mapped, const AllKPtBlocks& state)
{
    AllKPtResidual result;
    double joint_norm = 0;
    local_work([&]() {
        if (mapped.size() != state.size()) throw std::invalid_argument("Orbital residual k count");
        for (std::size_t k = 0; k < state.size(); ++k)
        {
            if (mapped[k].size() != state[k].size()) throw std::invalid_argument("Orbital residual band count");
            double error = 0;
            double norm = 0;
            for (std::size_t i = 0; i < state[k].size(); ++i)
            {
                error = std::hypot(error, std::abs(mapped[k][i] - state[k][i]));
                norm = std::hypot(norm, std::abs(state[k][i]));
            }
            if (!std::isfinite(error) || !std::isfinite(norm)) throw std::invalid_argument("Nonfinite orbital residual");
            result.absolute.push_back(error);
            result.scaled.push_back(error / std::max(1.0, norm));
            result.max_scaled = std::max(result.max_scaled, result.scaled.back());
            result.joint_absolute = std::hypot(result.joint_absolute, error);
            joint_norm = std::hypot(joint_norm, norm);
        }
        result.joint_scaled = result.joint_absolute / std::max(1.0, joint_norm);
    }, "Cannot measure joint orbital endpoint residual");
    // Blocks are replicated. Only use world maxima to synchronize decisions.
    Parallel_Reduce::reduce_max(result.max_scaled);
    Parallel_Reduce::reduce_max(result.joint_scaled);
    return result;
}

AllKPtBlocks startup_midpoint(const Context& s, Bundle& b, const AllKPtBlocks& left_h,
                              const AllKPtBlocks& qleft, const std::vector<int>& occupied)
{
    std::vector<InteractionPictureStep> half;
    local_work([&]() {
        for (std::size_t k = 0; k < qleft.size(); ++k)
        {
            auto basis = std::make_shared<InteractionPictureBasis>(s.n, b.h_au/2, left_h[k],
                                                                    InteractionSourceRule::LinearEndpoints);
            half.emplace_back(basis, occupied[k], qleft[k], std::vector<Matrix>{left_h[k]});
        }
    }, "Cannot prepare temporary orbital half-step");
    auto evaluate = prepare_all_k_orbital_hamiltonian(b.reference, b.report.physical_midpoint,
                                                       b.h_au/2, 10000, s.settings.stage);
    AllKPtBlocks trial = qleft;
    for (int iter = 0; iter < s.settings.midpoint.max_iterations; ++iter)
    {
        auto middle_h = evaluate(trial);
        ++b.report.interaction_startup_evaluations;
        AllKPtBlocks next;
        local_work([&]() {
            for (std::size_t k = 0; k < qleft.size(); ++k) next.push_back(half[k].apply(middle_h[k]));
        }, "Cannot propagate temporary orbital half-step");
        const auto residual = orbital_residual(next, trial);
        if (residual.max_scaled <= s.settings.midpoint.equation_tolerance
            && residual.joint_scaled <= s.settings.midpoint.equation_tolerance)
        {
            return middle_h;
        }
        trial.swap(next);
    }
    throw std::runtime_error("Temporary PBE half-step exhausted its endpoint iterations");
}

void prepare_interaction_interval(const Context& s, Bundle& b, const Bundle& accepted,
                                  const AllKCandidateStagePoint& left, const AllKPtBlocks& qleft,
                                  const std::vector<int>& occupied)
{
    const int step = b.report.electronic_step;
    const bool predict = s.settings.evaluation == PtCompensationEvaluation::InteractionLobattoPredict;
    const bool coupled = predict || s.settings.evaluation == PtCompensationEvaluation::InteractionLobatto;
    if (!b.interaction)
    {
        local_work([&]() {
            b.interaction.reset(new InteractionTrial);
            if (coupled) b.interaction->coupled.reset(new InteractionTrial::Coupled);
            if (accepted.interaction) b.interaction->history = accepted.interaction->history;
        }, "Cannot bind accepted orbital history");
        auto& work = *b.interaction;
        auto& history = work.history;
        AllKPtBlocks middle;
        auto rule = InteractionSourceRule::CubicHistory;
        if (step == 1)
        {
            // The earliest arrival clock belongs to step 1. Reconstruct G0
            // using its actual left field and the frozen accepted GS orbitals.
            auto evaluate = prepare_all_k_orbital_hamiltonian(b.reference, left, b.h_au, 10000, s.settings.stage);
            auto initial = evaluate(qleft);
            ++b.report.interaction_startup_evaluations;
            if (coupled)
            {
                local_work([&]() {
                    for (auto& h : initial)
                    {
                        project_stage_source(s, b, h);
                    }
                }, "Invalid initial moving-frame orbital Hamiltonian");
            }
            else
            {
                middle = startup_midpoint(s, b, initial, qleft, occupied);
            }
            local_work([&]() {
                history.sources.push_back(std::make_shared<const AllKPtBlocks>(std::move(initial)));
                history.last_step = 0;
            }, "Cannot retain the ground-state orbital source");
            rule = InteractionSourceRule::QuadraticWithMidpoint;
        }
        else if (step == 2)
        {
            rule = InteractionSourceRule::QuadraticHistory;
        }
        if (coupled) rule = InteractionSourceRule::CoupledMidpointEndpoints;
        const int expected_sources = predict ? std::min(4,step) : (coupled ? 1 : std::min(3,step));
        require_all(history.last_step == step - 1
                    && history.sources.size() == static_cast<std::size_t>(expected_sources),
                    "Missing consecutive accepted orbital sources");
        // The coupled maps expand around the measured left Hamiltonian of this
        // interval. A stale reference produces a periodic commutator-current
        // error even at fixed density. Same-interval SCF retries retain this basis.
        const bool rebuild = coupled || history.bases.empty() || step <= 3 || step - 1 - history.reference_step >= 4;
        local_work([&]() {
            if (rebuild)
            {
                history.bases.clear();
                history.reference_step = step - 1;
            }
            for (std::size_t k = 0; k < qleft.size(); ++k)
            {
                if (rebuild)
                {
                    history.bases.push_back(std::make_shared<InteractionPictureBasis>(
                        s.n, b.h_au, history.sources.back()->at(k), rule));
                }
                if (coupled)
                {
                    const Matrix& hleft = history.sources.back()->at(k);
                    auto& stage = *work.coupled;
                    stage.steps.emplace_back(history.bases.at(k), occupied[k], qleft[k], hleft);
                    if (predict && step > 1)
                    {
                        std::vector<const Matrix*> sources;
                        for (const auto& source : history.sources) sources.push_back(&source->at(k));
                        auto guess = stage.steps.back().predict(sources);
                        stage.next_midpoint.push_back(std::move(guess.midpoint));
                        stage.predicted_endpoint.push_back(std::move(guess.endpoint));
                        b.report.orbital_predictor_nodes = expected_sources;
                    }
                    else
                    {
                        stage.midpoint_trial.push_back(stage.steps.back().apply(hleft,hleft).midpoint);
                    }
                    continue;
                }
                std::vector<Matrix> known;
                for (const auto& source : history.sources) known.push_back(source->at(k));
                if (step == 1) known.push_back(middle.at(k));
                work.steps.emplace_back(history.bases.at(k), occupied[k], qleft[k], known);
            }
        }, "Cannot prepare orbital endpoint interpolation");
    }
    auto& work = *b.interaction;
    const std::size_t count = coupled ? work.coupled->steps.size() : work.steps.size();
    require_all(work.history.last_step == step-1 && count == qleft.size(),
                "Orbital interval belongs to another step");
    b.report.interaction_left_sources = coupled ? 1 : static_cast<int>(work.history.sources.size());
    b.report.interaction_reference_step = work.history.reference_step;
    if (b.report.orbital_predictor_nodes > 0) return;
    if (coupled)
    {
        auto& stage = *work.coupled;
        require_all(stage.midpoint_trial.size() == qleft.size(), "Missing same-interval midpoint candidate");
        // This PBE source belongs to midpoint_trial. It remains valid for the
        // later output-density check even after publishing the right orbitals.
        auto evaluate = prepare_all_k_orbital_hamiltonian(b.reference, b.report.physical_midpoint,
                                                          b.h_au, 10000, s.settings.stage);
        stage.midpoint_source = evaluate(stage.midpoint_trial);
        ++b.report.midpoint_pbe_evaluations;
        local_work([&]() {
            stage.next_midpoint.resize(qleft.size());
            for (auto& h : stage.midpoint_source)
            {
                project_stage_source(s, b, h);
            }
        }, "Invalid moving-frame midpoint source");
    }
}

// Use the measured delta HR from the actual output density. The returned map
// defect checks the published Q against this Hout, separately from the HR norm.
bool verify_interaction_output(const Context& s, Bundle& b, const Hr& delta)
{
    auto& work = *b.interaction;
    const std::size_t count = work.coupled ? work.coupled->steps.size() : work.steps.size();
    require_all(count == s.k.size() && work.right_metrics.size() == s.k.size(),
                "Missing prepared orbital endpoint for output verification");
    std::vector<CandidateBsNativeValue> native;
    local_work([&]() {
        std::vector<CandidateBsFrame> frames;
        for (std::size_t k = 0; k < s.k.size(); ++k)
        {
            frames.push_back(frame_for(s, b.report.physical_right, k));
        }
        native = candidate_bs_native_value(*b.h, *b.s, b.reference.field_connection, delta,
                                           b.reference.captured_hr_source, b.cache, frames);
    }, "Cannot assemble measured orbital output Hamiltonians");
    int tag = 100;
    AllKPtBlocks output;
    AllKPtBlocks mapped;
    for (std::size_t k = 0; k < s.k.size(); ++k)
    {
        const auto h = replicate(s, s.n, native[k].hamiltonian_ha, false, tag);
        local_work([&]() {
            output.push_back(orbital_hamiltonian(s.n, h, work.right_metrics[k], s.settings.stage.generator_tolerance));
            if (work.coupled)
            {
                project_stage_source(s, b, output.back());
                auto& stage = *work.coupled;
                auto actual = stage.steps[k].apply(stage.midpoint_source[k], output.back());
                stage.next_midpoint[k] = std::move(actual.midpoint);
                mapped.push_back(std::move(actual.endpoint));
            }
            else
            {
                mapped.push_back(work.steps[k].apply(output.back()));
            }
        }, "Cannot verify orbital endpoint with output density");
    }
    b.report.inner.equation = orbital_residual(mapped, b.right_q);
    b.report.inner.map = b.report.inner.equation;
    b.report.interaction_output_checked = true;
    const double tol = s.settings.midpoint.equation_tolerance;
    if (work.coupled)
    {
        auto& stage = *work.coupled;
        b.report.midpoint_output_residual = orbital_residual(stage.next_midpoint, stage.midpoint_trial);
        if (b.report.midpoint_output_residual.max_scaled > tol || b.report.midpoint_output_residual.joint_scaled > tol)
        {
            return false;
        }
    }
    if (b.report.inner.equation.max_scaled > tol || b.report.inner.equation.joint_scaled > tol) return false;
    // This extends only the pending bundle. The actual history swap is in commit_accepted.
    local_work([&]() {
        auto& history = work.history;
        history.sources.push_back(std::make_shared<const AllKPtBlocks>(std::move(output)));
        const std::size_t retained = s.settings.evaluation == PtCompensationEvaluation::InteractionLobattoPredict
                                     ? 4 : (work.coupled ? 1 : 3);
        if (history.sources.size() > retained) history.sources.erase(history.sources.begin());
        history.last_step = b.report.electronic_step;
    }, "Cannot stage the measured output for orbital history");
    b.report.inner.fresh_verified = true;
    return true;
}

AllKPtMidpointResult solve_pt_interval(const Context& s, Bundle& b, const AllKPtBlocks& qleft,
                                       const std::vector<int>& occupied, int& tag)
{
    std::vector<FrozenGapPreconditioner> gaps;
    std::unique_ptr<Hr> preconditioner_delta;
    local_work([&]() {
        gaps.reserve(s.k.size());
        preconditioner_delta.reset(new Hr(*b.h));
        if(s.settings.evaluation==PtCompensationEvaluation::AuditedModel)
        {
            b.model.source.resize(s.k.size());
        }
    },"Cannot allocate frozen-gap source topology");
    for (std::size_t k = 0; k < s.k.size(); ++k)
    {
        CandidateBsNativeValue native;
        local_work([&]() {
            native = candidate_bs_native_value(*b.reference.h_reference_ry,*b.reference.overlap_r,
                b.reference.field_connection,*preconditioner_delta,b.reference.captured_hr_source,
                *b.reference.field_cache,frame_for(s,b.report.physical_midpoint,k));
        },"Cannot fold frozen-gap physical source");
        const Matrix h0 = replicate(s,s.n,native.hamiltonian_ha,false,tag);
        std::array<Matrix,4> overlap;
        for (int order = 0; order < 4; ++order)
        {
            overlap[order] = replicate(s,s.n,native.overlap[order],false,tag);
        }
        local_work([&]() {
            const auto root = metric_root_jet(s.n,overlap,s.settings.stage.metric);
            const auto physical = candidate_physical_value(s.n,h0,root,s.settings.stage.generator_tolerance);
            if(s.settings.evaluation==PtCompensationEvaluation::AuditedModel && b.model.source[k][0].empty())
            {
                b.model.source[k][0]=physical.physical_value;
            }
            Matrix hermitian(physical.physical_value.size());
            for (int col = 0; col < s.n; ++col)
            {
                for (int row = 0; row < s.n; ++row)
                {
                    hermitian[row+s.n*col] = Complex(0,0.5)*(physical.physical_value[row+s.n*col]
                        -std::conj(physical.physical_value[col+s.n*row]));
                }
            }
            // Only the solver approximation uses the Hermitian part.
            // The stage provider below evaluates its actual full generator.
            gaps.emplace_back(s.n,occupied[k],hermitian,qleft[k],b.h_au,
                s.settings.midpoint.cayley.gram_floor,s.settings.stage.generator_tolerance);
            b.report.frozen_gap_maximum_phase = std::max(b.report.frozen_gap_maximum_phase,
                gaps.back().maximum_phase());
        },"Cannot construct frozen-gap residual inverse");
        if(s.settings.evaluation==PtCompensationEvaluation::AuditedModel && b.model.source[k][1].empty())
        {
            CandidateBsNativeJet native_jet;
            const std::array<const Hr*,3> fixed_hxc{{preconditioner_delta.get(),
                preconditioner_delta.get(),preconditioner_delta.get()}};
            local_work([&]() {
                const CandidateBsFrame frame=frame_for(s,b.report.physical_midpoint,k);
                native_jet=candidate_bs_native_jet(*b.reference.h_reference_ry,*b.reference.overlap_r,
                    b.reference.field_connection,fixed_hxc,b.reference.captured_hr_source,*b.reference.field_cache,frame);
            },"Cannot fold explicit-clock frozen PT source");
            std::array<Matrix,3> folded;
            for(int order=0;order<3;++order)
            {
                folded[order]=replicate(s,s.n,native_jet.hamiltonian_ha[order],false,tag);
            }
            local_work([&]() {
                const MetricRootJet root=metric_root_jet(s.n,overlap,s.settings.stage.metric);
                const PhysicalGeneratorJet jet=physical_generator_jet(s.n,root.derivatives,
                    root.inverse_root,folded,s.settings.stage.generator_tolerance);
                double difference=0.0;
                double scale=0.0;
                for(std::size_t i=0;i<b.model.source[k][0].size();++i)
                {
                    difference=std::hypot(difference,std::abs(jet.physical_derivatives[0][i]-b.model.source[k][0][i]));
                    scale=std::hypot(scale,std::abs(b.model.source[k][0][i]));
                }
                const double residual=difference/std::max(1.0,scale);
                if(!std::isfinite(residual) || residual>s.settings.stage.consistency_tolerance)
                {
                    throw std::runtime_error("Frozen PT source zero-order jet disagrees with its primal");
                }
                b.model.source[k][1]=jet.physical_derivatives[1];
                b.model.source[k][2]=jet.physical_derivatives[2];
            },"Cannot construct explicit-clock frozen PT generator");
        }
    }
    const auto preconditioner = [&](const AllKPtBlocks& residual) {
        if (residual.size() != gaps.size()) { throw std::invalid_argument("PT frozen-gap residual count"); }
        AllKPtBlocks result(gaps.size());
        for (std::size_t k = 0; k < gaps.size(); ++k)
        {
            result[k] = gaps[k].apply_geometry_split(residual[k]);
        }
        return result;
    };
    std::string provider_error;
    const auto provider=[&](const AllKPtBlocks& midpoint) {
        try
        {
            require_all(b.report.provider_calls<std::numeric_limits<unsigned long long>::max(),
                "PT provider diagnostic counter overflow");
            ++b.report.provider_calls;
            AllKCandidateStageResult stage;
            if(s.settings.evaluation==PtCompensationEvaluation::Full)
            {
                stage=evaluate_all_k_candidate_stage(b.reference,b.report.physical_midpoint,midpoint,b.h_au,10000,s.settings.stage);
                count_full_stage(b);
            }
            else
            {
                local_work([&]() {
                    stage.modified.resize(s.k.size());
                    b.model.midpoint=midpoint;
                    b.model.f.resize(s.k.size());
                    b.model.frozen_defect.resize(s.k.size());
                    for(std::size_t k=0;k<s.k.size();++k)
                    {
                        const int m=b.reference.selected[k].size();
                        FrozenPtModelValue value=evaluate_frozen_pt_model(s.n,m,midpoint[k],
                            b.model.source[k],b.model.generator[k],b.h_au,s.settings.stage.affine,
                            s.settings.stage.generator_tolerance);
                        b.model.f[k]=std::move(value.f);
                        b.model.frozen_defect[k]=std::move(value.frozen_defect);
                        stage.modified[k]=std::move(value.modified);
                        stage.report.clock_affine.push_back(value.clock);
                    }
                },"Cannot evaluate the current-candidate frozen PT model");
            }
            local_work([&]() {
                if(stage.report.clock_affine.size()!=s.k.size())
                    { throw std::runtime_error("PT stage returned incomplete clock diagnostics"); }
                std::array<double,3> absolute{{0,0,0}};
                std::array<double,3> scaled{{0,0,0}};
                for(const auto& clock:stage.report.clock_affine)
                {
                    if(clock.action_policy!=s.settings.stage.affine.action_policy || clock.order!=2)
                        { throw std::runtime_error("PT stage clock diagnostic contract changed"); }
                    for(int order=0;order<3;++order)
                    {
                        if(!std::isfinite(clock.action_absolute[order]) || !std::isfinite(clock.action_scaled[order]))
                            { throw std::runtime_error("PT stage returned nonfinite raw clock diagnostics"); }
                        absolute[order]=std::max(absolute[order],clock.action_absolute[order]);
                        scaled[order]=std::max(scaled[order],clock.action_scaled[order]);
                    }
                }
                ++b.report.provider_clock_report_calls; // <= the bounded provider call count.
                for(int order=0;order<3;++order)
                {
                    b.report.clock_action_absolute_max[order]=std::max(b.report.clock_action_absolute_max[order],absolute[order]);
                    b.report.clock_action_scaled_max[order]=std::max(b.report.clock_action_scaled_max[order],scaled[order]);
                    if(scaled[order]>s.settings.stage.affine.action_tolerance)
                        { ++b.report.clock_strict_exceeded_calls[order]; }
                }
            },"Cannot retain raw PT provider clock diagnostics");
            AllKPtStageResult out; out.success=true; out.modified_velocity=stage.modified; return out;
        }
        catch(const std::exception& error) { provider_error=error.what(); throw; }
    };
    AllKPtMidpointResult solved;
    try
    {
        if(s.settings.evaluation==PtCompensationEvaluation::SingleStage)
        {
            solved = solve_single_stage(s,b,qleft,occupied,gaps,preconditioner);
        }
        else if(!b.initial_guess.empty())
        {
            solved=solve_all_k_pt_midpoint(*s.layout,s.n,occupied,qleft,b.h_au,b.initial_guess,
                provider,preconditioner,s.settings.midpoint);
        }
        else
        {
            solved=solve_all_k_pt_midpoint(*s.layout,s.n,occupied,qleft,b.h_au,
                provider,preconditioner,s.settings.midpoint);
        }
        if(s.settings.evaluation==PtCompensationEvaluation::AuditedModel)
        {
            std::vector<Matrix> images;
            std::vector<Matrix> residuals;
            AllKPtMidpointReport calibration_report;
            while(!b.model.calibrated)
            {
                if(audit_model(s,b))
                {
                    b.model.calibrated=true;
                    break;
                }
                require_all(b.report.model_updates<s.settings.model_max_updates,
                    "PT model full-stage calibration exhausted; nothing published");
                update_model(b,images,residuals,calibration_report);
                solved=solve_all_k_pt_midpoint(*s.layout,s.n,occupied,qleft,b.h_au,solved.endpoint,
                    provider,preconditioner,s.settings.midpoint);
            }
            bool actual_midpoint=solved.report.fresh_verified && b.model.midpoint.size()==qleft.size();
            for(std::size_t k=0;actual_midpoint && k<qleft.size();++k)
            {
                actual_midpoint=b.model.midpoint[k].size()==qleft[k].size();
                for(std::size_t i=0;actual_midpoint && i<qleft[k].size();++i)
                {
                    actual_midpoint=b.model.midpoint[k][i]==0.5*qleft[k][i]+0.5*solved.endpoint[k][i];
                }
            }
            require_all(actual_midpoint,"PT model audit candidate is not the returned endpoint midpoint");
        }
    }
    catch(const std::exception& error)
        { throw std::runtime_error(std::string(error.what())+"; frozen_gap_maximum_phase="
            +std::to_string(b.report.frozen_gap_maximum_phase)+"; PT provider detail: "+provider_error); }
    return solved;
}

void bind_reference(Bundle& b,const Context& c)
{
    auto& r=b.reference;
    r.input=c.input; r.cell=c.cell; r.grid=c.grid; r.layout=c.layout; r.source=&b.source;
    r.h_reference_ry=b.h.get(); r.overlap_r=b.s.get(); r.field_cache=&b.cache;
    r.captured_hr_source=b.cache.assembled_hr_owner; r.k_direct=c.k; r.target_nelec=c.input->nelec;
    for(int j=0;j<3;++j) { r.field_connection[j]=b.d[j].get(); }
}
}

struct PtCompensationRuntime::State : Context
{
    explicit State(const CandidateDensityPolicy policy) : Context(policy) {}
    std::unique_ptr<Bundle> accepted;
    std::unique_ptr<Bundle> pending;
    std::unique_ptr<OutputDensityHProbe> probe;
    unsigned long long version=0;
    bool terminal=false;
};

PtCompensationRuntime::PtCompensationRuntime() {}
PtCompensationRuntime::~PtCompensationRuntime() = default;

std::unique_ptr<PtCompensationRuntime> PtCompensationRuntime::create_collective(
    const Input_para& input,const UnitCell& cell,const K_Vectors& points,
    const Parallel_Orbitals& layout,const ModuleGint::GintInfo* grid,const bool has_exx,
    const unsigned long long initial_source_version,const unsigned long long frame_epoch,
    const PtCompensationRuntimeSettings& settings)
{
    bool domain=!has_exx && grid && input.device=="cpu" && input.precision=="double" && input.nspin==1
        && cell.get_npol()==1 && input.td_stype==2 && !input.gamma_only && input.gga_grad==0
        && !input.td_kpoint_symmetry && input.symmetry=="-1" && input.kpar==1 && input.bndpar==1
        && input.vl_in_h && input.vion_in_h && input.vh_in_h && !input.td_quasistatic_compensation
        && !input.init_vecpot_file && input.init_wfc!="file" && !input.mdp.md_restart && !input.restart_save
        && XC_Functional::is_builtin_pbe() && layout.nrow>0 && layout.ncol>0 && layout.ncol_bands>0
        && points.get_nks()>0 && points.get_nks()==points.get_nkstot()
        && points.get_nks()==points.get_nkstot_nospin() && points.kvec_d.size()==static_cast<std::size_t>(points.get_nks())
        && std::isfinite(settings.source_hxc_tolerance) && settings.source_hxc_tolerance>0
        && std::isfinite(settings.output_h_closure_limit) && settings.output_h_closure_limit>0
        && initial_source_version<std::numeric_limits<unsigned long long>::max() && frame_epoch>0;
    require_all(domain,"Unsupported PT runtime physical/layout/settings domain");
    settings_metadata(settings);
    validate_full_mp(points,input.symmetry_prec);
    uniform(std::vector<int>{points.get_nks(),layout.get_global_row_size(),layout.get_wfc_global_nbands(),
        static_cast<int>(settings.density_policy)});
    uniform(std::vector<unsigned long long>{initial_source_version,frame_epoch});
    std::unique_ptr<PtCompensationRuntime> result;
    local_work([&]() {
        result.reset(new PtCompensationRuntime());
        result->state_.reset(new State(settings.density_policy));
        auto& s=*result->state_;
        s.input=&input; s.cell=&cell; s.points=&points; s.layout=&layout; s.grid=grid; s.settings=settings;
        s.n=layout.get_global_row_size(); s.nb=layout.get_wfc_global_nbands();
        s.geometry_key=geometry(cell); s.descriptor_key=layout_key(layout); s.k=points.kvec_d;
        s.version=initial_source_version; s.frame_epoch=frame_epoch;
    },"Cannot allocate PT runtime owner");
    uniform(result->state_->geometry_key);
    std::vector<double> k_metadata;
    for(const auto& k:points.kvec_d) { append(k_metadata,k); }
    uniform(k_metadata);
    OutputDensityHProbeOptions options;
    options.measurement_enabled=true; options.require_supported=true; options.write_diagnostics=false;
    result->state_->probe=OutputDensityHProbe::create_collective(input,cell,false,false,"",options);
    return result;
}

void PtCompensationRuntime::capture_iteration(const Charge& charge,const elecstate::Potential& potential,
    hamilt::HamiltLCAO<Complex,double>& hamiltonian,const elecstate::TDFieldManager& fields,
    const ModuleGint::GintInfo* current_grid,const int step,const int iteration)
{
    auto& s=*state_;
    try
    {
        require_all(!s.terminal && step>=0 && iteration>0 && s.version<std::numeric_limits<unsigned long long>::max(),
            "PT capture after terminal failure or invalid clock");
        require_all(!s.pending || (s.pending->finished && !s.pending->report.ready_to_commit),"Unfinished PT trial/ticket before capture");
        require_all(current_grid!=nullptr,"PT capture has no current Gint owner");
        bool active_grid=false;
        local_work([&]() { active_grid=current_grid==&ModuleGint::Gint::get_gint_info(); },
            "Cannot inspect current PT Gint owner");
        require_all(active_grid,"PT capture received a nonactive/stale Gint address");
        // before_scf may replace Gint/Hamilt at an MD boundary. Nothing below
        // may dereference an old Gint pointer. Private Charge/HContainer and
        // probe trial destructors own arrays and borrow PW/layout only.
        std::unique_ptr<Bundle> previous = std::move(s.pending);
        s.grid=current_grid;
        if(s.accepted) { s.accepted->reference.grid=nullptr; }
        const int expected=s.accepted?s.accepted->report.electronic_step+1:0;
        require_all(step==expected && fields.current_step()==step && fields.gauge()==2,"PT capture is not next accepted arrival");
        uniform(std::vector<int>{step,iteration});
        validate_context(s);
        if(s.accepted)
        {
            s.accepted->source.validate_context(*s.cell);
            require_all(charge.rhopw==s.accepted->source.reference_charge().rhopw,"PT PW owner replaced");
        }
        std::unique_ptr<Bundle> b;
        std::vector<double> charge_before;
        local_work([&]() {
            b.reset(new Bundle(s.settings.density_policy));
            b->fields=&fields; b->potential_owner=&potential; b->h_au=fields.dt_ha();
            b->report.electronic_step=step; b->report.scf_iteration=iteration;
            b->report.action_policy=s.settings.stage.affine.action_policy;
            b->report.evaluation=s.settings.evaluation;
            b->report.model_stage_tolerance=s.settings.model_stage_tolerance;
            b->report.inner_map_tolerance = s.settings.midpoint.map_tolerance;
            b->report.inner_equation_tolerance = s.settings.midpoint.equation_tolerance;
            b->report.inner_gram_tolerance = s.settings.midpoint.gram_tolerance;
            b->report.input_source_version=s.version+1; b->report.accepted_source_version=s.version;
            b->time_right=step*b->h_au; b->time_left=step==0?0:(step-1)*b->h_au;
            if(!std::isfinite(b->h_au) || b->h_au<=0 || !std::isfinite(b->time_right))
                { throw std::invalid_argument("Invalid PT atomic-unit timestep"); }
            if(potential.get_ucell()!=s.cell || potential.get_rho_basis()!=charge.rhopw)
                { throw std::invalid_argument("PT Potential/Charge/cell owners differ"); }
            if(!charge.rhopw || charge.nspin!=1 || charge.nrxx<=0 || charge.ngmc<=0
                || charge.nrxx!=charge.rhopw->nrxx || charge.ngmc!=charge.rhopw->npw
                || !charge.rho || !charge.rho[0] || !charge.rhog || !charge.rhog[0]
                || !charge.rho_core || !charge.rhog_core)
                { throw std::invalid_argument("PT input Charge shape/storage is invalid"); }
            inspect_producer(potential,hamiltonian,fields,*s.input);
            charge_before=charge_values(charge);
            if(step==0) { b->a_left=fields.A_state_ha(); b->a_right=b->a_left; }
            else
            {
                b->a_left=fields.A_left_ha(); b->a_right=fields.A_state_ha();
                const double middle=(step-.5)*b->h_au;
                b->report.physical_midpoint=arrival_point(fields,middle);
                b->report.physical_right=arrival_point(fields,b->time_right);
                b->report.physical_right.vector_potential_ha=b->a_right;
                if(&fields!=s.accepted->fields || !same(b->a_left,s.accepted->a_right)
                    || b->time_left!=s.accepted->time_right || b->h_au!=s.accepted->h_au)
                    { throw std::invalid_argument("PT accepted coefficient frame is not the arrival left anchor"); }
            }
        },"Cannot prepare actual PT source capture");
        uniform(std::vector<double>{b->h_au,b->time_left,b->time_right});
        std::vector<double> interval_metadata;
        append(interval_metadata,b->a_left); append(interval_metadata,b->a_right);
        append(interval_metadata,fields.efield_ha());
        append_point(interval_metadata,b->report.physical_midpoint); append_point(interval_metadata,b->report.physical_right);
        bool interval_finite=true;
        for(const double value:interval_metadata) { interval_finite=interval_finite && std::isfinite(value); }
        require_all(interval_finite,"PT nonfinite field/interval metadata");
        uniform(interval_metadata);
        std::vector<double> fixed;
        local_work([&]() {
            const int nrxx=charge.nrxx;
            if(nrxx<=0 || !potential.get_fixed_v() || potential.get_eff_v().nc!=nrxx || potential.get_eff_v().nr!=1)
                { throw std::invalid_argument("Invalid PT actual potential shape"); }
            fixed.assign(potential.get_fixed_v(),potential.get_fixed_v()+nrxx);
        },"Cannot copy actual fixed PT potential");
        elecstate::InputPotentialStamp stamp;
        stamp.electronic_step=step; stamp.scf_iteration=iteration; stamp.time_au=b->time_right;
        stamp.frame=std::string("pt-native-R-")+std::to_string(s.frame_epoch);
        stamp.source_version=std::to_string(b->report.input_source_version);
        const auto pp=elecstate::DensitySnapshotPseudopotential::NormConserving;
        validate_candidate_pbe_delta_hr_reference(*s.input,*s.cell,false,charge,*hamiltonian.getHR(),s.grid);
        b->source=elecstate::capture_pbe_input_potential_snapshot(charge,potential.get_eff_v(),fixed,*s.cell,pp,0,stamp,s.settings.source_hxc_tolerance);
        // Rebuild the ACTUAL producer from the same unchanged Vin/rho_in.
        hamiltonian.refresh(true);
        hamiltonian.updateHk(0);
        local_work([&]() {
            b->h=copy_hr(*hamiltonian.getHR()); b->s=copy_hr(*hamiltonian.getSR());
            b->d=hamiltonian.copy_shg_field_connection(); b->cache=hamiltonian.shg_field_cache_snapshot();
            const auto visited_cache=inspect_producer(potential,hamiltonian,fields,*s.input);
            if(!b->cache.available || b->cache.generation==0 || !b->cache.cache_owner
                || b->cache.assembled_hr_owner!=hamiltonian.getHR() || !same(b->cache.electric_field_ha,fields.efield_ha()))
                { throw std::invalid_argument("PT actual field cache is stale or belongs to another producer"); }
            if(!visited_cache.available || visited_cache.cache_owner!=b->cache.cache_owner
                || visited_cache.assembled_hr_owner!=b->cache.assembled_hr_owner || visited_cache.generation!=b->cache.generation
                || !same(visited_cache.electric_field_ha,b->cache.electric_field_ha))
                { throw std::invalid_argument("PT bound field observer is not the actual traversed TD node"); }
            if(charge_values(charge)!=charge_before) { throw std::invalid_argument("PT producer changed input Charge/cache"); }
            const auto& copied=b->source.effective_potential_ry();
            const auto& now=potential.get_eff_v();
            if(now.nr!=copied.nr || now.nc!=copied.nc || !std::equal(now.c,now.c+now.nr*now.nc,copied.c)
                || !std::equal(fixed.begin(),fixed.end(),potential.get_fixed_v()))
                { throw std::invalid_argument("PT producer changed actual input potential"); }
            if(s.accepted)
            {
                unchanged_hr(*b->s,*s.accepted->s);
                for(int j=0;j<3;++j) { unchanged_hr(*b->d[j],*s.accepted->d[j]); }
            }
            if(fields.current_step()!=step) { throw std::invalid_argument("PT field clock advanced during capture"); }
            bind_reference(*b,s);
            if(s.accepted)
            {
                b->reference.full_weights=s.accepted->reference.full_weights;
                b->reference.selected=s.accepted->reference.selected;
            }
        },"Actual PT producer aftercheck failed");
        const bool reuse_guess = previous && previous->report.inner_solved
            && previous->report.electronic_step==step && previous->report.scf_iteration==iteration-1;
        const int reuse_metadata = reuse_guess ? 1 : 0;
        uniform(std::vector<int>{reuse_metadata});
        if(reuse_guess)
        {
            local_work([&]() {
                std::vector<double> old_point;
                std::vector<double> new_point;
                append_point(old_point,previous->report.physical_midpoint);
                append_point(new_point,b->report.physical_midpoint);
                const auto& old_weights=previous->reference.full_weights;
                const auto& new_weights=b->reference.full_weights;
                if(previous->fields!=b->fields || previous->h_au!=b->h_au
                    || previous->time_left!=b->time_left || previous->time_right!=b->time_right
                    || !same(previous->a_left,b->a_left) || !same(previous->a_right,b->a_right)
                    || previous->report.input_source_version!=b->report.input_source_version
                    || previous->reference.selected!=b->reference.selected || old_point!=new_point
                    || old_weights.nr!=new_weights.nr || old_weights.nc!=new_weights.nc
                    || !std::equal(old_weights.c,old_weights.c+old_weights.nr*old_weights.nc,new_weights.c)
                    || previous->right_q.size()!=s.k.size())
                    { throw std::invalid_argument("PT same-step initial guess frame/occupation mismatch"); }
                if (uses_orbital_source(s.settings.evaluation))
                {
                    b->interaction = std::move(previous->interaction);
                    b->interaction->right_metrics.clear();
                    if (b->interaction->coupled)
                    {
                        auto& stage = *b->interaction->coupled;
                        stage.midpoint_trial = std::move(stage.next_midpoint);
                    }
                }
                else
                {
                    b->initial_guess=std::move(previous->right_q);
                    b->report.initial_guess_used=true;
                    b->report.initial_guess_iteration=previous->report.scf_iteration;
                }
                b->single_stage=std::move(previous->single_stage);
                if(s.settings.evaluation==PtCompensationEvaluation::AuditedModel)
                {
                    b->model.source=std::move(previous->model.source);
                    b->model.generator=std::move(previous->model.generator);
                    b->model.calibrated=previous->model.calibrated;
                    b->report.model_seed_step=step;
                    b->report.model_seed_iteration=previous->report.scf_iteration;
                }
            },"Cannot retain the immediately previous same-step PT candidate");
        }
        if(step>0 && s.settings.evaluation==PtCompensationEvaluation::AuditedModel && !reuse_guess)
        {
            local_work([&]() {
                b->model.generator.resize(s.k.size(),Matrix(static_cast<std::size_t>(s.n)*s.n,Complex(0,0)));
                if(!s.accepted->model.measured_generator.empty())
                {
                    b->model.generator=s.accepted->model.measured_generator;
                    b->report.model_seed_step=s.accepted->report.electronic_step;
                    b->report.model_seed_iteration=s.accepted->report.scf_iteration;
                }
            },"Cannot seed PT model from the last accepted bundle");
        }
        validate_candidate_pbe_delta_hr_reference(*s.input,*s.cell,false,b->source.reference_charge(),*b->h,s.grid);
        s.probe->capture(b->source.effective_potential_ry(),s.grid,step,iteration);
        b->report.source_hxc_residual=b->source.normalized_hxc_residual(); b->report.source_captured=true;
        s.pending=std::move(b);
    }
    catch(...) { s.terminal=true; throw; }
}

const PtCompensationIterationReport& PtCompensationRuntime::solve_arrival(const ModuleBase::matrix& weights)
{
    auto& s=*state_;
    try
    {
        require_all(!s.terminal && s.accepted && s.pending && !s.pending->finished && !s.pending->report.inner_solved,
            "PT solve lacks a fresh captured arrival");
        auto& b=*s.pending;
        require_all(weights.nr==b.reference.full_weights.nr && weights.nc==b.reference.full_weights.nc,"PT RT weights shape changed");
        require_all(std::equal(weights.c,weights.c+weights.nr*weights.nc,b.reference.full_weights.c),"PT RT occupations changed");
        validate_context(s); b.source.validate_context(*s.cell);
        AllKPtBlocks qleft(s.k.size());
        std::vector<int> occupied;
        int tag=100;
        AllKCandidateStagePoint left_point;
        local_work([&]() {
            if(b.fields->current_step()!=b.report.electronic_step || !same(b.fields->A_left_ha(),b.a_left)
                || !same(b.fields->A_state_ha(),b.a_right)) { throw std::invalid_argument("PT field interval changed before solve"); }
            left_point=arrival_point(*b.fields,b.time_left);
            left_point.vector_potential_ha=b.a_left;
        },"Cannot query the frozen PT arrival left endpoint");
        for(std::size_t k=0;k<s.k.size();++k)
        {
            const auto cglobal=replicate(s,s.nb,s.accepted->full_c[k],true,tag);
            const auto root=metric_at(s,b,left_point,k,tag);
            const int m=b.reference.selected[k].size(); occupied.push_back(m);
            Matrix selected(static_cast<std::size_t>(s.n)*m);
            for(int col=0;col<m;++col) for(int row=0;row<s.n;++row)
                { selected[row+s.n*col]=cglobal[row+s.n*b.reference.selected[k][col]]; }
            local_work([&]() { qleft[k]=product(s.n,m,root.derivatives[0],selected); },"Cannot form accepted Euclidean PT left state");
        }
        const bool interaction = uses_orbital_source(s.settings.evaluation);
        AllKPtMidpointResult solved;
        if (interaction)
        {
            prepare_interaction_interval(s, b, *s.accepted, left_point, qleft, occupied);
            solved.endpoint.resize(s.k.size());
        }
        else
        {
            solved = solve_pt_interval(s, b, qleft, occupied, tag);
        }
        AllKPtBlocks cright(s.k.size());
        local_work([&]() { b.ekb.create(s.k.size(),s.nb); },"Cannot allocate PT endpoint band energies");
        std::unique_ptr<Hr> zero_delta;
        local_work([&]() { zero_delta.reset(new Hr(*b.h)); },"Cannot allocate PT endpoint value topology");
        for(std::size_t k=0;k<s.k.size();++k)
        {
            Matrix physical_overlap;
            auto root=metric_at(s,b,b.report.physical_right,k,tag,&physical_overlap);
            CandidateBsNativeValue native;
            local_work([&]() {
                const auto frame=frame_for(s,b.report.physical_right,k);
                native=candidate_bs_native_value(*b.h,*b.s,b.reference.field_connection,*zero_delta,
                    b.reference.captured_hr_source,b.cache,frame);
            },"Cannot form actual PT right-time coefficient/energy source");
            const auto global_h=replicate(s,s.n,native.hamiltonian_ha,false,tag);
            local_work([&]() {
                if (b.report.orbital_predictor_nodes > 0)
                {
                    solved.endpoint[k] = std::move(b.interaction->coupled->predicted_endpoint.at(k));
                }
                else if (interaction)
                {
                    try
                    {
                        auto orbital_h = orbital_hamiltonian(s.n, global_h, root, s.settings.stage.generator_tolerance);
                        if (b.interaction->coupled)
                        {
                            project_stage_source(s, b, orbital_h);
                            auto& stage = *b.interaction->coupled;
                            auto trial = stage.steps[k].apply(stage.midpoint_source[k],orbital_h);
                            stage.next_midpoint[k] = std::move(trial.midpoint);
                            solved.endpoint[k] = std::move(trial.endpoint);
                        }
                        else
                        {
                            solved.endpoint[k] = b.interaction->steps[k].apply(orbital_h);
                        }
                    }
                    catch (const std::exception& error)
                    {
                        throw std::runtime_error("Orbital input H at step " + std::to_string(b.report.electronic_step)
                            + ", SCF iteration " + std::to_string(b.report.scf_iteration) + ", k (1-based) "
                            + std::to_string(k + 1) + ": " + error.what());
                    }
                }
                cright[k]=product(s.n,occupied[k],root.inverse_root,solved.endpoint[k]);
                measure_occupied_gram(s.n,occupied[k],cright[k],physical_overlap,b.report);
                if (interaction) b.interaction->right_metrics.push_back(std::move(root));
                const auto hc=product(s.n,occupied[k],global_h,cright[k]);
                for(int band=0;band<occupied[k];++band)
                {
                    Complex value=0;
                    for(int row=0;row<s.n;++row) { value+=std::conj(cright[k][row+s.n*band])*hc[row+s.n*band]; }
                    const double energy=2.0*value.real();
                    if(!std::isfinite(energy)) { throw std::invalid_argument("Nonfinite PT endpoint band energy"); }
                    b.ekb(k,b.reference.selected[k][band])=energy;
                }
            },"Cannot form selected right endpoint or its energies");
        }
        if (interaction && b.interaction->coupled && b.report.orbital_predictor_nodes == 0)
        {
            const auto& stage = *b.interaction->coupled;
            const auto r = orbital_residual(stage.next_midpoint,stage.midpoint_trial);
            b.report.midpoint_input_residual = r.max_scaled;
        }
        b.full_c=expand(s,b,cright); b.report.inner=std::move(solved.report); b.report.inner_solved=true;
        b.right_q=std::move(solved.endpoint);
        b.initial_guess.clear();
        return b.report;
    }
    catch(...) { s.terminal=true; throw; }
}

void PtCompensationRuntime::publish_trial(psi::Psi<Complex>& psi,ModuleBase::matrix& ekb) const
{
    auto& s=*state_;
    TerminalOnException terminal_guard(s.terminal);
    require_all(!s.terminal && s.pending && s.pending->report.inner_solved && !s.pending->finished,"No PT trial to publish");
    validate_psi(s,psi);
    const auto& b=*s.pending;
    require_all(ekb.nr==static_cast<int>(s.k.size()) && ekb.nc==s.nb,"PT target band energy shape");
    for(std::size_t k=0;k<s.k.size();++k)
    {
        for(int col=0;col<s.layout->ncol_bands;++col) for(int row=0;row<s.layout->nrow;++row)
            { psi(k,col,row)=b.full_c[k][row+s.layout->nrow*col]; }
        for(const int band:b.reference.selected[k]) { ekb(k,band)=b.ekb(k,band); }
    }
}

bool PtCompensationRuntime::finish_output(const Charge& output_charge,const elecstate::Potential& potential,
    const psi::Psi<Complex>& psi,const ModuleBase::matrix& weights,const bool converged,const bool oscillating,const int max_iterations)
{
    auto& s=*state_;
    try
    {
        require_all(!s.terminal && s.pending && !s.pending->finished,"Missing/repeated PT finish_output");
        auto& b=*s.pending;
        uniform(std::vector<int>{converged,oscillating,max_iterations});
        require_all(max_iterations>0 && &potential==b.potential_owner,"PT finish owner/max-iteration mismatch");
        validate_context(s); b.source.validate_context(*s.cell);
        b.report.density_converged=converged;
        require_all(!oscillating,"PT oscillating outer SCF cannot authorize acceptance");
        if(!converged || b.report.orbital_predictor_nodes > 0)
        {
            b.finished=true;
            require_all(!oscillating && b.report.scf_iteration<max_iterations,"PT outer SCF failed; force-save is forbidden");
            return false;
        }
        const bool seed=!s.accepted;
        if(!seed)
        {
            require_all(b.report.inner_solved,"PT outer acceptance has no complete inner solve");
            const auto actual=read_selected(s,b,psi);
            require_all(actual==b.full_c,"PT output Psi differs from its pending right endpoint");
            // Also check zero occupation columns, not merely selected values.
            validate_psi(s,psi);
            bool exact=true;
            for(std::size_t k=0;k<s.k.size();++k) for(int col=0;col<s.layout->ncol_bands;++col)
                for(int row=0;row<s.layout->nrow;++row) { exact=exact && psi(k,col,row)==b.full_c[k][row+s.layout->nrow*col]; }
            require_all(exact,"PT output contains unpropagated/nonzero unselected coefficients");
            require_all(weights.nr==b.reference.full_weights.nr && weights.nc==b.reference.full_weights.nc,"PT finish weights shape");
            require_all(std::equal(weights.c,weights.c+weights.nr*weights.nc,b.reference.full_weights.c),"PT finish occupations changed");
        }
        if(!seed && s.settings.evaluation==PtCompensationEvaluation::AuditedModel && !audit_model(s,b))
        {
            b.model.calibrated=false;
            b.model.generator=b.model.measured_generator;
            b.finished=true;
            require_all(b.report.scf_iteration<max_iterations,
                "PT model full-stage check failed at outer limit; nothing accepted");
            return false;
        }
        // This is the ACTUAL output density, including GS occupations at step0.
        // Future RT seed weights are never used to reconstruct GS closure.
        std::vector<double> fixed;
        local_work([&]() {
            if(potential.get_rho_basis()!=output_charge.rhopw || potential.get_ucell()!=s.cell)
                { throw std::invalid_argument("PT output density/potential context mismatch"); }
            if(output_charge.nrxx<=0 || !potential.get_fixed_v() || !potential.get_rho_basis()
                || output_charge.nrxx!=potential.get_rho_basis()->nrxx
                || potential.get_eff_v().nr!=1 || potential.get_eff_v().nc!=output_charge.nrxx)
                { throw std::invalid_argument("PT output potential shape/storage is invalid"); }
            fixed.assign(potential.get_fixed_v(),potential.get_fixed_v()+output_charge.nrxx);
        },"Cannot read actual PT output potential");
        auto stamp=b.source.stamp();
        const auto pp=elecstate::DensitySnapshotPseudopotential::NormConserving;
        auto output=elecstate::capture_pbe_input_potential_snapshot(output_charge,potential.get_eff_v(),fixed,*s.cell,pp,0,
            stamp,s.settings.source_hxc_tolerance);
        auto measured=s.probe->record_with_result(output.effective_potential_ry(),*b.h,s.grid,
            b.report.electronic_step,b.report.scf_iteration,true);
        require_all(measured.available && measured.delta_hr_ry!=nullptr && std::isfinite(measured.normalized_residual),"PT independent output H measurement unavailable");
        b.report.output_h_available=true; b.report.output_h_residual=measured.normalized_residual;
        if(measured.normalized_residual>s.settings.output_h_closure_limit)
        {
            b.finished=true;
            require_all(!oscillating && b.report.scf_iteration<max_iterations,"PT H closure failed at outer limit; force-save is forbidden");
            return false;
        }
        if (!seed && uses_orbital_source(s.settings.evaluation)
            && !verify_interaction_output(s, b, *measured.delta_hr_ry))
        {
            b.finished = true;
            require_all(b.report.scf_iteration < max_iterations,
                        "Orbital output-density endpoint equation failed at the outer limit");
            return false;
        }
        if(seed)
        {
            select_weights(b,s,weights);
            b.full_c=read_selected(s,b,psi); b.report.seed=true;
            // Validate the accepted seed Gram on its true S(Astate), without
            // changing C. Zero action requests only the pure affine Gram gate;
            // no artificial physical Hamiltonian/clock jet is claimed here.
            AllKCandidateStagePoint seed_point;
            seed_point.time_ha=b.time_right; seed_point.vector_potential_ha=b.a_right;
            int tag=300;
            for(std::size_t k=0;k<s.k.size();++k)
            {
                const auto full=replicate(s,s.nb,b.full_c[k],true,tag);
                Matrix physical_overlap;
                const auto root=metric_at(s,b,seed_point,k,tag,&physical_overlap);
                const int m=b.reference.selected[k].size();
                local_work([&]() {
                    Matrix selected(static_cast<std::size_t>(s.n)*m);
                    for(int col=0;col<m;++col) for(int row=0;row<s.n;++row)
                        { selected[row+s.n*col]=full[row+s.n*b.reference.selected[k][col]]; }
                    const auto q=product(s.n,m,root.derivatives[0],selected);
                    const Matrix zero(q.size(),Complex(0,0));
                    pt_affine_rhs(s.n,m,q,zero,s.settings.stage.affine);
                    measure_occupied_gram(s.n,m,selected,physical_overlap,b.report);
                },"PT GS seed has an invalid/dependent occupied Gram");
            }
        }
        b.finished=true; b.report.ready_to_commit=true;
        return true;
    }
    catch(...) { s.terminal=true; throw; }
}

unsigned long long PtCompensationRuntime::commit_accepted(const int step,const int iteration)
{
    auto& s=*state_;
    TerminalOnException terminal_guard(s.terminal);
    require_all(!s.terminal && s.pending && s.pending->finished && s.pending->report.ready_to_commit
        && s.pending->report.electronic_step==step && s.pending->report.scf_iteration==iteration
        && s.pending->report.input_source_version==s.version+1,"Invalid/repeated PT accepted commit");
    uniform(std::vector<int>{step,iteration});
    uniform(std::vector<unsigned long long>{s.version,s.pending->report.input_source_version});
    if(step>0 && s.settings.evaluation==PtCompensationEvaluation::AuditedModel)
    {
        const PtCompensationIterationReport& report=s.pending->report;
        require_all(report.model_full_checked && report.model_stage_max_scaled<=s.settings.model_stage_tolerance
            && report.model_stage_joint_scaled<=s.settings.model_stage_tolerance
            && s.pending->model.measured_generator.size()==s.k.size(),
            "PT model commit lacks a fresh complete-stage certificate");
    }
    // All storage/validation completed BEFORE this nonallocating final swap.
    if (step > 0 && uses_orbital_source(s.settings.evaluation))
    {
        require_all(s.pending->interaction && s.pending->interaction->history.last_step == step
                    && s.pending->report.interaction_output_checked && s.pending->report.inner.fresh_verified,
                    "Orbital history commit lacks a closed output-density endpoint");
        s.pending->interaction->steps.clear();
        s.pending->interaction->coupled.reset();
        s.pending->interaction->right_metrics.clear();
    }
    s.version=s.pending->report.input_source_version;
    s.pending->report.accepted_source_version=s.version;
    s.pending->report.ready_to_commit=false;
    s.pending->right_q.clear();
    s.pending->single_stage.clear();
    s.pending->initial_guess.clear();
    s.accepted.swap(s.pending);
    s.pending.reset();
    return s.version;
}
void PtCompensationRuntime::require_accepted_step(const int step) const
{
    auto& s=*state_;
    TerminalOnException terminal_guard(s.terminal);
    require_all(!s.terminal && s.accepted && !s.pending && s.accepted->report.electronic_step==step,
        "PT electronic step has no committed accepted endpoint");
    uniform(std::vector<unsigned long long>{s.version});
}
const PtCompensationIterationReport& PtCompensationRuntime::report() const
{
    if(state_->pending) { return state_->pending->report; }
    if(state_->accepted) { return state_->accepted->report; }
    throw std::logic_error("PT runtime has no iteration report");
}
unsigned long long PtCompensationRuntime::accepted_source_version() const { return state_->version; }
int PtCompensationRuntime::accepted_step() const { return state_->accepted?state_->accepted->report.electronic_step:-1; }
bool PtCompensationRuntime::failed() const { return state_->terminal; }
}
#endif
