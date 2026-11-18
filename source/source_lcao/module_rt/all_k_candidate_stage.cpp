#include "all_k_candidate_stage.h"

#ifdef __MPI
#include "actual_map_defect_parallel.h"
#include "all_k_candidate_phase_density_jet.h"
#include "candidate_bs_generator.h"
#include "candidate_density_hr_snapshot.h"
#include "fixed_ion_folding_jet.h"
#include "physical_generator_jet.h"
#include "selected_band_layout.h"
#include "source_base/parallel_reduce.h"
#include "source_base/module_external/blas_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_pot/density_potential_response.h"
#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_psi/psi.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = CandidateStageMatrix;
using Matrices = std::vector<Matrix>;
using Hr = hamilt::HContainer<double>;
void require_world(const bool valid,const char* message)
{
    int bad = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(bad);
    if (bad) { throw std::invalid_argument(message); }
}
template<typename Function>
void local_work(const Function& function,const char* message)
{
    int failed = 0;
    std::string detail;
    try { function(); }
    catch (const std::exception& error) { failed=1; detail=error.what(); }
    catch (...) { failed=1; detail="nonstandard local exception"; }
    Parallel_Reduce::reduce_max(failed);
    if (failed)
    {
        const std::string context = detail.empty() ? "failure on a peer rank" : detail;
        throw std::runtime_error(std::string(message)+": "+context);
    }
}
bool finite(const Matrix& matrix)
{
    for (const auto value : matrix)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) { return false; }
    }
    return true;
}
double norm(const Matrix& matrix)
{
    double result = 0;
    for (const auto value : matrix) { result = std::hypot(result,std::abs(value)); }
    if (!std::isfinite(result)) { throw std::invalid_argument("Stage norm overflow"); }
    return result;
}
double relative_difference(const Matrix& first,const Matrix& second)
{
    if (first.size()!=second.size()) { throw std::invalid_argument("Stage matrix shape changed"); }
    Matrix delta(first);
    for (std::size_t i=0;i<delta.size();++i) { delta[i]-=second[i]; }
    const double denominator = std::max(1.0,norm(first));
    const double residual = norm(delta)/denominator;
    if (!std::isfinite(residual)) { throw std::invalid_argument("Nonfinite stage consistency residual"); }
    return residual;
}
Matrix multiply(const int rows,const int inner,const int columns,const Matrix& left,const Matrix& right)
{
    if (left.size()!=static_cast<std::size_t>(rows)*inner || right.size()!=static_cast<std::size_t>(inner)*columns)
    {
        throw std::invalid_argument("Stage product shape mismatch");
    }
    Matrix out(static_cast<std::size_t>(rows)*columns);
    const Complex one(1,0);
    const Complex zero(0,0);
    BlasConnector::gemm_cm('N','N',rows,columns,inner,one,left.data(),rows,right.data(),inner,zero,out.data(),rows);
    if (!finite(out)) { throw std::invalid_argument("Nonfinite stage product"); }
    return out;
}
void add(Matrix& destination,const Matrix& source,const double factor)
{
    if (destination.size()!=source.size()) { throw std::invalid_argument("Stage sum shape mismatch"); }
    for (std::size_t i=0;i<source.size();++i) { destination[i]+=factor*source[i]; }
    if (!finite(destination)) { throw std::invalid_argument("Nonfinite stage sum"); }
}
double tangent_residual(const int n,const int m,const Matrix& q,const Matrix& v)
{
    Matrix gram(static_cast<std::size_t>(m)*m);
    const Complex one(1,0);
    const Complex zero(0,0);
    BlasConnector::gemm_cm('C','N',m,m,n,one,q.data(),n,v.data(),n,zero,gram.data(),m);
    Matrix defect(gram);
    for (int col=0;col<m;++col) for (int row=0;row<m;++row)
    {
        defect[row+static_cast<std::size_t>(m)*col] += std::conj(gram[col+static_cast<std::size_t>(m)*row]);
    }
    const double scale = norm(q)*norm(v);
    if (!std::isfinite(scale)) { throw std::invalid_argument("Stage tangent scale overflow"); }
    const double denominator = std::max(1.0,scale);
    const double residual = norm(defect)/denominator;
    if (!std::isfinite(residual)) { throw std::invalid_argument("Nonfinite stage tangent residual"); }
    return residual;
}
template<typename T>
void uniform(const std::vector<T>& values)
{
    require_world(values.size()<=static_cast<std::size_t>(std::numeric_limits<int>::max()),"Stage metadata count overflow");
    int count = static_cast<int>(values.size());
    int smallest = count;
    int largest = count;
    Parallel_Reduce::reduce_min(smallest);
    Parallel_Reduce::reduce_max(largest);
    require_world(smallest==largest,"Stage metadata lengths differ across ranks");
    std::vector<T> minimum(values.size());
    std::vector<T> maximum(values.size());
    Parallel_Reduce::reduce_comm(values.data(),minimum.data(),count,MPI_MIN,MPI_COMM_WORLD);
    Parallel_Reduce::reduce_comm(values.data(),maximum.data(),count,MPI_MAX,MPI_COMM_WORLD);
    require_world(minimum==maximum,"Stage metadata differs across ranks");
}
void append_vector(std::vector<double>& values,const ModuleBase::Vector3<double>& vector)
{
    values.insert(values.end(),{vector.x,vector.y,vector.z});
}
void append_string(std::vector<int>& values,const std::string& text)
{
    if (text.size()>static_cast<std::size_t>(std::numeric_limits<int>::max())) { throw std::invalid_argument("Stage label count overflow"); }
    values.push_back(static_cast<int>(text.size()));
    for (const unsigned char c : text) { values.push_back(c); }
}
CandidateBsFrame frame_for(const FrozenAllKCandidateReference& reference,const AllKCandidateStagePoint& point,const int k)
{
    CandidateBsFrame frame;
    frame.k_direct = reference.k_direct[k];
    frame.lattice = reference.cell->latvec;
    frame.lattice_scale = reference.cell->lat0;
    frame.evaluation_time_ha = point.time_ha;
    frame.vector_potential = point.vector_potential_ha;
    frame.electric_field = point.electric_field_ha;
    frame.field_first = point.field_first_ha;
    frame.field_second = point.field_second_ha;
    frame.local_rows = reference.layout->nrow;
    frame.local_columns = reference.layout->ncol;
    frame.hk_type = 1;
    return frame;
}
enum class StageRequest { Full, FullWithGenerator, PtVelocity, OrbitalHamiltonian };

void preflight(const FrozenAllKCandidateReference& reference,const AllKCandidateStagePoint& point,
               const Matrices& q,const double h,const int first_tag,const AllKCandidateStageSettings& settings,
               StageRequest request, bool have_metrics)
{
    bool pointers = reference.input && reference.cell && reference.grid && reference.layout && reference.source
        && reference.h_reference_ry && reference.overlap_r && reference.field_cache && reference.captured_hr_source;
    for (const auto* d : reference.field_connection) { pointers = pointers && d; }
    require_world(pointers,"Missing all-k stage reference owner");
    require_world(reference.source->has_value(),"Empty all-k stage source snapshot");
    const auto& source = reference.source->reference_charge();
    validate_candidate_pbe_delta_hr_reference(*reference.input,*reference.cell,false,source,*reference.h_reference_ry,reference.grid);
    reference.source->validate_context(*reference.cell);
    validate_candidate_density_policy(reference.density_policy,reference.target_nelec);
    const int n = reference.layout->get_global_row_size();
    const int nb = reference.layout->get_wfc_global_nbands();
    const std::size_t nk = reference.k_direct.size();
    const int maximum = std::numeric_limits<int>::max();
    bool valid = reference.h_reference_ry->get_paraV()==reference.layout
        && n>0 && nb>0 && n<=maximum/n && n<=maximum/nb && nk>0
        && nk<=static_cast<std::size_t>(maximum/10) && first_tag>=0
        && nk<=static_cast<std::size_t>((maximum-first_tag)/10)
        && nk<=static_cast<std::size_t>(maximum)/(static_cast<std::size_t>(nb)+3)
        && nk<=static_cast<std::size_t>(maximum)/(static_cast<std::size_t>(n)+4)
        && reference.full_weights.nr==nk && reference.full_weights.nc==nb
        && reference.selected.size()==nk && q.size()==nk
        && reference.layout->nrow>0 && reference.layout->ncol>0 && reference.layout->ncol_bands>0
        && reference.layout->desc_wfc[2]==n && reference.layout->desc_wfc[3]==nb
        && reference.layout->desc_wfc[4]>0 && reference.layout->desc_wfc[5]>0
        && reference.layout->dim0>0 && reference.layout->dim1>0
        && std::isfinite(h) && h>0 && std::isfinite(h*h);
    if (valid)
    {
        for (std::size_t k=0;k<nk;++k)
        {
            const auto& bands = reference.selected[k];
            valid = valid && !bands.empty() && bands.size()<=static_cast<std::size_t>(n)
                && q[k].size()==static_cast<std::size_t>(n)*bands.size() && finite(q[k]);
            std::vector<int> seen(nb,0);
            double occupied_weight = 0;
            for (const int band : bands)
            {
                if (band<0 || band>=nb || seen[band]) { valid=false; break; }
                seen[band]=1;
                const double weight = reference.full_weights(k,band);
                valid = valid && std::isfinite(weight) && weight>0;
                if (occupied_weight==0) { occupied_weight=weight; }
                valid = valid && weight==occupied_weight;
            }
            for (int band=0;band<nb;++band)
            {
                const double weight = reference.full_weights(k,band);
                valid = valid && std::isfinite(weight) && weight>=0 && ((weight>0)==(seen[band]!=0));
            }
        }
    }
    const auto& cache = *reference.field_cache;
    valid = valid && cache.available && cache.generation>0 && cache.cache_owner
        && cache.assembled_hr_owner==reference.captured_hr_source;
    const bool valid_affine_policy = settings.affine.action_policy == PtAffineActionPolicy::StrictRawCompatible
        || settings.affine.action_policy == PtAffineActionPolicy::GeneralAmbient;
    valid = valid && valid_affine_policy;
    require_world(valid,"Invalid stage Q/selection/weights/layout/cache or controls");
    std::vector<int> integers{n,nb,static_cast<int>(nk),first_tag,static_cast<int>(reference.density_policy),
                              static_cast<int>(request),static_cast<int>(have_metrics)};
    integers.push_back(static_cast<int>(settings.affine.action_policy));
    const auto& stamp = reference.source->stamp();
    integers.push_back(stamp.electronic_step);
    integers.push_back(stamp.scf_iteration);
    append_string(integers,stamp.frame);
    append_string(integers,stamp.source_version);
    std::vector<double> scalars{h,reference.target_nelec,point.time_ha,stamp.time_au,
        settings.metric.eigenvalue_floor,settings.metric.hermitian_tolerance,settings.metric.residual_tolerance,
        settings.affine.minimum_rcond,settings.affine.action_tolerance,settings.affine.solve_tolerance,
        settings.affine.horizontal_tolerance,settings.generator_tolerance,settings.consistency_tolerance,settings.tangent_tolerance};
    append_vector(scalars,point.vector_potential_ha);
    append_vector(scalars,point.electric_field_ha);
    append_vector(scalars,point.field_first_ha);
    append_vector(scalars,point.field_second_ha);
    append_vector(scalars,cache.electric_field_ha);
    for (std::size_t k=0;k<nk;++k)
    {
        integers.push_back(static_cast<int>(reference.selected[k].size()));
        integers.insert(integers.end(),reference.selected[k].begin(),reference.selected[k].end());
        append_vector(scalars,reference.k_direct[k]);
        for (int band=0;band<nb;++band) { scalars.push_back(reference.full_weights(k,band)); }
    }
    bool finite_scalars = true;
    for (const double value : scalars) { finite_scalars=finite_scalars && std::isfinite(value); }
    const double positive_controls[] = {settings.metric.eigenvalue_floor,settings.metric.hermitian_tolerance,
        settings.metric.residual_tolerance,settings.generator_tolerance,settings.consistency_tolerance,settings.tangent_tolerance};
    for (const double value : positive_controls) { finite_scalars=finite_scalars && value>0; }
    finite_scalars = finite_scalars && settings.generator_tolerance<1;
    const double affine_controls[] = {settings.affine.minimum_rcond,settings.affine.action_tolerance,
        settings.affine.solve_tolerance,settings.affine.horizontal_tolerance};
    for (const double value : affine_controls) { finite_scalars=finite_scalars && value>0 && value<1; }
    require_world(finite_scalars,"Invalid stage point/settings metadata");
    uniform(integers);
    uniform(scalars);
    const std::vector<unsigned long long> generation{static_cast<unsigned long long>(cache.generation)};
    uniform(generation);
}
Matrix replicate(const FrozenAllKCandidateReference& reference,const int rows,const int columns,
                 const Matrix& local,std::array<int,9> descriptor,int& tag,AllKCandidateStageReport& report)
{
    auto global = replicate_rt_matrix(*reference.layout,rows,columns,local,descriptor,tag);
    ++tag;
    ++report.matrix_replications;
    return global;
}
Matrices agreed_q(const FrozenAllKCandidateReference& reference,const Matrices& input,int& tag,AllKCandidateStageReport& report)
{
    const int n = reference.layout->get_global_row_size();
    Matrices result(input);
    for (std::size_t k=0;k<input.size();++k)
    {
        const int m = static_cast<int>(reference.selected[k].size());
        const std::array<int,9> descriptor{{1,reference.layout->blacs_ctxt,n,m,n,m,0,0,n}};
        auto agreed = replicate(reference,n,m,input[k],descriptor,tag,report);
        require_world(agreed==input[k],"All-k stage Q replicas disagree with the BLACS owner");
        result[k]=std::move(agreed);
    }
    return result;
}
CandidateCoefficientBlocks expand(const FrozenAllKCandidateReference& reference,const Matrices& packed)
{
    const auto& layout = *reference.layout;
    const int n = layout.get_global_row_size();
    const int nb = layout.get_wfc_global_nbands();
    CandidateCoefficientBlocks local(packed.size(),Matrix(static_cast<std::size_t>(layout.nrow)*layout.ncol_bands,Complex(0,0)));
    for (std::size_t k=0;k<packed.size();++k)
    {
        Matrix full(static_cast<std::size_t>(n)*nb,Complex(0,0));
        Matrix private_packed(packed[k]);
        Parallel_Orbitals packed_layout;
        const int m = static_cast<int>(reference.selected[k].size());
        selected_band_layout(layout,n,m,packed_layout);
        transfer_selected_bands(layout,packed_layout,reference.selected[k],full.data(),private_packed.data(),false,true);
        // Use the WFC descriptor, not the square-basis column-index table.
        const int block = layout.desc_wfc[5];
        const int source = layout.desc_wfc[7];
        for (int band=0;band<nb;++band)
        {
            const int global_block = band/block;
            const int owner = (global_block+source)%layout.dim1;
            if (owner!=layout.get_coord_col()) { continue; }
            const int local_band = (global_block/layout.dim1)*block+band%block;
            if (local_band<0 || local_band>=layout.ncol_bands) { throw std::invalid_argument("Stage WFC local band extent mismatch"); }
            for (int row=0;row<layout.nrow;++row)
            {
                const int global_row = layout.local2global_row(row);
                local[k][static_cast<std::size_t>(local_band)*layout.nrow+row] = full[static_cast<std::size_t>(band)*n+global_row];
            }
        }
    }
    return local;
}
std::unique_ptr<OutputDensityHProbe> make_probe(const FrozenAllKCandidateReference& reference)
{
    OutputDensityHProbeOptions options;
    options.measurement_enabled=true;
    options.require_supported=true;
    options.write_diagnostics=false;
    return OutputDensityHProbe::create_collective(*reference.input,*reference.cell,false,false,"",options);
}
std::unique_ptr<Hr> integrate(OutputDensityHProbe& probe,const FrozenAllKCandidateReference& reference,
                              const ModuleBase::matrix& anchor,const ModuleBase::matrix& value,
                              AllKCandidateStageReport& report)
{
    const auto& stamp = reference.source->stamp();
    probe.capture(anchor,reference.grid,stamp.electronic_step,stamp.scf_iteration);
    auto result = probe.record_with_result(value,*reference.h_reference_ry,reference.grid,
                                           stamp.electronic_step,stamp.scf_iteration,true);
    // This is PRIVATE integration completion, never SCF acceptance/history.
    require_world(result.available && result.delta_hr_ry!=nullptr,"Stage private potential integral unavailable");
    ++report.potential_integrations;
    return std::move(result.delta_hr_ry);
}
std::array<int,9> native_descriptor(const FrozenAllKCandidateReference& reference)
{
    std::array<int,9> result;
    std::copy(reference.layout->desc,reference.layout->desc+9,result.begin());
    result[8]=std::max(1,reference.layout->nrow); // assembler outputs contiguous local columns.
    return result;
}

AllKCandidateStageResult evaluate_stage(
    const FrozenAllKCandidateReference& reference,const AllKCandidateStagePoint& point,
    const Matrices& global_q,const double h,const int first_call_index,const AllKCandidateStageSettings& settings,
    StageRequest request, std::vector<MetricRootJet>* primal_metrics, Matrices* source_matrices)
{
    const bool have_metrics = primal_metrics && !primal_metrics->empty();
    preflight(reference,point,global_q,h,first_call_index,settings,request,have_metrics);
    AllKCandidateStageResult result;
    int tag = first_call_index;
    const int n = reference.layout->get_global_row_size();
    const std::size_t nk = reference.k_direct.size();
    const auto q = agreed_q(reference,global_q,tag,result.report);
    const auto descriptor = native_descriptor(reference);
    const auto& source = reference.source->reference_charge();
    const auto& cell = *reference.cell;
    const auto& input = *reference.input;
    const auto& layout = *reference.layout;
    std::vector<CandidateBsNativeValue> source_values(nk);
    std::vector<CandidateBsFrame> frames;
    local_work([&]() {
        frames.resize(nk);
        for (std::size_t k=0;k<nk;++k)
        {
            frames[k] = frame_for(reference,point,static_cast<int>(k));
        }
        if (!have_metrics)
        {
            Hr zero_delta(*reference.h_reference_ry);
            source_values = candidate_bs_native_value(*reference.h_reference_ry,*reference.overlap_r,
                reference.field_connection,zero_delta,reference.captured_hr_source,*reference.field_cache,frames);
            result.metric.resize(nk);
        }
    },"Invalid all-k stage native source/cache/frame before density evaluation");
    std::vector<std::array<Matrix,4>> overlap(nk);
    if (!have_metrics)
    {
        for (std::size_t k=0;k<nk;++k)
        {
            for (int order=0;order<4;++order)
            {
                overlap[k][order] = replicate(reference,n,n,source_values[k].overlap[order],descriptor,tag,result.report);
            }
        }
    }
    const auto& metrics = have_metrics ? *primal_metrics : result.metric;
    std::vector<InverseMetricRootJet> inverse(nk);
    Matrices c0(nk);
    local_work([&]() {
        for (std::size_t k=0;k<nk;++k)
        {
            if (!have_metrics)
            {
                result.metric[k] = metric_root_jet(n,overlap[k],settings.metric);
                if (request != StageRequest::OrbitalHamiltonian)
                {
                    inverse[k] = inverse_metric_root_jet(n,metrics[k].derivatives[0],metrics[k].derivatives[1],
                        metrics[k].derivatives[2],metrics[k].inverse_root,settings.generator_tolerance);
                }
            }
            const int m = static_cast<int>(reference.selected[k].size());
            c0[k] = multiply(n,n,m,metrics[k].inverse_root,q[k]);
        }
        result.full_c0 = expand(reference,c0);
    },"Cannot prepare current candidate metric and full local C0");
    std::vector<double> raw_primal_rho;
    auto primal = build_all_k_candidate_phase_density(input,cell,source,*reference.h_reference_ry,reference.grid,
        layout,reference.k_direct,reference.full_weights,result.full_c0,point.vector_potential_ha,
        reference.density_policy,reference.target_nelec,&raw_primal_rho);
    CandidatePrimalDensityView primal_view;
    primal_view.base = &primal;
    primal_view.raw_rho = &raw_primal_rho;
    primal_view.grid = reference.grid;
    ++result.report.density_integrations;
    const auto pp = elecstate::DensitySnapshotPseudopotential::NormConserving;
    const auto candidate_v = elecstate::evaluate_pbe_hxc_snapshot(*primal.charge,cell,pp,0);
    ModuleBase::matrix captured_hxc;
    ModuleBase::matrix zero_potential;
    local_work([&]() {
        captured_hxc = reference.source->effective_potential_ry();
        captured_hxc -= reference.source->fixed_potential_ry();
        zero_potential.create(1,source.nrxx,true);
    },"Cannot prepare captured Hxc anchor");
    auto probe = make_probe(reference);
    auto delta0 = integrate(*probe,reference,captured_hxc,candidate_v.hxc_ry,result.report);
    std::vector<CandidateBsNativeValue> primal_native(nk);
    local_work([&]() {
        primal_native = candidate_bs_native_value(*reference.h_reference_ry,*reference.overlap_r,
            reference.field_connection,*delta0,reference.captured_hr_source,*reference.field_cache,frames);
    },"Cannot assemble all-k current primal B0");
    Matrices b0(nk);
    for (std::size_t k=0;k<nk;++k)
    {
        b0[k] = replicate(reference,n,n,primal_native[k].hamiltonian_ha,descriptor,tag,result.report);
    }
    std::vector<CandidatePhysicalValue> physical(nk);
    local_work([&]() {
        if (source_matrices)
        {
            source_matrices->resize(nk);
        }
        if (request != StageRequest::OrbitalHamiltonian)
        {
            result.f.resize(nk);
            result.report.primal_affine.resize(nk);
        }
        for (std::size_t k=0;k<nk;++k)
        {
            physical[k] = candidate_physical_value(n,b0[k],metrics[k],settings.generator_tolerance);
            if (request == StageRequest::OrbitalHamiltonian)
            {
                auto& orbital_h = (*source_matrices)[k];
                orbital_h = std::move(physical[k].physical_value);
                // L acts on Q=S^(1/2) C. The orbital Hamiltonian is i L and
                // includes i (d/dt S^(1/2)) S^(-1/2) from the moving frame.
                for (auto& value : orbital_h)
                {
                    value *= Complex(0, 1);
                }
                continue;
            }
            if (source_matrices)
            {
                (*source_matrices)[k] = physical[k].physical_value;
            }
            const int m = static_cast<int>(reference.selected[k].size());
            const auto action = multiply(n,n,m,physical[k].physical_value,q[k]);
            auto rhs = pt_affine_rhs(n,m,q[k],action,settings.affine);
            result.f[k] = std::move(rhs.value);
            result.report.primal_affine[k] = rhs.report;
        }
    },"Current all-k primal F/PT construction failed");
    if (primal_metrics)
    {
        reference.source->validate_context(cell);
        if (!have_metrics)
        {
            primal_metrics->swap(result.metric);
        }
        return result;
    }
    Matrices clock_c1(nk);
    Matrices clock_c2(nk);
    local_work([&]() {
        for (std::size_t k=0;k<nk;++k)
        {
            const int m = static_cast<int>(reference.selected[k].size());
            clock_c1[k] = multiply(n,n,m,inverse[k].derivatives[1],q[k]);
            const auto moving_f = multiply(n,n,m,inverse[k].derivatives[0],result.f[k]);
            add(clock_c1[k],moving_f,1.0);
            clock_c2[k] = multiply(n,n,m,inverse[k].derivatives[2],q[k]);
            const auto first_f = multiply(n,n,m,inverse[k].derivatives[1],result.f[k]);
            add(clock_c2[k],first_f,2.0); // Q2=0: no physical trajectory acceleration.
        }
        result.full_clock_c1 = expand(reference,clock_c1);
        result.full_clock_c2 = expand(reference,clock_c2);
    },"Cannot build affine clock C1/C2");
    HybridFieldJet clock_field;
    clock_field.a_ha = point.vector_potential_ha;
    clock_field.e_ha = point.electric_field_ha;
    clock_field.e_dot_ha_per_au_time = point.field_first_ha;
    auto clock_density = build_all_k_candidate_phase_density_jet(input,cell,source,*reference.h_reference_ry,reference.grid,
        layout,reference.k_direct,reference.full_weights,result.full_c0,result.full_clock_c1,result.full_clock_c2,
        clock_field,reference.density_policy,reference.target_nelec,CandidatePhaseDensityOrder::Second,&primal_view);
    result.report.density_integrations += clock_density.gint_evaluations;
    const auto density_error = [&](const Charge& other) {
        double numerator = 0;
        double denominator = 0;
        for (int ir=0;ir<source.nrxx;++ir)
        {
            const double difference = primal.charge->rho[0][ir]-other.rho[0][ir];
            numerator += difference*difference;
            denominator += primal.charge->rho[0][ir]*primal.charge->rho[0][ir];
        }
        Parallel_Reduce::reduce_all(numerator);
        Parallel_Reduce::reduce_all(denominator);
        return std::sqrt(numerator)/std::max(1.0,std::sqrt(denominator));
    };
    result.report.primal_clock_density_residual = density_error(*clock_density.base.charge);
    const bool same_density = std::isfinite(result.report.primal_clock_density_residual)
        && result.report.primal_clock_density_residual<=settings.consistency_tolerance;
    require_world(same_density,"Primal and clock candidate base densities differ");
    const auto potential_jet = elecstate::evaluate_pbe_hxc_second_response(*clock_density.base.charge,
        clock_density.rho1,clock_density.rho2,cell,pp,0);
    auto h1 = integrate(*probe,reference,zero_potential,potential_jet.first.hxc_ry,result.report);
    auto h2 = integrate(*probe,reference,zero_potential,potential_jet.second.hxc_ry,result.report);
    const std::array<const Hr*,3> hxc{{delta0.get(),h1.get(),h2.get()}};
    std::vector<CandidateBsNativeJet> clock_native(nk);
    local_work([&]() {
        clock_native = candidate_bs_native_jet(*reference.h_reference_ry,*reference.overlap_r,
            reference.field_connection,hxc,reference.captured_hr_source,*reference.field_cache,frames);
        for (std::size_t k=0;k<nk;++k)
        {
            for (int order=0;order<4;++order)
            {
                const double residual = relative_difference(source_values[k].overlap[order],clock_native[k].overlap[order]);
                result.report.geometry_residual = std::max(result.report.geometry_residual,residual);
            }
        }
    },"Cannot assemble complete all-k clock B/S jet");
    Parallel_Reduce::reduce_max(result.report.geometry_residual);
    require_world(result.report.geometry_residual<=settings.consistency_tolerance,"Current stage clock geometry changed");
    std::vector<std::array<Matrix,3>> bclock(nk);
    for (std::size_t k=0;k<nk;++k) for (int order=0;order<3;++order)
    {
        bclock[k][order] = replicate(reference,n,n,clock_native[k].hamiltonian_ha[order],descriptor,tag,result.report);
    }
    std::vector<CandidatePhysicalGenerator> baseline(nk);
    result.a.resize(nk);
    result.b.resize(nk);
    result.report.clock_affine.resize(nk);
    local_work([&]() {
        for (std::size_t k=0;k<nk;++k)
        {
            baseline[k].metric = result.metric[k];
            baseline[k].generator = physical_generator_jet(n,result.metric[k].derivatives,result.metric[k].inverse_root,
                                                          bclock[k],settings.generator_tolerance);
            const auto& fjet = baseline[k].generator.physical_derivatives;
            const double residual = relative_difference(physical[k].physical_value,fjet[0]);
            result.report.primal_clock_generator_residual = std::max(result.report.primal_clock_generator_residual,residual);
            const int m = static_cast<int>(reference.selected[k].size());
            const auto action0 = multiply(n,n,m,fjet[0],q[k]);
            auto action1 = multiply(n,n,m,fjet[1],q[k]);
            const auto f0f = multiply(n,n,m,fjet[0],result.f[k]);
            add(action1,f0f,1.0);
            auto action2 = multiply(n,n,m,fjet[2],q[k]);
            const auto f1f = multiply(n,n,m,fjet[1],result.f[k]);
            add(action2,f1f,2.0);
            try
            {
                auto affine = pt_affine_second(n,m,q[k],result.f[k],action0,action1,action2,settings.affine);
                result.a[k] = std::move(affine.first);
                result.b[k] = std::move(affine.second);
                result.report.clock_affine[k] = affine.report;
            }
            catch (const std::exception& error)
            {
                // Failure-only context from the already evaluated clock jet.
                // No retry, projection, tolerance change or extra collective.
                std::ostringstream message;
                message << std::setprecision(17) << error.what()
                        << "; clock_k=" << k << " q_norm=" << norm(q[k])
                        << " f_norm=" << norm(result.f[k])
                        << " action0_norm=" << norm(action0)
                        << " action1_norm=" << norm(action1)
                        << " action2_norm=" << norm(action2);
                for (int order=0;order<3;++order)
                {
                    message << "; F" << order << "_norm=" << norm(fjet[order])
                            << " compatibility=" << baseline[k].generator.compatibility_residuals[order]
                            << " antihermitian=" << baseline[k].generator.antihermitian_residuals[order]
                            << " inverse=" << baseline[k].generator.inverse_derivative_residuals[order];
                }
                const std::string detail = message.str();
                throw std::runtime_error(detail);
            }
        }
    },"All-k affine clock action chain failed");
    Parallel_Reduce::reduce_max(result.report.primal_clock_generator_residual);
    require_world(result.report.primal_clock_generator_residual<=settings.consistency_tolerance,"Primal and clock F0 differ");
    Matrices fixed_c1(nk);
    CandidateCoefficientBlocks zero_c2;
    local_work([&]() {
        for (std::size_t k=0;k<nk;++k)
        {
            const int m = static_cast<int>(reference.selected[k].size());
            fixed_c1[k] = multiply(n,n,m,inverse[k].derivatives[0],result.a[k]);
        }
        result.full_fixed_time_c1 = expand(reference,fixed_c1);
        zero_c2 = result.full_c0;
        for (auto& values : zero_c2) { std::fill(values.begin(),values.end(),Complex(0,0)); }
    },"Cannot prepare unprojected fixed-time C1");
    HybridFieldJet fixed_field;
    fixed_field.a_ha = point.vector_potential_ha;
    fixed_field.e_ha = ModuleBase::Vector3<double>(0,0,0);
    fixed_field.e_dot_ha_per_au_time = ModuleBase::Vector3<double>(0,0,0);
    auto fixed_density = build_all_k_candidate_phase_density_jet(input,cell,source,*reference.h_reference_ry,reference.grid,
        layout,reference.k_direct,reference.full_weights,result.full_c0,result.full_fixed_time_c1,zero_c2,
        fixed_field,reference.density_policy,reference.target_nelec,CandidatePhaseDensityOrder::First,&primal_view);
    result.report.density_integrations += fixed_density.gint_evaluations;
    result.report.primal_fixed_density_residual = density_error(*fixed_density.base.charge);
    const bool same_fixed = std::isfinite(result.report.primal_fixed_density_residual)
        && result.report.primal_fixed_density_residual<=settings.consistency_tolerance;
    require_world(same_fixed,"Fixed-time direction uses a different candidate base density");
    const auto fixed_potential = elecstate::evaluate_pbe_hxc_response(*fixed_density.base.charge,fixed_density.rho1,cell,pp,0);
    auto fixed_hr = integrate(*probe,reference,zero_potential,fixed_potential.hxc_ry,result.report);
    Matrices local_fixed_b(nk);
    local_work([&]() {
        for (std::size_t k=0;k<nk;++k)
        {
            const auto frame = frame_for(reference,point,static_cast<int>(k));
            local_fixed_b[k] = candidate_fixed_time_delta_b(*fixed_hr,frame); // physical frame still contains real E.
        }
    },"Cannot fold fixed-time Hxc direction");
    Matrices global_fixed_b(nk);
    for (std::size_t k=0;k<nk;++k)
    {
        global_fixed_b[k] = replicate(reference,n,n,local_fixed_b[k],descriptor,tag,result.report);
    }
    result.ja.resize(nk);
    result.defect.resize(nk);
    result.modified.resize(nk);
    result.report.fixed_time_affine.resize(nk);
    result.report.defect_tangent_residual.resize(nk);
    result.report.modified_tangent_residual.resize(nk);
    Matrices corrected_c1(nk);
    local_work([&]() {
        for (std::size_t k=0;k<nk;++k)
        {
            const int m = static_cast<int>(reference.selected[k].size());
            const auto df = candidate_fixed_time_delta_f(n,baseline[k],global_fixed_b[k],settings.generator_tolerance);
            const auto& f0 = baseline[k].generator.physical_derivatives[0];
            const auto action0 = multiply(n,n,m,f0,q[k]);
            auto action1 = multiply(n,n,m,f0,result.a[k]);
            const auto dfq = multiply(n,n,m,df,q[k]);
            add(action1,dfq,1.0);
            auto affine = pt_affine_first(n,m,q[k],result.a[k],action0,action1,settings.affine);
            result.ja[k] = std::move(affine.first);
            result.report.fixed_time_affine[k] = affine.report;
            result.defect[k] = result.ja[k];
            for (auto& value : result.defect[k]) { value/=12.0; }
            add(result.defect[k],result.b[k],-1.0/24.0);
            result.modified[k] = result.f[k];
            add(result.modified[k],result.defect[k],-h*h);
            result.report.defect_tangent_residual[k] = tangent_residual(n,m,q[k],result.defect[k]);
            result.report.modified_tangent_residual[k] = tangent_residual(n,m,q[k],result.modified[k]);
            if (!std::isfinite(result.report.defect_tangent_residual[k])
                || !std::isfinite(result.report.modified_tangent_residual[k])
                || result.report.defect_tangent_residual[k]>settings.tangent_tolerance
                || result.report.modified_tangent_residual[k]>settings.tangent_tolerance)
            {
                throw std::invalid_argument("Current fullD/modified velocity is not Gram tangent");
            }
            corrected_c1[k] = multiply(n,n,m,inverse[k].derivatives[1],q[k]);
            const auto moving = multiply(n,n,m,inverse[k].derivatives[0],result.modified[k]);
            add(corrected_c1[k],moving,1.0);
        }
        result.full_corrected_c1 = expand(reference,corrected_c1);
    },"Fixed-time Ja/fullD action chain failed");
    reference.source->validate_context(cell);
    result.density = std::move(clock_density.base);
    return result;
}
} // namespace

AllKCandidateStageResult evaluate_all_k_candidate_stage(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    const Matrices& q, const double h, const int tag, const AllKCandidateStageSettings& settings)
{
    return evaluate_stage(reference, point, q, h, tag, settings, StageRequest::Full, nullptr, nullptr);
}

AllKCandidatePrimal prepare_all_k_candidate_primal(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    const double h, const int tag, const AllKCandidateStageSettings& settings)
{
    auto metrics = std::make_shared<std::vector<MetricRootJet>>();
    return [&reference, point, h, tag, settings, metrics](const Matrices& q) {
        return evaluate_stage(reference, point, q, h, tag, settings, StageRequest::PtVelocity, metrics.get(), nullptr).f;
    };
}

AllKOrbitalHamiltonian prepare_all_k_orbital_hamiltonian(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    const double h, const int tag, const AllKCandidateStageSettings& settings)
{
    auto metrics = std::make_shared<std::vector<MetricRootJet>>();
    return [&reference, point, h, tag, settings, metrics](const Matrices& q) {
        Matrices hamiltonians;
        evaluate_stage(reference, point, q, h, tag, settings, StageRequest::OrbitalHamiltonian,
                       metrics.get(), &hamiltonians);
        return hamiltonians;
    };
}

AllKCandidateStageResult evaluate_all_k_candidate_anchor(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    const Matrices& q, const double h, const int tag, const AllKCandidateStageSettings& settings,
    Matrices& generators)
{
    Matrices fresh;
    auto stage = evaluate_stage(reference, point, q, h, tag, settings, StageRequest::FullWithGenerator, nullptr, &fresh);
    generators.swap(fresh);
    return stage;
}
}
#endif
