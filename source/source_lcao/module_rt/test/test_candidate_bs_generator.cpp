#include "../candidate_bs_generator.h"
#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <gtest/gtest.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <memory>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using Vector = ModuleBase::Vector3<double>;
using Translation = ModuleBase::Vector3<int>;

Matrix add(const Matrix& a, const Matrix& b, const Complex weight)
{
    Matrix out(a);
    for (std::size_t i = 0; i < out.size(); ++i) { out[i] += weight * b[i]; }
    return out;
}
Matrix scale(const Matrix& a, const Complex weight)
{
    Matrix out(a);
    for (Complex& value : out) { value *= weight; }
    return out;
}
Matrix product(const Matrix& a, const Matrix& b)
{
    Matrix out(4);
    for (int j = 0; j < 2; ++j)
    {
        for (int i = 0; i < 2; ++i)
        {
            for (int k = 0; k < 2; ++k) { out[i + 2 * j] += a[i + 2 * k] * b[k + 2 * j]; }
        }
    }
    return out;
}
Matrix adjoint(const Matrix& a)
{
    return {std::conj(a[0]),std::conj(a[2]),std::conj(a[1]),std::conj(a[3])};
}
Matrix inverse(const Matrix& a)
{
    const Complex det = a[0] * a[3] - a[1] * a[2];
    return {a[3]/det,-a[1]/det,-a[2]/det,a[0]/det};
}
double norm(const Matrix& a)
{
    double out = 0.0;
    for (const Complex value : a) { out = std::hypot(out, std::abs(value)); }
    return out;
}
double distance(const Matrix& a, const Matrix& b)
{
    return norm(add(a, b, -1.0));
}

template <typename T> T convert(const Complex value);
template <> double convert<double>(const Complex value) { return value.real(); }
template <> Complex convert<Complex>(const Complex value) { return value; }

template <typename T>
std::unique_ptr<hamilt::HContainer<T>> make_blocks(const bool reverse)
{
    std::unique_ptr<hamilt::HContainer<T>> out(new hamilt::HContainer<T>(1));
    const int begin[] = {0,2};
    const std::array<int,3> order = reverse ? std::array<int,3>{{1,0,-1}} : std::array<int,3>{{-1,0,1}};
    for (const int sign : order)
    {
        hamilt::AtomPair<T> pair(0,0,sign,-sign,sign,begin,begin,1);
        out->insert_pair(pair);
    }
    out->allocate(nullptr,true);
    return out;
}

template <typename T>
void write_block(hamilt::HContainer<T>& container, const int sign, const Matrix& colmajor)
{
    auto& pair = container.get_atom_pair(0);
    const Translation r(sign,-sign,sign);
    const int index = pair.find_R(r);
    T* data = pair.get_pointer(index);
    for (int row = 0; row < 2; ++row)
    {
        for (int col = 0; col < 2; ++col) { data[2*row+col] = convert<T>(colmajor[row+2*col]); }
    }
}

template <typename T>
Matrix read_block(const hamilt::HContainer<T>& container, const int sign)
{
    const auto& pair = container.get_atom_pair(0);
    const Translation r(sign,-sign,sign);
    const int index = pair.find_R(r);
    const T* data = pair.get_pointer(index);
    return {data[0],data[2],data[1],data[3]};
}

template <typename T>
Matrix snapshot(const hamilt::HContainer<T>& container)
{
    Matrix out;
    for (const int sign : {-1,0,1})
    {
        const Matrix block = read_block(container,sign);
        out.insert(out.end(),block.begin(),block.end());
    }
    return out;
}

template <typename T>
class Fixture
{
  public:
    Fixture()
    {
        frame.k_direct = Vector(.13,-.09,.04);
        frame.lattice = ModuleBase::Matrix3(1.1,.2,-.1,-.3,.9,.1,.1,-.05,1.4);
        frame.lattice_scale = 2.7;
        frame.evaluation_time_ha = .7;
        frame.vector_potential = Vector(.23,-.14,.08);
        frame.electric_field = Vector(.18,.07,-.05);
        frame.field_first = Vector(.11,-.04,.03);
        frame.field_second = Vector(-.02,.05,.04);
        frame.local_rows = 2;
        frame.local_columns = 2;
        href = make_blocks<T>(false);
        overlap = make_blocks<T>(true);
        for (int j = 0; j < 3; ++j)
        {
            connection[j] = make_blocks<T>(j == 1);
            hxc[j] = make_blocks<double>(j != 1);
        }
        const Vector direct(1.0,-1.0,1.0);
        const Vector displacement = direct * frame.lattice * frame.lattice_scale;
        Matrix splus{.04,Complex(-.013,.003),Complex(.015,.007),.026};
        Matrix s0{1.8,Complex(.16,-.02),Complex(.16,.02),1.3};
        Matrix hplus{.09,Complex(-.018,.011),Complex(.035,-.014),-.04};
        Matrix h0{.8,Complex(.12,-.04),Complex(.12,.04),1.2};
        for (const int sign : {-1,0,1})
        {
            const Matrix s = sign == 0 ? s0 : (sign == 1 ? splus : adjoint(splus));
            const Matrix h = sign == 0 ? h0 : (sign == 1 ? hplus : adjoint(hplus));
            write_block(*overlap,sign,s);
            Matrix ref = scale(h,2.0);
            for (int j = 0; j < 3; ++j)
            {
                Matrix d = scale(s,-.5*sign*displacement[j]);
                if (sign == 0)
                {
                    const Matrix central{.03*(j+1),.01,.01,-.02*(j+1)};
                    d = central;
                }
                write_block(*connection[j],sign,d);
                ref = add(ref,d,2.0*reference_field[j]);
            }
            write_block(*href,sign,ref);
            for (int j = 0; j < 3; ++j)
            {
                const Matrix positive{.035*(j+1),-.012*(j+1),.018*(j+1),-.025*(j+1)};
                const Matrix central{.05*(j+1),.016,.016,-.03*(j+1)};
                const Matrix value = sign == 0 ? central : (sign == 1 ? positive : adjoint(positive));
                write_block(*hxc[j],sign,value);
            }
        }
        cache.available = true;
        cache.generation = 7;
        cache.electric_field_ha = reference_field;
        cache.cache_owner = connection[0].get(); // explicit algebra fixture, not producer provenance.
        cache.assembled_hr_owner = href.get();
    }
    module_rt::CandidateBsNativeJet evaluate() const
    {
        const std::array<const hamilt::HContainer<T>*,3> d{{connection[0].get(),connection[1].get(),connection[2].get()}};
        const std::array<const hamilt::HContainer<double>*,3> h{{hxc[0].get(),hxc[1].get(),hxc[2].get()}};
        return module_rt::candidate_bs_native_jet(*href,*overlap,d,h,href.get(),cache,frame);
    }
    // Independent primal block construction and explicit exponential folding.
    // No production folding/root/generator derivative code is used here.
    std::array<Matrix,3> primal(const double time) const
    {
        std::array<Matrix,3> out{{Matrix(4),Matrix(4),Matrix(4)}}; // B,S,Sdot
        const Vector e = frame.electric_field + frame.field_first*time + frame.field_second*(time*time/2.0);
        const Vector a = frame.vector_potential - frame.electric_field*time
            - frame.field_first*(time*time/2.0) - frame.field_second*(time*time*time/6.0);
        for (const int sign : {-1,0,1})
        {
            const Vector r(sign,-sign,sign);
            const Vector cart = r*frame.lattice*frame.lattice_scale;
            const double angle = 2.0*std::acos(-1.0)*(frame.k_direct*r) + a*cart;
            const Complex phase = std::exp(Complex(0,angle));
            const Matrix s = read_block(*overlap,sign);
            Matrix b = scale(read_block(*href,sign),.5);
            for (int j = 0; j < 3; ++j)
            {
                b = add(b,read_block(*connection[j],sign),e[j]-reference_field[j]);
            }
            b = add(b,read_block(*hxc[0],sign),.5);
            b = add(b,read_block(*hxc[1],sign),.5*time);
            b = add(b,read_block(*hxc[2],sign),.25*time*time);
            out[0] = add(out[0],b,phase);
            out[1] = add(out[1],s,phase);
            out[2] = add(out[2],s,Complex(0,-(e*cart))*phase);
        }
        return out;
    }
    module_rt::CandidateBsFrame frame;
    Vector reference_field{.04,-.02,.03};
    hamilt::ShgFieldCacheSnapshot cache;
    std::unique_ptr<hamilt::HContainer<T>> href;
    std::unique_ptr<hamilt::HContainer<T>> overlap;
    std::array<std::unique_ptr<hamilt::HContainer<T>>,3> connection;
    std::array<std::unique_ptr<hamilt::HContainer<double>>,3> hxc;
};

Matrix physical_primal(const std::array<Matrix,3>& primal)
{
    const Matrix& s = primal[1];
    const Matrix& sd = primal[2];
    const Complex det = s[0]*s[3]-s[1]*s[2];
    const Complex detd = sd[0]*s[3]+s[0]*sd[3]-sd[1]*s[2]-s[1]*sd[2];
    const Complex d = std::sqrt(det);
    const Complex dd = detd/(2.0*d);
    const Complex c = std::sqrt(s[0]+s[3]+2.0*d);
    const Complex cd = (sd[0]+sd[3]+2.0*dd)/(2.0*c);
    Matrix numerator(s);
    numerator[0] += d;
    numerator[3] += d;
    const Matrix r = scale(numerator,1.0/c);
    Matrix rd(sd);
    rd[0] += dd;
    rd[3] += dd;
    rd = add(scale(rd,1.0/c),r,-cd/c);
    const Matrix u = inverse(r);
    const Matrix left = product(u,primal[0]);
    return add(scale(product(left,u),Complex(0,-1)),product(rd,u),1.0);
}

Matrix native_to_column(const Matrix& values, const int layout)
{
    if (layout == 1) { return values; }
    return {values[0],values[2],values[1],values[3]};
}

template <typename T>
Matrix independent_fixed_delta_b(const Fixture<T>& fixture, const bool mixed_second)
{
    Matrix result(4);
    for (const int sign : {-1,0,1})
    {
        const Vector r(sign,-sign,sign);
        const Vector cart = r*fixture.frame.lattice*fixture.frame.lattice_scale;
        const double angle = 2.0*std::acos(-1.0)*(fixture.frame.k_direct*r)
            + fixture.frame.vector_potential*cart;
        Complex weight = .5*std::exp(Complex(0,angle));
        if (mixed_second) { weight *= Complex(0,-2.0*(fixture.frame.electric_field*cart)); }
        result = add(result,read_block(*fixture.hxc[1],sign),weight);
    }
    return result;
}

template <typename T>
void check_native_and_dense()
{
    Fixture<T> fixture;
    const Matrix before_hr = snapshot(*fixture.href);
    const Matrix before_sr = snapshot(*fixture.overlap);
    std::array<Matrix,3> before_d;
    std::array<Matrix,3> before_hxc;
    for (int j = 0; j < 3; ++j)
    {
        before_d[j] = snapshot(*fixture.connection[j]);
        before_hxc[j] = snapshot(*fixture.hxc[j]);
    }
    const auto primal0 = fixture.primal(0.0);
    module_rt::MetricRootJetSettings metric_settings;
    for (const int layout : {0,1})
    {
        fixture.frame.hk_type = layout;
        const auto native = fixture.evaluate();
        EXPECT_EQ(native.frame.hk_type,layout);
        EXPECT_EQ(native.frame.evaluation_time_ha,fixture.frame.evaluation_time_ha);
        EXPECT_EQ(native.frame.vector_potential,fixture.frame.vector_potential);
        EXPECT_EQ(native.field_cache_generation,7u);
        std::array<Matrix,3> b;
        std::array<Matrix,4> s;
        for (int j = 0; j < 3; ++j) { b[j] = native_to_column(native.hamiltonian_ha[j],layout); }
        for (int j = 0; j < 4; ++j) { s[j] = native_to_column(native.overlap[j],layout); }
        EXPECT_LT(distance(b[0],primal0[0]),2e-15);
        EXPECT_LT(distance(s[0],primal0[1]),2e-15);
        const auto dense = module_rt::finish_candidate_physical_generator(2,b,s,metric_settings,1e-10);
        EXPECT_LT(distance(dense.generator.physical_derivatives[0],physical_primal(primal0)),3e-14);
        double previous_b2 = 0.0;
        double previous_s3 = 0.0;
        for (const double epsilon : {.02,.01,.005})
        {
            const auto plus = fixture.primal(epsilon);
            const auto minus = fixture.primal(-epsilon);
            const auto twice_plus = fixture.primal(2.0*epsilon);
            const auto twice_minus = fixture.primal(-2.0*epsilon);
            Matrix b1 = add(twice_minus[0],minus[0],-8.0);
            b1 = add(b1,plus[0],8.0);
            b1 = scale(add(b1,twice_plus[0],-1.0),1.0/(12.0*epsilon));
            Matrix b2 = add(plus[0],primal0[0],-2.0);
            b2 = scale(add(b2,minus[0],1.0),1.0/(epsilon*epsilon));
            Matrix s3 = add(twice_plus[1],plus[1],-2.0);
            s3 = add(s3,minus[1],2.0);
            s3 = scale(add(s3,twice_minus[1],-1.0),1.0/(2.0*epsilon*epsilon*epsilon));
            const double b2_error = distance(b2,b[2]);
            const double s3_error = distance(s3,s[3]);
            EXPECT_LT(distance(b1,b[1]),.02*epsilon*epsilon);
            if (previous_b2 > 0.0)
            {
                EXPECT_GT(previous_b2/b2_error,3.5);
                EXPECT_LT(previous_b2/b2_error,4.5);
                EXPECT_GT(previous_s3/s3_error,3.4);
                EXPECT_LT(previous_s3/s3_error,4.6);
            }
            previous_b2 = b2_error;
            previous_s3 = s3_error;
            const Matrix fp = physical_primal(plus);
            const Matrix fm = physical_primal(minus);
            const Matrix f1 = scale(add(fp,fm,-1.0),1.0/(2.0*epsilon));
            Matrix f2 = add(fp,physical_primal(primal0),-2.0);
            f2 = scale(add(f2,fm,1.0),1.0/(epsilon*epsilon));
            EXPECT_LT(distance(f1,dense.generator.physical_derivatives[1]),.1*epsilon*epsilon);
            EXPECT_LT(distance(f2,dense.generator.physical_derivatives[2]),.2*epsilon*epsilon);
            std::cout << "CANDIDATE_BS_FD layout=" << layout << " eps=" << epsilon
                      << " B1=" << distance(b1,b[1]) << " B2=" << b2_error << " S3=" << s3_error
                      << " F1=" << distance(f1,dense.generator.physical_derivatives[1])
                      << " F2=" << distance(f2,dense.generator.physical_derivatives[2]) << '\n';
        }
        for (int j = 0; j < 3; ++j)
        {
            EXPECT_LT(dense.generator.compatibility_residuals[j],2e-14);
            EXPECT_LT(dense.generator.antihermitian_residuals[j],2e-14);
        }
        // Wrong reference field, already in HR, must not be silently counted twice.
        fixture.cache.electric_field_ha += Vector(.03,-.02,.01);
        const auto wrong = fixture.evaluate();
        std::array<Matrix,3> wrong_b;
        for (int j = 0; j < 3; ++j) { wrong_b[j] = native_to_column(wrong.hamiltonian_ha[j],layout); }
        EXPECT_THROW(module_rt::finish_candidate_physical_generator(2,wrong_b,s,metric_settings,1e-10),std::exception);
        fixture.cache.electric_field_ha = fixture.reference_field;
        // Wrong Ha/Ry conversion on all B terms breaks continuous compatibility.
        for (Matrix& value : wrong_b) { value = Matrix(4); }
        for (int j = 0; j < 3; ++j) { wrong_b[j] = scale(b[j],2.0); }
        EXPECT_THROW(module_rt::finish_candidate_physical_generator(2,wrong_b,s,metric_settings,1e-10),std::exception);
        // A mismatched physical E layer is not accepted against these S jets.
        fixture.frame.electric_field += Vector(.01,.02,-.03);
        const auto wrong_time = fixture.evaluate();
        for (int j = 0; j < 3; ++j) { wrong_b[j] = native_to_column(wrong_time.hamiltonian_ha[j],layout); }
        EXPECT_THROW(module_rt::finish_candidate_physical_generator(2,wrong_b,s,metric_settings,1e-10),std::exception);
        fixture.frame.electric_field = native.frame.electric_field;
    }
    EXPECT_EQ(snapshot(*fixture.href),before_hr);
    EXPECT_EQ(snapshot(*fixture.overlap),before_sr);
    for (int j = 0; j < 3; ++j)
    {
        EXPECT_EQ(snapshot(*fixture.connection[j]),before_d[j]);
        EXPECT_EQ(snapshot(*fixture.hxc[j]),before_hxc[j]);
    }
}
}

TEST(CandidateBsGenerator, ComplexNativeBlocksAndDensePhysicalJets)
{
    check_native_and_dense<Complex>();
}

TEST(CandidateBsGenerator, ProductionDoublePbeBlockTypeAndLayouts)
{
    check_native_and_dense<double>();
}

TEST(CandidateBsGenerator, FixedTimeVariationKeepsTrueBaselineRootVelocity)
{
    Fixture<Complex> fixture;
    const auto native = fixture.evaluate();
    module_rt::MetricRootJetSettings settings;
    const auto baseline = module_rt::finish_candidate_physical_generator(
        2,native.hamiltonian_ha,native.overlap,settings,1e-10);
    const auto baseline_before = baseline.generator.physical_derivatives;
    const Matrix delta_b = module_rt::candidate_fixed_time_delta_b(*fixture.hxc[1],fixture.frame);
    const Matrix expected_delta_b = independent_fixed_delta_b(fixture,false);
    EXPECT_LT(distance(delta_b,expected_delta_b),2e-15);
    const Matrix delta_f = module_rt::candidate_fixed_time_delta_f(2,baseline,delta_b,1e-10);
    const auto primal0 = fixture.primal(0.0);
    const double epsilon = .001;
    auto plus = primal0;
    auto minus = primal0;
    plus[0] = add(plus[0],expected_delta_b,epsilon);
    minus[0] = add(minus[0],expected_delta_b,-epsilon);
    const Matrix expected = scale(add(physical_primal(plus),physical_primal(minus),-1.0),1.0/(2.0*epsilon));
    EXPECT_LT(distance(expected,delta_f),5e-13);
    EXPECT_GT(norm(baseline.metric.derivatives[1]),.001);
    const Matrix connection = product(baseline.metric.derivatives[1],baseline.metric.inverse_root);
    EXPECT_GT(norm(connection),.001);
    EXPECT_GT(distance(delta_f,baseline.generator.physical_derivatives[1]),.01);
    EXPECT_EQ(baseline.generator.physical_derivatives,baseline_before);
    Matrix nonhermitian(delta_b);
    nonhermitian[1] += .1;
    EXPECT_THROW(module_rt::candidate_fixed_time_delta_f(2,baseline,nonhermitian,1e-10),std::exception);
    module_rt::CandidatePhysicalGenerator empty;
    EXPECT_THROW(module_rt::candidate_fixed_time_delta_f(2,empty,delta_b,1e-10),std::exception);
    auto corrupted = baseline;
    corrupted.metric.inverse_root[0] += .1;
    EXPECT_THROW(module_rt::candidate_fixed_time_delta_f(2,corrupted,delta_b,1e-10),std::exception);
}

TEST(CandidateBsGenerator, MissingMixedBlockPhaseContributionDoesNotMatchPrimal)
{
    Fixture<Complex> fixture;
    const auto full = fixture.evaluate();
    const Matrix expected_cross = independent_fixed_delta_b(fixture,true);
    fixture.hxc[1]->set_zero();
    const auto omitted = fixture.evaluate();
    const Matrix actual_cross = add(full.hamiltonian_ha[2],omitted.hamiltonian_ha[2],-1.0);
    EXPECT_LT(distance(actual_cross,expected_cross),3e-15);
    EXPECT_GT(distance(full.hamiltonian_ha[2],omitted.hamiltonian_ha[2]),.001);
    const auto epsilon = .005;
    const auto plus = fixture.primal(epsilon);
    const auto minus = fixture.primal(-epsilon);
    const auto center = fixture.primal(0.0);
    Matrix second = add(plus[0],center[0],-2.0);
    second = scale(add(second,minus[0],1.0),1.0/(epsilon*epsilon));
    EXPECT_LT(distance(second,omitted.hamiltonian_ha[2]),1e-5);
    EXPECT_GT(distance(second,full.hamiltonian_ha[2]),.001);
}

TEST(CandidateBsGenerator, RejectsInvalidCacheTopologyLayoutAndFiniteInputs)
{
    Fixture<Complex> fixture;
    for (int scenario = 0; scenario < 6; ++scenario)
    {
        const auto saved = fixture.cache;
        if (scenario == 0) { fixture.cache.available = false; }
        if (scenario == 1) { fixture.cache.generation = 0; }
        if (scenario == 2) { fixture.cache.cache_owner = nullptr; }
        if (scenario == 3) { fixture.cache.assembled_hr_owner = fixture.overlap.get(); }
        if (scenario == 4) { fixture.cache.electric_field_ha.x = std::numeric_limits<double>::quiet_NaN(); }
        if (scenario == 5) { fixture.frame.evaluation_time_ha = std::numeric_limits<double>::infinity(); }
        EXPECT_THROW(fixture.evaluate(),std::invalid_argument);
        fixture.cache = saved;
        fixture.frame.evaluation_time_ha = .7;
    }
    fixture.frame.local_rows = 1;
    EXPECT_THROW(fixture.evaluate(),std::invalid_argument);
    fixture.frame.local_rows = 2;
    Parallel_Orbitals owner_a;
    Parallel_Orbitals owner_b;
    fixture.href->set_paraV(&owner_a);
    fixture.overlap->set_paraV(&owner_a);
    for (int j = 0; j < 3; ++j)
    {
        fixture.connection[j]->set_paraV(&owner_a);
        fixture.hxc[j]->set_paraV(&owner_a);
    }
    fixture.hxc[1]->set_paraV(&owner_b);
    EXPECT_THROW(fixture.evaluate(),std::invalid_argument);
    fixture.href->set_paraV(nullptr);
    fixture.overlap->set_paraV(nullptr);
    for (int j = 0; j < 3; ++j)
    {
        fixture.connection[j]->set_paraV(nullptr);
        fixture.hxc[j]->set_paraV(nullptr);
    }
    const int begin[] = {0,2};
    hamilt::AtomPair<double> extra(0,0,2,0,0,begin,begin,1);
    fixture.hxc[0]->insert_pair(extra);
    EXPECT_THROW(fixture.evaluate(),std::invalid_argument);
    fixture.hxc[0] = make_blocks<double>(false);
    fixture.hxc[2]->get_atom_pair(0).get_pointer(0)[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(fixture.evaluate(),std::invalid_argument);
    fixture.hxc[2]->set_zero();
    fixture.overlap->fix_gamma();
    EXPECT_THROW(fixture.evaluate(),std::invalid_argument);
}

namespace
{
template <typename T>
void extend_hamiltonian_support(std::unique_ptr<hamilt::HContainer<T>>& blocks,
                                const Matrix& positive)
{
    std::unique_ptr<hamilt::HContainer<T>> expanded(new hamilt::HContainer<T>(*blocks));
    const int begin[] = {0,2};
    for (const int sign : {-2,2})
    {
        hamilt::AtomPair<T> pair(0,0,sign,-sign,sign,begin,begin,1);
        expanded->insert_pair(pair);
    }
    expanded->allocate(nullptr,true);
    for (const int sign : {-1,0,1})
    {
        const Matrix original = read_block(*blocks,sign);
        write_block(*expanded,sign,original);
    }
    write_block(*expanded,2,positive);
    const Matrix negative = adjoint(positive);
    write_block(*expanded,-2,negative);
    blocks = std::move(expanded);
}

template <typename T>
void verify_overlap_subset()
{
    for (const int hk_type : {0,1})
    {
        Fixture<T> subset;
        Fixture<T> padded;
        subset.frame.hk_type = hk_type;
        padded.frame.hk_type = hk_type;
        const auto before = subset.evaluate();
        const Matrix tail{.19,.02,-.03,-.07};
        const Matrix zero(4);
        for (auto* fixture : {&subset,&padded})
        {
            extend_hamiltonian_support(fixture->href,tail);
            for (int direction = 0; direction < 3; ++direction)
            {
                extend_hamiltonian_support(fixture->connection[direction],zero);
                extend_hamiltonian_support(fixture->hxc[direction],zero);
            }
            fixture->cache.assembled_hr_owner = fixture->href.get();
            fixture->cache.cache_owner = fixture->connection[0].get();
        }
        extend_hamiltonian_support(padded.overlap,zero);
        const Matrix original_s = snapshot(*subset.overlap);
        const auto actual = subset.evaluate();
        const auto full = padded.evaluate();
        EXPECT_GT(distance(actual.hamiltonian_ha[0],before.hamiltonian_ha[0]),.01);
        // Independent explicit Fourier/phase product rules for the H-only tail.
        std::array<Matrix,3> expected = before.hamiltonian_ha;
        for (const int sign : {-2,2})
        {
            const Vector direct(sign,-sign,sign);
            const Vector cart = direct * subset.frame.lattice * subset.frame.lattice_scale;
            const double angle = 2.0 * std::acos(-1.0) * (subset.frame.k_direct * direct)
                + subset.frame.vector_potential * cart;
            const Complex phase = std::exp(Complex(0,angle));
            const double omega = subset.frame.electric_field * cart;
            const double omega_dot = subset.frame.field_first * cart;
            const std::array<Complex,3> factors{{.5 * phase,
                Complex(0,-.5 * omega) * phase,
                Complex(-.5 * omega * omega,-.5 * omega_dot) * phase}};
            const Matrix block = sign > 0 ? tail : adjoint(tail);
            for (int order = 0; order < 3; ++order)
            {
                const Matrix contribution = scale(block,factors[order]);
                for (int row = 0; row < 2; ++row)
                {
                    for (int col = 0; col < 2; ++col)
                    {
                        const int native = hk_type == 1 ? row + 2 * col : col + 2 * row;
                        expected[order][native] += contribution[row + 2 * col];
                    }
                }
            }
        }
        for (int order = 0; order < 3; ++order)
        {
            EXPECT_LT(distance(actual.hamiltonian_ha[order],expected[order]),2e-14);
            EXPECT_LT(distance(actual.hamiltonian_ha[order],full.hamiltonian_ha[order]),2e-14);
        }
        for (int order = 0; order < 4; ++order)
        {
            EXPECT_LT(distance(actual.overlap[order],full.overlap[order]),2e-14);
        }
        const std::array<const hamilt::HContainer<T>*,3> connections{{subset.connection[0].get(),
            subset.connection[1].get(),subset.connection[2].get()}};
        const auto value = module_rt::candidate_bs_native_value(*subset.href,*subset.overlap,connections,
            *subset.hxc[0],subset.href.get(),subset.cache,subset.frame);
        EXPECT_LT(distance(value.hamiltonian_ha,actual.hamiltonian_ha[0]),2e-14);
        EXPECT_EQ(snapshot(*subset.overlap),original_s);
    }
}
}

TEST(CandidateBsGenerator, NativeOverlapSubsetPreservesNonlocalHamiltonianTail)
{
    verify_overlap_subset<double>();
    verify_overlap_subset<Complex>();
}

TEST(CandidateBsGenerator, RejectsOverlapOutsideHamiltonianSupport)
{
    Fixture<double> fixture;
    const Matrix zero(4);
    extend_hamiltonian_support(fixture.overlap,zero);
    EXPECT_THROW(fixture.evaluate(),std::invalid_argument);
}

namespace
{
template <typename T>
module_rt::CandidateBsNativeValue value_only(const Fixture<T>& fixture)
{
    const std::array<const hamilt::HContainer<T>*,3> d{{fixture.connection[0].get(),
        fixture.connection[1].get(),fixture.connection[2].get()}};
    return module_rt::candidate_bs_native_value(*fixture.href,*fixture.overlap,d,*fixture.hxc[0],
        fixture.href.get(),fixture.cache,fixture.frame);
}

template <typename T>
void check_value_native()
{
    Fixture<T> fixture;
    const Matrix before_hr = snapshot(*fixture.href);
    const Matrix before_hxc = snapshot(*fixture.hxc[0]);
    for (const int layout : {0,1})
    {
        fixture.frame.hk_type = layout;
        const auto full = fixture.evaluate();
        const auto value = value_only(fixture);
        EXPECT_EQ(value.hamiltonian_ha,full.hamiltonian_ha[0]);
        EXPECT_EQ(value.overlap,full.overlap);
        EXPECT_EQ(value.frame.evaluation_time_ha,full.frame.evaluation_time_ha);
        EXPECT_EQ(value.frame.vector_potential,full.frame.vector_potential);
        EXPECT_EQ(value.layout_owner,full.layout_owner);
        EXPECT_EQ(value.field_cache_generation,full.field_cache_generation);
        const auto primal = fixture.primal(0.0);
        EXPECT_LT(distance(native_to_column(value.hamiltonian_ha,layout),primal[0]),2e-15);
    }
    // No higher Hxc blocks are needed, evaluated or interpreted as zero.
    const auto before = value_only(fixture);
    fixture.hxc[1].reset();
    fixture.hxc[2].reset();
    const auto after = value_only(fixture);
    EXPECT_EQ(after.hamiltonian_ha,before.hamiltonian_ha);
    EXPECT_EQ(after.overlap,before.overlap);
    EXPECT_THROW(fixture.evaluate(),std::invalid_argument); // full API still requires real jets.
    EXPECT_EQ(snapshot(*fixture.href),before_hr);
    EXPECT_EQ(snapshot(*fixture.hxc[0]),before_hxc);
    fixture.href->set_zero();
    fixture.overlap->set_zero();
    fixture.hxc[0]->set_zero();
    EXPECT_EQ(after.hamiltonian_ha,before.hamiltonian_ha); // value-owned, not aliased.
    EXPECT_EQ(after.overlap,before.overlap);
}
}

TEST(CandidateBsGenerator, ValueNativeUsesOnlyActualValueAndMatchesFullDoubleAndComplex)
{
    check_value_native<double>();
    check_value_native<Complex>();
}

TEST(CandidateBsGenerator, CurrentPhysicalValueMatchesFullAndDirectPrimalWithoutR3)
{
    Fixture<Complex> fixture;
    const auto full_native = fixture.evaluate();
    const auto native = value_only(fixture);
    module_rt::MetricRootJetSettings settings;
    const auto full = module_rt::finish_candidate_physical_generator(
        2,full_native.hamiltonian_ha,full_native.overlap,settings,1e-10);
    auto metric = module_rt::metric_root_jet(2,native.overlap,settings);
    const auto before_metric = metric.derivatives;
    const auto current = module_rt::candidate_physical_value(2,native.hamiltonian_ha,metric,1e-10);
    EXPECT_EQ(current.physical_value,full.generator.physical_derivatives[0]);
    EXPECT_EQ(current.inverse_metric.derivatives,full.generator.inverse_root_derivatives);
    EXPECT_EQ(current.compatibility_residual,full.generator.compatibility_residuals[0]);
    EXPECT_EQ(current.antihermitian_residual,full.generator.antihermitian_residuals[0]);
    const auto primal = fixture.primal(0.0);
    EXPECT_LT(distance(current.physical_value,physical_primal(primal)),3e-14);
    EXPECT_EQ(metric.derivatives,before_metric);
    metric.derivatives[3].clear();
    const auto no_r3 = module_rt::candidate_physical_value(2,native.hamiltonian_ha,metric,1e-10);
    EXPECT_EQ(no_r3.physical_value,current.physical_value);
    EXPECT_EQ(no_r3.inverse_metric.derivatives,current.inverse_metric.derivatives);
    metric.derivatives[3].assign(1,std::numeric_limits<double>::quiet_NaN());
    const auto poisoned_r3 = module_rt::candidate_physical_value(2,native.hamiltonian_ha,metric,1e-10);
    EXPECT_EQ(poisoned_r3.physical_value,current.physical_value);
    for (auto& derivative : metric.derivatives) { derivative.clear(); }
    metric.inverse_root.clear();
    EXPECT_EQ(no_r3.physical_value,current.physical_value);
    EXPECT_GT(norm(current.inverse_metric.derivatives[1]),.001);
    EXPECT_GT(norm(current.inverse_metric.derivatives[2]),.001);
}

TEST(CandidateBsGenerator, ValueEntryRejectsConsumedGeometryAndCompatibilityErrors)
{
    Fixture<Complex> fixture;
    const auto native = value_only(fixture);
    module_rt::MetricRootJetSettings settings;
    const auto metric = module_rt::metric_root_jet(2,native.overlap,settings);
    for (int scenario = 0; scenario < 8; ++scenario)
    {
        auto bad = metric;
        Matrix b(native.hamiltonian_ha);
        if (scenario == 0) { bad.inverse_root[0] += .1; }
        if (scenario == 1) { bad.derivatives[0][0] = -5.0; }
        if (scenario == 2) { bad.derivatives[1][1] += .1; }
        if (scenario == 3) { bad.derivatives[2][1] += Complex(0,.1); }
        if (scenario == 4) { bad.derivatives[2].clear(); }
        if (scenario == 5) { b[1] += .1; }
        if (scenario == 6) { b[0] = std::numeric_limits<double>::quiet_NaN(); }
        if (scenario == 7) { b.pop_back(); }
        EXPECT_THROW(module_rt::candidate_physical_value(2,b,bad,1e-10),std::exception);
    }
    EXPECT_THROW(module_rt::candidate_physical_value(2,native.hamiltonian_ha,metric,0.0),std::exception);
    fixture.cache.available = false;
    EXPECT_THROW(value_only(fixture),std::invalid_argument);
    fixture.cache.available = true;
    fixture.frame.k_direct.x = std::numeric_limits<double>::max();
    EXPECT_THROW(value_only(fixture),std::invalid_argument);
    fixture.frame.k_direct.x = .13;
    fixture.hxc[0]->get_atom_pair(0).get_pointer(0)[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(value_only(fixture),std::invalid_argument);
}

namespace
{
template <typename T>
std::unique_ptr<hamilt::HContainer<T>> with_empty_pairs(const hamilt::HContainer<T>& original)
{
    std::unique_ptr<hamilt::HContainer<T>> result(new hamilt::HContainer<T>(2));
    result->set_paraV(original.get_paraV());
    result->insert_pair(original.get_atom_pair(0));
    const int begin[] = {0,2,2};
    hamilt::AtomPair<T> empty_row(1,0,1,-1,1,begin,begin,2);
    hamilt::AtomPair<T> empty_column(0,1,-1,1,-1,begin,begin,2);
    result->insert_pair(empty_row);
    result->insert_pair(empty_column);
    result->allocate(nullptr,true);
    for (const int sign : {-1,0,1}) { write_block(*result,sign,read_block(original,sign)); }
    return result;
}

template <typename T>
void check_mixed_empty_pairs()
{
    Fixture<T> fixture;
    const auto before = value_only(fixture);
    fixture.href = with_empty_pairs(*fixture.href);
    fixture.overlap = with_empty_pairs(*fixture.overlap);
    for (int j = 0; j < 3; ++j)
    {
        fixture.connection[j] = with_empty_pairs(*fixture.connection[j]);
        fixture.hxc[j] = with_empty_pairs(*fixture.hxc[j]);
    }
    fixture.cache.assembled_hr_owner = fixture.href.get();
    fixture.cache.cache_owner = fixture.connection[0].get();
    const auto value = value_only(fixture);
    const auto full = fixture.evaluate();
    EXPECT_EQ(value.hamiltonian_ha,before.hamiltonian_ha);
    EXPECT_EQ(value.overlap,before.overlap);
    EXPECT_EQ(value.hamiltonian_ha,full.hamiltonian_ha[0]);
    EXPECT_EQ(value.overlap,full.overlap);
}

template <typename T>
std::unique_ptr<hamilt::HContainer<T>> zero_shape(const int rows, const int columns)
{
    std::unique_ptr<hamilt::HContainer<T>> result(new hamilt::HContainer<T>(1));
    const int row_begin[] = {0,rows};
    const int col_begin[] = {0,columns};
    hamilt::AtomPair<T> pair(0,0,0,0,0,row_begin,col_begin,1);
    result->insert_pair(pair); // deliberately NULL zero-volume storage.
    return result;
}

template <typename T>
void check_empty_local_value()
{
    for (const bool empty_rows : {false,true})
    {
        const int rows = empty_rows ? 0 : 2;
        const int columns = empty_rows ? 2 : 0;
        auto href = zero_shape<T>(rows,columns);
        auto overlap = zero_shape<T>(rows,columns);
        auto delta = zero_shape<double>(rows,columns);
        std::array<std::unique_ptr<hamilt::HContainer<T>>,3> connection;
        for (auto& block : connection) { block = zero_shape<T>(rows,columns); }
        const std::array<const hamilt::HContainer<T>*,3> d{{connection[0].get(),connection[1].get(),connection[2].get()}};
        hamilt::ShgFieldCacheSnapshot cache;
        cache.available = true;
        cache.generation = 1;
        cache.cache_owner = connection[0].get();
        cache.assembled_hr_owner = href.get();
        module_rt::CandidateBsFrame frame;
        frame.lattice = ModuleBase::Matrix3(1,0,0,0,1,0,0,0,1);
        frame.lattice_scale = 2.7;
        frame.local_rows = rows;
        frame.local_columns = columns;
        for (const int layout : {0,1})
        {
            frame.hk_type = layout;
            const auto value = module_rt::candidate_bs_native_value(*href,*overlap,d,*delta,href.get(),cache,frame);
            EXPECT_TRUE(value.hamiltonian_ha.empty());
            for (const auto& derivative : value.overlap) { EXPECT_TRUE(derivative.empty()); }
            std::vector<module_rt::CandidateBsFrame> frames(2,frame);
            frames[1].k_direct = Vector(.2,-.1,.3);
            const std::array<const hamilt::HContainer<double>*,3> hxc{{delta.get(),delta.get(),delta.get()}};
            const auto values = module_rt::candidate_bs_native_value(*href,*overlap,d,*delta,href.get(),cache,frames);
            const auto jets = module_rt::candidate_bs_native_jet(*href,*overlap,d,hxc,href.get(),cache,frames);
            ASSERT_EQ(values.size(),frames.size());
            ASSERT_EQ(jets.size(),frames.size());
            for (std::size_t k = 0; k < frames.size(); ++k)
            {
                EXPECT_TRUE(values[k].hamiltonian_ha.empty());
                for (const auto& derivative : jets[k].hamiltonian_ha) { EXPECT_TRUE(derivative.empty()); }
                for (const auto& derivative : jets[k].overlap) { EXPECT_TRUE(derivative.empty()); }
            }
        }
    }
}
}

TEST(CandidateBsGenerator, PrimalAndGeometrySkipMixedZeroVolumePairs)
{
    check_mixed_empty_pairs<double>();
    check_mixed_empty_pairs<Complex>();
}

TEST(CandidateBsGenerator, ValueSupportsZeroRowsAndZeroColumnsWithoutDummyStorage)
{
    check_empty_local_value<double>();
    check_empty_local_value<Complex>();
}

TEST(CandidateBsGenerator, ValueBootstrapAlongActualClockMatchesIndependentPrimalDifferences)
{
    Fixture<Complex> reference;
    Fixture<Complex> fixture;
    const auto full_native = reference.evaluate();
    module_rt::MetricRootJetSettings settings;
    const auto full = module_rt::finish_candidate_physical_generator(
        2,full_native.hamiltonian_ha,full_native.overlap,settings,1e-10);
    fixture.hxc[1].reset();
    fixture.hxc[2].reset();
    const auto evaluate = [&](const double t) {
        fixture.frame = reference.frame;
        fixture.frame.evaluation_time_ha += t;
        fixture.frame.vector_potential -= reference.frame.electric_field*t
            + reference.frame.field_first*(t*t/2.0) + reference.frame.field_second*(t*t*t/6.0);
        fixture.frame.electric_field += reference.frame.field_first*t + reference.frame.field_second*(t*t/2.0);
        fixture.frame.field_first += reference.frame.field_second*t;
        for (const int sign : {-1,0,1})
        {
            Matrix block = add(read_block(*reference.hxc[0],sign),read_block(*reference.hxc[1],sign),t);
            block = add(block,read_block(*reference.hxc[2],sign),t*t/2.0);
            write_block(*fixture.hxc[0],sign,block);
        }
        const auto native = value_only(fixture);
        const auto metric = module_rt::metric_root_jet(2,native.overlap,settings);
        const auto current = module_rt::candidate_physical_value(2,native.hamiltonian_ha,metric,1e-10);
        const auto independent = reference.primal(t);
        EXPECT_LT(distance(current.physical_value,physical_primal(independent)),3e-14);
        return current.physical_value;
    };
    const Matrix center = evaluate(0.0);
    double old_first = 0.0;
    double old_second = 0.0;
    for (const double epsilon : {.02,.01,.005})
    {
        const Matrix plus = evaluate(epsilon);
        const Matrix minus = evaluate(-epsilon);
        const Matrix first = scale(add(plus,minus,-1.0),1.0/(2.0*epsilon));
        Matrix second = add(plus,center,-2.0);
        second = scale(add(second,minus,1.0),1.0/(epsilon*epsilon));
        const double first_error = distance(first,full.generator.physical_derivatives[1]);
        const double second_error = distance(second,full.generator.physical_derivatives[2]);
        if (old_first > 0.0)
        {
            EXPECT_GT(old_first/first_error,3.6);
            EXPECT_LT(old_first/first_error,4.4);
            EXPECT_GT(old_second/second_error,3.6);
            EXPECT_LT(old_second/second_error,4.4);
        }
        old_first = first_error;
        old_second = second_error;
        std::cout << "CANDIDATE_VALUE_FD eps=" << epsilon << " F1=" << first_error
                  << " F2=" << second_error << '\n';
    }
    EXPECT_LT(old_first,1e-6);
    EXPECT_LT(old_second,1.1e-6);
}

TEST(CandidateBsGenerator, FixedTimeDeltaBHandlesNullEmptyAndMixedPairsInBothLayouts)
{
    Fixture<Complex> fixture;
    const Matrix independent = independent_fixed_delta_b(fixture,false);
    const Matrix source_before = snapshot(*fixture.hxc[1]);
    for (const int layout : {0,1})
    {
        fixture.frame.hk_type = layout;
        const Matrix ordinary = module_rt::candidate_fixed_time_delta_b(*fixture.hxc[1],fixture.frame);
        EXPECT_LT(distance(native_to_column(ordinary,layout),independent),2e-15);
        auto mixed = with_empty_pairs(*fixture.hxc[1]);
        const Matrix mixed_value = module_rt::candidate_fixed_time_delta_b(*mixed,fixture.frame);
        EXPECT_EQ(mixed_value,ordinary);
        EXPECT_LT(distance(native_to_column(mixed_value,layout),independent),2e-15);
        EXPECT_EQ(snapshot(*mixed),source_before);
        auto changed_field = fixture.frame;
        changed_field.electric_field = Vector(.7,-.8,.9);
        changed_field.field_first = Vector(-.4,.5,.6);
        changed_field.field_second = Vector(.1,.2,-.3);
        EXPECT_EQ(module_rt::candidate_fixed_time_delta_b(*mixed,changed_field),mixed_value);
        // A real contributing NaN is rejected even beside zero-volume pairs.
        mixed->get_atom_pair(0).get_pointer(0)[0] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(module_rt::candidate_fixed_time_delta_b(*mixed,fixture.frame),std::invalid_argument);
        for (const bool empty_rows : {false,true})
        {
            const int rows = empty_rows ? 0 : 2;
            const int columns = empty_rows ? 2 : 0;
            const auto empty = zero_shape<double>(rows,columns);
            auto frame = fixture.frame;
            frame.local_rows = rows;
            frame.local_columns = columns;
            const auto value = module_rt::candidate_fixed_time_delta_b(*empty,frame);
            EXPECT_TRUE(value.empty());
        }
    }
    EXPECT_EQ(snapshot(*fixture.hxc[1]),source_before);
}

namespace
{
template <typename T>
void check_joint_k_batch(const bool mixed_empty_pairs)
{
    Fixture<T> fixture;
    if (mixed_empty_pairs)
    {
        fixture.href = with_empty_pairs(*fixture.href);
        fixture.overlap = with_empty_pairs(*fixture.overlap);
        for (int j = 0; j < 3; ++j)
        {
            fixture.connection[j] = with_empty_pairs(*fixture.connection[j]);
            fixture.hxc[j] = with_empty_pairs(*fixture.hxc[j]);
        }
        fixture.cache.assembled_hr_owner = fixture.href.get();
        fixture.cache.cache_owner = fixture.connection[0].get();
    }
    const std::array<const hamilt::HContainer<T>*,3> connection{{fixture.connection[0].get(),
        fixture.connection[1].get(),fixture.connection[2].get()}};
    const std::array<const hamilt::HContainer<double>*,3> hxc{{fixture.hxc[0].get(),
        fixture.hxc[1].get(),fixture.hxc[2].get()}};
    const Matrix source_before = snapshot(*fixture.href);
    const Matrix overlap_before = snapshot(*fixture.overlap);
    std::array<Matrix,3> connection_before;
    std::array<Matrix,3> hxc_before;
    for (int j = 0; j < 3; ++j)
    {
        connection_before[j] = snapshot(*fixture.connection[j]);
        hxc_before[j] = snapshot(*fixture.hxc[j]);
    }
    for (const int layout : {0,1})
    {
        fixture.frame.hk_type = layout;
        std::vector<module_rt::CandidateBsFrame> frames(3,fixture.frame);
        frames[1].k_direct = Vector(-.21,.15,.02);
        frames[2].k_direct = Vector(.37,.02,-.14);
        const auto jets = module_rt::candidate_bs_native_jet(*fixture.href,*fixture.overlap,connection,
            hxc,fixture.href.get(),fixture.cache,frames);
        const auto values = module_rt::candidate_bs_native_value(*fixture.href,*fixture.overlap,connection,
            *fixture.hxc[0],fixture.href.get(),fixture.cache,frames);
        ASSERT_EQ(jets.size(),frames.size());
        ASSERT_EQ(values.size(),frames.size());
        for (std::size_t k = 0; k < frames.size(); ++k)
        {
            fixture.frame = frames[k];
            const auto scalar = fixture.evaluate();
            const auto scalar_value = value_only(fixture);
            EXPECT_EQ(jets[k].hamiltonian_ha,scalar.hamiltonian_ha);
            EXPECT_EQ(jets[k].overlap,scalar.overlap);
            EXPECT_EQ(values[k].hamiltonian_ha,scalar_value.hamiltonian_ha);
            EXPECT_EQ(values[k].overlap,scalar_value.overlap);
            EXPECT_EQ(jets[k].frame.k_direct,frames[k].k_direct);
            EXPECT_EQ(values[k].frame.vector_potential,frames[k].vector_potential);
            EXPECT_EQ(jets[k].layout_owner,scalar.layout_owner);
            EXPECT_EQ(values[k].field_cache_generation,scalar_value.field_cache_generation);
            const auto primal = fixture.primal(0.0);
            const Matrix ordinary = native_to_column(values[k].hamiltonian_ha,layout);
            EXPECT_LT(distance(ordinary,primal[0]),2e-15);
        }
        EXPECT_GT(distance(values[0].hamiltonian_ha,values[1].hamiltonian_ha),.01);
        const std::vector<module_rt::CandidateBsFrame> singleton(1,frames[0]);
        const auto single = module_rt::candidate_bs_native_value(*fixture.href,*fixture.overlap,connection,
            *fixture.hxc[0],fixture.href.get(),fixture.cache,singleton);
        EXPECT_EQ(single[0].hamiltonian_ha,values[0].hamiltonian_ha);
    }
    EXPECT_EQ(snapshot(*fixture.href),source_before);
    EXPECT_EQ(snapshot(*fixture.overlap),overlap_before);
    for (int j = 0; j < 3; ++j)
    {
        EXPECT_EQ(snapshot(*fixture.connection[j]),connection_before[j]);
        EXPECT_EQ(snapshot(*fixture.hxc[j]),hxc_before[j]);
    }
}
}

TEST(CandidateBsGenerator, JointKBatchMatchesScalarAndIndependentPrimalInBothLayouts)
{
    check_joint_k_batch<double>(false);
    check_joint_k_batch<Complex>(false);
    check_joint_k_batch<double>(true);
    check_joint_k_batch<Complex>(true);
}

TEST(CandidateBsGenerator, JointKBatchRejectsMixedFramesAndInvalidSources)
{
    Fixture<double> fixture;
    const std::array<const hamilt::HContainer<double>*,3> connection{{fixture.connection[0].get(),
        fixture.connection[1].get(),fixture.connection[2].get()}};
    const std::array<const hamilt::HContainer<double>*,3> hxc{{fixture.hxc[0].get(),
        fixture.hxc[1].get(),fixture.hxc[2].get()}};
    const auto reject = [&](const std::vector<module_rt::CandidateBsFrame>& frames) {
        EXPECT_THROW(module_rt::candidate_bs_native_value(*fixture.href,*fixture.overlap,connection,
            *fixture.hxc[0],fixture.href.get(),fixture.cache,frames),std::invalid_argument);
        EXPECT_THROW(module_rt::candidate_bs_native_jet(*fixture.href,*fixture.overlap,connection,
            hxc,fixture.href.get(),fixture.cache,frames),std::invalid_argument);
    };
    const std::vector<module_rt::CandidateBsFrame> empty;
    reject(empty);
    for (int scenario = 0; scenario < 12; ++scenario)
    {
        SCOPED_TRACE(scenario);
        std::vector<module_rt::CandidateBsFrame> frames(2,fixture.frame);
        auto& changed = frames[1];
        if (scenario == 0) { changed.evaluation_time_ha += .01; }
        if (scenario == 1) { changed.vector_potential.x += .01; }
        if (scenario == 2) { changed.electric_field.y += .01; }
        if (scenario == 3) { changed.field_first.z += .01; }
        if (scenario == 4) { changed.field_second.x += .01; }
        if (scenario == 5) { changed.lattice.e12 += .01; }
        if (scenario == 6) { changed.lattice_scale += .01; }
        if (scenario == 7) { changed.local_rows += 1; }
        if (scenario == 8) { changed.local_columns += 1; }
        if (scenario == 9) { changed.hk_type = 0; }
        if (scenario == 10) { changed.k_direct.x = std::numeric_limits<double>::quiet_NaN(); }
        if (scenario == 11) { changed.electric_field.y = std::nextafter(changed.electric_field.y,1.0); }
        reject(frames);
    }
    const std::vector<module_rt::CandidateBsFrame> valid(2,fixture.frame);
    fixture.cache.available = false;
    reject(valid);
    fixture.cache.available = true;
    fixture.cache.assembled_hr_owner = fixture.hxc[0].get();
    reject(valid);
    fixture.cache.assembled_hr_owner = fixture.href.get();
    fixture.hxc[2]->get_atom_pair(0).get_pointer(0)[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::candidate_bs_native_jet(*fixture.href,*fixture.overlap,connection,
        hxc,fixture.href.get(),fixture.cache,valid),std::invalid_argument);
    EXPECT_NO_THROW(module_rt::candidate_bs_native_value(*fixture.href,*fixture.overlap,connection,
        *fixture.hxc[0],fixture.href.get(),fixture.cache,valid));
}

TEST(CandidateBsGenerator, JointKBatchOwnsResultsAndDoesNotRetainPreviousSource)
{
    Fixture<Complex> fixture;
    const std::array<const hamilt::HContainer<Complex>*,3> connection{{fixture.connection[0].get(),
        fixture.connection[1].get(),fixture.connection[2].get()}};
    std::vector<module_rt::CandidateBsFrame> frames(2,fixture.frame);
    frames[1].k_direct = Vector(-.2,.1,.3);
    const auto first = module_rt::candidate_bs_native_value(*fixture.href,*fixture.overlap,connection,
        *fixture.hxc[0],fixture.href.get(),fixture.cache,frames);
    const Matrix saved = first[0].hamiltonian_ha;
    const Matrix changed{.3,.02,.02,-.2};
    write_block(*fixture.hxc[0],0,changed);
    for (auto& frame : frames)
    {
        frame.evaluation_time_ha += .1;
        frame.vector_potential.x += .07;
        frame.electric_field.z -= .08;
    }
    const auto second = module_rt::candidate_bs_native_value(*fixture.href,*fixture.overlap,connection,
        *fixture.hxc[0],fixture.href.get(),fixture.cache,frames);
    fixture.frame = frames[0];
    const auto scalar = value_only(fixture);
    EXPECT_EQ(second[0].hamiltonian_ha,scalar.hamiltonian_ha);
    EXPECT_GT(distance(second[0].hamiltonian_ha,first[0].hamiltonian_ha),.01);
    fixture.href->set_zero();
    fixture.overlap->set_zero();
    fixture.hxc[0]->set_zero();
    EXPECT_EQ(first[0].hamiltonian_ha,saved);
    EXPECT_EQ(second[0].hamiltonian_ha,scalar.hamiltonian_ha);
}
