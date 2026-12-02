#include "source_lcao/module_rt/native_endpoint_hs.h"
#include <gtest/gtest.h>
#include <complex>
#include <sstream>

TEST(NativeEndpointHS, ExactValuesAndTopologyValidationBeforeCommit)
{
    using Complex = std::complex<double>;
    const int begins[] = {0, 2};
    hamilt::HContainer<Complex> original(1);
    hamilt::AtomPair<Complex> pair(0, 0, -1, 2, 3, begins, begins, 1);
    original.insert_pair(pair);
    original.allocate(nullptr, true);
    for (int i = 0; i < 4; ++i) { original.get_atom_pair(0).get_pointer(0)[i] = {i * 0.12345678901234567, -1e-27}; }
    module_rt::NativeEndpointMatrix<Complex> payload(original);
    std::stringstream stream;
    payload.write(stream);
    auto target = original;
    target.set_zero();
    module_rt::NativeEndpointMatrix<Complex> loaded(target);
    loaded.read(stream);
    loaded.apply(target);
    for (int i = 0; i < 4; ++i)
    {
        EXPECT_EQ(original.get_atom_pair(0).get_pointer(0)[i], target.get_atom_pair(0).get_pointer(0)[i]);
    }
    std::stringstream wrong_topology(stream.str());
    loaded.topology.back() += 1;
    EXPECT_THROW(loaded.read(wrong_topology), std::runtime_error);
    std::stringstream short_file(stream.str().substr(0, stream.str().size()-1));
    short_file.exceptions(std::ios::failbit | std::ios::badbit);
    module_rt::NativeEndpointMatrix<Complex> truncated(target);
    EXPECT_THROW(truncated.read(short_file), std::exception);
    // Failed reads above never mutate the live matrix.
    for (int i = 0; i < 4; ++i)
    { EXPECT_EQ(original.get_atom_pair(0).get_pointer(0)[i], target.get_atom_pair(0).get_pointer(0)[i]); }
}

TEST(NativeEndpointHS, SpinorPredictorAndSccPayload)
{
    module_rt::NativeEndpointScfHistory saved;
    saved.layout = {{4, 2, 3, 1, 1}};
    saved.step = 7;
    for (std::size_t age = 0; age < saved.delta.size(); ++age)
    {
        saved.delta[age].resize(4);
        for (int spin = 0; spin < 4; ++spin)
        {
            saved.delta[age][spin] = {static_cast<double>(1 + spin + 4*age), -1e-25};
        }
        saved.displacement[age].push_back({0.0, static_cast<double>(age), 0.0});
        saved.scc_fields[age].assign(8, 1.5e-10 * (age + 1));
    }
    std::stringstream stream;
    saved.write(stream);
    auto restored = saved;
    restored.step = 0;
    restored.delta[1][2][1] = 5.;
    restored.displacement[2][0].y = 0.;
    restored.scc_fields[0][2] = -1.;
    restored.read(stream);
    EXPECT_EQ(restored.step, saved.step);
    EXPECT_EQ(restored.delta, saved.delta);
    EXPECT_EQ(restored.displacement[2][0].y, saved.displacement[2][0].y);
    EXPECT_EQ(restored.scc_fields, saved.scc_fields);

    restored.layout[2] = 2;
    std::stringstream different_order(stream.str());
    EXPECT_THROW(restored.read(different_order), std::runtime_error);
    restored.layout = saved.layout;
    std::stringstream truncated(stream.str().substr(0,stream.str().size()-1));
    truncated.exceptions(std::ios::failbit | std::ios::badbit);
    EXPECT_THROW(restored.read(truncated), std::ios_base::failure);
}

TEST(NativeEndpointHS, NewScalarAndSpinorIncludeHistoryAndOldScalarCanWarmUp)
{
    EXPECT_TRUE(module_rt::native_endpoint_has_scf_history("RTHSEND3", 1));
    EXPECT_TRUE(module_rt::native_endpoint_has_scf_history("RTHSEND3", 4));
    EXPECT_FALSE(module_rt::native_endpoint_has_scf_history("RTHSEND2", 1));
    EXPECT_THROW(module_rt::native_endpoint_has_scf_history("RTHSEND2", 4), std::runtime_error);
    EXPECT_THROW(module_rt::native_endpoint_has_scf_history("badmagic", 1), std::runtime_error);
}
