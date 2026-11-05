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
