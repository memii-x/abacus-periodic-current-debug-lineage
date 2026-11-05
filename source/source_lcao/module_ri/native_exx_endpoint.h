#ifndef NATIVE_EXX_ENDPOINT_H
#define NATIVE_EXX_ENDPOINT_H

#include <RI/global/Tensor.h>
#include <cereal/archives/binary.hpp>
#include <cereal/types/array.hpp>
#include <cereal/types/complex.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/utility.hpp>
#include <cereal/types/valarray.hpp>
#include <cereal/types/vector.hpp>
#include <stdexcept>

namespace RI_2D_Comm
{
// Exact native-process payload, without CSR thresholding or decimal rounding.
// Layout uses actual global indices/BLACS coordinates, never MPI-rank arithmetic.
struct NativeExxIdentity
{
    std::vector<int> layout;
    std::vector<double> geometry_field;

    bool operator==(const NativeExxIdentity& other) const
    {
        return layout == other.layout && geometry_field == other.geometry_field;
    }
};

template <typename T>
struct NativeExxEndpoint
{
    using Blocks = std::vector<std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<T>>>>;
    NativeExxIdentity identity;
    Blocks exchange;
    double energy = 0.0;

    void write(std::ostream& stream) const
    {
        cereal::BinaryOutputArchive archive(stream);
        const std::string format = "ABACUS_RT_EXX_ENDPOINT_V1";
        const int scalar_bytes = sizeof(T);
        archive(format, scalar_bytes, identity.layout, identity.geometry_field, energy, exchange);
    }

    static NativeExxEndpoint read(std::istream& stream, const NativeExxIdentity& expected)
    {
        cereal::BinaryInputArchive archive(stream);
        std::string format;
        int scalar_bytes = 0;
        NativeExxEndpoint endpoint;
        archive(format, scalar_bytes, endpoint.identity.layout, endpoint.identity.geometry_field);
        if (format != "ABACUS_RT_EXX_ENDPOINT_V1" || scalar_bytes != sizeof(T)
            || !(endpoint.identity == expected))
        {
            throw std::runtime_error("HSE endpoint checkpoint does not match step, field, geometry or MPI layout");
        }
        archive(endpoint.energy, endpoint.exchange);
        return endpoint;
    }
};
}
#endif
