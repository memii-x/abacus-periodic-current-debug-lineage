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
#include <cctype>
#include <stdexcept>
#include <string>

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

struct NativeExxKernelSpec
{
    int kernel_type = 0; // 1 = Erfc, 2 = Fock
    std::string singularity;
    double alpha = 1.0;
    double omega = 0.0;

    NativeExxKernelSpec() = default;
    NativeExxKernelSpec(const int type_in,
                        const std::string& singularity_in,
                        const double alpha_in,
                        const double omega_in)
        : kernel_type(type_in), singularity(singularity_in), alpha(alpha_in), omega(omega_in)
    {
    }
};

inline int native_exx_singularity_code(const std::string& raw)
{
    std::string lower = raw;
    for (char& ch : lower)
    {
        ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    }
    if (lower.empty() || lower == "default") { return 1; }
    if (lower == "spencer") { return 2; }
    if (lower == "revised_spencer") { return 3; }
    if (lower == "limits") { return 4; }
    if (lower == "massidda") { return 5; }
    if (lower == "carrier") { return 6; }
    return -1;
}

// Keep legacy single-Erfc HSE identities byte-compatible with existing V1 checkpoints;
// append canonical kernel/singularity metadata for Fock (PBE0) or multi-kernel runs
// so cross-kernel or cross-singularity endpoints can never be misread.
inline void append_native_exx_kernel_specs(
    NativeExxIdentity& identity,
    const std::vector<NativeExxKernelSpec>& specs)
{
    const bool legacy_single_erfc = specs.size() == 1 && specs[0].kernel_type == 1;
    if (specs.empty() || legacy_single_erfc)
    {
        return;
    }
    identity.layout.push_back(-1001);
    identity.layout.push_back(static_cast<int>(specs.size()));
    for (const auto& spec : specs)
    {
        identity.layout.push_back(spec.kernel_type);
        identity.layout.push_back(native_exx_singularity_code(spec.singularity));
        identity.geometry_field.push_back(spec.alpha);
        identity.geometry_field.push_back(spec.omega);
    }
}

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
