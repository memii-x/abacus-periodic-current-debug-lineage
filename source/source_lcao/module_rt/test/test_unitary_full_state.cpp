#include "source_lcao/module_rt/unitary_full_state.h"
#include <gtest/gtest.h>
#include <limits>

TEST(BerryOccupationCompatibility, RecordedAlAsAndMoS2WeightsRemainUnchanged)
{
    for (const int spin : {1, 2})
    {
        for (const bool alas : {false, true})
        {
            const int occupied = alas ? 36 : 13;
            const double full = alas ? 0.002 : 0.01388888888888892;
            const double valence = alas ? 0.001999999656999727 : 0.01388888883756510;
            const double tail = alas ? 8.617636815255730e-10 : 0.0;
            ModuleBase::matrix weights(1, occupied + 1);
            for (int band = 0; band < occupied; ++band) { weights(0, band) = full; }
            weights(0, occupied - 1) = valence;
            weights(0, occupied) = tail;
            const ModuleBase::matrix before(weights);
            const std::vector<double> wk = {full};
            const double electrons = 2.0 * occupied;
            const auto descriptor = ModuleRT::classify_berry_occupations(weights, wk, electrons, spin, 1e-12);
            EXPECT_TRUE(descriptor.supported());
            EXPECT_EQ(descriptor.occupied_bands, occupied);
            EXPECT_EQ(descriptor.kind, ModuleRT::BerryOccupationKind::LeadingBandManifold);
            for (int band = 0; band <= occupied; ++band)
            {
                EXPECT_DOUBLE_EQ(weights(0, band), before(0, band));
            }
        }
    }
}

TEST(BerryOccupationCompatibility, InvalidMetadataStillRejected)
{
    ModuleBase::matrix weights(1, 2);
    weights(0, 0) = 1.0;
    weights(0, 1) = 0.0;
    const std::vector<double> wk = {1.0};
    EXPECT_TRUE(ModuleRT::valid_insulating_berry_weights(weights, wk, 2.0, 1, 1e-12));
    EXPECT_FALSE(ModuleRT::classify_berry_occupations(weights, wk, 6.0, 1, 1e-12).supported());
    weights(0, 1) = -1e-10;
    EXPECT_FALSE(ModuleRT::classify_berry_occupations(weights, wk, 2.0, 1, 1e-12).supported());
    weights(0, 1) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(ModuleRT::classify_berry_occupations(weights, wk, 2.0, 1, 1e-12).supported());
}

TEST(UnitaryFullState, IdentityFullBzMapIsStrictlyRecognized)
{
    K_Vectors representatives;
    const ModuleBase::Vector3<double> first(0.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> second(0.25, 0.0, 0.0);
    representatives.kstars.resize(2);
    representatives.kstars[0].emplace(0, first);
    representatives.kstars[1].emplace(0, second);

    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {first, second};
    mapping.full_weights = {0.5, 0.5};
    mapping.representative_points = mapping.full_points;
    mapping.representative_indices = {0, 1};
    mapping.member_operations = {0, 0};
    mapping.restoration_indices = {0, 1};
    mapping.star_sizes = {1, 1};
    mapping.permitted_operations = {0};
    EXPECT_TRUE(ModuleRT::is_identity_full_bz_map(representatives, mapping));

    mapping.member_operations[1] = 1;
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.member_operations[1] = 0;
    mapping.permitted_operations = {0, 1};
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));

    // An unreduced point count is not sufficient for the full-BZ bypass.
    mapping.permitted_operations = {0};
    mapping.restoration_indices = {1, 0};
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.restoration_indices = {0, 1};
    mapping.representative_indices = {1, 0};
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.representative_indices = {0, 1};
    representatives.kstars[1][0] = first;
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    representatives.kstars[1][0] = second;
    mapping.full_weights[1] = -0.5;
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.full_weights[1] = 0.5;
    EXPECT_TRUE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
}
