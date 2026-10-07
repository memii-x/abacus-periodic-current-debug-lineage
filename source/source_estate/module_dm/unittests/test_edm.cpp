#include "source_lcao/edm.h"
#include "source_cell/klist.h"
#include <gtest/gtest.h>
#include <stdexcept>

class ForceEdmTestAccess
{
public:
    using Complex = std::complex<double>;
    static module_dm::DensityMatrix<Complex,double> compute(const CalEDM<Complex>& producer,
        const elecstate::ElecState* bands, const psi::Psi<Complex>& states,
        const module_dm::DensityMatrix<Complex,double>& density, const K_Vectors& points,
        const Parallel_Orbitals& layout, const UnitCell& cell, Record_adj& adjacency)
    {
        const int spin = 1;
        const int band_count = 2;
        return producer.cal_edm(bands, states, density, points, layout, spin, band_count, cell, adjacency);
    }
};

TEST(ForceEdm, FullGridEdmkDoesNotAccessRepresentativeBandMetadata)
{
    using Complex = std::complex<double>;
    Parallel_Orbitals pv;
    pv.init(2, 2, 1, MPI_COMM_WORLD);
    const std::vector<ModuleBase::Vector3<double>> points = {{0.125,0,0}, {-0.125,0,0}};
    K_Vectors kv;
    kv.set_nks(2);
    kv.kvec_d = points;
    const int channels = 1;
    const int count = 2;
    const int physical_spin = 1;
    module_dm::DensityMatrix<Complex,double> dm(&pv, channels, points, count, physical_spin);
    dm.edmk.resize(count);
    for (int k = 0; k < count; ++k)
    {
        dm.edmk[k].create(pv.get_col_size(), pv.get_row_size());
        for (int i = 0; i < pv.get_local_size(); ++i) { dm.edmk[k].c[i] = k + 1.0; }
    }
    const bool k_first = true;
    psi::Psi<Complex> states(count, pv.get_col_size(), pv.get_row_size(), pv.get_row_size(), k_first);
    UnitCell cell;
    cell.nat = 0; // empty real-space topology isolates the metadata access regression
    Record_adj adjacency;
    const elecstate::ElecState* no_band_metadata = nullptr;
    CalEDM<Complex> producer;
    const auto result = ForceEdmTestAccess::compute(producer, no_band_metadata, states, dm, kv, pv, cell, adjacency);
    const auto& actual = result.get_dmk_vec();
    ASSERT_EQ(actual.size(), 2U);
    for (int k = 0; k < count; ++k)
    {
        for (const auto& value : actual[k]) { EXPECT_DOUBLE_EQ(value.real(), k + 1.0); }
    }
    dm.edmk.resize(1);
    EXPECT_THROW(ForceEdmTestAccess::compute(producer, no_band_metadata, states, dm, kv, pv,
                                            cell, adjacency), std::invalid_argument);
}
