#include "source_lcao/module_rt/overlap_force_snapshot.h"
#include "source_lcao/module_rt/overlap_force_view.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>
#include <complex>
#include <cstdint>
#include <cstring>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace
{
template <typename T> T take(const std::string& data, std::size_t& offset)
{
    if (offset+sizeof(T) > data.size()) { throw std::runtime_error("truncated test record"); }
    T value;
    std::memcpy(&value, data.data()+offset, sizeof(T));
    offset += sizeof(T);
    return value;
}

void check_ordinary_snapshot(ModuleRT::UnitaryStateIdentity id,
                             const module_rt::OverlapForceView& view,
                             const std::string& legacy)
{
    // The ordinary formats change the magic and the sewing-generation field only.
    std::string expected = legacy;
    const std::uint64_t no_sewing = 0;
    const std::size_t generation_offset = 8 + 4 * sizeof(std::uint64_t);
    std::memcpy(&expected[generation_offset], &no_sewing, sizeof(no_sewing));
    expected.replace(0, 8, "RTOVL002");
    id.sewing_generation = 0;
    std::ostringstream accepted;
    module_rt::write_trial_overlap_snapshot(accepted, id, 2, view);
    EXPECT_EQ(accepted.str(), expected);

    auto trial_view = view;
    const std::complex<double> marker(-2.0, 3.5);
    const std::vector<std::complex<double>> candidate_dmk(view.local_size, marker);
    trial_view.dmk = candidate_dmk.data();
    trial_view.b = nullptr;
    trial_view.y = nullptr;
    id.layer = ModuleRT::UnitaryStateLayer::Trial;
    expected.replace(0, 8, "RTQHS001");
    const std::size_t block_bytes = view.local_size * sizeof(std::complex<double>);
    const std::size_t trial_size = expected.size() - 2 * block_bytes;
    expected.resize(trial_size);
    if (block_bytes)
    {
        const std::size_t q_offset = trial_size - block_bytes;
        std::memcpy(&expected[q_offset], candidate_dmk.data(), block_bytes);
    }
    std::ostringstream trial;
    module_rt::write_trial_overlap_snapshot(trial, id, 2, trial_view);
    EXPECT_EQ(trial.str(), expected);

    std::ostringstream rejected;
    EXPECT_THROW(module_rt::write_overlap_force_snapshot(rejected, id, 2, view), std::invalid_argument);
    id.sewing_generation = 1;
    EXPECT_THROW(module_rt::write_trial_overlap_snapshot(rejected, id, 2, trial_view), std::invalid_argument);
    id.sewing_generation = 0;
    trial_view.direction = 1;
    EXPECT_THROW(module_rt::write_trial_overlap_snapshot(rejected, id, 2, trial_view), std::invalid_argument);
    trial_view.direction = 2;
    id.layer = ModuleRT::UnitaryStateLayer::Accepted;
    if (view.local_size != 0)
    {
        EXPECT_THROW(module_rt::write_trial_overlap_snapshot(rejected, id, 2, trial_view), std::invalid_argument);
    }
    EXPECT_TRUE(rejected.str().empty());
}

void check_snapshot(const bool distribute_rows)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    ASSERT_TRUE(size == 1 || size == 2 || size == 4);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> ranks(size);
    for (int i = 0; i < size; ++i) { ranks[i] = size-1-i; }
    const int grid_rows = distribute_rows ? size : 1;
    const int grid_cols = size/grid_rows;
    Cblacs_gridmap(&context, ranks.data(), grid_rows, grid_rows, grid_cols);
    {
        Parallel_Orbitals layout;
        layout.set(2, 2, 1, context);
        EXPECT_EQ(layout.get_coord_row(), (size-1-rank)%grid_rows);
        EXPECT_EQ(layout.get_coord_col(), (size-1-rank)/grid_rows);
        if (size == 4)
        {
            if (distribute_rows)
            {
                EXPECT_EQ(layout.nrow, rank < 2 ? 0 : 1);
                EXPECT_EQ(layout.ncol, 2);
            }
            else
            {
                EXPECT_EQ(layout.nrow, 2);
                EXPECT_EQ(layout.ncol, rank < 2 ? 0 : 1);
            }
        }
        const int trace[2] = {0,1};
        layout.set_atomic_trace(trace, 2, 2);
        const std::size_t count = layout.get_local_size();
        std::vector<std::complex<double>> matrix(count);
        for (std::size_t i = 0; i < count; ++i) { matrix[i] = {0.5+double(i),-0.3-double(i)}; }
        const ModuleBase::Vector3<double> k(0.1,0.2,0.3);
        const ModuleBase::Vector3<double> a(0.01,0.02,0.03);
        const ModuleBase::Vector3<double> e(0.2,-0.3,0.4);
        const module_rt::OverlapForceView view{1,3,0,2,layout,k,a,e,count,
            matrix.data(),matrix.data(),matrix.data(),matrix.data(),matrix.data()};
        ModuleRT::UnitaryStateIdentity id;
        id.layer = ModuleRT::UnitaryStateLayer::Accepted;
        id.electronic_step = 2;
        id.scf_iteration = 5;
        id.source_version = 8;
        id.sewing_generation = 3;
        id.time = 0.02;
        id.a_ha = a;
        std::ostringstream out;
        module_rt::write_overlap_force_snapshot(out,id,2,view);
        const auto data = out.str();
        EXPECT_EQ(data.substr(0,8),"RTOVL001");
        std::size_t offset = 8;
        EXPECT_EQ(take<std::uint64_t>(data,offset),UINT64_C(0x0102030405060708));
        for (const std::int64_t value : {2,5,8,3})
        { EXPECT_EQ(take<std::int64_t>(data,offset),value); }
        EXPECT_DOUBLE_EQ(take<double>(data,offset),id.time);
        for (int d=0; d<3; ++d) { EXPECT_DOUBLE_EQ(take<double>(data,offset),a[d]); }
        for (int d=0; d<3; ++d) { EXPECT_DOUBLE_EQ(take<double>(data,offset),e[d]); }
        for (const std::int64_t value : {1,3,0,2})
        { EXPECT_EQ(take<std::int64_t>(data,offset),value); }
        for (int d=0; d<3; ++d) { EXPECT_DOUBLE_EQ(take<double>(data,offset),k[d]); }
        for (const int value : {2,2,layout.nrow,layout.ncol,layout.desc[8],grid_rows,grid_cols,
                               layout.get_coord_row(),layout.get_coord_col(),0,1})
        { EXPECT_EQ(take<std::int64_t>(data,offset),value); }
        for (int row=0; row<layout.nrow; ++row)
        { EXPECT_EQ(take<std::int64_t>(data,offset),layout.local2global_row(row)); }
        for (int col=0; col<layout.ncol; ++col)
        { EXPECT_EQ(take<std::int64_t>(data,offset),layout.local2global_col(col)); }
        EXPECT_EQ(take<std::int64_t>(data,offset),static_cast<std::int64_t>(count));
        for (int m=0; m<5; ++m)
        {
            for (const auto value : matrix)
            {
                EXPECT_DOUBLE_EQ(take<double>(data,offset),value.real());
                EXPECT_DOUBLE_EQ(take<double>(data,offset),value.imag());
            }
        }
        EXPECT_EQ(offset,data.size());
        check_ordinary_snapshot(id, view, data);
        std::ostringstream rejected;
        id.a_ha.x += 0.001;
        EXPECT_THROW(module_rt::write_overlap_force_snapshot(rejected,id,2,view),std::invalid_argument);
        id.a_ha = a;
        id.source_version = 0;
        EXPECT_THROW(module_rt::write_overlap_force_snapshot(rejected,id,2,view),std::invalid_argument);
        id.source_version = 8;
        auto bad_view = view;
        bad_view.local_size += 1;
        EXPECT_THROW(module_rt::write_overlap_force_snapshot(rejected,id,2,bad_view),std::invalid_argument);
        EXPECT_TRUE(rejected.str().empty());
        std::ostringstream failed;
        failed.setstate(std::ios::badbit);
        EXPECT_THROW(module_rt::write_overlap_force_snapshot(failed,id,2,view),std::runtime_error);
        if (count > 0)
        {
            matrix[0] = {std::numeric_limits<double>::quiet_NaN(),0.0};
            EXPECT_THROW(module_rt::write_overlap_force_snapshot(rejected,id,2,view),std::invalid_argument);
            EXPECT_TRUE(rejected.str().empty());
        }
    }
    Cblacs_gridexit(context);
}
}

TEST(OverlapForceSnapshot, ActualLayoutIdentityPayloadAndRejection) { check_snapshot(false); }
TEST(OverlapForceSnapshot, EmptyRowsIdentityPayloadAndRejection) { check_snapshot(true); }
