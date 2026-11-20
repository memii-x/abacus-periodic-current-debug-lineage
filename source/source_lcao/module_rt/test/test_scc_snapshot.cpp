#include "source_lcao/module_rt/scc_snapshot.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include <gtest/gtest.h>
#include <cstring>
#include <limits>
#include <sstream>

namespace
{
ModuleRT::UnitaryStateIdentity accepted()
{
    ModuleRT::UnitaryStateIdentity id;
    id.layer = ModuleRT::UnitaryStateLayer::Accepted;
    id.electronic_step = 1;
    id.scf_iteration = 7;
    id.source_version = 3;
    id.sewing_generation = 2;
    id.time = 0.01;
    return id;
}
}

TEST(SccSnapshot, CapturesExactNaturalIncrementAndConsumerWithoutMutation)
{
    ModuleBase::matrix before(2,3);
    ModuleBase::matrix after(2,3);
    ModuleBase::matrix delta(2,3);
    ModuleBase::matrix rho(2,3);
    for (int i=0; i<6; ++i)
    {
        before.c[i]=2.0+i*0.125;
        after.c[i]=before.c[i]+(i+1)*1e-10;
        delta.c[i]=after.c[i]-before.c[i];
        rho.c[i]=0.01*(i+1);
    }
    const ModuleBase::matrix original(delta);
    std::ostringstream out(std::ios::binary);
    const auto id=accepted();
    ModuleRT::write_scc_natural_snapshot(out,id,before,after,delta,rho,rho);
    const std::string natural=out.str();
    EXPECT_EQ(natural.substr(0,8),"SCCNAT01");
    EXPECT_EQ(natural.size(),8+8*8+2*8+5*6*sizeof(double));
    // Verify the serialized source and the actual vnew payload, not just sizes.
    unsigned long long source=0;
    std::memcpy(&source,natural.data()+8+2*8,8);
    EXPECT_EQ(source,3u);
    EXPECT_EQ(std::memcmp(natural.data()+88+2*6*8,delta.c,6*8),0);
    ModuleRT::write_scc_consumer_snapshot(out,id,delta);
    const std::string consumer=out.str().substr(natural.size());
    EXPECT_EQ(consumer.substr(0,8),"SCCUSE01");
    EXPECT_EQ(std::memcmp(consumer.data()+88,original.c,6*8),0);
    EXPECT_EQ(std::memcmp(delta.c,original.c,6*8),0);
}

TEST(SccSnapshot, NativeFullKUsesLeftSourceWithoutSewing)
{
    ModuleRT::NativeSccIdentity id = {2, 3, 2, 0.02, {{0, 0, 0.1}}};
    ModuleBase::matrix zero(1, 1);
    std::ostringstream out;
    ModuleRT::write_scc_natural_snapshot(out, id, zero, zero, zero, zero, zero);
    const auto natural = out.str();
    EXPECT_EQ(natural.substr(0, 8), "SCCNATF1");
    unsigned long long generation = 1;
    std::memcpy(&generation, natural.data() + 8 + 3 * 8, 8);
    EXPECT_EQ(generation, 0u);
    ModuleRT::write_scc_consumer_snapshot(out, id, zero);
    EXPECT_EQ(out.str().substr(natural.size(), 8), "SCCUSEF1");
    id.left_version = 0;
    EXPECT_THROW(ModuleRT::write_scc_consumer_snapshot(out, id, zero), std::invalid_argument);
}

TEST(SccSnapshot, RejectsWrongSourceIncrementShapeNonfiniteAndFailedStream)
{
    ModuleBase::matrix zero(1,3);
    ModuleBase::matrix bad(1,3);
    bad(0,0)=1.0;
    std::ostringstream out;
    auto id=accepted();
    EXPECT_THROW(ModuleRT::write_scc_natural_snapshot(out,id,zero,zero,bad,zero,zero),std::invalid_argument);
    EXPECT_TRUE(out.str().empty());
    id.layer=ModuleRT::UnitaryStateLayer::Trial;
    EXPECT_THROW(ModuleRT::write_scc_consumer_snapshot(out,id,zero),std::invalid_argument);
    id=accepted();
    ModuleBase::matrix shape(2,3);
    EXPECT_THROW(ModuleRT::write_scc_natural_snapshot(out,id,zero,shape,zero,zero,zero),std::invalid_argument);
    bad(0,0)=std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(ModuleRT::write_scc_consumer_snapshot(out,id,bad),std::invalid_argument);
    out.setstate(std::ios::badbit);
    EXPECT_THROW(ModuleRT::write_scc_consumer_snapshot(out,id,zero),std::runtime_error);
}

TEST(SccSnapshot, RecordsExplicitGridAndRejectsAmbiguousLayout)
{
    ModuleRT::SccGridSnapshot grid;
    grid.dimensions={{2,3,4}};
    grid.startz=2;
    grid.nplane=2;
    grid.poolrank=0; // rank is deliberately not inferred from slab offset
    grid.poolsize=2;
    grid.total_g=2;
    grid.tpiba=1.25;
    grid.gdirect={{{0,0,0}},{{1,-1,0}}};
    grid.gcar={{{0,0,0}},{{1.5,-1,0}}};
    grid.gsquared={0,3.25};
    grid.ig0=0;
    grid.atom_types={0};
    grid.tau={{{0.1,0.2,0.3}}};
    ModuleRT::SccRadialSnapshot radial;
    radial.r={0,0.5,1};
    radial.rab={0.5,0.5,0.5};
    radial.rho_at={0,1,0};
    grid.species={radial};
    std::ostringstream out;
    ModuleRT::write_scc_grid_snapshot(out,grid);
    EXPECT_EQ(out.str().substr(0,8),"RTSCC001");
    grid.nplane=3;
    EXPECT_THROW(ModuleRT::write_scc_grid_snapshot(out,grid),std::invalid_argument);
    grid.nplane=2;
    grid.gamma_only=true;
    EXPECT_THROW(ModuleRT::write_scc_grid_snapshot(out,grid),std::invalid_argument);
    grid.gamma_only=false;
    grid.gdirect[1][0]=0.5;
    EXPECT_THROW(ModuleRT::write_scc_grid_snapshot(out,grid),std::invalid_argument);
}
