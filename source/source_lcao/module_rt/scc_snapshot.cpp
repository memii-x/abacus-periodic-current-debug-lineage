#include "scc_snapshot.h"
#include "unitary_full_state.h"
#include <cmath>
#include <cstdint>
#include <ostream>
#include <stdexcept>

namespace ModuleRT
{
namespace
{
template <typename T> void scalar(std::ostream& output, const T value)
{
    output.write(reinterpret_cast<const char*>(&value), sizeof(value));
}
void integer(std::ostream& output, const std::int64_t value) { scalar(output, value); }
void finite(const double value)
{
    if (!std::isfinite(value)) { throw std::invalid_argument("Nonfinite SCC snapshot value"); }
}
void finish(std::ostream& output)
{
    output.flush();
    if (!output) { throw std::runtime_error("Cannot write SCC snapshot"); }
}
void check_identity(const UnitaryStateIdentity& id)
{
    if (id.layer != UnitaryStateLayer::Accepted || id.electronic_step < 0
        || id.scf_iteration <= 0 || id.source_version == 0 || id.sewing_generation == 0)
    { throw std::invalid_argument("SCC snapshot requires accepted source identity"); }
    finite(id.time);
    finite(id.a_ha.x);
    finite(id.a_ha.y);
    finite(id.a_ha.z);
}
void identity(std::ostream& out, const UnitaryStateIdentity& id)
{
    integer(out, id.electronic_step);
    integer(out, id.scf_iteration);
    scalar<std::uint64_t>(out, id.source_version);
    scalar<std::uint64_t>(out, id.sewing_generation);
    scalar(out, id.time);
    scalar(out, id.a_ha.x);
    scalar(out, id.a_ha.y);
    scalar(out, id.a_ha.z);
}
void check_identity(const NativeSccIdentity& id)
{
    if (id.step <= 0 || id.iteration <= 0 || id.left_version == 0)
    { throw std::invalid_argument("Invalid native RT step, iteration or left history"); }
    finite(id.time_fs);
    for (const double x : id.a_state) { finite(x); }
}
void identity(std::ostream& out, const NativeSccIdentity& id)
{
    integer(out,id.step);
    integer(out,id.iteration);
    scalar<std::uint64_t>(out,id.left_version);
    integer(out,0);
    scalar(out,id.time_fs);
    for (const double x : id.a_state) { scalar(out,x); }
}
void check_matrix(const ModuleBase::matrix& value, const int rows, const int columns)
{
    if (value.nr != rows || value.nc != columns || rows <= 0 || columns < 0
        || (columns > 0 && value.c == nullptr))
    { throw std::invalid_argument("SCC snapshot matrix shape mismatch"); }
    const std::size_t count = static_cast<std::size_t>(rows)*columns;
    for (std::size_t i=0; i<count; ++i) { finite(value.c[i]); }
}
void matrix(std::ostream& out, const ModuleBase::matrix& value)
{
    const std::size_t count = static_cast<std::size_t>(value.nr)*value.nc;
    if (count > 0) { out.write(reinterpret_cast<const char*>(value.c), count*sizeof(double)); }
}
}

void write_scc_grid_snapshot(std::ostream& out, const SccGridSnapshot& grid)
{
    const auto& n = grid.dimensions;
    const std::size_t ng = grid.gdirect.size();
    if (n[0]<=0 || n[1]<=0 || n[2]<=0 || grid.nplane<0 || grid.startz<0
        || grid.startz>n[2] || grid.nplane>n[2]-grid.startz
        || grid.poolsize<=0 || grid.poolrank<0 || grid.poolrank>=grid.poolsize
        || (grid.nspin!=1 && grid.nspin!=2 && grid.nspin!=4) || grid.gamma_only
        || grid.tpiba<=0 || grid.total_g<static_cast<std::int64_t>(ng)
        || grid.gcar.size()!=ng || grid.gsquared.size()!=ng
        || grid.ig0 < -1 || grid.ig0>=static_cast<std::int64_t>(ng)
        || grid.atom_types.size()!=grid.tau.size() || grid.species.empty())
    { throw std::invalid_argument("Invalid SCC grid snapshot metadata"); }
    finite(grid.tpiba);
    for (std::size_t g=0; g<ng; ++g)
    {
        finite(grid.gsquared[g]);
        if (grid.gsquared[g]<0) { throw std::invalid_argument("Negative SCC G squared"); }
        for (int d=0; d<3; ++d)
        {
            finite(grid.gdirect[g][d]);
            finite(grid.gcar[g][d]);
            if (std::abs(grid.gdirect[g][d]-std::round(grid.gdirect[g][d]))>1e-8)
            { throw std::invalid_argument("Noninteger SCC reciprocal index"); }
        }
    }
    for (std::size_t a=0; a<grid.tau.size(); ++a)
    {
        if (grid.atom_types[a]<0 || grid.atom_types[a]>=static_cast<int>(grid.species.size()))
        { throw std::invalid_argument("Invalid SCC atom type"); }
        for (const double x : grid.tau[a]) { finite(x); }
    }
    for (const auto& s : grid.species)
    {
        if (s.r.size()<3 || s.r.size()%2!=1 || s.rab.size()!=s.r.size() || s.rho_at.size()!=s.r.size())
        { throw std::invalid_argument("Invalid SCC radial Simpson mesh"); }
        for (std::size_t i=0; i<s.r.size(); ++i)
        {
            finite(s.r[i]);
            finite(s.rab[i]);
            finite(s.rho_at[i]);
        }
    }
    out.write("RTSCC001",8);
    scalar<std::uint64_t>(out, UINT64_C(0x0102030405060708));
    for (const int v : n) { integer(out,v); }
    integer(out,grid.startz);
    integer(out,grid.nplane);
    integer(out,grid.poolrank);
    integer(out,grid.poolsize);
    integer(out,grid.nspin);
    integer(out,grid.total_g);
    integer(out,grid.ig0);
    scalar(out,grid.tpiba);
    integer(out,ng);
    for (std::size_t g=0; g<ng; ++g)
    {
        for (const double x : grid.gdirect[g]) { scalar(out,x); }
        for (const double x : grid.gcar[g]) { scalar(out,x); }
        scalar(out,grid.gsquared[g]);
    }
    integer(out,grid.tau.size());
    for (std::size_t a=0; a<grid.tau.size(); ++a)
    {
        integer(out,grid.atom_types[a]);
        for (const double x : grid.tau[a]) { scalar(out,x); }
    }
    integer(out,grid.species.size());
    for (const auto& s : grid.species)
    {
        integer(out,s.r.size());
        for (const auto* values : {&s.r,&s.rab,&s.rho_at})
        { for (const double x : *values) { scalar(out,x); } }
    }
    finish(out);
}

namespace
{
template <typename Identity>
void natural(std::ostream& out, const char* tag, const Identity& id,
    const ModuleBase::matrix& before, const ModuleBase::matrix& after,
    const ModuleBase::matrix& vnew, const ModuleBase::matrix& charge_before,
    const ModuleBase::matrix& charge_after)
{
    check_identity(id);
    for (const auto* v : {&before,&after,&vnew,&charge_before,&charge_after})
    { check_matrix(*v,vnew.nr,vnew.nc); }
    const std::size_t count = static_cast<std::size_t>(vnew.nr)*vnew.nc;
    for (std::size_t i=0; i<count; ++i)
    {
        if (vnew.c[i] != after.c[i]-before.c[i])
        { throw std::invalid_argument("Natural SCC increment differs from captured potential update"); }
    }
    out.write(tag,8);
    identity(out,id);
    integer(out,vnew.nr);
    integer(out,vnew.nc);
    for (const auto* v : {&before,&after,&vnew,&charge_before,&charge_after}) { matrix(out,*v); }
    finish(out);
}

template <typename Identity>
void consumer(std::ostream& out, const char* tag, const Identity& id,
    const ModuleBase::matrix& vnew)
{
    check_identity(id);
    check_matrix(vnew,vnew.nr,vnew.nc);
    out.write(tag,8);
    identity(out,id);
    integer(out,vnew.nr);
    integer(out,vnew.nc);
    matrix(out,vnew);
    finish(out);
}
}
void write_scc_natural_snapshot(std::ostream& out, const UnitaryStateIdentity& id,
    const ModuleBase::matrix& before, const ModuleBase::matrix& after, const ModuleBase::matrix& vnew,
    const ModuleBase::matrix& charge_before, const ModuleBase::matrix& charge_after)
{
    natural(out,"SCCNAT01",id,before,after,vnew,charge_before,charge_after);
}
void write_scc_consumer_snapshot(std::ostream& out, const UnitaryStateIdentity& id, const ModuleBase::matrix& vnew)
{
    consumer(out,"SCCUSE01",id,vnew);
}
void write_scc_natural_snapshot(std::ostream& out, const NativeSccIdentity& id,
    const ModuleBase::matrix& before, const ModuleBase::matrix& after, const ModuleBase::matrix& vnew,
    const ModuleBase::matrix& rho_in, const ModuleBase::matrix& rho_out)
{
    natural(out,"SCCNATF1",id,before,after,vnew,rho_in,rho_out);
}
void write_scc_consumer_snapshot(std::ostream& out, const NativeSccIdentity& id, const ModuleBase::matrix& vnew)
{
    consumer(out,"SCCUSEF1",id,vnew);
}
}
