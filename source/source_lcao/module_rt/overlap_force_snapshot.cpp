#include "overlap_force_snapshot.h"
#include "overlap_force_view.h"
#include "unitary_full_state.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ostream>
#include <stdexcept>

namespace module_rt
{
namespace
{
template <typename T> void scalar(std::ostream& out, const T value)
{ out.write(reinterpret_cast<const char*>(&value), sizeof(value)); }
void integer(std::ostream& out, const std::int64_t value) { scalar(out, value); }
void finite(const double value)
{
    if (!std::isfinite(value)) { throw std::invalid_argument("Nonfinite overlap-force snapshot"); }
}
void write_record(std::ostream& out, const ModuleRT::UnitaryStateIdentity& id,
    const int nat, const OverlapForceView& v, const char* magic, const int matrix_count)
{
    const auto& p = v.layout;
    const int n = p.get_global_row_size();
    const int nr = p.get_row_size();
    const int nc = p.get_col_size();
    const int leading = std::max(1, nr);
    if (id.electronic_step < 0 || id.scf_iteration <= 0
        || n <= 0 || p.get_global_col_size() != n || nr < 0 || nc < 0
        || v.local_size != static_cast<std::size_t>(nr)*nc
        || v.local_size != static_cast<std::size_t>(p.get_local_size())
        || nat <= 0 || !p.iat2iwt_ || p.iat2iwt_[0] != 0
        || v.ik < 0 || v.ik >= v.nks || v.spin < 0 || v.spin > 1
        || v.direction < 0 || v.direction > 2
        || p.get_coord_row() < 0 || p.get_coord_row() >= p.get_dim0()
        || p.get_coord_col() < 0 || p.get_coord_col() >= p.get_dim1())
    { throw std::invalid_argument("Invalid overlap-force snapshot metadata"); }
#ifdef __MPI
    if (p.desc[8] != leading)
    { throw std::invalid_argument("Unsupported padded overlap-force snapshot layout"); }
#endif
    finite(id.time);
    for (int d = 0; d < 3; ++d)
    {
        finite(id.a_ha[d]);
        finite(v.a_ha[d]);
        finite(v.electric_field_ry[d]);
        finite(v.kvec_d[d]);
        if (id.a_ha[d] != v.a_ha[d])
        { throw std::invalid_argument("Overlap force does not consume accepted A"); }
    }
    for (int atom = 0; atom < nat; ++atom)
    {
        const int end = atom+1 < nat ? p.iat2iwt_[atom+1] : n;
        if (p.iat2iwt_[atom] < 0 || end <= p.iat2iwt_[atom] || end > n)
        { throw std::invalid_argument("Invalid overlap-force atom trace"); }
    }
    const std::complex<double>* matrices[] = {v.h, v.s, v.dmk, v.b, v.y};
    for (int block = 0; block < matrix_count; ++block)
    {
        const auto* matrix = matrices[block];
        if (v.local_size && !matrix) { throw std::invalid_argument("Null overlap-force matrix"); }
        for (std::size_t i = 0; i < v.local_size; ++i)
        {
            finite(matrix[i].real());
            finite(matrix[i].imag());
        }
    }
    out.write(magic, 8);
    scalar<std::uint64_t>(out, UINT64_C(0x0102030405060708));
    integer(out, id.electronic_step);
    integer(out, id.scf_iteration);
    scalar<std::uint64_t>(out, id.source_version);
    scalar<std::uint64_t>(out, id.sewing_generation);
    scalar(out, id.time);
    for (int d = 0; d < 3; ++d) { scalar(out, v.a_ha[d]); }
    for (int d = 0; d < 3; ++d) { scalar(out, v.electric_field_ry[d]); }
    integer(out, v.ik);
    integer(out, v.nks);
    integer(out, v.spin);
    integer(out, v.direction);
    for (int d = 0; d < 3; ++d) { scalar(out, v.kvec_d[d]); }
    for (const int value : {n, nat, nr, nc, leading, p.get_dim0(), p.get_dim1(),
                           p.get_coord_row(), p.get_coord_col()})
    { integer(out, value); }
    for (int atom = 0; atom < nat; ++atom) { integer(out, p.iat2iwt_[atom]); }
    for (int row = 0; row < nr; ++row) { integer(out, p.local2global_row(row)); }
    for (int col = 0; col < nc; ++col) { integer(out, p.local2global_col(col)); }
    integer(out, v.local_size);
    static_assert(sizeof(std::complex<double>) == 2*sizeof(double), "Complex snapshot layout");
    const std::size_t bytes = v.local_size*sizeof(std::complex<double>);
    for (int block = 0; block < matrix_count; ++block)
    {
        if (bytes) { out.write(reinterpret_cast<const char*>(matrices[block]), bytes); }
    }
    if (!out) { throw std::runtime_error("Cannot write overlap-force snapshot"); }
}
} // namespace

void write_overlap_force_snapshot(std::ostream& out,
    const ModuleRT::UnitaryStateIdentity& id, const int nat, const OverlapForceView& v)
{
    if (id.layer != ModuleRT::UnitaryStateLayer::Accepted || id.source_version == 0 || id.sewing_generation == 0)
    { throw std::invalid_argument("Invalid accepted overlap-force snapshot identity"); }
    write_record(out, id, nat, v, "RTOVL001", 5);
}

void write_trial_overlap_snapshot(std::ostream& out,
    const ModuleRT::UnitaryStateIdentity& id, const int nat, const OverlapForceView& v)
{
    if (id.sewing_generation != 0 || (id.electronic_step > 0 && id.source_version == 0) || v.direction != 2)
    { throw std::invalid_argument("Invalid ordinary sHG endpoint snapshot identity"); }
    if (id.layer == ModuleRT::UnitaryStateLayer::Trial)
    {
        write_record(out, id, nat, v, "RTQHS001", 3);
    }
    else if (id.layer == ModuleRT::UnitaryStateLayer::Accepted)
    {
        write_record(out, id, nat, v, "RTOVL002", 5);
    }
    else
    {
        throw std::invalid_argument("Invalid ordinary sHG snapshot layer");
    }
}
}
