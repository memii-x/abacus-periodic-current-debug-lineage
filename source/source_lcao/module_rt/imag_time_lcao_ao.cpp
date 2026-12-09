#include "imag_time_lcao_ao.h"

#include "source_base/parallel_reduce.h"
#include "source_base/constants.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_io/module_hs/pos_op_mat.h"
#include "source_io/module_unk/unk_overlap_lcao.h"

#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = ModuleBase::ComplexMatrix;
using Vector = ModuleBase::Vector3<double>;

void save_link(CrossKLinks& output, const LcaoForwardLink& link, const K_Vectors& kv,
               const Parallel_Orbitals& layout, const Complex* local)
{
    if (output[link.axis].empty())
    {
        output[link.axis].resize(kv.get_nks());
    }
    output[link.axis][link.left] = gather_lcao_square(layout, local, true);
}
} // namespace

Matrix gather_lcao_square(const Parallel_Orbitals& layout, const Complex* local, const bool column_major)
{
    const int rows = layout.get_global_row_size();
    const int cols = layout.get_global_col_size();
    if (rows <= 0 || rows != cols || rows > std::numeric_limits<int>::max() / cols
        || (layout.nloc != 0 && local == nullptr))
    {
        throw std::invalid_argument("sHG requires a valid square LCAO layout");
    }
    Matrix result(rows, cols);
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int global_col = layout.local2global_col(col);
        for (int row = 0; row < layout.nrow; ++row)
        {
            const int global_row = layout.local2global_row(row);
            const int index = column_major ? row + layout.nrow * col : col + layout.ncol * row;
            result(global_row, global_col) = local[index];
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(result.c, result.size, MPI_SUM, layout.comm());
#endif
    return result;
}

Matrix gather_lcao_square_owner(const Parallel_Orbitals& layout, const Complex* local,
                                const bool column_major, const int owner)
{
#ifndef __MPI
    return gather_lcao_square(layout, local, column_major);
#else
    const int size = layout.get_global_row_size();
    Matrix partial(size, size);
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int global_col = layout.local2global_col(col);
        for (int row = 0; row < layout.nrow; ++row)
        {
            const int global_row = layout.local2global_row(row);
            const int index = column_major ? row + layout.nrow * col : col + layout.ncol * row;
            partial(global_row, global_col) = local[index];
        }
    }
    int rank = 0;
    int ranks = 1;
    Parallel_Reduce::communicator_info(layout.comm(), ranks, rank);
    Matrix result;
    if (rank == owner) { result.create(size, size); }
    Parallel_Reduce::reduce_root(partial.c, result.c, partial.size, MPI_SUM, owner, layout.comm());
    return result;
#endif
}

std::array<int, 3> full_lcao_mp_mesh(const K_Vectors& kv)
{
    const std::array<int, 3> shape = {{kv.nmp[0], kv.nmp[1], kv.nmp[2]}};
    const int kpoints = kv.get_nks();
    int total = 1;
    for (const int extent : shape)
    {
        if (extent < 1 || total > kpoints / extent)
        {
            throw std::invalid_argument("sHG requires a full uniform MP mesh in one k pool");
        }
        total *= extent;
    }
    if (total != kpoints || total != kv.get_nkstot()
        || kv.kvec_d.size() < static_cast<std::size_t>(total) || kv.kvec_c.size() < static_cast<std::size_t>(total))
    {
        throw std::invalid_argument("sHG requires a full uniform MP mesh in one k pool");
    }
    return shape;
}

std::vector<LcaoForwardLink> static_lcao_links(const UnitCell& cell, const K_Vectors& kv,
                                             const std::array<double, 3>& field_ha)
{
    const std::array<int, 3> shape = full_lcao_mp_mesh(kv);
    const std::array<int, 3> strides = {{1, shape[0], shape[0] * shape[1]}};
    const std::array<Vector, 3> lattice = {{cell.a1, cell.a2, cell.a3}};
    const Vector electric(field_ha[0], field_ha[1], field_ha[2]);
    std::vector<LcaoForwardLink> links;
    for (int axis = 0; axis < 3; ++axis)
    {
        if (electric * lattice[axis] == 0.0)
        {
            continue;
        }
        if (shape[axis] < 3)
        {
            throw std::invalid_argument("sHG requires at least three k points on an active reciprocal direction");
        }
        Vector fractional_step;
        fractional_step[axis] = 1.0 / shape[axis];
        const Vector cartesian_step = fractional_step * cell.G;
        for (int left = 0; left < kv.get_nks(); ++left)
        {
            const int coordinate = (left / strides[axis]) % shape[axis];
            const int displacement = coordinate == shape[axis] - 1 ? 1 - shape[axis] : 1;
            const int right = left + displacement * strides[axis];
            const Vector image = kv.kvec_d[right] - kv.kvec_d[left] - fractional_step;
            for (int cart = 0; cart < 3; ++cart)
            {
                if (std::abs(image[cart] - std::round(image[cart])) > 1e-9)
                {
                    throw std::invalid_argument("sHG MP k-point order disagrees with the native forward-link indexing");
                }
            }
            links.push_back({axis, left, right, cartesian_step});
        }
    }
    return links;
}

void prepare_static_lcao_moments(unkOverlap_lcao& moments, const UnitCell& cell, const K_Vectors& kv,
                                const Grid_Driver& grid, const LCAO_Orbitals& orbitals,
                                const Parallel_Orbitals& layout)
{
    const Vector zero;
    moments.set_endpoint_vector_potential(zero);
    if (!moments.can_reuse_integrals(cell, orbitals, layout, kv.get_nkstot()))
    {
        moments.init(cell, kv.get_nkstot(), orbitals, 2);
        moments.cal_R_number(cell, grid);
        moments.cal_orb_overlap(cell);
        moments.capture_integral_layout(layout);
    }
}

CrossKLinks gather_static_lcao_links(unkOverlap_lcao& moments, const UnitCell& cell, const K_Vectors& kv,
                                     const Parallel_Orbitals& layout, const std::vector<LcaoForwardLink>& links)
{
    CrossKLinks output;
    std::vector<Complex> local(layout.nloc);
    for (const LcaoForwardLink& link : links)
    {
        moments.prepare_midmatrix_pblas(cell, link.left, link.right, link.displacement, local.data(), layout, kv);
        save_link(output, link, kv, layout, local.data());
    }
    return output;
}

CrossKLinks gather_static_lcao_link_derivatives(unkOverlap_lcao& moments, const UnitCell& cell, const K_Vectors& kv,
                                                const Parallel_Orbitals& layout,
                                                const std::vector<LcaoForwardLink>& links,
                                                const int atom, const int direction)
{
    CrossKLinks output;
    for (const LcaoForwardLink& link : links)
    {
        const auto local = moments.second_order_link_derivative(cell, link.right, link.displacement,
                                                                layout, kv, atom, direction);
        save_link(output, link, kv, layout, local.data());
    }
    return output;
}

namespace
{
struct AtomicDisplacement
{
    int atom;
    int direction;
    const TwoCenterIntegrator& overlap_integral;
};

int signed_m(const int m)
{
    return m % 2 == 0 ? -m / 2 : (m + 1) / 2;
}

HybridFieldGeometry fold_static_ao(const UnitCell& cell, const K_Vectors& kv, const Parallel_Orbitals& layout,
                                  const hamilt::HContainer<Complex>& overlap, Position_op& position,
                                  const std::array<double, 3>& field_ha, const AtomicDisplacement* displacement)
{
    const Vector electric(field_ha[0], field_ha[1], field_ha[2]);
    const int size = layout.get_global_row_size();
    const Matrix zero(size, size);
    HybridFieldGeometry matrices;
    matrices.source_dipole.assign(kv.get_nks(), zero);
    if (displacement != nullptr)
    {
        matrices.metric.assign(kv.get_nks(), zero);
    }
    if (electric.norm2() == 0.0)
    {
        return matrices;
    }
    const int npol = cell.get_npol();
    for (int ipair = 0; ipair < overlap.size_atom_pairs(); ++ipair)
    {
        const auto& pair = overlap.get_atom_pair(ipair);
        const int iatom = pair.get_atom_i();
        const int jatom = pair.get_atom_j();
        const bool move_row = displacement != nullptr && iatom == displacement->atom;
        const bool move_column = displacement != nullptr && jatom == displacement->atom;
        if (displacement != nullptr && !move_row && !move_column)
        {
            continue;
        }
        const int bra_type = cell.iat2it[iatom];
        const int ket_type = cell.iat2it[jatom];
        const Atom& bra = cell.atoms[bra_type];
        const Atom& ket = cell.atoms[ket_type];
        const Vector bra_bohr = cell.get_tau(iatom) * cell.lat0;
        const int start_row = cell.get_iat2iwt()[iatom];
        const int start_col = cell.get_iat2iwt()[jatom];
        const std::vector<int> rows = layout.get_indexes_row(iatom);
        const std::vector<int> cols = layout.get_indexes_col(jatom);
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto translation = pair.get_R_index(ir);
            const Vector r(translation.x, translation.y, translation.z);
            const Vector r_bohr = (r * cell.latvec) * cell.lat0;
            const Vector ket_bohr = bra_bohr + cell.cal_dtau(iatom, jatom, translation) * cell.lat0;
            const double dot_r = electric * r_bohr;
            const Complex* block = pair.get_pointer(ir);
            std::vector<Complex> phase;
            phase.reserve(kv.get_nks());
            for (int ik = 0; ik < kv.get_nks(); ++ik)
            {
                const double angle = ModuleBase::TWO_PI * (kv.kvec_d[ik] * r);
                phase.push_back(std::polar(1.0, angle));
            }
            for (std::size_t i = 0; i < rows.size(); ++i)
            {
                const int bra_orbital = rows[i] / npol;
                for (std::size_t j = 0; j < cols.size(); ++j)
                {
                    if (rows[i] % npol != cols[j] % npol)
                    {
                        continue;
                    }
                    const int ket_orbital = cols[j] / npol;
                    const int l1 = bra.iw2l[bra_orbital];
                    const int m1 = bra.iw2m[bra_orbital];
                    const int n1 = bra.iw2n[bra_orbital];
                    const int l2 = ket.iw2l[ket_orbital];
                    const int m2 = ket.iw2m[ket_orbital];
                    const int n2 = ket.iw2n[ket_orbital];
                    Complex value;
                    double metric_gradient = 0.0;
                    if (displacement == nullptr)
                    {
                        const Vector position_matrix = position.get_psi_r_psi(bra_bohr, bra_type, l1, m1, n1,
                                                                               ket_bohr, ket_type, l2, m2, n2);
                        value = electric * position_matrix - dot_r * block[i * cols.size() + j];
                    }
                    else
                    {
                        const int sign = static_cast<int>(move_column) - static_cast<int>(move_row);
                        const int cart = displacement->direction;
                        if (sign != 0)
                        {
                            const int magnetic1 = signed_m(m1);
                            const int magnetic2 = signed_m(m2);
                            const Vector distance = ket_bohr - bra_bohr;
                            double gradient[3] = {};
                            displacement->overlap_integral.calculate(bra_type, l1, n1, magnetic1,
                                ket_type, l2, n2, magnetic2, distance, nullptr, gradient);
                            metric_gradient = sign * gradient[cart];
                        }
                        const Vector dipole_gradient = position.static_dipole_gradient(bra_bohr, bra_type, l1, m1, n1,
                            ket_bohr, ket_type, l2, m2, n2, electric, move_row, move_column);
                        value = dipole_gradient[cart] - dot_r * metric_gradient;
                    }
                    const int row = start_row + rows[i];
                    const int col = start_col + cols[j];
                    for (int ik = 0; ik < kv.get_nks(); ++ik)
                    {
                        matrices.source_dipole[ik](row, col) += phase[ik] * value;
                        if (displacement != nullptr)
                        {
                            matrices.metric[ik](row, col) += phase[ik] * metric_gradient;
                        }
                    }
                }
            }
        }
    }
#ifdef __MPI
    for (Matrix& matrix : matrices.source_dipole)
    {
        Parallel_Reduce::reduce_comm_in_place(matrix.c, matrix.size, MPI_SUM, layout.comm());
    }
    for (Matrix& matrix : matrices.metric)
    {
        Parallel_Reduce::reduce_comm_in_place(matrix.c, matrix.size, MPI_SUM, layout.comm());
    }
#endif
    return matrices;
}
} // namespace

KSpaceMatrices gather_static_lcao_dipole(const UnitCell& cell, const K_Vectors& kv, const Parallel_Orbitals& layout,
                                         const hamilt::HContainer<Complex>& overlap, Position_op& position,
                                         const std::array<double, 3>& field_ha)
{
    return fold_static_ao(cell, kv, layout, overlap, position, field_ha, nullptr).source_dipole;
}

HybridFieldGeometry gather_static_lcao_ao_derivatives(const UnitCell& cell, const K_Vectors& kv,
                                                     const Parallel_Orbitals& layout,
                                                     const hamilt::HContainer<Complex>& overlap,
                                                     const TwoCenterIntegrator& overlap_integral,
                                                     Position_op& position, const std::array<double, 3>& field_ha,
                                                     const int atom, const int direction)
{
    if (atom < 0 || atom >= cell.nat || direction < 0 || direction >= 3)
    {
        throw std::invalid_argument("sHG AO derivatives require a valid atom and Cartesian direction");
    }
    const AtomicDisplacement displacement{atom, direction, overlap_integral};
    return fold_static_ao(cell, kv, layout, overlap, position, field_ha, &displacement);
}

std::array<double, 3> static_lcao_field_force(
    const UnitCell& cell, const K_Vectors& kv, const Parallel_Orbitals& layout,
    const hamilt::HContainer<Complex>& overlap, const TwoCenterIntegrator& overlap_integral,
    Position_op& position, unkOverlap_lcao& moments, const std::vector<LcaoForwardLink>& links,
    const std::array<double, 3>& field_ha, const HybridFieldGeometry& adjoint,
    const int atom, const ImagTimeExecution& execution)
{
    const int nk = kv.get_nks();
    const int npol = cell.get_npol();
    if (atom < 0 || atom >= cell.nat || nk == 0
        || adjoint.metric.size() != static_cast<std::size_t>(nk)
        || adjoint.source_dipole.size() != static_cast<std::size_t>(nk))
    {
        throw std::invalid_argument("sHG field force requires an atom and complete geometry adjoints");
    }
    const Vector electric(field_ha[0], field_ha[1], field_ha[2]);
    const int pairs = static_cast<int>(overlap.size_atom_pairs());
    std::vector<std::array<double, 3>> contributions(pairs, {{0.0, 0.0, 0.0}});
    ImagTimeExecution local = execution;
    local.rank = 0;
    local.ranks = 1;
    // AO blocks are already rank-distributed. Do not distribute their pair
    // indices again; only the local spatial-orbital work is threaded here.
    local.for_each(pairs, [&](const int ipair) {
        const auto& pair = overlap.get_atom_pair(ipair);
        const int iatom = pair.get_atom_i();
        const int jatom = pair.get_atom_j();
        const bool move_row = iatom == atom;
        const bool move_column = jatom == atom;
        if (!move_row && !move_column) { return; }
        const int relative = static_cast<int>(move_column) - static_cast<int>(move_row);
        const int bra_type = cell.iat2it[iatom];
        const int ket_type = cell.iat2it[jatom];
        const Atom& bra = cell.atoms[bra_type];
        const Atom& ket = cell.atoms[ket_type];
        const Vector bra_bohr = cell.get_tau(iatom) * cell.lat0;
        const int start_row = cell.get_iat2iwt()[iatom];
        const int start_col = cell.get_iat2iwt()[jatom];
        const auto rows = layout.get_indexes_row(iatom);
        const auto cols = layout.get_indexes_col(jatom);
        std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> spatial;
        for (const int row : rows)
        {
            for (const int col : cols)
            {
                if (row % npol == col % npol)
                {
                    spatial[{row / npol, col / npol}].push_back({start_row + row, start_col + col});
                }
            }
        }
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto translation = pair.get_R_index(ir);
            const Vector r(translation.x, translation.y, translation.z);
            const double dot_r = electric * ((r * cell.latvec) * cell.lat0);
            const Vector ket_bohr = bra_bohr + cell.cal_dtau(iatom, jatom, translation) * cell.lat0;
            std::vector<Complex> phases(nk);
            for (int ik = 0; ik < nk; ++ik)
            {
                phases[ik] = std::polar(1.0, ModuleBase::TWO_PI * (kv.kvec_d[ik] * r));
            }
            for (const auto& group : spatial)
            {
                const int i = group.first.first;
                const int j = group.first.second;
                Complex dipole_weight = 0.0;
                Complex metric_weight = 0.0;
                for (int ik = 0; ik < nk; ++ik)
                {
                    for (const auto& spin : group.second)
                    {
                        dipole_weight += phases[ik] * std::conj(adjoint.source_dipole[ik](spin.first, spin.second));
                        metric_weight += phases[ik] * std::conj(adjoint.metric[ik](spin.first, spin.second));
                    }
                }
                double ds[3] = {};
                if (relative != 0)
                {
                    overlap_integral.calculate(bra_type, bra.iw2l[i], bra.iw2n[i], signed_m(bra.iw2m[i]),
                        ket_type, ket.iw2l[j], ket.iw2n[j], signed_m(ket.iw2m[j]), ket_bohr - bra_bohr, nullptr, ds);
                }
                const auto dv = position.static_dipole_gradient(bra_bohr, bra_type, bra.iw2l[i], bra.iw2m[i], bra.iw2n[i],
                    ket_bohr, ket_type, ket.iw2l[j], ket.iw2m[j], ket.iw2n[j], electric, move_row, move_column);
                for (int cart = 0; cart < 3; ++cart)
                {
                    const double metric = relative * ds[cart];
                    contributions[ipair][cart] += std::real(dipole_weight * (dv[cart] - dot_r * metric)
                                                           + metric_weight * metric);
                }
            }
        }
    });
    std::array<double, 3> result = {{0.0, 0.0, 0.0}};
    for (const auto& part : contributions)
    {
        for (int cart = 0; cart < 3; ++cart) { result[cart] += part[cart]; }
    }
    // Link caches mutate serially; their immutable radial contractions are
    // parallel internally. Propagate errors collectively before the force sum.
    local.threads = false;
    local.for_each(1, [&](int) {
        for (int axis = 0; axis < 3; ++axis)
        {
            if (adjoint.cross_overlap[axis].empty()) { continue; }
            std::vector<int> right(nk, -1);
            Vector displacement;
            for (const auto& link : links)
            {
                if (link.axis == axis) { right[link.left] = link.right; displacement = link.displacement; }
            }
            const auto part = moments.contract_second_order_link_derivatives(cell, displacement, layout, kv,
                right, adjoint.cross_overlap[axis], atom, execution.threads);
            for (int cart = 0; cart < 3; ++cart) { result[cart] += part[cart]; }
        }
    });
    if (execution.sum_real) { execution.sum_real(result.data(), 3); }
    for (auto& component : result) { component *= -1.0 / nk; }
    return result;
}
} // namespace module_rt
