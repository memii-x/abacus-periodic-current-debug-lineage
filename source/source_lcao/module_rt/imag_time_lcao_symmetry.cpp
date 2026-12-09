#include "imag_time_lcao_symmetry.h"
#include "imag_time_lcao_ao.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_estate/module_charge/charge.h"
#include "source_base/parallel_grid.h"
#include "source_base/parallel_reduce.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>

namespace module_rt
{
namespace
{
using Matrix = ModuleBase::ComplexMatrix;
using Vector = ModuleBase::Vector3<double>;
using Rotation = ModuleBase::Matrix3;

Matrix conjugated(Matrix value, const bool anti)
{
    if (anti)
    {
        for (int i = 0; i < value.size; ++i) { value.c[i] = std::conj(value.c[i]); }
    }
    return value;
}

double relative_error(const Matrix& left, const Matrix& right)
{
    double squared_error = 0.0;
    double squared_norm = 0.0;
    for (int i = 0; i < left.size; ++i)
    {
        squared_error += std::norm(left.c[i] - right.c[i]);
        squared_norm += std::norm(right.c[i]);
    }
    return std::sqrt(squared_error / std::max(1.0, squared_norm));
}

bool same_rotation(const Rotation& left, const Rotation& right, const double tolerance)
{
    const double entries[9] = {left.e11-right.e11, left.e12-right.e12, left.e13-right.e13,
                              left.e21-right.e21, left.e22-right.e22, left.e23-right.e23,
                              left.e31-right.e31, left.e32-right.e32, left.e33-right.e33};
    for (const double entry : entries) { if (std::abs(entry) > tolerance) { return false; } }
    return true;
}

bool integer_translation(const Vector& translation, const double tolerance)
{
    for (int axis = 0; axis < 3; ++axis)
    {
        if (std::abs(translation[axis] - std::round(translation[axis])) > tolerance) { return false; }
    }
    return true;
}
struct StringAction
{
    int target = -1;
    int orientation = 1;
    std::vector<int> permutation;
};

StringAction string_action(const ModuleSymmetry::StaticMagneticMap& map,
                           const SpectralKString& source, const std::vector<SpectralKString>& strings)
{
    const int length = source.indices.size();
    for (int target = 0; target < static_cast<int>(strings.size()); ++target)
    {
        if (strings[target].indices.size() != length) { continue; }
        for (const int orientation : {1, -1})
        {
            for (int shift = 0; shift < length; ++shift)
            {
                StringAction action;
                action.target = target;
                action.orientation = orientation;
                bool matched = true;
                for (int i = 0; i < length; ++i)
                {
                    const int endpoint = (shift + orientation*i + length) % length;
                    if (map.points[source.indices[i]] != strings[target].indices[endpoint])
                    { matched = false; break; }
                    action.permutation.push_back(endpoint);
                }
                if (matched) { return action; }
            }
        }
    }
    throw std::logic_error("magnetic planner lost a closed-string action");
}

}

StaticLcaoMagneticReduction make_static_lcao_magnetic_reduction(
    const UnitCell& cell, const K_Vectors& kv, const Parallel_Orbitals& layout,
    const std::array<int, 3>& fft, const std::array<double, 3>& electric,
    const std::vector<SpectralKString>& strings, const KSpaceMatrices& metric,
    const KSpaceMatrices& hamiltonian, const KSpaceMatrices& occupied, const CrossKLinks& links,
    const KSpaceMatrices& source_dipole,
    const Plus_U_Base* hubbard, const double tolerance)
{
    const int nk = kv.get_nks();
    const int rows = layout.get_global_row_size();
    if (nk < 1 || rows % 2 != 0 || metric.size() != nk || hamiltonian.size() != nk || occupied.size() != nk || source_dipole.size() != nk)
    {
        throw std::invalid_argument("sHG magnetic sewing requires complete spinor H/S and occupied buffers");
    }
    ModuleSymmetry::StaticMagneticGeometry geometry;
    geometry.lattice = cell.latvec;
    geometry.fft = fft;
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atoms = cell.atoms[type];
        for (int atom = 0; atom < atoms.na; ++atom)
        {
            geometry.positions.push_back(atoms.taud[atom]);
            geometry.moments.push_back(atoms.m_loc_[atom]);
            geometry.species.push_back(type);
            const auto& mobile = atoms.mbl[atom];
            geometry.mobility.push_back({{mobile.x, mobile.y, mobile.z}});
        }
    }
    Matrix j(rows, rows);
    for (int spatial = 0; spatial < rows / 2; ++spatial)
    {
        j(2*spatial, 2*spatial+1) = 1.0;
        j(2*spatial+1, 2*spatial) = -1.0;
    }
    // The seed moments may have relaxed to a nonmagnetic state during SCF.
    // Admit its grey group only after independently checking H, S and the
    // occupied subspace at every time-reversed point, not from net M alone.
    bool time_reversal_state = true;
    const Matrix j_dual = ModuleBase::transpose(j, true);
    for (int k = 0; k < nk && time_reversal_state; ++k)
    {
        int target = -1;
        for (int candidate = 0; candidate < nk; ++candidate)
        {
            const Vector sum = kv.kvec_d[k] + kv.kvec_d[candidate];
            if (integer_translation(sum, tolerance)) { target = candidate; break; }
        }
        if (target < 0) { time_reversal_state = false; break; }
        const Matrix reversed_metric = j_dual * metric[target] * j;
        const Matrix reversed_hamiltonian = j_dual * hamiltonian[target] * j;
        const Matrix source_metric = conjugated(metric[k], true);
        const Matrix source_hamiltonian = conjugated(hamiltonian[k], true);
        if (relative_error(reversed_metric, source_metric) > tolerance
            || relative_error(reversed_hamiltonian, source_hamiltonian) > tolerance)
        { time_reversal_state = false; break; }
        try
        {
            align_magnetic_occupied_map(j, true, occupied[k], occupied[target], metric[target], tolerance);
        }
        catch (const std::domain_error&) { time_reversal_state = false; }
    }
    if (time_reversal_state)
    {
        for (auto& moment : geometry.moments) { moment = Vector(); }
    }
    const auto& symm = cell.symm;
    const int native_count = symm.nrotk + symm.nrotk_anti;
    std::vector<ModuleSymmetry::StaticMagneticOperation> candidates;
    for (int slot = 0; slot < native_count; ++slot)
    {
        ModuleSymmetry::StaticMagneticOperation operation;
        operation.id = slot;
        operation.antiunitary = slot >= symm.nrotk;
        const int index = operation.antiunitary ? slot - symm.nrotk : slot;
        operation.direct = operation.antiunitary ? symm.gmatrix_anti[index] : symm.gmatrix[index];
        operation.translation = operation.antiunitary ? symm.gtrans_anti[index] : symm.gtrans[index];
        candidates.push_back(operation);
    }
    if (time_reversal_state)
    {
        for (int slot = 0; slot < native_count; ++slot)
        {
            auto operation = candidates[slot];
            operation.antiunitary = !operation.antiunitary;
            bool duplicate = false;
            for (const auto& existing : candidates)
            {
                const Vector difference = operation.translation - existing.translation;
                if (operation.antiunitary == existing.antiunitary
                    && same_rotation(operation.direct, existing.direct, cell.symm.epsilon)
                    && integer_translation(difference, cell.symm.epsilon))
                { duplicate = true; break; }
            }
            if (!duplicate)
            {
                operation.id = candidates.size();
                candidates.push_back(operation);
            }
        }
    }
    std::vector<std::vector<int>> loops;
    for (const auto& string : strings) { loops.push_back(string.indices); }
    const Vector field(electric[0], electric[1], electric[2]);
    StaticLcaoMagneticReduction result;
    result.plan = ModuleSymmetry::make_static_magnetic_plan(geometry, candidates, field, kv.kvec_d,
                                                          loops, symm.epsilon);
    // The existing finite-grid spectral functional does not implement the
    // connection terms of a k-dependent AO rotation along an active axis.
    // Restrict point degrees of freedom as well as strings to constant maps;
    // string-only fallback cannot make an incompatible point constraint valid.
    std::array<bool, 3> active = {{false, false, false}};
    for (const auto& string : strings) { active[string.axis] = true; }
    std::vector<ModuleSymmetry::StaticMagneticOperation> constant_candidates;
    std::vector<std::string> connection_rejections;
    for (const auto& map : result.plan.maps)
    {
        const Rotation inverse = map.operation.direct.Inverse();
        bool constant = true;
        for (const auto& lattice_return : map.atom_returns)
        {
            const Vector forward(lattice_return.x, lattice_return.y, lattice_return.z);
            const Vector inverse_return = forward * inverse;
            for (int axis = 0; axis < 3; ++axis)
            {
                if (active[axis] && std::abs(inverse_return[axis]) > cell.symm.epsilon) { constant = false; }
            }
        }
        if (constant) { constant_candidates.push_back(map.operation); }
        else { connection_rejections.push_back("active-direction AO connection: operation " + std::to_string(map.operation.id)); }
    }
    if (constant_candidates.size() != result.plan.maps.size())
    {
        result.plan = ModuleSymmetry::make_static_magnetic_plan(geometry, constant_candidates, field,
                                                               kv.kvec_d, loops, symm.epsilon);
        result.plan.rejected.insert(result.plan.rejected.end(), connection_rejections.begin(), connection_rejections.end());
    }
    std::vector<int> inverse_slots;
    const Rotation identity_rotation;
    for (const auto& map : result.plan.maps)
    {
        int inverse = -1;
        for (int slot = 0; slot < native_count; ++slot)
        {
            const auto& native = candidates[slot];
            const Rotation product = map.operation.direct * native.direct;
            const Vector translation = map.operation.translation * native.direct + native.translation;
            if (same_rotation(product, identity_rotation, symm.epsilon)
                && integer_translation(translation, symm.epsilon))
            {
                inverse = slot;
                break;
            }
        }
        if (inverse < 0) { throw std::domain_error("sHG magnetic operation has no native affine inverse"); }
        inverse_slots.push_back(inverse);
    }
    // A geometrically valid operation must preserve the actual one-sided
    // Taylor links, not an assumed exact continuum overlap. Test every edge
    // before constraining the point DOFs, then retain a closed subgroup.
    std::vector<bool> discrete_allowed(result.plan.maps.size(), true);
    std::vector<std::string> discrete_rejections = result.plan.rejected;
    const std::vector<Vector> all_points(kv.kvec_d.begin(), kv.kvec_d.begin()+nk);
    for (int op = 0; op < static_cast<int>(result.plan.maps.size()); ++op)
    {
        const auto& map = result.plan.maps[op];
        const bool anti = map.operation.antiunitary;
        const double parity = anti ? -1.0 : 1.0;
        KSpaceMatrices ao(nk);
        const std::vector<int> slots(nk, inverse_slots[op]);
        ModuleSymmetry::Symmetry_rotation_k::visit_static_spinor_matrices(cell, layout, all_points, slots,
            [&](const int point, const std::vector<std::complex<double>>& tile) {
                const Matrix native = gather_lcao_square(layout, tile.data(), true);
                ao[point] = ModuleBase::transpose(native, true);
                if (anti) { ao[point] = j * ModuleBase::transpose(native, false); }
            });
        double dipole_error = 0.0;
        double link_error = 0.0;
        double derivative_error = 0.0;
        for (int k = 0; k < nk; ++k)
        {
            const int target = map.points[k];
            const Matrix dual = ModuleBase::transpose(ao[k], true);
            const Matrix source_value = 0.5 * (source_dipole[k] + ModuleBase::transpose(source_dipole[k], true));
            const Matrix target_value = 0.5 * (source_dipole[target] + ModuleBase::transpose(source_dipole[target], true));
            const Matrix pulled = dual * target_value * ao[k];
            const Matrix expected = conjugated(source_value, anti);
            dipole_error = std::max(dipole_error, relative_error(pulled, expected));
        }
        for (const auto& source : strings)
        {
            const auto action = string_action(map, source, strings);
            const auto& target = strings[action.target];
            const int length = source.indices.size();
            for (int i = 0; i < length; ++i)
            {
                const int next = (i+1) % length;
                const int source_k = source.indices[i];
                const int next_source = source.indices[next];
                const int target_k = target.indices[action.permutation[i]];
                const int reverse_edge = target.indices[action.permutation[next]];
                Matrix mapped = links[target.axis][target_k];
                if (action.orientation < 0) { mapped = ModuleBase::transpose(links[target.axis][reverse_edge], true); }
                const Matrix dual = ModuleBase::transpose(ao[source_k], true);
                const Matrix pulled = dual * mapped * ao[next_source];
                const Matrix expected = conjugated(links[source.axis][source_k], anti);
                link_error = std::max(link_error, relative_error(pulled, expected));
                for (int endpoint = 0; endpoint < length; ++endpoint)
                {
                    std::complex<double> expected_derivative = source.derivative(i, endpoint);
                    if (anti) { expected_derivative = std::conj(expected_derivative); }
                    expected_derivative *= parity;
                    const auto actual = target.derivative(action.permutation[i], action.permutation[endpoint]);
                    derivative_error = std::max(derivative_error, std::abs(actual-expected_derivative));
                }
            }
        }
        discrete_allowed[op] = dipole_error <= 1e-10 && link_error <= 1e-10 && derivative_error <= 1e-12;
        if (!discrete_allowed[op])
        {
            std::ostringstream reason;
            reason << "operation=" << map.operation.id << " antiunitary=" << anti
                   << " source_dipole_error=" << dipole_error << " link_error=" << link_error
                   << " spectral_error=" << derivative_error;
            discrete_rejections.push_back(reason.str());
        }
    }
    const auto selected = ModuleSymmetry::static_magnetic_closed_subset(result.plan, discrete_allowed, symm.epsilon);
    if (selected.size() != result.plan.maps.size())
    {
        std::vector<ModuleSymmetry::StaticMagneticOperation> discrete_candidates;
        std::vector<int> selected_inverses;
        for (const int index : selected)
        {
            discrete_candidates.push_back(result.plan.maps[index].operation);
            selected_inverses.push_back(inverse_slots[index]);
        }
        result.plan = ModuleSymmetry::make_static_magnetic_plan(geometry, discrete_candidates, field,
                                                               kv.kvec_d, loops, symm.epsilon);
        inverse_slots.swap(selected_inverses);
    }
    result.plan.rejected = std::move(discrete_rejections);
    if (result.plan.maps.size() == 1)
    {
        result.strings.images.resize(strings.size());
        for (int i = 0; i < static_cast<int>(strings.size()); ++i) { result.strings.images[i].source = i; }
        return result;
    }
    Matrix identity(rows, rows);
    identity.set_as_identity_matrix();
    std::vector<MagneticOccupiedMap> images(nk);
    std::vector<std::vector<MagneticOccupiedMap>> stabilizers(nk);
    struct Request { int source; int target; int operation; bool stabilizer; };
    std::vector<Request> requests;
    std::vector<Vector> source_points;
    std::vector<int> spatial_operations;
    for (int k = 0; k < nk; ++k)
    {
        const int source = result.plan.point_source[k];
        if (source == k)
        {
            images[k] = align_magnetic_occupied_map(identity, false, occupied[k], occupied[k], metric[k], tolerance);
            for (int op = 0; op < static_cast<int>(result.plan.maps.size()); ++op)
            {
                const auto& map = result.plan.maps[op];
                if (map.points[k] != k) { continue; }
                const bool trivial = !map.operation.antiunitary
                    && same_rotation(map.operation.direct, identity_rotation, symm.epsilon)
                    && integer_translation(map.operation.translation, symm.epsilon);
                if (!trivial) { requests.push_back({k, k, op, true}); }
            }
        }
        else { requests.push_back({source, k, result.plan.point_operation[k], false}); }
    }
    for (const auto& request : requests)
    {
        source_points.push_back(kv.kvec_d[request.source]);
        spatial_operations.push_back(inverse_slots[request.operation]);
    }
    ModuleSymmetry::Symmetry_rotation_k::visit_static_spinor_matrices(cell, layout, source_points, spatial_operations,
        [&](const int index, const std::vector<std::complex<double>>& tile) {
            const auto& request = requests[index];
            const auto& operation = result.plan.maps[request.operation].operation;
            const Matrix native = gather_lcao_square(layout, tile.data(), true);
            Matrix ao = ModuleBase::transpose(native, true);
            if (operation.antiunitary) { ao = j * ModuleBase::transpose(native, false); }
            const Matrix dual = ModuleBase::transpose(ao, true);
            const Matrix source_metric = conjugated(metric[request.source], operation.antiunitary);
            const Matrix source_hamiltonian = conjugated(hamiltonian[request.source], operation.antiunitary);
            const Matrix pulled_metric = dual * metric[request.target] * ao;
            const Matrix pulled_hamiltonian = dual * hamiltonian[request.target] * ao;
            result.metric_error = std::max(result.metric_error, relative_error(pulled_metric, source_metric));
            result.hamiltonian_error = std::max(result.hamiltonian_error, relative_error(pulled_hamiltonian, source_hamiltonian));
            if (result.metric_error > tolerance || result.hamiltonian_error > tolerance)
            {
                throw std::domain_error("sHG native magnetic H/S covariance failed; use symmetry=-1");
            }
            auto image = align_magnetic_occupied_map(ao, operation.antiunitary, occupied[request.source],
                                                      occupied[request.target], metric[request.target], tolerance);
            result.occupied_error = std::max(result.occupied_error, image.initial_subspace_error);
            if (request.stabilizer) { stabilizers[request.source].push_back(std::move(image)); }
            else { images[request.target] = std::move(image); }
        });
    result.strings.images.resize(strings.size());
    struct StringRequest { int string; int endpoint; int source; int target; int operation; };
    std::vector<StringRequest> string_requests;
    source_points.clear();
    spatial_operations.clear();
    for (int target = 0; target < static_cast<int>(strings.size()); ++target)
    {
        const auto& geometric = result.plan.strings[target];
        auto& image = result.strings.images[target];
        image.source = geometric.representative;
        if (image.source == target) { continue; }
        const int length = strings[image.source].indices.size();
        image.permutation.resize(length);
        image.endpoints.resize(length);
        for (int endpoint = 0; endpoint < length; ++endpoint)
        {
            const int mapped = (geometric.shift + geometric.orientation*endpoint + length) % length;
            image.permutation[endpoint] = mapped;
            const int source = strings[image.source].indices[endpoint];
            const int destination = strings[target].indices[mapped];
            string_requests.push_back({target, endpoint, source, destination, geometric.operation});
            source_points.push_back(kv.kvec_d[source]);
            spatial_operations.push_back(inverse_slots[geometric.operation]);
        }
    }
    std::vector<bool> compatible(strings.size(), true);
    ModuleSymmetry::Symmetry_rotation_k::visit_static_spinor_matrices(cell, layout, source_points, spatial_operations,
        [&](const int index, const std::vector<std::complex<double>>& tile) {
            const auto& request = string_requests[index];
            const auto& operation = result.plan.maps[request.operation].operation;
            const Matrix native = gather_lcao_square(layout, tile.data(), true);
            Matrix ao = ModuleBase::transpose(native, true);
            if (operation.antiunitary) { ao = j * ModuleBase::transpose(native, false); }
            auto& image = result.strings.images[request.string];
            if (request.endpoint > 0 && relative_error(ao, image.endpoints[0].ao) > 1e-10)
            { compatible[request.string] = false; }
            image.endpoints[request.endpoint] = align_magnetic_occupied_map(ao, operation.antiunitary,
                occupied[request.source], occupied[request.target], metric[request.target], tolerance);
        });
    for (int target = 0; target < static_cast<int>(strings.size()); ++target)
    {
        auto& image = result.strings.images[target];
        const int source = image.source;
        if (source == target) { continue; }
        const int length = strings[source].indices.size();
        const int orientation = result.plan.strings[target].orientation;
        const bool anti = image.endpoints[0].antiunitary;
        const double parity = anti ? -1.0 : 1.0;
        for (int i = 0; i < length; ++i)
        {
            const int next = (i+1) % length;
            const int source_k = strings[source].indices[i];
            const int target_k = strings[target].indices[image.permutation[i]];
            const int reverse_edge = strings[target].indices[image.permutation[next]];
            Matrix mapped_link = links[strings[target].axis][target_k];
            if (orientation < 0) { mapped_link = ModuleBase::transpose(links[strings[target].axis][reverse_edge], true); }
            const Matrix dual = ModuleBase::transpose(image.endpoints[i].ao, true);
            const Matrix pulled = dual * mapped_link * image.endpoints[next].ao;
            const Matrix original = conjugated(links[strings[source].axis][source_k], anti);
            if (relative_error(pulled, original) > 1e-10) { compatible[target] = false; }
            for (int k = 0; k < length; ++k)
            {
                std::complex<double> expected = strings[source].derivative(i, k);
                if (anti) { expected = std::conj(expected); }
                expected *= parity;
                const auto actual = strings[target].derivative(image.permutation[i], image.permutation[k]);
                if (std::abs(actual - expected) > 1e-12) { compatible[target] = false; }
            }
        }
        if (!compatible[target])
        {
            // General active-direction Bloch connections need additional AO
            // derivative terms. Keep their complete strings as explicit work.
            image.source = target;
            image.permutation.clear();
            image.endpoints.clear();
        }
    }
    if (hubbard)
    {
        const std::vector<Vector> gamma_points(result.plan.maps.size(), Vector());
        ModuleSymmetry::Symmetry_rotation_k::visit_static_spinor_matrices(cell, layout, gamma_points, inverse_slots,
            [&](const int op, const std::vector<std::complex<double>>& tile) {
                const auto& map = result.plan.maps[op];
                const Matrix native = gather_lcao_square(layout, tile.data(), true);
                Matrix ao = ModuleBase::transpose(native, true);
                if (map.operation.antiunitary) { ao = j * ModuleBase::transpose(native, false); }
                for (int atom = 0; atom < cell.nat; ++atom)
                {
                    const int l = hubbard->get_l_channel(cell.iat2it[atom]);
                    if (l < 0) { continue; }
                    const int target = map.atoms[atom];
                    const int count = 2*l+1;
                    if (hubbard->get_l_channel(cell.iat2it[target]) != l)
                    { throw std::domain_error("sHG magnetic operation changes a Hubbard shell"); }
                    // Factor a common spin matrix from the Gamma AO block.
                    // Its arbitrary overall sign cancels in T Q T^dagger.
                    Matrix spin(2, 2);
                    double best = 0.0;
                    const auto& occupations = hubbard->occmat();
                    for (int m = 0; m < count; ++m)
                    {
                        for (int n = 0; n < count; ++n)
                        {
                            Matrix block(2, 2);
                            double weight = 0.0;
                            for (int a = 0; a < 2; ++a)
                            {
                                for (int b = 0; b < 2; ++b)
                                {
                                    const int row = occupations.corr_iwt(target, l, m, a);
                                    const int col = occupations.corr_iwt(atom, l, n, b);
                                    block(a, b) = ao(row, col);
                                    weight += std::norm(block(a, b));
                                }
                            }
                            if (weight > best) { best = weight; spin = block; }
                        }
                    }
                    if (best < 1e-12) { throw std::domain_error("missing magnetic Hubbard AO block"); }
                    spin *= std::sqrt(2.0 / best);
                    StaticHubbardImage image;
                    image.source = atom;
                    image.target = target;
                    image.l = l;
                    image.antiunitary = map.operation.antiunitary;
                    image.orbital.create(count, count);
                    for (int m = 0; m < count; ++m)
                    {
                        for (int n = 0; n < count; ++n)
                        {
                            std::complex<double> value = 0.0;
                            for (int a = 0; a < 2; ++a)
                            {
                                for (int b = 0; b < 2; ++b)
                                {
                                    const int row = occupations.corr_iwt(target, l, m, a);
                                    const int col = occupations.corr_iwt(atom, l, n, b);
                                    value += 0.5 * std::conj(spin(a, b)) * ao(row, col);
                                }
                            }
                            if (std::abs(value.imag()) > tolerance)
                            { throw std::domain_error("magnetic Hubbard orbital map is not real at Gamma"); }
                            image.orbital(m, n) = value.real();
                        }
                    }
                    const auto& r = map.cartesian;
                    const double determinant = r.Det();
                    image.spin_rotation = {{{{r.e11, r.e21, r.e31}}, {{r.e12, r.e22, r.e32}}, {{r.e13, r.e23, r.e33}}}};
                    for (auto& row : image.spin_rotation)
                    { for (double& entry : row) { entry *= determinant; } }
                    result.hubbard_images.push_back(std::move(image));
                }
            });
    }
    result.points.reset(new ImagTimePointReduction(result.plan.point_source, std::move(images),
                                                   std::move(stabilizers), tolerance));
    return result;
}
double static_lcao_density_error(const ModuleSymmetry::StaticMagneticPlan& plan, const Charge& charge)
{
    const std::array<int, 3> fft = {{charge.rhopw->nx, charge.rhopw->ny, charge.rhopw->nz}};
    const int size = fft[0] * fft[1] * fft[2];
    std::array<std::vector<double>, 4> density;
    int rank = 0;
#ifdef __MPI
    int ranks = 1;
    Parallel_Reduce::communicator_info(charge.rhopw->pool_world, ranks, rank);
    if (!charge.pgrid) { throw std::invalid_argument("magnetic density audit requires a parallel grid"); }
#endif
    for (int component = 0; component < 4; ++component)
    {
        density[component].resize(size, 0.0);
#ifdef __MPI
        charge.pgrid->reduce(density[component].data(), charge.rho[component], true);
#else
        std::copy(charge.rho[component], charge.rho[component]+size, density[component].begin());
#endif
    }
    double error = 0.0;
    if (rank == 0) { error = ModuleSymmetry::static_magnetic_density_error(plan, fft, density); }
#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(&error, 1, MPI_MAX, charge.rhopw->pool_world);
#endif
    return error;
}

double static_lcao_hubbard_error(const StaticLcaoMagneticReduction& reduction, const Plus_U_Base& hubbard)
{
    double error = 0.0;
    for (const auto& image : reduction.hubbard_images)
    {
        const int count = 2*image.l+1;
        const auto& source = hubbard.occmat().mat(image.source, image.l, 0);
        const auto& target = hubbard.occmat().mat(image.target, image.l, 0);
        std::array<Matrix, 4> components;
        for (int component = 0; component < 4; ++component)
        {
            components[component].create(count, count);
            for (int i = 0; i < count*count; ++i)
            { components[component].c[i] = source.c[component*count*count+i]; }
        }
        const auto transformed = magnetic_pauli_image(image.orbital, image.spin_rotation, image.antiunitary, components);
        for (int component = 0; component < 4; ++component)
        {
            for (int i = 0; i < count*count; ++i)
            {
                const double difference = std::abs(transformed[component].c[i] - target.c[component*count*count+i]);
                error = std::max(error, difference);
            }
        }
    }
    return error;
}

}
