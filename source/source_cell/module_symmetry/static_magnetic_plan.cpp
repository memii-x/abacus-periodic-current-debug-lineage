#include "static_magnetic_plan.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>
#include <stdexcept>

namespace ModuleSymmetry
{
namespace
{
using V = ModuleBase::Vector3<double>;
using I = ModuleBase::Vector3<int>;
using M = ModuleBase::Matrix3;

std::array<double, 9> entries(const M& m)
{
    return {{m.e11,m.e12,m.e13,m.e21,m.e22,m.e23,m.e31,m.e32,m.e33}};
}

bool close(const M& a, const M& b, const double tolerance)
{
    const auto x = entries(a);
    const auto y = entries(b);
    for (int i = 0; i < 9; ++i)
    {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || std::abs(x[i]-y[i]) > tolerance) { return false; }
    }
    return true;
}

bool integer_vector(const V& value, const double tolerance, I& result)
{
    for (int i = 0; i < 3; ++i)
    {
        if (!std::isfinite(value[i]) || std::abs(value[i]-std::round(value[i])) > tolerance
            || std::abs(value[i]) > 1000000000.0) { return false; }
        result[i] = static_cast<int>(std::round(value[i]));
    }
    return true;
}

int periodic_match(const V& point, const std::vector<V>& list, const double tolerance, I& image)
{
    int found = -1;
    for (int i = 0; i < static_cast<int>(list.size()); ++i)
    {
        I candidate;
        if (integer_vector(point-list[i], tolerance, candidate))
        {
            if (found >= 0) { throw std::invalid_argument("duplicate points in static magnetic plan"); }
            found = i;
            image = candidate;
        }
    }
    return found;
}

bool string_image(const std::vector<int>& mapped, const std::vector<int>& target,
                  int& shift, int& direction)
{
    if (mapped.size() != target.size() || mapped.empty()) { return false; }
    const int n = static_cast<int>(mapped.size());
    for (int s = 0; s < n; ++s)
    {
        for (const int sign : {1, -1})
        {
            bool match = true;
            for (int j = 0; j < n; ++j)
            {
                if (mapped[j] != target[(s + sign*j + n) % n]) { match = false; break; }
            }
            if (match) { shift = s; direction = sign; return true; }
        }
    }
    return false;
}

void unite(std::vector<int>& parents, int a, int b)
{
    while (parents[a] != a) { a = parents[a]; }
    while (parents[b] != b) { b = parents[b]; }
    parents[std::max(a,b)] = std::min(a,b);
}

void flatten(std::vector<int>& parents)
{
    for (int i = 0; i < static_cast<int>(parents.size()); ++i)
    {
        int root = i;
        while (parents[root] != root) { root = parents[root]; }
        parents[i] = root;
    }
}
}

StaticMagneticPlan make_static_magnetic_plan(
    const StaticMagneticGeometry& geometry, const std::vector<StaticMagneticOperation>& candidates,
    const V& field, const std::vector<V>& points, const std::vector<std::vector<int>>& strings,
    const double tolerance)
{
    const int nat = static_cast<int>(geometry.positions.size());
    if (!(tolerance > 0.0) || !std::isfinite(tolerance) || nat == 0 || points.empty()
        || geometry.moments.size() != static_cast<std::size_t>(nat)
        || geometry.species.size() != static_cast<std::size_t>(nat)
        || geometry.mobility.size() != static_cast<std::size_t>(nat)
        || !std::isfinite(geometry.lattice.Det()) || std::abs(geometry.lattice.Det()) < tolerance)
    {
        throw std::invalid_argument("invalid static magnetic geometry or tolerance");
    }
    for (int a = 0; a < 3; ++a)
    {
        if (geometry.fft[a] <= 0 || !std::isfinite(field[a]))
        { throw std::invalid_argument("invalid static magnetic FFT grid or field"); }
    }
    for (int atom = 0; atom < nat; ++atom)
    {
        for (int cart = 0; cart < 3; ++cart)
        {
            if (!std::isfinite(geometry.positions[atom][cart]) || !std::isfinite(geometry.moments[atom][cart])
                || (geometry.mobility[atom][cart] != 0 && geometry.mobility[atom][cart] != 1))
            { throw std::invalid_argument("invalid static magnetic atom data"); }
        }
    }
    for (const auto& point : points)
    {
        for (int cart = 0; cart < 3; ++cart)
        {
            if (!std::isfinite(point[cart])) { throw std::invalid_argument("nonfinite magnetic k point"); }
        }
    }
    for (const auto& string : strings)
    {
        std::set<int> unique;
        if (string.size() < 3) { throw std::invalid_argument("static magnetic string must contain a full loop"); }
        for (const int k : string)
        {
            if (k < 0 || k >= static_cast<int>(points.size()) || !unique.insert(k).second)
            { throw std::invalid_argument("invalid or repeated closed-string endpoint"); }
        }
        const V step = points[string[1]]-points[string[0]];
        for (std::size_t i = 0; i < string.size(); ++i)
        {
            I image;
            if (!integer_vector(points[string[(i+1)%string.size()]]-points[string[i]]-step, tolerance, image))
            { throw std::invalid_argument("incomplete or nonuniform magnetic closed string"); }
        }
    }
    StaticMagneticPlan plan;
    std::set<int> ids;
    std::vector<std::vector<StaticStringImage>> string_maps;
    for (const auto& operation : candidates)
    {
        if (operation.id < 0 || !ids.insert(operation.id).second)
        { throw std::invalid_argument("magnetic operation IDs must be unique and nonnegative"); }
        StaticMagneticMap map;
        map.operation = operation;
        map.cartesian = geometry.lattice.Inverse() * operation.direct * geometry.lattice;
        const double determinant = map.cartesian.Det();
        const double eta = operation.antiunitary ? -1.0 : 1.0;
        std::string reason;
        if (!close(map.cartesian * map.cartesian.Transpose(), M(), tolerance)
            || std::abs(std::abs(determinant)-1.0) > tolerance) { reason = "nonorthogonal rotation"; }
        if ((field * map.cartesian - field).norm() > tolerance * std::max(1e-14, field.norm()))
        { reason = "electric field is not preserved"; }
        const auto direct = entries(operation.direct);
        for (int i = 0; i < 3 && reason.empty(); ++i)
        {
            if (!std::isfinite(operation.translation[i])
                || std::abs(operation.translation[i]*geometry.fft[i]
                    - std::round(operation.translation[i]*geometry.fft[i])) > tolerance)
            { reason = "translation incompatible with FFT grid"; }
            for (int j = 0; j < 3; ++j)
            {
                const double value = direct[3*i+j]*geometry.fft[j]/geometry.fft[i];
                if (!std::isfinite(value) || std::abs(value-std::round(value)) > tolerance)
                { reason = "rotation incompatible with FFT grid"; }
            }
        }
        std::set<int> targets;
        for (int atom = 0; atom < nat && reason.empty(); ++atom)
        {
            const V moved = geometry.positions[atom]*operation.direct + operation.translation;
            int target = -1;
            I lattice_return;
            for (int j = 0; j < nat; ++j)
            {
                I image;
                if (geometry.species[atom] == geometry.species[j]
                    && integer_vector(moved-geometry.positions[j], tolerance, image))
                {
                    if (target >= 0) { throw std::invalid_argument("ambiguous magnetic atom map"); }
                    target = j;
                    lattice_return = image;
                }
            }
            if (target < 0 || !targets.insert(target).second) { reason = "atom/species mapping"; break; }
            const V magnetic = eta * determinant * (geometry.moments[atom]*map.cartesian);
            if (!std::isfinite(magnetic.norm()) || (magnetic-geometry.moments[target]).norm() > tolerance)
            { reason = "magnetic configuration"; break; }
            const auto& from = geometry.mobility[atom];
            const auto& to = geometry.mobility[target];
            const M allowed(from[0],0,0,0,from[1],0,0,0,from[2]);
            const M required(to[0],0,0,0,to[1],0,0,0,to[2]);
            if (!close(map.cartesian.Transpose()*allowed*map.cartesian, required, tolerance))
            { reason = "atomic mobility constraints"; break; }
            map.atoms.push_back(target);
            map.atom_returns.push_back(lattice_return);
        }
        if (!reason.empty()) { plan.rejected.push_back(std::to_string(operation.id)+": "+reason); continue; }
        const M reciprocal = operation.direct.Inverse().Transpose();
        std::set<int> point_targets;
        for (int k = 0; k < static_cast<int>(points.size()) && reason.empty(); ++k)
        {
            I image;
            const int target = periodic_match(eta*(points[k]*reciprocal), points, tolerance, image);
            if (target < 0 || !point_targets.insert(target).second) { reason = "k grid is not closed"; break; }
            map.points.push_back(target);
            map.reciprocal_returns.push_back(image);
        }
        std::vector<StaticStringImage> mapped_strings;
        std::set<int> string_targets;
        for (const auto& string : strings)
        {
            if (!reason.empty()) { break; }
            std::vector<int> mapped;
            for (const int k : string) { mapped.push_back(map.points[k]); }
            int found = -1;
            StaticStringImage image;
            for (int target = 0; target < static_cast<int>(strings.size()); ++target)
            {
                if (string_image(mapped, strings[target], image.shift, image.orientation))
                { found = target; break; }
            }
            if (found < 0 || !string_targets.insert(found).second) { reason = "active closed strings are not permuted"; break; }
            image.representative = found;
            mapped_strings.push_back(image);
        }
        if (!reason.empty()) { plan.rejected.push_back(std::to_string(operation.id)+": "+reason); continue; }
        plan.maps.push_back(std::move(map));
        string_maps.push_back(std::move(mapped_strings));
    }
    for (std::size_t a = 0; a < plan.maps.size(); ++a)
    {
        for (std::size_t b = 0; b < a; ++b)
        {
            I image;
            const auto& x = plan.maps[a].operation;
            const auto& y = plan.maps[b].operation;
            if (x.antiunitary == y.antiunitary && close(x.direct,y.direct,tolerance)
                && integer_vector(x.translation-y.translation,tolerance,image))
            { throw std::invalid_argument("duplicate physical magnetic operations"); }
        }
    }
    int identity = -1;
    for (int g = 0; g < static_cast<int>(plan.maps.size()); ++g)
    {
        const auto& op = plan.maps[g].operation;
        I image;
        if (!op.antiunitary && close(op.direct,M(),tolerance) && integer_vector(op.translation,tolerance,image))
        { identity = g; }
    }
    if (identity < 0) { throw std::invalid_argument("static magnetic subgroup has no identity"); }
    for (const auto& a : plan.maps)
    {
        for (const auto& b : plan.maps)
        {
            const M rotation = a.operation.direct*b.operation.direct;
            const V translation = a.operation.translation*b.operation.direct+b.operation.translation;
            bool found = false;
            for (const auto& c : plan.maps)
            {
                I image;
                if (c.operation.antiunitary == (a.operation.antiunitary != b.operation.antiunitary)
                    && close(c.operation.direct,rotation,tolerance)
                    && integer_vector(translation-c.operation.translation,tolerance,image))
                { found = true; break; }
            }
            if (!found) { throw std::invalid_argument("filtered static magnetic operations are not a closed group"); }
        }
    }
    plan.point_source.resize(points.size());
    std::iota(plan.point_source.begin(),plan.point_source.end(),0);
    std::vector<int> string_sources(strings.size());
    std::iota(string_sources.begin(),string_sources.end(),0);
    for (int g = 0; g < static_cast<int>(plan.maps.size()); ++g)
    {
        for (int k = 0; k < static_cast<int>(points.size()); ++k) { unite(plan.point_source,k,plan.maps[g].points[k]); }
        for (int i = 0; i < static_cast<int>(strings.size()); ++i) { unite(string_sources,i,string_maps[g][i].representative); }
    }
    flatten(plan.point_source);
    flatten(string_sources);
    plan.point_operation.assign(points.size(),-1);
    plan.point_multiplicity.assign(points.size(),0);
    for (int k = 0; k < static_cast<int>(points.size()); ++k)
    {
        const int rep = plan.point_source[k];
        if (rep == k) { plan.point_representatives.push_back(k); }
        ++plan.point_multiplicity[rep];
        for (int g = 0; g < static_cast<int>(plan.maps.size()); ++g)
        {
            if (plan.maps[g].points[rep] == k) { plan.point_operation[k] = g; break; }
        }
        if (rep == k) { plan.point_operation[k] = identity; }
        if (plan.point_operation[k] < 0) { throw std::logic_error("incomplete magnetic point orbit"); }
    }
    plan.strings.resize(strings.size());
    for (int i = 0; i < static_cast<int>(strings.size()); ++i)
    {
        const int rep = string_sources[i];
        if (rep == i) { plan.string_representatives.push_back(i); }
        bool found = false;
        for (int g = 0; g < static_cast<int>(plan.maps.size()); ++g)
        {
            if (string_maps[g][rep].representative == i)
            {
                plan.strings[i] = string_maps[g][rep];
                plan.strings[i].representative = rep;
                plan.strings[i].operation = g;
                found = true;
                break;
            }
        }
        if (!found) { throw std::logic_error("incomplete magnetic string orbit"); }
    }
    return plan;
}

std::vector<int> static_magnetic_closed_subset(const StaticMagneticPlan& plan,
                                              const std::vector<bool>& allowed, const double tolerance)
{
    const int count = plan.maps.size();
    if (allowed.size() != count) { throw std::invalid_argument("invalid discrete magnetic acceptance mask"); }
    int identity = -1;
    for (int i = 0; i < count; ++i)
    {
        const auto& op = plan.maps[i].operation;
        I image;
        if (!op.antiunitary && close(op.direct, M(), tolerance) && integer_vector(op.translation, tolerance, image))
        { identity = i; }
    }
    if (identity < 0 || !allowed[identity]) { throw std::domain_error("discrete magnetic identity failed validation"); }
    std::vector<std::vector<int>> products(count, std::vector<int>(count, -1));
    for (int a = 0; a < count; ++a)
    {
        for (int b = 0; b < count; ++b)
        {
            const auto& left = plan.maps[a].operation;
            const auto& right = plan.maps[b].operation;
            const M rotation = left.direct * right.direct;
            const V translation = left.translation * right.direct + right.translation;
            for (int c = 0; c < count; ++c)
            {
                const auto& target = plan.maps[c].operation;
                I image;
                if (target.antiunitary == (left.antiunitary != right.antiunitary)
                    && close(target.direct, rotation, tolerance)
                    && integer_vector(target.translation-translation, tolerance, image))
                { products[a][b] = c; break; }
            }
            if (products[a][b] < 0) { throw std::invalid_argument("input magnetic table is not closed"); }
        }
    }
    std::vector<int> selected = {identity};
    for (int candidate = 0; candidate < count; ++candidate)
    {
        if (!allowed[candidate] || std::find(selected.begin(), selected.end(), candidate) != selected.end()) { continue; }
        std::vector<int> closure = selected;
        closure.push_back(candidate);
        bool valid = true;
        bool changed = true;
        while (valid && changed)
        {
            changed = false;
            const int size = closure.size();
            for (int a = 0; a < size && valid; ++a)
            {
                for (int b = 0; b < size; ++b)
                {
                    const int product = products[closure[a]][closure[b]];
                    if (!allowed[product]) { valid = false; break; }
                    if (std::find(closure.begin(), closure.end(), product) == closure.end())
                    { closure.push_back(product); changed = true; }
                }
            }
        }
        if (valid) { selected.swap(closure); }
    }
    std::sort(selected.begin(), selected.end());
    return selected;
}

double static_magnetic_density_error(const StaticMagneticPlan& plan,
                                    const std::array<int, 3>& fft,
                                    const std::array<std::vector<double>, 4>& density)
{
    const int size = fft[0] * fft[1] * fft[2];
    if (size <= 0) { throw std::invalid_argument("invalid magnetic density grid"); }
    for (const auto& component : density)
    {
        if (component.size() != size) { throw std::invalid_argument("incomplete magnetic density grid"); }
    }
    double error = 0.0;
    double scale = 0.0;
    for (const auto& map : plan.maps)
    {
        const double parity = map.operation.antiunitary ? -1.0 : 1.0;
        const double spin_factor = parity * map.cartesian.Det();
        for (int x = 0; x < fft[0]; ++x)
        {
            for (int y = 0; y < fft[1]; ++y)
            {
                for (int z = 0; z < fft[2]; ++z)
                {
                    const int source = (x * fft[1] + y) * fft[2] + z;
                    const V point(double(x)/fft[0], double(y)/fft[1], double(z)/fft[2]);
                    const V mapped = point * map.operation.direct + map.operation.translation;
                    int target_axis[3];
                    for (int axis = 0; axis < 3; ++axis)
                    {
                        const int image = static_cast<int>(std::llround(mapped[axis] * fft[axis]));
                        target_axis[axis] = (image % fft[axis] + fft[axis]) % fft[axis];
                    }
                    const int target = (target_axis[0] * fft[1] + target_axis[1]) * fft[2] + target_axis[2];
                    const V moment(density[1][source], density[2][source], density[3][source]);
                    const V rotated = spin_factor * (moment * map.cartesian);
                    error = std::max(error, std::abs(density[0][source] - density[0][target]));
                    scale = std::max(scale, std::abs(density[0][source]));
                    for (int axis = 0; axis < 3; ++axis)
                    {
                        error = std::max(error, std::abs(rotated[axis] - density[axis+1][target]));
                    }
                }
            }
        }
    }
    return error / std::max(1.0, scale);
}

std::vector<V> static_magnetic_force_average(const StaticMagneticPlan& plan, const std::vector<V>& forces)
{
    if (plan.maps.empty()) { throw std::invalid_argument("empty magnetic force group"); }
    std::vector<V> result(forces.size());
    for (const auto& map : plan.maps)
    {
        if (map.atoms.size() != forces.size()) { throw std::invalid_argument("magnetic force atom count mismatch"); }
        for (int i = 0; i < static_cast<int>(forces.size()); ++i)
        {
            result.at(map.atoms[i]) += forces[i]*map.cartesian;
        }
    }
    for (auto& force : result) { force /= static_cast<double>(plan.maps.size()); }
    return result;
}
}
