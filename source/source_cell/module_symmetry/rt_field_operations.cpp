#include "rt_field_operations.h"
#include "field_symmetry.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"
#include <cmath>
#include <stdexcept>

namespace ModuleSymmetry
{
namespace
{
struct RtFieldWaveform
{
    int type = -1;
    std::vector<double> shape;
};

bool same_rt_field_waveform(const RtFieldWaveform& left, const RtFieldWaveform& right)
{
    return left.type == right.type && left.shape == right.shape;
}

RtFieldWaveform rt_field_waveform(const Input_para& input, const int type, const std::size_t occurrence)
{
    RtFieldWaveform waveform;
    waveform.type = type;
    if (type == 0)
    {
        waveform.shape = {input.td_gauss_freq.at(occurrence), input.td_gauss_phase.at(occurrence),
                          input.td_gauss_sigma.at(occurrence), input.td_gauss_t0.at(occurrence)};
    }
    else if (type == 1)
    {
        waveform.shape = {input.td_trape_freq.at(occurrence), input.td_trape_phase.at(occurrence),
                          input.td_trape_t1.at(occurrence), input.td_trape_t2.at(occurrence),
                          input.td_trape_t3.at(occurrence)};
    }
    else if (type == 2)
    {
        waveform.shape = {input.td_trigo_freq1.at(occurrence), input.td_trigo_freq2.at(occurrence),
                          input.td_trigo_phase1.at(occurrence), input.td_trigo_phase2.at(occurrence)};
    }
    else if (type == 3)
    {
        waveform.shape = {input.td_heavi_t0.at(occurrence)};
    }
    else if (type == 4)
    {
        waveform.shape = {input.td_supsine_freq.at(occurrence), input.td_supsine_phase.at(occurrence),
                          input.td_supsine_sigma.at(occurrence),
                          static_cast<double>(input.td_supsine_tstart.at(occurrence)),
                          static_cast<double>(input.td_supsine_tend.at(occurrence))};
    }
    else if (type == 5)
    {
        waveform.shape = {input.td_erf_rate.at(occurrence), input.td_erf_t0.at(occurrence)};
    }
    else
    {
        throw std::invalid_argument("Invalid RT field waveform type");
    }
    return waveform;
}

double rt_field_amplitude(const Input_para& input, const int type, const std::size_t occurrence)
{
    if (type == 0) { return input.td_gauss_amp.at(occurrence); }
    if (type == 1) { return input.td_trape_amp.at(occurrence); }
    if (type == 2) { return input.td_trigo_amp.at(occurrence); }
    if (type == 3) { return input.td_heavi_amp.at(occurrence); }
    if (type == 4) { return input.td_supsine_amp.at(occurrence); }
    if (type == 5) { return input.td_erf_amp.at(occurrence); }
    throw std::invalid_argument("Invalid RT field amplitude type");
}

std::vector<ModuleBase::Vector3<double>> rt_field_profile_directions(const Input_para& input)
{
    std::vector<ModuleBase::Vector3<double>> nonzero_directions;
    if (input.td_vext)
    {
        std::vector<RtFieldWaveform> waveforms;
        std::vector<ModuleBase::Vector3<double>> directions;
        std::vector<std::size_t> occurrences(6, 0);
        for (std::size_t field_index = 0; field_index < input.td_ttype.size(); ++field_index)
        {
            const int type = input.td_ttype[field_index];
            if (type < 0 || type >= static_cast<int>(occurrences.size()))
            {
                throw std::invalid_argument("Invalid RT field waveform index");
            }
            const std::size_t occurrence = occurrences[static_cast<std::size_t>(type)]++;
            const RtFieldWaveform waveform = rt_field_waveform(input, type, occurrence);
            const int direction = input.td_vext_dire.at(field_index);
            if (direction < 1 || direction > 3)
            {
                throw std::invalid_argument("Invalid RT field direction");
            }
            const double amplitude = rt_field_amplitude(input, type, occurrence);
            ModuleBase::Vector3<double> contribution;
            contribution[direction - 1] = amplitude;
            std::size_t group = waveforms.size();
            for (std::size_t candidate = 0; candidate < waveforms.size(); ++candidate)
            {
                if (same_rt_field_waveform(waveforms[candidate], waveform))
                {
                    group = candidate;
                    break;
                }
            }
            if (group == waveforms.size())
            {
                waveforms.push_back(waveform);
                directions.push_back(contribution);
            }
            else
            {
                directions[group] += contribution;
            }
        }
        for (const auto& direction : directions)
        {
            if (direction.norm() > 0.0)
            {
                nonzero_directions.push_back(direction);
            }
        }
    }
    const ModuleBase::Vector3<double> static_field = input.static_efield_cart();
    if (!std::isfinite(static_field.x) || !std::isfinite(static_field.y) || !std::isfinite(static_field.z))
    {
        throw std::invalid_argument("Static electric field must be finite");
    }
    if (static_field.norm() > 0.0)
    {
        nonzero_directions.push_back(static_field);
    }
    return nonzero_directions;
}

}

std::vector<int> select_rt_field_operations(const UnitCell& cell,const Input_para& input)
{
    std::vector<ModuleBase::Vector3<double>> positions;
    std::vector<int> types;
    for (int type=0; type<cell.ntype; ++type)
    {
        for (int atom=0; atom<cell.atoms[type].na; ++atom)
        {
            positions.push_back(cell.atoms[type].taud[atom]);
            types.push_back(type);
        }
    }
    if (positions.size()!=static_cast<std::size_t>(cell.nat))
    { throw std::invalid_argument("Invalid RT atom-position count"); }
    std::vector<std::vector<int>> atom_maps;
    for (int operation=0; operation<cell.symm.nrotk; ++operation)
    {
        std::vector<int> map(cell.nat);
        for (int atom=0; atom<cell.nat; ++atom) { map[atom]=cell.symm.get_rotated_atom(operation,atom); }
        atom_maps.push_back(map);
    }
    const std::vector<ModuleBase::Matrix3> direct(cell.symm.gmatrix,cell.symm.gmatrix+cell.symm.nrotk);
    const std::vector<ModuleBase::Vector3<double>> fields = rt_field_profile_directions(input);
    if (fields.empty()) { throw std::invalid_argument("RT field amplitudes define no nonzero direction"); }
    if (input.td_fixed_sewing_frame)
    {
        const std::vector<ModuleBase::Vector3<double>> translations(cell.symm.gtrans,cell.symm.gtrans+cell.symm.nrotk);
        return ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
            direct,translations,cell.latvec,positions,types,atom_maps,fields,input.symmetry_prec);
    }
    return ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
        direct,cell.latvec,positions,atom_maps,fields,input.symmetry_prec);
}

}
