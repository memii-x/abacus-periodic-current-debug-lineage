#include "native_endpoint_dftu.h"

#include "native_endpoint_hs.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_estate/fp_energy.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_pw/module_pwdft/dftu_base.h"

namespace module_rt
{
namespace
{
void append_vector(std::vector<double>& identity, const ModuleBase::Vector3<double>& item)
{
    identity.insert(identity.end(), {item.x, item.y, item.z});
}

void append_grid(std::vector<double>& identity, const K_Vectors& grid)
{
    const int count = grid.get_nks();
    identity.push_back(count);
    for (int i = 0; i < count; ++i)
    {
        append_vector(identity, grid.kvec_d[i]);
        identity.push_back(grid.wk[i]);
    }
}
}

NativeEndpointDftu capture_native_endpoint_dftu(const UnitCell& cell, const K_Vectors& representatives,
    const K_Vectors& full_grid, const elecstate::TDFieldManager& field, const Plus_U_Base& dftu,
    const double onsite_radius, const double total_energy)
{
    NativeEndpointDftu endpoint;
    endpoint.hubbard_energy = dftu.get_energy();
    endpoint.total_energy = total_energy;
    endpoint.identity = {onsite_radius, cell.lat0, static_cast<double>(cell.ntype)};
    append_vector(endpoint.identity, cell.a1);
    append_vector(endpoint.identity, cell.a2);
    append_vector(endpoint.identity, cell.a3);
    append_vector(endpoint.identity, field.A_left_ha());
    append_vector(endpoint.identity, field.A_prop_ha());
    append_vector(endpoint.identity, field.A_state_ha());
    append_vector(endpoint.identity, field.efield_ha());
    append_grid(endpoint.identity, representatives);
    append_grid(endpoint.identity, full_grid);
    for (int type = 0; type < cell.ntype; ++type)
    {
        const int l = dftu.get_l_channel(type);
        const auto& atoms = cell.atoms[type];
        const int orbitals = 2 * l + 1;
        endpoint.identity.insert(endpoint.identity.end(),
            {static_cast<double>(l), dftu.get_u_current(type), static_cast<double>(atoms.na)});
        for (int atom = 0; atom < atoms.na; ++atom)
        {
            append_vector(endpoint.identity, atoms.taud[atom]);
            if (l >= 0)
            {
                const int iat = cell.itia2iat(type, atom);
                std::vector<double> occupation(4 * orbitals * orbitals);
                dftu.occmat().get_flat(iat, l, occupation);
                endpoint.occupation.insert(endpoint.occupation.end(), occupation.begin(), occupation.end());
            }
        }
    }
    return endpoint;
}

void apply_native_endpoint_dftu(const NativeEndpointDftu& saved, const UnitCell& cell,
    Plus_U_Base& dftu, elecstate::fenergy& energy)
{
    auto offset = saved.occupation.begin();
    for (int type = 0; type < cell.ntype; ++type)
    {
        const int l = dftu.get_l_channel(type);
        if (l < 0) { continue; }
        const int orbitals = 2 * l + 1;
        const int size = 4 * orbitals * orbitals;
        for (int atom = 0; atom < cell.atoms[type].na; ++atom)
        {
            const int iat = cell.itia2iat(type, atom);
            const std::vector<double> occupation(offset, offset + size);
            dftu.occmat().set_flat(iat, l, 0, occupation);
            offset += size;
        }
    }
    dftu.set_energy(saved.hubbard_energy);
    energy.edftu = saved.hubbard_energy;
    energy.etot = saved.total_energy;
    energy.etot_old = saved.total_energy;
}
}
