#include "klist.h"

#include "klist_io.h"
#include "source_base/formatter.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_cell/module_symmetry/field_symmetry.h"
#include <cmath>
#include <iterator>
#include <utility>
#include <stdexcept>

#ifdef __MPI
namespace
{
void broadcast_vector(std::vector<int>& values)
{
    int size = values.size();
    Parallel_Common::bcast_int(size);
    values.resize(size);
    Parallel_Common::bcast_int(values.data(), size);
}

void broadcast_vector(std::vector<double>& values)
{
    int size = values.size();
    Parallel_Common::bcast_int(size);
    values.resize(size);
    Parallel_Common::bcast_double(values.data(), size);
}

void broadcast_points(std::vector<ModuleBase::Vector3<double>>& points, const int rank)
{
    std::vector<double> packed;
    if (rank == 0)
    {
        for (const auto& point : points)
        {
            packed.push_back(point.x);
            packed.push_back(point.y);
            packed.push_back(point.z);
        }
    }
    broadcast_vector(packed);
    points.resize(packed.size() / 3);
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        points[i] = {packed[3 * i], packed[3 * i + 1], packed[3 * i + 2]};
    }
}

void broadcast_unitary_mapping(K_Vectors::UnitaryStarMap& mapping, const int rank)
{
    broadcast_points(mapping.full_points, rank);
    broadcast_points(mapping.representative_points, rank);
    broadcast_vector(mapping.full_weights);
    broadcast_vector(mapping.representative_indices);
    broadcast_vector(mapping.member_operations);
    broadcast_vector(mapping.restoration_indices);
    broadcast_vector(mapping.star_sizes);
    broadcast_vector(mapping.permitted_operations);
}
}
#endif

bool K_Vectors::reduce_by_unitary_operations(const ModuleSymmetry::Symmetry& symm,
    const int nspin, const std::vector<int>& permitted_operations,
    UnitaryStarMap& mapping)
{
    // This primitive operates on the complete spin-free mesh only. It does
    // not read launcher globals or perform rank-local collective operations.
    if (!this->is_mp || !this->kd_done || (nspin != 1 && nspin != 2 && nspin != 4)
        || this->nkstot <= 0 || this->nkstot != this->nkstot_nospin
        || this->nks != this->nkstot || this->kvec_d.size() < this->nkstot
        || this->wk.size() < this->nkstot || symm.nrotk <= 0 || symm.nrotk > 48)
    {
        return false;
    }
    std::size_t mesh_size = 1;
    for (const int dimension : this->nmp)
    {
        if (dimension <= 0 || mesh_size > static_cast<std::size_t>(this->nkstot) / dimension)
        {
            return false;
        }
        mesh_size *= dimension;
    }
    if (mesh_size != static_cast<std::size_t>(this->nkstot))
    {
        return false;
    }
    const std::vector<ModuleBase::Matrix3> operations(symm.kgmatrix, symm.kgmatrix + symm.nrotk);
    if (!ModuleSymmetry::FieldSymmetry::valid_unitary_subgroup(
            operations, permitted_operations, symm.epsilon))
    {
        return false;
    }
    const double weight = this->wk[0];
    if (!std::isfinite(weight) || weight <= 0.0)
    {
        return false;
    }
    // Membership in the uniform MP mesh is tested in grid-index coordinates;
    // this includes the offset, and avoids an O(nk^2) full-point lookup.
    const ModuleBase::Vector3<double> origin = this->kvec_d[0];
    for (int member = 0; member < this->nkstot; ++member)
    {
        if (!std::isfinite(this->wk[member])
            || std::abs(this->wk[member] - weight) > symm.epsilon * weight)
        {
            return false;
        }
        for (const int operation : permitted_operations)
        {
            const ModuleBase::Vector3<double> difference = this->kvec_d[member] * operations[operation] - origin;
            const double index[3] = {difference.x * this->nmp[0],
                                     difference.y * this->nmp[1],
                                     difference.z * this->nmp[2]};
            for (const double component : index)
            {
                if (!std::isfinite(component) || std::abs(component - std::round(component)) >= symm.epsilon)
                {
                    return false;
                }
            }
        }
    }
    if (permitted_operations.size() == 1 && permitted_operations.front() == 0)
    {
        // Do not send an identity-only map through reduce_ibz. Its generic
        // listed-grid reducer is allowed to reorder representatives, which
        // would make an unreduced map look non-identity to RT consumers and
        // unnecessarily trigger full-grid restoration GEMMs.
        mapping.full_points.assign(this->kvec_d.begin(), this->kvec_d.begin() + this->nkstot);
        mapping.full_weights.assign(this->wk.begin(), this->wk.begin() + this->nkstot);
        mapping.representative_points = mapping.full_points;
        mapping.representative_indices.resize(this->nkstot);
        mapping.member_operations.assign(this->nkstot, 0);
        mapping.restoration_indices.resize(this->nkstot);
        mapping.star_sizes.assign(this->nkstot, 1);
        mapping.permitted_operations = permitted_operations;
        this->kstars.clear();
        this->kstars.resize(this->nkstot);
        for (int member = 0; member < this->nkstot; ++member)
        {
            mapping.representative_indices[member] = member;
            mapping.restoration_indices[member] = member;
            this->kstars[member].emplace(0, this->kvec_d[member]);
        }
        return true;
    }
    // Work on a copy: reduce_ibz folds points and may replace representatives.
    // All mappings must be built after that final replacement, not during it.
    K_Vectors trial;
    trial.nkstot = this->nkstot;
    trial.nkstot_nospin = this->nkstot_nospin;
    trial.kvec_d = this->kvec_d;
    trial.wk = this->wk;
    // A scratch listed-grid reducer uses equivalence modulo reciprocal
    // lattice; the validated MP geometry needs no second Bravais analysis.
    std::vector<ModuleBase::Matrix3> selected;
    for (const int operation : permitted_operations)
    {
        selected.push_back(operations[operation]);
    }
    std::vector<ModuleBase::Vector3<double>> representatives;
    std::vector<double> weights;
    std::vector<int> indices;
    std::vector<int> first_members;
    const ModuleBase::Matrix3 unused_lattice;
    const int selected_count = selected.size();
    trial.reduce_ibz(selected.data(), selected_count, unused_lattice, unused_lattice,
                     selected.data(), symm.epsilon, representatives, weights, indices, first_members);
    UnitaryStarMap result;
    result.full_points.assign(this->kvec_d.begin(), this->kvec_d.begin() + this->nkstot);
    result.full_weights.assign(this->wk.begin(), this->wk.begin() + this->nkstot);
    result.permitted_operations = permitted_operations;
    result.representative_points = representatives;
    result.representative_indices = indices;
    if (!ModuleSymmetry::FieldSymmetry::build_static_star_map(result.full_points,
            representatives, operations, permitted_operations, indices, symm.epsilon,
            result.member_operations, result.star_sizes))
    {
        return false;
    }
    std::vector<std::map<int, ModuleBase::Vector3<double>>> stars(representatives.size());
    for (std::size_t member = 0; member < result.full_points.size(); ++member)
    {
        const int representative = indices[member];
        const int operation = result.member_operations[member];
        if (!stars[representative].emplace(operation, result.full_points[member]).second)
        {
            return false;
        }
    }
    std::vector<int> star_offsets(stars.size(), 0);
    for (std::size_t representative = 1; representative < stars.size(); ++representative)
    {
        star_offsets[representative] = star_offsets[representative - 1] + stars[representative - 1].size();
    }
    result.restoration_indices.resize(result.full_points.size());
    for (std::size_t member = 0; member < result.full_points.size(); ++member)
    {
        const int representative = indices[member];
        const auto& star = stars[representative];
        const auto operation = star.find(result.member_operations[member]);
        result.restoration_indices[member] = star_offsets[representative] + std::distance(star.begin(), operation);
    }
    this->kvec_d = representatives;
    this->wk = weights;
    this->ibz_index = indices;
    this->kstars = stars;
    this->nkstot = representatives.size();
    this->nks = this->nkstot;
    this->kc_done = false;
    mapping = std::move(result);
    return true;
}

void K_Vectors::set(const UnitCell& ucell,
                    const ModuleSymmetry::Symmetry& symm,
                    const std::string& k_file_name,
                    const int& nspin_in,
                    const ModuleBase::Matrix3& reciprocal_vec,
                    const ModuleBase::Matrix3& latvec,
                    std::ofstream& ofs,
                    std::ofstream& ofs_warning,
                    const bool use_ibz,
                    const std::string& global_out_dir,
                    const bool gamma_only_local,
                    const double kspacing[3],
                    const std::string& kmesh_type,
                    const double koffset[3])
{
    this->set_impl(ucell, symm, k_file_name, nspin_in, reciprocal_vec, latvec, ofs, ofs_warning,
        use_ibz, global_out_dir, gamma_only_local, kspacing, kmesh_type, koffset, nullptr, nullptr);
}

void K_Vectors::set_full_unitary_view(const K_Vectors& representatives,
    const UnitaryStarMap& mapping, const int nspin,
    const ModuleBase::Matrix3& reciprocal_vectors)
{
    const int channels = nspin == 2 ? 2 : 1;
    const int full_count = mapping.full_points.size();
    const int rep_count = mapping.representative_points.size();
    int invalid = this == &representatives || (nspin != 1 && nspin != 2 && nspin != 4)
        || representatives.para_k.kpar != 1 || !representatives.is_mp
        || full_count <= 0 || rep_count <= 0 || mapping.full_weights.size() != mapping.full_points.size()
        // In MPI, get_nks() is pool-local while the unitary map is a global
        // spin-free star map.  Validate the global representative count;
        // requiring the local count rejects a valid full-BZ identity view when
        // the points are distributed across ranks.
        || representatives.get_nkstot() != channels * rep_count;
    for (const double weight : mapping.full_weights)
    {
        invalid |= !std::isfinite(weight) || weight <= 0.0;
    }
    for (const auto& point : mapping.full_points)
    {
        invalid |= !std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z);
    }
    Parallel_Reduce::reduce_max(invalid);
    if (invalid) { throw std::invalid_argument("Invalid unitary full-grid view"); }
    int minimum_count = full_count;
    int maximum_count = full_count;
    Parallel_Reduce::reduce_min(minimum_count);
    Parallel_Reduce::reduce_max(maximum_count);
    if (minimum_count != maximum_count)
    {
        throw std::invalid_argument("Unitary full-grid map sizes differ across ranks");
    }
    K_Vectors full;
    full.spin_mult = channels;
    full.nkstot_nospin = full_count;
    full.nkstot = full_count;
    full.para_k.kinfo(full.nkstot, representatives.para_k.kpar, representatives.para_k.my_pool,
        representatives.para_k.rank_in_pool, representatives.para_k.nproc, nspin);
    full.nkstot = channels * full_count;
    full.nks = full.nkstot;
    full.is_mp = true;
    full.k_kword = representatives.k_kword;
    full.k_nkstot = representatives.k_nkstot;
    full.kd_done = true;
    full.kc_done = true;
    for (int direction = 0; direction < 3; ++direction)
    {
        full.nmp[direction] = representatives.nmp[direction];
        full.koffset[direction] = representatives.koffset[direction];
    }
    full.kvec_c_full.resize(full_count);
    full.kstars.resize(full_count);
    full.ibz_index.resize(full_count);
    full.kvec_d.resize(full.nks);
    full.kvec_c.resize(full.nks);
    full.wk.resize(full.nks);
    full.isk.resize(full.nks);
    full.ngk.assign(full.nks, 0);
    full.ik2iktot.resize(full.nks);
    for (int member = 0; member < full_count; ++member)
    {
        const auto cartesian = mapping.full_points[member] * reciprocal_vectors;
        full.kvec_c_full[member] = cartesian;
        full.kstars[member] = {{0, mapping.full_points[member]}};
        full.ibz_index[member] = member;
        for (int spin = 0; spin < channels; ++spin)
        {
            const int index = spin * full_count + member;
            full.kvec_d[index] = mapping.full_points[member];
            full.kvec_c[index] = cartesian;
            full.wk[index] = mapping.full_weights[member];
            full.isk[index] = spin;
            full.ik2iktot[index] = index;
        }
    }
    *this = std::move(full);
}

void K_Vectors::set(const UnitCell& ucell,
                    const ModuleSymmetry::Symmetry& symm,
                    const std::string& k_file_name,
                    const int& nspin_in,
                    const ModuleBase::Matrix3& reciprocal_vec,
                    const ModuleBase::Matrix3& latvec,
                    std::ofstream& ofs,
                    std::ofstream& ofs_warning,
                    const bool use_ibz,
                    const std::string& global_out_dir,
                    const bool gamma_only_local,
                    const double kspacing[3],
                    const std::string& kmesh_type,
                    const double koffset[3],
                    const std::vector<int>& permitted_operations,
                    UnitaryStarMap& mapping)
{
    this->set_impl(ucell, symm, k_file_name, nspin_in, reciprocal_vec, latvec, ofs, ofs_warning,
        use_ibz, global_out_dir, gamma_only_local, kspacing, kmesh_type, koffset, &permitted_operations, &mapping);
}

void K_Vectors::set_impl(const UnitCell& ucell,
                    const ModuleSymmetry::Symmetry& symm,
                    const std::string& k_file_name,
                    const int& nspin_in,
                    const ModuleBase::Matrix3& reciprocal_vec,
                    const ModuleBase::Matrix3& latvec,
                    std::ofstream& ofs,
                    std::ofstream& ofs_warning,
                    const bool use_ibz,
                    const std::string& global_out_dir,
                    const bool gamma_only_local,
                    const double kspacing[3],
                    const std::string& kmesh_type,
                    const double koffset[3],
                    const std::vector<int>* permitted_operations,
                    UnitaryStarMap* mapping)
{
    ModuleBase::TITLE("K_Vectors", "set");

    ofs << "\n";
    ofs << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " |                       #Setup K-points#                             |" << std::endl;
    ofs << " | We setup the k-points according to input parameters.               |" << std::endl;
    ofs << " | The reduced k-points are set according to symmetry operations.     |" << std::endl;
    ofs << " | We treat the spin as another set of k-points.                      |" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << std::endl;
    ofs << "\n";

    ofs << "\n SETUP K-POINTS" << std::endl;

    const std::string global_out_dir_ = global_out_dir;
    const bool gamma_only_local_ = gamma_only_local;
    const std::string kmesh_type_ = kmesh_type;
    const int my_rank = GlobalV::MY_RANK;
    const int my_pool = GlobalV::MY_POOL;

    // (1) print nspin, set the k-point spin multiplicity, read kpoints.
    ModuleBase::GlobalFunc::OUT(ofs, "nspin", nspin_in);

    if (nspin_in != 1 && nspin_in != 2 && nspin_in != 4)
    {
        ModuleBase::WARNING_QUIT("K_Vectors::set", "Only available for nspin 1, 2 or 4");
    }

    // non-collinear (nspin=4) does not double the k-point list, so its
    // k-point spin multiplicity is the same as for the unpolarized case.
    this->spin_mult = (nspin_in == 4) ? 1 : nspin_in;

    bool read_succesfully = this->read_kpoints(ucell,
                                               k_file_name,
                                               gamma_only_local_,
                                               kspacing,
                                               kmesh_type_,
                                               koffset,
                                               ofs,
                                               ofs_warning,
                                               my_rank);
#ifdef __MPI
    Parallel_Common::bcast_bool(read_succesfully);
#endif
    if (!read_succesfully)
    {
        ModuleBase::WARNING_QUIT("K_Vectors::set", "Something wrong while reading KPOINTS.");
    }

    // output kpoints file
    std::string skpt1;
    std::string skpt2;

    // complement the Cartesian coordinates of the full k-point list
    KListIO::fill_full_kvec(this->kc_done,
                            this->kd_done,
                            this->nkstot_nospin,
                            reciprocal_vec,
                            this->kvec_c,
                            this->kvec_d,
                            this->kvec_c_full);


    // (2)
    // reduce kpoints to IBZ according to symmetry operations
    if (permitted_operations != nullptr)
    {
        bool valid = use_ibz;
        if (my_rank == 0 && valid)
        {
            valid = this->reduce_by_unitary_operations(symm, nspin_in, *permitted_operations, *mapping);
        }
#ifdef __MPI
        Parallel_Common::bcast_bool(valid);
#endif
        if (!valid)
        {
            ModuleBase::WARNING_QUIT("K_Vectors::set", "Invalid unitary MP setup; reduction must be enabled");
        }
    }
    else if (use_ibz)
    {
        bool match = true;
        // calculate kpoints in IBZ and reduce kpoints according to symmetry
        this->reduce_by_symmetry(ucell, symm, ModuleSymmetry::Symmetry::symm_flag, skpt1, match, my_rank, ofs);
#ifdef __MPI
        Parallel_Common::bcast_bool(match);
#endif
        if (!match)
        {
            this->handle_symmetry_mismatch(ucell, symm, skpt1, match, my_rank, ofs);
        }
    }

    // (3)
    // Improve k point information

    // Complement the coordinates of k point
    this->set_both_kvec(reciprocal_vec, latvec, skpt2, ofs, ofs_warning);

    if (my_rank == 0)
    {
        // output kpoints file
        std::stringstream skpt;
        skpt << global_out_dir_ << "KPT.info"; //mohan modified 20250325
        std::ofstream ofkpt(skpt.str().c_str()); // clear kpoints
        ofkpt << skpt2 << skpt1;
        ofkpt.close();
    }

    int deg = (nspin_in == 1) ? 2 : 1;
    // normalize k points weights according to nspin
    this->normalize_wk(deg);
    if (mapping != nullptr && my_rank == 0)
    {
        for (std::size_t member = 0; member < mapping->full_weights.size(); ++member)
        {
            const int representative = mapping->representative_indices[member];
            mapping->full_weights[member] = this->wk[representative] / mapping->star_sizes[representative];
        }
    }

    // It's very important in parallel case,
    // firstly do the mpi_k() and then
    // do set_kup_and_kdw()
    this->para_k.kinfo(nkstot,
                       GlobalV::KPAR,
                       my_pool,
                       GlobalV::RANK_IN_POOL,
                       GlobalV::NPROC,
                       nspin_in); // assign k points to several process pools
    if (mapping != nullptr && this->para_k.kpar != 1)
    {
        ModuleBase::WARNING_QUIT("K_Vectors::set", "Unitary RT setup currently requires KPAR=1");
    }
#ifdef __MPI
    // distribute K point data to the corresponding process
    if (mapping != nullptr && my_rank != 0)
    {
        // bcast_kstars inserts members rather than replacing existing keys.
        // A second setup must not retain members from the preceding geometry.
        this->kstars.clear();
    }
    this->mpi_k(ofs, my_rank, my_pool);
    if (mapping != nullptr)
    {
        KListIO::bcast_kstars(this->kstars, this->nkstot, my_rank);
        broadcast_unitary_mapping(*mapping, my_rank);
        // read_kpoints runs only on root. Consumers also need these MP
        // flags/type fields, not just the already-broadcast nmp/offset arrays.
        Parallel_Common::bcast_bool(this->is_mp);
        Parallel_Common::bcast_string(this->k_kword);
        Parallel_Common::bcast_int(this->k_nkstot);
    }
#endif

    // set the k vectors for the up and down spin
    this->set_kup_and_kdw(ofs);

    // initialize ibz_index
    if (mapping != nullptr)
    {
        this->ibz_index = mapping->representative_indices;
    }
    else
    {
        this->ibz_index.resize(this->nkstot_nospin);
        for (int ik = 0; ik < this->nkstot_nospin; ik++)
        {
            this->ibz_index[ik] = ik;
        }
    }
    
    // get ik2iktot: map local k indices to global indices in the pool
    KListIO::build_ik2iktot(this->para_k.my_pool,
                            this->para_k.startk_pool,
                            this->spin_mult,
                            this->nks,
                            this->nkstot,
                            this->ik2iktot);

    this->print_klists(ofs);

    // std::cout << " NUMBER OF K-POINTS   : " << nkstot << std::endl;

    return;
}

void K_Vectors::handle_symmetry_mismatch(const UnitCell& ucell,
                                         const ModuleSymmetry::Symmetry& symm,
                                         std::string& skpt,
                                         bool& match,
                                         const int my_rank,
                                         std::ofstream& ofs)
{
    std::cout << "Optimized lattice type of reciprocal lattice cannot match the optimized real lattice. "
              << std::endl;
    std::cout << "It is often because the inaccuracy of lattice parameters in STRU." << std::endl;
    if (ModuleSymmetry::Symmetry::symm_autoclose)
    {
        ModuleBase::WARNING("K_Vectors::ibz_kpoint", "Automatically set symmetry to 0 and continue ...");
        std::cout << "Automatically set symmetry to 0 and continue ..." << std::endl;
        ModuleSymmetry::Symmetry::symm_flag = 0;
        match = true;
        this->reduce_by_symmetry(ucell, symm, ModuleSymmetry::Symmetry::symm_flag, skpt, match, my_rank, ofs);
    }
    else
    {
        ModuleBase::WARNING_QUIT("K_Vectors::ibz_kpoint",
                                 "Possible solutions: \n \
1. Refine the lattice parameters in STRU;\n \
2. Use a different`symmetry_prec`.  \n \
3. Close symemtry: set `symmetry` to 0 in INPUT. \n \
4. Set `symmetry_autoclose` to 1 in INPUT to automatically close symmetry when this error occurs.");
    }
}

// Resize the k-point containers to kpoint_number. The base class resizes
// kvec_c/kvec_d/kvec_c_full/wk/ngk; here we additionally resize isk.
// Callers pass nkstot * spin_mult so spin-polarized (nspin=2) runs have
// room for the up/down doubling done in set_kup_and_kdw().
void K_Vectors::renew(const int& kpoint_number)
{
    ReciprocalGrid::renew(kpoint_number);
    isk.resize(kpoint_number);

    return;
}

// Read the KPT file, which contains K-point coordinates, weights, and grid size information
// Generate K-point grid according to different parameters of the KPT file
bool K_Vectors::read_kpoints(const UnitCell& ucell,
                             const std::string& fn,
                             const bool gamma_only_local,
                             const double kspacing[3],
                             const std::string& kmesh_type,
                             const double koffset[3],
                             std::ofstream& ofs_running,
                             std::ofstream& ofs_warning,
                             const int my_rank)
{
    ModuleBase::TITLE("K_Vectors", "read_kpoints");
    if (my_rank != 0)
    {
        return true;
    }

    // 1. Overwrite the KPT file and default K-point information if needed
    // mohan add 2010-09-04
    KListIO::write_auto_kfile(ucell, fn, gamma_only_local, kspacing, kmesh_type, koffset, ofs_warning);

    // 2. Read the KPT file and build the k-point list
    return this->parse_kfile(fn, ofs_running, ofs_warning);
}

// 2. Generate the K-point grid automatically according to the KPT file
bool K_Vectors::parse_kfile(const std::string& fn, std::ofstream& ofs_running, std::ofstream& ofs_warning)
{
    // 2.1 read the KPT file
    std::ifstream ifk(fn.c_str());
    if (!ifk)
    {
        ofs_warning << " Can't find File name : " << fn << std::endl;
        return false;
    }

    ifk >> std::setiosflags(std::ios::uppercase);

    ifk.clear();
    ifk.seekg(0);

    std::string kword;

    if (!KListIO::find_kpoints_header(ifk))
    {
        ofs_warning << " symbol K_POINTS not found." << std::endl;
        return false;
    }

    // input k-points are in 2pi/a units
    ModuleBase::GlobalFunc::READ_VALUE(ifk, nkstot);

    this->k_nkstot = nkstot; // LiuXh add 20180619

    // std::cout << " nkstot = " << nkstot << std::endl;
    ModuleBase::GlobalFunc::READ_VALUE(ifk, kword);

    this->k_kword = kword; // LiuXh add 20180619

    // mohan update 2021-02-22
    const int max_kpoints = 100000;
    if (nkstot > max_kpoints)
    {
        ofs_warning << " nkstot > MAX_KPOINTS" << std::endl;
        return false;
    }

    // 2.2 Select different methods and generate K-point grid
    bool kpts_ok = true;
    if (nkstot == 0) // nkstot==0, use monkhorst_pack. add by dwan
    {
        kpts_ok = this->read_mp_mesh(ifk, kword, ofs_running, ofs_warning);
    }
    else if (nkstot > 0) // nkstot>0, the K-point information is clearly set
    {
        kpts_ok = this->read_listed_kpoints(ifk, kword, ofs_warning);
    }

    if (!kpts_ok)
    {
        return false;
    }

    this->nkstot_nospin = this->nks = this->nkstot;

    ModuleBase::GlobalFunc::OUT(ofs_running, "nkstot", nkstot);
    return true;
} // END SUBROUTINE

bool K_Vectors::read_mp_mesh(std::ifstream& ifk,
                             const std::string& kword,
                             std::ofstream& ofs_running,
                             std::ofstream& ofs_warning)
{
    int k_type = 0;
    if (kword == "Gamma") // MP(Gamma)
    {
        is_mp = true;
        k_type = 0;
        ModuleBase::GlobalFunc::OUT(ofs_running, "Input type of k points", "Monkhorst-Pack(Gamma)");
    }
    else if (kword == "Monkhorst-Pack" || kword == "MP" || kword == "mp")
    {
        is_mp = true;
        k_type = 1;
        ModuleBase::GlobalFunc::OUT(ofs_running, "Input type of k points", "Monkhorst-Pack");
    }
    else
    {
        ofs_warning << " Error: neither Gamma nor Monkhorst-Pack." << std::endl;
        return false;
    }

    ifk >> nmp[0] >> nmp[1] >> nmp[2];

    this->koffset[0] = 0;
    this->koffset[1] = 0;
    this->koffset[2] = 0;
    if (!(ifk >> this->koffset[0] >> this->koffset[1] >> this->koffset[2]))
    {
        ofs_warning << " K_Vectors::read_kpoints  warning : "
                    << "Missing k-point offsets in the k-points file." << std::endl;
    }

    this->Monkhorst_Pack(nmp, this->koffset, k_type);
    return true;
}

bool K_Vectors::read_listed_kpoints(std::ifstream& ifk, const std::string& kword, std::ofstream& ofs_warning)
{
    if (kword == "Cartesian" || kword == "C") // Cartesian coordinates
    {
        this->renew(nkstot * this->spin_mult); // mohan fix bug 2009-09-01
        KListIO::read_kpt_list(ifk, nkstot, this->kvec_c, this->wk);
        this->kc_done = true;
        return true;
    }
    if (kword == "Direct" || kword == "D") // Direct coordinates
    {
        this->renew(nkstot * this->spin_mult); // mohan fix bug 2009-09-01
        KListIO::read_kpt_list(ifk, nkstot, this->kvec_d, this->wk);
        this->kd_done = true;
        return true;
    }
    if (kword == "Line_Cartesian")
    {
        return this->setup_line_kpoints(ifk, this->kvec_c, true, ofs_warning);
    }
    if (kword == "Line_Direct" || kword == "L" || kword == "Line")
    {
        return this->setup_line_kpoints(ifk, this->kvec_d, false, ofs_warning);
    }

    ofs_warning << " Error : neither Cartesian nor Direct kpoint." << std::endl;
    return false;
}

bool K_Vectors::setup_line_kpoints(std::ifstream& ifk,
                                   std::vector<ModuleBase::Vector3<double>>& kvec,
                                   const bool cartesian,
                                   std::ofstream& ofs_warning)
{
    if (ModuleSymmetry::Symmetry::symm_flag == 1)
    {
        ofs_warning << " K_Vectors::read_kpoints  warning : "
                    << "Line mode of k-points is open, please set symmetry to 0 or -1."
                    << std::endl;
        return false;
    }

    this->interpolate_k_between(ifk, kvec);

    std::for_each(this->wk.begin(), this->wk.end(), [](double& d) { d = 1.0; });

    if (cartesian)
    {
        this->kc_done = true;
    }
    else
    {
        this->kd_done = true;
    }
    return true;
}

void K_Vectors::interpolate_k_between(std::ifstream& ifk, std::vector<ModuleBase::Vector3<double>>& kvec)
{
    // Thin wrapper: the interpolation itself is the this-free KListIO::interp_line;
    // here we only size the member containers and copy the results back.
    const KListIO::LineK line = KListIO::interp_line(ifk, this->nkstot);

    this->nkstot = line.nks_total;
    this->renew(this->nkstot * this->spin_mult); // mohan fix bug 2009-09-01

    for (int i = 0; i < this->nkstot; i++)
    {
        kvec[i] = line.kpts[i];
    }
    this->kl_segids = line.segids; /* ISSUE#3482: to distinguish different kline segments */
}

void K_Vectors::update_use_ibz(const int& nkstot_ibz,
                               const std::vector<ModuleBase::Vector3<double>>& kvec_d_ibz,
                               const std::vector<double>& wk_ibz,
                               std::ofstream& ofs_running,
                               const int my_rank)
{
    if (my_rank != 0) {
        return;
    }
    ModuleBase::TITLE("K_Vectors", "update_use_ibz");
    assert(nkstot_ibz > 0);
    assert(nkstot_ibz <= kvec_d_ibz.size());
    // update nkstot
    this->nks = this->nkstot = nkstot_ibz;

    ModuleBase::GlobalFunc::OUT(ofs_running, "nkstot now", nkstot);

    // qianrui fix a bug 2021-7-13: shrink kvec_d to the (now smaller) ibz count;
    // the spin_mult=2 doubling for set_kup_and_kdw() is reserved there, on demand.
    this->kvec_d.resize(this->nkstot);

    for (int i = 0; i < this->nkstot; ++i)
    {
        this->kvec_d[i] = kvec_d_ibz[i];

        // update weight.
        this->wk[i] = wk_ibz[i];
    }

    this->kd_done = true;
    this->kc_done = false;
    return;
}

//----------------------------------------------------------
// This routine sets the k vectors for the up and down spin
//----------------------------------------------------------
// from set_kup_and_kdw.f90
void K_Vectors::set_kup_and_kdw(std::ofstream& ofs_running)
{
    ModuleBase::TITLE("K_Vectors", "setup_kup_and_kdw");

    // grow the containers expand_spin_kpoints() is about to append the down-spin
    // copy into (indices [nkstot, 2*nkstot)). Resize only these; NOT via renew(),
    // which would also resize kvec_c_full -- that one must keep holding the
    // original, un-doubled, un-symmetry-reduced full-BZ mesh for later consumers
    // (e.g. Ewald_Vq) regardless of what nkstot has become by this point.
    const int nkstot_spin = this->nkstot * this->spin_mult;
    this->kvec_c.resize(nkstot_spin);
    this->kvec_d.resize(nkstot_spin);
    this->wk.resize(nkstot_spin);
    this->ngk.resize(nkstot_spin);
    this->isk.resize(nkstot_spin);

    KListIO::expand_spin_kpoints(this->spin_mult,
                                 this->kvec_c,
                                 this->kvec_d,
                                 this->wk,
                                 this->isk,
                                 this->nks,
                                 this->nkstot);

    if (this->spin_mult == 2)
    {
        ModuleBase::GlobalFunc::OUT(ofs_running, "nks(nspin=2)", this->nks);
        ModuleBase::GlobalFunc::OUT(ofs_running, "nkstot(nspin=2)", this->nkstot);
    }

    return;
} // end subroutine set_kup_and_kdw

void K_Vectors::reduce_by_symmetry(const UnitCell& ucell,
                                   const ModuleSymmetry::Symmetry& symm,
                                   bool use_symm,
                                   std::string& skpt,
                                   bool& match,
                                   const int my_rank,
                                   std::ofstream& ofs_running)
{
    if (my_rank != 0)
    {
        return;
    }
    ModuleBase::TITLE("K_Vectors", "reduce_by_symmetry");

    //===============================================
    // search in all space group operations
    // if the operations does not already included
    // inverse operation, double it.
    //===============================================
    std::vector<ModuleBase::Matrix3> kgmatrix(48 * 2);

    ModuleBase::Matrix3 k_vec;
    int nrotkm = 0;
    if (!this->build_star_ops(ucell, symm, use_symm, k_vec, kgmatrix, nrotkm))
    {
        match = false;
        return;
    }
    if (nrotkm == 0)
    {
        return;
    }

    // append time-reversal-related operations (Theta*g for magnetic
    // nspin=4; -g otherwise unless inversion is already present)
    nrotkm = KListIO::append_time_reversal_ops(symm, kgmatrix, nrotkm);

    // convert kgmatrix to k-lattice
    std::vector<ModuleBase::Matrix3> kkmatrix(nrotkm);
    if (this->get_is_mp())
    {
        symm.gmatrix_convert(kgmatrix.data(), kkmatrix.data(), nrotkm, ucell.G, k_vec);
    }

    // use operation : kgmatrix to find
    // the new set kvec_d : ir_kpt
    std::vector<ModuleBase::Vector3<double>> kvec_d_ibz;
    std::vector<double> wk_ibz;
    std::vector<int> ibz2bz;
    this->reduce_ibz(kgmatrix.data(),
                     nrotkm,
                     ucell.G,
                     k_vec,
                     kkmatrix.data(),
                     symm.epsilon,
                     kvec_d_ibz,
                     wk_ibz,
                     this->ibz_index,
                     ibz2bz);
    const int nkstot_ibz = kvec_d_ibz.size();

    // setup kstars according to the final (max-norm) kvec_d_ibz
    // (used by both EXX and DFT+U's crystal-symmetry density-matrix restoration;
    // no LibRI dependency, so this must not be gated behind __EXX)
    if (ModuleSymmetry::Symmetry::symm_flag == 1)
    {
        KListIO::build_kstars(this->kvec_d,
                              kgmatrix,
                              nrotkm,
                              kvec_d_ibz,
                              symm.epsilon,
                              [&symm](double a, double b) { return symm.equal(a, b); },
                              this->kstars);
    }

    // output in kpoints file
    skpt = KListIO::ibz_kpt_table(this->nkstot, this->kvec_d, this->ibz_index, kvec_d_ibz);
    ModuleBase::GlobalFunc::OUT(ofs_running, "Number of irreducible k-points", nkstot_ibz);

    ofs_running << KListIO::ibz_wk_table(nkstot_ibz, kvec_d_ibz, wk_ibz, ibz2bz) << std::endl;

    // resize the kpoint container according to nkstot_ibz
    if (use_symm || this->get_is_mp())
    {
        this->update_use_ibz(nkstot_ibz, kvec_d_ibz, wk_ibz, ofs_running, my_rank);
    }

    return;
}

void K_Vectors::set_after_vc(const ModuleBase::Matrix3& G, std::ofstream& ofs_running)
{
    ofs_running << "\n SETUP K-POINTS" << std::endl;

    // set cartesian k vectors.
    this->kvec_d2c(G);

    std::string table;
    table += "K-POINTS DIRECT COORDINATES\n";
    table += FmtCore::format("%8s%12s%12s%12s%8s\n", "KPOINTS", "DIRECT_X", "DIRECT_Y", "DIRECT_Z", "WEIGHT");
    for (int i = 0; i < this->nks; i++)
    {
        table += FmtCore::format("%8d%12.8f%12.8f%12.8f%8.4f\n",
                                 i + 1,
                                 this->kvec_d[i].x,
                                 this->kvec_d[i].y,
                                 this->kvec_d[i].z,
                                 this->wk[i]);
    }
    ofs_running << table << std::endl;

    this->kd_done = true;
    this->kc_done = true;

    this->print_klists(ofs_running);
}

#ifdef __MPI
void K_Vectors::mpi_k(std::ofstream& ofs_running, const int my_rank, const int my_pool)
{
    ModuleBase::TITLE("K_Vectors", "mpi_k");

    Parallel_Common::bcast_bool(this->kc_done);

    Parallel_Common::bcast_bool(this->kd_done);

    Parallel_Common::bcast_int(this->spin_mult);

    Parallel_Common::bcast_int(this->nkstot);

    Parallel_Common::bcast_int(this->nkstot_nospin);

    Parallel_Common::bcast_int(this->nmp, 3);

    this->kl_segids.resize(this->nkstot);
    Parallel_Common::bcast_int(this->kl_segids.data(), this->nkstot);

    Parallel_Common::bcast_double(this->koffset, 3);

    this->nks = this->para_k.nks_pool[my_pool];

    ofs_running << std::endl;
    ModuleBase::GlobalFunc::OUT(ofs_running, "Number of k-points in this process", this->nks);
    int nks_minimum = this->nks;

    Parallel_Reduce::reduce_min(nks_minimum);

    if (nks_minimum == 0)
    {
        ModuleBase::WARNING_QUIT("K_Vectors::mpi_k()", " nks == 0, some processor have no k points!");
    }
    else
    {
        ModuleBase::GlobalFunc::OUT(ofs_running, "Minimum distributed k-point number", nks_minimum);
    }

    std::vector<int> isk_aux(this->nkstot);
    std::vector<double> wk_aux(this->nkstot);
    std::vector<double> kvec_c_aux(this->nkstot * 3);
    std::vector<double> kvec_d_aux(this->nkstot * 3);
    std::vector<double> kvec_c_full_aux(this->nkstot_nospin * 3);

    // collect and process in rank 0
    if (my_rank == 0)
    {
        KListIO::pack_kpts(this->isk,
                           this->wk,
                           this->kvec_c,
                           this->kvec_d,
                           this->kvec_c_full,
                           this->nkstot,
                           isk_aux,
                           wk_aux,
                           kvec_c_aux,
                           kvec_d_aux,
                           kvec_c_full_aux);
    }

    // broadcast k point data to all processors
    Parallel_Common::bcast_int(isk_aux.data(), this->nkstot);

    Parallel_Common::bcast_double(wk_aux.data(), this->nkstot);
    Parallel_Common::bcast_double(kvec_c_aux.data(), this->nkstot * 3);
    Parallel_Common::bcast_double(kvec_d_aux.data(), this->nkstot * 3);
    Parallel_Common::bcast_double(kvec_c_full_aux.data(), this->nkstot_nospin * 3);

    // process k point data in each processor
    this->renew(this->nks * this->spin_mult);

    // distribute
    KListIO::unpack_kpts(isk_aux,
                         wk_aux,
                         kvec_c_aux,
                         kvec_d_aux,
                         kvec_c_full_aux,
                         this->nks,
                         this->para_k.startk_pool[my_pool],
                         this->isk,
                         this->wk,
                         this->kvec_c,
                         this->kvec_d,
                         this->kvec_c_full);

    // bcast kstars (rank 0 holds the filled maps; other ranks rebuild them)
    // (no LibRI dependency; needed by DFT+U's symmetry restoration too, so this
    // must not be gated behind __EXX)
    if (ModuleSymmetry::Symmetry::symm_flag == 1)
    {
        KListIO::bcast_kstars(this->kstars, this->nkstot, my_rank);
    }
} // END SUBROUTINE mpi_k
#endif
